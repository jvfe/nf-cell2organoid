#!/usr/bin/env python3
"""
map_networks_to_space.py
========================
Route 2 of the spatial benchmark (`--spatial_mode end`): the networks of the non-spatial pipeline
are mapped onto the Visium slides after phuEGO, so spatial evidence annotates the final result
instead of shaping the seeds.

Inputs (one abundance mode, every condition):
  --networks-root  <root>/<condition>/<mode>/<run>/increased/<kde>/networks/  (phuEGO, script 05)
  --edges-root     <root>/<condition>/allLR/*__edges.csv                        (script 06)
  --slides         CSV condition,slide_id,visium_h5ad (cell2location proportions in obs)
  --lr-db          ligand-receptor table, to keep ligand and receptor genes out of response sets

Analyses
  A  Module localisation. Per slide, every detected gene is smoothed over the spot and its 0-1 hop
     neighbours, and correlated with each cell type's abundance across spots. A unit (a whole
     network or one of its phuEGO modules) is localised when the mean correlation of its genes
     with its own cell type exceeds that of random gene sets matched in size and expression bin.
     Abundances are smoothed with the same kernel as expression.
     Computed on all genes and on seed genes. Propagated (non-seed) genes are not tested alone: they
     are mostly signalling intermediates, often broadly expressed and regulated as proteins, so their
     transcripts need not follow the cell type's abundance.
  B  Specificity. The same test against every cell type; specificity = own z minus the highest
     other z. Standardising against random gene sets removes the cell types that every gene set
     follows only because proportions sum to one per spot.
  C  Interaction support, per script 06 edge (sender, ligand, receptor, receiver), at the signalling
     range of the pair (spatial_range of annotate_lr_range.py: contact, secreted, longrange,
     intracellular or unknown):
     C1 proximity: observed-over-expected co-occurrence of the two cell types' abundances under the
        kernel of the ligand category (contact/ECM 0-1 hop, secreted distance decay), ranked against
        every other pair of cell types on the slide (proportions sum to one per spot, which makes
        a spot-permutation null call every pair segregated).
     C2 co-expression: neighbourhood ligand x spot receptor expression against spot permutations
        (the Strategy D test of compute_spatial_prior.py).
     C3 response: in spots weighted by receiver abundance, correlation of the neighbourhood ligand
        level with the score of the receiver's module holding the receptor (module genes minus all
        ligand and receptor genes), against random gene sets of the same size and expression bins.
     Long-range, intracellular and autocrine interactions need no proximity; interactions of unknown
     range get their own class, range_unknown, with C2 and C3 still reported.
  D  Condition swap. Whole-network localisation of each condition's networks on every condition's
     slides.

Slides are the replicates: per-slide statistics are combined with Stouffer's method, and the number
of slides agreeing is reported next to every p-value. Random-set nulls ignore the correlation
between genes of a module, so the p-values are optimistic; the effect sizes and slide agreement
carry the result.
"""

from __future__ import annotations

import argparse
import ast
import glob
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from scipy.stats import norm

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import compute_spatial_prior as csp  # noqa: E402  (kernels, abundances and the Strategy D test)

MODULE_PREFIX = "is_module_"


# ── inputs ───────────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--networks-root", required=True)
    ap.add_argument("--edges-root", required=True)
    ap.add_argument("--slides", required=True, help="CSV with condition,slide_id,visium_h5ad")
    ap.add_argument("--lr-db", required=True)
    ap.add_argument("--mode", required=True, help="Abundance mode of the networks (global, within_ct)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--kde-target", default="KDE_0.7")
    ap.add_argument("--n-null", type=int, default=1000, help="Random gene sets per unit (A, B, D, C3)")
    ap.add_argument("--n-perm", type=int, default=200, help="Spot permutations per slide (C1, C2)")
    ap.add_argument("--min-genes", type=int, default=5, help="Detected genes a unit needs to be tested")
    ap.add_argument("--min-detect", type=float, default=0.01, help="Fraction of spots a gene must be detected in")
    ap.add_argument("--n-bins", type=int, default=20, help="Expression bins for matching random gene sets")
    ap.add_argument("--q-threshold", type=float, default=0.05)
    ap.add_argument("--lambda-secreted", type=float, default=1.5)
    ap.add_argument("--max-hops-secreted", type=float, default=3.5)
    ap.add_argument("--contact-hop1-weight", type=float, default=0.5)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--n-maps", type=int, default=3, help="Spot maps per condition for the best-localised modules")
    return ap.parse_args()


def celltype_from_run(run_name: str) -> str:
    for token in ("_no_ST_seed_nodes", "_ST_seed_nodes", "_seed_nodes"):
        if token in run_name:
            return run_name.split(token)[0]
    return run_name.split("__")[0]


def load_networks(root: str, mode: str, kde: str) -> pd.DataFrame:
    """One row per (condition, cell type, unit): the whole network and each phuEGO module."""
    rows = []
    for cond in sorted(os.listdir(root)):
        mode_dir = os.path.join(root, cond, mode)
        if not os.path.isdir(mode_dir):
            continue
        for run in sorted(os.listdir(mode_dir)):
            node_csv = os.path.join(mode_dir, run, "increased", kde, "networks", "module_net_nodes_attribute.csv")
            if not os.path.isfile(node_csv):
                print(f"[skip] no {kde} network for {cond}/{mode}/{run}")
                continue
            nodes = pd.read_csv(node_csv, index_col=0)
            nodes["gene"] = nodes["Protein_GeneName"].astype(str).str.strip()
            nodes = nodes[nodes["gene"].ne("") & nodes["gene"].ne("nan")]
            is_seed = nodes.groupby("gene")["Protein_is_seed"].any()
            ct = celltype_from_run(run)
            units = {"network": set(nodes["gene"])}
            for col in [c for c in nodes.columns if c.startswith(MODULE_PREFIX)]:
                genes = set(nodes.loc[nodes[col].astype(bool), "gene"])
                if genes:
                    units[f"module_{col[len(MODULE_PREFIX):]}"] = genes
            for unit, genes in units.items():
                rows.append(dict(condition=cond, cell_type=ct, unit=unit, run=run,
                                 genes=frozenset(genes),
                                 seed_genes=frozenset(g for g in genes if bool(is_seed.get(g, False)))))
    if not rows:
        raise SystemExit(f"No phuEGO networks under {root} for mode {mode} and {kde}")
    return pd.DataFrame(rows)


def load_edges(root: str) -> pd.DataFrame:
    frames = []
    for cond in sorted(os.listdir(root)):
        for f in sorted(glob.glob(os.path.join(root, cond, "allLR", "*__edges.csv"))):
            df = pd.read_csv(f)
            if df.empty:
                continue
            df["condition"] = cond
            frames.append(df)
    if not frames:
        return pd.DataFrame(columns=["condition", "source", "target", "ligand", "receptor", "annotation_primary_category"])
    df = pd.concat(frames, ignore_index=True)
    if "annotation_primary_category" not in df.columns:
        df["annotation_primary_category"] = ""
    df["annotation_primary_category"] = df["annotation_primary_category"].fillna("").astype(str)
    keep = ["condition", "source", "target", "ligand", "receptor", "annotation_primary_category"]
    keep += [c for c in ("is_autocrine", "is_intracellular", "score", "q_perm_norm") if c in df.columns]
    return df[keep].drop_duplicates(["condition", "source", "target", "ligand", "receptor"]).reset_index(drop=True)


RANGE_OF_CATEGORY = {
    "cell_cell_contact": "contact", "ecm_receptor": "contact", "other_nonclassical_protein_receptor": "contact",
    "secreted_protein_signaling": "secreted", "metabolite_lipid_receptor": "secreted",
    "hormone_receptor": "longrange", "neurotransmitter_receptor": "longrange",
    "intracellular_signaling": "intracellular",
}


def attach_range(edges: pd.DataFrame, lr_db: str) -> pd.DataFrame:
    """Signalling range of each interaction: spatial_range of the ligand-receptor table
    (annotate_lr_range.py) when present, otherwise from annotation_primary_category with
    uncategorised pairs treated as secreted (the behaviour before spatial_range existed)."""
    lr = pd.read_csv(lr_db)
    if "spatial_range" in lr.columns:
        rng = lr[["ligand", "receptor", "spatial_range"]].drop_duplicates(["ligand", "receptor"])
        out = edges.drop(columns=[c for c in ("spatial_range",) if c in edges.columns]).merge(rng, on=["ligand", "receptor"], how="left")
        out["spatial_range"] = out["spatial_range"].fillna("unknown")
    else:
        out = edges.copy()
        out["spatial_range"] = out["annotation_primary_category"].map(RANGE_OF_CATEGORY).fillna("secreted")
    return out


def lr_genes(lr_db: str) -> set[str]:
    lr = pd.read_csv(lr_db)
    out = set()
    for col in ("ligand", "receptor"):
        for cx in lr[col].dropna().astype(str):
            out.update(p.strip() for p in cx.split("_") if p.strip())
    return out


def subunits(cx: str) -> list[str]:
    return [p.strip() for p in str(cx).split("_") if p.strip()]


# ── per-slide preparation ────────────────────────────────────────────────────
class Slide:
    """In-tissue spots, abundances, kernels and smoothed z-scored expression of one slide."""

    def __init__(self, condition: str, slide_id: str, path: str, ct_map: dict[str, str], args):
        self.condition, self.slide_id = condition, slide_id
        adata = ad.read_h5ad(path)
        if "in_tissue" in adata.obs.columns:
            adata = adata[(adata.obs["in_tissue"].astype(float) == 1.0).to_numpy()].copy()
        ab = csp.extract_spot_abundances(adata, None, ct_map)
        valid = (~ab.isna().any(axis=1)) & (ab.sum(axis=1) > 0)
        adata, ab = adata[valid.to_numpy()].copy(), ab.loc[valid]
        # only the cell types that own a network; the rest (e.g. Mast, Adipocyte) stay out
        self.cts = [c for c in ct_map.values() if c in ab.columns]
        self.A = np.clip(ab[self.cts].to_numpy(dtype=np.float64), 0.0, None)
        self.coords = csp.get_spot_coordinates(adata)
        W_coloc, self.W_contact, self.W_secreted, _ = csp.build_spatial_kernels(
            self.coords, args.lambda_secreted, args.max_hops_secreted, args.contact_hop1_weight)
        self.W_contact_n = csp.row_normalise_kernel(self.W_contact)
        self.W_secreted_n = csp.row_normalise_kernel(self.W_secreted)

        X, sym_to_idx = csp.extract_visium_lognorm(adata)
        self.X, self.sym_to_idx = X, sym_to_idx
        detect = np.asarray((X > 0).mean(axis=0)).ravel()
        genes = [g for g, i in sym_to_idx.items() if detect[i] >= args.min_detect]
        idx = np.array([sym_to_idx[g] for g in genes], dtype=np.int64)
        S = np.asarray((csp.row_normalise_kernel(W_coloc) @ X[:, idx]).todense(), dtype=np.float32)
        sd = S.std(axis=0)
        ok = sd > 0
        self.genes = [g for g, k in zip(genes, ok) if k]
        self.gene_idx = {g: i for i, g in enumerate(self.genes)}
        S = S[:, ok]
        self.Z = ((S - S.mean(axis=0)) / sd[ok]).astype(np.float32)          # spots x genes
        mean_expr = np.asarray(X[:, idx[ok]].mean(axis=0)).ravel()
        ranks = pd.Series(mean_expr).rank(method="first").to_numpy()
        self.bin = np.minimum((ranks - 1) * args.n_bins // len(ranks), args.n_bins - 1).astype(int)
        self.bin_members = [np.flatnonzero(self.bin == b) for b in range(args.n_bins)]
        # gene x cell-type Pearson correlation of smoothed expression with abundance smoothed by the same kernel
        A_s = np.asarray(csp.row_normalise_kernel(W_coloc) @ self.A)
        Az = (A_s - A_s.mean(axis=0)) / np.where(A_s.std(axis=0) > 0, A_s.std(axis=0), 1.0)
        self.rho = (self.Z.T.astype(np.float64) @ Az) / self.Z.shape[0]       # genes x cts
        print(f"  slide {slide_id}: {self.Z.shape[0]} spots, {len(self.genes)} detected genes, cell types {self.cts}")

    def present(self, genes) -> np.ndarray:
        return np.array(sorted(self.gene_idx[g] for g in genes if g in self.gene_idx), dtype=np.int64)

    def null_sets(self, idx: np.ndarray, n_null: int, rng: np.random.Generator) -> np.ndarray:
        """n_null x len(idx) random gene indices, each drawn from the expression bin of its counterpart."""
        cols = [rng.choice(self.bin_members[self.bin[i]], size=n_null) for i in idx]
        return np.column_stack(cols)

    def complex_expr(self, cx: str) -> np.ndarray | None:
        parts = subunits(cx)
        if not parts or not all(p in self.sym_to_idx for p in parts):
            return None
        sub = self.X[:, [self.sym_to_idx[p] for p in parts]].toarray()
        return sub.min(axis=1).astype(np.float64)


def stouffer(z: np.ndarray) -> float:
    z = np.asarray(z, dtype=float)
    z = z[np.isfinite(z)]
    return float(z.sum() / np.sqrt(z.size)) if z.size else np.nan


def wcorr(x: np.ndarray, Y: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Weighted Pearson correlation of vector x with every column of Y."""
    w = w / w.sum()
    xm = x - (w @ x)
    Ym = Y - (w @ Y)
    cov = w @ (xm[:, None] * Ym)
    vx = w @ (xm * xm)
    vy = w @ (Ym * Ym)
    return cov / np.sqrt(np.maximum(vx * vy, 1e-30))


# ── A, B, D: localisation of networks and modules ────────────────────────────
def localisation(units: pd.DataFrame, slides: list[Slide], args, rng) -> pd.DataFrame:
    rows = []
    for s in slides:
        for u in units.itertuples():
            if u.cell_type not in s.cts:
                continue
            own = s.cts.index(u.cell_type)
            variants = {"all": u.genes, "seed": u.seed_genes}
            for variant, genes in variants.items():
                idx = s.present(genes)
                if idx.size < args.min_genes:
                    continue
                nulls = s.null_sets(idx, args.n_null, rng)
                obs_ct = s.rho[idx].mean(axis=0)                      # mean correlation with every cell type
                null_ct = s.rho[nulls].mean(axis=1)                   # n_null x cell types
                null_mu = null_ct.mean(axis=0)
                null_sd = null_ct.std(axis=0, ddof=1) + 1e-12
                z_ct = (obs_ct - null_mu) / null_sd
                rec = dict(condition=u.condition, cell_type=u.cell_type, unit=u.unit, variant=variant,
                           slide_condition=s.condition, slide_id=s.slide_id, n_genes=len(genes),
                           n_detected=int(idx.size), mean_rho=float(obs_ct[own]),
                           null_mean=float(null_mu[own]), null_sd=float(null_sd[own]),
                           z=float(z_ct[own]),
                           p_empirical=float((1 + np.sum(null_ct[:, own] >= obs_ct[own])) / (1 + args.n_null)))
                for j, ct in enumerate(s.cts):
                    rec[f"rho__{ct}"] = float(obs_ct[j])
                    rec[f"z__{ct}"] = float(z_ct[j])
                rows.append(rec)
    return pd.DataFrame(rows)


def summarise_localisation(per_slide: pd.DataFrame, args) -> pd.DataFrame:
    own = per_slide[per_slide["slide_condition"] == per_slide["condition"]]
    if own.empty:
        return pd.DataFrame()
    rho_cols = [c for c in own.columns if c.startswith("rho__") or c.startswith("z__")]
    z_cols = [c for c in own.columns if c.startswith("z__")]
    g = own.groupby(["condition", "cell_type", "unit", "variant"], sort=False)
    out = g.agg(n_genes=("n_genes", "first"), n_detected=("n_detected", "median"),
                n_slides=("slide_id", "nunique"), mean_rho=("mean_rho", "mean"),
                null_mean=("null_mean", "mean"),
                n_slides_positive=("z", lambda z: int(np.sum(np.asarray(z) > 0))),
                z_combined=("z", stouffer)).reset_index()
    out["p_combined"] = norm.sf(out["z_combined"])
    out["q_combined"] = np.nan
    for _, idx in out.groupby(["condition", "variant"]).groups.items():
        out.loc[idx, "q_combined"] = csp.bh_fdr(out.loc[idx, "p_combined"].fillna(1.0).to_numpy())
    out["localised"] = (out["q_combined"] <= args.q_threshold) & (out["n_slides_positive"] >= np.ceil(out["n_slides"] / 2))
    # B: specificity from the slide-averaged correlations with every cell type
    spec = g[rho_cols].mean().reset_index()
    out = out.merge(spec, on=["condition", "cell_type", "unit", "variant"], how="left")

    # specificity on the null-standardised scores, so a cell type every gene set follows (the
    # compositional effect of proportions) does not dominate
    def _spec(r):
        own_z = r.get(f"z__{r['cell_type']}", np.nan)
        others = [r[c] for c in z_cols if c != f"z__{r['cell_type']}" and pd.notna(r[c])]
        best = max(others) if others else np.nan
        ranked = sorted([r[c] for c in z_cols if pd.notna(r[c])], reverse=True)
        return pd.Series(dict(specificity=own_z - best,
                              own_rank=(ranked.index(own_z) + 1) if pd.notna(own_z) and own_z in ranked else np.nan))
    out = pd.concat([out, out.apply(_spec, axis=1)], axis=1)
    return out


def condition_swap(per_slide: pd.DataFrame) -> pd.DataFrame:
    net = per_slide[(per_slide["unit"] == "network") & (per_slide["variant"] == "all")]
    if net.empty:
        return pd.DataFrame()
    out = net.groupby(["condition", "slide_condition", "cell_type"]).agg(
        n_slides=("slide_id", "nunique"), mean_rho=("mean_rho", "mean"), z_combined=("z", stouffer)).reset_index()
    out = out.rename(columns={"condition": "network_condition"})
    out["p_combined"] = norm.sf(out["z_combined"])
    return out


# ── C: interaction support ───────────────────────────────────────────────────
def proximity(edges: pd.DataFrame, slides: list[Slide], args, rng) -> pd.DataFrame:
    """C1: co-occurrence of sender and receiver under the kernel of the ligand category.

    Abundances are proportions that sum to one per spot, so a spot-permutation null judges every
    pair as segregated; instead each pair's observed-over-expected co-occurrence is ranked against
    all ordered pairs of distinct cell types on the same slide (percentile 0-1)."""
    rows = []
    for s in slides:
        sub = edges[edges["condition"] == s.condition]
        if sub.empty:
            continue
        stats = {}
        off = ~np.eye(len(s.cts), dtype=bool)
        for kname, W in (("contact", s.W_contact), ("secreted", s.W_secreted)):
            _, enrich = csp.compute_kernel_prior_and_enrichment(s.A, W, prior_floor=0.0)
            vals = enrich[off]
            pct = np.full_like(enrich, np.nan)
            pct[off] = pd.Series(vals).rank(pct=True).to_numpy()
            stats[kname] = (enrich, pct)
        for e in sub.itertuples():
            if e.source == e.target or e.spatial_range in ("longrange", "intracellular", "unknown"):
                continue
            if e.source not in s.cts or e.target not in s.cts:
                continue
            kname = "contact" if e.spatial_range == "contact" else "secreted"
            i, j = s.cts.index(e.source), s.cts.index(e.target)
            enrich, pct = stats[kname]
            rows.append(dict(condition=e.condition, source=e.source, target=e.target, kernel=kname,
                             slide_id=s.slide_id, c1_enrichment=float(enrich[i, j]), c1_percentile=float(pct[i, j])))
    return pd.DataFrame(rows)


def coexpression(edges: pd.DataFrame, slides: list[Slide], args, rng) -> pd.DataFrame:
    """C2: the Strategy D neighbourhood ligand x receptor test of compute_spatial_prior.py."""
    rows = []
    for s in slides:
        sub = edges[edges["condition"] == s.condition]
        if sub.empty:
            continue
        lr = sub[["ligand", "receptor", "annotation_primary_category", "spatial_range"]].drop_duplicates(["ligand", "receptor"])
        res = csp.compute_slide_lr_support(s.X, s.sym_to_idx, lr.reset_index(drop=True),
                                           s.W_contact, s.W_secreted, args.n_perm, rng)
        if not res.empty:
            res["condition"], res["slide_id"] = s.condition, s.slide_id
            rows.append(res.rename(columns={"z_spatial": "c2_z", "p_spatial": "c2_p"})[
                ["condition", "slide_id", "ligand", "receptor", "c2_z", "c2_p"]])
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def response(edges: pd.DataFrame, units: pd.DataFrame, slides: list[Slide], lr_gene_set: set[str], args, rng) -> pd.DataFrame:
    """C3: receiver module activity against the neighbourhood ligand level, weighted by receiver abundance."""
    mods = units[units["unit"].str.startswith("module_")]
    rows = []
    for s in slides:
        sub = edges[(edges["condition"] == s.condition) & (edges["source"] != edges["target"])]
        sub = sub[~sub["spatial_range"].isin(["longrange", "intracellular"])]
        for target, grp in sub.groupby("target"):
            if target not in s.cts:
                continue
            w = s.A[:, s.cts.index(target)]
            if w.sum() <= 0:
                continue
            tm = mods[(mods["condition"] == s.condition) & (mods["cell_type"] == target)]
            for m in tm.itertuples():
                # response set: module genes that are neither ligands nor receptors
                idx = s.present(m.genes - lr_gene_set)
                if idx.size < args.min_genes:
                    continue
                score = s.Z[:, idx].mean(axis=1).astype(np.float64)
                nulls = s.null_sets(idx, args.n_null, rng)
                null_scores = np.column_stack([s.Z[:, nulls[k]].mean(axis=1) for k in range(args.n_null)]).astype(np.float64)
                for e in grp.itertuples():
                    if not set(subunits(e.receptor)) & m.genes:
                        continue
                    lig = s.complex_expr(e.ligand)
                    if lig is None or not np.any(lig > 0):
                        continue
                    # an unknown range is read at the secreted range, the wider of the two
                    W = s.W_contact_n if e.spatial_range == "contact" else s.W_secreted_n
                    lig_nb = W @ lig
                    r_obs = float(wcorr(lig_nb, score[:, None], w)[0])
                    r_null = wcorr(lig_nb, null_scores, w)
                    sd = r_null.std(ddof=1) + 1e-12
                    rows.append(dict(condition=s.condition, slide_id=s.slide_id, source=e.source, target=target,
                                     ligand=e.ligand, receptor=e.receptor, module=m.unit, n_response_genes=int(idx.size),
                                     c3_r=r_obs, c3_null_mean=float(r_null.mean()),
                                     c3_z=float((r_obs - r_null.mean()) / sd)))
    return pd.DataFrame(rows)


def summarise_interactions(edges, c1, c2, c3, args) -> tuple[pd.DataFrame, pd.DataFrame]:
    key = ["condition", "source", "target", "ligand", "receptor"]
    out = edges.copy()
    q = args.q_threshold

    def combine(df, by, zcol, prefix):
        if df.empty:
            return pd.DataFrame(columns=by + [f"{prefix}_z_combined", f"{prefix}_n_slides", f"{prefix}_n_slides_positive"])
        g = df.groupby(by)
        res = g.agg(**{f"{prefix}_z_combined": (zcol, stouffer), f"{prefix}_n_slides": ("slide_id", "nunique"),
                       f"{prefix}_n_slides_positive": (zcol, lambda z: int(np.sum(np.asarray(z) > 0)))}).reset_index()
        res[f"{prefix}_p"] = norm.sf(res[f"{prefix}_z_combined"])
        return res

    if not c1.empty:
        c1s = c1.groupby(["condition", "source", "target"]).agg(
            c1_enrichment=("c1_enrichment", "mean"), c1_percentile=("c1_percentile", "mean"),
            c1_n_slides=("slide_id", "nunique"),
            c1_n_slides_above_median=("c1_percentile", lambda p: int(np.sum(np.asarray(p) > 0.5)))).reset_index()
    else:
        c1s = pd.DataFrame(columns=["condition", "source", "target", "c1_enrichment", "c1_percentile",
                                    "c1_n_slides", "c1_n_slides_above_median"])
    c2s = combine(c2, ["condition", "ligand", "receptor"], "c2_z", "c2")
    # C3: per module, then the best module per interaction with a Bonferroni factor for the modules tried
    c3_detail = combine(c3, key + ["module"], "c3_z", "c3")
    if not c3.empty:
        c3_detail = c3_detail.merge(c3.groupby(key + ["module"])[["c3_r", "n_response_genes"]].mean().reset_index(),
                                    on=key + ["module"], how="left")
        n_mod = c3_detail.groupby(key)["module"].transform("count")
        c3_detail["c3_p_adj_modules"] = np.minimum(c3_detail["c3_p"] * n_mod, 1.0)
        c3s = c3_detail.sort_values("c3_p_adj_modules").drop_duplicates(key)
        c3s = c3s.rename(columns={"module": "c3_module"})[key + ["c3_module", "c3_r", "c3_z_combined", "c3_n_slides",
                                                               "c3_n_slides_positive", "c3_p_adj_modules"]]
    else:
        c3s = pd.DataFrame(columns=key + ["c3_module", "c3_r", "c3_z_combined", "c3_p_adj_modules"])

    out = out.merge(c1s, on=["condition", "source", "target"], how="left")
    out = out.merge(c2s, on=["condition", "ligand", "receptor"], how="left")
    out = out.merge(c3s, on=key, how="left")
    for col, pcol in (("c2_q", "c2_p"), ("c3_q", "c3_p_adj_modules")):
        out[col] = np.nan
        for _, idx in out.groupby("condition").groups.items():
            p = out.loc[idx, pcol]
            m = p.notna()
            if m.any():
                out.loc[p[m].index, col] = csp.bh_fdr(p[m].to_numpy())

    autocrine = out["source"] == out["target"]
    c1_na = autocrine | out["spatial_range"].isin(["longrange", "intracellular"])
    range_unknown = ~autocrine & out["spatial_range"].eq("unknown")
    above = out["c1_n_slides_above_median"] >= np.ceil(out["c1_n_slides"] / 2)
    out["c1_pass"] = np.where(c1_na, True, (out["c1_percentile"] > 0.5) & above)
    out["c2_pass"] = out["c2_q"] <= q
    out["c3_pass"] = (out["c3_q"] <= q) & (out["c3_r"] > 0)
    out["c1_tested"] = ~c1_na & out["c1_percentile"].notna()
    out["c2_tested"] = out["c2_q"].notna()
    out["c3_tested"] = out["c3_q"].notna()

    def classify(r):
        if r.range_unknown:
            # no range to judge proximity at; C2 and C3 are still reported
            return "range_unknown"
        if not (r.c2_tested or r.c3_tested) and not r.c1_tested:
            return "not_testable"
        if not r.c1_pass:
            return "unsupported"
        if r.c2_pass and r.c3_pass:
            return "strong"
        if r.c2_pass or r.c3_pass:
            return "supported"
        return "proximity_only" if (r.c2_tested or r.c3_tested) else "not_testable"
    out["range_unknown"] = range_unknown
    out["support"] = out.apply(classify, axis=1)
    return out, c3_detail


# ── figures ──────────────────────────────────────────────────────────────────
def figures(loc: pd.DataFrame, swap: pd.DataFrame, inter: pd.DataFrame, slides: list[Slide], units: pd.DataFrame,
            out_dir: str, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    net = loc[(loc["unit"] == "network") & (loc["variant"] == "all")]
    z_cols = [c for c in net.columns if c.startswith("z__")]
    for cond, d in net.groupby("condition"):
        mat = d.set_index("cell_type")[z_cols]
        mat.columns = [c[len("z__"):] for c in mat.columns]
        mat = mat.loc[[c for c in mat.columns if c in mat.index], [c for c in mat.columns if c in mat.index]]
        if mat.empty:
            continue
        fig, ax = plt.subplots(figsize=(1 + 0.6 * mat.shape[1], 1 + 0.5 * mat.shape[0]))
        lim = np.nanmax(np.abs(mat.to_numpy()))
        im = ax.imshow(mat.to_numpy(), cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax.set_xticks(range(mat.shape[1]), mat.columns, rotation=45, ha="right")
        ax.set_yticks(range(mat.shape[0]), mat.index)
        ax.set_xlabel("cell-type abundance on the slides")
        ax.set_ylabel("phuEGO network of")
        ax.set_title(f"{cond}: network genes vs abundance (z against random gene sets)")
        fig.colorbar(im, ax=ax, shrink=0.8)
        fig.tight_layout()
        fig.savefig(os.path.join(fig_dir, f"specificity_{cond}.png"), dpi=150)
        plt.close(fig)

    if not swap.empty:
        piv = swap.groupby(["network_condition", "slide_condition"])["z_combined"].median().unstack()
        fig, ax = plt.subplots(figsize=(1.5 + 1.2 * piv.shape[1], 1.2 + 0.8 * piv.shape[0]))
        im = ax.imshow(piv.to_numpy(), cmap="viridis")
        ax.set_xticks(range(piv.shape[1]), piv.columns)
        ax.set_yticks(range(piv.shape[0]), piv.index)
        for (i, j), v in np.ndenumerate(piv.to_numpy()):
            ax.text(j, i, f"{v:.1f}", ha="center", va="center", color="w")
        ax.set_xlabel("slides of")
        ax.set_ylabel("networks of")
        ax.set_title("Median localisation z across cell types")
        fig.colorbar(im, ax=ax, shrink=0.8)
        fig.tight_layout()
        fig.savefig(os.path.join(fig_dir, "condition_swap.png"), dpi=150)
        plt.close(fig)

    if not inter.empty:
        order = ["strong", "supported", "proximity_only", "unsupported", "range_unknown", "not_testable"]
        for cond, d in inter.groupby("condition"):
            frac = d.assign(ok=d["support"].isin(["strong", "supported"])).pivot_table(
                index="source", columns="target", values="ok", aggfunc="mean")
            fig, ax = plt.subplots(figsize=(1 + 0.6 * frac.shape[1], 1 + 0.5 * frac.shape[0]))
            im = ax.imshow(frac.to_numpy(), cmap="magma", vmin=0, vmax=1)
            ax.set_xticks(range(frac.shape[1]), frac.columns, rotation=45, ha="right")
            ax.set_yticks(range(frac.shape[0]), frac.index)
            ax.set_xlabel("receiver")
            ax.set_ylabel("sender")
            ax.set_title(f"{cond}: share of interactions spatially supported")
            fig.colorbar(im, ax=ax, shrink=0.8)
            fig.tight_layout()
            fig.savefig(os.path.join(fig_dir, f"interaction_support_{cond}.png"), dpi=150)
            plt.close(fig)
        counts = inter.groupby(["condition", "support"]).size().unstack(fill_value=0)
        counts = counts[[c for c in order if c in counts.columns]]
        ax = counts.plot(kind="barh", stacked=True, figsize=(7, 1 + 0.6 * len(counts)))
        ax.set_xlabel("script 06 interactions")
        ax.figure.tight_layout()
        ax.figure.savefig(os.path.join(fig_dir, "interaction_support_classes.png"), dpi=150)
        plt.close(ax.figure)

    # spot maps: best-localised modules of each condition, on the first slide of that condition
    mods = loc[(loc["variant"] == "all") & loc["unit"].str.startswith("module_")]
    for cond, d in mods.groupby("condition"):
        s = next((x for x in slides if x.condition == cond), None)
        if s is None:
            continue
        for r in d.sort_values("z_combined", ascending=False).head(args.n_maps).itertuples():
            u = units[(units["condition"] == cond) & (units["cell_type"] == r.cell_type) & (units["unit"] == r.unit)]
            idx = s.present(u.iloc[0]["genes"]) if not u.empty else np.array([], dtype=int)
            if idx.size < args.min_genes or r.cell_type not in s.cts:
                continue
            score = s.Z[:, idx].mean(axis=1)
            abund = s.A[:, s.cts.index(r.cell_type)]
            fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
            for ax, v, t in ((axes[0], abund, f"{r.cell_type} abundance"), (axes[1], score, f"{r.cell_type} {r.unit} score")):
                sc = ax.scatter(s.coords[:, 0], -s.coords[:, 1], c=v, s=6, cmap="viridis")
                ax.set_title(t)
                ax.set_aspect("equal")
                ax.axis("off")
                fig.colorbar(sc, ax=ax, shrink=0.7)
            fig.suptitle(f"{cond} / {s.slide_id}: mean rho {r.mean_rho:.2f}, z {r.z_combined:.1f}")
            fig.tight_layout()
            fig.savefig(os.path.join(fig_dir, f"map_{cond}_{csp.safe_slug(r.cell_type)}_{r.unit}_{s.slide_id}.png"), dpi=130)
            plt.close(fig)


# ── main ─────────────────────────────────────────────────────────────────────
def main() -> None:
    args = parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    units = load_networks(args.networks_root, args.mode, args.kde_target)
    edges = attach_range(load_edges(args.edges_root), args.lr_db)
    lr_gene_set = lr_genes(args.lr_db)
    ct_map = {csp.canon_ct(ct): ct for ct in sorted(units["cell_type"].unique())}
    print(f"Networks: {units['condition'].nunique()} conditions, {units['cell_type'].nunique()} cell types, "
          f"{len(units)} units; script 06 interactions: {len(edges)}")

    sl = pd.read_csv(args.slides)
    sl = sl[sl["condition"].isin(set(units["condition"]))]
    slides = [Slide(r.condition, r.slide_id, r.visium_h5ad, ct_map, args) for r in sl.itertuples()]
    if not slides:
        raise SystemExit("No Visium slide belongs to a condition with networks")
    missing = sorted(set(units["condition"]) - set(sl["condition"]))
    if missing:
        print(f"[warn] no slides for conditions {missing}: their networks are scored on other conditions' slides only")

    print("A/B/D: localisation of networks and modules")
    per_slide = localisation(units, slides, args, rng)
    loc = summarise_localisation(per_slide, args)
    swap = condition_swap(per_slide)

    print("C: interaction support")
    c1 = proximity(edges, slides, args, rng)
    c2 = coexpression(edges, slides, args, rng)
    c3 = response(edges, units, slides, lr_gene_set, args, rng)
    inter, c3_detail = summarise_interactions(edges, c1, c2, c3, args)

    per_slide.to_csv(os.path.join(args.out_dir, "module_localisation_per_slide.csv"), index=False)
    loc.to_csv(os.path.join(args.out_dir, "module_localisation.csv"), index=False)
    swap.to_csv(os.path.join(args.out_dir, "condition_swap.csv"), index=False)
    inter.to_csv(os.path.join(args.out_dir, "interaction_support.csv"), index=False)
    c3_detail.to_csv(os.path.join(args.out_dir, "interaction_response_per_module.csv"), index=False)
    for name, df in (("c1", c1), ("c2", c2), ("c3", c3)):
        df.to_csv(os.path.join(args.out_dir, f"interaction_{name}_per_slide.csv"), index=False)

    # the spatially supported networks: each network's edges, annotated with their modules' calls
    calls = loc[loc["variant"] == "all"].set_index(["condition", "cell_type", "unit"])["localised"] if not loc.empty else pd.Series(dtype=bool)
    for r in units[units["unit"] == "network"].itertuples():
        f = os.path.join(args.networks_root, r.condition, args.mode, r.run, "increased", args.kde_target,
                         "networks", "module_net_edgelist.csv")
        if not os.path.isfile(f):
            continue
        el = pd.read_csv(f, index_col=0)
        mods = el["all_modules"].apply(lambda v: [f"module_{m}" for m in ast.literal_eval(v)] if isinstance(v, str) else [])
        el["localised_modules"] = mods.apply(lambda ms: ";".join(m for m in ms if bool(calls.get((r.condition, r.cell_type, m), False))))
        el["spatially_supported"] = el["localised_modules"].ne("")
        d = os.path.join(args.out_dir, "spatial_networks", r.condition, csp.safe_slug(r.cell_type))
        os.makedirs(d, exist_ok=True)
        el.to_csv(os.path.join(d, "module_net_edgelist_spatial.csv"))

    figures(loc, swap, inter, slides, units, args.out_dir, args)

    if not loc.empty:
        v = loc[loc["variant"] == "all"]
        print(f"Localised units: {int(v['localised'].sum())} of {len(v)}")
    if not inter.empty:
        print("Interaction support:", inter["support"].value_counts().to_dict())


if __name__ == "__main__":
    main()
