#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
compute_spatial_prior.py
========================

Computes per-condition spatial communication priors and spot-level ligand-receptor
co-expression support from one or more Visium (or spatial transcriptomics) .h5ad
slides.

Produces three tables in `--out-dir`:
  1. `<condition>_spatial_prior_ct.csv`
     Cell-type pair proximity priors aggregated across slides (median and IQR):
       - `prior_A`: Strategy A abundance-normalised spatial co-localisation (0-1 hops)
       - `prior_contact`: Strategy B contact/ECM kernel (0-1 hops)
       - `prior_secreted`: Strategy B secreted diffusion kernel (exp(-d / lambda))
       - `prior_longrange`: Strategy B long-range/endocrine kernel (1.0)
       - `enrichment_A`, `enrichment_contact`, `enrichment_secreted`:
         observed-over-expected spatial co-occurrence ratios
  2. `<condition>_spatial_support_lr.csv`
     Strategy D gene-level spot-neighbourhood ligand-receptor co-expression statistics
     aggregated across slides:
       - `spatial_lr_support_frac`: fraction of slides with permutation p <= p_threshold
       - `spatial_lr_median_z`, `spatial_lr_iqr_z`: median and IQR of spatial z-score
       - `spatial_lr_median_p`, `spatial_lr_median_q`: median p-value and BH-FDR q-value
       - `spatial_lr_weight`: smooth continuous support weight in [prior_floor, 1.0]
  3. `<condition>_spatial_per_slide_summary.csv`
     Per-slide QC and cell-type abundance summary for reporting.
"""

from __future__ import annotations

import argparse
import os
import re
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.stats import norm


KNOWN_META_OBS_COLS = {
    "in_tissue",
    "array_row",
    "array_col",
    "n_counts",
    "n_genes",
    "percent.mt",
    "pct_counts_mt",
    "total_counts",
    "n_genes_by_counts",
    "doublet_score",
    "dissociation_score",
    "is_primary_data",
    "donor_id",
    "sample",
    "patient_region_id",
    "major_labl",
    "cell_type",
    "cell_type_original",
    "assay",
    "disease",
    "sex",
    "tissue",
    "self_reported_ethnicity",
    "development_stage",
    "observation_joinid",
    "suspension_type",
    "tissue_type",
}

CONTACT_CATEGORIES = {
    "cell_cell_contact",
    "ecm_receptor",
    "other_nonclassical_protein_receptor",
    "neurotransmitter_receptor",
}
LONGRANGE_CATEGORIES = {
    "hormone_receptor",
}
INTRACELLULAR_CATEGORY = "intracellular_signaling"


def canon_ct(name: str) -> str:
    """Canonical key for matching cell-type names across snRNA and Visium (e.g. Cycling.cells <-> Cycling_cells)."""
    return re.sub(r"[^A-Za-z0-9]+", "_", str(name).strip()).strip("_").lower()


def safe_slug(name: str) -> str:
    return re.sub(r"^_+|_+$", "", re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name)).replace(".", "_"))


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = p.size
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0.0, 1.0)
    return out


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Compute spatial CCC priors and LR support from Visium h5ad files.")
    ap.add_argument("--visium-h5ads", nargs="+", required=True, help="Paths to one or more Visium .h5ad files.")
    ap.add_argument("--slide-ids", nargs="*", default=None, help="Optional slide IDs corresponding to --visium-h5ads.")
    ap.add_argument("--condition", required=True, help="Condition identifier (e.g. control, ischemia).")
    ap.add_argument("--lr-db", required=True, help="Path to curated ligand-receptor CSV.")
    ap.add_argument("--out-dir", required=True, help="Directory where spatial prior tables will be written.")
    ap.add_argument("--sc-h5ad", default=None, help="Optional single-cell .h5ad to harmonise cell-type names.")
    ap.add_argument("--sc-celltype-col", default="cell_type", help="Cell-type column in --sc-h5ad (default: cell_type).")
    ap.add_argument("--celltype-cols", default=None, help="Optional comma-separated list of abundance columns in Visium obs.")
    ap.add_argument("--lambda-secreted", type=float, default=1.0, help="Decay length (in spot spacings) for secreted signals.")
    ap.add_argument("--max-hops-secreted", type=float, default=2.5, help="Max radius (in spot spacings) for secreted kernel.")
    ap.add_argument("--contact-hop1-weight", type=float, default=0.5, help="1-hop neighbour weight for contact kernel.")
    ap.add_argument("--prior-floor", type=float, default=0.05, help="Minimum spatial prior in (0, 1].")
    ap.add_argument("--n-perm", type=int, default=200, help="Number of spot permutations per slide for Strategy D.")
    ap.add_argument("--perm-seed", type=int, default=0, help="Random seed for spot permutations.")
    ap.add_argument("--p-threshold", type=float, default=0.05, help="Per-slide p-value cutoff for Strategy D support.")
    return ap.parse_args()


def get_sc_celltypes(sc_h5ad_path: str | None, sc_celltype_col: str) -> dict[str, str]:
    """Return mapping canon_ct(ct) -> exact_ct_name from single-cell h5ad if provided."""
    if not sc_h5ad_path or not os.path.exists(sc_h5ad_path):
        return {}
    adata = ad.read_h5ad(sc_h5ad_path, backed="r")
    col = sc_celltype_col if sc_celltype_col in adata.obs.columns else None
    if col is None:
        for c in ["cell_type", "cell_type_original", "celltype"]:
            if c in adata.obs.columns:
                col = c
                break
    if col is None:
        return {}
    cts = sorted(pd.unique(adata.obs[col].astype(str)))
    return {canon_ct(c): c for c in cts}


def extract_spot_abundances(adata: ad.AnnData, explicit_cols: str | None, sc_ct_map: dict[str, str]) -> pd.DataFrame:
    """Extract per-spot cell-type proportions (N_spots x N_ct) from Visium AnnData."""
    obs = adata.obs
    if explicit_cols:
        cols = [c.strip() for c in explicit_cols.split(",") if c.strip() in obs.columns]
    else:
        # Identify candidate numeric columns representing cell-type proportions
        known_cts_canon = set(sc_ct_map.keys())
        for ct_col in ["cell_type_original", "cell_type"]:
            if ct_col in obs.columns:
                for val in pd.unique(obs[ct_col].dropna().astype(str)):
                    if val.lower() not in {"unknown", "nan", ""}:
                        known_cts_canon.add(canon_ct(val))

        cols = []
        for c in obs.columns:
            if c in KNOWN_META_OBS_COLS or c.endswith("_ontology_term_id"):
                continue
            if not pd.api.types.is_numeric_dtype(obs[c]):
                continue
            vals = obs[c].dropna().to_numpy(dtype=float)
            if vals.size == 0:
                continue
            # Either matches a known cell type name or looks like a [0, 1] proportion column
            if canon_ct(c) in known_cts_canon or (vals.min() >= -1e-6 and vals.max() <= 1.05):
                cols.append(c)

    if cols:
        df = obs[cols].astype(float).copy()
        renamed = {}
        for c in cols:
            ck = canon_ct(c)
            renamed[c] = sc_ct_map.get(ck, safe_slug(c))
        df = df.rename(columns=renamed)
        # If multiple columns mapped to the same canonical name, sum them
        df = df.T.groupby(level=0).sum().T
        return df

    # Fallback: one-hot encode dominant cell_type column if proportions are absent
    for ct_col in ["cell_type_original", "cell_type"]:
        if ct_col in obs.columns:
            s = obs[ct_col].astype(str)
            valid = ~s.str.lower().isin(["unknown", "nan", ""])
            dummies = pd.get_dummies(s.where(valid), dtype=float)
            renamed = {c: sc_ct_map.get(canon_ct(c), safe_slug(c)) for c in dummies.columns}
            return dummies.rename(columns=renamed)

    raise ValueError("Could not detect cell-type abundance columns or cell_type labels in Visium obs.")


def get_spot_coordinates(adata: ad.AnnData) -> np.ndarray:
    if "spatial" in adata.obsm:
        coords = np.asarray(adata.obsm["spatial"], dtype=float)[:, :2]
        if np.isfinite(coords).all() and coords.shape[0] == adata.n_obs:
            return coords
    if {"array_row", "array_col"}.issubset(adata.obs.columns):
        r = adata.obs["array_row"].to_numpy(dtype=float)
        c = adata.obs["array_col"].to_numpy(dtype=float)
        # Convert Visium hexagonal grid indices to Euclidean coordinates
        return np.column_stack([r * np.sqrt(3.0), c])
    raise ValueError("Visium AnnData must contain obsm['spatial'] or obs['array_row', 'array_col'].")


def build_spatial_kernels(
    coords: np.ndarray,
    lambda_secreted: float,
    max_hops_secreted: float,
    contact_hop1_weight: float,
) -> tuple[sparse.csr_matrix, sparse.csr_matrix, sparse.csr_matrix, float]:
    """Build (W_A, W_contact, W_secreted, median_nn_dist) on in-tissue spots."""
    n = coords.shape[0]
    if n <= 1:
        eye = sparse.eye(n, format="csr", dtype=np.float32)
        return eye, eye, eye, 1.0

    tree = cKDTree(coords)
    dists_nn, _ = tree.query(coords, k=min(2, n))
    nn_d = dists_nn[:, 1] if dists_nn.shape[1] > 1 else np.ones(n)
    pos_nn = nn_d[nn_d > 0]
    d1 = float(np.median(pos_nn)) if pos_nn.size > 0 else 1.0

    max_r = max(1.35, float(max_hops_secreted)) * d1
    pairs = tree.query_pairs(r=max_r, output_type="ndarray")

    if pairs.size == 0:
        eye = sparse.eye(n, format="csr", dtype=np.float32)
        return eye, eye, eye, d1

    u = pairs[:, 0]
    v = pairs[:, 1]
    d_norm = np.linalg.norm(coords[u] - coords[v], axis=1) / d1

    # Symmetric off-diagonal edges
    row = np.concatenate([u, v, np.arange(n, dtype=np.int32)])
    col = np.concatenate([v, u, np.arange(n, dtype=np.int32)])
    d_all = np.concatenate([d_norm, d_norm, np.zeros(n, dtype=float)])

    # 1. Contact kernel: 1.0 at d=0, contact_hop1_weight for 1-hop (0 < d <= 1.35)
    w_contact = np.where(d_all == 0.0, 1.0, np.where(d_all <= 1.35, float(contact_hop1_weight), 0.0))
    W_contact = sparse.csr_matrix((w_contact.astype(np.float32), (row, col)), shape=(n, n))
    W_contact.eliminate_zeros()

    # 2. Strategy A co-localisation kernel: 1.0 at d=0, 0.5 for 1-hop (0 < d <= 1.35)
    w_coloc = np.where(d_all == 0.0, 1.0, np.where(d_all <= 1.35, 0.5, 0.0))
    W_coloc = sparse.csr_matrix((w_coloc.astype(np.float32), (row, col)), shape=(n, n))
    W_coloc.eliminate_zeros()

    # 3. Secreted distance-decay kernel: exp(-d / lambda) up to max_hops_secreted
    w_sec = np.where(d_all <= float(max_hops_secreted), np.exp(-d_all / float(lambda_secreted)), 0.0)
    W_secreted = sparse.csr_matrix((w_sec.astype(np.float32), (row, col)), shape=(n, n))
    W_secreted.eliminate_zeros()

    return W_coloc, W_contact, W_secreted, d1


def compute_kernel_prior_and_enrichment(
    M: np.ndarray,
    W: sparse.csr_matrix,
    prior_floor: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute abundance-normalised spatial cosine similarity C_W(A, B) in [prior_floor, 1.0]
    and observed-over-expected spatial enrichment E_W(A, B).
    """
    n_spots, n_ct = M.shape
    WM = W @ M  # (n_spots, n_ct)
    G = (M.T @ WM).astype(np.float64)
    G_sym = 0.5 * (G + G.T)

    diag = np.sqrt(np.maximum(np.diag(G_sym), 1e-30))
    denom = np.outer(diag, diag)
    cos_sim = np.divide(G_sym, denom, out=np.zeros_like(G_sym), where=denom > 0)
    cos_sim = np.clip(cos_sim, float(prior_floor), 1.0)
    np.fill_diagonal(cos_sim, 1.0)

    # Observed-over-expected enrichment ratio relative to spatially uniform marginals
    w_total = float(W.sum())
    mean_ab = M.mean(axis=0).astype(np.float64)
    expected = w_total * np.outer(mean_ab, mean_ab)
    enrichment = np.divide(G_sym, expected, out=np.ones_like(G_sym), where=expected > 1e-12)

    return cos_sim, enrichment


def extract_visium_lognorm(adata: ad.AnnData) -> tuple[sparse.csr_matrix, dict[str, int]]:
    """Return (X_spots_x_genes_lognorm_csr, symbol_to_col_idx)."""
    if "lognorm" in adata.layers:
        X = adata.layers["lognorm"]
        var_df = adata.var
    else:
        X_check = adata.X[: min(100, adata.n_obs)]
        arr = X_check.toarray() if sparse.issparse(X_check) else np.asarray(X_check)
        is_int = np.allclose(arr, np.round(arr))
        if (not is_int) and float(np.nanmax(arr)) <= 25.0:
            X = adata.X
            var_df = adata.var
        elif adata.raw is not None:
            X_raw = adata.raw.X
            var_df = adata.raw.var
            X_csr = X_raw.tocsr().astype(np.float32) if sparse.issparse(X_raw) else sparse.csr_matrix(X_raw, dtype=np.float32)
            lib = np.asarray(X_csr.sum(axis=1)).ravel()
            scale = np.divide(1e4, lib, out=np.zeros_like(lib, dtype=np.float32), where=lib > 0)
            X = (sparse.diags(scale) @ X_csr).tocsr()
            X.data = np.log1p(X.data)
        else:
            X_csr = adata.X.tocsr().astype(np.float32) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float32)
            lib = np.asarray(X_csr.sum(axis=1)).ravel()
            scale = np.divide(1e4, lib, out=np.zeros_like(lib, dtype=np.float32), where=lib > 0)
            X = (sparse.diags(scale) @ X_csr).tocsr()
            X.data = np.log1p(X.data)
            var_df = adata.var

    X_csr = X.tocsr().astype(np.float32) if sparse.issparse(X) else sparse.csr_matrix(X, dtype=np.float32)

    if "feature_name" in var_df.columns:
        symbols = var_df["feature_name"].astype(str).str.strip().values
    else:
        symbols = np.array([str(x).strip() for x in var_df.index], dtype=object)

    sym_to_idx: dict[str, int] = {}
    for idx, s in enumerate(symbols):
        if s and s != "nan" and s not in sym_to_idx:
            sym_to_idx[s] = idx

    return X_csr, sym_to_idx


def row_normalise_kernel(W: sparse.csr_matrix) -> sparse.csr_matrix:
    row_sums = np.asarray(W.sum(axis=1)).ravel()
    inv = np.divide(1.0, row_sums, out=np.zeros_like(row_sums, dtype=np.float32), where=row_sums > 0)
    return (sparse.diags(inv) @ W).tocsr()


def compute_slide_lr_support(
    X_csr: sparse.csr_matrix,
    sym_to_idx: dict[str, int],
    lr_df: pd.DataFrame,
    W_contact: sparse.csr_matrix,
    W_secreted: sparse.csr_matrix,
    n_perm: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """Compute Strategy D spot-neighbourhood bivariate LR co-expression per slide."""
    n_spots = X_csr.shape[0]
    all_complexes = pd.unique(pd.concat([lr_df["ligand"], lr_df["receptor"]], ignore_index=True))

    # Build dense spot vectors only for resolvable complexes
    cx_vecs: dict[str, np.ndarray] = {}
    for cx in all_complexes:
        parts = [p.strip() for p in str(cx).split("_") if p.strip()]
        if not parts or not all(p in sym_to_idx for p in parts):
            continue
        idxs = [sym_to_idx[p] for p in parts]
        sub_dense = X_csr[:, idxs].toarray().astype(np.float32)
        vec = sub_dense[:, 0] if len(idxs) == 1 else np.min(sub_dense, axis=1)
        if np.any(vec > 0):
            cx_vecs[str(cx)] = vec

    valid_mask = lr_df["ligand"].isin(cx_vecs) & lr_df["receptor"].isin(cx_vecs)
    keep_cols = ["ligand", "receptor", "annotation_primary_category"] + (["spatial_range"] if "spatial_range" in lr_df.columns else [])
    sub_lr = lr_df.loc[valid_mask, keep_cols].drop_duplicates(["ligand", "receptor"]).reset_index(drop=True)
    if sub_lr.empty:
        return pd.DataFrame(columns=["ligand", "receptor", "obs_coexpr", "z_spatial", "p_spatial", "q_spatial"])

    ligs = sorted(pd.unique(sub_lr["ligand"]))
    recs = sorted(pd.unique(sub_lr["receptor"]))
    lig_to_i = {l: i for i, l in enumerate(ligs)}
    rec_to_i = {r: i for i, r in enumerate(recs)}

    X_L = np.column_stack([cx_vecs[l] for l in ligs]).astype(np.float32)  # (n_spots, n_lig)
    X_R = np.column_stack([cx_vecs[r] for r in recs]).astype(np.float32)  # (n_spots, n_rec)

    W_c_norm = row_normalise_kernel(W_contact)
    W_s_norm = row_normalise_kernel(W_secreted)

    # Pre-smooth X_L for both kernels: (W_norm^T @ X_L) / n_spots
    WL_contact = (W_c_norm.T @ X_L).astype(np.float32) / float(n_spots)
    WL_secreted = (W_s_norm.T @ X_L).astype(np.float32) / float(n_spots)

    lig_code = sub_lr["ligand"].map(lig_to_i).to_numpy(dtype=np.int32)
    rec_code = sub_lr["receptor"].map(rec_to_i).to_numpy(dtype=np.int32)
    if "spatial_range" in sub_lr.columns:
        is_contact = sub_lr["spatial_range"].fillna("").astype(str).eq("contact").to_numpy()
    else:
        cats = sub_lr["annotation_primary_category"].fillna("").astype(str).to_numpy()
        is_contact = np.isin(cats, list(CONTACT_CATEGORIES))

    # Observed score per pair
    obs_c = np.sum(WL_contact[:, lig_code] * X_R[:, rec_code], axis=0, dtype=np.float64)
    obs_s = np.sum(WL_secreted[:, lig_code] * X_R[:, rec_code], axis=0, dtype=np.float64)
    obs = np.where(is_contact, obs_c, obs_s)

    n_pairs = len(sub_lr)
    mean_perm = np.zeros(n_pairs, dtype=np.float64)
    M2_perm = np.zeros(n_pairs, dtype=np.float64)

    for b in range(int(n_perm)):
        perm = rng.permutation(n_spots)
        X_R_perm = X_R[perm, :]
        # Matrix multiply (n_lig x n_spots) @ (n_spots x n_rec)
        mat_c = WL_contact.T @ X_R_perm
        mat_s = WL_secreted.T @ X_R_perm
        val_c = mat_c[lig_code, rec_code].astype(np.float64)
        val_s = mat_s[lig_code, rec_code].astype(np.float64)
        x = np.where(is_contact, val_c, val_s)

        delta = x - mean_perm
        mean_perm += delta / float(b + 1)
        M2_perm += delta * (x - mean_perm)

    sd = np.sqrt(M2_perm / max(1, int(n_perm) - 1)) + 1e-12
    z = (obs - mean_perm) / sd
    p = np.clip(norm.sf(z), 1e-300, 1.0)
    q = bh_fdr(p)

    out = sub_lr[["ligand", "receptor"]].copy()
    out["obs_coexpr"] = obs
    out["z_spatial"] = z
    out["p_spatial"] = p
    out["q_spatial"] = q
    return out


def main() -> None:
    args = parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    sc_ct_map = get_sc_celltypes(args.sc_h5ad, args.sc_celltype_col)
    lr_df = pd.read_csv(args.lr_db)
    lr_df["ligand"] = lr_df["ligand"].astype(str).str.strip()
    lr_df["receptor"] = lr_df["receptor"].astype(str).str.strip()
    if "annotation_primary_category" not in lr_df.columns:
        lr_df["annotation_primary_category"] = ""
    else:
        lr_df["annotation_primary_category"] = lr_df["annotation_primary_category"].fillna("").astype(str).str.strip()

    slide_paths = args.visium_h5ads
    if args.slide_ids and len(args.slide_ids) == len(slide_paths):
        slide_ids = list(args.slide_ids)
    else:
        slide_ids = [os.path.splitext(os.path.basename(p))[0] for p in slide_paths]

    rng = np.random.default_rng(int(args.perm_seed))

    prior_rows = []
    lr_slide_rows = []
    slide_summaries = []

    for slide_id, path in zip(slide_ids, slide_paths):
        print(f"▶ Processing Visium slide {slide_id}: {path}")
        adata = ad.read_h5ad(path)

        if "in_tissue" in adata.obs.columns:
            mask_tissue = (adata.obs["in_tissue"].astype(float) == 1.0).to_numpy()
            adata = adata[mask_tissue].copy()

        ab_df = extract_spot_abundances(adata, args.celltype_cols, sc_ct_map)
        valid_spots = (~ab_df.isna().any(axis=1)) & (ab_df.sum(axis=1) > 0)
        adata = adata[valid_spots.to_numpy()].copy()
        ab_df = ab_df.loc[valid_spots].copy()

        cts = list(ab_df.columns)
        M = np.clip(ab_df.to_numpy(dtype=np.float32), 0.0, None)
        coords = get_spot_coordinates(adata)

        W_A, W_contact, W_secreted, d1 = build_spatial_kernels(
            coords=coords,
            lambda_secreted=args.lambda_secreted,
            max_hops_secreted=args.max_hops_secreted,
            contact_hop1_weight=args.contact_hop1_weight,
        )

        P_A, E_A = compute_kernel_prior_and_enrichment(M, W_A, args.prior_floor)
        P_c, E_c = compute_kernel_prior_and_enrichment(M, W_contact, args.prior_floor)
        P_s, E_s = compute_kernel_prior_and_enrichment(M, W_secreted, args.prior_floor)

        for i, src in enumerate(cts):
            for j, trg in enumerate(cts):
                prior_rows.append({
                    "condition": args.condition,
                    "slide_id": slide_id,
                    "source": src,
                    "target": trg,
                    "prior_A": P_A[i, j],
                    "prior_contact": P_c[i, j],
                    "prior_secreted": P_s[i, j],
                    "prior_longrange": 1.0,
                    "enrichment_A": E_A[i, j],
                    "enrichment_contact": E_c[i, j],
                    "enrichment_secreted": E_s[i, j],
                })

        X_csr, sym_to_idx = extract_visium_lognorm(adata)
        lr_sup = compute_slide_lr_support(
            X_csr=X_csr,
            sym_to_idx=sym_to_idx,
            lr_df=lr_df,
            W_contact=W_contact,
            W_secreted=W_secreted,
            n_perm=args.n_perm,
            rng=rng,
        )
        if not lr_sup.empty:
            lr_sup["slide_id"] = slide_id
            lr_slide_rows.append(lr_sup)

        mean_props = ab_df.mean(axis=0).to_dict()
        summary_entry = {
            "condition": args.condition,
            "slide_id": slide_id,
            "n_spots_in_tissue": int(adata.n_obs),
            "n_genes": int(adata.n_vars),
            "median_nn_dist": d1,
            "n_lr_pairs_tested": int(len(lr_sup)),
            "n_lr_pairs_sig_p05": int((lr_sup["p_spatial"] <= args.p_threshold).sum()) if not lr_sup.empty else 0,
        }
        for k, v in mean_props.items():
            summary_entry[f"mean_prop_{k}"] = float(v)
        slide_summaries.append(summary_entry)

    # 1. Aggregate cell-type spatial priors across slides (median + IQR)
    prior_all = pd.DataFrame(prior_rows)
    def iqr(s: pd.Series) -> float:
        return float(s.quantile(0.75) - s.quantile(0.25))

    prior_agg = (
        prior_all.groupby(["condition", "source", "target"], as_index=False)
        .agg(
            prior_A=("prior_A", "median"),
            prior_A_iqr=("prior_A", iqr),
            prior_contact=("prior_contact", "median"),
            prior_contact_iqr=("prior_contact", iqr),
            prior_secreted=("prior_secreted", "median"),
            prior_secreted_iqr=("prior_secreted", iqr),
            prior_longrange=("prior_longrange", "median"),
            enrichment_A=("enrichment_A", "median"),
            enrichment_contact=("enrichment_contact", "median"),
            enrichment_secreted=("enrichment_secreted", "median"),
            n_slides=("slide_id", "nunique"),
        )
    )
    prior_path = os.path.join(args.out_dir, f"{args.condition}_spatial_prior_ct.csv")
    prior_agg.to_csv(prior_path, index=False)
    print(f"✔ Saved cell-type spatial priors: {prior_path} (rows={len(prior_agg):,})")

    # 2. Aggregate Strategy D LR support across slides
    n_slides_total = len(slide_paths)
    base_cols = ["ligand", "receptor", "annotation_primary_category"] + (["spatial_range"] if "spatial_range" in lr_df.columns else [])
    base_lr = lr_df[base_cols].drop_duplicates(subset=["ligand", "receptor"]).copy()
    if lr_slide_rows:
        lr_all = pd.concat(lr_slide_rows, ignore_index=True)
        lr_all["is_supported"] = (lr_all["p_spatial"] <= float(args.p_threshold)) & (lr_all["obs_coexpr"] > 0)
        lr_agg = (
            lr_all.groupby(["ligand", "receptor"], as_index=False)
            .agg(
                n_slides_expressed=("slide_id", "nunique"),
                n_slides_supported=("is_supported", "sum"),
                spatial_lr_median_z=("z_spatial", "median"),
                spatial_lr_iqr_z=("z_spatial", iqr),
                spatial_lr_median_p=("p_spatial", "median"),
                spatial_lr_median_q=("q_spatial", "median"),
            )
        )
        lr_agg["spatial_lr_support_frac"] = lr_agg["n_slides_supported"].astype(float) / float(n_slides_total)
        lr_out = base_lr.merge(lr_agg, on=["ligand", "receptor"], how="left")
    else:
        lr_out = base_lr.copy()
        lr_out["n_slides_expressed"] = 0
        lr_out["n_slides_supported"] = 0
        lr_out["spatial_lr_median_z"] = 0.0
        lr_out["spatial_lr_iqr_z"] = 0.0
        lr_out["spatial_lr_median_p"] = 1.0
        lr_out["spatial_lr_median_q"] = 1.0
        lr_out["spatial_lr_support_frac"] = 0.0

    lr_out["condition"] = args.condition
    lr_out["n_slides_total"] = n_slides_total
    lr_out["n_slides_expressed"] = lr_out["n_slides_expressed"].fillna(0).astype(int)
    lr_out["n_slides_supported"] = lr_out["n_slides_supported"].fillna(0).astype(int)
    lr_out["spatial_lr_support_frac"] = lr_out["spatial_lr_support_frac"].fillna(0.0)
    lr_out["spatial_lr_median_z"] = lr_out["spatial_lr_median_z"].fillna(0.0)
    lr_out["spatial_lr_iqr_z"] = lr_out["spatial_lr_iqr_z"].fillna(0.0)
    lr_out["spatial_lr_median_p"] = lr_out["spatial_lr_median_p"].fillna(1.0)
    lr_out["spatial_lr_median_q"] = lr_out["spatial_lr_median_q"].fillna(1.0)

    # Continuous Strategy D weight in [prior_floor, 1.0]
    z_clipped = np.clip(lr_out["spatial_lr_median_z"].to_numpy(dtype=float), -20.0, 20.0)
    sig_z = 1.0 / (1.0 + np.exp(-z_clipped))
    raw_w = 0.5 * lr_out["spatial_lr_support_frac"].to_numpy(dtype=float) + 0.5 * sig_z
    unexpressed = lr_out["n_slides_expressed"].to_numpy(dtype=int) == 0
    raw_w = np.where(unexpressed, float(args.prior_floor), raw_w)
    if "spatial_range" in lr_out.columns:
        is_long_or_intra = lr_out["spatial_range"].fillna("").astype(str).isin(["longrange", "intracellular"]).to_numpy()
    else:
        cats = lr_out["annotation_primary_category"].fillna("").astype(str).to_numpy()
        is_long_or_intra = np.isin(cats, list(LONGRANGE_CATEGORIES | {INTRACELLULAR_CATEGORY}))
    lr_out["spatial_lr_weight"] = np.where(
        is_long_or_intra,
        1.0,
        np.clip(raw_w, float(args.prior_floor), 1.0),
    )

    lr_path = os.path.join(args.out_dir, f"{args.condition}_spatial_support_lr.csv")
    lr_out.to_csv(lr_path, index=False)
    print(f"✔ Saved LR spatial support: {lr_path} (rows={len(lr_out):,})")

    # 3. Per-slide summary
    sum_df = pd.DataFrame(slide_summaries)
    sum_path = os.path.join(args.out_dir, f"{args.condition}_spatial_per_slide_summary.csv")
    sum_df.to_csv(sum_path, index=False)
    print(f"✔ Saved per-slide summary: {sum_path}")


if __name__ == "__main__":
    main()
