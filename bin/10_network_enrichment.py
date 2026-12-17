#!/usr/bin/env python3
"""Step 10 - Reactome pathways in each cell type's phuEGO network, for one condition or several, with an
optional test of which pathways differ between conditions.

Two ways to use it:
  * One condition (or several, each on its own): which Reactome pathways are over-represented in each cell type's
    network. Give --conditions; nothing else is needed.
  * Comparisons: put conditions in groups (--groups); the first condition of a group is its reference, unless
    --reference names another one of its conditions. Each other condition of the group is tested against it (and --pairs all tests every pair). With --normal-pair A B (two healthy
    conditions, e.g. two studies' controls), a change also has to be larger than the healthy-to-healthy difference.
  Without --groups, all --conditions form one group whose reference is the first condition.

Notebook (one condition):
    import importlib.util
    spec = importlib.util.spec_from_file_location("s10", "10_network_enrichment.py")
    s10 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s10)
    s10.main(["--net-root", "phuego/", "--conditions", "healthy", "--gmt", "Reactome_2022.gmt",
              "--relation", "ReactomePathwaysRelation.txt", "--uniprot-map", "uniprot_to_gene.tab",
              "--detection", "detection/", "--outdir", "enrichment/"])
Comparisons: add  "--conditions", "control", "ischemia", "fibrotic"  (first = reference), or several groups:
    "--groups", "MI=control,MI_ischaemic,MI_fibrotic", "CM=NF,DCM,HCM", "--normal-pair", "control", "NF"

Input layout (--net-root): <condition>/<mode>/<cell type>_..._seed_nodes.../ with pvalues.txt and
increased/<kde>/networks/module_net_nodes_attribute.csv. The cell type is the folder name up to "_seed_nodes", minus
the --strip-from-cell suffixes (e.g. _no_ST).

What it computes, per cell type x condition:
  * Universe = every protein phuEGO scores (the protein network it propagates on, from pvalues.txt), mapped to gene
    symbols. Nothing is filtered on expression.
  * Tested sets ("parts"): the whole network (module_net_nodes_attribute.csv), and the network proteins supported by
    each seed layer (pvalues.txt >= --layer-support of 1,000 random seed sets): CCC receptors, identity TFs, DEGs.
  * Enrichment = observed network proteins in the pathway vs expected under random sets matched on protein-network
    degree (10 degree bins; hypergeometric within bins). OR = (obs + .5) / (exp + .5); one-sided z -> p.
    BH FDR over pathways with >= --min-hits network proteins. score = log2(OR) x -log10(FDR), 0 when OR < 1.
  * Pathways with --min-size to --max-size genes in the universe; broad parents (> --umbrella sub-pathways) are not
    used as rows.

Rows (the chosen pathways; the same rows in every condition of a group; drawn only when there is nothing to compare):
  Each enriched pathway is put in the first of three themes it fits:
  * Identity: pathways enriched among the cell type's identity markers = the --n-markers genes most specific to it
    (detected in >= 25% of its cells in every condition of the group, ranked by its detection minus the mean detection
    of the other cell types, worst condition). Needs --detection; without it this theme stays empty.
  * Tissue interface: pathways under Extracellular matrix organization (R-HSA-1474244) or Cell-Cell communication
    (R-HSA-1500931) in the Reactome hierarchy (--relation; without it, gene-set containment).
  * Signalling: pathways under Signal Transduction (R-HSA-162582).
  Pathways fitting none are not rows (they stay in the _all table). Within a theme: pathways with FDR < --fdr and
  >= --min-hits network proteins in at least one condition of the group, ranked by mean score over the group; the top
  --rows-per-theme are kept, skipping any whose genes overlap a kept row by Jaccard > --max-jaccard. The first
  --main-rows of each theme are flagged in_main_panel (for a shorter figure).

Differential test (star), per group: reference x each other condition (--pairs all: every pair):
  * Only the genes in one network and not the other are used, within the universe:
                               in pathway   not in pathway
        reference-only genes        a             b
        condition-only genes        c             d
    Two-sided Fisher exact test; diff_OR = (a+.5)(d+.5)/((b+.5)(c+.5)), > 1 = more in the reference (direction down).
  * Tested: the pathways enriched (FDR < --fdr, >= --min-hits) in either network. BH over those with
    a + c >= --diff-min-hits, within the pair. Significant: q < --diff-q, diff_OR >= --diff-min-or (or <= 1 / it),
    and the same direction as the score difference.
  * With --normal-pair, the same test between the two healthy conditions: a pathway significant there gets no star
    (--normal-rule drop) or a flagged star (keep).
  * Genes in a phuEGO network are not independent and the tested pathways come from the same data: read q as a
    ranking of consistent differences, not an exact error rate. Small pathways rarely reach --diff-min-hits.
Comparison heatmaps: one per tested pair, with the --top-changed starred pathways of lowest q (ties: p, then the
larger diff_OR either way, then the name), those up in the condition first; the note gives how many are starred in all.
Groups with at least one comparison get these instead of the theme heatmaps.
Fold mark (kept in the tables, drawn in the theme heatmaps only with --show fold/both): score fold (max + 10) / (min + 10) >= --min-fold vs
the reference and, with --normal-pair, a score difference larger than the healthy-to-healthy difference.

Writes per cell type (--outdir/<cell>/), <group> = the group name (without --groups, the file names
have no group: <cell>_network_pathway_rows.tsv and so on):
  <cell>_network_pathways_all.tsv.gz        every pathway x condition x part
  <cell>_<group>_network_pathway_rows.tsv   rows: theme, order, in_main_panel, score / hits / FDR / OR per condition and
                                            part, star|<cond>, star_q|<cond>, star_diff_or|<cond>, star_normal|<cond>,
                                            mark|<cond>, normal_floor
  <cell>_<group>_diff_tests.tsv             every tested pathway and pair (a, b, c, d, diff_or, p, q, significant,
                                            direction, normal_pair_significant, star, fold_mark, in_rows, in_figure)
  <cell>_normal_pair_diff_tests.tsv         the healthy-to-healthy test (with --normal-pair)
  <cell>_<group>_identity_markers.tsv
  <cell>_<group>_<cond>_vs_<ref>_network_pathways_heatmap.{pdf,png}         per comparison: whole network
  <cell>_<group>_<cond>_vs_<ref>_network_pathways_layers_heatmap.{pdf,png}  per comparison: network and each layer
                                            (a short note instead of the heatmap, and no layers one, when none differs)
  <cell>_<group>_network_pathways_heatmap.{pdf,png}         without comparisons: the rows, whole network
  <cell>_<group>_network_pathways_layers_heatmap.{pdf,png}  without comparisons: the rows, network and each layer
and all_cell_types_network_pathway_rows.tsv, diff_test_summary.tsv. Heatmaps of one cell type share one colour scale.
"""
import argparse
import itertools
import re
import sys
import textwrap
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import fisher_exact, hypergeom, norm

LAYERS = {"CCC": "increased_receptor_layer", "TF": "increased_tf_layer", "DEG": "increased_other"}
PARTS = ["Full network", "CCC", "TF", "DEG"]
INTERFACE_TOPS = ["R-HSA-1474244", "R-HSA-1500931"]
SIGNAL_TOP = "R-HSA-162582"
# Direct sub-pathways of Signal Transduction (used only without the relation file)
SIGNAL_CHILDREN = ["R-HSA-9006934", "R-HSA-372790", "R-HSA-195721", "R-HSA-9006936", "R-HSA-157118", "R-HSA-5358351",
                   "R-HSA-5683057", "R-HSA-9006925", "R-HSA-9006931", "R-HSA-194315", "R-HSA-73887", "R-HSA-2028269",
                   "R-HSA-165159", "R-HSA-5362517", "R-HSA-2586552", "R-HSA-9006927", "R-HSA-4420097", "R-HSA-1489509",
                   "R-HSA-201681", "R-HSA-74751", "R-HSA-9614085", "R-HSA-1257604", "R-HSA-2219528", "R-HSA-187037",
                   "R-HSA-9006335", "R-HSA-8848021", "R-HSA-8853659", "R-HSA-5673001"]
THEMES = ["Identity", "Interface", "Signalling"]
REF_COLOUR = "#4a4a4a"
OKABE_ITO = ["#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#882255", "#117733"]
CMAP = "PuBu"                # colour-blind safe (lightness only), light = low
SHORT = [("Interactions", "interact."), ("Signaling By", "Signalling by"), ("Signaling", "signalling"),
         ("Extracellular Matrix", "ECM"), ("Non-integrin membrane-ECM", "Non-integrin ECM"), ("Regulation Of", "Reg. of"),
         ("Glycogen Breakdown (Glycogenolysis)", "Glycogenolysis"), ("Downstream", "Downstr."),
         ("Phosphorylation", "Phosph."), ("Transcription", "Transcr."), ("Activation Of", "Activation of"),
         ("Mediated", "mediated"), ("Integrin Cell Surface interact.", "Integrin cell surface"), (" Of ", " of "), (" And ", " and "),
         (" By ", " by "), (" In ", " in "), (" To ", " to "), (" The ", " the "), (" Through ", " through ")]


def clean(term):
    return re.sub(r"\s*R-HSA-\d+$", "", str(term)).strip()


def short_label(term, n=27):
    t = clean(term)
    for a, b in SHORT:
        t = t.replace(a, b)
    return t if len(t) <= n else t[:n - 1].rstrip() + "…"


def rid(term):
    m = re.search(r"R-HSA-\d+", str(term))
    return m.group(0) if m else None


def bh(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return p
    o = np.argsort(p, kind="stable"); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1); return out


# ----------------------------------------------------------------------------- inputs
def find_runs(root, conds, mode, kde, strip=()):
    """{(condition, cell type): run folder} for runs with a non-empty <kde> network and a pvalues.txt, and the number
    of runs whose <kde> network is empty."""
    runs, empty = {}, 0
    for cond in conds:
        base = root / cond / mode
        if not base.is_dir():
            print(f"  [runs] {base} not found", flush=True)
            continue
        for d in sorted(base.glob("*")):
            nodes = d / "increased" / kde / "networks" / "module_net_nodes_attribute.csv"
            if not nodes.exists():
                continue
            if not (d / "pvalues.txt").exists():
                print(f"  [runs] {cond}/{d.name}: no pvalues.txt, skipped", flush=True)
                continue
            with open(nodes) as fh:                      # phuEGO writes a file without columns when it finds no module
                header = fh.readline().strip().split(",")
            if "Protein" not in header:
                print(f"  [runs] {cond}/{d.name}: empty {kde} network, skipped", flush=True)
                empty += 1
                continue
            cell = d.name.split("_seed_nodes")[0]
            for suf in strip:
                cell = cell.removesuffix(suf)
            if (cond, cell) in runs:
                raise ValueError(f"{cond}: two runs for cell type {cell}: {runs[(cond, cell)].name} and {d.name}")
            runs[(cond, cell)] = d
    return runs, empty


def read_gmt(path):
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) > 2:
            out[f[0]] = {g for g in f[2:] if g}
    return out


def read_map(path):
    df = pd.read_csv(path, sep="\t", dtype=str, header=None).iloc[:, :2].dropna()
    df.columns = ["p", "g"]
    if not re.match(r"^[A-Z0-9]{6,10}(-\d+)?$", str(df.p.iloc[0])):
        df = df.iloc[1:]                                       # header row
    df["g"] = df.g.str.split(r"[ ;]").str[0]
    return dict(zip(df.p.str.strip(), df.g.str.strip()))


def read_degree(path):
    e = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1], dtype=str)
    return pd.concat([e[0], e[1]]).value_counts()


def read_detection(path, conds):
    """Genes x 'cond|cell' fractions. Accepts one table with 'cond|cell' columns, or a folder of
    detection_<cond>_allgenes.tsv.gz / detection_<cond>.tsv.gz (genes x cell types, or long: gene, cell_type, fraction).
    Columns named rest_* (detection outside a cell type) are not cell types and are left out."""
    path = Path(path)
    if path.is_file():
        det = pd.read_csv(path, sep="\t", index_col=0)
        if not any("|" in c for c in det.columns):
            raise ValueError(f"{path}: expected columns 'condition|cell_type'; got {list(det.columns)[:6]}")
        det = det[[c for c in det.columns if not c.split("|", 1)[1].startswith("rest_")]]
        return det[~det.index.duplicated()]
    frames = []
    for cond in conds:
        hits = sorted(path.glob(f"detection_{cond}_allgenes.tsv*")) or sorted(path.glob(f"detection_{cond}.tsv*"))
        if not hits:
            print(f"  [detection] none for {cond} in {path}", flush=True)
            continue
        d = pd.read_csv(hits[0], sep="\t")
        low = {c.lower(): c for c in d.columns}
        if {"gene", "cell_type"} <= set(low) and len(d.columns) <= 6:
            val = next((low[k] for k in ("frac", "fraction", "detected", "pct", "frac_detected", "detection") if k in low), None)
            if val is None:
                raise ValueError(f"{hits[0]}: long format without a fraction column: {list(d.columns)}")
            d = d.pivot_table(index=low["gene"], columns=low["cell_type"], values=val)
        else:
            d = d.set_index(d.columns[0])
        d = d[[c for c in d.columns if not str(c).startswith("rest_")]].apply(pd.to_numeric, errors="coerce")
        d = d[~d.index.duplicated()]
        if d.max().max() > 1.5:
            d = d / 100.0                                     # percentages
        d.columns = [f"{cond}|{c}" for c in d.columns]
        frames.append(d)
    if not frames:
        raise FileNotFoundError(f"no detection tables in {path}; pass --detection FILE")
    return pd.concat(frames, axis=1)


def identity_markers(det, cell, conds, n=200, min_own=.25):
    """The n genes most specific to the cell type: detected in >= min_own of it in every condition, ranked by the
    smallest (over conditions) gap between its detection and the mean detection of the other cell types.
    The mean, not the maximum, so sister cell types (FB / Act_FB, capillary / arterial EC) keep their lineage genes."""
    cols = defaultdict(list)
    for c in det.columns:
        cols[c.split("|", 1)[0]].append(c)
    use = [c for c in conds if f"{c}|{cell}" in det.columns]
    if not use:
        return [], "cell type not in the detection table"
    spec, own_min = [], []
    for c in use:
        own = det[f"{c}|{cell}"].fillna(0)
        others = [x for x in cols[c] if x != f"{c}|{cell}"]
        other = det[others].mean(axis=1).fillna(0) if others else pd.Series(0.0, index=det.index)
        spec.append(own - other); own_min.append(own)
    s = pd.concat(spec, axis=1).min(axis=1); o = pd.concat(own_min, axis=1).min(axis=1)
    s = s[(o >= min_own) & (s > 0)]
    s = s.loc[sorted(s.index, key=lambda g: (-s[g], g))]       # ties by name, so the cut is reproducible
    genes = list(s.index[:n])
    return genes, (f"{len(genes)} most specific genes: detected in >= {min_own:.0%} of {cell} in all {len(use)} conditions, "
                   f"ranked by detection minus the mean of the other cell types (worst condition)")


# ----------------------------------------------------------------------------- hierarchy
def hierarchy(relation, gs):
    """Return (descendants: rid -> set of rids, from_file: bool)."""
    ids = {rid(t): t for t in gs if rid(t)}
    if relation and Path(relation).exists():
        rel = pd.read_csv(relation, sep="\t", header=None, dtype=str, usecols=[0, 1])
        rel = rel[rel[0].str.startswith("R-HSA") & rel[1].str.startswith("R-HSA")]
        kids = defaultdict(set)
        for a, b in zip(rel[0].str.strip(), rel[1].str.strip()):
            kids[a].add(b)

        def walk(node):
            stack, seen = [node], set()
            while stack:
                for k in kids.get(stack.pop(), ()):
                    if k not in seen:
                        seen.add(k); stack.append(k)
            return seen
        return {node: walk(node) for node in set(kids) | set(ids)}, True
    print(f"  [hierarchy] {relation} not found: using gene-set containment", flush=True)
    sets = {i: gs[t] for i, t in ids.items()}
    desc = {i: {j for j, t in sets.items() if j != i and t and t <= s} for i, s in sets.items()}
    sig = set()
    for c in SIGNAL_CHILDREN:
        if c in sets:
            sig |= {c} | desc[c]
    desc[SIGNAL_TOP] = sig
    return desc, False


# ----------------------------------------------------------------------------- enrichment
def enrich_run(run, kde, u2g, degree, gs, names, min_hits, smin, smax, support, nbins=10):
    pv = pd.read_csv(run / "pvalues.txt", sep="\t", index_col=0)
    pv = pv[~pv.index.duplicated()]
    pv.index = pv.index.astype(str)
    nodes = pd.read_csv(run / "increased" / kde / "networks" / "module_net_nodes_attribute.csv")
    U = [p for p in pv.index if p in u2g]
    g = np.array([u2g[p] for p in U]); gi = defaultdict(list)
    for i, x in enumerate(g):
        gi[x].append(i)
    r_, c_ = [], []
    for j, s in enumerate(names):
        for x in gs[s]:
            for i in gi.get(x, ()):
                r_.append(i); c_.append(j)
    M = sparse.csc_matrix((np.ones(len(r_)), (r_, c_)), shape=(len(U), len(names)))
    M.data[:] = 1
    n = np.asarray(M.sum(0)).ravel()
    deg = np.log10(degree.reindex(U).fillna(1).values.astype(float))
    b = np.asarray(pd.qcut(deg, nbins, labels=False, duplicates="drop"), dtype=int)
    B = sparse.csr_matrix((np.ones(len(U)), (np.arange(len(U)), b)), shape=(len(U), b.max() + 1))
    Nb = np.asarray(B.sum(0)).ravel(); nb = (B.T @ M).toarray()
    innet = np.isin(U, nodes.Protein.astype(str).values)
    X = {"Full network": innet}
    for part, col in LAYERS.items():
        X[part] = innet & (pv.loc[U, col].values >= support) if col in pv.columns else np.zeros(len(U), bool)
    keep = (n >= smin) & (n <= smax)
    frames = []
    for part, x in X.items():
        x = x.astype(float); p = (B.T @ x) / Nb
        obs = M.T @ x; exp = nb.T @ p
        var = (nb.T * (p * (1 - p))[None, :] * ((Nb[None, :] - nb.T) / np.maximum(Nb - 1, 1)[None, :])).sum(1)
        z = np.where(var > 0, (obs - exp) / np.sqrt(np.maximum(var, 1e-12)), 0.0)
        d = pd.DataFrame(dict(part=part, term=names, n=n, hits=obs, expected=exp, odds_ratio=(obs + .5) / (exp + .5), z=z))
        d = d[keep].copy()
        d["p"] = norm.sf(d.z)
        d["fdr"] = 1.0
        m = d.hits >= min_hits
        d.loc[m, "fdr"] = bh(d.loc[m, "p"].values)
        d["score"] = np.log2(d.odds_ratio).clip(lower=0) * -np.log10(d.fdr.clip(lower=1e-300))
        d["n_part"] = int(x.sum())
        frames.append(d)
    return pd.concat(frames, ignore_index=True), set(g), int(innet.sum()), set(g[innet])


def marker_pathways(markers, universe, gs, names, fdr=.05, min_hits=3):
    mk = set(markers) & universe; N = len(universe); rows = []
    for t in names:
        s = gs[t] & universe; k = len(s & mk)
        if k:
            rows.append((t, k, len(s), hypergeom.sf(k - 1, N, len(s), len(mk))))
    d = pd.DataFrame(rows, columns=["term", "marker_hits", "n", "p"])
    if d.empty:
        return set(), d
    d["fdr"] = bh(d.p.values)
    return set(d.term[(d.fdr < fdr) & (d.marker_hits >= min_hits)]), d


def pick_rows(full, gs, universe, theme_of, args, conds):
    """full: Full-network rows of one cell type; only the arm's conditions are used."""
    full = full[full.condition.isin(conds)]
    S = full.pivot_table(index="term", columns="condition", values="score").reindex(columns=conds)
    sig = full[(full.fdr < args.fdr) & (full.hits >= args.min_hits)].groupby("term").size()
    cand = S.loc[S.index.isin(sig.index)].fillna(0).mean(axis=1)
    cand = cand.loc[sorted(cand.index, key=lambda t: (-cand[t], t))]     # ties by name: reproducible
    want = {"Identity": args.n_identity, "Interface": args.n_interface, "Signalling": args.n_signalling}
    kept, rows = [], []

    def jac(a, b):
        a, b = gs[a] & universe, gs[b] & universe
        return len(a & b) / max(len(a | b), 1)
    for theme in THEMES:
        k = 0
        for term in cand.index:
            if theme_of.get(term) != theme or term in kept:
                continue
            if any(jac(term, t) > args.max_jaccard for t in kept):
                continue
            kept.append(term); rows.append((theme, term, cand[term])); k += 1
            if k == want[theme]:
                break
    return rows


def marks(S, cond, ref, min_fold, floor_pair=None):
    """'up' / 'down' where cond's score differs from ref's by a fold (max + 10) / (min + 10) >= min_fold and, with
    floor_pair = (A, B), by more than |score(A) - score(B)|."""
    if cond not in S or ref not in S:
        return {}
    out = {}
    for t in S.index:
        a, b = S.at[t, ref], S.at[t, cond]
        if np.isnan(a) or np.isnan(b):
            continue
        lim = 0.0
        if floor_pair and all(c in S for c in floor_pair):
            fa, fb = S.at[t, floor_pair[0]], S.at[t, floor_pair[1]]
            if not (np.isnan(fa) or np.isnan(fb)):
                lim = abs(fa - fb)
        d = b - a
        if abs(d) > lim and (max(a, b) + 10) / (min(a, b) + 10) >= min_fold:
            out[t] = "up" if d > 0 else "down"
    return out


# ----------------------------------------------------------------------------- differential test
def diff_test(full, net_genes, universe, gs, ref, cond, args):
    """Fisher test on the genes found in only one of the two networks (see the module docstring)."""
    if ref == cond:
        raise ValueError(f"differential test of {ref} against itself")
    f = full[full.condition.isin([ref, cond])]
    tested = sorted(set(f.term[(f.fdr < args.fdr) & (f.hits >= args.min_hits)]))
    S = f.pivot_table(index="term", columns="condition", values="score")
    R, C = net_genes[ref] & universe, net_genes[cond] & universe
    ro, co = R - C, C - R
    rows = []
    for t in tested:
        g = gs[t] & universe
        a, c = len(ro & g), len(co & g); b, d = len(ro) - a, len(co) - c
        p = fisher_exact([[a, b], [c, d]], alternative="two-sided")[1] if ro and co else 1.0
        rows.append((t, a, b, c, d, (a + .5) * (d + .5) / ((b + .5) * (c + .5)), p,
                     S.at[t, ref] if ref in S else np.nan, S.at[t, cond] if cond in S else np.nan))
    df = pd.DataFrame(rows, columns=["term", "a_ref_only_hits", "b_ref_only_rest", "c_cond_only_hits",
                                     "d_cond_only_rest", "diff_or", "p", "score_ref", "score_cond"])
    df.insert(0, "condition", cond); df.insert(0, "reference", ref)
    df["q"] = np.nan
    m = (df.a_ref_only_hits + df.c_cond_only_hits) >= args.diff_min_hits
    df.loc[m, "q"] = bh(df.loc[m, "p"].values)
    eff = (df.diff_or >= args.diff_min_or) | (df.diff_or <= 1 / args.diff_min_or)
    agree = np.sign(np.log(df.diff_or)) == np.sign(df.score_ref.fillna(0) - df.score_cond.fillna(0))
    df["significant"] = (df.q < args.diff_q) & eff & m & agree
    df["direction"] = np.where(df.diff_or > 1, "down", "up")          # down = less in the condition than the reference
    df["n_ref_only"], df["n_cond_only"] = len(ro), len(co)
    return df


# ----------------------------------------------------------------------------- figures
def wrap_label(text, width=46):
    """Full pathway name on at most two lines (no truncation unless a name needs more than two lines)."""
    lines = textwrap.wrap(clean(text), width)
    if len(lines) > 2:
        lines = [lines[0], " ".join(lines[1:])]
    return "\n".join(lines)


def rank_changed(dt, top):
    """The starred pathways of one comparison, most significant first (q, then p, then the larger diff_OR either
    way, then the name), and the first `top` of them."""
    st = dt[dt.star != ""].copy()
    st["_size"] = -np.abs(np.log(st.diff_or))
    st = st.sort_values(["q", "p", "_size", "term"], kind="stable").drop(columns="_size")
    return st, st.head(top)


def comparison_rows(shown, allr, ref, cond):
    """Rows of a comparison heatmap: the shown pathways, those up in the condition first, each block in rank order."""
    shown = pd.concat([shown[shown.star == "up"], shown[shown.star == "down"]])
    tab = pd.DataFrame({"theme": shown.star.values, "term": shown.term.values})
    for part in PARTS:
        sub = allr[allr.part == part]
        for col in ("score", "hits"):
            P = sub.pivot_table(index="term", columns="condition", values=col)
            for c in (ref, cond):
                tab[f"{col}|{part}|{c}"] = tab.term.map(P[c]) if c in P else np.nan
    for col in ("q", "diff_or", "a_ref_only_hits", "c_cond_only_hits"):
        tab[col] = shown[col].values
    return tab


def no_change_figure(out_stem, title, text):
    body = textwrap.fill(text, 80)
    h = .75 + .17 * (body.count("\n") + 1)                  # inches: title, gap, then the text
    fig = plt.figure(figsize=(6.0, h))
    fig.text(.02, 1 - .15 / h, title, fontsize=10.5, weight="bold", va="top", linespacing=1.15)
    fig.text(.02, 1 - .55 / h, body, fontsize=8.5, color="#444444", va="top", linespacing=1.15)
    for ext in ("pdf", "png"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300 if ext == "png" else None,
                    **({"metadata": {"CreationDate": None}} if ext == "pdf" else {}))
    plt.close(fig)


def heatmap(rows_tab, cell, out_stem, conds, group, names, colours, parts=("Full network",), cap=None, show="star",
            star_note="", fold_note="", title=None, note=None, right=None, right_head="", block_labels=True):
    """Every row of the table (all themes), full pathway names, colour-blind-safe scale (PuBu: lightness only,
    light = low). show: star (test), fold (score fold marks) or both. Rows are drawn in blocks of the same 'theme'
    (labelled when block_labels); right: one text per row, drawn right of the grid under the header right_head."""
    terms = list(rows_tab.term); themes = list(rows_tab.theme)
    cols = [(c, p) for c in conds for p in parts]
    M = np.array([[rows_tab.loc[rows_tab.term == t, f"score|{p}|{c}"].iloc[0] if f"score|{p}|{c}" in rows_tab else np.nan
                   for c, p in cols] for t in terms], float)
    H = np.array([[rows_tab.loc[rows_tab.term == t, f"hits|{p}|{c}"].iloc[0] if f"hits|{p}|{c}" in rows_tab else np.nan
                   for c, p in cols] for t in terms], float)
    cap = cap or nice_cap(np.nanmax(M) if np.isfinite(M).any() else 1)
    wide = len(parts) > 1
    labels = [wrap_label(t) for t in terms]
    two = any("\n" in l for l in labels)
    fs_lab, fs_cell, fs_head = 9, 8.5, 9.5
    label_w = max(len(x) for l in labels for x in l.split("\n")) * .074 + .15
    theme_w = .32
    cw = .4 if wide else .66
    rh = .38 if two else .26
    top, bottom = (1.2 if wide else 1.0), 1.45
    gw = cw * len(cols)
    right_w = (max(len(x) for x in list(right) + right_head.split("\n")) * .062 + .3) if right else 0
    w = max(theme_w + label_w + gw + right_w + .25, 5.0); h = top + bottom + rh * len(terms)
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([(theme_w + label_w) / w, bottom / h, gw / w, rh * len(terms) / h])
    cm = plt.get_cmap(CMAP)
    ax.imshow(np.ma.masked_invalid(np.clip(M, 0, cap)), cmap=cm, vmin=0, vmax=cap, aspect="auto")
    for r in range(len(terms)):
        for c, (cond, part) in enumerate(cols):
            v = M[r, c]
            if np.isnan(v):
                ax.text(c, r, "–", ha="center", va="center", fontsize=fs_cell, color="#8a8a8a")
                continue
            ink = "white" if v > .55 * cap else "#111111"
            txt = f"{H[r, c]:.0f}" if wide else f"{v:.0f}"
            ax.text(c, r, txt, ha="center", va="center", fontsize=fs_cell, color="white" if v > .55 * cap else "#1a1a1a")
            if part != "Full network":
                continue
            st = rows_tab.iloc[r].get(f"star|{cond}", "")
            mk = rows_tab.iloc[r].get(f"mark|{cond}", "")
            has_star = show in ("star", "both") and st in ("up", "down")
            if show in ("fold", "both") and mk in ("up", "down"):
                ax.text(c + (.3 if has_star else .46), r - .2, "\u25b2" if mk == "up" else "\u25bc", ha="right",
                        va="center", fontsize=7, color=ink)
            if has_star:                                   # a marker, not a text glyph: not every font has a star
                ax.plot([c + .36], [r - .2], marker="*", ms=8, color=ink, mew=0)
    ax.set_yticks(range(len(terms)), labels, fontsize=fs_lab, linespacing=1.0)
    ax.xaxis.tick_top()                                    # before styling: the top labels are other objects
    if wide:
        ax.set_xticks(range(len(cols)), [p.replace("Full network", "Full") for _, p in cols], fontsize=8)
        for i, cond in enumerate(conds):
            ax.text(i * len(parts) + (len(parts) - 1) / 2, -1.3, names[cond].replace("\n", " "),
                    ha="center", va="bottom", fontsize=fs_head, color=colours[cond], clip_on=False, weight="bold")
            if i:
                ax.axvline(i * len(parts) - .5, color="white", lw=3)
    else:
        ax.set_xticks(range(len(cols)), [names[c] for c, _ in cols], fontsize=fs_head)
        for tick, (c, _) in zip(ax.xaxis.get_major_ticks(), cols):
            for lbl in (tick.label1, tick.label2):
                lbl.set_color(colours[c]); lbl.set_fontweight("bold")
    ax.tick_params(length=0, pad=3)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True); ax.set_yticks(np.arange(-.5, len(terms)), minor=True)
    ax.grid(which="minor", color="white", lw=1); ax.tick_params(which="minor", length=0)
    k = 0
    for th in dict.fromkeys(themes):                       # blocks in the order of the rows
        n_ = themes.count(th)
        if k:
            ax.axhline(k - .5, color="white", lw=4)
        if block_labels:
            ax.annotate(th, xy=(-(label_w + theme_w * .45) / gw, k + (n_ - 1) / 2), xycoords=("axes fraction", "data"),
                        rotation=90, ha="center", va="center", fontsize=8.5, color="#555555", weight="bold",
                        annotation_clip=False)
        k += n_
    if right:
        x0 = len(cols) - .5 + .15 / cw                      # .15 inch right of the grid
        for r, txt in enumerate(right):
            ax.text(x0, r, txt, ha="left", va="center", fontsize=fs_cell, color="#1a1a1a", clip_on=False)
        ax.text(x0, -.6, right_head, ha="left", va="bottom", fontsize=8, color="#555555", clip_on=False,
                linespacing=1.1)
    cax = fig.add_axes([(theme_w + label_w) / w, 1.2 / h, min(2.0, gw) / w, .08 / h])
    cb = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(0, cap), cm), cax=cax, orientation="horizontal")
    step = next((st for st in (1, 2, 5, 10, 20, 25, 50, 100, 150, 200, 250, 500) if cap / st <= 4 and abs(cap / st - round(cap / st)) < 1e-9), cap / 2)
    cb.set_ticks(np.arange(0, cap + step * .01, step))     # scale ends at the largest score shown: nothing is clipped
    cb.ax.tick_params(labelsize=8, length=2, pad=1); cb.outline.set_visible(False)
    cb.set_label("log2(OR) × −log10(FDR)", fontsize=8.5, labelpad=2)
    parts_note = ([note] if note else []) + ["number = network proteins in the pathway" if wide else "number = score"]
    if show in ("star", "both") and star_note:
        parts_note.append(f"★ {star_note}")
    if show in ("fold", "both") and fold_note:
        parts_note.append(f"▲/▼ {fold_note}")
    parts_note.append("same colour scale on every page of this cell type")
    width = max(40, int(w * 72 / (8 * .55)) - 4)              # characters that fit at 8 pt
    note = textwrap.fill("; ".join(parts_note), width)
    fig.text(.012, .1 / h, note, fontsize=8, color="#444444", va="bottom", linespacing=1.15)
    grp = "" if group == "all" else f" ({group})"
    title = title or (f"{cell.replace('_', ' ')}{grp}\npathways in the phuEGO network and its layers" if wide else
                      f"{cell.replace('_', ' ')}{grp}\npathways enriched in the phuEGO network")
    fig.text(.012, 1 - .1 / h, title, fontsize=10.5, weight="bold", va="top", linespacing=1.15)
    for ext in ("pdf", "png"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300 if ext == "png" else None,
                    **({"metadata": {"CreationDate": None}} if ext == "pdf" else {}))
    plt.close(fig)


def nice_cap(v):
    for c in (5, 10, 20, 25, 50, 75, 100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 750, 1000):
        if v <= c:
            return float(c)
    return float(np.ceil(v / 500) * 500)


# ----------------------------------------------------------------------------- main
def _keyvals(items, what):
    out = {}
    for it in items or []:
        if "=" not in it:
            raise SystemExit(f"--{what}: expected KEY=VALUE, got {it!r}")
        k, v = it.split("=", 1)
        out[k.strip()] = v
    return out


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    io = ap.add_argument_group("input / output")
    io.add_argument("--net-root", type=Path, required=True, help="phuEGO runs: <condition>/<mode>/<cell>_..._seed_nodes.../")
    io.add_argument("--mode", default="global", help="folder under each condition (default global)")
    io.add_argument("--kde", default="KDE_optimal", help="network cutoff folder")
    io.add_argument("--strip-from-cell", nargs="*", default=[], metavar="SUFFIX",
                    help="suffixes removed from the cell-type names of the run folders (e.g. _no_ST)")
    io.add_argument("--conditions", nargs="+", required=True, help="condition folders, in the order of the figures")
    io.add_argument("--gmt", type=Path, required=True, help="Reactome GMT whose term names end in their R-HSA ID (Enrichr Reactome_2022)")
    io.add_argument("--relation", type=Path, default=None, help="ReactomePathwaysRelation.txt (parent, child); optional")
    io.add_argument("--uniprot-map", type=Path, required=True, help="UniProt accession -> gene symbol, two columns")
    io.add_argument("--ppi", type=Path, default=None,
                    help="protein network edge list for degree matching (default: support_shadow/networks/*_raw.txt of a run)")
    io.add_argument("--detection", type=Path, default=None,
                    help="'condition|cell' table, or folder of detection_<condition>[_allgenes].tsv.gz; without it the "
                         "identity theme stays empty")
    io.add_argument("--outdir", type=Path, required=True)
    io.add_argument("--cell-types", nargs="+", default=["all"])
    cmp_ = ap.add_argument_group("comparisons")
    cmp_.add_argument("--groups", nargs="*", default=[], metavar="NAME=C1,C2,...",
                      help="groups analysed separately (rows, markers, tests); first condition = reference. "
                           "Default: one group 'all' = --conditions")
    cmp_.add_argument("--reference", default=None, metavar="COND",
                      help="reference of the groups that contain it, wherever it stands in the order of the figures "
                           "(default: the first condition of each group)")
    cmp_.add_argument("--normal-pair", nargs=2, default=None, metavar=("A", "B"),
                      help="two healthy conditions: changes must exceed their difference (test and fold marks)")
    cmp_.add_argument("--pairs", choices=["reference", "all"], default="reference",
                      help="test each condition against the group reference, or every pair of the group")
    cmp_.add_argument("--no-diff", action="store_true", help="skip the differential test")
    cmp_.add_argument("--diff-min-hits", type=int, default=5, help="a + c needed to enter BH")
    cmp_.add_argument("--diff-q", type=float, default=.05)
    cmp_.add_argument("--diff-min-or", type=float, default=1.5, help="diff_OR needed either way (1 = direction only)")
    cmp_.add_argument("--normal-rule", choices=["drop", "keep"], default="drop",
                      help="pathways that also differ within --normal-pair: no star (drop) or star + flag (keep)")
    cmp_.add_argument("--min-fold", type=float, default=1.5, help="fold mark threshold")
    st = ap.add_argument_group("enrichment and rows")
    st.add_argument("--layer-support", type=int, default=950)
    st.add_argument("--fdr", type=float, default=.05, help="FDR below which a pathway counts as enriched")
    st.add_argument("--min-hits", type=int, default=3)
    st.add_argument("--min-size", type=int, default=10)
    st.add_argument("--max-size", type=int, default=300)
    st.add_argument("--umbrella", type=int, default=30, help="pathways with more sub-pathways are not used as rows")
    st.add_argument("--rows-per-theme", type=int, default=6)
    st.add_argument("--main-rows", type=int, nargs=3, default=[4, 4, 5], metavar=("IDENTITY", "INTERFACE", "SIGNALLING"),
                    help="first rows of each theme flagged in_main_panel")
    st.add_argument("--max-jaccard", type=float, default=.6)
    st.add_argument("--n-markers", type=int, default=200)
    fg = ap.add_argument_group("figures")
    fg.add_argument("--top-changed", type=int, default=10,
                    help="pathways drawn in each comparison's heatmap: the starred ones with the lowest q")
    fg.add_argument("--show", choices=["star", "fold", "both", "none"], default="star",
                    help="marks drawn in the theme heatmaps (runs without comparisons)")
    fg.add_argument("--colours", nargs="*", default=[], metavar="COND=#hex", help="condition colours (default: Okabe-Ito, "
                    "references dark grey)")
    fg.add_argument("--names", nargs="*", default=[], metavar="COND=Label", help="condition labels in the figures (\\n = new line)")
    fg.add_argument("--no-figures", action="store_true")
    a = ap.parse_args(argv)
    a.n_identity = a.n_interface = a.n_signalling = a.rows_per_theme
    if len(set(a.conditions)) != len(a.conditions):
        ap.error(f"--conditions lists a condition twice: {a.conditions}")
    groups = {}
    for g in a.groups:
        if "=" not in g:
            ap.error(f"--groups: expected NAME=C1,C2,..., got {g!r}")
        name, cs = g.split("=", 1)
        cs = [c.strip() for c in cs.split(",") if c.strip()]
        if not cs or len(set(cs)) != len(cs) or not set(cs) <= set(a.conditions):
            ap.error(f"--groups {g}: conditions must be listed once each and be among --conditions")
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", name) or name in groups:
            ap.error(f"--groups: bad or repeated group name {name!r}")
        groups[name] = cs
    a.group_map = groups or {"all": list(a.conditions)}
    if a.reference is not None and a.reference not in a.conditions:
        ap.error(f"--reference {a.reference} is not among --conditions {a.conditions}")
    a.group_ref = {g: a.reference if a.reference in cs else cs[0] for g, cs in a.group_map.items()}
    if a.normal_pair and (len(set(a.normal_pair)) != 2 or not set(a.normal_pair) <= set(a.conditions)):
        ap.error(f"--normal-pair takes two different conditions among --conditions; got {a.normal_pair}")
    if a.diff_min_hits < 1 or a.diff_min_or < 1 or not 0 < a.diff_q <= 1:
        ap.error("--diff-min-hits and --diff-min-or must be >= 1, --diff-q in (0, 1]")
    if a.top_changed < 1:
        ap.error("--top-changed must be >= 1")
    a.colour_map = _keyvals(a.colours, "colours")
    a.name_map = {k: v.replace("\\n", "\n") for k, v in _keyvals(a.names, "names").items()}
    return a


def condition_style(args):
    refs = {args.group_ref[g] for g, cs in args.group_map.items() if len(cs) > 1}
    colours, i = {}, 0
    for c in args.conditions:
        if c in args.colour_map:
            colours[c] = args.colour_map[c]
        elif c in refs:
            colours[c] = REF_COLOUR
        else:
            colours[c] = OKABE_ITO[i % len(OKABE_ITO)]; i += 1
    names = {c: args.name_map.get(c, "\n".join(textwrap.wrap(c.replace("_", " "), 10)) or c) for c in args.conditions}
    return colours, names


def main(argv=None):
    args = parse_args(argv)
    conds_all = list(args.conditions)
    runs, empty = find_runs(args.net_root, conds_all, args.mode, args.kde, args.strip_from_cell)
    if not runs and empty:
        args.outdir.mkdir(parents=True, exist_ok=True)
        print(f"[runs] every {args.kde} network is empty; nothing to compare", flush=True)
        return
    if not runs:
        sys.exit(f"no phuEGO runs with a {args.kde} network under {args.net_root}/<condition>/{args.mode}")
    cells = sorted({c for _, c in runs}) if args.cell_types == ["all"] else args.cell_types
    normal = tuple(args.normal_pair) if args.normal_pair else None
    print(f"[runs] {len(runs)} runs, {len(cells)} cell types", flush=True)
    print("[groups] " + " | ".join(f"{g}: " + ", ".join(c + (" (reference)" if c == args.group_ref[g] and len(cs) > 1 else "")
                                                              for c in cs) for g, cs in args.group_map.items())
          + (f" | normal pair: {normal[0]} vs {normal[1]}" if normal else " | no normal pair: changes are not checked "
             "against healthy-to-healthy variation"), flush=True)
    gs = read_gmt(args.gmt)
    names = list(gs)
    if not any(rid(t) for t in names):
        sys.exit(f"{args.gmt}: no term name carries an R-HSA ID; the themes need Reactome IDs (e.g. Enrichr's Reactome_2022)")
    u2g = read_map(args.uniprot_map)
    ppi = args.ppi or next((p for d in runs.values() for p in sorted((d / "support_shadow" / "networks").glob("*_raw.txt"))), None)
    if ppi is None:
        sys.exit("no protein network found under the runs' support_shadow/networks/; pass --ppi")
    degree = read_degree(ppi)
    det = None
    if args.detection is not None:
        det = read_detection(args.detection, conds_all)
    else:
        print("  [detection] no --detection: the identity theme stays empty", flush=True)
    desc, from_file = hierarchy(args.relation, gs)
    rid_term = {rid(t): t for t in names if rid(t)}
    umbrella = {t for t in names if rid(t) and len(desc.get(rid(t), ())) > args.umbrella}
    interface = {rid_term[i] for top in INTERFACE_TOPS for i in desc.get(top, set()) | {top} if i in rid_term}
    signalling = {rid_term[i] for i in desc.get(SIGNAL_TOP, set()) if i in rid_term}
    print(f"[gmt] {len(names)} pathways | hierarchy from {'file' if from_file else 'gene-set containment'} | "
          f"interface {len(interface)}, signalling {len(signalling)}, broad parents {len(umbrella)}", flush=True)
    colours, cnames = condition_style(args)
    star_note = (f"differs from the group reference (Fisher test on genes in only one network, BH q < {args.diff_q:g}, "
                 f"diff. OR ≥ {args.diff_min_or:g}"
                 + (f"; not different between {normal[0]} and {normal[1]})" if normal and args.normal_rule == "drop" else ")"))
    test_note = (f"Fisher test on the genes found in only one of the two networks, BH q < {args.diff_q:g}, "
                 f"diff. OR ≥ {args.diff_min_or:g}"
                 + (f", not different between {normal[0]} and {normal[1]}" if normal and args.normal_rule == "drop" else ""))
    fold_note = (f"score change vs the reference ≥ {args.min_fold:g}-fold"
                 + (f" and beyond the {normal[0]} vs {normal[1]} difference" if normal else ""))
    args.outdir.mkdir(parents=True, exist_ok=True)
    summary, diff_summary = [], []
    for cell in cells:
        frames, universe, sizes, net_genes = [], set(), {}, {}
        for cond in conds_all:
            run = runs.get((cond, cell))
            if run is None:
                continue
            d, uni, n_net, ng = enrich_run(run, args.kde, u2g, degree, gs, names, args.min_hits, args.min_size,
                                           args.max_size, args.layer_support)
            frames.append(d.assign(condition=cond)); universe |= uni; sizes[cond] = n_net; net_genes[cond] = ng
        if not frames:
            print(f"  skip {cell}: no networks", flush=True)
            continue
        allr = pd.concat(frames, ignore_index=True)
        dest = args.outdir / cell; dest.mkdir(parents=True, exist_ok=True)
        allr.to_csv(dest / f"{cell}_network_pathways_all.tsv.gz", sep="\t", index=False,
                    compression={"method": "gzip", "mtime": 0})   # no time stamp: the same input gives the same file
        full = allr[allr.part == "Full network"]
        S_all = full.pivot_table(index="term", columns="condition", values="score")

        normal_sig, normal_state = None, "no normal pair"
        if normal and not args.no_diff:
            if all(c in net_genes for c in normal):
                nt = diff_test(full, net_genes, universe, gs, normal[0], normal[1], args)
                nt.to_csv(dest / f"{cell}_normal_pair_diff_tests.tsv", sep="\t", index=False)
                normal_sig, normal_state = set(nt.term[nt.significant]), "checked"
            else:
                normal_state = "not available"
                print(f"  [diff] {cell}: no {' / '.join(c for c in normal if c not in net_genes)} network: "
                      f"normal-pair check not available, stars kept and flagged", flush=True)

        to_draw, cmp_draw = [], []
        for group, gconds in args.group_map.items():
            conds = [c for c in gconds if c in sizes]
            if not conds:
                continue
            ref = args.group_ref[group]
            others = [c for c in gconds if c != ref]
            stem = f"{cell}_{group}" if args.groups else cell
            markers, how = identity_markers(det, cell, gconds, n=args.n_markers) if det is not None else ([], "no detection table")
            ident, _ = marker_pathways(markers, universe, gs, names, fdr=args.fdr)
            theme_of = {}
            for t in names:
                if t in umbrella:
                    continue
                theme_of[t] = ("Identity" if t in ident else "Interface" if t in interface else
                               "Signalling" if t in signalling else None)
            rows = pick_rows(full, gs, universe, theme_of, args, conds)
            pd.DataFrame({"gene": markers}).assign(rule=how).to_csv(dest / f"{stem}_identity_markers.tsv",
                                                                     sep="\t", index=False)
            row_terms = {r[1] for r in rows}
            pairs = ([(ref, c) for c in others] if args.pairs == "reference"
                     else list(itertools.combinations([ref] + others, 2)))
            dts = {}
            if not args.no_diff:
                for r_, c_ in pairs:
                    if r_ not in net_genes or c_ not in net_genes:
                        print(f"  [diff] {cell} {group}: {r_} vs {c_} skipped (missing network)", flush=True)
                        continue
                    same_as_normal = normal is not None and {r_, c_} == set(normal)
                    dt = diff_test(full, net_genes, universe, gs, r_, c_, args)
                    floor_pair = normal if (normal and not same_as_normal) else None
                    fm = marks(S_all.reindex(index=dt.term), c_, r_, args.min_fold, floor_pair) if len(dt) else {}
                    dt["fold_mark"] = dt.term.map(fm).fillna("none")
                    if same_as_normal:
                        dt["normal_pair_significant"] = "is the normal pair"
                        dropped = pd.Series(False, index=dt.index)
                    elif normal_sig is None:
                        dt["normal_pair_significant"] = normal_state
                        dropped = pd.Series(False, index=dt.index)
                    else:
                        dt["normal_pair_significant"] = dt.term.isin(normal_sig)
                        dropped = dt.normal_pair_significant.astype(bool) & (args.normal_rule == "drop")
                    dt["star"] = np.where(dt.significant & ~dropped, dt.direction, "")
                    dt["in_rows"] = dt.term.isin(row_terms)
                    ranked, shown = rank_changed(dt, args.top_changed)
                    dt["in_figure"] = dt.term.isin(shown.term)
                    dts[(r_, c_)] = dt
                    cmp_draw.append(dict(group=group, ref=r_, cond=c_, stem=stem, dt=dt, n=len(ranked),
                                         up=int((ranked.star == "up").sum()), down=int((ranked.star == "down").sum()),
                                         tab=comparison_rows(shown, allr, r_, c_) if len(shown) else None))
                    sig = dt.significant
                    diff_summary.append(dict(
                        cell_type=cell, group=group, reference=r_, condition=c_,
                        n_ref_only=int(dt.n_ref_only.iloc[0]) if len(dt) else 0,
                        n_cond_only=int(dt.n_cond_only.iloc[0]) if len(dt) else 0,
                        tested=len(dt), entered_bh=int(dt.q.notna().sum()), significant=int(sig.sum()),
                        also_in_normal_pair=int((sig & (dt.normal_pair_significant.astype(str) == "True")).sum()),
                        stars=int((dt.star != "").sum()), stars_up=int((dt.star == "up").sum()),
                        stars_down=int((dt.star == "down").sum()), fold_marks=int((dt.fold_mark != "none").sum()),
                        stars_with_same_fold_mark=int(((dt.star != "") & (dt.fold_mark == dt.star)).sum()),
                        stars_in_rows=int(((dt.star != "") & dt.in_rows).sum()),
                        stars_in_figure=int(dt.in_figure.sum()),
                        fold_marks_in_rows=int(((dt.fold_mark != "none") & dt.in_rows).sum())))
                if dts:
                    pd.concat(dts.values(), ignore_index=True).to_csv(dest / f"{stem}_diff_tests.tsv", sep="\t",
                                                                      index=False)
            if not rows:
                print(f"  {cell} {group}: no pathway passed in any theme", flush=True)
                continue
            tab = pd.DataFrame(rows, columns=["theme", "term", "mean_score"])
            tab.insert(0, "order", range(len(tab)))
            tab.insert(0, "group", group)
            tab["label"] = tab.term.map(short_label)
            tab["pathway"] = tab.term.map(clean)
            rank_in_theme = tab.groupby("theme").cumcount()
            tab["in_main_panel"] = [rk < dict(zip(THEMES, args.main_rows))[th] for th, rk in zip(tab.theme, rank_in_theme)]
            tab["identity_from"] = how
            for part in PARTS:
                sub = allr[allr.part == part]
                for col in ("score", "hits", "fdr", "odds_ratio"):
                    P = sub.pivot_table(index="term", columns="condition", values=col)
                    for cond in gconds:
                        tab[f"{col}|{part}|{cond}"] = tab.term.map(P[cond]) if cond in P else np.nan
            for cond in others:
                floor_pair = normal if (normal and {ref, cond} != set(normal)) else None
                mk = marks(S_all.reindex(index=tab.term), cond, ref, args.min_fold, floor_pair)
                tab[f"mark|{cond}"] = tab.term.map(mk).fillna("")
                dt = dts.get((ref, cond))
                if dt is not None and len(dt):
                    dti = dt.set_index("term")
                    tab[f"star|{cond}"] = tab.term.map(dti.star).fillna("")
                    tab[f"star_q|{cond}"] = tab.term.map(dti.q)
                    tab[f"star_diff_or|{cond}"] = tab.term.map(dti.diff_or)
                    tab[f"star_normal|{cond}"] = tab.term.map(dti.normal_pair_significant)
                elif not args.no_diff:
                    tab[f"star|{cond}"] = ""
            if normal and all(c in S_all for c in normal):
                tab["normal_floor"] = tab.term.map((S_all[normal[0]] - S_all[normal[1]]).abs())
            tab.to_csv(dest / f"{stem}_network_pathway_rows.tsv", sep="\t", index=False)
            to_draw.append((group, gconds, tab, stem))
            summary.append(tab.assign(cell_type=cell))
            n_st = {c: int((tab[f"star|{c}"] != "").sum()) for c in others if f"star|{c}" in tab}
            print(f"  {cell:16s} {group}: networks " + ", ".join(f"{c} {sizes.get(c, 0)}" for c in gconds)
                  + f" | markers {len(markers)} | identity pathways {len(ident)} | rows "
                  + ", ".join(f"{th} {sum(1 for r in rows if r[0] == th)}" for th in THEMES)
                  + (" | stars in rows " + ", ".join(f"{c} {n}" for c, n in n_st.items()) if n_st else ""), flush=True)
        cmp_groups = {d["group"] for d in cmp_draw}
        themes_draw = [t for t in to_draw if t[0] not in cmp_groups]   # theme heatmaps only without comparisons
        if (themes_draw or cmp_draw) and not args.no_figures:
            def top(parts):          # one colour scale per cell type: 0 to the largest score shown on any page
                pages = [(cs, t) for _, cs, t, _ in themes_draw] + [((d["ref"], d["cond"]), d["tab"]) for d in cmp_draw
                                                                     if d["tab"] is not None]
                v = [t[[f"score|{p}|{c}" for p in parts for c in cs if f"score|{p}|{c}" in t]].values.ravel()
                     for cs, t in pages]
                v = np.concatenate(v).astype(float) if v else np.array([])
                v = v[np.isfinite(v)]
                return nice_cap(v.max()) if len(v) else 1.0
            cap_full, cap_layers = top(("Full network",)), top(PARTS)
            show = "none" if args.no_diff and args.show == "star" else args.show
            for group, gconds, tab, stem in themes_draw:
                kw = dict(show=show if len(gconds) > 1 else "none", star_note=star_note, fold_note=fold_note)
                heatmap(tab, cell, dest / f"{stem}_network_pathways_heatmap", gconds, group, cnames, colours,
                        cap=cap_full, **kw)
                heatmap(tab, cell, dest / f"{stem}_network_pathways_layers_heatmap", gconds, group, cnames,
                        colours, parts=PARTS, cap=cap_layers, **kw)
            for d in cmp_draw:
                ref, cond, tab = d["ref"], d["cond"], d["tab"]
                grp = "" if d["group"] == "all" else f" ({d['group']})"
                head = f"{cell.replace('_', ' ')}{grp}: {cnames[cond].replace(chr(10), ' ')} vs {cnames[ref].replace(chr(10), ' ')}"
                out = dest / f"{d['stem']}_{cond}_vs_{ref}_network_pathways"
                dt = d["dt"]
                if tab is None:
                    no_change_figure(f"{out}_heatmap", head,
                                     f"No pathway differs between the two networks: {len(dt)} pathways enriched in "
                                     f"either network were tested, {int(dt.q.notna().sum())} with at least "
                                     f"{args.diff_min_hits} genes found in only one network ({test_note}). "
                                     f"The tests are in {d['stem']}_diff_tests.tsv.")
                    continue
                shown = len(tab)
                note = (f"{d['n']} pathways differ ({d['up']} up and {d['down']} down in {cond}, of {len(dt)} tested); "
                        + (f"all {shown} shown" if shown == d["n"] else f"the {shown} with the lowest q shown")
                        + f"; every one is in {d['stem']}_diff_tests.tsv. ▲/▼ = more/fewer of the pathway's genes "
                          f"among the genes found only in the {cond} network ({test_note})")
                right = [f"{'▲' if st == 'up' else '▼'} {q:#.2g}   {a:.0f} / {c:.0f}"
                         for st, q, a, c in zip(tab.theme, tab.q, tab.a_ref_only_hits, tab.c_cond_only_hits)]
                rhead = f"q   genes only in\n{ref} / {cond}"
                kw = dict(show="none", note=note, right=right, right_head=rhead, block_labels=False)
                heatmap(tab, cell, f"{out}_heatmap", [ref, cond], d["group"], cnames, colours, cap=cap_full,
                        title=f"{head}\npathways that differ between the phuEGO networks", **kw)
                heatmap(tab, cell, f"{out}_layers_heatmap", [ref, cond], d["group"], cnames, colours, parts=PARTS,
                        cap=cap_layers, title=f"{head}\npathways that differ, in the network and its layers", **kw)
        for d in cmp_draw:
            print(f"  {cell:16s} {d['group']}: {d['cond']} vs {d['ref']}: {d['n']} pathways differ "
                  f"({d['up']} up, {d['down']} down), {0 if d['tab'] is None else len(d['tab'])} drawn", flush=True)
    if summary:
        out = pd.concat(summary, ignore_index=True)
        out = out[["cell_type"] + [c for c in out.columns if c != "cell_type"]]
        out.to_csv(args.outdir / "all_cell_types_network_pathway_rows.tsv", sep="\t", index=False)
    if diff_summary:
        ds = pd.DataFrame(diff_summary)
        ds.to_csv(args.outdir / "diff_test_summary.tsv", sep="\t", index=False)
        print(ds.to_string(index=False), flush=True)
    print(f"[done] {args.outdir}", flush=True)


if __name__ == "__main__":
    main([] if "ipykernel" in sys.modules else None)
