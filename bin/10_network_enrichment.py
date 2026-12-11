#!/usr/bin/env python3
"""Step 10 - Reactome pathways in each cell type's phuEGO network, per condition.

What it computes, per cell type x condition:
  * Universe = every protein phuEGO scores (the proteins of pvalues.txt), mapped to gene symbols. Nothing is
    filtered on expression.
  * Tested sets ("parts"): the whole network (module_net_nodes_attribute.csv of the chosen KDE network), and the
    network proteins supported by each seed layer (pvalues.txt >= --layer-support of 1,000 random seed sets):
    CCC receptors, identity TFs, DEGs.
  * Enrichment = observed network proteins in the pathway against the number expected for random sets matched on
    protein-network degree (10 degree bins; hypergeometric within bins). OR = (obs + .5) / (exp + .5); one-sided
    z -> p. BH FDR over the pathways with >= --min-hits network proteins: pathways with fewer proteins cannot reach
    a small p, and the filter does not look at the test's outcome. score = log2(OR) x -log10(FDR), 0 when OR < 1.
  * Pathways with --min-size to --max-size genes in the universe; broad parents (more than --umbrella
    sub-pathways) are not used as rows.

Row rule (the same rows in every condition of a cell type):
  * Identity: Reactome pathways enriched among the cell type's identity markers (hypergeometric against the
    universe, BH FDR < --fdr, >= 3 markers). Markers = the --n-markers genes most specific to the cell type:
    detected in >= 25% of its cells in every condition, ranked by its detection minus the mean detection of the
    other cell types (worst condition). The mean keeps lineage genes shared by sister cell types.
    Detection comes from --detection-dir; without it the identity theme stays empty.
  * Tissue interface: pathways under Extracellular matrix organization (R-HSA-1474244) or Cell-Cell communication
    (R-HSA-1500931).
  * Signalling: pathways under Signal Transduction (R-HSA-162582).
  Hierarchy from ReactomePathwaysRelation.txt (--relation). Without it, a pathway counts as "under" a parent when
  its gene set is contained in the parent's (Reactome gene sets nest); Signal Transduction, absent from Enrichr's
  Reactome_2022 file, is then the union of its sub-pathways listed in SIGNAL_CHILDREN. A pathway takes the first
  theme it fits. Within a theme: pathways with FDR < --fdr and >= --min-hits proteins in the whole network in at
  least one condition, ranked by mean score over the conditions; the top --rows-per-theme are kept, skipping any
  whose genes overlap a kept row by Jaccard > --max-jaccard.
  * Change mark against the reference: fold (max + 10) / (min + 10) >= --min-fold between the condition's score
    and the reference's. With --floor-conditions A B, the score difference must also be larger than the
    difference between A and B (for example two healthy groups), so changes within the healthy range are not
    marked.

Input layout (--net-root): <condition>/<mode>/<cell type>_seed_nodes__<condition>__<mode>/ with pvalues.txt and
increased/<kde>/networks/module_net_nodes_attribute.csv. --detection-dir holds detection_<condition>.tsv.gz
(genes x cell types: fraction of cells with expression > 0).

Writes per cell type (--outdir/<cell>/):
  <cell>_network_pathways_all.tsv.gz             every pathway x condition x part (per-condition statistics)
  <cell>_network_pathway_rows.tsv                the chosen rows (theme, order, score / hits / FDR / OR per
                                                 condition and part, change marks)
  <cell>_identity_markers.tsv                    markers used for the identity theme
  <cell>_network_pathways_heatmap.{pdf,png}         whole network, every condition
  <cell>_network_pathways_layers_heatmap.{pdf,png}  whole network and each layer
and all_cell_types_network_pathway_rows.tsv.
"""
import argparse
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
from scipy.stats import hypergeom, norm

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
# Okabe-Ito, colour-blind safe, for the conditions other than the reference
COND_COLOURS = ["#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#882255", "#117733"]
CMAP = "PuBu"                # colour-blind safe (lightness only), light = low
MIN_MARKER_DETECTION = .25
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


def cond_label(cond):
    return str(cond).replace("_", " ")


def cond_colours(conds, reference):
    others = [c for c in conds if c != reference]
    col = {c: COND_COLOURS[i % len(COND_COLOURS)] for i, c in enumerate(others)}
    col[reference] = REF_COLOUR
    return col


# ----------------------------------------------------------------------------- inputs
def find_runs(root, conds, mode, kde):
    """{(condition, cell type): run folder} for the runs with a non-empty <kde> network, and the number of runs whose
    <kde> network is empty; the cell type is the run name up to '_seed_nodes'."""
    runs, empty = {}, 0
    for cond in conds:
        for d in sorted((root / cond / mode).glob("*")):
            nodes = d / "increased" / kde / "networks" / "module_net_nodes_attribute.csv"
            if not nodes.exists():
                continue
            if not (d / "pvalues.txt").exists():
                print(f"  [runs] {d.name}: no pvalues.txt, skipped", flush=True)
                continue
            # phuEGO writes a file without columns when it finds no module at this cutoff
            with open(nodes) as fh:
                header = fh.readline().strip().split(",")
            if "Protein" not in header:
                print(f"  [runs] {d.name}: empty {kde} network, skipped", flush=True)
                empty += 1
                continue
            cell = d.name.split("_seed_nodes")[0]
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


def read_detection(folder, conds):
    """Genes x 'condition|cell type' fractions from <folder>/detection_<condition>.tsv.gz (genes x cell types).
    Columns named rest_* (detection outside a cell type) are not cell types and are left out."""
    if folder is None:
        return None
    frames = []
    for cond in conds:
        hits = sorted(Path(folder).glob(f"detection_{cond}.tsv*"))
        if not hits:
            print(f"  [detection] none for {cond} in {folder}", flush=True)
            continue
        d = pd.read_csv(hits[0], sep="\t", index_col=0)
        d = d[[c for c in d.columns if not str(c).startswith("rest_")]].apply(pd.to_numeric, errors="coerce")
        d = d[~d.index.duplicated()]
        d.columns = [f"{cond}|{c}" for c in d.columns]
        frames.append(d)
    if not frames:
        print(f"  [detection] no tables in {folder}: the identity theme stays empty", flush=True)
        return None
    return pd.concat(frames, axis=1)


def identity_markers(det, cell, conds, n=200, min_own=MIN_MARKER_DETECTION):
    """The n genes most specific to the cell type: detected in >= min_own of it in every condition, ranked by the
    smallest (over conditions) gap between its detection and the mean detection of the other cell types.
    The mean, not the maximum, so sister cell types keep their lineage genes."""
    if det is None:
        return [], "no detection table"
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
        desc = {}

        def walk(node):
            stack, seen = [node], set()
            while stack:
                for k in kids.get(stack.pop(), ()):
                    if k not in seen:
                        seen.add(k); stack.append(k)
            return seen
        for node in set(kids) | set(ids):
            desc[node] = walk(node)
        return desc, True
    print(f"  [hierarchy] {relation} not found: using gene-set containment", flush=True)
    sets = {i: gs[t] for i, t in ids.items()}
    desc = {}
    for i, s in sets.items():
        desc[i] = {j for j, t in sets.items() if j != i and t and t <= s}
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
    nodes = pd.read_csv(run / "increased" / kde / "networks" / "module_net_nodes_attribute.csv")
    U = [p for p in pv.index.astype(str) if p in u2g]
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
    pv.index = pv.index.astype(str)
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
    return pd.concat(frames, ignore_index=True), set(g), int(innet.sum())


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
    """full: whole-network rows of one cell type."""
    full = full[full.condition.isin(conds)]
    S = full.pivot_table(index="term", columns="condition", values="score").reindex(columns=conds)
    sig = full[(full.fdr < args.fdr) & (full.hits >= args.min_hits)].groupby("term").size()
    cand = S.loc[S.index.isin(sig.index)].fillna(0).mean(axis=1)
    cand = cand.loc[sorted(cand.index, key=lambda t: (-cand[t], t))]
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
            if k == args.rows_per_theme:
                break
    return rows


def marks(S, cond, ref, min_fold, floor=None):
    """'up' / 'down' per term where cond's score differs from ref's by a fold (max + 10) / (min + 10) >= min_fold
    and, with floor = (A, B), by more than |score(A) - score(B)|."""
    if cond not in S or ref not in S:
        return {}
    out = {}
    for t in S.index:
        a, b = S.at[t, ref], S.at[t, cond]
        if np.isnan(a) or np.isnan(b):
            continue
        lim = 0.0
        if floor is not None:
            fa, fb = S.at[t, floor[0]], S.at[t, floor[1]]
            if not (np.isnan(fa) or np.isnan(fb)):
                lim = abs(fa - fb)
        d = b - a
        if abs(d) > lim and (max(a, b) + 10) / (min(a, b) + 10) >= min_fold:
            out[t] = "up" if d > 0 else "down"
    return out


# ----------------------------------------------------------------------------- figures
def wrap_label(text, width=46):
    """Full pathway name on at most two lines."""
    lines = textwrap.wrap(clean(text), width)
    if len(lines) > 2:
        lines = [lines[0], " ".join(lines[1:])]
    return "\n".join(lines)


def heatmap(rows_tab, cell, out_stem, conds, reference, colours, note, parts=("Full network",), cap=None):
    """Every row of the table (all themes), full pathway names, colour-blind-safe scale (PuBu: lightness only,
    light = low); change marks are black triangles (direction by shape, not colour)."""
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
    top, bottom = (1.2 if wide else 1.0), 1.05
    gw = cw * len(cols)
    w = max(theme_w + label_w + gw + .25, 4.5); h = top + bottom + rh * len(terms)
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
            txt = f"{H[r, c]:.0f}" if wide else f"{v:.0f}"
            ax.text(c, r, txt, ha="center", va="center", fontsize=fs_cell, color="white" if v > .55 * cap else "#1a1a1a")
            mk = rows_tab.iloc[r].get(f"mark|{cond}", "") if part == "Full network" else ""
            if mk in ("up", "down"):
                ax.text(c + .47, r - .24, "▲" if mk == "up" else "▼", ha="right", va="center", fontsize=6.5,
                        color="white" if v > .55 * cap else "#111111")
    ax.set_yticks(range(len(terms)), labels, fontsize=fs_lab, linespacing=1.0)
    ax.xaxis.tick_top()                      # before the labels are styled: the top labels are other objects
    if wide:
        ax.set_xticks(range(len(cols)), [p.replace("Full network", "Full") for _, p in cols], fontsize=8)
        for i, cond in enumerate(conds):
            ax.text(i * len(parts) + (len(parts) - 1) / 2, -1.3, cond_label(cond),
                    ha="center", va="bottom", fontsize=fs_head, color=colours[cond], clip_on=False, weight="bold")
            if i:
                ax.axvline(i * len(parts) - .5, color="white", lw=3)
    else:
        ax.set_xticks(range(len(cols)), ["\n".join(textwrap.wrap(cond_label(c), 10)) for c, _ in cols], fontsize=fs_head)
        for lbl, (c, _) in zip(ax.xaxis.get_ticklabels(which="major"), cols):
            lbl.set_color(colours[c]); lbl.set_fontweight("bold")
        for tick, (c, _) in zip(ax.xaxis.get_major_ticks(), cols):
            tick.label2.set_color(colours[c]); tick.label2.set_fontweight("bold")
    ax.tick_params(length=0, pad=3)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.set_xticks(np.arange(-.5, len(cols)), minor=True); ax.set_yticks(np.arange(-.5, len(terms)), minor=True)
    ax.grid(which="minor", color="white", lw=1); ax.tick_params(which="minor", length=0)
    k = 0
    for th in THEMES:
        n_ = themes.count(th)
        if not n_:
            continue
        if k:
            ax.axhline(k - .5, color="white", lw=4)
        ax.annotate(th, xy=(-(label_w + theme_w * .45) / gw, k + (n_ - 1) / 2), xycoords=("axes fraction", "data"),
                    rotation=90, ha="center", va="center", fontsize=8.5, color="#555555", weight="bold",
                    annotation_clip=False)
        k += n_
    cax = fig.add_axes([(theme_w + label_w) / w, .82 / h, min(2.0, gw) / w, .08 / h])
    cb = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(0, cap), cm), cax=cax, orientation="horizontal")
    step = next((st for st in (1, 2, 5, 10, 20, 25, 50, 100, 150, 200, 250, 500) if cap / st <= 4 and abs(cap / st - round(cap / st)) < 1e-9), cap / 2)
    cb.set_ticks(np.arange(0, cap + step * .01, step))     # scale ends at the largest score shown: nothing is clipped
    cb.ax.tick_params(labelsize=8, length=2, pad=1); cb.outline.set_visible(False)
    cb.set_label("log2(OR) × −log10(FDR)", fontsize=8.5, labelpad=2)
    fig.text(.012, .1 / h, ("number = network proteins in the pathway; " if wide else "number = score; ")
             + f"▲/▼ change vs {cond_label(reference)}{note}", fontsize=8, color="#444444")
    title = (f"{cell.replace('_', ' ')}\npathways in the phuEGO network and its layers" if wide else
             f"{cell.replace('_', ' ')}\npathways enriched in the phuEGO network")
    fig.text(.012, 1 - .1 / h, title, fontsize=10.5, weight="bold", va="top", linespacing=1.15)
    for ext in ("pdf", "png"):
        fig.savefig(f"{out_stem}.{ext}", dpi=300 if ext == "png" else None, **({"metadata": {"CreationDate": None}} if ext == "pdf" else {}))
    plt.close(fig)


def nice_cap(v):
    for c in (5, 10, 20, 25, 50, 75, 100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 750, 1000):
        if v <= c:
            return float(c)
    return float(np.ceil(v / 500) * 500)


# ----------------------------------------------------------------------------- main
def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--net-root", type=Path, required=True, help="<condition>/<mode>/<run>/ folders of phuEGO runs")
    ap.add_argument("--mode", default="global", help="abundance mode folder under each condition")
    ap.add_argument("--conditions", nargs="+", required=True, help="conditions, in the order of the figures")
    ap.add_argument("--reference", required=True, help="condition the change marks compare with")
    ap.add_argument("--floor-conditions", nargs="*", default=[], metavar="COND",
                    help="two conditions (e.g. two healthy groups): a change must be larger than their difference")
    ap.add_argument("--gmt", type=Path, required=True, help="Reactome GMT whose term names end in their R-HSA ID")
    ap.add_argument("--relation", type=Path, default=None, help="ReactomePathwaysRelation.txt (parent, child)")
    ap.add_argument("--uniprot-map", type=Path, required=True)
    ap.add_argument("--ppi", type=Path, required=True, help="protein network edge list (the support folder's <semsim>_raw.txt)")
    ap.add_argument("--detection-dir", type=Path, default=None, help="folder of detection_<condition>.tsv.gz")
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--kde", default="KDE_optimal")
    ap.add_argument("--layer-support", type=int, default=950)
    ap.add_argument("--min-hits", type=int, default=3)
    ap.add_argument("--min-size", type=int, default=10)
    ap.add_argument("--max-size", type=int, default=300)
    ap.add_argument("--fdr", type=float, default=.05)
    ap.add_argument("--umbrella", type=int, default=30, help="pathways with more sub-pathways are not used as rows")
    ap.add_argument("--rows-per-theme", type=int, default=6)
    ap.add_argument("--max-jaccard", type=float, default=.6)
    ap.add_argument("--min-fold", type=float, default=1.5)
    ap.add_argument("--n-markers", type=int, default=200)
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args(argv)
    if len(set(args.conditions)) != len(args.conditions):
        ap.error(f"--conditions lists a condition twice: {args.conditions}")
    if args.reference not in args.conditions:
        ap.error(f"--reference {args.reference} is not among --conditions {args.conditions}")
    if args.floor_conditions and (len(args.floor_conditions) != 2 or len(set(args.floor_conditions)) != 2
                                  or not set(args.floor_conditions) <= set(args.conditions)):
        ap.error(f"--floor-conditions takes two different conditions among --conditions; got {args.floor_conditions}")
    return args


def main(argv=None):
    args = parse_args(argv)
    conds, ref = args.conditions, args.reference
    floor = tuple(args.floor_conditions) if args.floor_conditions else None
    runs, empty = find_runs(args.net_root, conds, args.mode, args.kde)
    if not runs and not empty:
        sys.exit(f"no phuEGO runs with {args.kde} networks under {args.net_root}/<condition>/{args.mode}")
    if not runs:
        args.outdir.mkdir(parents=True, exist_ok=True)
        print(f"[runs] every {args.kde} network is empty; nothing to compare", flush=True)
        return
    cells = sorted({c for _, c in runs})
    print(f"[runs] {len(runs)} runs, {len(cells)} cell types, conditions {', '.join(conds)} (reference {ref})", flush=True)
    gs = read_gmt(args.gmt)
    names = list(gs)
    if not any(rid(t) for t in names):
        sys.exit(f"{args.gmt}: no term name carries an R-HSA ID; the themes need Reactome IDs (e.g. Enrichr's Reactome_2022)")
    u2g = read_map(args.uniprot_map)
    degree = read_degree(args.ppi)
    det = read_detection(args.detection_dir, conds)
    desc, from_file = hierarchy(args.relation, gs)
    rid_term = {rid(t): t for t in names if rid(t)}
    umbrella = {t for t in names if rid(t) and len(desc.get(rid(t), ())) > args.umbrella}
    interface = {rid_term[i] for top in INTERFACE_TOPS for i in desc.get(top, set()) | {top} if i in rid_term}
    signalling = {rid_term[i] for i in desc.get(SIGNAL_TOP, set()) if i in rid_term}
    print(f"[gmt] {len(names)} pathways | hierarchy from {'file' if from_file else 'gene-set containment'} | "
          f"interface {len(interface)}, signalling {len(signalling)}, broad parents {len(umbrella)}", flush=True)
    colours = cond_colours(conds, ref)
    note = f" (fold ≥ {args.min_fold:g}" + (f", beyond the {cond_label(floor[0])} vs {cond_label(floor[1])} difference)"
                                                  if floor else ")")
    args.outdir.mkdir(parents=True, exist_ok=True)
    summary = []
    for cell in cells:
        frames, universe, sizes = [], set(), {}
        for cond in conds:
            run = runs.get((cond, cell))
            if run is None:
                continue
            d, uni, n_net = enrich_run(run, args.kde, u2g, degree, gs, names, args.min_hits, args.min_size,
                                       args.max_size, args.layer_support)
            frames.append(d.assign(condition=cond)); universe |= uni; sizes[cond] = n_net
        allr = pd.concat(frames, ignore_index=True)
        dest = args.outdir / cell; dest.mkdir(parents=True, exist_ok=True)
        allr.to_csv(dest / f"{cell}_network_pathways_all.tsv.gz", sep="\t", index=False,
                    compression={"method": "gzip", "mtime": 0})   # no time stamp: the same input gives the same file
        present = [c for c in conds if c in sizes]
        markers, how = identity_markers(det, cell, conds, n=args.n_markers)
        ident, _ = marker_pathways(markers, universe, gs, names, fdr=args.fdr)
        theme_of = {}
        for t in names:
            if t in umbrella:
                continue
            theme_of[t] = ("Identity" if t in ident else "Interface" if t in interface else
                           "Signalling" if t in signalling else None)
        full = allr[allr.part == "Full network"]
        rows = pick_rows(full, gs, universe, theme_of, args, present)
        pd.DataFrame({"gene": markers}).assign(rule=how).to_csv(dest / f"{cell}_identity_markers.tsv", sep="\t", index=False)
        if not rows:
            print(f"  {cell}: no pathway passed in any theme", flush=True)
            continue
        tab = pd.DataFrame(rows, columns=["theme", "term", "mean_score"])
        tab.insert(0, "order", range(len(tab)))
        tab["label"] = tab.term.map(short_label)
        tab["pathway"] = tab.term.map(clean)
        tab["identity_from"] = how
        for part in PARTS:
            sub = allr[allr.part == part]
            for col in ("score", "hits", "fdr", "odds_ratio"):
                P = sub.pivot_table(index="term", columns="condition", values=col)
                for cond in conds:
                    tab[f"{col}|{part}|{cond}"] = tab.term.map(P[cond]) if cond in P else np.nan
        S = tab.set_index("term")[[f"score|Full network|{c}" for c in conds]]
        S.columns = conds
        for cond in conds:
            if cond == ref:
                continue
            mk = marks(S, cond, ref, args.min_fold, floor=floor)
            tab[f"mark|{cond}"] = tab.term.map(mk).fillna("")
        if floor:
            tab["floor"] = (S[floor[0]] - S[floor[1]]).abs().values
        tab.to_csv(dest / f"{cell}_network_pathway_rows.tsv", sep="\t", index=False)
        summary.append(tab.assign(cell_type=cell))
        print(f"  {cell:16s} networks " + ", ".join(f"{c} {sizes.get(c, 0)}" for c in conds)
              + f" | markers {len(markers)} | identity pathways {len(ident)} | rows "
              + ", ".join(f"{th} {sum(1 for r in rows if r[0] == th)}" for th in THEMES), flush=True)
        if not args.no_figures:
            heatmap(tab, cell, dest / f"{cell}_network_pathways_heatmap", conds, ref, colours, note)
            heatmap(tab, cell, dest / f"{cell}_network_pathways_layers_heatmap", conds, ref, colours, note, parts=PARTS)
    if summary:
        out = pd.concat(summary, ignore_index=True)
        out.insert(0, "cell_type", out.pop("cell_type"))
        out.to_csv(args.outdir / "all_cell_types_network_pathway_rows.tsv", sep="\t", index=False)
    print(f"[done] {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
