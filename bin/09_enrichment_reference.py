#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
09_enrichment_reference.py (originally 09_summarize_enrichr_NH.py; the author's
07c_enrichment_NH_only_top20.py)

ORA enrichment of the reference condition's networks (--baseline names it).

For each (network_root, scope, cell_type, kde) combination:
  - find the reference condition's node file
  - map IDs to genes
  - run ORA against the global background
  - compute score = log2(OR) * -log10(FDR)
  - keep FDR <= alpha
  - save:
      * ALL terms table
      * top-N table
      * exact plotted table
      * single reference bar plot (top N)

Supports both network layouts:

  NEW:
    <net_dir>/<COND>/<SCOPE>/<EXP>/increased/<KDE>/networks/module_net_nodes_attribute.csv

  OLD:
    <net_dir>/<COND>/<SCOPE>/<EXP>/resnikbma/<RESNIK>/increased/<KDE>/networks/module_net_nodes_attribute.csv
"""

import argparse
import re
from pathlib import Path
from typing import Dict, List, Optional, Set

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches


# ============================================================
# Constants
# ============================================================
NODE_FILENAME = "module_net_nodes_attribute.csv"

COLORS = {
    "ref":    "#1d6fba",
    "bg":     "#ffffff",
    "border": "#dee2e6",
    "text":   "#212529",
    "muted":  "#6c757d",
}

UNIPROT_RE = re.compile(
    r"^[A-NR-Z][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]{5}$|^A0A"
)


# ============================================================
# Basic helpers
# ============================================================
def safe_mkdir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


def sanitize(s: str, max_len: int = 80) -> str:
    s0 = re.sub(r"[^\w\-\.+]+", "_", str(s).strip())
    s0 = re.sub(r"_+", "_", s0).strip("_")
    return (s0[:max_len].rstrip("_") if s0 else "NA")


def looks_like_uniprot(x: str) -> bool:
    return bool(UNIPROT_RE.match(str(x).strip()))


# ============================================================
# Node file helpers
# ============================================================
def infer_gene_col(columns: List[str]) -> str:
    for c in [
        "Protein_GeneName", "protein_genename", "GeneName", "gene", "Gene",
        "symbol", "Symbol", "Protein", "protein", "node", "Node", "name", "Name"
    ]:
        if c in columns:
            return c
    return columns[0]


def load_node_set(node_file: Path) -> Set[str]:
    header = pd.read_csv(node_file, nrows=0)
    gene_col = infer_gene_col(list(header.columns))
    df = pd.read_csv(node_file, usecols=[gene_col])
    genes = df[gene_col].astype(str).str.strip().dropna()
    return set(genes[genes != ""].tolist())


# ============================================================
# Discovery
# ============================================================
def find_node_files(net_dir: Path, scopes: List[str]) -> pd.DataFrame:
    """
    Supports:
      NEW: <net_dir>/<COND>/<SCOPE>/<EXP>/increased/<KDE>/networks/<NODE_FILENAME>
      OLD: <net_dir>/<COND>/<SCOPE>/<EXP>/resnikbma/<RESNIK>/increased/<KDE>/networks/<NODE_FILENAME>
    """
    empty_cols = ["cond", "scope", "cell_type", "kde", "resnik", "layout", "exp", "node_file"]

    if not net_dir.exists() or str(net_dir) in ("/dev/null", ""):
        print(f"  [find_node_files] directory does not exist, skipping: {net_dir}")
        return pd.DataFrame(columns=empty_cols)

    all_matches = list(net_dir.rglob(NODE_FILENAME))
    print(f"  [find_node_files] scanning {net_dir}")
    print(f"  [find_node_files] found {len(all_matches)} '{NODE_FILENAME}' file(s) total")

    records = []
    skipped_no_networks = 0
    skipped_no_increased = 0
    skipped_scope = 0
    skipped_depth = 0

    for f in all_matches:
        parts = f.parts

        try:
            net_idx = parts.index("networks")
        except ValueError:
            skipped_no_networks += 1
            continue

        kde = parts[net_idx - 1]

        if net_idx < 2 or parts[net_idx - 2] != "increased":
            skipped_no_increased += 1
            continue

        # OLD layout
        if net_idx >= 4 and parts[net_idx - 4] == "resnikbma":
            if net_idx < 7:
                skipped_depth += 1
                continue
            resnik = parts[net_idx - 3]
            exp = parts[net_idx - 5]
            scope = parts[net_idx - 6]
            cond = parts[net_idx - 7]
            layout = "old"
        else:
            # NEW layout
            if net_idx < 5:
                skipped_depth += 1
                continue
            exp = parts[net_idx - 3]
            scope = parts[net_idx - 4]
            cond = parts[net_idx - 5]
            resnik = "NA"
            layout = "new"

        if scope not in scopes:
            skipped_scope += 1
            continue

        cell_type = (
            exp.split("_seed_nodes")[0]
            if "_seed_nodes" in exp else
            exp.split("__")[0]
            if "__" in exp else
            exp
        )

        records.append({
            "cond": cond,
            "scope": scope,
            "cell_type": cell_type,
            "kde": kde,
            "resnik": resnik,
            "layout": layout,
            "exp": exp,
            "node_file": str(f),
        })

    print(
        f"  [find_node_files] parsed {len(records)} record(s) | skipped: "
        f"no 'networks' token={skipped_no_networks}, "
        f"no 'increased' parent={skipped_no_increased}, "
        f"path too short={skipped_depth}, "
        f"scope not in filter={skipped_scope}"
    )

    if not records:
        print(f"  [find_node_files] WARNING: no files matched — check directory structure and --scopes={scopes}")
        return pd.DataFrame(columns=empty_cols)

    return pd.DataFrame(records)


def select_best_old(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep only the highest resnikbma score per group for OLD layout.
    """
    if df.empty:
        return df

    old = df[df["layout"] == "old"].copy()
    new = df[df["layout"] == "new"].copy()

    if not old.empty:
        old = old.sort_values("resnik", ascending=False)
        old = old.drop_duplicates(subset=["cond", "scope", "cell_type", "kde"])

    return pd.concat([old, new], ignore_index=True)


# ============================================================
# UniProt mapping / universe
# ============================================================
def load_uniprot_map(path: Path) -> Dict[str, Set[str]]:
    df = pd.read_csv(path, sep="\t", dtype=str, header=None)

    if df.shape[1] >= 2 and df.iloc[0, 0] in {"Protein", "protein"}:
        df = pd.read_csv(path, sep="\t", dtype=str)
        prot_col, sym_col = "Protein", "SYMBOL"
    else:
        df = df.iloc[:, :2].copy()
        df.columns = ["Protein", "SYMBOL"]
        prot_col, sym_col = "Protein", "SYMBOL"

    df[prot_col] = df[prot_col].astype(str).str.strip()
    df[sym_col] = df[sym_col].astype(str).str.strip()
    df = df[(df[prot_col] != "") & (df[sym_col] != "")].dropna().drop_duplicates()

    mp: Dict[str, Set[str]] = {}
    for p, g in zip(df[prot_col], df[sym_col]):
        mp.setdefault(p, set()).add(g)

    return mp


def map_ids_to_genes(ids: Set[str], prot2gene: Dict[str, Set[str]]) -> Set[str]:
    out = set()

    for x in ids:
        x = str(x).strip()
        if not x:
            continue

        if x in prot2gene:
            out |= prot2gene[x]
        elif not looks_like_uniprot(x):
            out.add(x)

    return out


def build_global_protein_universe(
    support_dir: Path,
    cache_proteins: Optional[Path] = None,
    gene_universe_file: Optional[Path] = None,
) -> Set[str]:

    # ── shortcut: prebuilt gene list provided directly ──────────────
    if gene_universe_file and gene_universe_file.exists() \
            and gene_universe_file.stat().st_size > 0:
        prots = set(pd.read_csv(gene_universe_file, header=None)[0]
                    .astype(str).str.strip().tolist())
        print(f"[INFO] Loaded prebuilt gene universe from: {gene_universe_file} "
              f"({len(prots)} genes)")
        return {p for p in prots if p}

    # ── original logic below, unchanged ─────────────────────────────
    resnik_dir = support_dir / "resnikbma_sim"

    if not resnik_dir.exists():
        raise RuntimeError(f"Missing resnikbma_sim under: {support_dir}")

    if cache_proteins and cache_proteins.exists() and cache_proteins.stat().st_size > 0:
        prots = set(pd.read_csv(cache_proteins, header=None)[0].astype(str).str.strip().tolist())
        return {p for p in prots if p}

    prots: Set[str] = set()

    for f in sorted(resnik_dir.rglob("*.txt")):
        stem = f.stem.strip()
        if stem and stem.lower() not in {"na", "nan", "none"}:
            prots.add(stem)

        try:
            with open(f) as fh:
                fh.readline()
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    for p in parts[:2]:
                        p = p.strip()
                        if p and p.lower() not in {"na", "nan", "none"}:
                            prots.add(p)
        except Exception:
            continue

    if not prots:
        raise RuntimeError(f"No proteins found under: {resnik_dir}")

    if cache_proteins:
        cache_proteins.parent.mkdir(parents=True, exist_ok=True)
        pd.Series(sorted(prots)).to_csv(cache_proteins, index=False, header=False)

    return prots


# ============================================================
# ORA helpers
# ============================================================
def _infer_adj_col(cols):
    if "Adjusted P-value" in cols:
        return "Adjusted P-value"
    low = {c.lower(): c for c in cols}
    for k in ["adjusted p-value", "fdr", "q-value", "padj", "p_adj"]:
        if k in low:
            return low[k]
    return None


def _infer_or_col(cols):
    for c in ["Odds Ratio", "OddsRatio", "odds_ratio", "OR"]:
        if c in cols:
            return c
    return None


def _infer_term_col(cols):
    if "Term" in cols:
        return "Term"
    for c in cols:
        if c.lower() in {"term", "pathway", "name"}:
            return c
    return None


def normalize_enrich_df(res: pd.DataFrame) -> pd.DataFrame:
    empty = pd.DataFrame(columns=["Term", "FDR", "OR", "log2_OR", "neglog10_FDR", "score"])

    if res is None or res.empty:
        return empty

    df = res.copy()
    cols = list(df.columns)

    term_col = _infer_term_col(cols)
    adj_col = _infer_adj_col(cols)
    or_col = _infer_or_col(cols)

    if term_col is None or adj_col is None:
        return empty

    df = df.rename(columns={term_col: "Term", adj_col: "FDR"})
    df["FDR"] = pd.to_numeric(df["FDR"], errors="coerce")
    df = df.dropna(subset=["Term", "FDR"]).copy()

    if or_col:
        df = df.rename(columns={or_col: "OR"})
        df["OR"] = pd.to_numeric(df["OR"], errors="coerce")
    else:
        df["OR"] = np.nan

    df = df.dropna(subset=["OR"]).copy()
    if df.empty:
        return empty

    df["neglog10_FDR"] = -np.log10(np.maximum(df["FDR"].values, 1e-300))
    df["log2_OR"] = np.log2(np.maximum(df["OR"].values, 1e-300))
    df["score"] = df["log2_OR"] * df["neglog10_FDR"]

    return df[["Term", "FDR", "OR", "log2_OR", "neglog10_FDR", "score"]].copy()


def run_ora(gene_list: list, gene_sets: dict, background: list) -> pd.DataFrame:
    import gseapy as gp

    if not gene_list or len(gene_list) < 3 or len(background) < 200:
        return pd.DataFrame()

    enr = gp.enrich(
        gene_list=gene_list,
        gene_sets=gene_sets,
        background=background,
        outdir=None,
        cutoff=1.0,
        verbose=False,
    )

    res = getattr(enr, "results", None)
    # Local change: gseapy returns an empty list, not a DataFrame, when no term overlaps the list
    return res if isinstance(res, pd.DataFrame) else pd.DataFrame()


# ============================================================
# Plot: reference-only top terms
# ============================================================
def plot_reference_top_terms(
    df: pd.DataFrame,
    out_png: Path,
    title: str,
    top_terms: int = 20,
    dpi: int = 250,
    label: str = "reference",
) -> pd.DataFrame:
    """
    Reference-only horizontal bar plot.
    Returns the exact rows shown, in plot order.
    """
    d = df.copy()
    d = d.sort_values("score", ascending=True).tail(top_terms).reset_index(drop=True)

    if d.empty:
        return d

    max_score = max(float(d["score"].max()), 1.0)
    n = len(d)

    row_h = 0.60
    fig_h = max(5.0, n * row_h + 2.0)
    fig_w = 12

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor=COLORS["bg"])
    ax.set_facecolor(COLORS["bg"])

    for sp in ax.spines.values():
        sp.set_color(COLORS["border"])
        sp.set_linewidth(0.8)

    ax.xaxis.grid(True, color=COLORS["border"], linewidth=0.5, linestyle="--", zorder=0)
    ax.set_axisbelow(True)

    # alternating row background
    for i in range(n):
        if i % 2 == 1:
            ax.axhspan(i - 0.43, i + 0.43, color="#f7f7f7", zorder=0)

    # bars
    ax.barh(
        y=np.arange(n),
        width=d["score"].values.astype(float),
        height=0.40,
        color=COLORS["ref"],
        alpha=0.88,
        zorder=2,
        edgecolor="none",
        linewidth=0,
    )

    # labels
    for i, row in d.iterrows():
        term = str(row["Term"])
        term_s = term if len(term) <= 70 else term[:68] + "…"
        ax.text(
            -max_score * 0.010,
            i,
            term_s,
            ha="right",
            va="center",
            color=COLORS["text"],
            fontsize=16,
            zorder=5,
        )

    ax.set_yticks([])
    ax.set_xlim(-max_score * 0.003, max_score * 1.02)
    ax.set_ylim(-0.48, n - 0.52)
    ax.axvline(0, color=COLORS["border"], linewidth=1.2, zorder=1)

    ax.set_xlabel(
        "score  =  log₂(OR) × −log₁₀(FDR)",
        color=COLORS["muted"],
        fontsize=16,
    )
    ax.tick_params(colors=COLORS["muted"], labelsize=15)

    fig.suptitle(
        title,
        color=COLORS["text"],
        fontsize=17,
        fontweight="bold",
        y=0.997,
    )

    legend_els = [
        mpatches.Patch(
            facecolor=COLORS["ref"],
            alpha=0.88,
            label=f"{label} enriched pathways",
        )
    ]
    fig.legend(
        handles=legend_els,
        loc="lower center",
        ncol=1,
        fontsize=14,
        frameon=True,
        facecolor=COLORS["bg"],
        edgecolor=COLORS["border"],
        labelcolor=COLORS["text"],
        bbox_to_anchor=(0.5, 0.0),
        borderpad=0.4,
        labelspacing=0.25,
        handlelength=1.0,
        handleheight=0.75,
    )

    plt.savefig(out_png, dpi=dpi, bbox_inches="tight", facecolor=COLORS["bg"])
    plt.close()
    print(f"  [plot] → {out_png}")

    return d


# ============================================================
# Main
# ============================================================
def main() -> None:
    ap = argparse.ArgumentParser(description="ORA enrichment of the reference condition: top pathways per cell type")
    ap.add_argument("--old_net_dir", required=True)
    ap.add_argument("--new_net_dir", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--fig_dir", required=True)
    ap.add_argument("--support_dir", required=True)
    ap.add_argument("--gene_universe_file", default="",
                help="Prebuilt gene universe file (one gene per line). "
                     "Skips support_dir scan entirely.")
    ap.add_argument("--uniprot_map", required=True)
    ap.add_argument("--universe_cache_prefix", default="")

    ap.add_argument("--baseline", required=True, help="the reference condition (its folder name)")
    ap.add_argument("--scopes", nargs="+", default=["global", "within_ct"])
    ap.add_argument("--kde_tags", nargs="*", default=None, help="KDE versions to include (default: all found)")

    ap.add_argument("--reactome_lib", default="Reactome_Pathways_2024")
    ap.add_argument("--gobp_lib", default="GO_Biological_Process_2025")
    ap.add_argument("--bioplanet_lib", default="BioPlanet_2019")
    ap.add_argument("--organism", default="Human")

    ap.add_argument("--alpha", type=float, default=0.01)
    ap.add_argument("--top_terms", type=int, default=20)

    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    fig_dir = Path(args.fig_dir)
    safe_mkdir(out_dir)
    safe_mkdir(fig_dir)

    # ------------------------------------------------------------
    # gene set libraries
    # ------------------------------------------------------------
    import gseapy as gp

    libs = [
        ("Reactome", args.reactome_lib),
        ("GO_BP", args.gobp_lib),
        ("BioPlanet", args.bioplanet_lib),
    ]

    genesets = {}
    for tag, lib in libs:
        try:
            genesets[tag] = gp.get_library(name=lib, organism=args.organism)
            print(f"[lib] {lib}: {len(genesets[tag])} terms")
        except Exception as e:
            print(f"[lib] WARNING: could not load {lib}: {e}")

    if not genesets:
        raise RuntimeError("No gene set libraries loaded.")

    # ------------------------------------------------------------
    # universe
    # ------------------------------------------------------------
    prot2gene = load_uniprot_map(Path(args.uniprot_map))

    cache_prot = None
    cache_gene = None
    if args.universe_cache_prefix.strip():
        pref = Path(args.universe_cache_prefix)
        cache_prot = Path(str(pref) + "_proteins.txt")
        cache_gene = Path(str(pref) + "_genes.txt")

    protein_univ = build_global_protein_universe(
        Path(args.support_dir),
        cache_prot,
        gene_universe_file=Path(args.gene_universe_file) if args.gene_universe_file.strip() else None
    )

    if cache_gene and cache_gene.exists() and cache_gene.stat().st_size > 0:
        gene_univ = {
            g for g in pd.read_csv(cache_gene, header=None)[0].astype(str).str.strip()
            if g
        }
    else:
        gene_univ = map_ids_to_genes(protein_univ, prot2gene)
        if cache_gene:
            cache_gene.parent.mkdir(parents=True, exist_ok=True)
            pd.Series(sorted(gene_univ)).to_csv(cache_gene, index=False, header=False)

    gene_bg = sorted(gene_univ)
    gene_bg_set = set(gene_bg)

    print(f"[INFO] Background: {len(gene_bg)} genes | {len(protein_univ)} proteins")

    # ------------------------------------------------------------
    # run
    # ------------------------------------------------------------
    summary_rows = []

    for net_label, net_dir in [("old", Path(args.old_net_dir)), ("new", Path(args.new_net_dir))]:
        print(f"\n[NET] {net_label} → {net_dir}")

        if not net_dir.is_dir():
            print(f"  [SKIP] not a valid directory: {net_dir}")
            continue

        files_df = find_node_files(net_dir, args.scopes)
        files_df = select_best_old(files_df)

        if files_df.empty:
            print(f"  [SKIP] no node files found under {net_dir} for scopes={args.scopes}")
            continue

        if args.kde_tags:
            if "kde" not in files_df.columns:
                print("  [SKIP] 'kde' column missing after discovery")
                continue
            files_df = files_df[files_df["kde"].isin(args.kde_tags)]
            if files_df.empty:
                print(f"  [SKIP] no files remaining after kde_tags filter {args.kde_tags}")
                continue

        files_df = files_df[files_df["cond"] == args.baseline].copy()
        if files_df.empty:
            print(f"  [SKIP] no baseline '{args.baseline}' files left after filtering")
            continue

        print(f"  Found {len(files_df)} {args.baseline} node files")

        for _, row in files_df.iterrows():
            scope = row["scope"]
            cell_type = row["cell_type"]
            kde = row["kde"]
            node_file = Path(row["node_file"])

            nodes = load_node_set(node_file)
            gene_set = map_ids_to_genes(nodes, prot2gene)
            q_ref = sorted(g for g in gene_set if g in gene_bg_set)

            print(f"\n  [{net_label}] {scope}/{cell_type}/{kde} | {args.baseline}={len(q_ref)} genes")

            if len(q_ref) < 3:
                print("    [SKIP] too few genes for ORA")
                continue

            for lib_tag, gs in genesets.items():
                res = normalize_enrich_df(run_ora(q_ref, gs, gene_bg))
                res = res[res["FDR"] <= args.alpha].copy()
                res = res.sort_values("score", ascending=False).reset_index(drop=True)

                base_out = out_dir / net_label / scope / kde / lib_tag / cell_type
                base_fig = fig_dir / net_label / scope / kde / lib_tag / cell_type
                safe_mkdir(base_out)
                safe_mkdir(base_fig)

                stem = f"ORxFDR__{args.baseline}__alpha{args.alpha}"

                # full table
                res.to_csv(base_out / f"{stem}__ALL.csv", index=False)

                # top table
                top_df = res.head(args.top_terms).copy()
                top_df.to_csv(base_out / f"{stem}__top{args.top_terms}.csv", index=False)

                # plot
                plot_png = base_fig / f"{args.baseline}_top_pathways__alpha{args.alpha}__top{args.top_terms}.png"
                title = (
                    f"{lib_tag} | {args.baseline} top pathways | "
                    f"{cell_type} | {net_label} | {scope} | {kde} | alpha={args.alpha}"
                )
                plot_df = plot_reference_top_terms(
                    df=res,
                    out_png=plot_png,
                    title=title,
                    top_terms=args.top_terms,
                    label=args.baseline,
                )

                if not plot_df.empty:
                    plot_df = plot_df.copy()
                    plot_df.insert(0, "plot_order", range(len(plot_df)))
                    plot_df.to_csv(
                        base_out / f"{stem}__plot_top{args.top_terms}.csv",
                        index=False,
                    )

                summary_rows.append({
                    "net_label": net_label,
                    "scope": scope,
                    "cell_type": cell_type,
                    "kde": kde,
                    "library": lib_tag,
                    "baseline": args.baseline,
                    "alpha": args.alpha,
                    "top_terms": args.top_terms,
                    "gene_bg_n": len(gene_bg),
                    "ref_genes_n": len(q_ref),
                    "n_enriched_terms": int(res.shape[0]),
                    "top_score": float(res["score"].max()) if not res.empty else np.nan,
                    "plot_png": str(plot_png),
                    "table_all": str(base_out / f"{stem}__ALL.csv"),
                    "table_top": str(base_out / f"{stem}__top{args.top_terms}.csv"),
                    "table_plot": str(base_out / f"{stem}__plot_top{args.top_terms}.csv"),
                    "node_file": str(node_file),
                })

    summary_out = out_dir / f"decision_summary__{args.baseline}_only.csv"
    pd.DataFrame(summary_rows).to_csv(summary_out, index=False)

    print(f"\n[DONE] Summary        → {summary_out}")
    print(f"[DONE] Tables/plots   → {out_dir} / {fig_dir}")


if __name__ == "__main__":
    main()