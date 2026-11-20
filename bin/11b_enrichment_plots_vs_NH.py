#!/usr/bin/env python3
"""
11b_enrichment_plots_vs_NH.py

The plots of the original 07_summarize_enrichr_disease_vs_NH.py (mirror single-pair, split,
all-diseases, Δ heatmap), redrawn from the step-11 tables, with the ★ / * taken from the
Fisher differential test (`sig_diff`) instead of the permutation test.

No ORA or permutations are rerun: bar lengths and Δ come straight from step 11
(score = log2(OR) x -log10(FDR), same ORA, universe and alpha as 07), so the plots are
identical in content to 07's except for which terms carry a star.

Input   <tab_root>/<scope>/<kde>/<library>/<cell_type>/ORxFDR__NH_vs_<cond>__alpha<a>__ALL.csv  (step 11)
Output  <fig_dir>/<scope>/<kde>/<library>/<cell_type>/
            mirror__NH_vs_<cond>__alpha<a>__top<N>.png
            mirror__NH_vs_<cond>__alpha<a>__split_top<N>.png
            mirror__NH_vs_all_diseases__alpha<a>__top<N>.png
            heatmap__NH_vs_all_diseases__alpha<a>__top<N>.png
        <tab_root>/<scope>/<kde>/<library>/<cell_type>/   the exact rows shown in each plot (*_plot_/split_/heatmap_ CSVs)

Jupyter:
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location("p11b", ".../scripts/pipeline/11b_enrichment_plots_vs_NH.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    m.main(["--tab_root", ".../NH_vs_diseases_fisher_custom_layers", "--fig_dir", ".../figures/..."])
Cluster: 11b_enrichment_plots_vs_NH.slurm  (after step 11)
"""
import argparse
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D


DISEASE_PALETTE = {
    "DCM":          "#e8560a",
    "HCM":          "#e11d48",
    "NF":  "#7B6BB0",
    "MI_fibrotic":  "#a855f7",
    "MI_ischaemic": "#10b981",
}
DEFAULT_PALETTE = ["#e8560a","#3b82f6","#a855f7","#10b981",
                   "#f43f5e","#eab308","#06b6d4","#8b5cf6"]

COLORS = {
    "NH":     "#1d6fba",
    "sig":    "#16a34a",
    "bg":     "#ffffff",
    "border": "#dee2e6",
    "text":   "#212529",
    "muted":  "#6c757d",
}


# legend text for the significance marks (set in main from the step-11 settings)
SIG_LABEL = "Fisher diff. test: BH q < 0.05, diff-OR ≥ 2, ≥ 3 genes"


def safe_mkdir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


# ============================================================
# Shared plot helpers
# ============================================================
def _disease_color(disease: str, idx: int) -> str:
    return DISEASE_PALETTE.get(disease,
           DEFAULT_PALETTE[idx % len(DEFAULT_PALETTE)])


def _draw_overlapping_bars(
    ax, data: pd.DataFrame, dis_color: str,
    max_score: float, bar_h: float = 0.38,
) -> None:
    """
    Shared bar-drawing routine used by both single-pair and split plots.
    Draws row highlights, disease bar (behind), NH bar (front, 72% alpha),
    * significance markers, and left-aligned term labels.

    data must be reset-indexed with columns: NH_score, dis_score, sig_perm, Term.
    """
    for i, row in data.iterrows():
        if row["sig_perm"]:
            ax.axhspan(i - 0.43, i + 0.43,
                       color=COLORS["sig"], alpha=0.07, zorder=0)

    for i, row in data.iterrows():
        ax.barh(i, float(row["dis_score"]), height=bar_h,
                color=dis_color, alpha=1.0, zorder=2,
                edgecolor="none", linewidth=0)
        ax.barh(i, float(row["NH_score"]), height=bar_h,
                color=COLORS["NH"], alpha=0.72, zorder=3,
                edgecolor="none", linewidth=0)

    for i, row in data.iterrows():
        if row["sig_perm"]:
            bigger = max(float(row["NH_score"]), float(row["dis_score"]))
            ax.text(bigger + max_score * 0.012, i, "*",
                    color=COLORS["sig"], fontsize=17,
                    fontweight="bold", va="center", zorder=5)

    for i, row in data.iterrows():
        is_sig = bool(row["sig_perm"])
        term   = str(row["Term"])
        term_s = term if len(term) <= 70 else term[:68] + "…"
        ax.text(-max_score * 0.010, i, term_s,
                ha="right", va="center",
                color=COLORS["text"],
                fontsize=16,
                fontweight="bold" if is_sig else "normal",
                zorder=5)


def _style_bar_ax(ax, n: int, max_score: float) -> None:
    """Apply common axis styling for a horizontal bar subplot."""
    for sp in ax.spines.values():
        sp.set_color(COLORS["border"]); sp.set_linewidth(0.8)
    ax.xaxis.grid(True, color=COLORS["border"], linewidth=0.5,
                  linestyle="--", zorder=0)
    ax.set_axisbelow(True)
    x_max = max_score * 1.005
    ax.set_yticks([])
    ax.set_xlim(-x_max * 0.003, x_max)
    ax.set_ylim(-0.48, n - 0.52)
    ax.axvline(0, color=COLORS["border"], linewidth=1.2, zorder=1)
    ax.tick_params(colors=COLORS["muted"], labelsize=15)
    for lbl in ax.get_xticklabels():
        lbl.set_color(COLORS["muted"])


def _shared_legend(fig, baseline: str, disease: str, dis_color: str) -> None:
    """Attach a shared legend at the bottom of the figure."""
    legend_els = [
        mpatches.Patch(facecolor=dis_color, alpha=1.0,
                       label=f"{disease}  (behind — exposed = dominates)"),
        mpatches.Patch(facecolor=COLORS["NH"], alpha=1.0,
                       label=f"{baseline}  (front — exposed = dominates)"),
        mpatches.Patch(facecolor=COLORS["sig"], alpha=0.15,
                       label=f"sig. differential  "
                             f"({SIG_LABEL})"),
        Line2D([0], [0], marker="*", color=COLORS["sig"], linestyle="None",
               markersize=17, label="* sig. differential"),
    ]
    fig.legend(
        handles=legend_els,
        loc="lower center", ncol=2,
        fontsize=14, frameon=True,
        facecolor=COLORS["bg"],
        edgecolor=COLORS["border"],
        labelcolor=COLORS["text"],
        bbox_to_anchor=(0.5, 0.0),
        borderpad=0.4,
        labelspacing=0.25,
        handlelength=1.0,
        handleheight=0.75,
    )


# ============================================================
# PLOT 1 — single pair overlapping bars
# ============================================================
def mirror_plot_single_pair(
    merged: pd.DataFrame,
    out_png: Path,
    title: str,
    baseline: str,
    disease: str,
    dis_color: str,
    top_terms: int = 20,
    dpi: int = 250,
) -> pd.DataFrame:
    """
    Single-panel overlapping bar plot.
    Selection: top_terms by max(|NH_score|, |dis_score|).
    Returns exact rows shown, in plot order.
    """
    d = merged.copy()
    d["__maxabs__"] = np.maximum(d["NH_score"].abs(), d["dis_score"].abs())
    d = (d.sort_values("__maxabs__", ascending=True)
          .drop(columns="__maxabs__")
          .tail(top_terms)
          .reset_index(drop=True))
    n = len(d)
    if n == 0:
        return d

    if "sig_perm" not in d.columns:
        d["sig_perm"] = False

    max_score = max(d["NH_score"].abs().max(), d["dis_score"].abs().max(), 1.0)

    leg_frac = 0.16
    row_h    = 0.60
    fig_h    = max(5.0, n * row_h + 2.0)
    fig_w    = 12

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor=COLORS["bg"])
    ax.set_position([0.0, leg_frac + 0.04, 1.0, 1.0 - leg_frac - 0.09])
    ax.set_facecolor(COLORS["bg"])
    fig.suptitle(title, color=COLORS["text"], fontsize=17,
                 fontweight="bold", y=0.997)

    _draw_overlapping_bars(ax, d, dis_color, max_score)
    _style_bar_ax(ax, n, max_score)
    ax.set_xlabel("score  =  log₂(OR) × −log₁₀(FDR)",
                  color=COLORS["muted"], fontsize=16)
    _shared_legend(fig, baseline, disease, dis_color)

    plt.savefig(out_png, dpi=dpi, bbox_inches="tight",
                facecolor=COLORS["bg"])
    plt.close()
    print(f"  [plot] → {out_png}")

    return d


# ============================================================
# PLOT 2 — split NH-dominant / disease-dominant two-panel plot
# ============================================================
def mirror_plot_split_pair(
    merged: pd.DataFrame,
    out_png: Path,
    title: str,
    baseline: str,
    disease: str,
    dis_color: str,
    top_terms: int = 20,
    dpi: int = 250,
) -> pd.DataFrame:
    """
    Two-panel split plot separating NH-dominant and disease-dominant terms.
    Returns combined table of both blocks with 'block' and 'plot_order' columns.
    """
    block_n = max(1, top_terms // 2)

    df = merged.copy()
    if "sig_perm" not in df.columns:
        df["sig_perm"] = False

    nh_block = (df[df["delta_NH_minus_dis"] > 0]
                .nlargest(block_n, "delta_NH_minus_dis")
                .sort_values("delta_NH_minus_dis", ascending=True)
                .reset_index(drop=True))

    dis_block = (df[df["delta_NH_minus_dis"] < 0]
                 .nsmallest(block_n, "delta_NH_minus_dis")
                 .sort_values("delta_NH_minus_dis", ascending=False)
                 .reset_index(drop=True))

    if nh_block.empty and dis_block.empty:
        return pd.DataFrame()

    all_scores = pd.concat([nh_block, dis_block])
    max_score = max(
        all_scores["NH_score"].abs().max(),
        all_scores["dis_score"].abs().max(),
        1.0,
    )

    n_nh  = len(nh_block)
    n_dis = len(dis_block)

    row_h   = 0.52
    fig_w   = 14
    leg_h   = 1.10
    n_total = n_nh + n_dis
    fig_h   = max(6.0, n_total * row_h + 3.5)
    hr      = [max(n_nh, 1), max(n_dis, 1)]

    fig, (ax_nh, ax_dis) = plt.subplots(
        2, 1,
        figsize=(fig_w, fig_h),
        facecolor=COLORS["bg"],
        gridspec_kw={"height_ratios": hr, "hspace": 0.38},
    )

    fig.subplots_adjust(
        left=0.38, right=0.97, top=0.93,
        bottom=leg_h / fig_h + 0.01,
    )
    fig.suptitle(title, color=COLORS["text"], fontsize=13,
                 fontweight="bold", x=0.67, y=0.985, ha="center")

    ax_nh.set_facecolor(COLORS["bg"])
    if n_nh > 0:
        _draw_overlapping_bars(ax_nh, nh_block, dis_color, max_score)
        _style_bar_ax(ax_nh, n_nh, max_score)
    else:
        ax_nh.text(0.5, 0.5, f"no terms more enriched in {baseline}",
                   ha="center", va="center", transform=ax_nh.transAxes,
                   color=COLORS["muted"], fontsize=13)
    ax_nh.set_title(
        f"More enriched in {baseline}  —  top {n_nh} by Δ ({baseline} − {disease})",
        color=COLORS["NH"], fontsize=12, fontweight="bold", loc="left", pad=5,
    )
    ax_nh.tick_params(labelbottom=False)
    ax_nh.set_xlabel("")

    ax_dis.set_facecolor(COLORS["bg"])
    if n_dis > 0:
        _draw_overlapping_bars(ax_dis, dis_block, dis_color, max_score)
        _style_bar_ax(ax_dis, n_dis, max_score)
    else:
        ax_dis.text(0.5, 0.5, f"no terms more enriched in {disease}",
                    ha="center", va="center", transform=ax_dis.transAxes,
                    color=COLORS["muted"], fontsize=13)
    ax_dis.set_title(
        f"More enriched in {disease}  —  top {n_dis} by |Δ| ({disease} − {baseline})",
        color=dis_color, fontsize=12, fontweight="bold", loc="left", pad=5,
    )
    ax_dis.set_xlabel(
        f"score  =  log₂(OR) × −log₁₀(FDR)   "
        f"[exposed blue = {baseline} dominates · exposed colour = {disease} dominates]",
        color=COLORS["muted"], fontsize=11,
    )

    _shared_legend(fig, baseline, disease, dis_color)

    plt.savefig(out_png, dpi=dpi, bbox_inches="tight",
                facecolor=COLORS["bg"])
    plt.close()
    print(f"  [plot] → {out_png}")

    nh_out  = nh_block.copy();  nh_out["block"]  = baseline; nh_out["plot_order"]  = range(len(nh_out))
    dis_out = dis_block.copy(); dis_out["block"] = disease;  dis_out["plot_order"] = range(len(dis_out))
    return pd.concat([nh_out, dis_out], ignore_index=True)


# ============================================================
# PLOT 3 helpers — heatmap term selection
# ============================================================

def _deduplicate_by_profile(
    terms: List[str],
    delta_table: pd.DataFrame,
    dis_cols: List[str],
    corr_thresh: float = 0.999,
) -> List[str]:
    """
    Remove near-identical terms whose delta profiles across all disease
    conditions share cosine similarity above corr_thresh.
    Keeps the first (highest-ranked) term in each cluster.
    """
    kept: List[str] = []
    profiles: List[np.ndarray] = []

    for t in terms:
        v  = delta_table.loc[t, dis_cols].fillna(0).values.astype(float)
        nv = np.linalg.norm(v)
        is_dup = False
        for kv in profiles:
            nkv = np.linalg.norm(kv)
            if nv == 0 and nkv == 0:
                is_dup = True; break
            if nv > 0 and nkv > 0 and np.dot(v, kv) / (nv * nkv) > corr_thresh:
                is_dup = True; break
        if not is_dup:
            kept.append(t)
            profiles.append(v)

    return kept


def _select_heatmap_terms(
    delta_table: pd.DataFrame,
    sig_table: pd.DataFrame,
    dis_cols: List[str],
    block_n: int,
    min_conditions_consistent: int = 2,
    consistent_frac: float = 0.5,
) -> Tuple[List[str], List[str]]:
    """
    Select heatmap rows balancing cross-condition consistency and
    condition-specific signals.

    Each block (NH-dominant and disease-dominant) is filled from two pools:

    Consistent pool  (consistent_frac × block_n slots)
        Ranked by mean delta across all diseases.
        Requires the correct sign in ≥ min_conditions_consistent diseases.
        Significant terms (sig in any condition) are prioritised.

    Specific pool  (remaining slots)
        Ranked by specificity score = max(|delta|) − mean(|delta| of the rest).
        A high score means one disease stands out far above the others.
        Sign guard: only terms whose mean delta is in the correct direction.
        Significant terms are prioritised.

    Near-identical delta profiles (cosine > 0.999) are deduplicated within
    each pool before final selection, removing redundant sub-pathways.

    Returns
    -------
    nh_terms  : List[str] — NH-dominant terms in display order
    dis_terms : List[str] — disease-dominant terms in display order
    """
    n_consistent = max(1, int(round(block_n * consistent_frac)))
    n_specific   = block_n - n_consistent

    mean_delta = delta_table[dis_cols].mean(axis=1)
    sig_any    = sig_table[dis_cols].fillna(False).any(axis=1)

    def _ranked(series: pd.Series, ascending: bool = False) -> List[str]:
        """Sort series, sig terms first within each rank tier."""
        s = series.dropna().sort_values(ascending=ascending)
        sig_mask = sig_any.reindex(s.index).fillna(False)
        return pd.concat([s[sig_mask], s[~sig_mask]]).index.tolist()

    def _specificity(row: pd.Series, negate: bool = False) -> float:
        """max(|delta|) minus mean of remaining |deltas|."""
        r    = (-row) if negate else row
        vals = r.dropna().abs()
        if len(vals) == 0: return 0.0
        if len(vals) == 1: return float(vals.iloc[0])
        return float(vals.max() - vals.drop(vals.idxmax()).mean())

    # ── NH block ──────────────────────────────────────────────────────
    nh_sign_count = (delta_table[dis_cols] > 0).sum(axis=1)
    nh_cons_pool  = mean_delta[
        (mean_delta > 0) & (nh_sign_count >= min_conditions_consistent)
    ]
    nh_cons_cands = _deduplicate_by_profile(
        _ranked(nh_cons_pool)[:block_n * 4], delta_table, dis_cols
    )
    consistent_nh = nh_cons_cands[:n_consistent]

    spec_nh = delta_table[dis_cols].apply(
        lambda row: _specificity(row)
        if not pd.isna(row).all() and row.mean() > 0 else 0.0,   # sign guard
        axis=1,
    )
    spec_nh_cands = _deduplicate_by_profile(
        _ranked(spec_nh[~spec_nh.index.isin(consistent_nh)])[:block_n * 4],
        delta_table, dis_cols,
    )
    specific_nh = [t for t in spec_nh_cands if t not in consistent_nh][:n_specific]
    nh_terms    = consistent_nh + specific_nh

    # ── disease block ─────────────────────────────────────────────────
    dis_sign_count = (delta_table[dis_cols] < 0).sum(axis=1)
    dis_cons_pool  = mean_delta[
        (mean_delta < 0) & (dis_sign_count >= min_conditions_consistent)
    ]
    dis_cons_cands = _deduplicate_by_profile(
        _ranked(dis_cons_pool, ascending=True)[:block_n * 4], delta_table, dis_cols
    )
    consistent_dis = dis_cons_cands[:n_consistent]

    spec_dis = delta_table[dis_cols].apply(
        lambda row: _specificity(row, negate=True)
        if not pd.isna(row).all() and row.mean() < 0 else 0.0,   # sign guard
        axis=1,
    )
    excluded = set(consistent_dis + nh_terms)
    spec_dis_cands = _deduplicate_by_profile(
        _ranked(spec_dis[~spec_dis.index.isin(excluded)])[:block_n * 4],
        delta_table, dis_cols,
    )
    specific_dis = [t for t in spec_dis_cands
                    if t not in consistent_dis + nh_terms][:n_specific]
    dis_terms    = consistent_dis + specific_dis

    return nh_terms, dis_terms


# ============================================================
# PLOT 3 — delta heatmap across all diseases  (table style)
# ============================================================
def mirror_plot_delta_heatmap(
    delta_table: pd.DataFrame,
    sig_table: pd.DataFrame,
    diseases: List[str],
    baseline: str,
    out_png: Path,
    title: str,
    top_terms: int = 20,
    dpi: int = 250,
) -> pd.DataFrame:
    """
    Table-style heatmap comparing Δ = NH − disease score across all diseases.

    Rows  : top (top_terms // 2) NH-dominant and top (top_terms // 2)
            disease-dominant terms, selected by _select_heatmap_terms()
            which balances cross-condition consistency with condition
            specificity and deduplicates redundant sub-pathway profiles.
    Columns : one per disease, colour-coded bold headers.
    Cells   : green (NH advantage) or red (disease advantage), with value
              + ★ for significant, '—' if absent in that comparison.
    Legend  : two gradient bars at the bottom.
    """
    block_n  = max(1, top_terms // 2)
    dis_cols = [d for d in diseases if d in delta_table.columns]
    if not dis_cols or delta_table.empty:
        return pd.DataFrame()

    # ── term selection ─────────────────────────────────────────────────
    nh_terms, dis_terms = _select_heatmap_terms(
        delta_table, sig_table, dis_cols, block_n
    )
    all_row_terms = nh_terms + dis_terms
    if not all_row_terms:
        return pd.DataFrame()

    nh_block_size  = len(nh_terms)
    dis_block_size = len(dis_terms)
    n_rows = len(all_row_terms)
    n_cols = len(dis_cols)

    # ── colour scale ───────────────────────────────────────────────────
    all_vals = delta_table.loc[all_row_terms, dis_cols].values.flatten()
    all_vals = all_vals[~np.isnan(all_vals)]
    abs_max  = float(np.percentile(np.abs(all_vals), 99)) if len(all_vals) else 1.0
    abs_max  = max(abs_max, 1.0)

    cmap_green = plt.cm.Greens
    cmap_red   = plt.cm.Reds

    def cell_facecolor(val: float) -> tuple:
        if np.isnan(val): return (0.97, 0.97, 0.97, 1.0)
        t = float(np.clip(abs(val) / abs_max, 0.0, 1.0))
        intensity = 0.15 + t * 0.72
        return cmap_green(intensity) if val >= 0 else cmap_red(intensity)

    def cell_textcolor(val: float) -> str:
        if np.isnan(val): return COLORS["muted"]
        t = float(np.clip(abs(val) / abs_max, 0.0, 1.0))
        if val >= 0:
            return "#1a4d2e" if t > 0.30 else "#2d6a4f"
        return "#5a0a0a" if t > 0.30 else "#7b1d1d"

    # ── figure geometry ────────────────────────────────────────────────
    row_h      = 0.30
    header_h   = 0.26
    block_h    = 0.22
    sep_h      = 0.06
    suptitle_h = 0.55
    legend_h   = 0.55
    pad_top    = 0.10
    pad_bot    = 0.10
    label_w_in = 3.6
    cell_w_in  = 1.15
    pad_in     = 0.30

    fig_w     = label_w_in + n_cols * cell_w_in + pad_in * 2
    content_h = (header_h + block_h + nh_block_size * row_h
                 + sep_h + block_h + dis_block_size * row_h)
    fig_h     = suptitle_h + pad_top + content_h + pad_bot + legend_h

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor=COLORS["bg"])
    ax.set_facecolor(COLORS["bg"])
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlim(-label_w_in, n_cols * cell_w_in + 0.05)
    ax.set_ylim(-legend_h, content_h + pad_top + 0.05)

    cpad = 0.04

    def draw_row(y_top, term, ri, is_nh_block):
        y_bot = y_top - row_h
        yc    = (y_top + y_bot) / 2
        if ri % 2 == 1:
            ax.add_patch(plt.Rectangle(
                (-label_w_in, y_bot), label_w_in + n_cols * cell_w_in, row_h,
                facecolor="#f7f7f7", edgecolor="none", zorder=0,
            ))
        term_s = term if len(term) <= 48 else term[:46] + "…"
        ax.text(-cpad * 2, yc, term_s,
                ha="right", va="center", color=COLORS["text"],
                fontsize=8.5,
                fontweight="bold" if is_nh_block else "normal", zorder=3)
        for ci, dis in enumerate(dis_cols):
            x0  = ci * cell_w_in
            val = (delta_table.loc[term, dis]
                   if term in delta_table.index and dis in delta_table.columns
                   else np.nan)
            is_sig = (bool(sig_table.loc[term, dis])
                      if term in sig_table.index and dis in sig_table.columns
                      and not pd.isna(sig_table.loc[term, dis]) else False)
            ax.add_patch(plt.Rectangle(
                (x0 + cpad, y_bot + cpad),
                cell_w_in - 2 * cpad, row_h - 2 * cpad,
                facecolor=cell_facecolor(val), edgecolor="none", zorder=2,
            ))
            if not np.isnan(val):
                ax.text(x0 + cell_w_in / 2, yc,
                        f"{'+'if val>=0 else''}{val:.1f}{'★'if is_sig else''}",
                        ha="center", va="center", color=cell_textcolor(val),
                        fontsize=8, fontweight="500", zorder=4)
            else:
                ax.text(x0 + cell_w_in / 2, yc, "—",
                        ha="center", va="center",
                        color=COLORS["muted"], fontsize=9, zorder=4)

    # ── draw top → bottom ──────────────────────────────────────────────
    y = content_h

    # column headers
    y -= header_h
    for ci, dis in enumerate(dis_cols):
        ax.text(ci * cell_w_in + cell_w_in / 2, y + header_h / 2, dis,
                ha="center", va="center",
                color=_disease_color(dis, diseases.index(dis)),
                fontsize=10, fontweight="bold", zorder=3)

    # NH block header
    y -= block_h
    ax.add_patch(plt.Rectangle(
        (-label_w_in, y), label_w_in + n_cols * cell_w_in, block_h,
        facecolor="#eaf3fb", edgecolor="none", zorder=0,
    ))
    ax.text(-label_w_in + cpad, y + block_h / 2, f"More enriched in {baseline}",
            ha="left", va="center", color=COLORS["NH"],
            fontsize=8.5, fontweight="bold", zorder=3)

    for ri, term in enumerate(nh_terms):
        y -= row_h
        draw_row(y + row_h, term, ri, is_nh_block=True)

    # separator
    y -= sep_h
    ax.plot([-label_w_in, n_cols * cell_w_in], [y + sep_h, y + sep_h],
            color=COLORS["border"], linewidth=1.2, zorder=3)

    # disease block header
    y -= block_h
    ax.add_patch(plt.Rectangle(
        (-label_w_in, y), label_w_in + n_cols * cell_w_in, block_h,
        facecolor="#fef3ef", edgecolor="none", zorder=0,
    ))
    ax.text(-label_w_in + cpad, y + block_h / 2, "More enriched in disease",
            ha="left", va="center", color="#c0392b",
            fontsize=8.5, fontweight="bold", zorder=3)

    for ri, term in enumerate(dis_terms):
        y -= row_h
        draw_row(y + row_h, term, ri, is_nh_block=False)

    # suptitle
    fig.text(0.5, 1.0 - 0.02 / fig_h, title,
             ha="center", va="top", color=COLORS["text"],
             fontsize=11, fontweight="bold")

    # colour legend gradient bars
    leg_y    = -legend_h + 0.10
    bar_w    = n_cols * cell_w_in * 0.38
    bar_h_l  = 0.10
    n_grad   = 120
    centre_x = n_cols * cell_w_in / 2

    for i in range(n_grad):
        t = i / (n_grad - 1)
        xi_g = centre_x - bar_w - 0.08 + i * (bar_w / n_grad)
        ax.add_patch(plt.Rectangle(
            (xi_g, leg_y), bar_w / n_grad, bar_h_l,
            facecolor=cmap_green(0.15 + t * 0.72), edgecolor="none", zorder=2,
        ))
        xi_r = centre_x + 0.08 + i * (bar_w / n_grad)
        ax.add_patch(plt.Rectangle(
            (xi_r, leg_y), bar_w / n_grad, bar_h_l,
            facecolor=cmap_red(0.15 + t * 0.72), edgecolor="none", zorder=2,
        ))

    ax.text(centre_x - bar_w / 2 - 0.08, leg_y - 0.04,
            f"0 → +{abs_max:.0f}  ({baseline} advantage)",
            ha="center", va="top", color=COLORS["muted"], fontsize=7)
    ax.text(centre_x + bar_w / 2 + 0.08, leg_y - 0.04,
            f"0 → −{abs_max:.0f}  (disease advantage)",
            ha="center", va="top", color=COLORS["muted"], fontsize=7)
    ax.text(centre_x, leg_y + bar_h_l / 2, "0",
            ha="center", va="center", color=COLORS["muted"], fontsize=7)
    ax.text(centre_x, leg_y - 0.18,
            f"★ sig. differential  ({SIG_LABEL})"
            "   |   — not enriched in either",
            ha="center", va="top", color=COLORS["muted"], fontsize=7)

    plt.savefig(out_png, dpi=dpi, bbox_inches="tight",
                facecolor=COLORS["bg"])
    plt.close()
    print(f"  [plot] → {out_png}")

    # ── return table ───────────────────────────────────────────────────
    out_rows = []
    for ri, term in enumerate(all_row_terms):
        row = {"Term": term,
               "block": baseline if ri < nh_block_size else "disease"}
        for dis in dis_cols:
            row[f"delta_{dis}"] = (
                delta_table.loc[term, dis]
                if term in delta_table.index and dis in delta_table.columns
                else np.nan
            )
            row[f"sig_{dis}"] = (
                bool(sig_table.loc[term, dis])
                if term in sig_table.index and dis in sig_table.columns
                and not pd.isna(sig_table.loc[term, dis])
                else False
            )
        out_rows.append(row)
    return pd.DataFrame(out_rows)


# ============================================================
# PLOT 4 — combined all-diseases overlapping bars
# ============================================================
def mirror_plot_all_diseases(
    score_matrix: pd.DataFrame,
    baseline: str,
    diseases: List[str],
    out_png: Path,
    title: str,
    sig_terms: Optional[Set[str]] = None,
    top_terms: int = 20,
    dpi: int = 250,
) -> pd.DataFrame:
    """
    Combined overlapping-bar plot for all diseases vs NH.
    Left side: NH. Right side: all disease bars overlapping.
    Sorted by max |Δ score| across all diseases.
    Returns exact rows shown, in plot order.
    """
    mat = score_matrix.copy()

    dis_cols = [d for d in diseases if d in mat.columns]
    if not dis_cols:
        return pd.DataFrame()

    mat["__maxdelta__"] = mat[dis_cols].subtract(
        mat[baseline], axis=0
    ).abs().max(axis=1)
    mat = (mat.sort_values("__maxdelta__", ascending=True)
              .drop(columns="__maxdelta__")
              .tail(top_terms))
    if mat.empty:
        return pd.DataFrame()

    mat["sig_any_disease"] = [
        (term in sig_terms) if sig_terms else False
        for term in mat.index
    ]

    terms = mat.index.tolist()
    n     = len(terms)
    max_score = max(
        mat[baseline].abs().max(),
        mat[dis_cols].abs().max().max(),
        1.0,
    )

    leg_frac = 0.16
    row_h    = 0.60
    fig_h    = max(5.0, n * row_h + 2.0)
    fig_w    = 14

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), facecolor=COLORS["bg"])
    ax.set_position([0.0, leg_frac + 0.04, 1.0, 1.0 - leg_frac - 0.09])
    ax.set_facecolor(COLORS["bg"])
    fig.suptitle(title, color=COLORS["text"], fontsize=17,
                 fontweight="bold", y=0.997)

    for sp in ax.spines.values():
        sp.set_color(COLORS["border"]); sp.set_linewidth(0.8)
    ax.xaxis.grid(True, color=COLORS["border"], linewidth=0.5,
                  linestyle="--", zorder=0)
    ax.set_axisbelow(True)

    if sig_terms:
        for i, term in enumerate(terms):
            if term in sig_terms:
                ax.axhspan(i - 0.43, i + 0.43,
                           color=COLORS["sig"], alpha=0.07, zorder=0)

    bar_h = 0.40

    for i, term in enumerate(terms):
        nh_val = float(mat.loc[term, baseline])
        ax.barh(i, -nh_val, height=bar_h,
                color=COLORS["NH"], alpha=0.85, zorder=2,
                edgecolor="none", linewidth=0)

    for i, term in enumerate(terms):
        scored = sorted(
            [(float(mat.loc[term, dis]), _disease_color(dis, idx), dis)
             for idx, dis in enumerate(dis_cols)],
            key=lambda x: x[0], reverse=True
        )
        for layer, (val, col, _dis) in enumerate(scored):
            alpha = 1.0 if layer == 0 else max(0.55, 0.85 - layer * 0.12)
            ax.barh(i, val, height=bar_h,
                    color=col, alpha=alpha, zorder=2 + layer,
                    edgecolor="none", linewidth=0)

    max_nh_bar  = mat[baseline].abs().max()
    max_dis_bar = mat[dis_cols].abs().max().max()
    left_limit  = -(max_nh_bar  * 1.005)
    right_limit =   max_dis_bar * 1.02

    if sig_terms:
        for i, term in enumerate(terms):
            if term in sig_terms:
                max_right = max(
                    (float(mat.loc[term, d]) for d in dis_cols), default=0.0
                )
                ax.text(max_right + max_dis_bar * 0.012, i, "*",
                        color=COLORS["sig"], fontsize=17,
                        fontweight="bold", va="center", zorder=10)

    label_x = -(max_nh_bar * 0.025)
    for i, term in enumerate(terms):
        is_sig = bool(sig_terms and term in sig_terms)
        term_s = term if len(term) <= 55 else term[:53] + "…"
        ax.text(label_x, i, term_s,
                ha="right", va="center", color=COLORS["text"],
                fontsize=16,
                fontweight="bold" if is_sig else "normal", zorder=5)

    ax.set_yticks([])
    ax.set_xlim(left_limit, right_limit)
    ax.set_ylim(-0.48, n - 0.52)
    ax.axvline(0, color=COLORS["border"], linewidth=1.4, zorder=1)
    ax.set_xlabel(f"← {baseline} score  |  disease score →",
                  color=COLORS["muted"], fontsize=16)
    ax.tick_params(colors=COLORS["muted"], labelsize=15)
    ticks = [t for t in ax.get_xticks()
             if left_limit * 1.05 <= t <= right_limit * 1.05]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{abs(t):.0f}" for t in ticks],
                       color=COLORS["muted"], fontsize=15)

    legend_els = [
        mpatches.Patch(facecolor=COLORS["NH"], alpha=0.85,
                       label=f"{baseline}  (← left side)"),
    ]
    for idx_d, dis in enumerate(dis_cols):
        legend_els.append(
            mpatches.Patch(facecolor=_disease_color(dis, idx_d), alpha=0.85,
                           label=f"{dis}  (→ right side)")
        )
    legend_els += [
        mpatches.Patch(facecolor=COLORS["sig"], alpha=0.15,
                       label=f"sig. differential (any disease)  "
                             f"{SIG_LABEL}"),
        Line2D([0], [0], marker="*", color=COLORS["sig"], linestyle="None",
               markersize=17, label="* sig. differential"),
    ]
    fig.legend(
        handles=legend_els,
        loc="lower center", ncol=min(3, len(legend_els)),
        fontsize=16, frameon=True,
        facecolor=COLORS["bg"], edgecolor=COLORS["border"],
        labelcolor=COLORS["text"], bbox_to_anchor=(0.5, 0.0),
        borderpad=0.5, labelspacing=0.30,
        handlelength=1.0, handleheight=0.80,
    )
    plt.savefig(out_png, dpi=dpi, bbox_inches="tight",
                facecolor=COLORS["bg"])
    plt.close()
    print(f"  [plot] → {out_png}")

    return mat


# ============================================================
# Main — read step-11 tables, draw 07's plots with sig = sig_diff
# ============================================================
def _load_pair(f: Path, sig_col: str) -> pd.DataFrame:
    d = pd.read_csv(f)
    for c in ("NH_score", "dis_score"):
        d[c] = pd.to_numeric(d.get(c, 0.0), errors="coerce").fillna(0.0)
    if "delta_NH_minus_dis" not in d:
        d["delta_NH_minus_dis"] = d.NH_score - d.dis_score
    s = d[sig_col] if sig_col in d else False
    d["sig_perm"] = pd.Series(s, index=d.index).astype(str).str.lower().isin(["true", "1"])  # name used by 07's plot code
    return d


def main(argv=None) -> None:
    global SIG_LABEL
    ap = argparse.ArgumentParser(description="07-style enrichment plots from step-11 Fisher tables")
    ap.add_argument("--tab_root", required=True, help="step-11 --out_dir")
    ap.add_argument("--fig_dir", required=True)
    ap.add_argument("--baseline", default="NH")
    ap.add_argument("--diseases", nargs="+", default=["DCM", "HCM", "MI_fibrotic", "MI_ischaemic"],
                    help="column order of the heatmap / colour order")
    ap.add_argument("--scope", default="global")
    ap.add_argument("--kde", default="KDE_0.7")
    ap.add_argument("--libs", nargs="+", default=["Reactome", "GO_BP", "BioPlanet"])
    ap.add_argument("--alpha", default="0.01", help="as in the step-11 file names")
    ap.add_argument("--top_terms", type=int, default=20)
    ap.add_argument("--sig_col", default="sig_diff")
    ap.add_argument("--sig_label", default=SIG_LABEL)
    ap.add_argument("--layout_tag", default="new", help="shown in the titles (07 used 'new')")
    ap.add_argument("--dpi", type=int, default=250)
    args, _ = ap.parse_known_args(argv)
    SIG_LABEL = args.sig_label

    root = Path(args.tab_root) / args.scope / args.kde
    n_plots = 0
    for lib in args.libs:
        lib_dir = root / lib
        if not lib_dir.is_dir():
            print(f"[skip] no tables for {lib}: {lib_dir}"); continue
        for ct_dir in sorted(p for p in lib_dir.iterdir() if p.is_dir() and not p.name.startswith("_")):
            ct = ct_dir.name
            base_fig = Path(args.fig_dir) / args.scope / args.kde / lib / ct
            safe_mkdir(base_fig)
            found = [d for d in args.diseases
                     if (ct_dir / f"ORxFDR__{args.baseline}_vs_{d}__alpha{args.alpha}__ALL.csv").exists()]
            if not found:
                continue
            tag = f"{ct} | {args.layout_tag} | {args.scope} | {args.kde} | alpha={args.alpha}"
            nh_scores: Dict[str, float] = {}
            dis_scores: Dict[str, pd.Series] = {}
            hm_delta: Dict[str, pd.Series] = {}
            hm_sig: Dict[str, pd.Series] = {}
            sig_any: Set[str] = set()

            for dis in found:
                m = _load_pair(ct_dir / f"ORxFDR__{args.baseline}_vs_{dis}__alpha{args.alpha}__ALL.csv", args.sig_col)
                if m.empty:
                    continue
                col = _disease_color(dis, args.diseases.index(dis))
                stem = f"ORxFDR__{args.baseline}_vs_{dis}__alpha{args.alpha}"

                d1 = mirror_plot_single_pair(
                    m, base_fig / f"mirror__{args.baseline}_vs_{dis}__alpha{args.alpha}__top{args.top_terms}.png",
                    f"{lib} | {dis}(behind) vs {args.baseline}(front) | {tag}",
                    args.baseline, dis, col, args.top_terms, args.dpi)
                if not d1.empty:
                    d1.insert(0, "plot_order", range(len(d1)))
                    d1.to_csv(ct_dir / f"{stem}__plot_top{args.top_terms}.csv", index=False)
                d2 = mirror_plot_split_pair(
                    m, base_fig / f"mirror__{args.baseline}_vs_{dis}__alpha{args.alpha}__split_top{args.top_terms}.png",
                    f"{lib} | {dis} vs {args.baseline} (split) | {tag}",
                    args.baseline, dis, col, args.top_terms, args.dpi)
                if not d2.empty:
                    d2.to_csv(ct_dir / f"{stem}__split_top{args.top_terms}.csv", index=False)
                n_plots += 2

                ms = m.set_index("Term")
                for t, v in ms.NH_score.items():          # NH network is the same in every pair
                    if v != 0:
                        nh_scores[t] = v
                dis_scores[dis] = ms.dis_score
                hm_delta[dis] = ms.delta_NH_minus_dis
                hm_sig[dis] = ms.sig_perm
                sig_any |= set(ms.index[ms.sig_perm])

            if not dis_scores:
                continue
            terms = sorted(set(nh_scores) | set().union(*[s.index for s in dis_scores.values()]))
            mat = pd.DataFrame({args.baseline: pd.Series(nh_scores).reindex(terms).fillna(0.0)}, index=terms)
            for dis, s in dis_scores.items():
                mat[dis] = s[~s.index.duplicated()].reindex(terms).fillna(0.0)
            order = [d for d in args.diseases if d in dis_scores]

            comb = mirror_plot_all_diseases(
                mat, args.baseline, order,
                base_fig / f"mirror__{args.baseline}_vs_all_diseases__alpha{args.alpha}__top{args.top_terms}.png",
                f"{lib} | {args.baseline}(left) vs diseases(right) | {tag}",
                sig_terms=sig_any, top_terms=args.top_terms, dpi=args.dpi)
            if not comb.empty:
                comb = comb.copy(); comb.insert(0, "plot_order", range(len(comb))); comb.index.name = "Term"
                comb.reset_index().to_csv(
                    ct_dir / f"ORxFDR__{args.baseline}_vs_all_diseases__alpha{args.alpha}__plot_top{args.top_terms}.csv", index=False)

            delta_df = pd.DataFrame({d: hm_delta[d][~hm_delta[d].index.duplicated()].reindex(terms) for d in order}, index=terms)
            sig_df = pd.DataFrame({d: hm_sig[d][~hm_sig[d].index.duplicated()].reindex(terms) for d in order}, index=terms)
            hm = mirror_plot_delta_heatmap(
                delta_df, sig_df, order, args.baseline,
                base_fig / f"heatmap__{args.baseline}_vs_all_diseases__alpha{args.alpha}__top{args.top_terms}.png",
                f"{lib} | Δ (NH − disease) heatmap | {tag}", args.top_terms, args.dpi)
            if not hm.empty:
                hm.to_csv(ct_dir / f"heatmap__{args.baseline}_vs_all_diseases__alpha{args.alpha}__top{args.top_terms}.csv", index=False)
            n_plots += 2
            print(f"  {lib:9s} {ct:18s} diseases={','.join(order)}  sig terms (any)={len(sig_any)}")
    print(f"[DONE] {n_plots} plots -> {args.fig_dir}")


if __name__ == "__main__":
    main()
