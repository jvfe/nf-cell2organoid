#!/usr/bin/env python3
"""
Generate publication-quality figures and summary tables for the cell2seeds
Spatial CCC Benchmark Quarto Report from the aggregated CSVs in docs/benchmark_report/data/.
"""

from __future__ import annotations

import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
mpl.rcParams["axes.edgecolor"] = "#333333"
mpl.rcParams["axes.linewidth"] = 0.8

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "report_data") if os.path.exists(os.path.join(BASE_DIR, "report_data")) else os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# Okabe-Ito colorblind-safe palette
OKABE_ITO = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "green": "#009E73",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "skyblue": "#56B4E9",
    "yellow": "#F0E442",
    "black": "#000000",
    "grey": "#7F7F7F",
}

RUN_ORDER = [
    "00_no_spatial",
    "2A_post_A",
    "2A_post_B",
    "2A_post_D",
    "2A_post_D_gate50",
    "2A_post_BD",
    "2B_inloop_A",
    "2B_inloop_B",
    "2B_inloop_D",
    "2B_inloop_BD",
]

RUN_SHORT = {
    "00_no_spatial": "Baseline (None)",
    "2A_post_A": "2A Post: A",
    "2A_post_B": "2A Post: B",
    "2A_post_D": "2A Post: D (soft)",
    "2A_post_D_gate50": "2A Post: D (gate>=50%)",
    "2A_post_BD": "2A Post: B+D",
    "2B_inloop_A": "2B In-Loop: A",
    "2B_inloop_B": "2B In-Loop: B",
    "2B_inloop_D": "2B In-Loop: D (soft)",
    "2B_inloop_BD": "2B In-Loop: B+D",
}


def fig1_spatial_priors():
    """Figure 1: Spatial cell-type co-localisation priors (Strategy A vs B) in Control vs Ischemia."""
    df_p = pd.read_csv(os.path.join(DATA_DIR, "spatial_prior_ct_all.csv"))
    bench_cts = [
        "Cardiomyocyte", "Cycling_cells", "Endothelial", "Fibroblast",
        "Lymphoid", "Myeloid", "Neuronal", "Pericyte", "vSMCs",
    ]
    df_p = df_p[df_p["source"].isin(bench_cts) & df_p["target"].isin(bench_cts)].copy()
    cts = sorted(df_p["source"].unique())
    n_ct = len(cts)

    fig = plt.figure(figsize=(14.5, 9.5), layout="constrained")
    gs = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.0, 1.08])

    panels = [
        (0, 0, "control", "prior_contact", "A. Control: Contact ($P_{\\mathrm{contact}}$, 0–1 hops)"),
        (0, 1, "control", "prior_secreted", "B. Control: Secreted ($P_{\\mathrm{secreted}}$, $\\lambda=1.5$)"),
        (1, 0, "ischemia", "prior_contact", "D. Ischemia: Contact ($P_{\\mathrm{contact}}$, 0–1 hops)"),
        (1, 1, "ischemia", "prior_secreted", "E. Ischemia: Secreted ($P_{\\mathrm{secreted}}$, $\\lambda=1.5$)"),
    ]

    cmap = mpl.colormaps["YlGnBu"]
    norm = mpl.colors.Normalize(vmin=0.05, vmax=1.0)
    im_last = None

    for r_i, c_i, cond, col, title in panels:
        ax = fig.add_subplot(gs[r_i, c_i])
        sub = df_p[df_p["condition"] == cond].pivot(index="source", columns="target", values=col).reindex(index=cts, columns=cts)
        mat = sub.to_numpy(dtype=float)
        im_last = ax.imshow(mat, cmap=cmap, norm=norm, aspect="equal")
        ax.set_xticks(range(n_ct))
        ax.set_yticks(range(n_ct))
        ax.set_xticklabels(cts, rotation=45, ha="right", fontsize=8.5)
        ax.set_yticklabels(cts, fontsize=8.5)
        ax.set_title(title, fontsize=9.8, fontweight="bold", pad=6)
        for i in range(n_ct):
            for j in range(n_ct):
                val = mat[i, j]
                if np.isfinite(val):
                    txt_color = "white" if val >= 0.58 else "#111111"
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7.2, color=txt_color)

    cbar = fig.colorbar(im_last, ax=[fig.axes[0], fig.axes[1], fig.axes[2], fig.axes[3]], shrink=0.62, pad=0.025)
    cbar.set_label("Spatial Co-localisation Prior Weight $P_{s,t} \\in [0.05, 1.0]$", fontsize=9)

    # Panel C (top-right): Difference Ischemia - Control in Contact Prior
    ax_diff = fig.add_subplot(gs[0, 2])
    p_ctrl = df_p[df_p["condition"] == "control"].pivot(index="source", columns="target", values="prior_contact").reindex(index=cts, columns=cts)
    p_isch = df_p[df_p["condition"] == "ischemia"].pivot(index="source", columns="target", values="prior_contact").reindex(index=cts, columns=cts)
    diff_mat = (p_isch - p_ctrl).to_numpy(dtype=float)
    norm_d = mpl.colors.TwoSlopeNorm(vmin=-0.45, vcenter=0.0, vmax=0.45)
    im_d = ax_diff.imshow(diff_mat, cmap="RdBu_r", norm=norm_d, aspect="equal")
    ax_diff.set_xticks(range(n_ct))
    ax_diff.set_yticks(range(n_ct))
    ax_diff.set_xticklabels(cts, rotation=45, ha="right", fontsize=8.5)
    ax_diff.set_yticklabels(cts, fontsize=8.5)
    ax_diff.set_title("C. Remodeling: $\\Delta P_{\\mathrm{contact}}$ (Ischemia $-$ Control)", fontsize=10, fontweight="bold", pad=6)
    for i in range(n_ct):
        for j in range(n_ct):
            if i == j:
                continue
            val = diff_mat[i, j]
            if np.isfinite(val):
                txt_color = "white" if abs(val) >= 0.24 else "#111111"
                ax_diff.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=6.5, color=txt_color)
    cbar_d = fig.colorbar(im_d, ax=ax_diff, shrink=0.78, pad=0.03)
    cbar_d.set_label("$\\Delta P_{\\mathrm{contact}}$", fontsize=8.5)

    # Panel F (bottom-right): Off-diagonal distribution comparison (Contact vs Secreted vs Long-range)
    ax_box = fig.add_subplot(gs[1, 2])
    off_df = df_p[df_p["source"] != df_p["target"]].copy()
    positions = [1, 2, 3.5, 4.5]
    data_list = [
        off_df.loc[off_df["condition"] == "control", "prior_contact"].values,
        off_df.loc[off_df["condition"] == "control", "prior_secreted"].values,
        off_df.loc[off_df["condition"] == "ischemia", "prior_contact"].values,
        off_df.loc[off_df["condition"] == "ischemia", "prior_secreted"].values,
    ]
    colors_box = [OKABE_ITO["blue"], OKABE_ITO["skyblue"], OKABE_ITO["vermilion"], OKABE_ITO["orange"]]
    bp = ax_box.boxplot(
        data_list,
        positions=positions,
        widths=0.55,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#111111", "linewidth": 1.6},
    )
    for patch, col in zip(bp["boxes"], colors_box):
        patch.set_facecolor(col)
        patch.set_alpha(0.75)

    rng = np.random.default_rng(42)
    for pos, vals, col in zip(positions, data_list, colors_box):
        jitter = rng.uniform(-0.14, 0.14, size=len(vals))
        ax_box.scatter(pos + jitter, vals, color=col, edgecolor="#222222", linewidth=0.4, s=18, alpha=0.8, zorder=3)

    ax_box.axhline(1.0, color=OKABE_ITO["green"], linestyle="--", linewidth=1.2, label="Long-range / Autocrine ($P=1.0$)")
    ax_box.set_xticks(positions)
    ax_box.set_xticklabels(["Control\nContact\n(Strat A/B)", "Control\nSecreted\n(Strat B)", "Ischemia\nContact\n(Strat A/B)", "Ischemia\nSecreted\n(Strat B)"], fontsize=8.5)
    ax_box.set_ylabel("Off-Diagonal Spatial Prior ($s \\neq t$)", fontsize=9)
    ax_box.set_ylim(0.0, 1.08)
    ax_box.set_title("F. Off-Diagonal Prior Distributions ($n=72$ pairs)", fontsize=10, fontweight="bold", pad=6)
    ax_box.legend(loc="lower right", fontsize=8, frameon=True)
    ax_box.grid(axis="y", linestyle=":", alpha=0.5)

    fig.savefig(os.path.join(FIG_DIR, "fig1_spatial_priors_architecture.png"), dpi=300)
    plt.close(fig)


def fig2_strategy_d_and_slides():
    """Figure 2: Visium slide composition and Strategy D bivariate LR co-expression support."""
    df_sl = pd.read_csv(os.path.join(DATA_DIR, "spatial_per_slide_summary_all.csv"))
    df_lr = pd.read_csv(os.path.join(DATA_DIR, "spatial_support_lr_all.csv"))
    df_cat = pd.read_csv(os.path.join(DATA_DIR, "ccc_category_shifts.csv"))

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), layout="constrained")

    # Panel A: Cell-type deconvolution composition across the 8 Visium slides
    ax0 = axes[0]
    ct_cols = [
        ("mean_prop_Cardiomyocyte", "Cardiomyocyte", OKABE_ITO["vermilion"]),
        ("mean_prop_Fibroblast", "Fibroblast", OKABE_ITO["blue"]),
        ("mean_prop_Endothelial", "Endothelial", OKABE_ITO["green"]),
        ("mean_prop_Myeloid", "Myeloid", OKABE_ITO["orange"]),
        ("mean_prop_Cycling_cells", "Cycling cells", OKABE_ITO["purple"]),
        ("mean_prop_Pericyte", "Pericyte", OKABE_ITO["skyblue"]),
        ("mean_prop_vSMCs", "vSMCs", OKABE_ITO["yellow"]),
        ("mean_prop_Lymphoid", "Lymphoid", "#332288"),
        ("mean_prop_Neuronal", "Neuronal", OKABE_ITO["grey"]),
    ]
    slides = df_sl["slide_id"].tolist()
    x = np.arange(len(slides))
    bottom = np.zeros(len(slides))
    for col, label, color in ct_cols:
        vals = df_sl[col].to_numpy(dtype=float)
        ax0.bar(x, vals, bottom=bottom, label=label, color=color, edgecolor="white", linewidth=0.5, width=0.68)
        bottom += vals

    ax0.axvline(3.5, color="#111111", linestyle="--", linewidth=1.2)
    ax0.text(1.5, 1.02, "Control Slides ($n=4$)", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax0.text(5.5, 1.02, "Ischemic Zone Slides ($n=4$)", ha="center", va="bottom", fontsize=9.5, fontweight="bold")
    ax0.set_xticks(x)
    ax0.set_xticklabels(slides, rotation=30, ha="right", fontsize=9)
    ax0.set_ylabel("Mean Spot Cell2location Deconvolution Fraction", fontsize=9.5)
    ax0.set_ylim(0, 1.08)
    ax0.set_title("A. Visium Slide Cell-Type Architecture (Kuppe et al. 2022)", fontsize=10.5, fontweight="bold", pad=10)
    ax0.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8, frameon=True, title="Cell Type", title_fontsize=8.5)

    # Panel B: Strategy D spatial LR support fraction distribution across tested pairs
    ax1 = axes[1]
    bins = [-0.05, 0.125, 0.375, 0.625, 0.875, 1.05]
    labels_b = ["0/4 slides\n(0%)", "1/4 slides\n(25%)", "2/4 slides\n(50%)", "3/4 slides\n(75%)", "4/4 slides\n(100%)"]
    ctrl_s = df_lr[df_lr["condition"] == "control"]["spatial_lr_support_frac"]
    isch_s = df_lr[df_lr["condition"] == "ischemia"]["spatial_lr_support_frac"]
    c_counts = np.histogram(ctrl_s, bins=bins)[0] / max(len(ctrl_s), 1) * 100.0
    i_counts = np.histogram(isch_s, bins=bins)[0] / max(len(isch_s), 1) * 100.0

    xb = np.arange(len(labels_b))
    w = 0.36
    b1 = ax1.bar(xb - w / 2, c_counts, width=w, color=OKABE_ITO["blue"], label=f"Control ($n={len(ctrl_s):,}$ LR pairs)", edgecolor="#222222", linewidth=0.6)
    b2 = ax1.bar(xb + w / 2, i_counts, width=w, color=OKABE_ITO["vermilion"], label=f"Ischemia ($n={len(isch_s):,}$ LR pairs)", edgecolor="#222222", linewidth=0.6, hatch="//")

    for rect in b1:
        h = rect.get_height()
        ax1.text(rect.get_x() + rect.get_width() / 2, h + 0.8, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.8, color="#111111")
    for rect in b2:
        h = rect.get_height()
        ax1.text(rect.get_x() + rect.get_width() / 2, h + 0.8, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.8, color="#111111")

    ax1.axvline(1.5, color="#B22222", linestyle="--", linewidth=1.2, label="Hard Gate Threshold ($\\geq 50\\%$ slides)")
    ax1.set_xticks(xb)
    ax1.set_xticklabels(labels_b, fontsize=8.8)
    ax1.set_ylabel("Percentage of Evaluated LR Pairs (%)", fontsize=9.5)
    ax1.set_ylim(0, max(c_counts.max(), i_counts.max()) + 8.0)
    ax1.set_title("B. Strategy D Spot-Level Bivariate $(L,R)$ Co-Expression Support", fontsize=10.5, fontweight="bold", pad=10)
    ax1.legend(loc="upper right", fontsize=8.5, frameon=True)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)

    fig.savefig(os.path.join(FIG_DIR, "fig2_strategy_d_lr_support.png"), dpi=300)
    plt.close(fig)


def fig3_ccc_edge_dynamics():
    """Figure 3: Impact of Strategies (A, B, D, BD) and Modes (2A vs 2B) on CCC Edge Scores and High-Confidence Retention."""
    df_cat = pd.read_csv(os.path.join(DATA_DIR, "ccc_category_shifts.csv"))
    df_sum = pd.read_csv(os.path.join(DATA_DIR, "ccc_summary.csv"))

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.6), layout="constrained")

    # Panel A: Category-specific log2 fold-change in paracrine edge scores (Strategy A vs B vs D vs BD in 2B in_loop)
    ax0 = axes[0]
    cats = ["cell_cell_contact", "ecm_receptor", "secreted_protein_signaling", "other_nonclassical_protein_receptor", "neurotransmitter_receptor"]
    cat_labels = ["Cell-Cell\nContact", "ECM-\nReceptor", "Secreted\nSignaling", "Other\nNon-Classical", "Long-Range\n(Hormone/Neuro)"]
    runs_plot = [
        ("2B_inloop_A", "2B: Strategy A (Uniform Hop 0–1)", OKABE_ITO["blue"], "o"),
        ("2B_inloop_B", "2B: Strategy B (Class Decay)", OKABE_ITO["green"], "s"),
        ("2B_inloop_D", "2B: Strategy D (Spot LR Co-expr)", OKABE_ITO["orange"], "^"),
        ("2B_inloop_BD", "2B: Strategy B+D (Combined)", OKABE_ITO["vermilion"], "D"),
    ]
    x = np.arange(len(cats))
    offsets = [-0.24, -0.08, 0.08, 0.24]

    sub_cat = df_cat[df_cat["condition"] == "control"]
    for (r_id, r_lbl, col, mk), off in zip(runs_plot, offsets):
        r_df = sub_cat[sub_cat["run_id"] == r_id].set_index("category")
        meds = [r_df.loc[c, "median_log2_fc"] if c in r_df.index else 0.0 for c in cats]
        q25s = [r_df.loc[c, "q25_log2_fc"] if c in r_df.index else 0.0 for c in cats]
        q75s = [r_df.loc[c, "q75_log2_fc"] if c in r_df.index else 0.0 for c in cats]
        yerr_low = np.maximum(0.0, np.array(meds) - np.array(q25s))
        yerr_high = np.maximum(0.0, np.array(q75s) - np.array(meds))
        ax0.errorbar(
            x + off,
            meds,
            yerr=[yerr_low, yerr_high],
            fmt=mk,
            color=col,
            label=r_lbl,
            capsize=3.5,
            markersize=6.5,
            linewidth=1.4,
        )

    ax0.axhline(0.0, color="#222222", linestyle="--", linewidth=1.0)
    ax0.set_xticks(x)
    ax0.set_xticklabels(cat_labels, fontsize=8.8)
    ax0.set_ylabel("Paracrine Score Shift $\\log_2(\\mathrm{Score}_{\\mathrm{spatial}} / \\mathrm{Score}_{\\mathrm{baseline}})$\n(Median $\\pm$ IQR, Control)", fontsize=9)
    ax0.set_title("A. Ligand-Category Specificity of Spatial Weighting (Mode 2B)", fontsize=10.5, fontweight="bold", pad=8)
    ax0.legend(loc="lower left", fontsize=8.2, frameon=True)
    ax0.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: High-confidence edges gained and lost in 2B (in_loop) vs 2A (post)
    ax1 = axes[1]
    inloop_runs = ["2B_inloop_A", "2B_inloop_B", "2B_inloop_D", "2B_inloop_BD"]
    inloop_labels = ["2B: Strat A", "2B: Strat B", "2B: Strat D", "2B: Strat B+D"]
    xi = np.arange(len(inloop_runs))
    w = 0.18

    c_sub = df_sum[df_sum["condition"] == "control"].set_index("run_id")
    i_sub = df_sum[df_sum["condition"] == "ischemia"].set_index("run_id")

    c_gain = [c_sub.loc[r, "highconf_gained_vs_base"] for r in inloop_runs]
    c_lost = [-c_sub.loc[r, "highconf_lost_vs_base"] for r in inloop_runs]
    i_gain = [i_sub.loc[r, "highconf_gained_vs_base"] for r in inloop_runs]
    i_lost = [-i_sub.loc[r, "highconf_lost_vs_base"] for r in inloop_runs]

    ax1.bar(xi - w / 2, c_gain, width=w, color=OKABE_ITO["blue"], label="Control: Gained High-Conf Edges", edgecolor="#222222", linewidth=0.6)
    ax1.bar(xi - w / 2, c_lost, width=w, color=OKABE_ITO["skyblue"], label="Control: Lost High-Conf Edges", edgecolor="#222222", linewidth=0.6, hatch="//")
    ax1.bar(xi + w / 2, i_gain, width=w, color=OKABE_ITO["vermilion"], label="Ischemia: Gained High-Conf Edges", edgecolor="#222222", linewidth=0.6)
    ax1.bar(xi + w / 2, i_lost, width=w, color=OKABE_ITO["orange"], label="Ischemia: Lost High-Conf Edges", edgecolor="#222222", linewidth=0.6, hatch="//")

    for idx_x in range(len(inloop_runs)):
        ax1.text(xi[idx_x] - w / 2, c_gain[idx_x] + 3, f"+{c_gain[idx_x]}", ha="center", va="bottom", fontsize=8, fontweight="bold", color=OKABE_ITO["blue"])
        ax1.text(xi[idx_x] - w / 2, c_lost[idx_x] - 4, f"{c_lost[idx_x]}", ha="center", va="top", fontsize=8, color="#111111")
        ax1.text(xi[idx_x] + w / 2, i_gain[idx_x] + 3, f"+{i_gain[idx_x]}", ha="center", va="bottom", fontsize=8, fontweight="bold", color=OKABE_ITO["vermilion"])
        ax1.text(xi[idx_x] + w / 2, i_lost[idx_x] - 4, f"{i_lost[idx_x]}", ha="center", va="top", fontsize=8, color="#111111")

    ax1.axhline(0, color="#111111", linewidth=1.0)
    ax1.set_xticks(xi)
    ax1.set_xticklabels(inloop_labels, fontsize=9.2)
    ax1.set_ylabel("High-Confidence Edges Gained (+) or Lost ($-$)\nRelative to Non-Spatial Baseline ($q_{\\mathrm{perm}} \\leq 0.01$)", fontsize=9)
    ax1.set_ylim(-185, 175)
    ax1.set_title("B. Mode 2B (In-Loop) Competition & Saturation Edge Turnover\n(Note: Mode 2A soft weighting has 0 turnover on $q_{\\mathrm{perm}}$)", fontsize=10.0, fontweight="bold", pad=8)
    ax1.legend(loc="lower left", fontsize=8, ncol=2, frameon=True)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)

    fig.savefig(os.path.join(FIG_DIR, "fig3_ccc_edge_dynamics_2A_vs_2B.png"), dpi=300)
    plt.close(fig)


def fig4_receptor_and_seed_jaccard():
    """Figure 4: Impact on Top-20 Receptor Rankings (Script 01) and 40-Seed Receptor+TF Core (Script 04)."""
    df_rec = pd.read_csv(os.path.join(DATA_DIR, "receptor_rank_comparison.csv"))
    df_seed = pd.read_csv(os.path.join(DATA_DIR, "seed_comparison_summary.csv"))

    cts = sorted(df_rec["cell_type"].unique())
    spatial_runs = [r for r in RUN_ORDER if r != "00_no_spatial"]
    run_lbls = [RUN_SHORT[r] for r in spatial_runs]

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.5), layout="constrained")
    cmap = mpl.colormaps["viridis"]
    norm = mpl.colors.Normalize(vmin=0.45, vmax=1.0)

    panels = [
        (axes[0, 0], df_rec, "control", "top20_jaccard_vs_base", "A. Control — Top-20 Receptor Jaccard vs Baseline (Script 01)"),
        (axes[0, 1], df_rec, "ischemia", "top20_jaccard_vs_base", "B. Ischemia — Top-20 Receptor Jaccard vs Baseline (Script 01)"),
        (axes[1, 0], df_seed, "control", "seed_jaccard_vs_base", "C. Control — Receptor+TF Seed Jaccard vs Baseline (Script 04)"),
        (axes[1, 1], df_seed, "ischemia", "seed_jaccard_vs_base", "D. Ischemia — Receptor+TF Seed Jaccard vs Baseline (Script 04)"),
    ]

    im_last = None
    for ax, df_src, cond, col, title in panels:
        piv = (
            df_src[df_src["condition"] == cond]
            .pivot(index="cell_type", columns="run_id", values=col)
            .reindex(index=cts, columns=spatial_runs)
        )
        mat = piv.to_numpy(dtype=float)
        im_last = ax.imshow(mat, cmap=cmap, norm=norm, aspect="auto")
        ax.set_xticks(range(len(spatial_runs)))
        ax.set_yticks(range(len(cts)))
        ax.set_xticklabels(run_lbls, rotation=35, ha="right", fontsize=8.5)
        ax.set_yticklabels(cts, fontsize=8.8)
        ax.set_title(title, fontsize=10, fontweight="bold", pad=6)
        ax.axvline(4.5, color="white", linestyle="--", linewidth=1.5)
        for i in range(len(cts)):
            for j in range(len(spatial_runs)):
                val = mat[i, j]
                if np.isfinite(val):
                    tc = "#111111" if val >= 0.76 else "white"
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7.5, color=tc, fontweight="bold" if val < 0.80 else "normal")

    cbar = fig.colorbar(im_last, ax=axes.ravel().tolist(), shrink=0.6, pad=0.02)
    cbar.set_label("Jaccard Similarity Index Relative to Non-Spatial Baseline", fontsize=9.5)

    fig.savefig(os.path.join(FIG_DIR, "fig4_receptor_and_seed_jaccard.png"), dpi=300)
    plt.close(fig)


def compute_2a_vs_2b_and_fig5():
    """Compute direct 2A vs 2B comparisons and plot Figure 5 (2A vs 2B divergence and top receptor RWRS shifts)."""
    df_comb = pd.read_csv(os.path.join(DATA_DIR, "combined_seed_inputs_all.csv"))
    df_phuego = pd.read_csv(os.path.join(DATA_DIR, "seed_nodes_all.csv"))
    df_rec = pd.read_csv(os.path.join(DATA_DIR, "receptor_rankings_all.csv"))

    # 1. Direct 2A vs 2B comparison table across Strategies A, B, D, BD
    comp_2a_2b = []
    for strat in ["A", "B", "D", "BD"]:
        r_2a = f"2A_post_{strat}"
        r_2b = f"2B_inloop_{strat}"
        for cond in ["control", "ischemia"]:
            for ct in sorted(df_comb["cell_type"].unique()):
                # Top-20 receptors
                rec_a = df_rec[(df_rec["run_id"] == r_2a) & (df_rec["condition"] == cond) & (df_rec["cell_type_file"] == ct)]
                rec_b = df_rec[(df_rec["run_id"] == r_2b) & (df_rec["condition"] == cond) & (df_rec["cell_type_file"] == ct)]
                sc_col = "receptor_score" if "receptor_score" in df_rec.columns else "rank_score"
                t20_a = set(rec_a.sort_values(sc_col, ascending=False)["receptor"].head(20))
                t20_b = set(rec_b.sort_values(sc_col, ascending=False)["receptor"].head(20))
                jacc_t20 = len(t20_a & t20_b) / max(len(t20_a | t20_b), 1)

                # Combined 40-seed input
                c_a = df_comb[(df_comb["run_id"] == r_2a) & (df_comb["condition"] == cond) & (df_comb["cell_type"] == ct)]
                c_b = df_comb[(df_comb["run_id"] == r_2b) & (df_comb["condition"] == cond) & (df_comb["cell_type"] == ct)]
                s40_a = set(c_a["SYMBOL"].astype(str))
                s40_b = set(c_b["SYMBOL"].astype(str))
                jacc_s40 = len(s40_a & s40_b) / max(len(s40_a | s40_b), 1)
                diff_2b_only = sorted(s40_b - s40_a)
                diff_2a_only = sorted(s40_a - s40_b)

                # Full phuEGO seed symbols (unique gene symbols)
                p_a = df_phuego[(df_phuego["run_id"] == r_2a) & (df_phuego["condition"] == cond) & (df_phuego["cell_type"] == ct)]
                p_b = df_phuego[(df_phuego["run_id"] == r_2b) & (df_phuego["condition"] == cond) & (df_phuego["cell_type"] == ct)]
                sym_a = set(p_a["SYMBOL"].astype(str))
                sym_b = set(p_b["SYMBOL"].astype(str))
                jacc_phuego = len(sym_a & sym_b) / max(len(sym_a | sym_b), 1)

                # Pathway DEG layer specifically
                pdeg_a = set(p_a[p_a["seed_source"] == "pathway_deg"]["SYMBOL"].astype(str))
                pdeg_b = set(p_b[p_b["seed_source"] == "pathway_deg"]["SYMBOL"].astype(str))
                jacc_pdeg = len(pdeg_a & pdeg_b) / max(len(pdeg_a | pdeg_b), 1) if (pdeg_a or pdeg_b) else 1.0

                comp_2a_2b.append({
                    "strategy": strat,
                    "condition": cond,
                    "cell_type": ct,
                    "top20_rec_jaccard_2A_vs_2B": jacc_t20,
                    "seed40_jaccard_2A_vs_2B": jacc_s40,
                    "pathway_deg_jaccard_2A_vs_2B": jacc_pdeg,
                    "phuego_all_jaccard_2A_vs_2B": jacc_phuego,
                    "promoted_in_2B_over_2A": ";".join(diff_2b_only),
                    "promoted_in_2A_over_2B": ";".join(diff_2a_only),
                })

    df_2a2b = pd.DataFrame(comp_2a_2b)
    df_2a2b.to_csv(os.path.join(DATA_DIR, "direct_2A_vs_2B_comparison.csv"), index=False)

    # 2. Compute RWRS weight shifts between 00_no_spatial and 2B_inloop_BD
    base_c = df_comb[df_comb["run_id"] == "00_no_spatial"][["condition", "cell_type", "SYMBOL", "RWRS"]].rename(columns={"RWRS": "RWRS_base"})
    sp_c = df_comb[df_comb["run_id"] == "2B_inloop_BD"][["condition", "cell_type", "SYMBOL", "RWRS"]].rename(columns={"RWRS": "RWRS_2B_BD"})
    m_rwrs = pd.merge(base_c, sp_c, on=["condition", "cell_type", "SYMBOL"], how="outer").fillna(0.0)
    m_rwrs["delta_RWRS"] = m_rwrs["RWRS_2B_BD"] - m_rwrs["RWRS_base"]
    m_rwrs.to_csv(os.path.join(DATA_DIR, "seed_rwrs_shifts_2B_BD_vs_base.csv"), index=False)

    # Figure 5: Panel A = 2A vs 2B divergence by cell type & strategy; Panel B = Top RWRS receptor shifts in Ischemia & Control
    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.8), layout="constrained")

    # Panel A: Number of cell types (out of 9) where 2B (in_loop) selects different Top-20 receptors or different 40-seed cores than 2A (post), plus mean discordant receptors
    ax0 = axes[0]
    cts_order = sorted(df_2a2b["cell_type"].unique())
    piv_2a2b_ctrl = df_2a2b[(df_2a2b["condition"] == "control") & (df_2a2b["strategy"] == "BD")].set_index("cell_type").reindex(cts_order)
    piv_2a2b_isch = df_2a2b[(df_2a2b["condition"] == "ischemia") & (df_2a2b["strategy"] == "BD")].set_index("cell_type").reindex(cts_order)

    y_pos = np.arange(len(cts_order))
    h = 0.35
    ax0.barh(y_pos - h / 2, (1.0 - piv_2a2b_ctrl["top20_rec_jaccard_2A_vs_2B"]) * 100.0, height=h, color=OKABE_ITO["blue"], label="Control: Top-20 Receptor Divergence (2A vs 2B, Strat B+D)", edgecolor="#222222", linewidth=0.6)
    ax0.barh(y_pos + h / 2, (1.0 - piv_2a2b_isch["top20_rec_jaccard_2A_vs_2B"]) * 100.0, height=h, color=OKABE_ITO["vermilion"], label="Ischemia: Top-20 Receptor Divergence (2A vs 2B, Strat B+D)", edgecolor="#222222", linewidth=0.6, hatch="//")

    ax0.set_yticks(y_pos)
    ax0.set_yticklabels(cts_order, fontsize=9)
    ax0.set_xlabel("Top-20 Receptor Set Divergence $1 - J(\\mathrm{2A}, \\mathrm{2B})$ (%)", fontsize=9.5)
    ax0.set_xlim(0, 32)
    ax0.set_title("A. Direct Divergence Between Entry Points 2A (Post) and 2B (In-Loop)\nUnder Combined Strategy B+D", fontsize=10, fontweight="bold", pad=8)
    ax0.legend(loc="lower right", fontsize=8.2, frameon=True)
    ax0.grid(axis="x", linestyle=":", alpha=0.5)

    # Panel B: Largest receptor RWRS seed weight shifts in 2B_inloop_BD vs Baseline (Ischemia & Control key cardiac lineages)
    ax1 = axes[1]
    focus_cts = ["Cardiomyocyte", "Fibroblast", "Endothelial", "Myeloid", "Pericyte", "vSMCs"]
    sub_rw = m_rwrs[m_rwrs["cell_type"].isin(focus_cts)].copy()
    sub_rw["abs_delta"] = sub_rw["delta_RWRS"].abs()
    # Exclude TFs that have unchanged RWRS (only receptors change RWRS)
    sub_rw = sub_rw[sub_rw["abs_delta"] > 0.02].sort_values("delta_RWRS")

    top_lost = sub_rw.head(9)
    top_gain = sub_rw.tail(9)
    plot_rw = pd.concat([top_lost, top_gain], ignore_index=True)
    labels_rw = [f"{r.SYMBOL} ({r.cell_type}, {r.condition[:4]})" for r in plot_rw.itertuples()]
    vals_rw = plot_rw["delta_RWRS"].to_numpy(dtype=float)
    colors_rw = [OKABE_ITO["vermilion"] if v > 0 else OKABE_ITO["blue"] for v in vals_rw]

    yr = np.arange(len(plot_rw))
    ax1.barh(yr, vals_rw, color=colors_rw, edgecolor="#222222", linewidth=0.6, height=0.68)
    ax1.axvline(0.0, color="#111111", linewidth=1.0)
    ax1.set_yticks(yr)
    ax1.set_yticklabels(labels_rw, fontsize=8.2)
    ax1.set_xlabel("Seed Weight Shift $\\Delta \\mathrm{RWRS} = \\mathrm{RWRS}_{\\mathrm{2B\\_BD}} - \\mathrm{RWRS}_{\\mathrm{baseline}}$", fontsize=9.5)
    ax1.set_xlim(-0.85, 0.85)
    ax1.set_title("B. Top Receptor Seed Weight Shifts ($\\Delta \\mathrm{RWRS}$)\nPromoted (+) vs Demoted ($-$) by Spatial Model 2B (Strategy B+D)", fontsize=10, fontweight="bold", pad=8)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)

    fig.savefig(os.path.join(FIG_DIR, "fig5_seed_selection_and_weights.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    fig1_spatial_priors()
    fig2_strategy_d_and_slides()
    fig3_ccc_edge_dynamics()
    fig4_receptor_and_seed_jaccard()
    compute_2a_vs_2b_and_fig5()
    print("All figures generated in", FIG_DIR)
