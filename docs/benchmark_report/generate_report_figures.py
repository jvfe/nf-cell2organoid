#!/usr/bin/env python3
"""
Generate publication-quality figures for the cell2seeds Spatial CCC Benchmark
Quarto Report (focusing on the in-loop spatial competition & saturation model
across Strategies A, B, D, and B+D) from the aggregated CSVs in docs/benchmark_report/data/.
"""

from __future__ import annotations

import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
mpl.rcParams["axes.edgecolor"] = "#333333"
mpl.rcParams["axes.linewidth"] = 0.8

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data") if os.path.exists(os.path.join(BASE_DIR, "data", "ccc_summary.csv")) else os.path.join(BASE_DIR, "report_data")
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

SPATIAL_RUNS = [
    "2B_inloop_A",
    "2B_inloop_B",
    "2B_inloop_D",
    "2B_inloop_BD",
]

RUN_SHORT = {
    "00_no_spatial": "Baseline (No Spatial)",
    "2B_inloop_A": "Strategy A\n(Contact Hop 0–1)",
    "2B_inloop_B": "Strategy B\n(Class Decay)",
    "2B_inloop_D": "Strategy D\n(Spot LR Co-expr)",
    "2B_inloop_BD": "Strategy B+D\n(Combined)",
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
    ax_diff.set_title("C. Remodeling: $\\Delta P_{\\mathrm{contact}}$ (Ischemia $-$ Control)", fontsize=9.8, fontweight="bold", pad=6)
    for i in range(n_ct):
        for j in range(n_ct):
            if i == j:
                continue
            val = diff_mat[i, j]
            if np.isfinite(val):
                txt_color = "white" if abs(val) >= 0.24 else "#111111"
                ax_diff.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=6.8, color=txt_color)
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
    ax_box.set_title("F. Off-Diagonal Prior Distributions ($n=72$ pairs)", fontsize=9.8, fontweight="bold", pad=6)
    ax_box.legend(loc="lower right", fontsize=8, frameon=True)
    ax_box.grid(axis="y", linestyle=":", alpha=0.5)

    fig.savefig(os.path.join(FIG_DIR, "fig1_spatial_priors_architecture.png"), dpi=300)
    plt.close(fig)


def fig2_strategy_d_and_slides():
    """Figure 2: Visium slide composition and Strategy D bivariate LR co-expression support."""
    df_sl = pd.read_csv(os.path.join(DATA_DIR, "spatial_per_slide_summary_all.csv"))
    df_lr = pd.read_csv(os.path.join(DATA_DIR, "spatial_support_lr_all.csv"))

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
    """Figure 3: Impact of Strategies (A, B, D, BD) on CCC Edge Scores and High-Confidence Edge Turnover."""
    df_cat = pd.read_csv(os.path.join(DATA_DIR, "ccc_category_shifts.csv"))
    df_sum = pd.read_csv(os.path.join(DATA_DIR, "ccc_summary.csv"))

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.6), layout="constrained")

    # Panel A: Category-specific log2 fold-change in paracrine edge scores
    ax0 = axes[0]
    cats = ["cell_cell_contact", "ecm_receptor", "secreted_protein_signaling", "other_nonclassical_protein_receptor", "neurotransmitter_receptor"]
    cat_labels = ["Cell-Cell\nContact", "ECM-\nReceptor", "Secreted\nSignaling", "Other\nNon-Classical", "Long-Range\n(Hormone/Neuro)"]
    runs_plot = [
        ("2B_inloop_A", "Strategy A (Uniform Hop 0–1)", OKABE_ITO["blue"], "o"),
        ("2B_inloop_B", "Strategy B (Class Decay)", OKABE_ITO["green"], "s"),
        ("2B_inloop_D", "Strategy D (Spot LR Co-expr)", OKABE_ITO["orange"], "^"),
        ("2B_inloop_BD", "Strategy B+D (Combined)", OKABE_ITO["vermilion"], "D"),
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
    ax0.set_title("A. Ligand-Category Specificity of Spatial Weighting", fontsize=10.5, fontweight="bold", pad=8)
    ax0.legend(loc="lower left", fontsize=8.2, frameon=True)
    ax0.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: High-confidence edges gained and lost across Strategies A, B, D, BD
    ax1 = axes[1]
    inloop_labels = ["Strategy A\n(Hop 0–1)", "Strategy B\n(Class Decay)", "Strategy D\n(Spot LR)", "Strategy B+D\n(Combined)"]
    xi = np.arange(len(SPATIAL_RUNS))
    w = 0.22

    c_sub = df_sum[df_sum["condition"] == "control"].set_index("run_id")
    i_sub = df_sum[df_sum["condition"] == "ischemia"].set_index("run_id")

    c_gain = [c_sub.loc[r, "highconf_gained_vs_base"] for r in SPATIAL_RUNS]
    c_lost = [-c_sub.loc[r, "highconf_lost_vs_base"] for r in SPATIAL_RUNS]
    i_gain = [i_sub.loc[r, "highconf_gained_vs_base"] for r in SPATIAL_RUNS]
    i_lost = [-i_sub.loc[r, "highconf_lost_vs_base"] for r in SPATIAL_RUNS]

    ax1.bar(xi - w / 2, c_gain, width=w, color=OKABE_ITO["blue"], label="Control: Gained High-Conf Edges", edgecolor="#222222", linewidth=0.6)
    ax1.bar(xi - w / 2, c_lost, width=w, color=OKABE_ITO["skyblue"], label="Control: Lost High-Conf Edges", edgecolor="#222222", linewidth=0.6, hatch="//")
    ax1.bar(xi + w / 2, i_gain, width=w, color=OKABE_ITO["vermilion"], label="Ischemia: Gained High-Conf Edges", edgecolor="#222222", linewidth=0.6)
    ax1.bar(xi + w / 2, i_lost, width=w, color=OKABE_ITO["orange"], label="Ischemia: Lost High-Conf Edges", edgecolor="#222222", linewidth=0.6, hatch="//")

    for idx_x in range(len(SPATIAL_RUNS)):
        ax1.text(xi[idx_x] - w / 2, c_gain[idx_x] + 3, f"+{c_gain[idx_x]}", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=OKABE_ITO["blue"])
        ax1.text(xi[idx_x] - w / 2, c_lost[idx_x] - 4, f"{c_lost[idx_x]}", ha="center", va="top", fontsize=8.2, color="#111111")
        ax1.text(xi[idx_x] + w / 2, i_gain[idx_x] + 3, f"+{i_gain[idx_x]}", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=OKABE_ITO["vermilion"])
        ax1.text(xi[idx_x] + w / 2, i_lost[idx_x] - 4, f"{i_lost[idx_x]}", ha="center", va="top", fontsize=8.2, color="#111111")

    ax1.axhline(0, color="#111111", linewidth=1.0)
    ax1.set_xticks(xi)
    ax1.set_xticklabels(inloop_labels, fontsize=9.0)
    ax1.set_ylabel("High-Confidence Edges Gained (+) or Lost ($-$)\nRelative to Non-Spatial Baseline ($q_{\\mathrm{perm}} \\leq 0.01$)", fontsize=9)
    ax1.set_ylim(-185, 175)
    ax1.set_title("B. Spatial Competition & IPF Saturation Edge Turnover", fontsize=10.5, fontweight="bold", pad=8)
    ax1.legend(loc="lower left", fontsize=8, ncol=2, frameon=True)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)

    fig.savefig(os.path.join(FIG_DIR, "fig3_ccc_edge_dynamics_2A_vs_2B.png"), dpi=300)
    plt.close(fig)


def fig4_receptor_and_seed_jaccard():
    """Figure 4: Impact of Strategies A, B, D, BD on Top-20 Receptor Rankings (Script 01) and 40-Seed Core (Script 04)."""
    df_rec = pd.read_csv(os.path.join(DATA_DIR, "receptor_rank_comparison.csv"))
    df_seed = pd.read_csv(os.path.join(DATA_DIR, "seed_comparison_summary.csv"))

    cts = sorted(df_rec["cell_type"].unique())
    run_lbls = [RUN_SHORT[r] for r in SPATIAL_RUNS]

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), layout="constrained")
    cmap = mpl.colormaps["viridis"]
    norm = mpl.colors.Normalize(vmin=0.55, vmax=1.0)

    panels = [
        (axes[0, 0], df_rec, "control", "top20_jaccard_vs_base", "A. Control — Top-20 Receptor Jaccard vs. Baseline (Script 01)"),
        (axes[0, 1], df_rec, "ischemia", "top20_jaccard_vs_base", "B. Ischemia — Top-20 Receptor Jaccard vs. Baseline (Script 01)"),
        (axes[1, 0], df_seed, "control", "seed_jaccard_vs_base", "C. Control — Receptor+TF Seed Jaccard vs. Baseline (Script 04)"),
        (axes[1, 1], df_seed, "ischemia", "seed_jaccard_vs_base", "D. Ischemia — Receptor+TF Seed Jaccard vs. Baseline (Script 04)"),
    ]

    im_last = None
    for ax, df_src, cond, col, title in panels:
        piv = (
            df_src[df_src["condition"] == cond]
            .pivot(index="cell_type", columns="run_id", values=col)
            .reindex(index=cts, columns=SPATIAL_RUNS)
        )
        mat = piv.to_numpy(dtype=float)
        im_last = ax.imshow(mat, cmap=cmap, norm=norm, aspect="auto")
        ax.set_xticks(range(len(SPATIAL_RUNS)))
        ax.set_yticks(range(len(cts)))
        ax.set_xticklabels(run_lbls, fontsize=8.8)
        ax.set_yticklabels(cts, fontsize=9.0)
        ax.set_title(title, fontsize=10, fontweight="bold", pad=6)
        for i in range(len(cts)):
            for j in range(len(SPATIAL_RUNS)):
                val = mat[i, j]
                if np.isfinite(val):
                    tc = "#111111" if val >= 0.78 else "white"
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8.5, color=tc, fontweight="bold" if val < 0.80 else "normal")

    cbar = fig.colorbar(im_last, ax=axes.ravel().tolist(), shrink=0.6, pad=0.02)
    cbar.set_label("Jaccard Similarity Index Relative to Non-Spatial Baseline", fontsize=9.5)

    fig.savefig(os.path.join(FIG_DIR, "fig4_receptor_and_seed_jaccard.png"), dpi=300)
    plt.close(fig)


def fig5_strategy_summary_and_rwrs():
    """Figure 5: Strategy-level receptor rank correlation & seed turnover summary (Panel A) and Top RWRS shifts (Panel B)."""
    df_rec = pd.read_csv(os.path.join(DATA_DIR, "receptor_rank_comparison.csv"))
    df_seed = pd.read_csv(os.path.join(DATA_DIR, "seed_comparison_summary.csv"))
    df_comb = pd.read_csv(os.path.join(DATA_DIR, "combined_seed_inputs_all.csv"))

    base_c = df_comb[df_comb["run_id"] == "00_no_spatial"][["condition", "cell_type", "SYMBOL", "RWRS"]].rename(columns={"RWRS": "RWRS_base"})
    sp_c = df_comb[df_comb["run_id"] == "2B_inloop_BD"][["condition", "cell_type", "SYMBOL", "RWRS"]].rename(columns={"RWRS": "RWRS_2B_BD"})
    m_rwrs = pd.merge(base_c, sp_c, on=["condition", "cell_type", "SYMBOL"], how="outer").fillna(0.0)
    m_rwrs["delta_RWRS"] = m_rwrs["RWRS_2B_BD"] - m_rwrs["RWRS_base"]
    m_rwrs.to_csv(os.path.join(DATA_DIR, "seed_rwrs_shifts_2B_BD_vs_base.csv"), index=False)

    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.8), layout="constrained")

    # Panel A: Mean +/- SD of Top-20 Receptor Replacement Rate (1 - Jaccard) across the 9 cardiac cell types per Strategy
    ax0 = axes[0]
    strat_labels = ["Strategy A\n(Hop 0–1)", "Strategy B\n(Class Decay)", "Strategy D\n(Spot LR)", "Strategy B+D\n(Combined)"]
    x = np.arange(len(SPATIAL_RUNS))
    w = 0.34

    sub_rec = df_rec[df_rec["run_id"].isin(SPATIAL_RUNS)].copy()
    sub_rec["turnover_pct"] = (1.0 - sub_rec["top20_jaccard_vs_base"]) * 100.0

    c_means = [sub_rec[(sub_rec["run_id"] == r) & (sub_rec["condition"] == "control")]["turnover_pct"].mean() for r in SPATIAL_RUNS]
    i_means = [sub_rec[(sub_rec["run_id"] == r) & (sub_rec["condition"] == "ischemia")]["turnover_pct"].mean() for r in SPATIAL_RUNS]

    ax0.bar(x - w / 2, c_means, width=w, color=OKABE_ITO["blue"], alpha=0.8, label="Control (Mean across 9 cell types)", edgecolor="#222222", linewidth=0.6)
    ax0.bar(x + w / 2, i_means, width=w, color=OKABE_ITO["vermilion"], alpha=0.8, label="Ischemia (Mean across 9 cell types)", edgecolor="#222222", linewidth=0.6, hatch="//")

    rng = np.random.default_rng(123)
    for idx_r, r in enumerate(SPATIAL_RUNS):
        vals_c = sub_rec[(sub_rec["run_id"] == r) & (sub_rec["condition"] == "control")]["turnover_pct"].values
        vals_i = sub_rec[(sub_rec["run_id"] == r) & (sub_rec["condition"] == "ischemia")]["turnover_pct"].values
        ax0.scatter(
            np.full_like(vals_c, x[idx_r] - w / 2) + rng.uniform(-0.08, 0.08, size=len(vals_c)),
            vals_c,
            color="#111111",
            facecolor="white",
            s=26,
            linewidth=1.0,
            zorder=4,
        )
        ax0.scatter(
            np.full_like(vals_i, x[idx_r] + w / 2) + rng.uniform(-0.08, 0.08, size=len(vals_i)),
            vals_i,
            color="#111111",
            facecolor=OKABE_ITO["yellow"],
            s=26,
            linewidth=1.0,
            zorder=4,
        )

    ax0.set_xticks(x)
    ax0.set_xticklabels(strat_labels, fontsize=9.0)
    ax0.set_ylabel("Top-20 Receptor Set Turnover $1 - J(\\mathrm{Spatial}, \\mathrm{Baseline})$ (%)", fontsize=9.5)
    ax0.set_ylim(0, 46)
    ax0.set_title("A. Top-20 Receptor Set Remodeling Across Spatial Strategies\n(Bars: Mean across 9 Cell Types; Points: Individual Cell Types)", fontsize=10, fontweight="bold", pad=8)
    ax0.legend(loc="upper left", fontsize=8.5, frameon=True)
    ax0.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: Largest receptor RWRS seed weight shifts in 2B_inloop_BD vs Baseline
    ax1 = axes[1]
    focus_cts = ["Cardiomyocyte", "Fibroblast", "Endothelial", "Myeloid", "Pericyte", "vSMCs"]
    sub_rw = m_rwrs[m_rwrs["cell_type"].isin(focus_cts)].copy()
    sub_rw["abs_delta"] = sub_rw["delta_RWRS"].abs()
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
    ax1.set_xlabel("Seed Weight Shift $\\Delta \\mathrm{RWRS} = \\mathrm{RWRS}_{\\mathrm{Strategy\\ B+D}} - \\mathrm{RWRS}_{\\mathrm{baseline}}$", fontsize=9.5)
    ax1.set_xlim(-0.85, 0.85)
    ax1.set_title("B. Top Receptor Seed Weight Shifts ($\\Delta \\mathrm{RWRS}$)\nPromoted (+) vs. Demoted ($-$) by Strategy B+D", fontsize=10, fontweight="bold", pad=8)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)

    fig.savefig(os.path.join(FIG_DIR, "fig5_seed_selection_and_weights.png"), dpi=300)
    plt.close(fig)


def fig0_dataset_visium_slides():
    """
    Fig 0: Spatial tissue maps of a representative Control slide (control_P1) and
    Ischemic Zone slide (IZ_P10) showing:
      - Top row (A, B): Dominant cell-type classification across Visium spots
      - Bottom row (C-F): Continuous cell2location spot proportions for key remodeling
        lineages (Cardiomyocyte and Myeloid + Fibroblast/Cycling scar niche).
    """
    sp_path = os.path.join(DATA_DIR, "visium_spots_deconv.csv.gz")
    if not os.path.exists(sp_path):
        print("Skipping fig0_dataset_visium_slides: visium_spots_deconv.csv.gz not found")
        return

    df = pd.read_csv(sp_path)
    ct_cols = [
        "Cardiomyocyte",
        "Fibroblast",
        "Endothelial",
        "Myeloid",
        "Cycling_cells",
        "Pericyte",
        "vSMCs",
        "Lymphoid",
        "Neuronal",
    ]
    ct_cols = [c for c in ct_cols if c in df.columns]

    # Row-normalise to proportions per spot across the 9 benchmarked cardiac lineages
    tot = df[ct_cols].sum(axis=1)
    df = df[tot > 1e-6].copy()
    for c in ct_cols:
        df[c] = df[c] / tot[df.index]

    ct_palette = {
        "Cardiomyocyte": "#0072B2",   # Blue
        "Fibroblast": "#E69F00",      # Orange
        "Endothelial": "#009E73",     # Green
        "Myeloid": "#D55E00",         # Vermilion
        "Cycling_cells": "#CC79A7",   # Purple
        "Pericyte": "#56B4E9",        # Sky blue
        "vSMCs": "#F0E442",           # Yellow
        "Lymphoid": "#332288",        # Indigo
        "Neuronal": "#882255",        # Wine
    }

    ctrl_id = "control_P1"
    iz_id = "IZ_P10"
    sub_ctrl = df[df["slide_id"] == ctrl_id].copy()
    sub_iz = df[df["slide_id"] == iz_id].copy()

    # Compute slide-normalised z-score per cell type so every spot is assigned
    # to the lineage most enriched above its slide-wide baseline
    for sub in (sub_ctrl, sub_iz):
        z_mat = pd.DataFrame(index=sub.index)
        for c in ct_cols:
            mu = sub[c].mean()
            sd = sub[c].std()
            z_mat[c] = (sub[c] - mu) / (sd if sd > 1e-8 else 1.0)
        sub["enriched_ct"] = z_mat.idxmax(axis=1)

    fig = plt.figure(figsize=(14.5, 9.0), layout="constrained")
    sfigs = fig.subfigures(2, 1, height_ratios=[1.35, 1.0], hspace=0.05)

    axes_top = sfigs[0].subplots(1, 2)
    ax_a, ax_b = axes_top[0], axes_top[1]

    for ax, sub, title in [
        (ax_a, sub_ctrl, "A. Control Slide (control_P1, n = 4,268 spots)\nLocally Enriched Cell-Type Niche (Slide z-Score)"),
        (ax_b, sub_iz, "B. Ischemic Zone Slide (IZ_P10, n = 3,646 spots)\nLocally Enriched Cell-Type Niche (Slide z-Score)"),
    ]:
        for ct in ct_cols:
            pts = sub[sub["enriched_ct"] == ct]
            if pts.empty:
                continue
            niche_pct = 100.0 * len(pts) / len(sub)
            abund_pct = 100.0 * sub[ct].mean()
            ax.scatter(
                pts["x"],
                -pts["y"],
                s=10.5,
                c=ct_palette.get(ct, "#7F7F7F"),
                label=f"{ct.replace('_', ' ')} ({niche_pct:.1f}% spots | {abund_pct:.1f}% abund)",
                alpha=0.92,
                edgecolors="none",
            )
        ax.set_title(title, fontsize=10.2, fontweight="bold", pad=6)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_facecolor("#F7F7F7")
        ax.legend(
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            fontsize=8.0,
            frameon=True,
            markerscale=2.2,
            title="Enriched Lineage\n(% Top Niche | Mean Abund.)",
            title_fontsize=8.3,
        )

    # Bottom row: Continuous cell2location proportions showing the structural remodeling
    axes_bot = sfigs[1].subplots(1, 4)
    panels = [
        (axes_bot[0], sub_ctrl, "Cardiomyocyte", "C. Control (control_P1)\nCardiomyocyte Proportion", "YlGnBu"),
        (axes_bot[1], sub_ctrl, "Myeloid", "D. Control (control_P1)\nMyeloid Macrophage Proportion", "OrRd"),
        (axes_bot[2], sub_iz, "Cardiomyocyte", "E. Ischemia (IZ_P10)\nCardiomyocyte Proportion (Surviving Zone)", "YlGnBu"),
        (axes_bot[3], sub_iz, "Myeloid", "F. Ischemia (IZ_P10)\nMyeloid Macrophage Proportion (Infarct Core)", "OrRd"),
    ]

    for ax, sub, col, title, cmap in panels:
        vmax = 0.85 if col == "Cardiomyocyte" else 0.55
        sc = ax.scatter(
            sub["x"],
            -sub["y"],
            c=sub[col],
            s=6.5,
            cmap=cmap,
            vmin=0.0,
            vmax=vmax,
            edgecolors="none",
        )
        ax.set_title(title, fontsize=9.2, fontweight="bold", pad=5)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_facecolor("#F7F7F7")
        cb = sfigs[1].colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
        cb.ax.tick_params(labelsize=7.5)
        cb.set_label("Spot Proportion", fontsize=8.0)

    fig.savefig(os.path.join(FIG_DIR, "fig0_dataset_visium_slides.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    fig0_dataset_visium_slides()
    fig1_spatial_priors()
    fig2_strategy_d_and_slides()
    fig3_ccc_edge_dynamics()
    fig4_receptor_and_seed_jaccard()
    fig5_strategy_summary_and_rwrs()
    print("All figures generated in", FIG_DIR)
