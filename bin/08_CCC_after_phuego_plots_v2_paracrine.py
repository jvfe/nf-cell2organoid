#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Modified for nf-cell2organoid (nf-core style pipeline task); analysis/plotting logic unchanged:
#   - matplotlib.use("Agg") before pyplot import (headless tasks).
#   - No filesystem side effects at import: os.makedirs(FIGURES_BASE) moved to
#     _configure_from_args(), run only under `if __name__ == "__main__":` via cli().
#   - argparse CLI (cli()) sets the existing module-level globals; defaults equal
#     the original hard-coded values: --results-dir (RESULTS), --figures-dir
#     (FIGURES_BASE), --modes (MODES), --conditions (CONDITIONS), --reference
#     (REFERENCE, was the literal "NH" delta baseline), --ccc-subdir (CCC_SUBDIR,
#     was the literal preferred CCI folder name in get_condition_alllr_dir),
#     --cond-folder COND=FOLDER (replaces COND_TO_FOLDER), --cond-label COND=LABEL
#     and --cond-color COND=#RRGGBB (merged over COND_LABELS / COND_COLORS),
#     --cell-proportions CSV (replaces CELL_PROPORTIONS).
#   - Hard-coded "NH" delta reference replaced by REFERENCE (ref defaults are
#     now None -> REFERENCE; run_one_target passes ref_condition=REFERENCE).
#   - COND_LABELS[c] / COND_COLORS[c] lookups replaced by _cond_label(c) /
#     _cond_color(c): unknown conditions fall back to their own name and to a
#     deterministic tab10 colour (by position in CONDITIONS) instead of KeyError.
#     This is the only behavioural change besides configuration.
#

"""
plot_ccc_network_all_targets_af_phuego.py
=========================================

Strength-based visualisation of cell-cell communication for ALL target cell
types across cardiac disease conditions, using the after-phuego network outputs.

This version supports a global EXCLUDE_AUTOCRINE switch. When True, all edges
where source == target are removed at load time, so every downstream plot,
summary table, ranking, network diagram and Sankey reflects PARACRINE
signalling only. Outputs land in a sibling folder (..._paracrine) so they
do not overwrite the full (autocrine + paracrine) results.

For each target cell type the script generates:
  00  sender dotplot (absolute score)
  00b sender dotplot (% contribution)
  01  source strength heatmap
  02  receptor activation heatmap
  03  receptor ranking barplots
  04  inbound Sankey per condition   (senders -> ranked receptors in target)
  05  inbound Sankey all conditions
  06  sender delta lollipop per condition
  07  receptor delta lollipop per condition
  08  sender delta lollipop all conditions
  09  receptor delta lollipop all conditions
  10  sender network diagram per condition

For each sender cell type the script additionally generates (saved to the same
folder as the inbound plots for that cell type):
  11  receiver network diagram per condition
  12  outgoing Sankey per condition  (sender -> ranked receiver cell types)
  13  outgoing Sankey all conditions

All outputs land under:
  FIGURES_BASE/<CELL_TYPE>/

Cell-type colours are globally consistent across every plot via CELL_COLORS.
"""

import os
import glob
import warnings
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # nf-cell2organoid: headless
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.path import Path
import seaborn as sns
import matplotlib.colors as mcolors

matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})
warnings.filterwarnings("ignore", category=FutureWarning)


# ══════════════════════════════════════════════════════════════════════════════
#  AUTOCRINE / PARACRINE SWITCH
# ══════════════════════════════════════════════════════════════════════════════
#
# True  -> drop every edge where source == target (paracrine-only plots)
# False -> keep autocrine edges (original behaviour)
#
# When True, FIGURES_BASE automatically gets a "_paracrine" suffix so paracrine
# results never overwrite the full (autocrine + paracrine) outputs.
# ══════════════════════════════════════════════════════════════════════════════

EXCLUDE_AUTOCRINE = True


def _signal_mode_tag() -> str:
    """Short tag injected into plot titles to flag autocrine filtering."""
    return "paracrine only" if EXCLUDE_AUTOCRINE else "all signalling"


# ══════════════════════════════════════════════════════════════════════════════
#  PATHS
# ══════════════════════════════════════════════════════════════════════════════

BASE = "/nfs/research/petsalaki/users/iguaracy/scRNA_seq_analysis/R/Cardiac_organoid/project"
RESULTS      = os.path.join(BASE, "results", "CCC_results_v3_3_lognorm")

_FIGURES_BASE_RAW = os.path.join(
    BASE, "results", "figures", "ccc_network_af_phuego_v3_custom_layers_lognorm"
)
FIGURES_BASE = (
    _FIGURES_BASE_RAW + "_paracrine" if EXCLUDE_AUTOCRINE else _FIGURES_BASE_RAW
)
# nf-cell2organoid: os.makedirs(FIGURES_BASE) moved to _configure_from_args()
CCC_SUBDIR = "CCI_highconf_permNorm_q_0.01__rankpct_0.0_after_phuego_net_custom_layers"  # nf-cell2organoid: --ccc-subdir


# ══════════════════════════════════════════════════════════════════════════════
#  STUDY DESIGN
# ══════════════════════════════════════════════════════════════════════════════

CONDITIONS = ["NH", "DCM", "HCM", "MI_fibrotic", "MI_ischaemic"]

REFERENCE = "NH"  # nf-cell2organoid: --reference (delta-plot baseline)

COND_LABELS = {
    "NH":           "Normal\nheart",
    "DCM":          "DCM",
    "HCM":          "HCM",
    "MI_fibrotic":  "MI\nfibrotic",
    "MI_ischaemic": "MI\nischaemic",
}

COND_COLORS = {
    "NH":           "#185FA5",
    "DCM":          "#1D9E75",
    "HCM":          "#BA7517",
    "MI_fibrotic":  "#D85A30",
    "MI_ischaemic": "#D4537E",
}


# nf-cell2organoid: fallbacks for conditions without a configured label / colour.
_COND_FALLBACK_PALETTE = [  # matplotlib tab10
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
]


def _cond_label(cond: str) -> str:
    """Display label for a condition; unknown conditions use their own name."""
    return COND_LABELS.get(cond, str(cond))


def _cond_color(cond: str) -> str:
    """Colour for a condition; unknown ones get tab10 by position in CONDITIONS."""
    if cond in COND_COLORS:
        return COND_COLORS[cond]
    idx = CONDITIONS.index(cond) if cond in CONDITIONS else 0
    return _COND_FALLBACK_PALETTE[idx % len(_COND_FALLBACK_PALETTE)]

MODES = ["global"]                    # global only
# MODES = ["within_ct"]               # within_ct only
# MODES = ["global", "within_ct"]     # both

COND_TO_FOLDER = {
    "NH": "sn_Heart_NH_lognorm_CCC_no_spatial",
    "DCM": "Heart_DCM_QC_filt_MT_RB_annotated_cells_lognorm_CCC_no_spatial",
    "HCM": "Heart_HCM_QC_filt_MT_RB_annotated_cells_lognorm_CCC_no_spatial",
    "MI_fibrotic": "heart_MI_fibrotic_heart_lognorm_CCC_no_spatial",
    "MI_ischaemic": "heart_MI_ischaemic_heart_lognorm_CCC_no_spatial",
}


# ══════════════════════════════════════════════════════════════════════════════
#  GLOBAL CELL-TYPE COLOUR PALETTE
#  Single source of truth — every plot calls get_cell_color(name).
# ══════════════════════════════════════════════════════════════════════════════

CELL_COLORS: Dict[str, str] = {
    "Ventr_CM":        "#2775C1",
    "Act_FB":          "#E8872A",
    "Macrophage":      "#27A96C",
    "Art_EC":          "#C03A3A",
    "FB":              "#8B5CF6",
    "Lymphatic_EC":    "#D946A8",
    "SMC":             "#F59E0B",
    "T_Cell":          "#06B6D4",
    "NC":              "#84CC16",
    "Adipocyte":       "#A78BFA",
    "PC":              "#64748B",
    "Cap_EC":          "#10B981",
    "Ven_EC":          "#0EA5E9",
    "Mast_Cell":       "#F43F5E",
    "NK":              "#A16207",
    "Monocyte":        "#7C3AED",
    "B_Cell":          "#BE185D",
    "Endocardial_EC":  "#0891B2",
    "Epicardial_EC":   "#65A30D",
    "Epicardial_Cell": "#65A30D",
}

_FALLBACK_COLORS = [
    "#e6194b", "#3cb44b", "#ffe119", "#4363d8", "#f58231",
    "#911eb4", "#42d4f4", "#f032e6", "#bfef45", "#fabebe",
]
_clr_cache: Dict[str, str] = {}


def get_cell_color(name: str) -> str:
    """Canonical hex colour for a cell type (with deterministic fallback)."""
    if name in CELL_COLORS:
        return CELL_COLORS[name]
    if name not in _clr_cache:
        _clr_cache[name] = _FALLBACK_COLORS[len(_clr_cache) % len(_FALLBACK_COLORS)]
    return _clr_cache[name]


def build_source_color_map(df: pd.DataFrame) -> Dict[str, str]:
    """Return {cell_type: hex} using the canonical palette."""
    sources = (
        df.groupby("source", observed=True)["flow_value"]
        .sum().sort_values(ascending=False).index.tolist()
    )
    return {src: get_cell_color(src) for src in sources}


# ══════════════════════════════════════════════════════════════════════════════
#  CELL PROPORTIONS
# ══════════════════════════════════════════════════════════════════════════════

CELL_PROPORTIONS: Dict[str, Dict[str, float]] = {
    "NH": {
        "Ventr_CM": 42.6, "PC": 17.6, "Cap_EC": 14.7, "FB": 11.4,
        "Macrophage": 2.9, "SMC": 2.5, "Act_FB": 2.5, "Art_EC": 1.6,
        "T_Cell": 1.1, "Mast_Cell": 0.9, "NK": 0.7, "Monocyte": 0.6,
        "Ven_EC": 0.5, "NC": 0.4,
    },
    "DCM": {
        "Ventr_CM": 29.1, "FB": 28.2, "Macrophage": 9.8, "Cap_EC": 8.9,
        "Act_FB": 7.7, "PC": 6.1, "SMC": 2.6, "Endocardial_EC": 1.5,
        "T_Cell": 1.4, "Adipocyte": 1.2, "Art_EC": 1.1, "Lymphatic_EC": 1.1,
        "NC": 0.6, "Monocyte": 0.3, "Mast_Cell": 0.3, "Epicardial_EC": 0.1,
    },
    "HCM": {
        "Ventr_CM": 35.1, "FB": 20.8, "Cap_EC": 10.6, "Macrophage": 8.2,
        "Act_FB": 7.3, "PC": 6.9, "SMC": 2.6, "Art_EC": 2.5,
        "Adipocyte": 1.5, "T_Cell": 1.5, "Lymphatic_EC": 1.4,
        "Endocardial_EC": 1.0, "NC": 0.5, "Epicardial_Cell": 0.1,
    },
    "MI_ischaemic": {
        "Act_FB": 64.5, "Macrophage": 10.8, "Ventr_CM": 10.1, "Art_EC": 8.9,
        "SMC": 2.4, "T_Cell": 1.7, "FB": 0.6, "Lymphatic_EC": 0.6,
        "NC": 0.1, "B_Cell": 0.1, "Endocardial_EC": 0.1, "Adipocyte": 0.1,
        "PC": 0.0, "Mast_Cell": 0.0, "Cap_EC": 0.0,
    },
    "MI_fibrotic": {
        "Ventr_CM": 21.9, "Macrophage": 17.6, "Act_FB": 16.4, "Art_EC": 15.5,
        "FB": 11.7, "SMC": 6.0, "T_Cell": 5.7, "NC": 1.0, "Adipocyte": 1.0,
        "Lymphatic_EC": 0.8, "Endocardial_EC": 0.8, "B_Cell": 0.7,
        "Cap_EC": 0.5, "PC": 0.4, "Mast_Cell": 0.0,
    },
}


# ══════════════════════════════════════════════════════════════════════════════
#  TUNING CONSTANTS
# ══════════════════════════════════════════════════════════════════════════════

TOP_N_SOURCES_HEATMAP   = 20
TOP_N_RECEPTORS_HEATMAP = 25
TOP_N_RECEPTORS_BAR     = 12
TOP_N_RECEPTORS_SANKEY  = 12
TOP_N_RECEIVERS_NETWORK = 8
TOP_N_RECEIVERS_SANKEY  = 12

USE_Q_WEIGHTED_FLOW     = False
Q_FLOOR                 = 1e-300
BASE_SCORE_COLS_FOR_QW  = ["score", "log_score", "total_score", "interaction_score"]
Q_COL_CANDIDATES        = ["q_perm_norm", "q_perm", "qvalue", "q_value", "fdr", "padj", "adj_p"]
_FLOW_SUFFIX            = "_qw" if USE_Q_WEIGHTED_FLOW else "_raw"

# Append "_paracrine" to file suffix when autocrine is excluded so the files
# self-document even if someone pulls a single PDF out of context.
if EXCLUDE_AUTOCRINE:
    _FLOW_SUFFIX = _FLOW_SUFFIX + "_paracrine"

FLOW_SCORE_PRIORITY = [
    "score", "total_score", "interaction_score",
    "inflow_post", "total_potential", "log_score",
]

TOP_LIGANDS_PER_SR_LABEL        = 2
TOP_LIGANDS_PER_RECEPTOR_LABEL  = 2
TOP_N_SENDERS_WITH_LIGAND_LABELS = 5

MIN_BAND_PCT_FOR_LABEL   = 1.0
MIN_BAND_H_FOR_LABEL     = 0.010
MIN_RECEPTOR_H_FOR_LIGANDS = 0.060
MIN_SENDER_LABEL_GAP     = 0.018
MIN_TOTAL_FLOW_TARGET    = 0.0

# delta lollipop
TOP_N_DELTA_SENDERS          = 18
TOP_N_DELTA_RECEPTORS        = 20
DELTA_LABEL_FONTSIZE         = 13
DELTA_TICK_FONTSIZE          = 13
DELTA_VALUE_FONTSIZE         = 10
DELTA_TITLE_FONTSIZE         = 18
DELTA_POINT_SIZE             = 90
DELTA_LINEWIDTH              = 4.0
DELTA_PANEL_HEIGHT_PER_ITEM  = 0.46
DELTA_MIN_FIG_HEIGHT         = 6.5
DELTA_XPAD_FRAC              = 0.06
DELTA_TEXT_OFFSET_FRAC       = 0.018
DELTA_ANNOTATE_FRAC          = 0.10

# network diagram
_SND_FALLBACK_PROP = 0.3
_SND_DOT_MIN       = 0.022
_SND_DOT_MAX       = 0.055
_SND_TGT_MIN       = 0.10
_SND_TGT_MAX       = 0.22
_SND_PW_MIN        = 0.003
_SND_PW_MAX        = 0.030
_SND_ROW_H         = 0.11
_SND_FONTSIZE_TITLE    = 13
_SND_FONTSIZE_SUBTITLE = 9
_SND_FONTSIZE_NAME     = 11
_SND_FONTSIZE_RANK     = 9
_SND_FONTSIZE_PCT      = 9
_SND_FONTSIZE_TGT      = 11
_SND_FIG_W      = 10.0
_SND_FIG_H_BASE = 5.0
_SND_TOP_N      = 8


# ══════════════════════════════════════════════════════════════════════════════
#  NETWORK DIAGRAM HELPERS
# ══════════════════════════════════════════════════════════════════════════════

def _snd_dot_r(name: str, props: Dict[str, float]) -> float:
    all_sv = [np.sqrt(max(v, 0.01)) for v in props.values()] if props else [1.0]
    s_min, s_max = min(all_sv), max(all_sv)
    sv = np.sqrt(max(props.get(name, _SND_FALLBACK_PROP), 0.01))
    return _SND_DOT_MIN + (sv - s_min) / max(s_max - s_min, 1e-9) * (_SND_DOT_MAX - _SND_DOT_MIN)


def _snd_tgt_r(name: str, props: Dict[str, float]) -> float:
    all_sv = [np.sqrt(max(v, 0.01)) for v in props.values()] if props else [1.0]
    s_min, s_max = min(all_sv), max(all_sv)
    sv = np.sqrt(max(props.get(name, _SND_FALLBACK_PROP), 0.01))
    return _SND_TGT_MIN + (sv - s_min) / max(s_max - s_min, 1e-9) * (_SND_TGT_MAX - _SND_TGT_MIN)


def _snd_arrow_hw(pct: float, max_pct: float) -> float:
    return _SND_PW_MIN + (pct / max(max_pct, 1e-9)) * (_SND_PW_MAX - _SND_PW_MIN)


def _draw_tapered_arrow(
    ax: plt.Axes,
    x0: float, y0: float,
    x1: float, y1: float,
    hw: float, color: str,
    alpha: float = 0.85, zorder: int = 3,
) -> None:
    dx, dy = x1 - x0, y1 - y0
    length = max(np.sqrt(dx**2 + dy**2), 1e-9)
    ux, uy = dx / length, dy / length
    px, py = -uy, ux
    b1  = np.array([x0 + px * hw, y0 + py * hw])
    b2  = np.array([x0 - px * hw, y0 - py * hw])
    tip = np.array([x1, y1])
    ax.add_patch(plt.Polygon(
        [b1, b2, tip], closed=True,
        facecolor=color, edgecolor="none", alpha=alpha, zorder=zorder,
    ))


# ══════════════════════════════════════════════════════════════════════════════
#  FILE DISCOVERY
# ══════════════════════════════════════════════════════════════════════════════

def get_condition_alllr_dir(condition: str, mode: str) -> str:
    """
    Return:
      RESULTS/<mode>/<condition_folder>/CCI_highconf...after_phuego_net/allLR
    """

    mode_dir = os.path.join(RESULTS, mode)
    if not os.path.isdir(mode_dir):
        raise FileNotFoundError(f"Mode directory not found: {mode_dir}")

    if condition not in COND_TO_FOLDER:
        raise KeyError(f"Condition '{condition}' not in COND_TO_FOLDER")

    condition_dir = os.path.join(mode_dir, COND_TO_FOLDER[condition])
    if not os.path.isdir(condition_dir):
        raise FileNotFoundError(f"Condition directory not found: {condition_dir}")

    # Prefer exact folder if present
    exact_cci = os.path.join(
        condition_dir,
        CCC_SUBDIR
    )

    if os.path.isdir(exact_cci):
        cci_dir = exact_cci
    else:
        # Fallback: accept any q/rankpct version
        cci_candidates = sorted(glob.glob(
            os.path.join(
                condition_dir,
                "CCI_highconf_permNorm_q_*__rankpct_*_after_phuego_net"
            )
        ))

        cci_candidates = [x for x in cci_candidates if os.path.isdir(x)]

        if not cci_candidates:
            raise FileNotFoundError(
                f"No CCI_highconf_*_after_phuego_net directory found in: {condition_dir}"
            )

        if len(cci_candidates) > 1:
            print(f"  [WARN] multiple CCI dirs for {condition} / {mode}; using first:")
            for x in cci_candidates:
                print(f"         - {x}")

        cci_dir = cci_candidates[0]

    alllr = os.path.join(cci_dir, "allLR")
    if not os.path.isdir(alllr):
        raise FileNotFoundError(f"allLR directory not found: {alllr}")

    return alllr


def discover_edge_files_for_condition(condition: str, mode: str) -> List[str]:
    """
    Load all edge files inside:
      RESULTS/<mode>/<condition_folder>/CCI_highconf.../allLR/*__edges.csv
    """

    alllr = get_condition_alllr_dir(condition, mode)

    # First try mode-specific files, e.g.
    # Ventr_CM_global_...__edges.csv
    # Ventr_CM_within_ct_...__edges.csv
    files = sorted(glob.glob(os.path.join(alllr, f"*_{mode}_*__edges.csv")))

    # Fallback: any edge file
    if not files:
        files = sorted(glob.glob(os.path.join(alllr, "*__edges.csv")))

    if not files:
        raise FileNotFoundError(f"No edge files found in: {alllr}")

    return files


# ══════════════════════════════════════════════════════════════════════════════
#  FLOW COMPUTATION
# ══════════════════════════════════════════════════════════════════════════════

def _find_col(df: pd.DataFrame, candidates: List[str]):
    low = {c.lower(): c for c in df.columns}
    for c in candidates:
        if c.lower() in low:
            return low[c.lower()]
    return None


def compute_q_weighted_flow(df: pd.DataFrame) -> pd.Series:
    base_col = _find_col(df, BASE_SCORE_COLS_FOR_QW)
    if base_col is None:
        warnings.warn("[q-weighted] No base score column found. flow_value = 0.", UserWarning)
        return pd.Series(0.0, index=df.index)
    base = pd.to_numeric(df[base_col], errors="coerce").fillna(0.0)
    q_col = _find_col(df, Q_COL_CANDIDATES)
    if q_col is None:
        warnings.warn(f"[q-weighted] No q-value column found. Falling back to '{base_col}'.", UserWarning)
        return base.clip(lower=0)
    q_vals = pd.to_numeric(df[q_col], errors="coerce")
    if q_vals.isna().all():
        warnings.warn(f"[q-weighted] '{q_col}' is all NaN. Falling back to '{base_col}'.", UserWarning)
        return base.clip(lower=0)
    q_clipped = q_vals.clip(lower=Q_FLOOR, upper=1.0)
    neg_log_q = (-np.log10(q_clipped)).fillna(1.0).clip(lower=0.0)
    return (base * neg_log_q).clip(lower=0.0)


def choose_flow_score_column(df: pd.DataFrame) -> str:
    for col in FLOW_SCORE_PRIORITY:
        if col in df.columns and pd.to_numeric(df[col], errors="coerce").notna().any():
            return col
    raise KeyError(f"No flow score column found. Tried: {FLOW_SCORE_PRIORITY}")


def sanitize_flow_values(series: pd.Series) -> pd.Series:
    vals = pd.to_numeric(series, errors="coerce").replace([np.inf, -np.inf], np.nan).fillna(0.0)
    return vals.clip(lower=0).astype(float)


# ══════════════════════════════════════════════════════════════════════════════
#  DATA HELPERS
# ══════════════════════════════════════════════════════════════════════════════

def weighted_mean(values: pd.Series, weights: pd.Series) -> float:
    vals = pd.to_numeric(values, errors="coerce")
    w    = pd.to_numeric(weights, errors="coerce")
    mask = vals.notna() & w.notna() & (w > 0)
    return float(np.average(vals[mask], weights=w[mask])) if mask.sum() > 0 else np.nan


def collapse_top_names(names, top_n: int = 2) -> str:
    names = [str(x) for x in names if pd.notna(x) and str(x).strip()]
    seen  = []
    for x in names:
        if x not in seen:
            seen.append(x)
    if not seen:
        return ""
    if len(seen) <= top_n:
        return ", ".join(seen)
    return ", ".join(seen[:top_n]) + f" +{len(seen) - top_n}"


def _spread_positions(
    y_positions: List[float],
    min_gap: float = 0.018,
    y_low: float = 0.015,
    y_high: float = 0.985,
) -> List[float]:
    if not y_positions:
        return []
    arr   = np.array(y_positions, dtype=float)
    order = np.argsort(arr)
    vals  = arr[order].copy()
    vals[0] = max(vals[0], y_low)
    for i in range(1, len(vals)):
        vals[i] = max(vals[i], vals[i - 1] + min_gap)
    if vals[-1] > y_high:
        vals -= (vals[-1] - y_high)
        for i in range(len(vals) - 2, -1, -1):
            vals[i] = min(vals[i], vals[i + 1] - min_gap)
        if vals[0] < y_low:
            vals += (y_low - vals[0])
    out        = np.empty_like(vals)
    out[order] = vals
    return out.tolist()


def safe_name(x: str) -> str:
    return str(x).replace("/", "_").replace(" ", "_")


def _flow_axis_label() -> str:
    return ("% total q-weighted flow\n(log_score × −log10(q))"
            if USE_Q_WEIGHTED_FLOW else "% total incoming strength")


# ══════════════════════════════════════════════════════════════════════════════
#  DATA LOADING
# ══════════════════════════════════════════════════════════════════════════════

def load_all_conditions_all_targets(
    conditions: List[str] = CONDITIONS,
    mode: str = "global",
) -> Tuple[pd.DataFrame, str]:
    frames, chosen_flow_col = [], None
    n_autocrine_dropped = 0

    for cond in conditions:
        files = discover_edge_files_for_condition(cond, mode=mode)
        print(f"  {cond}: {len(files)} edge files")

        for path in files:
            try:
                df = pd.read_csv(path)
            except Exception as e:
                print(f"  [WARN] {path}: {e}")
                continue

            if not {"source", "target", "ligand", "receptor"}.issubset(df.columns):
                print(f"  [WARN] skipping {os.path.basename(path)}: missing columns")
                continue

            # ── PARACRINE FILTER ────────────────────────────────────────
            # Drop autocrine edges (source == target) before any aggregation
            # so flow totals, ranks, percentages and downstream summaries all
            # reflect paracrine signalling only.
            if EXCLUDE_AUTOCRINE:
                src = df["source"].astype(str)
                tgt = df["target"].astype(str)
                auto_mask = (src == tgt)
                n_drop = int(auto_mask.sum())
                if n_drop > 0:
                    df = df.loc[~auto_mask].copy()
                    n_autocrine_dropped += n_drop

            if df.empty:
                continue

            if USE_Q_WEIGHTED_FLOW:
                df["flow_value"]    = compute_q_weighted_flow(df)
                flow_col_used       = "q_weighted (log_score × −log10(q_perm_norm))"
            else:
                flow_col = choose_flow_score_column(df)
                if chosen_flow_col is None:
                    chosen_flow_col = flow_col
                df["flow_value"] = sanitize_flow_values(df[flow_col])
                if df["flow_value"].sum() <= 0 and flow_col != "score" and "score" in df.columns:
                    flow_col         = "score"
                    df["flow_value"] = sanitize_flow_values(df[flow_col])
                flow_col_used = flow_col

            if df["flow_value"].sum() <= 0:
                continue

            df["flow_col_used"] = flow_col_used
            df["condition"]     = cond
            df["lr_pair"]       = df["ligand"].astype(str) + " -> " + df["receptor"].astype(str)
            for col in ("source", "target", "ligand", "receptor"):
                df[col] = df[col].astype(str)
            frames.append(df)

    if not frames:
        raise FileNotFoundError("No valid CCI edge files found.")

    if EXCLUDE_AUTOCRINE:
        print(f"\n  [PARACRINE] dropped {n_autocrine_dropped:,} autocrine edges (source == target)")

    combined              = pd.concat(frames, ignore_index=True)
    combined["condition"] = pd.Categorical(combined["condition"], categories=conditions, ordered=True)

    # Belt-and-braces: enforce paracrine after concat too, in case any
    # edge file slipped through with a mislabelled column.
    if EXCLUDE_AUTOCRINE:
        before = len(combined)
        combined = combined.loc[combined["source"] != combined["target"]].copy()
        residual = before - len(combined)
        if residual > 0:
            print(f"  [PARACRINE] post-concat sweep removed {residual} extra autocrine rows")

    global_flow_col = (
        "q_weighted (log_score × −log10(q_perm_norm))"
        if USE_Q_WEIGHTED_FLOW
        else (chosen_flow_col or choose_flow_score_column(combined))
    )
    return combined, global_flow_col


# ══════════════════════════════════════════════════════════════════════════════
#  SUMMARY TABLES
# ══════════════════════════════════════════════════════════════════════════════

def compute_source_summary(df: pd.DataFrame) -> pd.DataFrame:
    out = (
        df.groupby(["condition", "source"], observed=True)
        .agg(total_flow=("flow_value", "sum"), n_edges=("flow_value", "size"),
             n_ligands=("ligand", "nunique"), n_receptors=("receptor", "nunique"),
             mean_flow=("flow_value", "mean"))
        .reset_index()
    )
    ct = out.groupby("condition", observed=True)["total_flow"].transform("sum")
    out["pct_total_flow"]    = np.where(ct > 0, 100 * out["total_flow"] / ct, 0.0)
    out["rank_in_condition"] = (
        out.groupby("condition", observed=True)["total_flow"]
        .rank(method="first", ascending=False).astype(int)
    )
    return out.sort_values(["condition", "total_flow", "source"], ascending=[True, False, True])


def compute_receptor_summary(df: pd.DataFrame) -> pd.DataFrame:
    rec = (
        df.groupby(["condition", "receptor"], observed=True)
        .agg(total_flow=("flow_value", "sum"), n_edges=("flow_value", "size"),
             n_sources=("source", "nunique"), n_ligands=("ligand", "nunique"),
             mean_flow=("flow_value", "mean"))
        .reset_index()
    )
    rec["weighted_mean_rec_expr"] = np.nan

    top_source = (
        df.groupby(["condition", "receptor", "source"], observed=True)["flow_value"]
        .sum().reset_index(name="source_flow")
        .sort_values(["condition", "receptor", "source_flow"], ascending=[True, True, False])
    )
    top_source = (
        top_source.groupby(["condition", "receptor"], observed=True).first().reset_index()
        .rename(columns={"source": "dominant_source", "source_flow": "dominant_source_flow"})
    )
    top_ligand = (
        df.groupby(["condition", "receptor", "ligand"], observed=True)["flow_value"]
        .sum().reset_index(name="ligand_flow")
        .sort_values(["condition", "receptor", "ligand_flow"], ascending=[True, True, False])
    )
    top_ligand = (
        top_ligand.groupby(["condition", "receptor"], observed=True).first().reset_index()
        .rename(columns={"ligand": "dominant_ligand", "ligand_flow": "dominant_ligand_flow"})
    )
    rec = rec.merge(top_source, on=["condition", "receptor"], how="left")
    rec = rec.merge(top_ligand, on=["condition", "receptor"], how="left")

    ct = rec.groupby("condition", observed=True)["total_flow"].transform("sum")
    rec["pct_total_flow"]    = np.where(ct > 0, 100 * rec["total_flow"] / ct, 0.0)
    rec["rank_in_condition"] = (
        rec.groupby("condition", observed=True)["total_flow"]
        .rank(method="first", ascending=False).astype(int)
    )
    return rec.sort_values(["condition", "total_flow", "receptor"], ascending=[True, False, True])


def compute_source_receptor_summary(df: pd.DataFrame) -> pd.DataFrame:
    sr = (
        df.groupby(["condition", "source", "receptor"], observed=True)
        .agg(total_flow=("flow_value", "sum"), n_edges=("flow_value", "size"),
             n_ligands=("ligand", "nunique"), mean_flow=("flow_value", "mean"))
        .reset_index()
    )
    lig = (
        df.groupby(["condition", "source", "receptor", "ligand"], observed=True)["flow_value"]
        .sum().reset_index(name="ligand_flow")
        .sort_values(["condition", "source", "receptor", "ligand_flow"], ascending=[True, True, True, False])
    )
    lig = (
        lig.groupby(["condition", "source", "receptor"], observed=True).first().reset_index()
        .rename(columns={"ligand": "dominant_ligand", "ligand_flow": "dominant_ligand_flow"})
    )
    sr = sr.merge(lig, on=["condition", "source", "receptor"], how="left")
    ct  = sr.groupby("condition", observed=True)["total_flow"].transform("sum")
    st  = sr.groupby(["condition", "source"], observed=True)["total_flow"].transform("sum")
    rt  = sr.groupby(["condition", "receptor"], observed=True)["total_flow"].transform("sum")
    sr["pct_total_flow"]      = np.where(ct > 0, 100 * sr["total_flow"] / ct, 0.0)
    sr["pct_within_source"]   = np.where(st > 0, 100 * sr["total_flow"] / st, 0.0)
    sr["pct_within_receptor"] = np.where(rt > 0, 100 * sr["total_flow"] / rt, 0.0)
    return sr.sort_values(["condition", "total_flow", "source", "receptor"], ascending=[True, False, True, True])


def save_summary_tables(df: pd.DataFrame, save_dir: str) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    keep = [c for c in [
        "condition", "source", "target", "ligand", "receptor",
        "mean_lig_expr", "mean_rec_expr",
        "score", "log_score", "total_score", "interaction_score", "total_potential",
        "q_perm_norm", "q_perm", "qvalue", "flow_col_used", "flow_value",
        "z_score", "robust_z_logscore", "rank_pct_logscore", "z_perm", "logp_perm_norm",
    ] if c in df.columns]

    tag = _FLOW_SUFFIX
    df[keep].sort_values(["condition", "flow_value"], ascending=[True, False]).to_csv(
        os.path.join(save_dir, f"cci_summary_table{tag}.csv"), index=False)

    source_summary = compute_source_summary(df)
    source_summary.to_csv(os.path.join(save_dir, f"source_strength{tag}.csv"), index=False)

    receptor_summary = compute_receptor_summary(df)
    receptor_summary.to_csv(os.path.join(save_dir, f"receptor_activation{tag}.csv"), index=False)

    sr_summary = compute_source_receptor_summary(df)
    sr_summary.to_csv(os.path.join(save_dir, f"source_to_receptor_strength{tag}.csv"), index=False)

    return source_summary, receptor_summary, sr_summary


# ══════════════════════════════════════════════════════════════════════════════
#  SUMMARY PLOTS
# ══════════════════════════════════════════════════════════════════════════════

def plot_source_strength_heatmap(source_summary: pd.DataFrame, save_dir: str, target: str) -> None:
    top = source_summary.groupby("source", observed=True)["total_flow"].sum().nlargest(TOP_N_SOURCES_HEATMAP).index
    pivot = (
        source_summary[source_summary["source"].isin(top)]
        .pivot(index="source", columns="condition", values="pct_total_flow")
        .reindex(columns=CONDITIONS).fillna(0.0)
    )
    if pivot.empty:
        return
    pivot = pivot.loc[pivot.mean(axis=1).sort_values(ascending=False).index]
    fig, ax = plt.subplots(figsize=(6.6, max(4.5, 0.36 * len(pivot))))
    sns.heatmap(pivot, ax=ax, cmap="Blues", linewidths=0.4, linecolor="#e0e0e0",
                annot=True, fmt=".1f", cbar_kws={"label": _flow_axis_label(), "shrink": 0.65},
                xticklabels=[_cond_label(c).replace("\n", " ") for c in CONDITIONS])
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    ax.set_title(f"Top senders → {target} [{mode_tag}, {_signal_mode_tag()}]",
                 fontweight="bold", pad=10)
    ax.set_xlabel(""); ax.set_ylabel("Sender cell type")
    ax.tick_params(axis="x", rotation=30, labelsize=9)
    ax.tick_params(axis="y", labelsize=9)
    plt.tight_layout()
    fig.savefig(os.path.join(save_dir, f"01_source_strength_heatmap_score_pct{_FLOW_SUFFIX}.pdf"),
                bbox_inches="tight", dpi=150)
    plt.close(fig)


def plot_receptor_activation_heatmap(receptor_summary: pd.DataFrame, save_dir: str, target: str) -> None:
    top = receptor_summary.groupby("receptor", observed=True)["total_flow"].sum().nlargest(TOP_N_RECEPTORS_HEATMAP).index
    pivot = (
        receptor_summary[receptor_summary["receptor"].isin(top)]
        .pivot(index="receptor", columns="condition", values="pct_total_flow")
        .reindex(columns=CONDITIONS).fillna(0.0)
    )
    if pivot.empty:
        return
    pivot = pivot.loc[pivot.mean(axis=1).sort_values(ascending=False).index]
    fig, ax = plt.subplots(figsize=(6.8, max(5.2, 0.34 * len(pivot))))
    sns.heatmap(pivot, ax=ax, cmap="YlOrRd", linewidths=0.4, linecolor="#e0e0e0",
                annot=True, fmt=".1f", cbar_kws={"label": _flow_axis_label(), "shrink": 0.65},
                xticklabels=[_cond_label(c).replace("\n", " ") for c in CONDITIONS])
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    ax.set_title(f"Ranked receptors [{mode_tag}, {_signal_mode_tag()}]\nTarget = {target}",
                 fontweight="bold", pad=10)
    ax.set_xlabel(""); ax.set_ylabel("Receptor")
    ax.tick_params(axis="x", rotation=30, labelsize=9)
    ax.tick_params(axis="y", labelsize=8)
    plt.tight_layout()
    fig.savefig(os.path.join(save_dir, f"02_receptor_activation_heatmap_score_pct{_FLOW_SUFFIX}.pdf"),
                bbox_inches="tight", dpi=150)
    plt.close(fig)


def plot_receptor_ranking_bars(receptor_summary: pd.DataFrame, save_dir: str, target: str) -> None:
    fig, axes = plt.subplots(1, len(CONDITIONS), figsize=(4.7 * len(CONDITIONS), 7.8), sharex=False)
    if len(CONDITIONS) == 1:
        axes = [axes]
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    for ax, cond in zip(axes, CONDITIONS):
        sub = (receptor_summary[receptor_summary["condition"] == cond]
               .sort_values("total_flow", ascending=False).head(TOP_N_RECEPTORS_BAR)
               .sort_values("total_flow", ascending=True))
        if sub.empty:
            ax.axis("off"); continue
        labels = [f"{int(r)}. {rec}" for r, rec in zip(sub["rank_in_condition"], sub["receptor"])]
        bars   = ax.barh(labels, sub["pct_total_flow"].values, color=_cond_color(cond), alpha=0.9)
        for bar, pct, dom in zip(bars, sub["pct_total_flow"].values, sub["dominant_source"]):
            ax.text(bar.get_width() + 0.25, bar.get_y() + bar.get_height() / 2,
                    f"{pct:.1f}%  |  top sender: {dom}", va="center", fontsize=7, color="#333333")
        ax.set_title(_cond_label(cond).replace("\n", " "), fontweight="bold", color=_cond_color(cond), pad=10)
        ax.set_xlabel(_flow_axis_label())
        ax.grid(axis="x", color="#ededed", linewidth=0.6); ax.set_axisbelow(True)
        ax.tick_params(axis="y", labelsize=8)
    fig.suptitle(
        f"Top ranked receptors [{mode_tag}, {_signal_mode_tag()}] | target = {target}",
        fontsize=12, fontweight="bold", y=1.02,
    )
    plt.tight_layout()
    fig.savefig(os.path.join(save_dir, f"03_receptor_ranking_barplots{_FLOW_SUFFIX}.pdf"),
                bbox_inches="tight", dpi=150)
    plt.close(fig)


def plot_sender_dotplot_per_condition(df: pd.DataFrame, save_dir: str, target: str) -> None:
    fig, axes = plt.subplots(1, len(CONDITIONS), figsize=(5.0 * len(CONDITIONS), 6.0), sharex=False)
    if len(CONDITIONS) == 1:
        axes = [axes]
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    for ax, cond in zip(axes, CONDITIONS):
        sub = df[df["condition"] == cond]
        if sub.empty:
            ax.axis("off")
            ax.set_title(_cond_label(cond).replace("\n", " "), fontweight="bold", fontsize=16, color=_cond_color(cond))
            continue
        sr = (sub.groupby("source", observed=True)["flow_value"].sum()
              .reset_index(name="total_flow").sort_values("total_flow", ascending=True).reset_index(drop=True))
        y, x = np.arange(len(sr)), sr["total_flow"].values
        ax.scatter(x, y, s=140, color=_cond_color(cond), edgecolors="black", linewidths=0.7, zorder=3)
        x_max = float(x.max()) if len(x) else 1.0
        for xi, yi in zip(x, y):
            ax.text(xi + 0.018 * max(x_max, 1e-6), yi, f"{xi:.2f}", va="center", ha="left", fontsize=13, color="#333333")
        ax.set_yticks(y); ax.set_yticklabels(sr["source"].tolist(), fontsize=16)
        ax.set_xlabel("q-weighted flow" if USE_Q_WEIGHTED_FLOW else "Total score", fontsize=13)
        ax.set_xlim(0, x_max * 1.35)
        ax.tick_params(axis="x", labelsize=12); ax.tick_params(axis="y", length=0)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.set_title(_cond_label(cond).replace("\n", " "), fontweight="bold", fontsize=16, color=_cond_color(cond), pad=12)
    fig.suptitle(
        f"Senders → {target}  [{mode_tag}, {_signal_mode_tag()}]\nTotal incoming score",
        fontsize=16, fontweight="bold", y=1.02,
    )
    plt.tight_layout(pad=1.5, w_pad=2.0)
    fig.savefig(os.path.join(save_dir, f"00_sender_dotplot_per_condition_score{_FLOW_SUFFIX}.pdf"),
                bbox_inches="tight", dpi=180)
    plt.close(fig)


def plot_sender_dotplot_pct_per_condition(df: pd.DataFrame, save_dir: str, target: str) -> None:
    fig, axes = plt.subplots(1, len(CONDITIONS), figsize=(5 * len(CONDITIONS), 7.0), sharex=False)
    if len(CONDITIONS) == 1:
        axes = [axes]
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    for ax, cond in zip(axes, CONDITIONS):
        sub = df[df["condition"] == cond]
        if sub.empty:
            ax.axis("off")
            ax.set_title(_cond_label(cond).replace("\n", " "), fontweight="bold", fontsize=16, color=_cond_color(cond))
            continue
        sr = sub.groupby("source", observed=True)["flow_value"].sum().reset_index(name="total_flow")
        ct = sr["total_flow"].sum()
        sr["pct"] = sr["total_flow"] / ct * 100 if ct > 0 else 0.0
        sr = sr.sort_values("pct", ascending=False).reset_index(drop=True)
        y, x = np.arange(len(sr)), sr["pct"].values
        ax.scatter(x, y, s=140, color=_cond_color(cond), edgecolors="black", linewidths=0.7, zorder=3)
        x_max = float(x.max()) if len(x) else 1.0
        for xi, yi in zip(x, y):
            ax.text(xi + 0.018 * max(x_max, 1e-6), yi, f"{xi:.1f}%", va="center", ha="left", fontsize=13, color="#333333")
        ax.set_yticks(y); ax.set_yticklabels(sr["source"].tolist(), fontsize=16)
        ax.set_xlabel("% of total incoming score", fontsize=13)
        ax.set_xlim(0, x_max * 1.35); ax.invert_yaxis()
        ax.tick_params(axis="x", labelsize=12); ax.tick_params(axis="y", length=0)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.set_title(_cond_label(cond).replace("\n", " "), fontweight="bold", fontsize=16, color=_cond_color(cond), pad=12)
    fig.suptitle(
        f"Senders → {target}  [{mode_tag}, {_signal_mode_tag()}]\n% of total incoming score",
        fontsize=16, fontweight="bold", y=1.02,
    )
    plt.tight_layout(pad=1.5, w_pad=2.0)
    fig.savefig(os.path.join(save_dir, f"00b_sender_dotplot_pct_per_condition{_FLOW_SUFFIX}.pdf"),
                bbox_inches="tight", dpi=180)
    plt.close(fig)


# ══════════════════════════════════════════════════════════════════════════════
#  SANKEY HELPERS
# ══════════════════════════════════════════════════════════════════════════════

def _bezier_band(
    ax: plt.Axes,
    x1: float, x2: float,
    y_bot_L: float, y_top_L: float,
    y_bot_R: float, y_top_R: float,
    color, zorder: int = 2,
) -> None:
    cx = (x1 + x2) / 2
    verts = [
        (x1, y_top_L), (cx, y_top_L), (cx, y_top_R), (x2, y_top_R),
        (x2, y_bot_R), (cx, y_bot_R), (cx, y_bot_L), (x1, y_bot_L),
        (x1, y_top_L),
    ]
    codes = [
        Path.MOVETO,
        Path.CURVE4, Path.CURVE4, Path.CURVE4,
        Path.LINETO,
        Path.CURVE4, Path.CURVE4, Path.CURVE4,
        Path.CLOSEPOLY,
    ]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor=color, edgecolor="none", zorder=zorder))


def _layout_nodes(order: List[str], totals: pd.Series, gap: float = 0.008) -> Dict[str, dict]:
    if not order:
        return {}
    total_sum = float(totals.sum())
    usable_h  = max(1.0 - gap * (len(order) - 1), 0.5)
    pos, y_top = {}, 1.0
    for name in order:
        frac = float(totals.loc[name]) / total_sum if total_sum > 0 else 0.0
        h    = frac * usable_h
        pos[name] = {"y_top": y_top, "y_bot": y_top - h, "h": h, "y_ctr": y_top - h / 2}
        y_top -= h + gap
    return pos


def _bar_fontsize(h: float) -> float:
    if h >= 0.055: return 10.4
    if h >= 0.030: return 9.0
    if h >= 0.018: return 7.8
    return 6.9


# ══════════════════════════════════════════════════════════════════════════════
#  INBOUND SANKEY  (senders → ranked receptors in target)
# ══════════════════════════════════════════════════════════════════════════════

def prepare_sankey_condition_data(df: pd.DataFrame, condition: str) -> dict:
    sub = df[df["condition"] == condition].copy()
    empty = dict(condition=condition, total_flow=0.0, sr=pd.DataFrame(),
                 source_totals=pd.Series(dtype=float), receptor_totals=pd.Series(dtype=float),
                 source_order=[], receptor_order=[], receptor_ranks={},
                 receptor_top_ligands={}, top_ligand_label_sources=[])
    if sub.empty:
        return empty

    sr = (sub.groupby(["source", "receptor"], observed=True)["flow_value"]
          .sum().reset_index(name="total_flow"))

    rec_full  = sr.groupby("receptor", observed=True)["total_flow"].sum().sort_values(ascending=False)
    top_recs  = rec_full.head(TOP_N_RECEPTORS_SANKEY).index.tolist()

    sr["receptor_plot"] = np.where(sr["receptor"].isin(top_recs), sr["receptor"], "Other_receptors")
    sr_plot = (sr.groupby(["source", "receptor_plot"], observed=True)["total_flow"]
               .sum().reset_index().rename(columns={"receptor_plot": "receptor"}))

    source_totals = sr_plot.groupby("source", observed=True)["total_flow"].sum().sort_values(ascending=False)
    top_lig_srcs  = source_totals.head(TOP_N_SENDERS_WITH_LIGAND_LABELS).index.tolist()

    # band labels: top ligands for top sender×receptor combos
    sr_lig = (sub.groupby(["source", "receptor", "ligand"], observed=True)["flow_value"]
              .sum().reset_index(name="ligand_flow"))
    sr_lig = sr_lig[sr_lig["receptor"].isin(top_recs) & sr_lig["source"].isin(top_lig_srcs)].copy()
    sr_lig = sr_lig.sort_values(["source", "receptor", "ligand_flow"], ascending=[True, True, False])

    band_label_map = {}
    for (src, rec), g in sr_lig.groupby(["source", "receptor"], observed=True):
        band_label_map[(src, rec)] = collapse_top_names(g["ligand"].tolist(), top_n=TOP_LIGANDS_PER_SR_LABEL)
    sr_plot["band_label"] = [
        band_label_map.get((src, rec), "") if rec != "Other_receptors" else ""
        for src, rec in zip(sr_plot["source"], sr_plot["receptor"])
    ]

    # receptor-level top ligands (subtitle inside receptor bar)
    rec_lig = (sub.groupby(["receptor", "ligand"], observed=True)["flow_value"]
               .sum().reset_index(name="ligand_flow"))
    rec_lig["receptor_plot"] = np.where(rec_lig["receptor"].isin(top_recs), rec_lig["receptor"], "Other_receptors")
    rec_lig = (rec_lig.groupby(["receptor_plot", "ligand"], observed=True)["ligand_flow"]
               .sum().reset_index().sort_values(["receptor_plot", "ligand_flow"], ascending=[True, False]))
    receptor_top_ligands = {}
    for rec, g in rec_lig.groupby("receptor_plot", observed=True):
        if rec != "Other_receptors":
            receptor_top_ligands[rec] = collapse_top_names(g["ligand"].tolist(), top_n=TOP_LIGANDS_PER_RECEPTOR_LABEL)

    receptor_totals = sr_plot.groupby("receptor", observed=True)["total_flow"].sum().sort_values(ascending=False)
    receptor_order  = [r for r in receptor_totals.index if r != "Other_receptors"]
    if "Other_receptors" in receptor_totals.index:
        receptor_order.append("Other_receptors")
    receptor_ranks = {r: i + 1 for i, r in enumerate(receptor_order) if r != "Other_receptors"}

    return dict(condition=condition, total_flow=float(sr_plot["total_flow"].sum()),
                sr=sr_plot, source_totals=source_totals, receptor_totals=receptor_totals,
                source_order=source_totals.index.tolist(), receptor_order=receptor_order,
                receptor_ranks=receptor_ranks, receptor_top_ligands=receptor_top_ligands,
                top_ligand_label_sources=top_lig_srcs)


def draw_source_to_receptor_sankey(
    ax: plt.Axes,
    cond_data: dict,
    source_colors: Dict[str, str],
    title_color: str,
    target: str,
    show_source_labels: bool = True,
) -> None:
    if cond_data["total_flow"] <= 0 or cond_data["sr"].empty:
        ax.axis("off"); return

    sr                       = cond_data["sr"].copy()
    source_totals            = cond_data["source_totals"]
    top_ligand_label_sources = cond_data["top_ligand_label_sources"]
    receptor_totals          = cond_data["receptor_totals"]
    source_order             = cond_data["source_order"]
    receptor_order           = cond_data["receptor_order"]
    receptor_ranks           = cond_data["receptor_ranks"]
    receptor_top_ligands     = cond_data["receptor_top_ligands"]
    total_flow               = cond_data["total_flow"]

    src_pos = _layout_nodes(source_order, source_totals, gap=0.006)
    rec_pos = _layout_nodes(receptor_order, receptor_totals, gap=0.012)

    # ── tighter geometry ──────────────────────────────────────────────────
    xL, left_w  = 1.15, 0.42
    xR, right_w = 4.30, 1.45
    fX1 = xL + left_w + 0.04    # tight gap
    fX2 = xR - 0.04             # tight gap

    label_x   = xL - 0.12
    leader_x0 = xL - 0.08
    leader_x1 = xL - 0.015
    ligand_label_x = fX1 + 0.38

    src_offsets  = {s: 0.0 for s in source_order}
    rec_offsets  = {r: 0.0 for r in receptor_order}
    rec_rank_map = {r: i for i, r in enumerate(receptor_order)}

    raw_y      = [src_pos[s]["y_ctr"] for s in source_order]
    adj_y      = _spread_positions(raw_y, min_gap=MIN_SENDER_LABEL_GAP, y_low=0.02, y_high=0.98)
    sender_label_y = dict(zip(source_order, adj_y))

    # ── bezier bands ──────────────────────────────────────────────────────
    for src in source_order:
        sub_sr = sr[sr["source"] == src].copy()
        sub_sr["rec_rank"] = sub_sr["receptor"].map(rec_rank_map)
        sub_sr = sub_sr.sort_values(["rec_rank", "total_flow"], ascending=[True, False])
        src_total = float(source_totals.loc[src])
        sp = src_pos[src]

        for _, row in sub_sr.iterrows():
            rec  = row["receptor"]
            flow = float(row["total_flow"])
            if flow <= 0:
                continue
            rp       = rec_pos[rec]
            frac_src = flow / src_total if src_total > 0 else 0.0
            frac_rec = flow / float(receptor_totals.loc[rec]) if float(receptor_totals.loc[rec]) > 0 else 0.0

            ly_top = sp["y_top"]  - src_offsets[src] * sp["h"]
            ly_bot = ly_top - frac_src * sp["h"]
            ry_top = rp["y_top"]  - rec_offsets[rec] * rp["h"]
            ry_bot = ry_top - frac_rec * rp["h"]
            src_offsets[src] += frac_src
            rec_offsets[rec] += frac_rec

            rgb        = mcolors.to_rgb(get_cell_color(src))
            _bezier_band(ax, fX1, fX2, ly_bot, ly_top, ry_bot, ry_top, (*rgb, 0.72), zorder=2)

            avg_h     = ((ly_top - ly_bot) + (ry_top - ry_bot)) / 2
            pct_total = 100.0 * flow / total_flow if total_flow > 0 else 0.0
            band_lbl  = str(row.get("band_label", "")).strip()
            if (src in top_ligand_label_sources and band_lbl and rec != "Other_receptors"
                    and pct_total >= MIN_BAND_PCT_FOR_LABEL and avg_h >= MIN_BAND_H_FOR_LABEL):
                ax.text(ligand_label_x, (ly_top + ly_bot) / 2, band_lbl,
                        ha="left", va="center", fontsize=7.5, color="#222222",
                        zorder=5, clip_on=False,
                        path_effects=[pe.withStroke(linewidth=2.6, foreground="white")])

    # ── sender bars + labels ──────────────────────────────────────────────
    for src in source_order:
        sp  = src_pos[src]
        pct = 100.0 * float(source_totals.loc[src]) / total_flow if total_flow > 0 else 0.0
        ax.add_patch(Rectangle((xL, sp["y_bot"]), left_w, sp["h"],
                                facecolor=get_cell_color(src), edgecolor="none", zorder=3))
        if show_source_labels:
            y_lab = sender_label_y[src]
            fs    = _bar_fontsize(sp["h"])
            ax.plot([leader_x0, leader_x1], [y_lab, sp["y_ctr"]],
                    color=(0.25, 0.25, 0.25, 0.55), linewidth=0.7, zorder=4)
            ax.text(label_x, y_lab, f"{src} ({pct:.1f}%)",
                    ha="right", va="center", fontsize=fs, color="#333333",
                    clip_on=False, zorder=6,
                    path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])

    # ── receptor bars (dark) + labels inside ─────────────────────────────
    for rec in receptor_order:
        rp   = rec_pos[rec]
        rank = receptor_ranks.get(rec, None)
        ax.add_patch(Rectangle((xR, rp["y_bot"]), right_w, rp["h"],
                                facecolor="#4A4A4A", edgecolor="none", zorder=3))
        lbl = "Other receptors" if rec == "Other_receptors" else (f"{rank}. {rec}" if rank else rec)
        fs  = _bar_fontsize(rp["h"])
        ax.text(xR + 0.06, rp["y_ctr"] + (0.010 if rp["h"] >= 0.070 else 0.0),
                lbl, ha="left", va="center", fontsize=fs,
                color="white", fontweight="bold", clip_on=False, zorder=4)
        if rec != "Other_receptors" and rp["h"] >= MIN_RECEPTOR_H_FOR_LIGANDS:
            lig = receptor_top_ligands.get(rec, "")
            if lig:
                ax.text(xR + 0.06, rp["y_ctr"] - 0.022, lig,
                        ha="left", va="center", fontsize=max(fs - 2.5, 5.5),
                        color=(1, 1, 1, 0.82), clip_on=False, zorder=4)

    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    ax.text(xL + left_w / 2, 1.055, "Senders", ha="center", va="bottom", fontsize=12, color="#666666")
    ax.text(xR + right_w / 2, 1.055,
            f"Ranked receptors in {target} [{mode_tag}, {_signal_mode_tag()}]",
            ha="center", va="bottom", fontsize=11, color="#666666")
    ax.set_xlim(-0.80, 11.25); ax.set_ylim(-0.02, 1.10)
    ax.axis("off")
    ax.set_title(_cond_label(cond_data["condition"]).replace("\n", " "),
                 fontsize=11.5, fontweight="bold", color=title_color, pad=7)


def plot_sankey_each_condition(
    df: pd.DataFrame, save_dir: str,
    source_colors: Dict[str, str], target: str,
) -> None:
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    for cond in CONDITIONS:
        cond_data = prepare_sankey_condition_data(df, cond)
        fig, ax   = plt.subplots(figsize=(12.8, 10.8))
        draw_source_to_receptor_sankey(ax, cond_data, source_colors, _cond_color(cond), target, show_source_labels=True)
        fig.suptitle(
            f"{target}: senders → ranked receptors [{mode_tag}, {_signal_mode_tag()}]\n"
            "Band width ∝ summed communication strength",
            fontsize=12, fontweight="bold", y=1.01,
        )
        fig.savefig(os.path.join(save_dir, f"04_source_to_receptor_sankey_{cond}{_FLOW_SUFFIX}.pdf"),
                    bbox_inches="tight", dpi=150)
        plt.close(fig)


def plot_sankey_all_conditions(
    df: pd.DataFrame, save_dir: str,
    source_colors: Dict[str, str], target: str,
) -> None:
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    fig, axes = plt.subplots(1, len(CONDITIONS), figsize=(6.5 * len(CONDITIONS), 10.8))
    if len(CONDITIONS) == 1:
        axes = [axes]
    for ax, cond in zip(axes, CONDITIONS):
        cond_data = prepare_sankey_condition_data(df, cond)
        draw_source_to_receptor_sankey(ax, cond_data, source_colors, _cond_color(cond), target,
                                       show_source_labels=(cond == CONDITIONS[0]))
    fig.suptitle(
        f"{target}: senders → ranked receptors across conditions "
        f"[{mode_tag}, {_signal_mode_tag()}]\n"
        "Node/band widths based on summed communication strength",
        fontsize=12, fontweight="bold", y=1.01,
    )
    fig.savefig(os.path.join(save_dir, f"05_source_to_receptor_sankey_all_conditions{_FLOW_SUFFIX}.pdf"),
                bbox_inches="tight", dpi=150)
    plt.close(fig)


# ══════════════════════════════════════════════════════════════════════════════
#  DELTA LOLLIPOPS
# ══════════════════════════════════════════════════════════════════════════════

def _compact_delta_xlim(values: np.ndarray, pad_frac: float = DELTA_XPAD_FRAC) -> Tuple[float, float]:
    vals = np.asarray(values, dtype=float); vals = vals[np.isfinite(vals)]
    if vals.size == 0: return (-1.0, 1.0)
    vmin, vmax = min(vals.min(), 0.0), max(vals.max(), 0.0)
    span = max(vmax - vmin, max(abs(vmin), abs(vmax), 1.0))
    pad  = span * pad_frac
    return (vmin - pad, vmax + pad)


def _compute_condition_delta(summary_df: pd.DataFrame, item_col: str,
                              value_col: str = "total_flow", ref: str = None) -> pd.DataFrame:
    ref = REFERENCE if ref is None else ref
    pivot = summary_df.pivot(index=item_col, columns="condition", values=value_col).fillna(0.0)
    for c in CONDITIONS:
        if c not in pivot.columns: pivot[c] = 0.0
    disease = [c for c in CONDITIONS if c != ref]
    delta   = pd.DataFrame({c: pivot[c] - pivot[ref] for c in disease}, index=pivot.index)
    delta["max_abs_delta"] = delta[disease].abs().max(axis=1)
    return delta.sort_values("max_abs_delta", ascending=False)


def _plot_delta_single(delta_df: pd.DataFrame, compare: str, item_type: str,
                        target: str, save_path: str, top_n: int, ref: str = None) -> None:
    ref = REFERENCE if ref is None else ref
    if compare not in delta_df.columns: return
    plot_df = (delta_df[[compare, "max_abs_delta"]].sort_values("max_abs_delta", ascending=False)
               .head(top_n).drop(columns="max_abs_delta").sort_values(compare, ascending=True))
    if plot_df.empty: return
    labels, vals, y = plot_df.index.tolist(), plot_df[compare].values, np.arange(len(plot_df))
    fig_h = max(DELTA_MIN_FIG_HEIGHT, DELTA_PANEL_HEIGHT_PER_ITEM * len(labels))
    fig, ax = plt.subplots(figsize=(10.5, fig_h))
    x_min, x_max = _compact_delta_xlim(vals)
    max_abs = max(np.nanmax(np.abs(vals)), 1e-9); text_dx = max_abs * DELTA_TEXT_OFFSET_FRAC
    color = COND_COLORS.get(compare, "#333333")
    ax.axvline(0, color="#8f8f8f", linewidth=1.2, zorder=1)
    for yi, v in zip(y, vals):
        ax.hlines(yi, 0, v, color=color, linewidth=DELTA_LINEWIDTH, zorder=2)
        ax.scatter(v, yi, s=DELTA_POINT_SIZE, color=color, zorder=3)
        if abs(v) >= max_abs * DELTA_ANNOTATE_FRAC:
            ax.text(v + (text_dx if v >= 0 else -text_dx), yi, f"{v:.2f}",
                    va="center", ha="left" if v >= 0 else "right",
                    fontsize=DELTA_VALUE_FONTSIZE, color=color)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=DELTA_LABEL_FONTSIZE)
    ax.invert_yaxis(); ax.set_xlim(x_min, x_max)
    mode_tag = "q-weighted flow" if USE_Q_WEIGHTED_FLOW else "total flow"
    ax.set_xlabel(f"Δ {mode_tag} vs {ref}", fontsize=DELTA_TICK_FONTSIZE)
    ax.set_title(
        f"{target} {item_type} changes: {compare} vs {ref} [{_signal_mode_tag()}]",
        fontsize=DELTA_TITLE_FONTSIZE, pad=14, fontweight="bold",
    )
    ax.scatter([], [], s=DELTA_POINT_SIZE, color=color, label=f"{compare} - {ref}")
    ax.legend(frameon=False, loc="lower right", fontsize=12)
    for sp in ["top", "right", "left"]: ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color("#cccccc")
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", labelsize=12)
    ax.grid(axis="x", color="#ededed", linewidth=0.8); ax.set_axisbelow(True)
    plt.tight_layout(); fig.savefig(save_path, bbox_inches="tight", dpi=180); plt.close(fig)


def _plot_delta_all(delta_df: pd.DataFrame, item_type: str, target: str,
                     save_path: str, top_n: int, ref: str = None) -> None:
    ref = REFERENCE if ref is None else ref
    disease   = [c for c in CONDITIONS if c != ref]
    keep_cols = [c for c in disease if c in delta_df.columns]
    if not keep_cols: return
    plot_df = (delta_df[keep_cols + ["max_abs_delta"]].sort_values("max_abs_delta", ascending=False)
               .head(top_n).drop(columns="max_abs_delta"))
    plot_df = plot_df.loc[plot_df.abs().mean(axis=1).sort_values(ascending=False).index]
    labels, y = plot_df.index.tolist(), np.arange(len(plot_df))
    fig_h = max(DELTA_MIN_FIG_HEIGHT, DELTA_PANEL_HEIGHT_PER_ITEM * len(labels))
    fig, ax = plt.subplots(figsize=(8, fig_h))
    all_vals = plot_df.to_numpy().ravel()
    x_min, x_max = _compact_delta_xlim(all_vals)
    max_abs = max(np.nanmax(np.abs(all_vals)), 1e-9); text_dx = max_abs * DELTA_TEXT_OFFSET_FRAC
    ax.axvline(0, color="#8f8f8f", linewidth=1.2, zorder=1)
    offsets = np.linspace(-0.24, 0.24, len(keep_cols))
    for off, cond in zip(offsets, keep_cols):
        vals  = plot_df[cond].values; color = COND_COLORS.get(cond, "#333333")
        for yi, v in zip(y, vals):
            ax.hlines(yi + off, 0, v, color=color, linewidth=DELTA_LINEWIDTH, zorder=2)
            ax.scatter(v, yi + off, s=DELTA_POINT_SIZE, color=color, zorder=3)
            if abs(v) >= max_abs * DELTA_ANNOTATE_FRAC:
                ax.text(v + (text_dx if v >= 0 else -text_dx), yi + off, f"{v:.2f}",
                        va="center", ha="left" if v >= 0 else "right",
                        fontsize=DELTA_VALUE_FONTSIZE, color=color)
        ax.scatter([], [], s=DELTA_POINT_SIZE, color=color, label=f"{cond} - {ref}")
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=DELTA_LABEL_FONTSIZE)
    ax.invert_yaxis(); ax.set_xlim(x_min, x_max)
    mode_tag = "q-weighted flow" if USE_Q_WEIGHTED_FLOW else "total flow"
    ax.set_xlabel(f"Δ {mode_tag} vs {ref}", fontsize=DELTA_TICK_FONTSIZE)
    ax.set_title(
        f"{target} {item_type} changes vs {ref} [{_signal_mode_tag()}]",
        fontsize=DELTA_TITLE_FONTSIZE, pad=14, fontweight="bold",
    )
    ax.legend(frameon=False, loc="lower right", fontsize=12)
    for sp in ["top", "right", "left"]: ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color("#cccccc")
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", labelsize=12)
    ax.grid(axis="x", color="#ededed", linewidth=0.8); ax.set_axisbelow(True)
    plt.tight_layout(); fig.savefig(save_path, bbox_inches="tight", dpi=180); plt.close(fig)


def plot_delta_lollipops(source_summary: pd.DataFrame, receptor_summary: pd.DataFrame,
                          save_dir: str, target: str, ref_condition: str = None) -> None:
    ref_condition = REFERENCE if ref_condition is None else ref_condition
    sd = _compute_condition_delta(source_summary,   item_col="source",   ref=ref_condition)
    rd = _compute_condition_delta(receptor_summary, item_col="receptor", ref=ref_condition)
    for cond in [c for c in CONDITIONS if c != ref_condition]:
        _plot_delta_single(sd, cond, "sender",   target,
                           os.path.join(save_dir, f"06_sender_delta_{cond}_vs_{ref_condition}{_FLOW_SUFFIX}.pdf"),
                           TOP_N_DELTA_SENDERS, ref_condition)
        _plot_delta_single(rd, cond, "receptor", target,
                           os.path.join(save_dir, f"07_receptor_delta_{cond}_vs_{ref_condition}{_FLOW_SUFFIX}.pdf"),
                           TOP_N_DELTA_RECEPTORS, ref_condition)
    _plot_delta_all(sd, "sender",   target,
                    os.path.join(save_dir, f"08_sender_delta_all_vs_{ref_condition}{_FLOW_SUFFIX}.pdf"),
                    TOP_N_DELTA_SENDERS, ref_condition)
    _plot_delta_all(rd, "receptor", target,
                    os.path.join(save_dir, f"09_receptor_delta_all_vs_{ref_condition}{_FLOW_SUFFIX}.pdf"),
                    TOP_N_DELTA_RECEPTORS, ref_condition)


# ══════════════════════════════════════════════════════════════════════════════
#  INBOUND SENDER NETWORK  (senders → fixed target node)
# ══════════════════════════════════════════════════════════════════════════════

def plot_sender_network_per_condition(df: pd.DataFrame, save_dir: str, target: str) -> None:
    for cond in CONDITIONS:
        sub = df[df["condition"] == cond].copy()
        if sub.empty: continue

        sr = sub.groupby("source", observed=True)["flow_value"].sum().reset_index(name="total_flow")
        ct = sr["total_flow"].sum()
        if ct <= 0: continue
        sr["pct"] = sr["total_flow"] / ct * 100.0
        sr = sr.sort_values("pct", ascending=False).reset_index(drop=True)
        sr["rank"] = sr.index + 1
        sr = sr[sr["pct"] >= 0.1].reset_index(drop=True)
        if sr.empty: continue

        max_pct   = sr["pct"].max()

        # In paracrine mode there is no autocrine row by construction. The
        # auto_row block below is harmless (auto_row is empty) but we keep it
        # gated on EXCLUDE_AUTOCRINE for explicit clarity.
        auto_row  = (sr[sr["source"] == target].copy()
                     if not EXCLUDE_AUTOCRINE else sr.iloc[0:0])
        para_rows = sr[sr["source"] != target].head(_SND_TOP_N).reset_index(drop=True)
        props     = CELL_PROPORTIONS.get(cond, {})
        n_rows    = len(para_rows)

        fig_h = max(_SND_FIG_H_BASE, n_rows * _SND_ROW_H + 2.5)
        fig, ax = plt.subplots(figsize=(_SND_FIG_W, fig_h))
        ax.set_aspect("equal"); ax.axis("off"); fig.patch.set_facecolor("white")

        total_h = (n_rows - 1) * _SND_ROW_H
        y_top   = total_h / 2
        x_tgt, y_tgt = 0.98, 0.0
        tgt_r   = _snd_tgt_r(target, props)
        tgt_col = get_cell_color(target)

        title_text = _cond_label(cond).replace("\n", " ")
        if EXCLUDE_AUTOCRINE:
            title_text = title_text + "  (paracrine only)"
        ax.text(0.50, y_top + 0.42, title_text,
                ha="center", va="center", fontsize=_SND_FONTSIZE_TITLE, fontweight="bold", color="white",
                bbox=dict(boxstyle="round,pad=0.35", facecolor=_cond_color(cond), edgecolor="none"), zorder=10)
        ax.text(0.50, y_top + 0.22, f"{len(sr)} cell types · {len(sub)} LR edges",
                ha="center", va="center", fontsize=_SND_FONTSIZE_SUBTITLE, color="#888888", zorder=10)

        ax.add_patch(plt.Circle((x_tgt, y_tgt), tgt_r + 0.025,
                                fill=False, linestyle="--", edgecolor=tgt_col, linewidth=1.4, alpha=0.45, zorder=6))
        ax.add_patch(plt.Circle((x_tgt, y_tgt), tgt_r, color=tgt_col, zorder=7))
        ax.text(x_tgt, y_tgt, f"{target.replace('_', ' ')}\n{props.get(target, _SND_FALLBACK_PROP):.1f}%",
                ha="center", va="center", fontsize=_SND_FONTSIZE_TGT, fontweight="bold", color="white", zorder=8)

        # autocrine self-loop annotation — never drawn in paracrine mode
        if not EXCLUDE_AUTOCRINE and not auto_row.empty:
            auto_pct, auto_rank = float(auto_row["pct"].values[0]), int(auto_row["rank"].values[0])
            theta  = np.linspace(np.radians(30), np.radians(150), 60)
            loop_r = tgt_r * 0.75
            lx = x_tgt + loop_r * np.cos(theta)
            ly = y_tgt + tgt_r * 0.6 + loop_r * np.sin(theta) * 0.55
            ax.plot(lx, ly, color=tgt_col, lw=2.5, alpha=0.9, zorder=5)
            ax.annotate("", xy=(lx[-1], ly[-1]), xytext=(lx[-2], ly[-2]),
                        arrowprops=dict(arrowstyle="-|>", color=tgt_col, lw=1.5, mutation_scale=10), zorder=6)
            ax.text(x_tgt + tgt_r + 0.04, y_tgt + tgt_r + 0.04,
                    f"#{auto_rank}  {auto_pct:.1f}%\n(autocrine)",
                    ha="left", va="bottom", fontsize=_SND_FONTSIZE_RANK, fontweight="bold",
                    color=tgt_col, zorder=9,
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])

        X_NAME, X_RANK, X_DOT = 0.16, 0.22, 0.37
        for i, row in para_rows.iterrows():
            src   = row["source"]; pct = float(row["pct"]); rank = int(row["rank"])
            color = get_cell_color(src)
            dot_r = _snd_dot_r(src, props)
            sy    = y_top - i * _SND_ROW_H
            ax.text(X_NAME, sy, src.replace("_", " "), ha="right", va="center",
                    fontsize=_SND_FONTSIZE_NAME, color="#333333", zorder=6)
            ax.text(X_RANK, sy, f"#{rank}", ha="left", va="center",
                    fontsize=_SND_FONTSIZE_RANK, color="#aaaaaa", zorder=6)
            ax.add_patch(plt.Circle((X_DOT, sy), dot_r, color=color, zorder=5))
            ax.text(X_DOT + dot_r + 0.012, sy, f"{pct:.1f}%",
                    ha="left", va="center", fontsize=_SND_FONTSIZE_PCT, fontweight="bold",
                    color=color, zorder=7,
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
            _draw_tapered_arrow(ax, X_DOT + dot_r + 0.010, sy,
                                x_tgt - tgt_r - 0.005, y_tgt + (sy - y_tgt) * 0.06,
                                _snd_arrow_hw(pct, max_pct), color, alpha=0.80, zorder=3)

        ax.set_xlim(-0.02, x_tgt + tgt_r + 0.42)
        ax.set_ylim(-y_top - 0.45, y_top + 0.65)
        plt.tight_layout(pad=0.3)
        out_path = os.path.join(save_dir, f"10_sender_network_{cond}{_FLOW_SUFFIX}.pdf")
        fig.savefig(out_path, bbox_inches="tight", dpi=200, facecolor="white")
        plt.close(fig)
        print(f"  Saved: {out_path}")


# ══════════════════════════════════════════════════════════════════════════════
#  OUTBOUND RECEIVER NETWORK  (fixed sender node → receivers)
# ══════════════════════════════════════════════════════════════════════════════

def plot_receiver_network_per_condition(df: pd.DataFrame, save_dir: str, sender: str) -> None:
    for cond in CONDITIONS:
        sub = df[df["condition"] == cond].copy()
        if sub.empty: continue

        tr = sub.groupby("target", observed=True)["flow_value"].sum().reset_index(name="total_flow")
        ct = tr["total_flow"].sum()
        if ct <= 0: continue
        tr["pct"] = tr["total_flow"] / ct * 100.0
        tr = tr.sort_values("pct", ascending=False).reset_index(drop=True)
        tr["rank"] = tr.index + 1
        tr = tr[tr["pct"] >= 0.1].reset_index(drop=True)
        if tr.empty: continue

        max_pct     = tr["pct"].max()
        auto_row    = (tr[tr["target"] == sender].copy()
                       if not EXCLUDE_AUTOCRINE else tr.iloc[0:0])
        para_rows   = tr[tr["target"] != sender].head(TOP_N_RECEIVERS_NETWORK).reset_index(drop=True)
        props       = CELL_PROPORTIONS.get(cond, {})
        n_rows      = len(para_rows)
        snd_col     = get_cell_color(sender)

        fig_h = max(_SND_FIG_H_BASE, n_rows * _SND_ROW_H + 2.5)
        fig, ax = plt.subplots(figsize=(_SND_FIG_W, fig_h))
        ax.set_aspect("equal"); ax.axis("off"); fig.patch.set_facecolor("white")

        total_h = (n_rows - 1) * _SND_ROW_H
        y_top   = total_h / 2
        x_snd, y_snd = 0.10, 0.0
        snd_r   = _snd_tgt_r(sender, props)

        X_DOT  = 0.72
        X_RANK = X_DOT + 0.07
        X_NAME = X_RANK + 0.28

        title_text = _cond_label(cond).replace("\n", " ")
        if EXCLUDE_AUTOCRINE:
            title_text = title_text + "  (paracrine only)"
        ax.text(0.50, y_top + 0.42, title_text,
                ha="center", va="center", fontsize=_SND_FONTSIZE_TITLE, fontweight="bold", color="white",
                bbox=dict(boxstyle="round,pad=0.35", facecolor=_cond_color(cond), edgecolor="none"), zorder=10)
        ax.text(0.50, y_top + 0.22, f"{len(tr)} cell types · {len(sub)} LR edges",
                ha="center", va="center", fontsize=_SND_FONTSIZE_SUBTITLE, color="#888888", zorder=10)

        ax.add_patch(plt.Circle((x_snd, y_snd), snd_r + 0.025,
                                fill=False, linestyle="--", edgecolor=snd_col, linewidth=1.4, alpha=0.45, zorder=6))
        ax.add_patch(plt.Circle((x_snd, y_snd), snd_r, color=snd_col, zorder=7))
        ax.text(x_snd, y_snd, f"{sender.replace('_', ' ')}\n{props.get(sender, _SND_FALLBACK_PROP):.1f}%",
                ha="center", va="center", fontsize=_SND_FONTSIZE_TGT, fontweight="bold", color="white", zorder=8)

        # autocrine self-loop annotation — never drawn in paracrine mode
        if not EXCLUDE_AUTOCRINE and not auto_row.empty:
            auto_pct, auto_rank = float(auto_row["pct"].values[0]), int(auto_row["rank"].values[0])
            theta  = np.linspace(np.radians(30), np.radians(150), 60)
            loop_r = snd_r * 0.75
            lx = x_snd + loop_r * np.cos(theta)
            ly = y_snd + snd_r * 0.6 + loop_r * np.sin(theta) * 0.55
            ax.plot(lx, ly, color=snd_col, lw=2.5, alpha=0.9, zorder=5)
            ax.annotate("", xy=(lx[-1], ly[-1]), xytext=(lx[-2], ly[-2]),
                        arrowprops=dict(arrowstyle="-|>", color=snd_col, lw=1.5, mutation_scale=10), zorder=6)
            ax.text(x_snd - snd_r - 0.04, y_snd + snd_r + 0.04,
                    f"#{auto_rank}  {auto_pct:.1f}%\n(autocrine)",
                    ha="right", va="bottom", fontsize=_SND_FONTSIZE_RANK, fontweight="bold",
                    color=snd_col, zorder=9,
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])

        for i, row in para_rows.iterrows():
            tgt   = row["target"]; pct = float(row["pct"]); rank = int(row["rank"])
            color = get_cell_color(tgt)
            dot_r = _snd_dot_r(tgt, props)
            ry    = y_top - i * _SND_ROW_H
            _draw_tapered_arrow(ax, x_snd + snd_r + 0.005, y_snd,
                                X_DOT - dot_r - 0.005, ry,
                                _snd_arrow_hw(pct, max_pct), snd_col, alpha=0.75, zorder=3)
            ax.add_patch(plt.Circle((X_DOT, ry), dot_r, color=color, zorder=5))
            ax.text(X_DOT - dot_r - 0.015, ry, f"{pct:.1f}%",
                    ha="right", va="center", fontsize=_SND_FONTSIZE_PCT, fontweight="bold",
                    color=color, zorder=7,
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
            ax.text(X_RANK, ry, f"#{rank}", ha="left", va="center",
                    fontsize=_SND_FONTSIZE_RANK, color="#aaaaaa", zorder=6)
            ax.text(X_NAME, ry, tgt.replace("_", " "), ha="left", va="center",
                    fontsize=_SND_FONTSIZE_NAME, color="#333333", zorder=6)

        ax.set_xlim(x_snd - snd_r - 0.42, X_NAME + 0.55)
        ax.set_ylim(-y_top - 0.45, y_top + 0.65)
        plt.tight_layout(pad=0.3)
        out_path = os.path.join(save_dir, f"11_receiver_network_{cond}{_FLOW_SUFFIX}.pdf")
        fig.savefig(out_path, bbox_inches="tight", dpi=200, facecolor="white")
        plt.close(fig)
        print(f"  Saved: {out_path}")


# ══════════════════════════════════════════════════════════════════════════════
#  OUTBOUND SANKEY  (fixed sender → receiver cell types → top receptors)
# ══════════════════════════════════════════════════════════════════════════════

def _prepare_outgoing_sankey_data(df: pd.DataFrame, condition: str, sender: str) -> dict:
    sub   = df[df["condition"] == condition].copy()
    empty = dict(condition=condition, total_flow=0.0, tr=pd.DataFrame(),
                 target_totals=pd.Series(dtype=float), target_order=[],
                 target_ranks={}, target_top_receptors={}, band_ligand_labels={})
    if sub.empty:
        return empty

    tr = (sub.groupby(["target", "receptor"], observed=True)["flow_value"]
          .sum().reset_index(name="total_flow"))
    tgt_full  = tr.groupby("target", observed=True)["total_flow"].sum().sort_values(ascending=False)
    top_tgts  = tgt_full.head(TOP_N_RECEIVERS_SANKEY).index.tolist()

    tr["target_plot"] = np.where(tr["target"].isin(top_tgts), tr["target"], "Other_receivers")
    tr_plot = (tr.groupby(["target_plot", "receptor"], observed=True)["total_flow"]
               .sum().reset_index().rename(columns={"target_plot": "target"}))

    target_totals = tr_plot.groupby("target", observed=True)["total_flow"].sum().sort_values(ascending=False)
    target_order  = [t for t in target_totals.index if t != "Other_receivers"]
    if "Other_receivers" in target_totals.index:
        target_order.append("Other_receivers")
    target_ranks = {t: i + 1 for i, t in enumerate(target_order) if t != "Other_receivers"}

    # top receptors per receiver (subtitle inside receiver bar)
    rec_per_tgt = (
        tr_plot[tr_plot["target"] != "Other_receivers"]
        .groupby(["target", "receptor"], observed=True)["total_flow"]
        .sum().reset_index().sort_values(["target", "total_flow"], ascending=[True, False])
    )
    target_top_receptors: Dict[str, str] = {}
    for tgt, g in rec_per_tgt.groupby("target", observed=True):
        target_top_receptors[tgt] = collapse_top_names(g["receptor"].tolist(), top_n=TOP_LIGANDS_PER_RECEPTOR_LABEL)

    # top ligands per sender→receiver band
    lig_agg = (sub.groupby(["target", "ligand"], observed=True)["flow_value"]
               .sum().reset_index(name="ligand_flow")
               .sort_values(["target", "ligand_flow"], ascending=[True, False]))
    band_ligand_labels: Dict[str, str] = {}
    for tgt, g in lig_agg.groupby("target", observed=True):
        if tgt in top_tgts:
            band_ligand_labels[tgt] = collapse_top_names(g["ligand"].tolist(), top_n=TOP_LIGANDS_PER_SR_LABEL)

    return dict(condition=condition, total_flow=float(target_totals.sum()),
                tr=tr_plot, target_totals=target_totals, target_order=target_order,
                target_ranks=target_ranks, target_top_receptors=target_top_receptors,
                band_ligand_labels=band_ligand_labels)


def _draw_outgoing_sankey(
    ax: plt.Axes,
    cond_data: dict,
    sender: str,
    title_color: str,
    show_sender_label: bool = True,
) -> None:
    if cond_data["total_flow"] <= 0 or cond_data["tr"].empty:
        ax.axis("off"); return

    tr                   = cond_data["tr"].copy()
    target_totals        = cond_data["target_totals"]
    target_order         = cond_data["target_order"]
    target_ranks         = cond_data["target_ranks"]
    target_top_receptors = cond_data["target_top_receptors"]
    band_ligand_labels   = cond_data["band_ligand_labels"]
    total_flow           = cond_data["total_flow"]

    # ── same geometry as inbound, tight gap ───────────────────────────────
    xL, left_w  = 1.15, 0.42
    xR, right_w = 4.30, 1.45
    fX1 = xL + left_w + 0.04
    fX2 = xR - 0.04
    ligand_label_x = fX1 + 0.38

    label_x   = xL - 0.12
    leader_x0 = xL - 0.08
    leader_x1 = xL - 0.015

    rec_pos = _layout_nodes(target_order, target_totals, gap=0.012)

    # ── sender bar (full height, canonical colour) ─────────────────────
    sender_hex = get_cell_color(sender)
    ax.add_patch(Rectangle((xL, 0.0), left_w, 1.0, facecolor=sender_hex, edgecolor="none", zorder=3))
    snd_prop = CELL_PROPORTIONS.get(cond_data["condition"], {}).get(sender, _SND_FALLBACK_PROP)

    if show_sender_label:
        ax.plot([leader_x0, leader_x1], [0.5, 0.5],
                color=(0.25, 0.25, 0.25, 0.55), linewidth=0.7, zorder=4)
        ax.text(label_x, 0.5, f"{sender.replace('_', ' ')} ({snd_prop:.1f}%)",
                ha="right", va="center", fontsize=10.4, color="#333333",
                clip_on=False, zorder=6,
                path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])

    # ── bezier bands coloured by RECEIVER cell type + ligand labels ────
    snd_offset = 0.0
    for tgt in target_order:
        rp   = rec_pos[tgt]
        flow = float(target_totals.get(tgt, 0.0))
        if flow <= 0: continue
        frac_snd = flow / total_flow

        ly_top = 1.0 - snd_offset
        ly_bot = ly_top - frac_snd
        ry_top = rp["y_top"]
        ry_bot = rp["y_bot"]
        snd_offset += frac_snd

        rgb        = mcolors.to_rgb(get_cell_color(tgt) if tgt != "Other_receivers" else "#888888")
        _bezier_band(ax, fX1, fX2, ly_bot, ly_top, ry_bot, ry_top, (*rgb, 0.72), zorder=2)

        lig_lbl   = band_ligand_labels.get(tgt, "")
        avg_h     = ((ly_top - ly_bot) + (ry_top - ry_bot)) / 2
        pct_total = 100.0 * flow / total_flow if total_flow > 0 else 0.0
        if (lig_lbl and tgt != "Other_receivers"
                and pct_total >= MIN_BAND_PCT_FOR_LABEL and avg_h >= MIN_BAND_H_FOR_LABEL):
            ax.text(ligand_label_x, (ly_top + ly_bot) / 2, lig_lbl,
                    ha="left", va="center", fontsize=7.5, color="#222222",
                    zorder=5, clip_on=False,
                    path_effects=[pe.withStroke(linewidth=2.6, foreground="white")])

    # ── receiver bars, coloured by cell type, labels INSIDE ───────────
    for tgt in target_order:
        rp    = rec_pos[tgt]
        rank  = target_ranks.get(tgt, None)
        color = get_cell_color(tgt) if tgt != "Other_receivers" else "#4A4A4A"

        ax.add_patch(Rectangle((xR, rp["y_bot"]), right_w, rp["h"],
                                facecolor=color, edgecolor="none", zorder=3))
        lbl = "Other receivers" if tgt == "Other_receivers" else (f"{rank}. {tgt}" if rank else tgt)
        fs  = _bar_fontsize(rp["h"])
        ax.text(xR + 0.06, rp["y_ctr"] + (0.018 if rp["h"] >= 0.070 else 0.0),
                lbl, ha="left", va="center", fontsize=fs,
                color="white", fontweight="bold", clip_on=False, zorder=4)
        if tgt != "Other_receivers" and rp["h"] >= MIN_RECEPTOR_H_FOR_LIGANDS:
            rec_txt = target_top_receptors.get(tgt, "")
            if rec_txt:
                ax.text(xR + 0.06, rp["y_ctr"] - 0.022, rec_txt,
                        ha="left", va="center", fontsize=max(fs - 2.5, 5.5),
                        color=(1, 1, 1, 0.85), clip_on=False, zorder=4)

    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    ax.text(xL + left_w / 2, 1.055, "Sender", ha="center", va="bottom", fontsize=12, color="#666666")
    ax.text(xR + right_w / 2, 1.055,
            f"Ranked receivers [{mode_tag}, {_signal_mode_tag()}]",
            ha="center", va="bottom", fontsize=11, color="#666666")
    ax.set_xlim(-0.80, 11.25); ax.set_ylim(-0.02, 1.10)
    ax.axis("off")
    ax.set_title(_cond_label(cond_data["condition"]).replace("\n", " "),
                 fontsize=11.5, fontweight="bold", color=title_color, pad=7)


def plot_outgoing_sankey_each_condition(df: pd.DataFrame, save_dir: str, sender: str) -> None:
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    for cond in CONDITIONS:
        sub       = df[df["condition"] == cond].copy()
        cond_data = _prepare_outgoing_sankey_data(sub, cond, sender)
        fig, ax   = plt.subplots(figsize=(12.8, 10.8))
        _draw_outgoing_sankey(ax, cond_data, sender, _cond_color(cond), show_sender_label=True)
        fig.suptitle(
            f"{sender}: outgoing signal → ranked receivers "
            f"[{mode_tag}, {_signal_mode_tag()}]\n"
            "Band width ∝ summed communication strength",
            fontsize=12, fontweight="bold", y=1.01,
        )
        out_path = os.path.join(save_dir, f"12_outgoing_sankey_{cond}{_FLOW_SUFFIX}.pdf")
        fig.savefig(out_path, bbox_inches="tight", dpi=150)
        plt.close(fig)
        print(f"  Saved: {out_path}")


def plot_outgoing_sankey_all_conditions(df: pd.DataFrame, save_dir: str, sender: str) -> None:
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    fig, axes = plt.subplots(1, len(CONDITIONS), figsize=(6.5 * len(CONDITIONS), 10.8))
    if len(CONDITIONS) == 1:
        axes = [axes]
    for ax, cond in zip(axes, CONDITIONS):
        sub       = df[df["condition"] == cond].copy()
        cond_data = _prepare_outgoing_sankey_data(sub, cond, sender)
        _draw_outgoing_sankey(ax, cond_data, sender, _cond_color(cond),
                              show_sender_label=(cond == CONDITIONS[0]))
    fig.suptitle(
        f"{sender}: outgoing signal → ranked receivers across conditions "
        f"[{mode_tag}, {_signal_mode_tag()}]\n"
        "Node/band widths based on summed communication strength",
        fontsize=12, fontweight="bold", y=1.01,
    )
    out_path = os.path.join(save_dir, f"13_outgoing_sankey_all_conditions{_FLOW_SUFFIX}.pdf")
    fig.savefig(out_path, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ══════════════════════════════════════════════════════════════════════════════
#  WRAPPERS
# ══════════════════════════════════════════════════════════════════════════════

def run_one_target(df_all: pd.DataFrame, target: str, figures_base: str) -> None:
    df = df_all[df_all["target"] == target].copy()
    if df.empty or float(df["flow_value"].sum()) <= MIN_TOTAL_FLOW_TARGET:
        return

    # Defensive: enforce paracrine here too in case df_all is fed in unfiltered.
    if EXCLUDE_AUTOCRINE:
        df = df[df["source"] != df["target"]].copy()
        if df.empty:
            print(f"  [SKIP] target={target}: only autocrine edges, nothing left after paracrine filter")
            return

    outdir = os.path.join(figures_base, safe_name(target))
    os.makedirs(outdir, exist_ok=True)

    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    print(f"\n{'-' * 80}")
    print(f"Target: {target}  [{mode_tag}, {_signal_mode_tag()}]  "
          f"rows: {len(df):,}  flow: {df['flow_value'].sum():.4f}")
    print(f"Output: {outdir}")

    source_summary, receptor_summary, _ = save_summary_tables(df, outdir)
    source_colors = build_source_color_map(df)

    plot_sender_dotplot_per_condition(df, outdir, target)
    plot_sender_dotplot_pct_per_condition(df, outdir, target)
    plot_sender_network_per_condition(df, outdir, target)
    plot_source_strength_heatmap(source_summary, outdir, target)
    plot_receptor_activation_heatmap(receptor_summary, outdir, target)
    plot_receptor_ranking_bars(receptor_summary, outdir, target)
    plot_sankey_each_condition(df, outdir, source_colors, target)
    plot_sankey_all_conditions(df, outdir, source_colors, target)
    plot_delta_lollipops(source_summary, receptor_summary, outdir, target, ref_condition=REFERENCE)


def run_one_sender(
    df_all: pd.DataFrame,
    sender: str,
    figures_base: str,
    conditions: List[str] = CONDITIONS,
) -> None:
    df = df_all[df_all["source"] == sender].copy()

    # Defensive paracrine filter for the sender path as well.
    if EXCLUDE_AUTOCRINE:
        df = df[df["source"] != df["target"]].copy()

    if df.empty:
        print(f"  [SKIP] no outgoing paracrine edges for sender={sender}"
              if EXCLUDE_AUTOCRINE else f"  [SKIP] no outgoing edges for sender={sender}")
        return

    print(f"\n{'-' * 80}")
    print(f"Sender: {sender}  [{_signal_mode_tag()}]  "
          f"rows: {len(df):,}  flow: {df['flow_value'].sum():.4f}")

    # save alongside the inbound plots for this cell type
    outdir = os.path.join(figures_base, safe_name(sender))
    os.makedirs(outdir, exist_ok=True)
    print(f"Output: {outdir}")

    df["condition"] = pd.Categorical(df["condition"], categories=conditions, ordered=True)
    plot_receiver_network_per_condition(df, outdir, sender)
    plot_outgoing_sankey_each_condition(df, outdir, sender)
    plot_outgoing_sankey_all_conditions(df, outdir, sender)


# ══════════════════════════════════════════════════════════════════════════════
#  MAIN
# ══════════════════════════════════════════════════════════════════════════════

def main() -> None:
    mode_tag = "q-weighted (log_score × −log10(q))" if USE_Q_WEIGHTED_FLOW else "raw flow score"

    print(f"\n{'=' * 80}")
    print(f"  CCC network analysis | ALL TARGET & SENDER CELL TYPES")
    print(f"  Flow metric:    {mode_tag}")
    print(f"  Signal mode:    {_signal_mode_tag()}  (EXCLUDE_AUTOCRINE={EXCLUDE_AUTOCRINE})")
    print(f"  Modes:          {MODES}")
    print(f"  Output base:    {FIGURES_BASE}")
    print(f"{'=' * 80}\n")

    for mode in MODES:
        print(f"\n{'#' * 80}")
        print(f"Running mode: {mode}")
        print(f"{'#' * 80}\n")

        figures_base_mode = os.path.join(FIGURES_BASE, mode)
        os.makedirs(figures_base_mode, exist_ok=True)

        print("Loading data ...")
        df_all, flow_col = load_all_conditions_all_targets(CONDITIONS, mode=mode)

        print(
            f"\nRows: {len(df_all):,}"
            f"  |  flow column: {flow_col}"
            f"  |  total flow: {df_all['flow_value'].sum():.4f}"
            f"  |  signal: {_signal_mode_tag()}"
        )

        targets = (
            df_all.groupby("target", observed=True)["flow_value"]
            .sum()
            .sort_values(ascending=False)
            .index
            .tolist()
        )

        print(f"\n{len(targets)} target cell types: {targets}")

        for target in targets:
            try:
                run_one_target(df_all, target, figures_base_mode)
            except Exception as e:
                print(f"  [ERROR] mode={mode} target={target}: {e}")

        senders = (
            df_all.groupby("source", observed=True)["flow_value"]
            .sum()
            .sort_values(ascending=False)
            .index
            .tolist()
        )

        print(f"\n{len(senders)} sender cell types: {senders}")

        for sender in senders:
            try:
                run_one_sender(df_all, sender, figures_base_mode, conditions=CONDITIONS)
            except Exception as e:
                print(f"  [ERROR] mode={mode} sender={sender}: {e}")

        print(f"\nOutputs for {mode} saved under:\n  {figures_base_mode}\n")

    print(f"\nAll outputs saved under:\n  {FIGURES_BASE}\n")


# ══════════════════════════════════════════════════════════════════════════════
#  CLI (nf-cell2organoid)
# ══════════════════════════════════════════════════════════════════════════════

def _parse_kv(items, flag: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for item in items or []:
        if "=" not in item:
            raise SystemExit(f"{flag}: expected COND=VALUE, got '{item}'")
        k, v = item.split("=", 1)
        k, v = k.strip(), v.strip()
        if not k or not v:
            raise SystemExit(f"{flag}: expected COND=VALUE, got '{item}'")
        out[k] = v
    return out


def _read_cell_proportions(path: str) -> Dict[str, Dict[str, float]]:
    tab = pd.read_csv(path)
    missing = {"condition", "cell_type", "proportion"} - set(tab.columns)
    if missing:
        raise SystemExit(f"--cell-proportions: missing column(s) {sorted(missing)} in {path}")
    out: Dict[str, Dict[str, float]] = {}
    for row in tab.itertuples(index=False):
        out.setdefault(str(row.condition), {})[str(row.cell_type)] = float(row.proportion)
    return out


def _build_parser():
    import argparse
    p = argparse.ArgumentParser(
        description="Plot after-phuego CCC networks for all target and sender cell types.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--results-dir", default=RESULTS,
                   help="CCC results root; edges are read from "
                        "<results-dir>/<mode>/<cond-folder>/<ccc-subdir>/allLR/*_<mode>_*__edges.csv")
    p.add_argument("--figures-dir", default=FIGURES_BASE,
                   help="Output root; figures go to <figures-dir>/<mode>/<CELL_TYPE>/")
    p.add_argument("--modes", nargs="+", default=list(MODES),
                   help="Modes (sub-directories of --results-dir) to process")
    p.add_argument("--conditions", nargs="+", default=list(CONDITIONS),
                   help="Conditions to plot, in display order")
    p.add_argument("--reference", default=REFERENCE,
                   help="Condition used as the baseline for delta plots; must be in --conditions")
    p.add_argument("--ccc-subdir", default=CCC_SUBDIR,
                   help="Preferred CCI folder inside each condition folder (falls back to "
                        "CCI_highconf_permNorm_q_*__rankpct_*_after_phuego_net)")
    p.add_argument("--cond-folder", action="append", metavar="COND=FOLDER", default=None,
                   help="Condition -> results folder. Repeatable; if given, replaces the "
                        "whole built-in COND_TO_FOLDER map (None = use the built-in map)")
    p.add_argument("--cond-label", action="append", metavar="COND=LABEL", default=None,
                   help="Condition display label, merged over the built-in labels; "
                        "unknown conditions are labelled with their own name. Repeatable")
    p.add_argument("--cond-color", action="append", metavar="COND=#RRGGBB", default=None,
                   help="Condition colour, merged over the built-in colours; unknown "
                        "conditions get a tab10 colour by position in --conditions. Repeatable")
    p.add_argument("--cell-proportions", default=None, metavar="CSV",
                   help="CSV with columns condition,cell_type,proportion; proportion is the "
                        "PERCENTAGE (0-100) of cells of that type in the condition (e.g. 42.6 "
                        "means 42.6%%), used to size network nodes and printed as '%%' labels. "
                        "Replaces the built-in CELL_PROPORTIONS; missing entries fall back to "
                        "0.3%% (None = use the built-in heart proportions)")
    return p


def _configure_from_args(args) -> None:
    global RESULTS, FIGURES_BASE, REFERENCE, CCC_SUBDIR
    RESULTS = args.results_dir
    FIGURES_BASE = args.figures_dir
    REFERENCE = args.reference
    CCC_SUBDIR = args.ccc_subdir
    # mutate in place so def-time defaults (conditions=CONDITIONS) stay in sync
    MODES[:] = list(args.modes)
    CONDITIONS[:] = list(args.conditions)
    if REFERENCE not in CONDITIONS:
        raise SystemExit(f"--reference '{REFERENCE}' is not in --conditions {CONDITIONS}")
    if args.cond_folder:
        COND_TO_FOLDER.clear()
        COND_TO_FOLDER.update(_parse_kv(args.cond_folder, "--cond-folder"))
    COND_LABELS.update(_parse_kv(args.cond_label, "--cond-label"))
    colors = _parse_kv(args.cond_color, "--cond-color")
    for k, v in colors.items():
        if not mcolors.is_color_like(v):
            raise SystemExit(f"--cond-color: invalid colour '{v}' for '{k}'")
    COND_COLORS.update(colors)
    for c in CONDITIONS:  # fill fallbacks so every lookup is consistent
        COND_LABELS.setdefault(c, _cond_label(c))
        COND_COLORS.setdefault(c, _cond_color(c))
    if args.cell_proportions:
        CELL_PROPORTIONS.clear()
        CELL_PROPORTIONS.update(_read_cell_proportions(args.cell_proportions))
    os.makedirs(FIGURES_BASE, exist_ok=True)


def cli(argv=None) -> None:
    args = _build_parser().parse_args(argv)
    _configure_from_args(args)
    main()


if __name__ == "__main__":
    cli()
