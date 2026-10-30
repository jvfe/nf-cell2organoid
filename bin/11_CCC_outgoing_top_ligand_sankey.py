#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Modified for nf-cell2organoid (nf-core style pipeline task); analysis/plotting logic unchanged:
#   - matplotlib.use("Agg") before pyplot import (headless tasks).
#   - No filesystem side effects at import: os.makedirs(FIGURES_BASE) moved to
#     _configure_from_args(), run only under `if __name__ == "__main__":` via cli().
#   - argparse CLI (cli()) sets the existing module-level globals; defaults equal
#     the original hard-coded values: --results-dir (RESULTS), --figures-dir
#     (FIGURES_BASE), --modes (MODES), --conditions (CONDITIONS), --ccc-subdir
#     (CCC_SUBDIR, was the literal preferred CCI folder name in get_condition_lr_dir),
#     --cond-folder COND=FOLDER (replaces COND_TO_FOLDER), --cond-label COND=LABEL
#     and --cond-color COND=#RRGGBB (merged over COND_LABELS / COND_COLORS),
#     --cell-proportions CSV (replaces CELL_PROPORTIONS).
#   - COND_LABELS[c] / COND_COLORS[c] lookups replaced by _cond_label(c) /
#     _cond_color(c): unknown conditions fall back to their own name and to a
#     deterministic tab10 colour (by position in CONDITIONS) instead of KeyError.
#     This is the only behavioural change besides configuration.
#   (the same changes as in scripts 07 and 08)
#

"""
11_CCC_outgoing_top_ligand_sankey.py
====================================

Ligand-centric OUTGOING Sankey for cell-cell communication.

For a fixed SENDER cell type, per condition, this shows:

    TOP-N ligands the sender produces        →      ranked receiver cell types
    (left bars, ranked by outgoing flow)            (right bars, canonical colour)
                                                     + dominant receptors as subtitle
    bands  : ligand → receiver, width ∝ summed strength, coloured by RECEIVER,
             labelled with the receptor(s) that ligand engages on that receiver.

It answers: "for this cell type, what are the top ligands it sends out, which
cell types receive them, and through which receptors?"

This file is FULLY SELF-CONTAINED — it does not import the other pipeline
scripts. All paths / colours / flow logic / Sankey geometry are copied in so it
runs as-is from a Jupyter / VS Code kernel or from the command line.

INPUTS  (same edge files used by the network/outgoing-sankey script)
    RESULTS/<mode>/<COND_TO_FOLDER>/custom_layers_top20_receptors/allLR/*__edges.csv

OUTPUTS
    FIGURES_BASE/<mode>/<SENDER>/14_outgoing_ligand_sankey_<cond><suffix>.pdf
    FIGURES_BASE/<mode>/<SENDER>/15_outgoing_ligand_sankey_all_conditions<suffix>.pdf

HOW TO RUN IN A NOTEBOOK
    # one cell — everything for every sender:
    main()

    # or just one sender (fast):
    df_all, _ = load_all_conditions_all_targets(CONDITIONS, mode="global")
    run_one_sender(df_all, "Ventr_CM", os.path.join(FIGURES_BASE, "global"))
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
import matplotlib.colors as mcolors
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.path import Path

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
#  PATHS  (identical to the network/outgoing-sankey script)
# ══════════════════════════════════════════════════════════════════════════════

BASE = "/nfs/research/petsalaki/users/iguaracy/scRNA_seq_analysis/R/Cardiac_organoid/project"
RESULTS      = os.path.join(BASE, "results", "CCC_results_v3_3_lognorm")
FIGURES_BASE = os.path.join(BASE, "results", "figures", "custom_layers_top20_receptors_lognorm")
# nf-cell2organoid: os.makedirs(FIGURES_BASE) moved to _configure_from_args()
CCC_SUBDIR = "custom_layers_top20_receptors"  # nf-cell2organoid: --ccc-subdir


# ══════════════════════════════════════════════════════════════════════════════
#  STUDY DESIGN
# ══════════════════════════════════════════════════════════════════════════════

CONDITIONS = ["NH", "DCM", "HCM", "MI_fibrotic", "MI_ischaemic"]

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

MODES = ["global"]                    # global only
# MODES = ["within_ct"]               # within_ct only
# MODES = ["global", "within_ct"]     # both

COND_TO_FOLDER = {
    "NH":           "sn_Heart_NH_lognorm_CCC_no_spatial",
    "DCM":          "Heart_DCM_QC_filt_MT_RB_annotated_cells_lognorm_CCC_no_spatial",
    "HCM":          "Heart_HCM_QC_filt_MT_RB_annotated_cells_lognorm_CCC_no_spatial",
    "MI_fibrotic":  "heart_MI_fibrotic_heart_lognorm_CCC_no_spatial",
    "MI_ischaemic": "heart_MI_ischaemic_heart_lognorm_CCC_no_spatial",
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


# ══════════════════════════════════════════════════════════════════════════════
#  GLOBAL CELL-TYPE COLOUR PALETTE  (single source of truth)
# ══════════════════════════════════════════════════════════════════════════════

CELL_COLORS: Dict[str, str] = {
    # ── core: present in ALL datasets → colours kept unchanged ───────────
    "Ventr_CM":        "#2775C1",  # blue
    "Act_FB":          "#E8872A",  # orange
    "Macrophage":      "#83078C",  # orchid/purple (was green — clashed with Cap_EC)
    "Art_EC":          "#C03A3A",  # red
    "FB":              "#8B5CF6",  # violet
    "SMC":             "#333333",  # charcoal (was amber — clashed with Act_FB)
    "T_Cell":          "#06B6D4",  # cyan
    "NC":              "#84CC16",  # lime
    "PC":              "#64748B",  # slate
    "Cap_EC":          "#10B981",  # emerald
    # ── variable: present in only SOME datasets → recoloured for contrast ─
    "Monocyte":        "#8B4513",  # brown      (was violet — clashed with FB)
    "Adipocyte":       "#FFE119",  # yellow     (was violet — clashed with FB)
    "Mast_Cell":       "#FF1493",  # deep pink  (moved off Art_EC red)
    "NK":              "#800000",  # maroon
    "Endocardial_EC":  "#000075",  # navy       (was cyan — clashed with T_Cell)
    "Lymphatic_EC":    "#008080",  # teal
    "Ven_EC":          "#0B1FD9",  # royal blue (was turquoise — nearly identical to T_Cell cyan)
    "B_Cell":          "#000000",  # black      (was pink-red — clashed with Art_EC)
    "Epicardial_EC":   "#F032E6",  # magenta    (was olive green — clashed with NC/Cap/Macrophage)
    "Epicardial_Cell": "#F032E6",  # magenta    (same cell type as Epicardial_EC)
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


# ── cell-type proportions per condition (% of cells), for abundance weighting ─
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

# Weight ligand expression by cell-type abundance (expression × cell fraction)?
WEIGHT_BY_PROPORTION = True
# floor (%) used when a producing cell type is missing/0 in CELL_PROPORTIONS, so
# it contributes a tiny but non-zero amount instead of vanishing.
CELL_PROP_FALLBACK   = 0.05


# ══════════════════════════════════════════════════════════════════════════════
#  TUNING CONSTANTS
# ══════════════════════════════════════════════════════════════════════════════

# inherited from the network/outgoing-sankey script (keep in sync if you change them there)
TOP_N_RECEIVERS_SANKEY     = 12
USE_Q_WEIGHTED_FLOW        = False
Q_FLOOR                    = 1e-300
BASE_SCORE_COLS_FOR_QW     = ["score", "log_score", "total_score", "interaction_score"]
Q_COL_CANDIDATES           = ["q_perm_norm", "q_perm", "qvalue", "q_value", "fdr", "padj", "adj_p"]
_FLOW_SUFFIX               = "_qw" if USE_Q_WEIGHTED_FLOW else "_raw"
FLOW_SCORE_PRIORITY        = [
    "score", "total_score", "interaction_score",
    "inflow_post", "total_potential", "log_score",
]
MIN_BAND_PCT_FOR_LABEL     = 1.0
MIN_BAND_H_FOR_LABEL       = 0.010
MIN_RECEPTOR_H_FOR_LIGANDS = 0.060
MIN_SENDER_LABEL_GAP       = 0.018

# ligand-specific
TOP_N_LIGANDS                = 20   # top ligands the sender produces (left nodes)
TOP_RECEPTORS_PER_BAND_LABEL = 2    # receptors shown on each ligand→receiver band
TOP_RECEPTORS_PER_BAR_LABEL  = 2    # receptors shown as subtitle inside receiver bar
LIGAND_BAR_COLOR             = "#5B5B5B"   # neutral colour for the ligand bars (left)

# Which edge folder to read. We read the FULL 'allLR' table and filter to
# secreted interactions ourselves using the annotation column in the CCC table
# (see _secreted_mask). This is STRICTER than the pipeline's 'secretedLigand'
# folder, which keeps everything non-intracellular (incl. contact / ECM).
LR_SUBSET = "allLR"

# Secreted definition, in priority order, taken from the CCC input columns:
#   1) annotation_primary_category in SECRETED_CATEGORY   (strict; list of categories)
#   2) sat_pool == "secreted"                   (non-intracellular; broader)
#   3) is_intracellular == False                (non-intracellular; broader)
SECRETED_CATEGORY    = ["secreted_protein_signaling", "ecm_receptor"]
ANNOT_COL_CANDIDATES = ["annotation_primary_category", "annotation_category", "primary_category"]


# ══════════════════════════════════════════════════════════════════════════════
#  FILE DISCOVERY  (copied verbatim)
# ══════════════════════════════════════════════════════════════════════════════

def get_condition_lr_dir(condition: str, mode: str, subset: str = LR_SUBSET) -> str:
    """
    Return  .../custom_layers_top20_receptors/<subset>  where <subset> is
    'secretedLigand' (default) or 'allLR'. Falls back to 'allLR' (with a
    warning) if the requested subset folder is absent; in that case the
    is_intracellular filter in the loader still enforces secreted-only.
    """
    mode_dir = os.path.join(RESULTS, mode)
    if not os.path.isdir(mode_dir):
        raise FileNotFoundError(f"Mode directory not found: {mode_dir}")

    if condition not in COND_TO_FOLDER:
        raise KeyError(f"Condition '{condition}' not in COND_TO_FOLDER")

    condition_dir = os.path.join(mode_dir, COND_TO_FOLDER[condition])
    if not os.path.isdir(condition_dir):
        raise FileNotFoundError(f"Condition directory not found: {condition_dir}")

    exact_cci = os.path.join(condition_dir, CCC_SUBDIR)
    if os.path.isdir(exact_cci):
        cci_dir = exact_cci
    else:
        cci_candidates = sorted(glob.glob(
            os.path.join(condition_dir, "CCI_highconf_permNorm_q_*__rankpct_*_after_phuego_net")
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

    lr_dir = os.path.join(cci_dir, subset)
    if os.path.isdir(lr_dir):
        return lr_dir

    fallback = os.path.join(cci_dir, "allLR")
    if os.path.isdir(fallback):
        print(f"  [WARN] '{subset}' folder not found for {condition}/{mode}; using "
              f"'allLR' and relying on is_intracellular to enforce secreted-only:\n"
              f"         {fallback}")
        return fallback

    raise FileNotFoundError(f"Neither '{subset}' nor 'allLR' found under: {cci_dir}")


def discover_edge_files_for_condition(condition: str, mode: str) -> List[str]:
    lr_dir = get_condition_lr_dir(condition, mode, subset=LR_SUBSET)
    files = sorted(glob.glob(os.path.join(lr_dir, f"*_{mode}_*__edges.csv")))
    if not files:
        files = sorted(glob.glob(os.path.join(lr_dir, "*__edges.csv")))
    if not files:
        raise FileNotFoundError(f"No edge files found in: {lr_dir}")
    return files


# ══════════════════════════════════════════════════════════════════════════════
#  FLOW COMPUTATION  (copied verbatim)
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
        warnings.warn(f"[q-weighted] No q-value column. Falling back to '{base_col}'.", UserWarning)
        return base.clip(lower=0)
    q_vals = pd.to_numeric(df[q_col], errors="coerce")
    if q_vals.isna().all():
        warnings.warn(f"[q-weighted] '{q_col}' all NaN. Falling back to '{base_col}'.", UserWarning)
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


def _to_bool(x) -> bool:
    """Robust True/False conversion regardless of CSV-roundtripped dtype."""
    if isinstance(x, bool):
        return x
    if isinstance(x, (int, float)) and not isinstance(x, bool):
        return bool(x) if not pd.isna(x) else False
    return str(x).strip().lower() in ("true", "1", "yes", "t")


def _secreted_mask(df: pd.DataFrame):
    """
    Boolean mask selecting SECRETED ligand–receptor interactions from the CCC
    table, in priority order. Returns (mask, basis_description), or (None, None)
    if no usable annotation column is present.
    """
    col = _find_col(df, ANNOT_COL_CANDIDATES)
    cats = {c.strip().lower()
            for c in ([SECRETED_CATEGORY] if isinstance(SECRETED_CATEGORY, str) else SECRETED_CATEGORY)}
    if col is not None:
        mask = df[col].astype(str).str.strip().str.lower().isin(cats)
        return mask, f"{col} in {sorted(cats)}"
    if "sat_pool" in df.columns:
        mask = df["sat_pool"].astype(str).str.strip().str.lower() == "secreted"
        return mask, "sat_pool == 'secreted' (non-intracellular; broader than strictly secreted)"
    if "is_intracellular" in df.columns:
        mask = ~df["is_intracellular"].map(_to_bool).astype(bool)
        return mask, "is_intracellular == False (non-intracellular; broader than strictly secreted)"
    return None, None


_secreted_basis_warned = False   # report the secreted basis / missing column once


# ══════════════════════════════════════════════════════════════════════════════
#  DATA LOADING  (copied verbatim)
# ══════════════════════════════════════════════════════════════════════════════

def load_all_conditions_all_targets(
    conditions: List[str] = CONDITIONS,
    mode: str = "global",
) -> Tuple[pd.DataFrame, str]:
    frames, chosen_flow_col = [], None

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

            if USE_Q_WEIGHTED_FLOW:
                df["flow_value"] = compute_q_weighted_flow(df)
                flow_col_used    = "q_weighted (log_score × −log10(q_perm_norm))"
            else:
                flow_col = choose_flow_score_column(df)
                if chosen_flow_col is None:
                    chosen_flow_col = flow_col
                df["flow_value"] = sanitize_flow_values(df[flow_col])
                if df["flow_value"].sum() <= 0 and flow_col != "score" and "score" in df.columns:
                    flow_col         = "score"
                    df["flow_value"] = sanitize_flow_values(df[flow_col])
                flow_col_used = flow_col

            # ── secreted-only enforcement ─────────────────────────────────
            # Filter the CCC table to SECRETED interactions using its annotation
            # column (annotation_primary_category == 'secreted_protein_signaling';
            # falls back to sat_pool / is_intracellular if absent).
            mask, basis = _secreted_mask(df)
            global _secreted_basis_warned
            if mask is not None:
                df = df.loc[mask.to_numpy()].copy()
                if not _secreted_basis_warned:
                    print(f"  [secreted] keeping interactions where {basis}")
                    _secreted_basis_warned = True
            elif not _secreted_basis_warned:
                warnings.warn(
                    "[secreted] No annotation column (annotation_primary_category / "
                    "sat_pool / is_intracellular) found; cannot enforce secreted-only "
                    "filtering — the plot will include ALL interactions.", UserWarning)
                _secreted_basis_warned = True

            if df.empty or df["flow_value"].sum() <= 0:
                continue

            df["flow_col_used"] = flow_col_used
            df["condition"]     = cond
            df["lr_pair"]       = df["ligand"].astype(str) + " -> " + df["receptor"].astype(str)
            for col in ("source", "target", "ligand", "receptor"):
                df[col] = df[col].astype(str)
            frames.append(df)

    if not frames:
        raise FileNotFoundError("No valid CCI edge files found.")

    combined              = pd.concat(frames, ignore_index=True)
    combined["condition"] = pd.Categorical(combined["condition"], categories=conditions, ordered=True)

    global_flow_col = (
        "q_weighted (log_score × −log10(q_perm_norm))"
        if USE_Q_WEIGHTED_FLOW
        else (chosen_flow_col or choose_flow_score_column(combined))
    )
    return combined, global_flow_col


# ══════════════════════════════════════════════════════════════════════════════
#  SMALL HELPERS  (copied verbatim)
# ══════════════════════════════════════════════════════════════════════════════

def collapse_top_names(names, top_n: int = 2) -> str:
    names = [str(x) for x in names if pd.notna(x) and str(x).strip()]
    seen = []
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
#  LIGAND-SANKEY DATA PREP   (sender → top ligands → receivers / receptors)
# ══════════════════════════════════════════════════════════════════════════════

def _prepare_ligand_sankey_data(df: pd.DataFrame, condition: str, sender: str) -> dict:
    sub = df[(df["condition"] == condition) & (df["source"] == sender)].copy()

    empty = dict(
        condition=condition, sender=sender, total_flow=0.0, lt=pd.DataFrame(),
        ligand_totals=pd.Series(dtype=float), target_totals=pd.Series(dtype=float),
        ligand_order=[], target_order=[], ligand_ranks={}, target_ranks={},
        band_receptor_labels={}, target_top_receptors={},
    )
    if sub.empty:
        return empty

    lrt = (sub.groupby(["ligand", "target", "receptor"], observed=True)["flow_value"]
           .sum().reset_index(name="total_flow"))
    lrt = lrt[lrt["total_flow"] > 0]
    if lrt.empty:
        return empty

    # top ligands the sender produces
    lig_full = lrt.groupby("ligand", observed=True)["total_flow"].sum().sort_values(ascending=False)
    top_ligs = lig_full.head(TOP_N_LIGANDS).index.tolist()
    lrt["ligand_plot"] = np.where(lrt["ligand"].isin(top_ligs), lrt["ligand"], "Other_ligands")

    # top receiver cell types
    tgt_full = lrt.groupby("target", observed=True)["total_flow"].sum().sort_values(ascending=False)
    top_tgts = tgt_full.head(TOP_N_RECEIVERS_SANKEY).index.tolist()
    lrt["target_plot"] = np.where(lrt["target"].isin(top_tgts), lrt["target"], "Other_receivers")

    # ligand → receiver band flows
    lt = (lrt.groupby(["ligand_plot", "target_plot"], observed=True)["total_flow"]
          .sum().reset_index()
          .rename(columns={"ligand_plot": "ligand", "target_plot": "target"}))

    ligand_totals = lt.groupby("ligand", observed=True)["total_flow"].sum().sort_values(ascending=False)
    target_totals = lt.groupby("target", observed=True)["total_flow"].sum().sort_values(ascending=False)

    ligand_order = [l for l in ligand_totals.index if l != "Other_ligands"]
    if "Other_ligands" in ligand_totals.index:
        ligand_order.append("Other_ligands")
    target_order = [t for t in target_totals.index if t != "Other_receivers"]
    if "Other_receivers" in target_totals.index:
        target_order.append("Other_receivers")

    ligand_ranks = {l: i + 1 for i, l in enumerate(ligand_order) if l != "Other_ligands"}
    target_ranks = {t: i + 1 for i, t in enumerate(target_order) if t != "Other_receivers"}

    # band labels: dominant receptor(s) per (ligand, receiver)
    band_rec = (
        lrt[(lrt["ligand_plot"] != "Other_ligands") & (lrt["target_plot"] != "Other_receivers")]
        .groupby(["ligand_plot", "target_plot", "receptor"], observed=True)["total_flow"]
        .sum().reset_index()
        .sort_values(["ligand_plot", "target_plot", "total_flow"], ascending=[True, True, False])
    )
    band_receptor_labels = {}
    for (lig, tgt), g in band_rec.groupby(["ligand_plot", "target_plot"], observed=True):
        band_receptor_labels[(lig, tgt)] = collapse_top_names(
            g["receptor"].tolist(), top_n=TOP_RECEPTORS_PER_BAND_LABEL)

    # receiver-bar subtitle: dominant receptors per receiver cell type
    rec_per_tgt = (
        lrt[lrt["target_plot"] != "Other_receivers"]
        .groupby(["target_plot", "receptor"], observed=True)["total_flow"]
        .sum().reset_index()
        .sort_values(["target_plot", "total_flow"], ascending=[True, False])
    )
    target_top_receptors = {}
    for tgt, g in rec_per_tgt.groupby("target_plot", observed=True):
        target_top_receptors[tgt] = collapse_top_names(
            g["receptor"].tolist(), top_n=TOP_RECEPTORS_PER_BAR_LABEL)

    return dict(
        condition=condition, sender=sender, total_flow=float(lt["total_flow"].sum()),
        lt=lt, ligand_totals=ligand_totals, target_totals=target_totals,
        ligand_order=ligand_order, target_order=target_order,
        ligand_ranks=ligand_ranks, target_ranks=target_ranks,
        band_receptor_labels=band_receptor_labels, target_top_receptors=target_top_receptors,
    )


# ══════════════════════════════════════════════════════════════════════════════
#  LIGAND-SANKEY DRAWING
# ══════════════════════════════════════════════════════════════════════════════

def _draw_ligand_sankey(
    ax: plt.Axes,
    cond_data: dict,
    sender: str,
    title_color: str,
    show_ligand_labels: bool = True,
) -> None:
    if cond_data["total_flow"] <= 0 or cond_data["lt"].empty:
        ax.axis("off")
        return

    lt             = cond_data["lt"].copy()
    ligand_totals  = cond_data["ligand_totals"]
    target_totals  = cond_data["target_totals"]
    ligand_order   = cond_data["ligand_order"]
    target_order   = cond_data["target_order"]
    ligand_ranks   = cond_data["ligand_ranks"]
    target_ranks   = cond_data["target_ranks"]
    band_rec_lbls  = cond_data["band_receptor_labels"]
    target_top_rec = cond_data["target_top_receptors"]
    total_flow     = cond_data["total_flow"]

    lig_pos = _layout_nodes(ligand_order, ligand_totals, gap=0.006)
    rec_pos = _layout_nodes(target_order, target_totals, gap=0.012)

    xL, left_w  = 1.15, 0.42
    xR, right_w = 4.30, 1.45
    fX1 = xL + left_w + 0.04
    fX2 = xR - 0.04
    label_x          = xL - 0.12
    leader_x0        = xL - 0.08
    leader_x1        = xL - 0.015
    receptor_label_x = fX1 + 0.38

    lig_offsets  = {l: 0.0 for l in ligand_order}
    rec_offsets  = {t: 0.0 for t in target_order}
    rec_rank_map = {t: i for i, t in enumerate(target_order)}

    raw_y = [lig_pos[l]["y_ctr"] for l in ligand_order]
    adj_y = _spread_positions(raw_y, min_gap=MIN_SENDER_LABEL_GAP, y_low=0.02, y_high=0.98)
    ligand_label_y = dict(zip(ligand_order, adj_y))

    # bands coloured by receiver cell type
    for lig in ligand_order:
        sub_lt = lt[lt["ligand"] == lig].copy()
        sub_lt["t_rank"] = sub_lt["target"].map(rec_rank_map)
        sub_lt = sub_lt.sort_values(["t_rank", "total_flow"], ascending=[True, False])
        lig_total = float(ligand_totals.loc[lig])
        lp = lig_pos[lig]

        for _, row in sub_lt.iterrows():
            tgt  = row["target"]
            flow = float(row["total_flow"])
            if flow <= 0:
                continue
            rp       = rec_pos[tgt]
            frac_lig = flow / lig_total if lig_total > 0 else 0.0
            frac_rec = flow / float(target_totals.loc[tgt]) if float(target_totals.loc[tgt]) > 0 else 0.0

            ly_top = lp["y_top"] - lig_offsets[lig] * lp["h"]
            ly_bot = ly_top - frac_lig * lp["h"]
            ry_top = rp["y_top"] - rec_offsets[tgt] * rp["h"]
            ry_bot = ry_top - frac_rec * rp["h"]
            lig_offsets[lig] += frac_lig
            rec_offsets[tgt] += frac_rec

            rgb = mcolors.to_rgb(get_cell_color(tgt) if tgt != "Other_receivers" else "#888888")
            _bezier_band(ax, fX1, fX2, ly_bot, ly_top, ry_bot, ry_top, (*rgb, 0.72), zorder=2)

            avg_h     = ((ly_top - ly_bot) + (ry_top - ry_bot)) / 2
            pct_total = 100.0 * flow / total_flow if total_flow > 0 else 0.0
            rec_lbl   = band_rec_lbls.get((lig, tgt), "")
            if (rec_lbl and tgt != "Other_receivers" and lig != "Other_ligands"
                    and pct_total >= MIN_BAND_PCT_FOR_LABEL and avg_h >= MIN_BAND_H_FOR_LABEL):
                ax.text(receptor_label_x, (ly_top + ly_bot) / 2, rec_lbl,
                        ha="left", va="center", fontsize=7.0, color="#222222",
                        zorder=5, clip_on=False,
                        path_effects=[pe.withStroke(linewidth=2.4, foreground="white")])

    # ligand bars + labels (left)
    for lig in ligand_order:
        lp  = lig_pos[lig]
        pct = 100.0 * float(ligand_totals.loc[lig]) / total_flow if total_flow > 0 else 0.0
        ax.add_patch(Rectangle((xL, lp["y_bot"]), left_w, lp["h"],
                               facecolor=LIGAND_BAR_COLOR, edgecolor="none", zorder=3))
        if show_ligand_labels:
            y_lab = ligand_label_y[lig]
            fs    = _bar_fontsize(lp["h"])
            rank  = ligand_ranks.get(lig, None)
            name  = ("Other ligands" if lig == "Other_ligands"
                     else (f"{rank}. {lig}" if rank else lig))
            ax.plot([leader_x0, leader_x1], [y_lab, lp["y_ctr"]],
                    color=(0.25, 0.25, 0.25, 0.55), linewidth=0.7, zorder=4)
            ax.text(label_x, y_lab, f"{name} ({pct:.1f}%)",
                    ha="right", va="center", fontsize=fs, color="#333333",
                    clip_on=False, zorder=6,
                    path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])

    # receiver cell-type bars + labels inside (right)
    for tgt in target_order:
        rp    = rec_pos[tgt]
        rank  = target_ranks.get(tgt, None)
        color = get_cell_color(tgt) if tgt != "Other_receivers" else "#4A4A4A"
        ax.add_patch(Rectangle((xR, rp["y_bot"]), right_w, rp["h"],
                               facecolor=color, edgecolor="none", zorder=3))
        lbl = ("Other receivers" if tgt == "Other_receivers"
               else (f"{rank}. {tgt}" if rank else tgt))
        fs  = _bar_fontsize(rp["h"])
        ax.text(xR + 0.06, rp["y_ctr"] + (0.018 if rp["h"] >= 0.070 else 0.0),
                lbl, ha="left", va="center", fontsize=fs,
                color="white", fontweight="bold", clip_on=False, zorder=4)
        if tgt != "Other_receivers" and rp["h"] >= MIN_RECEPTOR_H_FOR_LIGANDS:
            rec_txt = target_top_rec.get(tgt, "")
            if rec_txt:
                ax.text(xR + 0.06, rp["y_ctr"] - 0.022, rec_txt,
                        ha="left", va="center", fontsize=max(fs - 2.5, 5.5),
                        color=(1, 1, 1, 0.85), clip_on=False, zorder=4)

    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    ax.text(xL + left_w / 2, 1.055, f"Top secreted ligands from {sender.replace('_', ' ')}",
            ha="center", va="bottom", fontsize=11, color="#666666")
    ax.text(xR + right_w / 2, 1.055, f"Ranked receiver cell types [{mode_tag}]",
            ha="center", va="bottom", fontsize=11, color="#666666")
    ax.set_xlim(-0.80, 11.25)
    ax.set_ylim(-0.02, 1.10)
    ax.axis("off")
    ax.set_title(_cond_label(cond_data["condition"]).replace("\n", " "),
                 fontsize=11.5, fontweight="bold", color=title_color, pad=7)


# ══════════════════════════════════════════════════════════════════════════════
#  PLOT WRAPPERS
# ══════════════════════════════════════════════════════════════════════════════

def plot_ligand_sankey_each_condition(df: pd.DataFrame, save_dir: str, sender: str) -> None:
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    for cond in CONDITIONS:
        cond_data = _prepare_ligand_sankey_data(df, cond, sender)
        fig, ax   = plt.subplots(figsize=(12.8, 10.8))
        _draw_ligand_sankey(ax, cond_data, sender, _cond_color(cond), show_ligand_labels=True)
        fig.suptitle(
            f"{sender}: top secreted ligands → receiver cell types & receptors [{mode_tag}]\n"
            "Band width ∝ summed communication strength · band labels = receptor(s)",
            fontsize=12, fontweight="bold", y=1.01)
        out_path = os.path.join(save_dir, f"14_outgoing_secreted_ligand_sankey_{cond}{_FLOW_SUFFIX}.pdf")
        fig.savefig(out_path, bbox_inches="tight", dpi=150)
        plt.close(fig)
        print(f"  Saved: {out_path}")


def plot_ligand_sankey_all_conditions(df: pd.DataFrame, save_dir: str, sender: str) -> None:
    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    fig, axes = plt.subplots(1, len(CONDITIONS), figsize=(6.5 * len(CONDITIONS), 10.8))
    if len(CONDITIONS) == 1:
        axes = [axes]
    # top-ligand set differs per condition → label every panel (not just the first)
    for ax, cond in zip(axes, CONDITIONS):
        cond_data = _prepare_ligand_sankey_data(df, cond, sender)
        _draw_ligand_sankey(ax, cond_data, sender, _cond_color(cond), show_ligand_labels=True)
    fig.suptitle(
        f"{sender}: top secreted ligands → receiver cell types & receptors across conditions [{mode_tag}]\n"
        "Node/band widths based on summed communication strength · band labels = receptor(s)",
        fontsize=12, fontweight="bold", y=1.01)
    out_path = os.path.join(save_dir, f"15_outgoing_secreted_ligand_sankey_all_conditions{_FLOW_SUFFIX}.pdf")
    fig.savefig(out_path, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  Saved: {out_path}")


def run_one_sender(df_all: pd.DataFrame, sender: str, figures_base: str) -> None:
    df = df_all[df_all["source"] == sender].copy()
    if df.empty or float(df["flow_value"].sum()) <= 0:
        print(f"  [SKIP] no outgoing flow for sender={sender}")
        return

    df["condition"] = pd.Categorical(df["condition"], categories=CONDITIONS, ordered=True)
    outdir = os.path.join(figures_base, safe_name(sender))
    os.makedirs(outdir, exist_ok=True)

    print(f"\n{'-' * 80}")
    print(f"Sender: {sender}  rows: {len(df):,}  flow: {df['flow_value'].sum():.4f}")
    print(f"Output: {outdir}")

    plot_ligand_sankey_each_condition(df, outdir, sender)
    plot_ligand_sankey_all_conditions(df, outdir, sender)


# ══════════════════════════════════════════════════════════════════════════════
#  TISSUE-WIDE TOP-LIGAND SENDER COMPOSITION  (stacked bars, like the example)
#  Top-N ligands ranked by TOTAL flow across the whole tissue (all source→target
#  edges), each bar split by the SENDER cell type that produced the ligand.
# ══════════════════════════════════════════════════════════════════════════════

MAX_SENDERS_STACK        = 18      # distinct sender colours before bucketing into "Other"
                                   # (raised from 12 so e.g. Epicardial_Cell keeps its own
                                   #  canonical colour instead of falling into "Other")
TISSUE_EXCLUDE_AUTOCRINE = False   # True drops source==target (paracrine-only, like the example image)
OTHER_SENDER_COLOR       = "#BBBBBB"


def _tissue_scope(df: pd.DataFrame) -> pd.DataFrame:
    """Apply the autocrine policy used for the tissue-wide plots."""
    if TISSUE_EXCLUDE_AUTOCRINE:
        return df[df["source"] != df["target"]].copy()
    return df


def _global_sender_order(df: pd.DataFrame, max_senders: int = MAX_SENDERS_STACK) -> List[str]:
    tot = (df.groupby("source", observed=True)["flow_value"]
           .sum().sort_values(ascending=False))
    return tot.head(max_senders).index.tolist()


def _tissue_top_ligands(sub: pd.DataFrame, top_n: int) -> Tuple[List[str], Dict[str, float]]:
    """Top-N ligands by total tissue flow + each ligand's % share of total flow."""
    lig_tot = (sub.groupby("ligand", observed=True)["flow_value"]
               .sum().sort_values(ascending=False))
    total = float(lig_tot.sum())
    top   = lig_tot.head(top_n)
    shares = {lig: (100.0 * v / total if total > 0 else 0.0) for lig, v in top.items()}
    return top.index.tolist(), shares


def _ligand_sender_fraction(sub: pd.DataFrame, lig_order: List[str],
                            sender_top: List[str], force_other: bool = False) -> pd.DataFrame:
    """
    Per-ligand sender composition as fractions (each ligand row sums to 1).
    Columns are sender_top (fixed order) + optional 'Other' (bucketed minor senders).
    """
    edges = sub[sub["ligand"].isin(lig_order)]
    g = (edges.groupby(["ligand", "source"], observed=True)["flow_value"]
         .sum().reset_index())
    pivot = (g.pivot(index="ligand", columns="source", values="flow_value")
             .reindex(lig_order).fillna(0.0))

    cols = {s: (pivot[s] if s in pivot.columns else pd.Series(0.0, index=pivot.index))
            for s in sender_top}
    mat = pd.DataFrame(cols, index=pivot.index)

    other_srcs = [c for c in pivot.columns if c not in sender_top]
    other = pivot[other_srcs].sum(axis=1) if other_srcs else pd.Series(0.0, index=pivot.index)
    if force_other or (other > 0).any():
        mat["Other"] = other

    denom = mat.sum(axis=1).replace(0, np.nan)
    return mat.div(denom, axis=0).fillna(0.0)


def _draw_stacked_senders(ax, frac: pd.DataFrame, sender_cols: List[str],
                          title: str, title_color: str,
                          shares: Dict[str, float] = None,
                          bar_width: float = 0.8, show_xticklabels: bool = True,
                          xtick_fontsize: float = 8, xtick_rotation: float = 45,
                          xtick_ha: str = "right", share_fontsize: float = 6.3,
                          title_fontsize: float = 11.5) -> None:
    x = np.arange(len(frac))
    bottom = np.zeros(len(frac))
    for s in sender_cols:
        if s not in frac.columns:
            continue
        vals  = frac[s].to_numpy()
        color = OTHER_SENDER_COLOR if s == "Other" else get_cell_color(s)
        ax.bar(x, vals, bottom=bottom, width=bar_width,
               color=color, edgecolor="white", linewidth=0.4, label=s)
        bottom += vals
    ax.set_xticks(x)
    if show_xticklabels:
        ax.set_xticklabels(frac.index.tolist(), rotation=xtick_rotation,
                           ha=xtick_ha, fontsize=xtick_fontsize)
    else:
        ax.set_xticklabels([])
    ax.set_xlim(-0.6, len(frac) - 0.4)
    ax.set_ylim(0, 1.0)
    if shares is not None:
        for xi, lig in zip(x, frac.index.tolist()):
            sh = shares.get(lig, np.nan)
            if np.isfinite(sh):
                ax.text(xi, 1.012, f"{sh:.1f}%", ha="center", va="bottom",
                        fontsize=share_fontsize, color="#666666", rotation=90)
    if title:
        ax.set_title(title, fontsize=title_fontsize, fontweight="bold", color=title_color,
                     pad=20 if shares is not None else 8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_tissue_top_ligand_sender_fraction_per_condition(
    df: pd.DataFrame, save_dir: str, condition: str, top_n: int = TOP_N_LIGANDS,
) -> None:
    scope = _tissue_scope(df)
    sub   = scope[scope["condition"] == condition].copy()
    if sub.empty:
        print(f"  [SKIP] no tissue flow for {condition}")
        return

    sender_top      = _global_sender_order(scope)
    lig_order, shares = _tissue_top_ligands(sub, top_n)
    frac            = _ligand_sender_fraction(sub, lig_order, sender_top)
    sender_cols     = sender_top + (["Other"] if "Other" in frac.columns else [])

    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    clab     = _cond_label(condition).replace("\n", " ")

    fig, ax = plt.subplots(figsize=(max(9.0, 0.62 * len(lig_order)), 6.6))
    _draw_stacked_senders(ax, frac, sender_cols, clab, _cond_color(condition), shares=shares)
    ax.set_ylabel("Fraction of ligand's tissue-wide flow by sender", fontsize=11)
    ax.legend(title="Sender cell type", bbox_to_anchor=(1.02, 1.0), loc="upper left",
              fontsize=8.5, title_fontsize=9, frameon=False)
    fig.suptitle(
        f"Top {top_n} secreted ligands (whole tissue) — sender composition [{mode_tag}]\n"
        "Bars normalised per ligand · % above bar = ligand's share of total tissue flow",
        fontsize=12, fontweight="bold", y=1.03)
    plt.tight_layout(rect=[0.03, 0.03, 0.82, 0.92])
    out = os.path.join(save_dir, f"16_tissue_top_ligand_sender_fraction_{condition}{_FLOW_SUFFIX}.pdf")
    fig.savefig(out, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")


def plot_tissue_top_ligand_sender_fraction_all_conditions(
    df: pd.DataFrame, save_dir: str, top_n: int = TOP_N_LIGANDS,
) -> None:
    """Shared top-N ligands (pooled across conditions), one condition per row
    (stacked vertically, shared x-axis) with thinner bars for readability."""
    scope = _tissue_scope(df)
    if scope.empty:
        return

    sender_top   = _global_sender_order(scope)
    lig_order, _ = _tissue_top_ligands(scope, top_n)          # pooled ranking
    mode_tag     = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"

    n       = len(CONDITIONS)
    fig_w   = max(12.0, 0.62 * len(lig_order) + 2.0)
    panel_h = 2.6
    fig, axes = plt.subplots(n, 1, figsize=(fig_w, panel_h * n + 1.6), sharex=True)
    if n == 1:
        axes = [axes]

    legend_handles, legend_labels = [], []
    for i, (ax, cond) in enumerate(zip(axes, CONDITIONS)):
        sub = scope[scope["condition"] == cond]
        if sub.empty:
            ax.axis("off")
            continue
        frac         = _ligand_sender_fraction(sub, lig_order, sender_top, force_other=False)
        present_cols = [s for s in sender_top if s in frac.columns]
        if "Other" in frac.columns:
            present_cols = present_cols + ["Other"]
        # near-touching bars; big vertical gene labels on the bottom panel only
        _draw_stacked_senders(ax, frac, present_cols, "", _cond_color(cond),
                              shares=None, bar_width=0.96,
                              show_xticklabels=(i == n - 1), xtick_fontsize=14,
                              xtick_rotation=90, xtick_ha="center")
        ax.set_ylabel("Fraction", fontsize=12)
        ax.text(0.0, 1.05, _cond_label(cond).replace("\n", " "),
                transform=ax.transAxes, ha="left", va="bottom",
                fontsize=14, fontweight="bold", color=_cond_color(cond))
        h, l = ax.get_legend_handles_labels()
        if len(l) > len(legend_labels):
            legend_handles, legend_labels = h, l

    # big vertical gene labels on the bottom-most panel
    axes[-1].set_xticks(np.arange(len(lig_order)))
    axes[-1].set_xticklabels(lig_order, rotation=90, ha="center", fontsize=14)

    fig.legend(legend_handles, legend_labels, title="Sender cell type",
               loc="center left", bbox_to_anchor=(0.99, 0.5),
               fontsize=13, title_fontsize=14, frameon=False)
    fig.suptitle(
        f"Top {top_n} secreted ligands (whole tissue, shared across conditions) — "
        f"sender composition [{mode_tag}]\nBars normalised per ligand · one condition per row",
        fontsize=12, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0.0, 0.0, 0.85, 0.965])
    out = os.path.join(save_dir, f"17_tissue_top_ligand_sender_fraction_all_conditions{_FLOW_SUFFIX}.pdf")
    fig.savefig(out, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")


# ══════════════════════════════════════════════════════════════════════════════
#  TISSUE-WIDE LIGAND EXPRESSION BY SENDER  (absolute stacked bars)
#  Y = Σ over producing cell types of their mean ligand expression
#  (mean_lig_expr collapsed to one value per (ligand, sender) first, so it is
#   NOT inflated by the number of receptor/target edges). Taller bar = ligand
#   more expressed across the tissue; stack shows which/how many cell types.
# ══════════════════════════════════════════════════════════════════════════════

EXPR_COL_CANDIDATES = ["mean_lig_expr", "mean_ligand_expr", "lig_expr", "ligand_expr"]


def _expr_per_ligand_sender(sub: pd.DataFrame, expr_col: str, condition: str,
                            weight: bool = None) -> pd.DataFrame:
    """
    One value per (ligand, sender): the sender's mean ligand expression
    (collapsed across target/receptor rows, so it is NOT inflated by the number
    of edges). When ``weight`` is True the value is multiplied by the sender's
    cell-type FRACTION in this condition (CELL_PROPORTIONS / 100), so abundant
    populations count proportionally more and a tiny high-expressing population
    is down-weighted to its true tissue share.
    """
    if weight is None:
        weight = WEIGHT_BY_PROPORTION
    e = sub.copy()
    e["_expr"] = pd.to_numeric(e[expr_col], errors="coerce").fillna(0.0)
    g = (e.groupby(["ligand", "source"], observed=True)["_expr"]
         .mean().reset_index(name="expr"))
    if weight:
        props = CELL_PROPORTIONS.get(condition, {})
        frac = g["source"].map(
            lambda s: max(float(props.get(s, CELL_PROP_FALLBACK)), CELL_PROP_FALLBACK) / 100.0)
        g["expr"] = g["expr"].to_numpy() * frac.to_numpy()
    return g


def _top_ligands_from_g(g: pd.DataFrame, top_n: int):
    """Top-N ligands by Σ (over senders) of the per-sender value, plus the
    number of producing cell types per ligand."""
    lig_tot = g.groupby("ligand", observed=True)["expr"].sum().sort_values(ascending=False)
    top = lig_tot.head(top_n).index.tolist()
    ncells = (g[g["ligand"].isin(top)].groupby("ligand", observed=True)["source"]
              .nunique().to_dict())
    return top, {l: int(ncells.get(l, 0)) for l in top}


def _matrix_from_g(g: pd.DataFrame, lig_order: List[str],
                   sender_top: List[str]) -> pd.DataFrame:
    """Absolute (un-normalised) matrix from a per-(ligand, sender) value table."""
    pivot = (g[g["ligand"].isin(lig_order)]
             .pivot(index="ligand", columns="source", values="expr")
             .reindex(lig_order).fillna(0.0))
    cols = {s: (pivot[s] if s in pivot.columns else pd.Series(0.0, index=pivot.index))
            for s in sender_top}
    mat = pd.DataFrame(cols, index=pivot.index)
    other_srcs = [c for c in pivot.columns if c not in sender_top]
    if other_srcs:
        other = pivot[other_srcs].sum(axis=1)
        if (other > 0).any():
            mat["Other"] = other
    return mat


def _draw_stacked_abs(ax, mat: pd.DataFrame, sender_cols: List[str],
                      title: str, title_color: str, ylabel: str = "",
                      counts: Dict[str, int] = None, bar_width: float = 0.8,
                      show_xticklabels: bool = True, xtick_fontsize: float = 8,
                      xtick_rotation: float = 45, xtick_ha: str = "right",
                      title_fontsize: float = 11.5, count_fontsize: float = 6.3,
                      ymax: float = None) -> None:
    x = np.arange(len(mat))
    bottom = np.zeros(len(mat))
    for s in sender_cols:
        if s not in mat.columns:
            continue
        vals  = mat[s].to_numpy()
        color = OTHER_SENDER_COLOR if s == "Other" else get_cell_color(s)
        ax.bar(x, vals, bottom=bottom, width=bar_width,
               color=color, edgecolor="white", linewidth=0.4, label=s)
        bottom += vals
    totals = (mat[[c for c in sender_cols if c in mat.columns]].sum(axis=1).to_numpy()
              if sender_cols else np.zeros(len(mat)))
    top = ymax if ymax is not None else (float(totals.max()) * 1.14 if len(totals) and totals.max() > 0 else 1.0)
    ax.set_ylim(0, top)
    ax.set_xticks(x)
    if show_xticklabels:
        ax.set_xticklabels(mat.index.tolist(), rotation=xtick_rotation,
                           ha=xtick_ha, fontsize=xtick_fontsize)
    else:
        ax.set_xticklabels([])
    ax.set_xlim(-0.6, len(mat) - 0.4)
    ax.tick_params(axis="y", labelsize=11)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=12)
    if counts is not None:
        for xi, lig, tot in zip(x, mat.index.tolist(), totals):
            n = counts.get(lig)
            if n:
                ax.text(xi, tot + 0.01 * top, f"n={n}", ha="center", va="bottom",
                        fontsize=count_fontsize, color="#555555", rotation=90)
    if title:
        ax.set_title(title, fontsize=title_fontsize, fontweight="bold",
                     color=title_color, pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_tissue_ligand_expression_per_condition(
    df: pd.DataFrame, save_dir: str, condition: str, top_n: int = TOP_N_LIGANDS,
) -> None:
    scope = _tissue_scope(df)
    sub   = scope[scope["condition"] == condition].copy()
    if sub.empty:
        return
    expr_col = _find_col(sub, EXPR_COL_CANDIDATES)
    if expr_col is None:
        warnings.warn("[expr] no mean_lig_expr column found; skipping expression plot.", UserWarning)
        return

    sender_top        = _global_sender_order(scope)
    g                 = _expr_per_ligand_sender(sub, expr_col, condition)
    lig_order, counts = _top_ligands_from_g(g, top_n)
    mat               = _matrix_from_g(g, lig_order, sender_top)
    sender_cols       = [s for s in sender_top if s in mat.columns] + \
                        (["Other"] if "Other" in mat.columns else [])

    mode_tag = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"
    clab     = _cond_label(condition).replace("\n", " ")
    wtag     = "_propwt" if WEIGHT_BY_PROPORTION else ""
    ylab     = ("Σ expression × cell fraction" if WEIGHT_BY_PROPORTION
                else "Σ mean ligand expression across senders")
    sub_t    = ("Bar height = Σ (per-cell-type mean expression × cell-type fraction) · "
                "n = # producing cell types" if WEIGHT_BY_PROPORTION
                else "Bar height = Σ per-cell-type mean expression · n = # producing cell types")

    fig, ax = plt.subplots(figsize=(max(9.0, 0.62 * len(lig_order)), 6.6))
    _draw_stacked_abs(ax, mat, sender_cols, clab, _cond_color(condition),
                      ylabel=ylab, counts=counts)
    ax.legend(title="Sender cell type", bbox_to_anchor=(1.02, 1.0), loc="upper left",
              fontsize=8.5, title_fontsize=9, frameon=False)
    fig.suptitle(
        f"Top {top_n} secreted ligands by tissue expression — sender composition [{mode_tag}]\n"
        + sub_t,
        fontsize=12, fontweight="bold", y=1.03)
    plt.tight_layout(rect=[0.03, 0.03, 0.82, 0.92])
    out = os.path.join(save_dir, f"18_tissue_ligand_expression{wtag}_{condition}{_FLOW_SUFFIX}.pdf")
    fig.savefig(out, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")


def plot_tissue_ligand_expression_all_conditions(
    df: pd.DataFrame, save_dir: str, top_n: int = TOP_N_LIGANDS,
) -> None:
    """Shared top-N ligands (pooled by expression), one condition per row, with a
    SHARED y-axis so you can read which ligands are more/less expressed across
    conditions."""
    scope = _tissue_scope(df)
    if scope.empty:
        return
    expr_col = _find_col(scope, EXPR_COL_CANDIDATES)
    if expr_col is None:
        warnings.warn("[expr] no mean_lig_expr column found; skipping expression plot.", UserWarning)
        return

    sender_top = _global_sender_order(scope)
    mode_tag   = "q-weighted" if USE_Q_WEIGHTED_FLOW else "raw score"

    # weighted per-(ligand, sender) table for each condition (own proportions),
    # then pooled across conditions for a shared ligand ranking.
    per_cond_g, pooled = {}, []
    for cond in CONDITIONS:
        sub = scope[scope["condition"] == cond]
        if sub.empty:
            per_cond_g[cond] = None
            continue
        g = _expr_per_ligand_sender(sub, expr_col, cond)
        per_cond_g[cond] = g
        pooled.append(g)
    if not pooled:
        return
    lig_order, _ = _top_ligands_from_g(pd.concat(pooled, ignore_index=True), top_n)

    mats, gmax = {}, 0.0
    for cond in CONDITIONS:
        g = per_cond_g.get(cond)
        if g is None:
            mats[cond] = None
            continue
        mat = _matrix_from_g(g, lig_order, sender_top)
        mats[cond] = mat
        gmax = max(gmax, float(mat.sum(axis=1).max()) if not mat.empty else 0.0)
    ymax = gmax * 1.14 if gmax > 0 else 1.0

    n       = len(CONDITIONS)
    fig_w   = max(12.0, 0.62 * len(lig_order) + 2.0)
    panel_h = 2.6
    fig, axes = plt.subplots(n, 1, figsize=(fig_w, panel_h * n + 1.6), sharex=True, sharey=True)
    if n == 1:
        axes = [axes]

    ylab_panel = "Σ expr×frac" if WEIGHT_BY_PROPORTION else "Σ expr"
    legend_handles, legend_labels = [], []
    for i, (ax, cond) in enumerate(zip(axes, CONDITIONS)):
        mat = mats[cond]
        if mat is None:
            ax.axis("off")
            continue
        sender_cols = [s for s in sender_top if s in mat.columns] + \
                      (["Other"] if "Other" in mat.columns else [])
        _draw_stacked_abs(ax, mat, sender_cols, "", _cond_color(cond),
                          ylabel=ylab_panel, counts=None, bar_width=0.96,
                          show_xticklabels=(i == n - 1), xtick_fontsize=14,
                          xtick_rotation=90, xtick_ha="center", ymax=ymax)
        ax.text(0.0, 1.05, _cond_label(cond).replace("\n", " "),
                transform=ax.transAxes, ha="left", va="bottom",
                fontsize=14, fontweight="bold", color=_cond_color(cond))
        h, l = ax.get_legend_handles_labels()
        if len(l) > len(legend_labels):
            legend_handles, legend_labels = h, l

    axes[-1].set_xticks(np.arange(len(lig_order)))
    axes[-1].set_xticklabels(lig_order, rotation=90, ha="center", fontsize=14)

    fig.legend(legend_handles, legend_labels, title="Sender cell type",
               loc="center left", bbox_to_anchor=(0.99, 0.5),
               fontsize=13, title_fontsize=14, frameon=False)
    wtag  = "_propwt" if WEIGHT_BY_PROPORTION else ""
    sub_t = ("Bar height = Σ (mean expression × cell-type fraction) · shared y-axis"
             if WEIGHT_BY_PROPORTION
             else "Bar height = Σ per-cell-type mean expression · shared y-axis")
    fig.suptitle(
        f"Top {top_n} secreted ligands by tissue expression (shared across conditions) — "
        f"sender composition [{mode_tag}]\n" + sub_t + " · one condition per row",
        fontsize=12, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0.0, 0.0, 0.85, 0.965])
    out = os.path.join(save_dir, f"19_tissue_ligand_expression{wtag}_all_conditions{_FLOW_SUFFIX}.pdf")
    fig.savefig(out, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  Saved: {out}")


# ══════════════════════════════════════════════════════════════════════════════
#  MAIN
# ══════════════════════════════════════════════════════════════════════════════

def main() -> None:
    mode_tag = "q-weighted (log_score × −log10(q))" if USE_Q_WEIGHTED_FLOW else "raw flow score"

    print(f"\n{'=' * 80}")
    print("  CCC OUTGOING SECRETED-LIGAND SANKEY | top secreted ligands per sender")
    print(f"  LR subset:   {LR_SUBSET}  (secreted filter in loader: "
          f"{ANNOT_COL_CANDIDATES[0]} in {SECRETED_CATEGORY})")
    print(f"  Flow metric: {mode_tag}")
    print(f"  Modes: {MODES}")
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
        )

        senders = (
            df_all.groupby("source", observed=True)["flow_value"]
            .sum().sort_values(ascending=False).index.tolist()
        )
        print(f"\n{len(senders)} sender cell types: {senders}")

        for sender in senders:
            try:
                run_one_sender(df_all, sender, figures_base_mode)
            except Exception as e:
                print(f"  [ERROR] mode={mode} sender={sender}: {e}")

        # tissue-wide top-ligand sender composition (one shared folder, not per sender)
        tissue_dir = os.path.join(figures_base_mode, "_tissue_top_ligands")
        os.makedirs(tissue_dir, exist_ok=True)
        print(f"\n{'-' * 80}\nTissue-wide top-ligand sender composition\nOutput: {tissue_dir}")
        try:
            for cond in CONDITIONS:
                plot_tissue_top_ligand_sender_fraction_per_condition(df_all, tissue_dir, cond)
            plot_tissue_top_ligand_sender_fraction_all_conditions(df_all, tissue_dir)
            for cond in CONDITIONS:
                plot_tissue_ligand_expression_per_condition(df_all, tissue_dir, cond)
            plot_tissue_ligand_expression_all_conditions(df_all, tissue_dir)
        except Exception as e:
            print(f"  [ERROR] tissue top-ligand plot mode={mode}: {e}")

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
        description="Outgoing top-ligand Sankeys per sender cell type, across conditions.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--results-dir", default=RESULTS,
                   help="CCC results root; edges are read from "
                        "<results-dir>/<mode>/<cond-folder>/<ccc-subdir>/allLR/*_<mode>_*__edges.csv")
    p.add_argument("--figures-dir", default=FIGURES_BASE,
                   help="Output root; figures go to <figures-dir>/<mode>/<SENDER>/")
    p.add_argument("--modes", nargs="+", default=list(MODES),
                   help="Modes (sub-directories of --results-dir) to process")
    p.add_argument("--conditions", nargs="+", default=list(CONDITIONS),
                   help="Conditions to plot, in display order")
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
                        "PERCENTAGE (0-100) of cells of that type in the condition, used to "
                        "weight ligand expression by abundance. Replaces the built-in "
                        "CELL_PROPORTIONS (None = use the built-in heart proportions)")
    return p


def _configure_from_args(args) -> None:
    global RESULTS, FIGURES_BASE, CCC_SUBDIR
    RESULTS = args.results_dir
    FIGURES_BASE = args.figures_dir
    CCC_SUBDIR = args.ccc_subdir
    # mutate in place so def-time defaults (conditions=CONDITIONS) stay in sync
    MODES[:] = list(args.modes)
    CONDITIONS[:] = list(args.conditions)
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
