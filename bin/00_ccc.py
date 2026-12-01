#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
00_ccc.py (originally 00_ccc_heart_3.py; the author's ccc_heart_v3_3.py) — any tissue, despite
the original name. v3.2 + per-edge evidence-tier weighting (CHANGE 5)
================================================================================

Changes vs ccc_heart_v3_2.py:

  CHANGE 5 — Per-edge evidence-tier weighting (soft prior on LR pair existence)

      The merged LR database carries an `evidence_strength` annotation per
      pair, with values from 'direct_or_curated' (highest confidence) down
      to 'inferred_only' and rows with missing evidence (loaded as the
      string 'nan'). v3.2 keeps every pair regardless and treats them
      identically.

      v3.3 multiplies each edge's saturated score by a per-tier weight
      w_LR ∈ (0, 1] that encodes confidence in the LR pair itself. This is
      a SOFT PRIOR, not a filter: weak-evidence edges still appear in the
      output but are penalized in ranking-based selection.

      Default weights (CLI-overridable via --evidence-weights):
        direct_or_curated      → 1.00
        complex_level_direct   → 1.00
        family_level_canonical → 0.75
        proxy_supported        → 0.60
        inferred_only          → 0.40
        nan / missing          → 0.10

      Plus a `--partial-support-bonus` (default +0.15, capped at 1.0) for
      any row with non-empty `partial_support_detail`. This rescues the
      ~250 pairs annotated as "excluded_partial_complex_support" from the
      lowest tier.

      WHERE THE WEIGHT IS APPLIED:
        - AFTER receptor saturation (so it doesn't perturb the IPF clamp).
        - BEFORE the legacy z_score / robust_z / rank_pct computation, so
          ranking-based filters naturally penalize weak-evidence edges.
        - The unweighted post-saturation score is preserved as
          `score_unweighted` for transparency. The new `score` column is
          weighted; `log_score` is `log1p(weighted_score)`.

      WHERE IT IS NOT APPLIED:
        - The permutation null compares the OBSERVED unweighted score
          against `mean_perm` and `sd_perm` (which are also unweighted).
          This keeps `q_perm_norm` a clean significance test on the
          biological model. The high-confidence filter
          (q_perm_norm <= q AND rank_pct_logscore >= r) then naturally
          combines biological significance (unweighted null) with curation
          confidence (weighted ranking).
        - `score_potential`, `denom_ligand`, abundance/mean columns are
          left unchanged — they are diagnostic components of the unweighted
          competition model.

      Disable entirely with --disable-evidence-weighting (sets all weights
      to 1.0; output schema is unchanged for downstream compatibility).

      New columns on every edge:
        evidence_weight       per-edge multiplier in (0, 1]
        score_unweighted      saturated score before evidence weighting
        score, log_score      now hold the WEIGHTED values

Everything preserved from v3.2:
  - CHANGE 1: pct_pos floor (default 0.30)
  - CHANGE 2: min-rule complex abundance (default)
  - CHANGE 3: autocrine/paracrine denominator split
  - CHANGE 4: separate saturation pools (secreted vs intracellular)

OUTPUTS in <out_dir>/<stem>_CCC_no_spatial/ (same as v3.2):
  - original_scores_no_spatial.csv
  - CCI_significant_no_spatial_zscore_<zthr>.csv
  - CCI_significant_no_spatial_permNorm_q_<qthr>.csv            (if --n-perm > 0)
  - CCI_highconf_permNorm_q_<qthr>__rankpct_<r>.csv             (if --n-perm > 0)
"""

import os
import re
import time
import warnings
import argparse
import numpy as np
import pandas as pd
import scanpy as sc
from joblib import Parallel, delayed
from scipy.stats import zscore, norm
from scipy import sparse

warnings.filterwarnings("ignore", category=RuntimeWarning, message="Mean of empty slice")

# CHANGE 5: include partial_support_detail so it survives the meta merge and
# is available for the per-edge bonus.
LR_META_COLS = [
    "evidence_strength",
    "pmids",
    "annotation_primary_category",
    "annotation_secondary_category",
    "partial_support_detail",
]
INTRACELLULAR_LABEL = "intracellular_signaling"
CONTACT_LABELS = {
    "cell_cell_contact",
    "ecm_receptor",
    "other_nonclassical_protein_receptor",
    "neurotransmitter_receptor",
}
LONGRANGE_LABELS = {
    "hormone_receptor",
}

# CHANGE 5: default tier weights. Override via --evidence-weights.
DEFAULT_EVIDENCE_WEIGHTS = {
    "direct_or_curated":      1.00,
    "complex_level_direct":   1.00,
    "family_level_canonical": 0.75,
    "proxy_supported":        0.60,
    "inferred_only":          0.40,
    "nan":                    0.10,
}


# ---------------------------
# CLI
# ---------------------------
def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--lr-db", required=True)
    ap.add_argument("--out-dir", required=True)

    ap.add_argument("--jobs", type=int, default=30)
    ap.add_argument("--z-threshold", type=float, default=0.0)

    ap.add_argument("--min-mean-expr", type=float, default=0.05)
    ap.add_argument("--celltype-col", default=None)
    ap.add_argument("--gene-column", default=None)
    ap.add_argument("--target-sum", type=float, default=1e4)
    ap.add_argument("--abundance-mode", choices=["global", "within_ct"], default="global")

    ap.add_argument("--expr-threshold", type=float, default=0.1)
    ap.add_argument("--pct-alpha", type=float, default=1.0)
    ap.add_argument("--coexpr-threshold", type=float, default=0.1)

    # CHANGE 1 — within-CT prevalence floor
    ap.add_argument("--pct-pos-floor", type=float, default=0.30,
                    help="Minimum within-CT prevalence (pct_pos) required on both "
                         "the ligand complex (source side) and the receptor complex "
                         "(target side). Edges failing this floor are dropped at "
                         "construction time and excluded from the permutation null. "
                         "Default 0.30 (30%% of cells in the CT).")

    # CHANGE 2 — complex abundance rule
    ap.add_argument("--complex-abund-rule", choices=["min", "strict"], default="min",
                    help="How to define complex abundance. 'min' (new default) = "
                         "abundance of bottleneck subunit alone. 'strict' = v3 behavior "
                         "(intersection of cells expressing all subunits). The strict "
                         "value is always written to the output as *_abundance_strict.")

    ap.add_argument("--n-perm", type=int, default=0)
    ap.add_argument("--perm-seed", type=int, default=0)
    ap.add_argument("--q-threshold", type=float, default=0.01)
    ap.add_argument("--rank-pct-min", type=float, default=0.99)

    # ---- receptor saturation
    ap.add_argument("--receptor-saturation", action="store_true",
                    help="Enable receptor capacity clamp + redistribution (also used in permutation null).")
    ap.add_argument("--receptor-cap-mult", type=float, default=1.0)
    ap.add_argument("--sat-max-iter", type=int, default=30)
    ap.add_argument("--sat-tol", type=float, default=1e-6)
    ap.add_argument("--sat-damp", type=float, default=0.5)
    ap.add_argument("--sat-max-row-scale", type=float, default=50.0)
    ap.add_argument("--sat-verbose", action="store_true")

    # CHANGE 5 — evidence-tier weighting
    ap.add_argument("--evidence-weights", default=None,
                    help="Comma-separated overrides for per-tier weight, "
                         "e.g. 'direct_or_curated=1.0,inferred_only=0.4,nan=0.2'. "
                         "Unspecified tiers fall back to defaults. Use 'nan' as the "
                         "key for rows with missing evidence_strength. Each value "
                         "must lie in [0, 1].")
    ap.add_argument("--partial-support-bonus", type=float, default=0.15,
                    help="Bonus added to the base weight for any row whose "
                         "partial_support_detail field is non-empty. Capped so the "
                         "final weight does not exceed 1.0. Default 0.15. "
                         "Set 0 to disable the bonus.")
    ap.add_argument("--disable-evidence-weighting", action="store_true",
                    help="Set all per-edge evidence weights to 1.0 (no penalty). "
                         "The output schema is unchanged so downstream code does "
                         "not need to branch.")

    # CHANGE 6 — optional in-loop spatial competition & reachability weighting (2B)
    ap.add_argument("--spatial-strategy", choices=["none", "A", "B", "D", "BD"], default="none",
                    help="Optional spatial weighting strategy applied inside competition, "
                         "receptor saturation, and post-saturation reachability (2B).")
    ap.add_argument("--spatial-prior-ct", default=None,
                    help="Path to <cond>_spatial_prior_ct.csv from compute_spatial_prior.py.")
    ap.add_argument("--spatial-support-lr", default=None,
                    help="Path to <cond>_spatial_support_lr.csv from compute_spatial_prior.py.")
    ap.add_argument("--spatial-prior-power", type=float, default=1.0,
                    help="Exponent applied to the combined spatial weight. Default 1.0.")
    ap.add_argument("--spatial-prior-floor", type=float, default=0.05,
                    help="Minimum spatial weight in (0, 1]. Default 0.05.")
    ap.add_argument("--spatial-min-support", type=float, default=0.0,
                    help="Optional minimum fraction of slides supporting an LR pair (Strategy D/BD).")
    return ap.parse_args()


# ---------------------------
# Utilities (identical to v3.2)
# ---------------------------
def make_lognorm_layer(adata, counts_layer="counts", out_layer="lognorm", target_sum=1e4):
    if out_layer in adata.layers:
        return out_layer, "existing"
    if counts_layer in adata.layers:
        X = adata.layers[counts_layer]
        src = f"layers['{counts_layer}']"
    else:
        X = adata.X
        src = "X"
    if sparse.issparse(X):
        lib = np.asarray(X.sum(axis=1)).ravel()
        scale = np.divide(target_sum, lib, out=np.zeros_like(lib, dtype=float), where=lib > 0)
        Xn = sparse.diags(scale) @ X
        Xn = Xn.tocoo(copy=False)
        if Xn.nnz:
            Xn.data = np.log1p(Xn.data)
        Xn = Xn.tocsr()
    else:
        lib = X.sum(axis=1, keepdims=True)
        scale = np.divide(target_sum, lib, out=np.zeros_like(lib, dtype=float), where=lib > 0)
        Xn = np.log1p(X * scale)
    adata.layers[out_layer] = Xn
    return out_layer, f"built from {src} (target_sum={target_sum:g})"


def ensure_gene_symbols(adata, gene_column=None):
    if gene_column is None:
        return np.asarray(adata.var_names)
    if gene_column not in adata.var.columns:
        raise KeyError(f"gene_column '{gene_column}' not in adata.var. Available: {list(adata.var.columns)}")
    new_names = adata.var[gene_column].astype(str).values
    mask_empty = (new_names == "") | (new_names == "nan")
    new_names[mask_empty] = np.asarray(adata.var_names)[mask_empty]
    s = pd.Index(new_names).to_series().astype(str)
    counts = s.groupby(s, sort=False).cumcount()
    uniq = np.where(counts > 0, s + "_" + counts.astype(str), s).astype(str)
    adata.var_names = uniq
    return np.asarray(adata.var_names)


def resolve_celltype_col(adata, override=None):
    if override and override in adata.obs.columns:
        return override
    for c in ["cell_type", "celltype", "final_cluster", "major_labl", "major_label",
              "celltypes", "cell_type_leiden0.6", "leiden"]:
        if c in adata.obs.columns:
            return c
    raise KeyError(f"Couldn't find a cell-type column. Available: {list(adata.obs.columns)}")


def load_lr_db(lr_path):
    lr = pd.read_csv(lr_path)
    if not {"ligand", "receptor"}.issubset(lr.columns):
        raise ValueError("LR DB must contain columns: ligand, receptor")
    lr["ligand"] = lr["ligand"].astype(str).str.strip()
    lr["receptor"] = lr["receptor"].astype(str).str.strip()
    for c in LR_META_COLS:
        if c in lr.columns:
            lr[c] = lr[c].astype(str).str.strip()
        else:
            lr[c] = ""
    return lr


def filter_to_lr_genes(genes, lr_pairs):
    subs_l = lr_pairs["ligand"].astype(str).str.split("_")
    subs_r = lr_pairs["receptor"].astype(str).str.split("_")
    flat = [g for sub in pd.concat([subs_l, subs_r], ignore_index=True) for g in sub]
    lr_set = set(np.unique(np.asarray(flat, dtype=str)))
    return np.array([g in lr_set for g in genes], dtype=bool)


def filter_lr_pairs_by_gene_presence(expr_gene_set, lr_pairs):
    def present_all(cx: str) -> bool:
        return all(s in expr_gene_set for s in cx.split("_"))
    keep_mask = lr_pairs["ligand"].apply(present_all) & lr_pairs["receptor"].apply(present_all)
    return lr_pairs.loc[keep_mask].reset_index(drop=True)


def build_ct_index(cell_types_str):
    cts = np.array(sorted(pd.unique(cell_types_str)))
    ct_to_idx = {c: i for i, c in enumerate(cts)}
    ct_idx_per_cell = np.array([ct_to_idx[c] for c in cell_types_str], dtype=np.int32)
    n_cells_per_ct = np.bincount(ct_idx_per_cell, minlength=len(cts)).astype(np.int64)
    return cts, ct_to_idx, ct_idx_per_cell, n_cells_per_ct


def make_onehot(ct_idx_per_cell, n_ct):
    n_cells = ct_idx_per_cell.size
    return sparse.csr_matrix(
        (np.ones(n_cells, dtype=np.float32), (np.arange(n_cells, dtype=np.int32), ct_idx_per_cell)),
        shape=(n_cells, n_ct)
    )


def gene_ct_detection_stats(X_gxc, ct_idx_per_cell, n_ct, n_cells_per_ct, expr_thr, alpha):
    X_thr = X_gxc.tocsr(copy=True)
    if X_thr.nnz:
        keep = X_thr.data > float(expr_thr)
        X_thr.data = X_thr.data * keep
        X_thr.eliminate_zeros()
    B_thr = (X_gxc > float(expr_thr)).tocsr().astype(np.float32)
    G = make_onehot(ct_idx_per_cell, n_ct)
    sums = (X_thr @ G).toarray().astype(np.float32)
    counts = (B_thr @ G).toarray().astype(np.float32)
    denom = np.maximum(counts, 1.0)
    mean_pos = sums / denom
    pct_pos = counts / np.maximum(n_cells_per_ct.astype(np.float32), 1.0)[None, :]
    m_det = mean_pos * np.power(pct_pos, float(alpha), dtype=np.float32)
    return m_det.astype(np.float32), mean_pos.astype(np.float32), pct_pos.astype(np.float32)


def complex_mean_min(subunits_idx, m_gene_ct):
    return np.min(m_gene_ct[subunits_idx, :], axis=0).astype(np.float32)


def complex_pct_pos_min(subunits_idx, pct_pos_gene_ct):
    if len(subunits_idx) == 0:
        return np.zeros(pct_pos_gene_ct.shape[1], dtype=np.float32)
    return np.min(pct_pos_gene_ct[subunits_idx, :], axis=0).astype(np.float32)


def complex_coexpr_indices(B_coexpr_bool, subunits_idx):
    """Cells co-expressing ALL subunits (strict intersection). Used for 'strict' rule only."""
    if len(subunits_idx) == 0:
        return np.array([], dtype=np.int32)
    idx_lists = []
    for gi in subunits_idx:
        idx = B_coexpr_bool.getrow(gi).indices
        if idx.size == 0:
            return np.array([], dtype=np.int32)
        idx_lists.append(idx)
    idx_lists.sort(key=lambda a: a.size)
    inter = idx_lists[0]
    for arr in idx_lists[1:]:
        inter = np.intersect1d(inter, arr, assume_unique=True)
        if inter.size == 0:
            return np.array([], dtype=np.int32)
    return inter.astype(np.int32)


def abundance_from_counts(counts_ct, n_cells_total, n_cells_per_ct, mode):
    if mode == "global":
        return counts_ct.astype(np.float32) / float(n_cells_total)
    denom = np.maximum(n_cells_per_ct.astype(np.float32), 1.0)
    return counts_ct.astype(np.float32) / denom


def robust_z(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    med = np.nanmedian(x)
    mad = np.nanmedian(np.abs(x - med))
    scale = 1.4826 * mad
    if not np.isfinite(scale) or scale == 0:
        return np.zeros_like(x, dtype=float)
    return (x - med) / scale


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(1, n + 1))
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out


# ---------------------------
# CHANGE 5 helpers — evidence weighting
# ---------------------------
def parse_evidence_weights(s, defaults):
    """Parse 'tier1=0.5,tier2=0.8' into a dict; unspecified tiers fall back to defaults.

    All weights must lie in [0, 1]. Use the special key 'nan' for the
    missing-evidence tier (rows where evidence_strength is empty / 'nan' /
    'None').
    """
    weights = dict(defaults)
    if not s:
        return weights
    for tok in s.split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "=" not in tok:
            raise ValueError(f"Bad --evidence-weights token: {tok!r} (expected 'name=value')")
        k, v = tok.split("=", 1)
        try:
            w = float(v.strip())
        except ValueError as e:
            raise ValueError(f"Could not parse weight in token {tok!r}: {e}")
        if not (0.0 <= w <= 1.0):
            raise ValueError(f"Weight in token {tok!r} must be in [0, 1]; got {w}")
        weights[k.strip()] = w
    return weights


def compute_evidence_weights_vec(es_series, psd_series, weights, partial_bonus):
    """Vectorized per-edge evidence weight in (0, 1].

    Parameters
    ----------
    es_series : pd.Series
        evidence_strength column (after load_lr_db, this is a string column;
        missing values arrive as the literal string 'nan').
    psd_series : pd.Series or None
        partial_support_detail column. Treated as "has partial support" if
        the value is a non-empty string other than 'nan'/'none'.
    weights : dict
        Mapping tier_name -> weight in [0, 1]. Must include 'nan' as fallback.
    partial_bonus : float
        Additive bonus for rows with non-empty partial_support_detail. Capped
        so final weight does not exceed 1.0.
    """
    es_raw = es_series.fillna("").astype(str).str.strip()
    es_lower = es_raw.str.lower()
    mask_missing = es_raw.eq("") | es_lower.isin(["nan", "none"])
    keys = np.where(mask_missing.to_numpy(), "nan", es_raw.to_numpy())

    fallback = float(weights.get("nan", 1.0))
    # Tiny per-tier cache so we don't dict-lookup once per edge for huge tables.
    seen = {}
    out = np.empty(keys.shape[0], dtype=np.float64)
    for i, k in enumerate(keys):
        ks = str(k)
        w = seen.get(ks)
        if w is None:
            w = float(weights.get(ks, fallback))
            seen[ks] = w
        out[i] = w

    if partial_bonus and psd_series is not None:
        psd_raw = psd_series.fillna("").astype(str).str.strip()
        psd_lower = psd_raw.str.lower()
        has_partial = (~psd_raw.eq("")) & (~psd_lower.isin(["nan", "none"]))
        bonus = float(partial_bonus)
        out = np.where(has_partial.to_numpy(),
                       np.minimum(1.0, out + bonus),
                       out)
    return out


# ---------------------------
# CHANGE 6 helpers — in-loop spatial competition & reachability weighting (2B)
# ---------------------------
def _canon_ct(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", str(name).strip()).strip("_").lower()


def build_spatial_lookup(cts, lr_pairs, strategy, prior_ct_path, support_lr_path, prior_power, prior_floor):
    """Build per-(L, R) spatial weight matrices of shape (n_ct, n_ct) for 2B in-loop scoring."""
    n_ct = len(cts)
    ct_canon = [_canon_ct(c) for c in cts]
    floor = float(prior_floor)
    power = float(prior_power)

    mat_A = np.ones((n_ct, n_ct), dtype=np.float64)
    mat_contact = np.ones((n_ct, n_ct), dtype=np.float64)
    mat_secreted = np.ones((n_ct, n_ct), dtype=np.float64)
    mat_long = np.ones((n_ct, n_ct), dtype=np.float64)

    if prior_ct_path and os.path.exists(prior_ct_path):
        p_df = pd.read_csv(prior_ct_path)
        if not p_df.empty:
            p_df["_sk"] = p_df["source"].astype(str).map(_canon_ct)
            p_df["_tk"] = p_df["target"].astype(str).map(_canon_ct)
            p_df = p_df.drop_duplicates(subset=["_sk", "_tk"]).set_index(["_sk", "_tk"])
            for i, sk in enumerate(ct_canon):
                for j, tk in enumerate(ct_canon):
                    if i == j:
                        continue
                    if (sk, tk) in p_df.index:
                        row = p_df.loc[(sk, tk)]
                        mat_A[i, j] = float(row.get("prior_A", floor))
                        mat_contact[i, j] = float(row.get("prior_contact", floor))
                        mat_secreted[i, j] = float(row.get("prior_secreted", floor))
                        mat_long[i, j] = float(row.get("prior_longrange", 1.0))
                    else:
                        mat_A[i, j] = floor
                        mat_contact[i, j] = floor
                        mat_secreted[i, j] = floor
                        mat_long[i, j] = 1.0

    lr_lookup = {}
    if support_lr_path and os.path.exists(support_lr_path):
        s_df = pd.read_csv(support_lr_path)
        if not s_df.empty:
            for r in s_df.drop_duplicates(subset=["ligand", "receptor"]).itertuples(index=False):
                lr_lookup[(str(r.ligand), str(r.receptor))] = (
                    float(getattr(r, "spatial_lr_support_frac", 0.0)),
                    float(getattr(r, "spatial_lr_median_z", 0.0)),
                    float(getattr(r, "spatial_lr_weight", floor)),
                )

    pair_spatial_mat = {}
    pair_ct_mat = {}
    pair_lr_meta = {}

    # spatial_range (annotate_lr_range.py) gives every pair a range, including uncategorised ones;
    # without it the range follows annotation_primary_category and uncategorised pairs are secreted
    has_range = "spatial_range" in lr_pairs.columns
    range_col = "spatial_range" if has_range else "annotation_primary_category"
    for L, R, prim in lr_pairs[["ligand", "receptor", range_col]].drop_duplicates(subset=["ligand", "receptor"]).itertuples(index=False):
        cat = str(prim).strip()
        if has_range:
            is_intra = (cat == "intracellular")
            is_contact = (cat == "contact")
            is_long = (cat == "longrange")
            is_unknown = (cat == "unknown")
        else:
            is_intra = (cat == INTRACELLULAR_LABEL)
            is_contact = (cat in CONTACT_LABELS)
            is_long = (cat in LONGRANGE_LABELS)
            is_unknown = False

        if strategy == "A":
            ct_m = mat_A.copy()
        elif strategy in {"B", "BD"}:
            if is_unknown:
                # no range evidence: no proximity weight, the co-expression weight (D) still applies
                ct_m = np.ones((n_ct, n_ct), dtype=np.float64)
            else:
                ct_m = mat_long.copy() if is_long else (mat_contact.copy() if is_contact else mat_secreted.copy())
        else:
            ct_m = np.ones((n_ct, n_ct), dtype=np.float64)

        if is_intra:
            ct_m[:, :] = 1.0
        np.fill_diagonal(ct_m, 1.0)

        frac, z_med, w_lr = lr_lookup.get((str(L), str(R)), (0.0, 0.0, floor))
        if strategy in {"D", "BD"}:
            eff_w_lr = 1.0 if (is_intra or is_long) else w_lr
        else:
            eff_w_lr = 1.0

        comb = np.clip(np.power(np.clip(ct_m * eff_w_lr, 1e-12, 1.0), power), floor, 1.0)
        if is_intra:
            comb[:, :] = 1.0
        np.fill_diagonal(comb, 1.0)

        pair_spatial_mat[(str(L), str(R))] = comb
        pair_ct_mat[(str(L), str(R))] = ct_m
        pair_lr_meta[(str(L), str(R))] = (frac, z_med, eff_w_lr)

    return pair_spatial_mat, pair_ct_mat, pair_lr_meta


# ---------------------------
# Clamp + redistribute (unchanged from v3.2)
# ---------------------------
def cap_redistribute_ipf(f, row_gid, col_gid, supply_row, cap_col,
                         max_iter=30, tol=1e-6, damp=0.5,
                         max_row_scale=50.0, verbose=False):
    f = np.asarray(f, dtype=np.float64).copy()
    n_row = int(supply_row.size)
    n_col = int(cap_col.size)
    eps = 1e-30
    damp = float(np.clip(damp, 1e-6, 1.0))
    max_row_scale = float(max(1.0, max_row_scale))
    row_has = np.bincount(row_gid, minlength=n_row) > 0
    col_has = np.bincount(col_gid, minlength=n_col) > 0
    f[~np.isfinite(f)] = 0.0
    f[f < 0] = 0.0
    last_total = f.sum()
    sat_iters = 0
    max_overflow = np.nan
    max_deficit = np.nan
    for it in range(1, max_iter + 1):
        sat_iters = it
        inflow = np.bincount(col_gid, weights=f, minlength=n_col).astype(np.float64, copy=False)
        inflow_eff = inflow.copy()
        inflow_eff[~col_has] = 0.0
        over_mask = (inflow_eff > (cap_col * (1.0 + tol))) & (cap_col > 0)
        scale_col = np.ones(n_col, dtype=np.float64)
        scale_col[(cap_col <= 0) & col_has] = 0.0
        scale_col[over_mask] = cap_col[over_mask] / np.maximum(inflow_eff[over_mask], eps)
        f *= scale_col[col_gid]
        outflow = np.bincount(row_gid, weights=f, minlength=n_row).astype(np.float64, copy=False)
        outflow_eff = outflow.copy()
        outflow_eff[~row_has] = 0.0
        ratio = np.ones(n_row, dtype=np.float64)
        ok = row_has & (supply_row > 0) & (outflow_eff > 0)
        ratio[ok] = supply_row[ok] / np.maximum(outflow_eff[ok], eps)
        deficit = ratio > (1.0 + tol)
        ratio_clip = np.minimum(ratio, max_row_scale)
        row_scale = np.ones(n_row, dtype=np.float64)
        row_scale[deficit] = 1.0 + damp * (ratio_clip[deficit] - 1.0)
        f *= row_scale[row_gid]
        inflow2 = np.bincount(col_gid, weights=f, minlength=n_col).astype(np.float64, copy=False)
        outflow2 = np.bincount(row_gid, weights=f, minlength=n_row).astype(np.float64, copy=False)
        cap_safe = np.maximum(cap_col, eps)
        overflow_ratio = np.zeros(n_col, dtype=np.float64)
        mask_c = col_has & (cap_col > 0)
        overflow_ratio[mask_c] = np.maximum(0.0, (inflow2[mask_c] - cap_col[mask_c]) / cap_safe[mask_c])
        max_overflow = float(np.max(overflow_ratio[mask_c])) if np.any(mask_c) else 0.0
        supply_safe = np.maximum(supply_row, eps)
        deficit_ratio = np.zeros(n_row, dtype=np.float64)
        mask_r = row_has & (supply_row > 0)
        deficit_ratio[mask_r] = np.maximum(0.0, (supply_row[mask_r] - outflow2[mask_r]) / supply_safe[mask_r])
        max_deficit = float(np.max(deficit_ratio[mask_r])) if np.any(mask_r) else 0.0
        total = float(f.sum())
        rel_change = abs(total - last_total) / max(last_total, eps)
        last_total = total
        if verbose:
            print(f"    [sat it={it:02d}] total={total:.6g} max_overflow={max_overflow:.3g} "
                  f"max_row_def={max_deficit:.3g} rel_change={rel_change:.3g}")
        if (max_overflow <= tol) and (max_deficit <= tol) and (rel_change <= tol):
            break
    inflow = np.bincount(col_gid, weights=f, minlength=n_col).astype(np.float64, copy=False)
    over_mask = (inflow > cap_col) & (cap_col > 0) & col_has
    if np.any(over_mask):
        scale_col = np.ones(n_col, dtype=np.float64)
        scale_col[(cap_col <= 0) & col_has] = 0.0
        scale_col[over_mask] = cap_col[over_mask] / np.maximum(inflow[over_mask], eps)
        f *= scale_col[col_gid]
    diag = {"sat_iters": sat_iters, "sat_max_overflow": max_overflow,
            "sat_max_row_deficit": max_deficit, "sat_total_flow": float(f.sum())}
    return f, diag


# ---------------------------
# Main
# ---------------------------
def main():
    args = parse_args()

    in_path = os.path.abspath(args.input)
    lr_path = os.path.abspath(args.lr_db)
    out_base = os.path.abspath(args.out_dir)
    os.makedirs(out_base, exist_ok=True)
    stem = os.path.splitext(os.path.basename(in_path))[0]
    out_dir = os.path.join(out_base, stem + "_CCC_no_spatial")
    os.makedirs(out_dir, exist_ok=True)

    print(f"▶ Loading: {in_path}")
    adata = sc.read_h5ad(in_path)
    genes_all = ensure_gene_symbols(adata, args.gene_column)
    ln_layer, how = make_lognorm_layer(adata, counts_layer="counts", out_layer="lognorm",
                                       target_sum=args.target_sum)
    print(f"  Using layer: {ln_layer} ({how})")
    X = adata.layers[ln_layer]
    X_gxc = (X.T.tocsr().astype(np.float32) if sparse.issparse(X)
             else sparse.csr_matrix(np.asarray(X.T, dtype=np.float32)))
    n_cells_total = X_gxc.shape[1]
    print(f"  cells={n_cells_total:,} genes={X_gxc.shape[0]:,}")
    print(f"  Abundance mode: {args.abundance_mode}")
    print(f"  pct_pos floor (CHANGE 1): {args.pct_pos_floor:.2f}")
    print(f"  complex_abund_rule (CHANGE 2): {args.complex_abund_rule}")
    print(f"  autocrine/paracrine denominator split (CHANGE 3): enabled by default in v3.1")
    if args.disable_evidence_weighting:
        print(f"  evidence weighting (CHANGE 5): DISABLED")
    else:
        print(f"  evidence weighting (CHANGE 5): enabled "
              f"(partial_support_bonus=+{args.partial_support_bonus:.2f})")

    ct_col = resolve_celltype_col(adata, args.celltype_col)
    cell_types = adata.obs[ct_col].astype("category").astype(str).values
    cts, ct_to_idx, ct_idx_per_cell, n_cells_per_ct = build_ct_index(cell_types)
    n_ct = len(cts)
    p_ct = (n_cells_per_ct / float(n_cells_total)).astype(float)
    print(f"  CTs={n_ct}  ({', '.join(cts[:8])}{'...' if n_ct > 8 else ''})")

    print(f"▶ Loading LR DB: {lr_path}")
    lr_pairs = load_lr_db(lr_path)
    n_intra_db = int((lr_pairs["annotation_primary_category"] == INTRACELLULAR_LABEL).sum())
    print(f"  LR DB rows: {len(lr_pairs):,} (intracellular_signaling: {n_intra_db:,})")

    keep_lr = filter_to_lr_genes(genes_all, lr_pairs)
    if not keep_lr.any():
        pd.DataFrame().to_csv(os.path.join(out_dir, "original_scores_no_spatial.csv"), index=False)
        print("No LR genes present. Exiting.")
        return
    genes = genes_all[keep_lr]
    X_gxc = X_gxc[keep_lr, :]
    print(f"  After LR trim: genes={X_gxc.shape[0]:,}")

    print("▶ Detection-aware per-(gene,CT) stats (observed)…")
    m_det_obs, mean_pos_obs, pct_pos_obs = gene_ct_detection_stats(
        X_gxc, ct_idx_per_cell, n_ct, n_cells_per_ct,
        expr_thr=float(args.expr_threshold), alpha=float(args.pct_alpha),
    )

    keep_genes = (mean_pos_obs.max(axis=1) >= float(args.min_mean_expr))
    genes = genes[keep_genes]
    X_gxc = X_gxc[keep_genes, :]
    m_det_obs = m_det_obs[keep_genes, :]
    mean_pos_obs = mean_pos_obs[keep_genes, :]
    pct_pos_obs_kept = pct_pos_obs[keep_genes, :]

    if X_gxc.shape[0] == 0:
        pd.DataFrame().to_csv(os.path.join(out_dir, "original_scores_no_spatial.csv"), index=False)
        print("Genes after filter: 0. Exiting.")
        return
    print(f"▶ Genes after filter: {X_gxc.shape[0]:,}")

    expr_gene_set = set(genes.tolist())
    lr_pairs = filter_lr_pairs_by_gene_presence(expr_gene_set, lr_pairs)
    if lr_pairs.empty:
        pd.DataFrame().to_csv(os.path.join(out_dir, "original_scores_no_spatial.csv"), index=False)
        print("LR pairs after gene presence: 0. Exiting.")
        return
    print(f"▶ LR pairs after gene-presence filter: {len(lr_pairs):,}")

    gene_to_idx = {g: i for i, g in enumerate(genes)}
    B_coexpr = (X_gxc > float(args.coexpr_threshold)).tocsr().astype(np.bool_)

    lig_complexes = pd.unique(lr_pairs["ligand"])
    rec_complexes = pd.unique(lr_pairs["receptor"])
    all_complexes = np.unique(np.concatenate([lig_complexes, rec_complexes]))

    def complex_is_resolvable(cx: str) -> bool:
        try:
            for s in cx.split("_"):
                _ = gene_to_idx[s]
            return True
        except KeyError:
            return False

    allowed_complexes = [cx for cx in all_complexes if complex_is_resolvable(cx)]
    lr_pairs = lr_pairs[
        lr_pairs["ligand"].isin(allowed_complexes) & lr_pairs["receptor"].isin(allowed_complexes)
    ].reset_index(drop=True)
    if lr_pairs.empty:
        pd.DataFrame().to_csv(os.path.join(out_dir, "original_scores_no_spatial.csv"), index=False)
        print("LR pairs after resolvable complexes: 0. Exiting.")
        return
    n_intra_kept = int((lr_pairs["annotation_primary_category"] == INTRACELLULAR_LABEL).sum())
    print(f"▶ LR pairs after resolvable-complex filter: {len(lr_pairs):,} (intracellular: {n_intra_kept:,})")

    meta_lookup = (
        lr_pairs.drop_duplicates(subset=["ligand", "receptor"], keep="first")
                .set_index(["ligand", "receptor"])[LR_META_COLS]
    )

    partners = (
        lr_pairs.groupby("ligand")["receptor"]
        .apply(lambda s: sorted(pd.unique(s.astype(str))))
        .to_dict()
    )

    # ------------------------------------------------------------------
    # Precompute complex-level abundance variants + pct_pos
    # ------------------------------------------------------------------
    G = make_onehot(ct_idx_per_cell, n_ct)
    gene_coexpr_counts = (B_coexpr.astype(np.float32) @ G).toarray().astype(np.float32)

    cx_to_subidx = {}
    cx_nco_strict = {}
    cx_nco_min = {}
    cx_mean_obs = {}
    cx_abund_strict = {}
    cx_abund_min = {}
    cx_pct_pos = {}

    def prep_complex(cx: str):
        idxs = [gene_to_idx[s] for s in cx.split("_")]
        coidx = complex_coexpr_indices(B_coexpr, idxs)
        nco_s = int(coidx.size)
        if nco_s == 0:
            ab_s = np.zeros(n_ct, dtype=np.float32)
        else:
            counts_ct = np.bincount(ct_idx_per_cell[coidx], minlength=n_ct)
            ab_s = abundance_from_counts(counts_ct, n_cells_total, n_cells_per_ct, args.abundance_mode)
        sub_counts = gene_coexpr_counts[idxs, :]
        bottleneck_counts = np.min(sub_counts, axis=0).astype(np.int64)
        ab_m = abundance_from_counts(bottleneck_counts, n_cells_total, n_cells_per_ct, args.abundance_mode)
        nco_m = int(bottleneck_counts.sum())
        mean_vec = complex_mean_min(idxs, m_det_obs)
        pct_vec = complex_pct_pos_min(idxs, pct_pos_obs_kept)
        return cx, idxs, nco_s, nco_m, mean_vec, ab_s, ab_m, pct_vec

    print("▶ Precomputing complex subunits + mean/abundance(strict & min)/pct_pos…")
    prep = Parallel(n_jobs=args.jobs, backend="loky", verbose=5)(
        delayed(prep_complex)(cx) for cx in allowed_complexes
    )
    for cx, idxs, nco_s, nco_m, mean_vec, ab_s, ab_m, pct_vec in prep:
        cx_to_subidx[cx] = idxs
        cx_nco_strict[cx] = nco_s
        cx_nco_min[cx] = nco_m
        cx_mean_obs[cx] = mean_vec
        cx_abund_strict[cx] = ab_s
        cx_abund_min[cx] = ab_m
        cx_pct_pos[cx] = pct_vec

    if args.complex_abund_rule == "strict":
        cx_abund_used = cx_abund_strict
        cx_nco_used = cx_nco_strict
    else:
        cx_abund_used = cx_abund_min
        cx_nco_used = cx_nco_min

    ligands_used = sorted(pd.unique(lr_pairs["ligand"].astype(str)))
    receptors_used = sorted(pd.unique(lr_pairs["receptor"].astype(str)))
    n_lig = len(ligands_used)
    n_rec = len(receptors_used)
    lig_to_code = {L: i for i, L in enumerate(ligands_used)}
    rec_to_code = {R: i for i, R in enumerate(receptors_used)}
    lig_partner_codes = []
    for L in ligands_used:
        recs = partners.get(L, [])
        lig_partner_codes.append(np.array([rec_to_code[r] for r in recs if r in rec_to_code], dtype=np.int32))

    supply_obs = {L: (cx_mean_obs[L] * cx_abund_used[L]).astype(np.float32) for L in ligands_used}
    demand_obs = {R: (cx_mean_obs[R] * cx_abund_used[R]).astype(np.float32) for R in receptors_used}
    demand_sum_obs = {R: float(demand_obs[R].sum()) for R in receptors_used}

    denom_obs = {L: float(sum(demand_sum_obs.get(R, 0.0) for R in partners.get(L, []))) for L in ligands_used}

    auto_denom_obs_vec = {}
    for L in ligands_used:
        acc = np.zeros(n_ct, dtype=np.float64)
        for R in partners.get(L, []):
            if R in demand_obs:
                acc += demand_obs[R].astype(np.float64)
        auto_denom_obs_vec[L] = acc.astype(np.float32)

    denom_obs_vec_intra = auto_denom_obs_vec

    use_spatial = (args.spatial_strategy != "none")
    pair_spatial_mat = {}
    pair_ct_mat = {}
    pair_lr_meta = {}
    para_denom_spatial_obs = {}
    if use_spatial:
        print(f"▶ Spatial in-loop weighting (CHANGE 6, 2B): strategy={args.spatial_strategy} "
              f"power={args.spatial_prior_power:.2f} floor={args.spatial_prior_floor:.3f}")
        pair_spatial_mat, pair_ct_mat, pair_lr_meta = build_spatial_lookup(
            cts=cts,
            lr_pairs=lr_pairs,
            strategy=args.spatial_strategy,
            prior_ct_path=args.spatial_prior_ct,
            support_lr_path=args.spatial_support_lr,
            prior_power=args.spatial_prior_power,
            prior_floor=args.spatial_prior_floor,
        )
        for L in ligands_used:
            p_vec = np.zeros(n_ct, dtype=np.float64)
            for R_p in partners.get(L, []):
                if R_p not in demand_obs:
                    continue
                P_mat_p = pair_spatial_mat.get((L, R_p), np.ones((n_ct, n_ct), dtype=np.float64)).copy()
                np.fill_diagonal(P_mat_p, 0.0)
                p_vec += P_mat_p @ demand_obs[R_p].astype(np.float64)
            para_denom_spatial_obs[L] = p_vec

    # ------------------------------------------------------------------
    # Observed scoring (unchanged from v3.2 unless use_spatial is enabled)
    # ------------------------------------------------------------------
    print("▶ Scoring observed CCC (per-source competition, v3.1 rules)…")
    t0 = time.time()
    chunks = []
    n_edges_built = 0
    n_edges_dropped_pctpos = 0
    pct_pos_floor = float(args.pct_pos_floor)

    for L, R, prim in lr_pairs[["ligand", "receptor", "annotation_primary_category"]].itertuples(index=False):
        is_intra = (str(prim) == INTRACELLULAR_LABEL)
        S = supply_obs[L]
        D = demand_obs[R]
        if not (S.any() and D.any()):
            continue

        pct_L = cx_pct_pos[L]
        pct_R = cx_pct_pos[R]

        if is_intra:
            denom_vec_t = denom_obs_vec_intra.get(L, np.zeros(n_ct, dtype=np.float32))
            diag_pot = (S * D).astype(np.float64)
            with np.errstate(divide="ignore", invalid="ignore"):
                diag_comp = np.where(denom_vec_t > 0, diag_pot / np.asarray(denom_vec_t, dtype=np.float64), 0.0)
            nz = np.where(diag_comp > 0)[0]
            if nz.size == 0:
                continue
            src_idx = nz.astype(np.int64)
            trg_idx = nz.astype(np.int64)
            comp_scores = diag_comp[nz]
            pot_scores = diag_pot[nz]
            denom_values = np.asarray(denom_vec_t, dtype=np.float64)[nz]
            is_auto_edge = np.ones(nz.size, dtype=bool)
            scope_arr = np.full(nz.size, "per_source_within_ct", dtype=object)
        else:
            pot_mat = np.outer(S, D).astype(np.float32)
            denom_total = denom_obs.get(L, 0.0)
            if denom_total <= 0:
                continue
            auto_vec = auto_denom_obs_vec.get(L, np.zeros(n_ct, dtype=np.float32)).astype(np.float64)
            if use_spatial:
                P_mat = pair_spatial_mat.get((L, R), np.ones((n_ct, n_ct), dtype=np.float64))
                pot_mat_eff = pot_mat.astype(np.float64) * P_mat
                para_vec = para_denom_spatial_obs.get(L, np.zeros(n_ct, dtype=np.float64))
            else:
                pot_mat_eff = pot_mat.astype(np.float64)
                para_vec = float(denom_total) - auto_vec

            comp_mat = np.zeros_like(pot_mat, dtype=np.float64)
            denom_mat = np.zeros_like(pot_mat, dtype=np.float64)
            for s in range(n_ct):
                a = auto_vec[s]
                p = para_vec[s]
                if a > 0:
                    comp_mat[s, s] = float(pot_mat_eff[s, s]) / a
                    denom_mat[s, s] = a
                if p > 0:
                    off = np.arange(n_ct) != s
                    comp_mat[s, off] = pot_mat_eff[s, off] / p
                    denom_mat[s, off] = p

            src_idx, trg_idx = np.where(comp_mat > 0)
            if src_idx.size == 0:
                continue
            comp_scores = comp_mat[src_idx, trg_idx]
            pot_scores = pot_mat_eff[src_idx, trg_idx].astype(np.float64) if use_spatial else pot_mat[src_idx, trg_idx].astype(np.float64)
            denom_values = denom_mat[src_idx, trg_idx]
            is_auto_edge = (src_idx == trg_idx)
            scope_arr = np.where(is_auto_edge, "per_source_autocrine", "per_source_paracrine").astype(object)

        pct_pos_lig_edge = pct_L[src_idx]
        pct_pos_rec_edge = pct_R[trg_idx]
        n_edges_built += int(src_idx.size)
        keep = (pct_pos_lig_edge >= pct_pos_floor) & (pct_pos_rec_edge >= pct_pos_floor)
        n_edges_dropped_pctpos += int((~keep).sum())
        if not keep.any():
            continue
        src_idx = src_idx[keep]; trg_idx = trg_idx[keep]
        comp_scores = comp_scores[keep]; pot_scores = pot_scores[keep]
        denom_values = denom_values[keep]
        pct_pos_lig_edge = pct_pos_lig_edge[keep]
        pct_pos_rec_edge = pct_pos_rec_edge[keep]
        is_auto_edge = is_auto_edge[keep]
        scope_arr = scope_arr[keep]

        chunks.append(pd.DataFrame({
            "source": cts[src_idx],
            "target": cts[trg_idx],
            "ligand": L,
            "receptor": R,
            "mean_lig_expr": cx_mean_obs[L][src_idx],
            "mean_rec_expr": cx_mean_obs[R][trg_idx],
            "lig_abundance": cx_abund_used[L][src_idx],
            "rec_abundance": cx_abund_used[R][trg_idx],
            "lig_abundance_strict": cx_abund_strict[L][src_idx],
            "rec_abundance_strict": cx_abund_strict[R][trg_idx],
            "pct_pos_lig_src": pct_pos_lig_edge,
            "pct_pos_rec_trg": pct_pos_rec_edge,
            "denom_ligand": denom_values,
            "score_potential": pot_scores,
            "score": comp_scores,
            "log_score": np.log1p(comp_scores),
            "abundance_mode": args.abundance_mode,
            "complex_abund_rule": args.complex_abund_rule,
            "competition_scope": scope_arr,
            "is_intracellular": bool(is_intra),
            "is_autocrine": is_auto_edge,
            "src_idx": src_idx.astype(np.int16),
            "trg_idx": trg_idx.astype(np.int16),
            "lig_code": np.int32(lig_to_code[L]),
            "rec_code": np.int32(rec_to_code[R]),
        }))

    original = pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame()
    print(f"  Built observed table (rows={len(original):,})  ⏱ {time.time() - t0:.1f}s")
    print(f"  pct_pos filter (>= {pct_pos_floor:.2f}): kept {len(original):,}/{n_edges_built:,} "
          f"edges (dropped {n_edges_dropped_pctpos:,})")

    orig_path = os.path.join(out_dir, "original_scores_no_spatial.csv")
    if original.empty:
        pd.DataFrame().to_csv(orig_path, index=False)
        print("✅ Done (no rows).")
        return

    # Attach LR metadata (now includes partial_support_detail per CHANGE 5)
    original = original.merge(meta_lookup.reset_index(), on=["ligand", "receptor"],
                              how="left", validate="many_to_one")
    for c in LR_META_COLS:
        if c in original.columns:
            original[c] = original[c].fillna("")

    # ------------------------------------------------------------------
    # Receptor saturation — separate pools (unchanged from v3.2)
    # ------------------------------------------------------------------
    sat_diag_by_pool = {}
    if args.receptor_saturation:
        print("▶ Receptor saturation with SEPARATE pools (secreted vs intracellular)…")
        cap_mult = float(args.receptor_cap_mult)
        original["score_base"] = original["score"].astype(np.float64)
        original["log_score_base"] = original["log_score"].astype(np.float64)

        sidx_all = original["src_idx"].to_numpy(dtype=np.int32)
        tidx_all = original["trg_idx"].to_numpy(dtype=np.int32)
        lig_code_all = original["lig_code"].to_numpy(dtype=np.int32)
        rec_code_all = original["rec_code"].to_numpy(dtype=np.int32)
        is_intra_all = original["is_intracellular"].to_numpy(dtype=bool)

        mean_lig_all = original["mean_lig_expr"].astype(np.float64).to_numpy()
        lig_ab_all = original["lig_abundance"].astype(np.float64).to_numpy()
        mean_rec_all = original["mean_rec_expr"].astype(np.float64).to_numpy()
        rec_ab_all = original["rec_abundance"].astype(np.float64).to_numpy()

        supply_edge_all = mean_lig_all * lig_ab_all
        cap_edge_all = cap_mult * (mean_rec_all * rec_ab_all)

        score_base_np = original["score_base"].to_numpy(dtype=np.float64)
        f_sat_all = score_base_np.copy()
        inflow_pre_edge = np.zeros(len(original), dtype=np.float64)
        inflow_post_edge = np.zeros(len(original), dtype=np.float64)
        outflow_post_edge = np.zeros(len(original), dtype=np.float64)
        supply_row_edge = np.zeros(len(original), dtype=np.float64)

        sat_iters_edge = np.zeros(len(original), dtype=np.int64)
        sat_max_overflow_edge = np.full(len(original), np.nan, dtype=np.float64)
        sat_max_row_deficit_edge = np.full(len(original), np.nan, dtype=np.float64)

        for pool_name, pool_mask in [("secreted", ~is_intra_all), ("intracellular", is_intra_all)]:
            if not pool_mask.any():
                print(f"  [{pool_name}] no edges in this pool — skipping")
                continue
            idx_in = np.where(pool_mask)[0]
            n_in = idx_in.size

            row_key_p = sidx_all[idx_in].astype(np.int64) * np.int64(n_lig) + lig_code_all[idx_in].astype(np.int64)
            col_key_p = tidx_all[idx_in].astype(np.int64) * np.int64(n_rec) + rec_code_all[idx_in].astype(np.int64)
            uniq_row_p, row_gid_p = np.unique(row_key_p, return_inverse=True)
            uniq_col_p, col_gid_p = np.unique(col_key_p, return_inverse=True)
            row_gid_p = row_gid_p.astype(np.int32, copy=False)
            col_gid_p = col_gid_p.astype(np.int32, copy=False)

            row_sum_p = np.bincount(row_gid_p, weights=supply_edge_all[idx_in])
            row_cnt_p = np.bincount(row_gid_p)
            supply_row_p = np.divide(row_sum_p, np.maximum(row_cnt_p, 1),
                                     out=np.zeros_like(row_sum_p), where=row_cnt_p > 0)
            col_sum_p = np.bincount(col_gid_p, weights=cap_edge_all[idx_in])
            col_cnt_p = np.bincount(col_gid_p)
            cap_col_p = np.divide(col_sum_p, np.maximum(col_cnt_p, 1),
                                  out=np.zeros_like(col_sum_p), where=col_cnt_p > 0)

            inflow_pre_p = np.bincount(col_gid_p, weights=score_base_np[idx_in],
                                       minlength=cap_col_p.size).astype(np.float64)
            inflow_pre_edge[idx_in] = inflow_pre_p[col_gid_p]

            f_sub = score_base_np[idx_in].copy()
            f_sub_out, diag = cap_redistribute_ipf(
                f=f_sub, row_gid=row_gid_p, col_gid=col_gid_p,
                supply_row=supply_row_p, cap_col=cap_col_p,
                max_iter=int(args.sat_max_iter), tol=float(args.sat_tol),
                damp=float(args.sat_damp), max_row_scale=float(args.sat_max_row_scale),
                verbose=bool(args.sat_verbose),
            )
            f_sat_all[idx_in] = f_sub_out
            sat_diag_by_pool[pool_name] = diag

            inflow_post_p = np.bincount(col_gid_p, weights=f_sub_out,
                                        minlength=cap_col_p.size).astype(np.float64)
            outflow_post_p = np.bincount(row_gid_p, weights=f_sub_out,
                                         minlength=supply_row_p.size).astype(np.float64)
            inflow_post_edge[idx_in] = inflow_post_p[col_gid_p]
            outflow_post_edge[idx_in] = outflow_post_p[row_gid_p]
            supply_row_edge[idx_in] = supply_row_p[row_gid_p]

            sat_iters_edge[idx_in] = int(diag.get("sat_iters", 0))
            sat_max_overflow_edge[idx_in] = float(diag.get("sat_max_overflow", np.nan))
            sat_max_row_deficit_edge[idx_in] = float(diag.get("sat_max_row_deficit", np.nan))

            print(f"  [{pool_name}] edges={n_in} rows={supply_row_p.size} cols={cap_col_p.size} "
                  f"iters={diag['sat_iters']} max_overflow={diag['sat_max_overflow']:.3g} "
                  f"max_row_def={diag['sat_max_row_deficit']:.3g}")

        original["score"] = f_sat_all
        original["log_score"] = np.log1p(f_sat_all)

        original["receptor_cap_edge"] = cap_edge_all
        original["receptor_inflow_pre"] = inflow_pre_edge
        original["receptor_inflow_post"] = inflow_post_edge
        original["row_supply_edge"] = supply_row_edge
        original["row_outflow_post"] = outflow_post_edge
        original["row_unallocated_edge"] = np.maximum(0.0, supply_row_edge - outflow_post_edge)

        original["sat_pool"] = np.where(is_intra_all, "intracellular", "secreted")

        original["sat_iters"] = sat_iters_edge
        original["sat_max_overflow"] = sat_max_overflow_edge
        original["sat_max_row_deficit"] = sat_max_row_deficit_edge

    # ------------------------------------------------------------------
    # CHANGE 5 — evidence-tier weighting
    # Applied AFTER saturation, BEFORE legacy z_score / robust_z / rank_pct
    # so that ranking-based filters naturally penalize weak-evidence edges.
    # The permutation null below uses score_unweighted, NOT score, so
    # q_perm_norm remains a clean significance test on the biological model.
    # ------------------------------------------------------------------
    if args.disable_evidence_weighting:
        weights = {k: 1.0 for k in DEFAULT_EVIDENCE_WEIGHTS}
        partial_bonus = 0.0
        print("▶ Evidence weighting DISABLED — all evidence_weight = 1.0")
    else:
        try:
            weights = parse_evidence_weights(args.evidence_weights, DEFAULT_EVIDENCE_WEIGHTS)
        except ValueError as e:
            raise SystemExit(f"--evidence-weights parse error: {e}")
        partial_bonus = float(args.partial_support_bonus)
        print("▶ Evidence-tier weights (CHANGE 5):")
        for k, v in sorted(weights.items()):
            print(f"    {k:<24} {v:.2f}")
        print(f"    partial_support_bonus    +{partial_bonus:.2f}  (capped at 1.0)")

    psd_series = original["partial_support_detail"] if "partial_support_detail" in original.columns else None
    ev_weight = compute_evidence_weights_vec(
        es_series=original["evidence_strength"],
        psd_series=psd_series,
        weights=weights,
        partial_bonus=partial_bonus,
    )
    original["evidence_weight"] = ev_weight
    original["score_unweighted"] = original["score"].astype(np.float64).to_numpy()
    weighted_score = original["score_unweighted"].to_numpy(dtype=np.float64) * ev_weight

    # CHANGE 6 (2B): post-saturation spatial reachability multiplier
    # Ensures single-receiver or all-distant pairs do not cancel out in the competition share
    pass_support_mask = np.ones(len(original), dtype=bool)
    if use_spatial:
        s_arr = original["src_idx"].to_numpy(dtype=np.int32)
        t_arr = original["trg_idx"].to_numpy(dtype=np.int32)
        l_arr = original["ligand"].astype(str).to_numpy()
        r_arr = original["receptor"].astype(str).to_numpy()
        sp_w = np.ones(len(original), dtype=np.float64)
        sp_ct = np.ones(len(original), dtype=np.float64)
        sp_lr_frac = np.zeros(len(original), dtype=np.float64)
        sp_lr_z = np.zeros(len(original), dtype=np.float64)
        sp_lr_w = np.ones(len(original), dtype=np.float64)
        for idx_e in range(len(original)):
            key_lr = (l_arr[idx_e], r_arr[idx_e])
            s_i = s_arr[idx_e]
            t_i = t_arr[idx_e]
            if key_lr in pair_spatial_mat:
                sp_w[idx_e] = pair_spatial_mat[key_lr][s_i, t_i]
                sp_ct[idx_e] = pair_ct_mat[key_lr][s_i, t_i]
                frac_e, z_e, w_lr_e = pair_lr_meta[key_lr]
                sp_lr_frac[idx_e] = frac_e
                sp_lr_z[idx_e] = z_e
                sp_lr_w[idx_e] = 1.0 if (s_i == t_i) else w_lr_e
        original["spatial_strategy"] = args.spatial_strategy
        original["spatial_ct_prior"] = sp_ct
        original["spatial_lr_support_frac"] = sp_lr_frac
        original["spatial_lr_median_z"] = sp_lr_z
        original["spatial_lr_weight"] = sp_lr_w
        original["spatial_weight"] = sp_w
        weighted_score = weighted_score * sp_w
        if float(args.spatial_min_support) > 0 and args.spatial_strategy in {"D", "BD"}:
            cats_arr = original["annotation_primary_category"].fillna("").astype(str).to_numpy()
            exempt = (
                original["is_autocrine"].to_numpy(dtype=bool)
                | original["is_intracellular"].to_numpy(dtype=bool)
                | np.isin(cats_arr, list(LONGRANGE_LABELS))
            )
            pass_support_mask = exempt | (sp_lr_frac >= float(args.spatial_min_support))

    original["score"] = weighted_score
    original["log_score"] = np.log1p(weighted_score)

    n = len(original)
    n_full = int(np.isclose(ev_weight, 1.0).sum())
    n_zero = int((ev_weight <= 0).sum())
    print(f"  evidence_weight summary: n_edges={n:,}  full_weight (=1.0): {n_full:,}  "
          f"zero_weight: {n_zero:,}  median: {float(np.median(ev_weight)):.3f}")
    # Per-tier breakdown so the user can verify the mapping landed correctly.
    if not args.disable_evidence_weighting:
        breakdown = (
            original.assign(_ev_w=ev_weight)
                    .groupby(original["evidence_strength"].fillna("").replace({"": "(empty)", "nan": "(empty)"}))
                    .agg(n_edges=("_ev_w", "size"),
                         weight=("_ev_w", "median"))
                    .sort_values("n_edges", ascending=False)
        )
        print("  Per-tier edge counts and applied (median) weight:")
        for tier, row in breakdown.iterrows():
            print(f"    {str(tier):<28} n={int(row['n_edges']):>7,}   w={row['weight']:.2f}")

    # Legacy + comparability — now computed on the WEIGHTED score
    original["z_score"] = zscore(original["score"].astype(float), nan_policy="omit")
    original["robust_z_logscore"] = robust_z(original["log_score"].to_numpy(dtype=float))
    original["rank_pct_logscore"] = original["log_score"].rank(pct=True, ascending=True).astype(float)

    sig_z = original.loc[(original["z_score"] >= float(args.z_threshold)) & pass_support_mask].copy()
    sig_path = os.path.join(out_dir, f"CCI_significant_no_spatial_zscore_{args.z_threshold}.csv")
    sig_z.drop(columns=["src_idx", "trg_idx"], errors="ignore").to_csv(sig_path, index=False)
    print(f"  Saved: {sig_path}  (rows={len(sig_z):,})")

    # ------------------------------------------------------------------
    # Permutation null (unchanged structure; uses score_unweighted as obs)
    # ------------------------------------------------------------------
    if int(args.n_perm) > 0:
        n_perm = int(args.n_perm)
        rng = np.random.default_rng(int(args.perm_seed))
        q_thr = float(args.q_threshold)
        rank_min = float(args.rank_pct_min)
        print(f"▶ Permutation test: n_perm={n_perm} seed={args.perm_seed}")
        if args.receptor_saturation:
            print("  Null is computed on SATURATED (clamp+redistribute) scores.")
        print(f"  CHANGE 5: null compares OBS(unweighted post-saturation) vs PERM(unweighted),")
        print(f"            so the evidence weight does NOT affect q_perm_norm.")
        print(f"  High-confidence: q_perm_norm <= {q_thr} AND rank_pct_logscore >= {rank_min}")

        sidx = original["src_idx"].to_numpy(dtype=np.int32)
        tidx = original["trg_idx"].to_numpy(dtype=np.int32)
        lig_code_edge = original["lig_code"].to_numpy(dtype=np.int32)
        rec_code_edge = original["rec_code"].to_numpy(dtype=np.int32)
        is_intra_edge = original["is_intracellular"].to_numpy(dtype=bool)
        is_auto_edge = original["is_autocrine"].to_numpy(dtype=bool)
        n_edges = len(original)

        # Precompute spatial competition arrays for permutation loop if use_spatial is True
        if use_spatial:
            P_comp_edge = np.where(is_intra_edge | is_auto_edge, 1.0, original["spatial_weight"].to_numpy(dtype=np.float64))
            W_para_by_lig = []
            for iL, L_name in enumerate(ligands_used):
                pcs = lig_partner_codes[iL]
                if pcs.size == 0:
                    W_para_by_lig.append(np.zeros((0, n_ct, n_ct), dtype=np.float64))
                else:
                    mats = []
                    for r_code in pcs:
                        R_name = receptors_used[int(r_code)]
                        m_lr = pair_spatial_mat.get((L_name, R_name), np.ones((n_ct, n_ct), dtype=np.float64)).copy()
                        np.fill_diagonal(m_lr, 0.0)
                        mats.append(m_lr)
                    W_para_by_lig.append(np.stack(mats, axis=0))

        row_key = sidx.astype(np.int64) * np.int64(n_lig) + lig_code_edge.astype(np.int64)
        col_key = tidx.astype(np.int64) * np.int64(n_rec) + rec_code_edge.astype(np.int64)
        uniq_row, row_gid = np.unique(row_key, return_inverse=True)
        uniq_col, col_gid = np.unique(col_key, return_inverse=True)
        row_gid = row_gid.astype(np.int32, copy=False)
        col_gid = col_gid.astype(np.int32, copy=False)
        row_src = (uniq_row // np.int64(n_lig)).astype(np.int32)
        row_lig = (uniq_row % np.int64(n_lig)).astype(np.int32)
        col_trg = (uniq_col // np.int64(n_rec)).astype(np.int32)
        col_rec = (uniq_col % np.int64(n_rec)).astype(np.int32)

        mean_perm = np.zeros(n_edges, dtype=np.float64)
        M2_perm = np.zeros(n_edges, dtype=np.float64)
        cap_mult = float(args.receptor_cap_mult)

        for b in range(n_perm):
            ct_idx_perm = rng.permutation(ct_idx_per_cell)
            m_det_perm, _, pct_pos_perm = gene_ct_detection_stats(
                X_gxc, ct_idx_perm, n_ct, n_cells_per_ct,
                expr_thr=float(args.expr_threshold), alpha=float(args.pct_alpha),
            )

            mean_lig = np.vstack([complex_mean_min(cx_to_subidx[L], m_det_perm)
                                  for L in ligands_used]).astype(np.float64)
            mean_rec = np.vstack([complex_mean_min(cx_to_subidx[R], m_det_perm)
                                  for R in receptors_used]).astype(np.float64)
            pct_pos_lig_mat = np.vstack([complex_pct_pos_min(cx_to_subidx[L], pct_pos_perm)
                                         for L in ligands_used]).astype(np.float64)
            pct_pos_rec_mat = np.vstack([complex_pct_pos_min(cx_to_subidx[R], pct_pos_perm)
                                         for R in receptors_used]).astype(np.float64)

            abund_lig = np.zeros((n_lig, n_ct), dtype=np.float64)
            for iL, L in enumerate(ligands_used):
                nco = int(cx_nco_used[L])
                if nco <= 0:
                    continue
                counts_ct = rng.multinomial(nco, p_ct)
                abund_lig[iL, :] = abundance_from_counts(counts_ct, n_cells_total,
                                                        n_cells_per_ct, args.abundance_mode).astype(np.float64)
            abund_rec = np.zeros((n_rec, n_ct), dtype=np.float64)
            for iR, R in enumerate(receptors_used):
                nco = int(cx_nco_used[R])
                if nco <= 0:
                    continue
                counts_ct = rng.multinomial(nco, p_ct)
                abund_rec[iR, :] = abundance_from_counts(counts_ct, n_cells_total,
                                                        n_cells_per_ct, args.abundance_mode).astype(np.float64)

            supply_mat = mean_lig * abund_lig
            demand_mat = mean_rec * abund_rec
            demand_sum = demand_mat.sum(axis=1)

            denom_vec = np.zeros(n_lig, dtype=np.float64)
            denom_mat_LT = np.zeros((n_lig, n_ct), dtype=np.float64)
            para_denom_mat_LT = np.zeros((n_lig, n_ct), dtype=np.float64) if use_spatial else None
            for iL in range(n_lig):
                pcs = lig_partner_codes[iL]
                if pcs.size == 0:
                    continue
                denom_vec[iL] = float(demand_sum[pcs].sum())
                denom_mat_LT[iL, :] = demand_mat[pcs, :].sum(axis=0)
                if use_spatial:
                    para_denom_mat_LT[iL, :] = np.einsum("pst,pt->s", W_para_by_lig[iL], demand_mat[pcs, :])

            S_edge = supply_mat[lig_code_edge, sidx]
            D_edge = demand_mat[rec_code_edge, tidx]

            auto_denom_edge = denom_mat_LT[lig_code_edge, sidx]
            if use_spatial:
                para_denom_edge = para_denom_mat_LT[lig_code_edge, sidx]
            else:
                total_denom_edge = denom_vec[lig_code_edge]
                para_denom_edge = total_denom_edge - auto_denom_edge
            intra_denom_edge = denom_mat_LT[lig_code_edge, tidx]

            denom_edge = np.where(is_intra_edge,
                                  intra_denom_edge,
                                  np.where(is_auto_edge, auto_denom_edge, para_denom_edge))

            x = np.zeros(n_edges, dtype=np.float64)
            ok = (denom_edge > 0) & (S_edge > 0) & (D_edge > 0) & np.isfinite(denom_edge)
            if use_spatial:
                x[ok] = (S_edge[ok] * D_edge[ok] * P_comp_edge[ok]) / denom_edge[ok]
            else:
                x[ok] = (S_edge[ok] * D_edge[ok]) / denom_edge[ok]

            pct_lig_edge = pct_pos_lig_mat[lig_code_edge, sidx]
            pct_rec_edge = pct_pos_rec_mat[rec_code_edge, tidx]
            x[(pct_lig_edge < pct_pos_floor) | (pct_rec_edge < pct_pos_floor)] = 0.0

            if args.receptor_saturation:
                for pool_mask in [~is_intra_edge, is_intra_edge]:
                    if not pool_mask.any():
                        continue
                    idx_in = np.where(pool_mask)[0]
                    rk_p = sidx[idx_in].astype(np.int64) * np.int64(n_lig) + lig_code_edge[idx_in].astype(np.int64)
                    ck_p = tidx[idx_in].astype(np.int64) * np.int64(n_rec) + rec_code_edge[idx_in].astype(np.int64)
                    u_r_p, rg_p = np.unique(rk_p, return_inverse=True); rg_p = rg_p.astype(np.int32)
                    u_c_p, cg_p = np.unique(ck_p, return_inverse=True); cg_p = cg_p.astype(np.int32)
                    rs_src_p = (u_r_p // np.int64(n_lig)).astype(np.int32)
                    rs_lig_p = (u_r_p % np.int64(n_lig)).astype(np.int32)
                    cs_trg_p = (u_c_p // np.int64(n_rec)).astype(np.int32)
                    cs_rec_p = (u_c_p % np.int64(n_rec)).astype(np.int32)
                    supply_row_perm = supply_mat[rs_lig_p, rs_src_p].astype(np.float64, copy=False)
                    cap_col_perm = (cap_mult * demand_mat[cs_rec_p, cs_trg_p]).astype(np.float64, copy=False)
                    x_sub, _ = cap_redistribute_ipf(
                        f=x[idx_in], row_gid=rg_p, col_gid=cg_p,
                        supply_row=supply_row_perm, cap_col=cap_col_perm,
                        max_iter=int(args.sat_max_iter), tol=float(args.sat_tol),
                        damp=float(args.sat_damp), max_row_scale=float(args.sat_max_row_scale),
                        verbose=False,
                    )
                    x[idx_in] = x_sub

            # NB: x is unweighted (no evidence multiplier applied) — this is
            # intentional. The observed counterpart compared against this null
            # is `score_unweighted`, not `score`. (CHANGE 5)
            delta = x - mean_perm
            mean_perm += delta / float(b + 1)
            delta2 = x - mean_perm
            M2_perm += delta * delta2
            if (b + 1) % max(1, n_perm // 10) == 0:
                print(f"  perm {b + 1}/{n_perm}")

        var = M2_perm / max(1, (n_perm - 1))
        sd = np.sqrt(var) + 1e-12
        # CHANGE 5: compare against the UNWEIGHTED post-saturation score so the
        # null stays a clean significance test on the biological model.
        obs = original["score_unweighted"].to_numpy(dtype=np.float64)
        z_perm = (obs - mean_perm) / sd
        logp = norm.logsf(z_perm)
        p = np.clip(np.exp(np.clip(logp, -700, None)), 1e-300, 1.0)
        q = bh_fdr(p)

        original["mean_perm"] = mean_perm
        original["sd_perm"] = sd
        original["z_perm"] = z_perm
        original["logp_perm_norm"] = logp
        original["p_perm_norm"] = p
        original["q_perm_norm"] = q

        sig = original.loc[(original["q_perm_norm"] <= q_thr) & pass_support_mask].copy()
        sig_path = os.path.join(out_dir, f"CCI_significant_no_spatial_permNorm_q_{q_thr}.csv")
        sig.drop(columns=["src_idx", "trg_idx"], errors="ignore").to_csv(sig_path, index=False)
        print(f"  Saved: {sig_path}  (rows={len(sig):,})")

        high = sig.loc[sig["rank_pct_logscore"] >= rank_min].copy()
        high_path = os.path.join(out_dir, f"CCI_highconf_permNorm_q_{q_thr}__rankpct_{rank_min}.csv")
        high.drop(columns=["src_idx", "trg_idx"], errors="ignore").to_csv(high_path, index=False)
        print(f"  Saved: {high_path}  (rows={len(high):,})")

    original.drop(columns=["src_idx", "trg_idx"], errors="ignore").to_csv(orig_path, index=False)
    print(f"  Saved: {orig_path}  (rows={len(original):,})")
    print("✅ Done.")


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
    main()