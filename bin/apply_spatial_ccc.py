#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
apply_spatial_ccc.py
====================

Applies spatial communication priors (Strategy A, Strategy B) and/or spot-level
ligand-receptor co-expression support (Strategy D) to the CCC tables produced by
`00_ccc_heart_3.py` (Design Choice 2A: Post-CCC reweighting/filtering).

Preserves the exact output directory and file naming contract expected by
`01.01_receptors_activity.py` and downstream modules.
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import shutil
import numpy as np
import pandas as pd
from scipy.stats import zscore


CONTACT_CATEGORIES = {
    "cell_cell_contact",
    "ecm_receptor",
    "other_nonclassical_protein_receptor",
}
LONGRANGE_CATEGORIES = {
    "hormone_receptor",
    "neurotransmitter_receptor",
}
INTRACELLULAR_CATEGORY = "intracellular_signaling"


def canon_ct(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", str(name).strip()).strip("_").lower()


def robust_z(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return x
    med = np.nanmedian(x)
    mad = np.nanmedian(np.abs(x - med))
    scale = 1.4826 * mad
    if not np.isfinite(scale) or scale == 0:
        return np.zeros_like(x, dtype=float)
    return (x - med) / scale


def compute_edge_spatial_columns(
    df: pd.DataFrame,
    prior_ct_df: pd.DataFrame | None,
    support_lr_df: pd.DataFrame | None,
    strategy: str,
    prior_power: float = 1.0,
    prior_floor: float = 0.05,
) -> pd.DataFrame:
    """Attach `spatial_ct_prior`, `spatial_lr_support_frac`, `spatial_lr_median_z`,
    `spatial_lr_weight`, and `spatial_weight` to an edge DataFrame.
    """
    out = df.copy()
    n = len(out)
    if n == 0 or strategy == "none":
        out["spatial_strategy"] = strategy
        out["spatial_ct_prior"] = 1.0
        out["spatial_lr_support_frac"] = np.nan
        out["spatial_lr_median_z"] = np.nan
        out["spatial_lr_weight"] = 1.0
        out["spatial_weight"] = 1.0
        return out

    src_canon = out["source"].astype(str).map(canon_ct)
    trg_canon = out["target"].astype(str).map(canon_ct)
    is_auto = (src_canon == trg_canon).to_numpy(dtype=bool)
    if "is_autocrine" in out.columns:
        is_auto = is_auto | out["is_autocrine"].astype(bool).to_numpy()

    is_intra = np.zeros(n, dtype=bool)
    if "is_intracellular" in out.columns:
        is_intra = out["is_intracellular"].astype(bool).to_numpy()
    cats = (
        out["annotation_primary_category"].fillna("").astype(str).str.strip().to_numpy()
        if "annotation_primary_category" in out.columns
        else np.full(n, "", dtype=object)
    )
    is_intra = is_intra | (cats == INTRACELLULAR_CATEGORY)
    is_contact = np.isin(cats, list(CONTACT_CATEGORIES))
    is_longrange = np.isin(cats, list(LONGRANGE_CATEGORIES))

    # 1. Cell-type proximity lookup (Strategies A, B, BD)
    p_A = np.ones(n, dtype=float)
    p_contact = np.ones(n, dtype=float)
    p_secreted = np.ones(n, dtype=float)
    p_long = np.ones(n, dtype=float)

    if prior_ct_df is not None and not prior_ct_df.empty:
        p_df = prior_ct_df.copy()
        p_df["_src_k"] = p_df["source"].astype(str).map(canon_ct)
        p_df["_trg_k"] = p_df["target"].astype(str).map(canon_ct)
        p_df = p_df.drop_duplicates(subset=["_src_k", "_trg_k"])
        lookup = p_df.set_index(["_src_k", "_trg_k"])

        keys = list(zip(src_canon, trg_canon))
        idx = pd.MultiIndex.from_tuples(keys, names=["_src_k", "_trg_k"])
        matched = lookup.reindex(idx)

        p_A = matched["prior_A"].fillna(float(prior_floor)).to_numpy(dtype=float)
        p_contact = matched["prior_contact"].fillna(float(prior_floor)).to_numpy(dtype=float)
        p_secreted = matched["prior_secreted"].fillna(float(prior_floor)).to_numpy(dtype=float)
        p_long = matched["prior_longrange"].fillna(1.0).to_numpy(dtype=float)

    p_B = np.where(is_longrange, p_long, np.where(is_contact, p_contact, p_secreted))

    if strategy == "A":
        ct_prior = p_A
    elif strategy in {"B", "BD"}:
        ct_prior = p_B
    else:
        ct_prior = np.ones(n, dtype=float)

    ct_prior = np.where(is_auto | is_intra, 1.0, ct_prior)

    # 2. Gene-level spot LR co-expression lookup (Strategies D, BD)
    lr_frac = np.full(n, np.nan, dtype=float)
    lr_z = np.full(n, np.nan, dtype=float)
    lr_w = np.ones(n, dtype=float)

    if support_lr_df is not None and not support_lr_df.empty:
        s_df = support_lr_df.drop_duplicates(subset=["ligand", "receptor"]).set_index(["ligand", "receptor"])
        lr_idx = pd.MultiIndex.from_frame(out[["ligand", "receptor"]].astype(str))
        m_lr = s_df.reindex(lr_idx)
        lr_frac = m_lr["spatial_lr_support_frac"].fillna(0.0).to_numpy(dtype=float)
        lr_z = m_lr["spatial_lr_median_z"].fillna(0.0).to_numpy(dtype=float)
        lr_w = m_lr["spatial_lr_weight"].fillna(float(prior_floor)).to_numpy(dtype=float)

    if strategy in {"D", "BD"}:
        eff_lr_w = np.where(is_auto | is_intra | is_longrange, 1.0, lr_w)
    else:
        eff_lr_w = np.ones(n, dtype=float)

    raw_weight = ct_prior * eff_lr_w
    spatial_weight = np.where(
        is_auto | is_intra,
        1.0,
        np.clip(np.power(np.clip(raw_weight, 1e-12, 1.0), float(prior_power)), float(prior_floor), 1.0),
    )

    out["spatial_strategy"] = strategy
    out["spatial_ct_prior"] = ct_prior
    out["spatial_lr_support_frac"] = lr_frac
    out["spatial_lr_median_z"] = lr_z
    out["spatial_lr_weight"] = eff_lr_w
    out["spatial_weight"] = spatial_weight
    return out


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Apply spatial priors/support post-hoc to CCC output tables (2A).")
    ap.add_argument("--ccc-dir", required=True, help="Input <cond>_CCC_no_spatial directory from script 00.")
    ap.add_argument("--out-dir", required=True, help="Output <cond>_CCC_no_spatial directory.")
    ap.add_argument("--spatial-prior-ct", default=None, help="Path to <cond>_spatial_prior_ct.csv.")
    ap.add_argument("--spatial-support-lr", default=None, help="Path to <cond>_spatial_support_lr.csv.")
    ap.add_argument("--spatial-strategy", choices=["none", "A", "B", "D", "BD"], default="B")
    ap.add_argument("--spatial-prior-power", type=float, default=1.0)
    ap.add_argument("--spatial-prior-floor", type=float, default=0.05)
    ap.add_argument(
        "--spatial-min-support",
        type=float,
        default=0.0,
        help="Optional minimum fraction of slides supporting an LR pair (for Strategy D/BD filtering).",
    )
    ap.add_argument("--z-threshold", type=float, default=0.5)
    ap.add_argument("--q-threshold", type=float, default=0.01)
    ap.add_argument("--rank-pct-min", type=float, default=0.0)
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    if args.spatial_strategy == "none":
        for f in glob.glob(os.path.join(args.ccc_dir, "*.csv")):
            shutil.copy2(f, os.path.join(args.out_dir, os.path.basename(f)))
        print("▶ spatial_strategy=none: copied CCC tables unchanged.")
        return

    orig_in = os.path.join(args.ccc_dir, "original_scores_no_spatial.csv")
    if not os.path.exists(orig_in) or os.path.getsize(orig_in) == 0:
        pd.DataFrame().to_csv(os.path.join(args.out_dir, "original_scores_no_spatial.csv"), index=False)
        return

    original = pd.read_csv(orig_in)
    if original.empty:
        original.to_csv(os.path.join(args.out_dir, "original_scores_no_spatial.csv"), index=False)
        return

    prior_ct = pd.read_csv(args.spatial_prior_ct) if args.spatial_prior_ct and os.path.exists(args.spatial_prior_ct) else None
    support_lr = pd.read_csv(args.spatial_support_lr) if args.spatial_support_lr and os.path.exists(args.spatial_support_lr) else None

    original = compute_edge_spatial_columns(
        df=original,
        prior_ct_df=prior_ct,
        support_lr_df=support_lr,
        strategy=args.spatial_strategy,
        prior_power=args.spatial_prior_power,
        prior_floor=args.spatial_prior_floor,
    )

    original["score_no_spatial"] = original["score"].astype(float)
    original["log_score_no_spatial"] = original["log_score"].astype(float)

    weighted = original["score_no_spatial"].to_numpy(dtype=float) * original["spatial_weight"].to_numpy(dtype=float)
    original["score"] = weighted
    original["log_score"] = np.log1p(weighted)
    original["z_score"] = zscore(original["score"].astype(float), nan_policy="omit")
    original["robust_z_logscore"] = robust_z(original["log_score"].to_numpy(dtype=float))
    original["rank_pct_logscore"] = original["log_score"].rank(pct=True, ascending=True).astype(float)

    # Save updated original table
    orig_out = os.path.join(args.out_dir, "original_scores_no_spatial.csv")
    original.to_csv(orig_out, index=False)
    print(f"✔ Saved spatially weighted original scores: {orig_out} (rows={len(original):,})")

    # Optional Strategy D support gate for filtered tables
    if args.spatial_min_support > 0 and args.spatial_strategy in {"D", "BD"}:
        cats = original["annotation_primary_category"].fillna("").astype(str).to_numpy()
        is_exempt = (
            original["is_autocrine"].astype(bool).to_numpy()
            | original["is_intracellular"].astype(bool).to_numpy()
            | np.isin(cats, list(LONGRANGE_CATEGORIES))
        )
        pass_support = is_exempt | (original["spatial_lr_support_frac"].fillna(0.0).to_numpy(dtype=float) >= float(args.spatial_min_support))
    else:
        pass_support = np.ones(len(original), dtype=bool)

    sig_z = original.loc[(original["z_score"] >= float(args.z_threshold)) & pass_support].copy()
    sig_z_path = os.path.join(args.out_dir, f"CCI_significant_no_spatial_zscore_{args.z_threshold}.csv")
    sig_z.to_csv(sig_z_path, index=False)

    if "q_perm_norm" in original.columns:
        q_thr = float(args.q_threshold)
        rank_min = float(args.rank_pct_min)
        sig_q = original.loc[(original["q_perm_norm"] <= q_thr) & pass_support].copy()
        sig_q_path = os.path.join(args.out_dir, f"CCI_significant_no_spatial_permNorm_q_{q_thr}.csv")
        sig_q.to_csv(sig_q_path, index=False)

        high = sig_q.loc[sig_q["rank_pct_logscore"] >= rank_min].copy()
        high_path = os.path.join(args.out_dir, f"CCI_highconf_permNorm_q_{q_thr}__rankpct_{rank_min}.csv")
        high.to_csv(high_path, index=False)
        print(f"✔ Saved spatially weighted high-confidence CCI: {high_path} (rows={len(high):,})")


if __name__ == "__main__":
    main()
