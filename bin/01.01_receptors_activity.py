#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
01.01_receptors_activity.py
===========================

Receptor ranking using Option A hierarchy:

1) Flow signal
   flow_score = z(log1p(inflow_post))

2) Receptor expression
   expr_score = 0.6 * z(rec_abundance) + 0.4 * z(log1p(mean_rec_expr))

3) Utilization of capacity
   receptor_activity = inflow_post / cap
   util_score = z(receptor_activity)

Final ranking score:
   rank_score = 0.60 * flow_score + 0.30 * expr_score + 0.10 * util_score

IMPORTANT
---------
This script is designed for FILTERED CCC edge tables such as:
    CCI_highconf_permNorm_q_0.01__rankpct_0.99.csv

Therefore:
    inflow_post = sum(score)
over the RETAINED rows for each (target, receptor)

and NOT:
    inflow_post = receptor_inflow_post from the file

The file-level receptor_inflow_post is kept only as a diagnostic column:
    receptor_inflow_post_file

Expected input columns
----------------------
Required:
- source
- target
- ligand
- receptor
- score
- receptor_cap_edge

Recommended:
- mean_rec_expr
- rec_abundance
- receptor_inflow_post   (used only for diagnostics if present)
"""

from __future__ import annotations

import os
import re
import argparse
import numpy as np
import pandas as pd


# ---------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------
def infer_condition_from_path(path: str) -> str:
    base = os.path.basename(os.path.dirname(path))
    m = re.search(r"Heart_([A-Za-z0-9]+)_", base)
    if m:
        return m.group(1)

    m2 = re.search(r"Heart_([A-Za-z0-9]+)_", os.path.basename(path))
    return m2.group(1) if m2 else "UNK"


def ensure_numeric(df: pd.DataFrame, col: str) -> None:
    if col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")


def safe_slug(x: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x)).strip("_")


def zscore_series(s: pd.Series) -> pd.Series:
    s = pd.to_numeric(s, errors="coerce").astype(float)
    mu = s.mean()
    sd = s.std(ddof=0)
    if (not np.isfinite(sd)) or sd == 0:
        return pd.Series(np.zeros(len(s), dtype=float), index=s.index)
    return (s - mu) / sd


# ---------------------------------------------------------------------
# main computation
# ---------------------------------------------------------------------
def compute_receptor_table_ranked(
    cci: pd.DataFrame,
    abundance_mode: str | None = None,
) -> pd.DataFrame:
    d = cci.copy()

    required = {"source", "target", "ligand", "receptor", "score", "receptor_cap_edge"}
    missing = required - set(d.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    # numeric coercion
    for col in [
        "score",
        "receptor_cap_edge",
        "mean_rec_expr",
        "rec_abundance",
        "receptor_inflow_post",
    ]:
        ensure_numeric(d, col)

    # optional abundance mode filter
    if abundance_mode is not None and "abundance_mode" in d.columns:
        d = d[d["abundance_mode"] == abundance_mode].copy()

    # keep valid rows
    d = d[np.isfinite(d["score"].values)].copy()
    d = d[np.isfinite(d["receptor_cap_edge"].values)].copy()
    d = d[d["receptor_cap_edge"] > 0].copy()

    if d.empty:
        return pd.DataFrame(columns=[
            "target",
            "receptor",
            "rank_score",
            "flow_score",
            "expr_score",
            "util_score",
            "receptor_activity",
            "inflow_post",
            "cap",
            "mean_rec_expr",
            "rec_abundance",
            "breadth_ligands_post",
            "n_sources_post",
            "n_edges_post",
            "cap_median",
            "cap_nunique",
            "cap_inconsistent",
            "receptor_inflow_post_file",
            "receptor_inflow_post_file_median",
            "receptor_inflow_post_file_nunique",
            "inflow_inconsistent",
        ])

    # positive-score rows for breadth/support metrics
    d_pos = d[d["score"] > 0].copy()

    # -----------------------------------------------------------------
    # inflow_post from the RETAINED rows in the FILTERED table
    # -----------------------------------------------------------------
    inflow = (
        d.groupby(["target", "receptor"], as_index=False)
         .agg(inflow_post=("score", "sum"))
    )

    # optional diagnostics: keep the original receptor_inflow_post stored in the file
    if "receptor_inflow_post" in d.columns:
        inflow_diag = (
            d.groupby(["target", "receptor"], as_index=False)
             .agg(
                 receptor_inflow_post_file=("receptor_inflow_post", "max"),
                 receptor_inflow_post_file_median=("receptor_inflow_post", "median"),
                 receptor_inflow_post_file_nunique=("receptor_inflow_post", pd.Series.nunique),
             )
        )
        inflow = inflow.merge(inflow_diag, on=["target", "receptor"], how="left")
    else:
        inflow["receptor_inflow_post_file"] = np.nan
        inflow["receptor_inflow_post_file_median"] = np.nan
        inflow["receptor_inflow_post_file_nunique"] = np.nan

    # cap summary
    cap = (
        d.groupby(["target", "receptor"], as_index=False)
         .agg(
             cap=("receptor_cap_edge", "max"),
             cap_median=("receptor_cap_edge", "median"),
             cap_nunique=("receptor_cap_edge", pd.Series.nunique),
         )
    )

    # receiver expression summaries
    expr_aggs = {}
    if "mean_rec_expr" in d.columns:
        expr_aggs["mean_rec_expr"] = ("mean_rec_expr", "max")
        expr_aggs["mean_rec_expr_median"] = ("mean_rec_expr", "median")
    if "rec_abundance" in d.columns:
        expr_aggs["rec_abundance"] = ("rec_abundance", "max")
        expr_aggs["rec_abundance_median"] = ("rec_abundance", "median")

    if expr_aggs:
        expr = d.groupby(["target", "receptor"], as_index=False).agg(**expr_aggs)
    else:
        expr = d.groupby(["target", "receptor"], as_index=False).size().drop(columns="size")
        expr["mean_rec_expr"] = 0.0
        expr["mean_rec_expr_median"] = 0.0
        expr["rec_abundance"] = 0.0
        expr["rec_abundance_median"] = 0.0

    # breadth/support
    breadth = (
        d_pos.groupby(["target", "receptor"], as_index=False)
             .agg(
                 breadth_ligands_post=("ligand", "nunique"),
                 n_sources_post=("source", "nunique"),
                 n_edges_post=("score", "size"),
             )
    )

    out = inflow.merge(cap, on=["target", "receptor"], how="left")
    out = out.merge(expr, on=["target", "receptor"], how="left")
    out = out.merge(breadth, on=["target", "receptor"], how="left")

    for c in ["breadth_ligands_post", "n_sources_post", "n_edges_post"]:
        if c in out.columns:
            out[c] = out[c].fillna(0).astype(int)

    for c in [
        "mean_rec_expr",
        "mean_rec_expr_median",
        "rec_abundance",
        "rec_abundance_median",
    ]:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce").fillna(0.0)
        else:
            out[c] = 0.0

    # receptor activity = retained inflow / cap
    out["receptor_activity"] = out["inflow_post"].astype(float) / out["cap"].astype(float)

    # diagnostics
    out["cap_inconsistent"] = out["cap_nunique"].fillna(0).astype(int) > 1
    out["inflow_inconsistent"] = out["receptor_inflow_post_file_nunique"].fillna(0).astype(int) > 1

    # -----------------------------------------------------------------
    # Option A scores: computed WITHIN target
    # -----------------------------------------------------------------
    def score_within_target(sub: pd.DataFrame) -> pd.DataFrame:
        sub = sub.copy()

        sub["flow_score"] = zscore_series(np.log1p(sub["inflow_post"].astype(float)))

        z_abund = zscore_series(sub["rec_abundance"].astype(float))
        z_mean = zscore_series(np.log1p(sub["mean_rec_expr"].astype(float)))
        sub["expr_score"] = 0.6 * z_abund + 0.4 * z_mean

        sub["util_score"] = zscore_series(sub["receptor_activity"].astype(float))

        sub["rank_score"] = (
            0.60 * sub["flow_score"] +
            0.30 * sub["expr_score"] +
            0.10 * sub["util_score"]
        )

        return sub

    out = (
        out.groupby("target", group_keys=False)
           .apply(score_within_target)
           .reset_index(drop=True)
    )

    out = out.sort_values(
        ["target", "rank_score", "inflow_post", "mean_rec_expr", "receptor_activity"],
        ascending=[True, False, False, False, False]
    ).reset_index(drop=True)

    return out


# ---------------------------------------------------------------------
# filtering / ranking
# ---------------------------------------------------------------------
def apply_gates_and_topn(
    df: pd.DataFrame,
    min_breadth: int,
    effect_quantile: float,
    top_n: int,
    fill_to_topn: bool = False,
) -> pd.DataFrame:
    """
    Breadth gate + rank_score quantile gate + top_n by rank_score.

    If fill_to_topn=True:
      - apply breadth gate
      - apply rank_score quantile gate
      - if fewer than top_n remain for a target, fill from breadth-passing pool
        ordered by rank_score
    """
    if df is None or df.empty:
        return df

    x = df.copy()

    # breadth gate
    x_b = x[x["breadth_ligands_post"] >= int(min_breadth)].copy()
    if x_b.empty:
        return x_b

    # effect-size gate on rank_score within each target
    kept = []
    for target, sub in x_b.groupby("target", sort=False):
        thr = sub["rank_score"].quantile(float(effect_quantile))
        sub_q = sub[sub["rank_score"] >= thr].copy()

        sub_q = sub_q.sort_values(
            ["rank_score", "inflow_post", "mean_rec_expr", "receptor_activity"],
            ascending=[False, False, False, False]
        ).head(int(top_n))

        if fill_to_topn and len(sub_q) < int(top_n):
            already = set(sub_q["receptor"].astype(str))
            fill = (
                sub.sort_values(
                    ["rank_score", "inflow_post", "mean_rec_expr", "receptor_activity"],
                    ascending=[False, False, False, False]
                )
                .loc[~sub["receptor"].astype(str).isin(already)]
                .head(int(top_n) - len(sub_q))
            )
            sub_q = pd.concat([sub_q, fill], ignore_index=True)

        kept.append(sub_q)

    if not kept:
        return x_b.iloc[0:0].copy()

    out = pd.concat(kept, ignore_index=True)
    out = out.sort_values(
        ["target", "rank_score", "inflow_post", "mean_rec_expr", "receptor_activity"],
        ascending=[True, False, False, False, False]
    ).reset_index(drop=True)

    return out


# ---------------------------------------------------------------------
# writing
# ---------------------------------------------------------------------
def save_per_ct(df: pd.DataFrame, out_dir: str, condition: str, tag: str) -> None:
    os.makedirs(out_dir, exist_ok=True)

    cols = [
        "receptor",
        "rank_score",
        "flow_score",
        "expr_score",
        "util_score",
        "receptor_activity",
        "inflow_post",
        "cap",
        "mean_rec_expr",
        "rec_abundance",
        "breadth_ligands_post",
        "n_sources_post",
        "n_edges_post",
        "cap_median",
        "cap_nunique",
        "cap_inconsistent",
        "receptor_inflow_post_file",
        "receptor_inflow_post_file_median",
        "receptor_inflow_post_file_nunique",
        "inflow_inconsistent",
    ]

    if df is None or df.empty:
        p = os.path.join(out_dir, f"{condition}__EMPTY__receptor_activity_from_CCI__{tag}.csv")
        pd.DataFrame(columns=cols).to_csv(p, index=False)
        return

    for ct, sub in df.groupby("target"):
        p = os.path.join(out_dir, f"{condition}__{safe_slug(ct)}__receptor_activity_from_CCI__{tag}.csv")
        sub = sub.drop(columns=["target"], errors="ignore").copy()
        sub = sub[[c for c in cols if c in sub.columns]]
        sub.to_csv(p, index=False)


# ---------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cci", required=True)
    ap.add_argument("--out_base", required=True)
    ap.add_argument("--condition", default=None)
    ap.add_argument("--mode", default="global")
    ap.add_argument("--abundance_mode", default=None)

    ap.add_argument(
        "--min_breadth",
        type=int,
        default=1,
        help="Breadth gate on post-saturation breadth (# ligands with score>0). Default 1."
    )
    ap.add_argument(
        "--effect_quantile",
        type=float,
        default=0.0,
        help="Quantile gate on rank_score per target. Default 0.0 (off)."
    )
    ap.add_argument(
        "--top_n",
        type=int,
        default=30,
        help="Top N receptors per target after gating. Default 30."
    )
    ap.add_argument(
        "--fill_to_topn",
        action="store_true",
        help="If gating returns < top_n, fill remaining from breadth-passing pool by rank_score."
    )
    ap.add_argument(
        "--write_full",
        action="store_true",
        help="Also write FULL (no gates) per target tables."
    )

    args = ap.parse_args()

    cci = pd.read_csv(args.cci)
    condition = args.condition or infer_condition_from_path(args.cci)
    out_dir = os.path.join(args.out_base, condition, args.mode)

    full = compute_receptor_table_ranked(cci, abundance_mode=args.abundance_mode)

    if args.write_full:
        save_per_ct(full, out_dir, condition, "FULL")

    top = apply_gates_and_topn(
        full,
        min_breadth=args.min_breadth,
        effect_quantile=args.effect_quantile,
        top_n=args.top_n,
        fill_to_topn=args.fill_to_topn,
    )
    save_per_ct(top, out_dir, condition, f"TOP{args.top_n}")

    if not full.empty and "cap_inconsistent" in full.columns and full["cap_inconsistent"].any():
        bad = full.loc[full["cap_inconsistent"], ["target", "receptor", "cap_nunique"]].head(10)
        print("[WARN] Some (target, receptor) have varying receptor_cap_edge across edges. First 10:")
        print(bad.to_string(index=False))

    if not full.empty and "inflow_inconsistent" in full.columns and full["inflow_inconsistent"].any():
        bad = full.loc[
            full["inflow_inconsistent"],
            ["target", "receptor", "receptor_inflow_post_file_nunique"]
        ].head(10)
        print("[WARN] Some (target, receptor) have varying receptor_inflow_post in the input file. First 10:")
        print(bad.to_string(index=False))

    print(f"[OK] Wrote outputs to: {out_dir}")
    print("[INFO] Option A ranking:")
    print("       flow_score = z(log1p(inflow_post))")
    print("       expr_score = 0.6*z(rec_abundance) + 0.4*z(log1p(mean_rec_expr))")
    print("       util_score = z(receptor_activity)")
    print("       rank_score = 0.60*flow_score + 0.30*expr_score + 0.10*util_score")
    print("[INFO] inflow_post is computed as sum(score) over RETAINED filtered edges")
    print(f"[INFO] Gates: breadth>={args.min_breadth}, rank_score>={args.effect_quantile} quantile per target, top_n={args.top_n}")
    if args.fill_to_topn:
        print("[INFO] fill_to_topn enabled.")


if __name__ == "__main__":
    main()