#!/usr/bin/env python3
"""
Aggregate spatial CCC benchmark outputs across all 10 Nextflow runs on sc2 into
compact, self-contained CSV summary tables for the Quarto collaborator report.
"""

from __future__ import annotations

import glob
import os
import re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BENCH_DIR = os.path.expanduser("~/cell2seeds_testdata/spatial_bench")
RUNS_DIR = os.path.join(BENCH_DIR, "runs")
OUT_DIR = os.path.join(BENCH_DIR, "report_data")
os.makedirs(OUT_DIR, exist_ok=True)

RUNS = [
    ("00_no_spatial", "Baseline (No Spatial)", "none", "none", 0.0),
    ("2A_post_A", "2A (Post) — Strategy A", "2A_post", "A", 0.0),
    ("2A_post_B", "2A (Post) — Strategy B", "2A_post", "B", 0.0),
    ("2A_post_D", "2A (Post) — Strategy D (Soft)", "2A_post", "D", 0.0),
    ("2A_post_D_gate50", "2A (Post) — Strategy D (Gate >=50%)", "2A_post", "D_gate50", 0.5),
    ("2A_post_BD", "2A (Post) — Strategy B+D", "2A_post", "BD", 0.0),
    ("2B_inloop_A", "2B (In-Loop) — Strategy A", "2B_inloop", "A", 0.0),
    ("2B_inloop_B", "2B (In-Loop) — Strategy B", "2B_inloop", "B", 0.0),
    ("2B_inloop_D", "2B (In-Loop) — Strategy D (Soft)", "2B_inloop", "D", 0.0),
    ("2B_inloop_BD", "2B (In-Loop) — Strategy B+D", "2B_inloop", "BD", 0.0),
]

CONDITIONS = ["control", "ischemia"]


def copy_spatial_priors():
    """Copy the spatial prior CSVs from 2A_post_BD/spatial_prior/."""
    sp_dir = os.path.join(RUNS_DIR, "2A_post_BD", "spatial_prior")
    prior_dfs = []
    support_dfs = []
    slide_dfs = []
    for cond in CONDITIONS:
        p_f = os.path.join(sp_dir, f"{cond}_spatial_prior_ct.csv")
        if os.path.exists(p_f):
            prior_dfs.append(pd.read_csv(p_f))
        s_f = os.path.join(sp_dir, f"{cond}_spatial_support_lr.csv")
        if os.path.exists(s_f):
            support_dfs.append(pd.read_csv(s_f))
        sl_f = os.path.join(sp_dir, f"{cond}_spatial_per_slide_summary.csv")
        if os.path.exists(sl_f):
            slide_dfs.append(pd.read_csv(sl_f))

    if prior_dfs:
        pd.concat(prior_dfs, ignore_index=True).to_csv(
            os.path.join(OUT_DIR, "spatial_prior_ct_all.csv"), index=False
        )
    if support_dfs:
        pd.concat(support_dfs, ignore_index=True).to_csv(
            os.path.join(OUT_DIR, "spatial_support_lr_all.csv"), index=False
        )
    if slide_dfs:
        pd.concat(slide_dfs, ignore_index=True).to_csv(
            os.path.join(OUT_DIR, "spatial_per_slide_summary_all.csv"), index=False
        )


def locate_ccc_files(run_id: str, cond: str):
    """Return paths to (original_scores_csv, highconf_csv) for a given run and condition."""
    rdir = os.path.join(RUNS_DIR, run_id)
    if run_id == "00_no_spatial":
        sub = os.path.join(rdir, "ccc", "global", f"{cond}_CCC_no_spatial")
    else:
        sub = os.path.join(rdir, "ccc_spatial", "global", f"{cond}_CCC_no_spatial")
    orig = os.path.join(sub, "original_scores_no_spatial.csv")
    hc_matches = sorted(glob.glob(os.path.join(sub, "CCI_highconf_*.csv")))
    hc = hc_matches[0] if hc_matches else None
    return orig, hc


def summarize_ccc():
    """Summarize CCC edge statistics, score shifts, and paracrine vs autocrine retention."""
    ccc_summary_rows = []
    cat_summary_rows = []
    pair_shift_rows = []

    base_hc = {}
    base_orig = {}
    for cond in CONDITIONS:
        orig_f, hc_f = locate_ccc_files("00_no_spatial", cond)
        if orig_f and os.path.exists(orig_f):
            df_o = pd.read_csv(orig_f)
            df_o["edge_id"] = (
                df_o["source"].astype(str) + "|" +
                df_o["target"].astype(str) + "|" +
                df_o["ligand"].astype(str) + "|" +
                df_o["receptor"].astype(str)
            )
            base_orig[cond] = df_o
        if hc_f and os.path.exists(hc_f):
            df_h = pd.read_csv(hc_f)
            df_h["edge_id"] = (
                df_h["source"].astype(str) + "|" +
                df_h["target"].astype(str) + "|" +
                df_h["ligand"].astype(str) + "|" +
                df_h["receptor"].astype(str)
            )
            base_hc[cond] = df_h

    for run_id, run_label, mode, strat, gate in RUNS:
        for cond in CONDITIONS:
            orig_f, hc_f = locate_ccc_files(run_id, cond)
            if not (orig_f and os.path.exists(orig_f) and hc_f and os.path.exists(hc_f)):
                continue
            df_o = pd.read_csv(orig_f)
            df_h = pd.read_csv(hc_f)
            df_o["edge_id"] = (
                df_o["source"].astype(str) + "|" +
                df_o["target"].astype(str) + "|" +
                df_o["ligand"].astype(str) + "|" +
                df_o["receptor"].astype(str)
            )
            df_h["edge_id"] = (
                df_h["source"].astype(str) + "|" +
                df_h["target"].astype(str) + "|" +
                df_h["ligand"].astype(str) + "|" +
                df_h["receptor"].astype(str)
            )

            base_h_set = set(base_hc[cond]["edge_id"]) if cond in base_hc else set()
            curr_h_set = set(df_h["edge_id"])
            inter_h = len(base_h_set & curr_h_set)
            union_h = len(base_h_set | curr_h_set)
            jacc_h = inter_h / union_h if union_h > 0 else 1.0
            gained_h = len(curr_h_set - base_h_set)
            lost_h = len(base_h_set - curr_h_set)

            spearman_all = np.nan
            spearman_para = np.nan
            if cond in base_orig:
                merged = base_orig[cond][["edge_id", "score", "log_score", "is_autocrine", "is_intracellular", "annotation_primary_category", "source", "target", "ligand", "receptor"]].merge(
                    df_o[["edge_id", "score", "log_score"] + [c for c in ["spatial_weight", "spatial_ct_prior", "spatial_lr_support_frac"] if c in df_o.columns]],
                    on="edge_id",
                    suffixes=("_base", "_sp"),
                )
                if len(merged) > 2:
                    spearman_all = float(spearmanr(merged["log_score_base"], merged["log_score_sp"]).statistic)
                para_m = merged[(~merged["is_autocrine"].astype(bool)) & (~merged["is_intracellular"].astype(bool))]
                if len(para_m) > 2:
                    spearman_para = float(spearmanr(para_m["log_score_base"], para_m["log_score_sp"]).statistic)

                if len(para_m) > 0:
                    para_m = para_m.copy()
                    para_m["log2_fc_score"] = np.log2((para_m["score_sp"] + 1e-12) / (para_m["score_base"] + 1e-12))
                    for cat, grp in para_m.groupby("annotation_primary_category"):
                        cat_summary_rows.append({
                            "run_id": run_id,
                            "run_label": run_label,
                            "mode": mode,
                            "strategy": strat,
                            "condition": cond,
                            "category": cat,
                            "n_paracrine_edges": len(grp),
                            "median_log2_fc": float(grp["log2_fc_score"].median()),
                            "q25_log2_fc": float(grp["log2_fc_score"].quantile(0.25)),
                            "q75_log2_fc": float(grp["log2_fc_score"].quantile(0.75)),
                            "mean_spatial_weight": float(grp["spatial_weight"].mean()) if "spatial_weight" in grp.columns else 1.0,
                        })

            n_auto_hc = int(df_h["is_autocrine"].astype(bool).sum()) if "is_autocrine" in df_h.columns else 0
            n_intra_hc = int(df_h["is_intracellular"].astype(bool).sum()) if "is_intracellular" in df_h.columns else 0
            n_para_hc = len(df_h) - n_auto_hc

            ccc_summary_rows.append({
                "run_id": run_id,
                "run_label": run_label,
                "mode": mode,
                "strategy": strat,
                "condition": cond,
                "n_total_edges": len(df_o),
                "n_highconf_edges": len(df_h),
                "n_highconf_paracrine": n_para_hc,
                "n_highconf_autocrine": n_auto_hc,
                "n_highconf_intracellular": n_intra_hc,
                "paracrine_share_highconf": float(n_para_hc / max(len(df_h), 1)),
                "highconf_jaccard_vs_base": jacc_h,
                "highconf_gained_vs_base": gained_h,
                "highconf_lost_vs_base": lost_h,
                "spearman_logscore_all": spearman_all,
                "spearman_logscore_paracrine": spearman_para,
                "median_score_highconf": float(df_h["score"].median()) if len(df_h) else 0.0,
                "sum_score_paracrine_hc": float(df_h.loc[~df_h["is_autocrine"].astype(bool), "score"].sum()) if len(df_h) else 0.0,
                "sum_score_autocrine_hc": float(df_h.loc[df_h["is_autocrine"].astype(bool), "score"].sum()) if len(df_h) else 0.0,
            })

            if len(df_h) > 0:
                ct_flow = (
                    df_h.groupby(["source", "target"], as_index=False)
                    .agg(
                        n_edges=("score", "size"),
                        sum_score=("score", "sum"),
                        mean_log_score=("log_score", "mean"),
                    )
                )
                ct_flow["run_id"] = run_id
                ct_flow["mode"] = mode
                ct_flow["strategy"] = strat
                ct_flow["condition"] = cond
                pair_shift_rows.append(ct_flow)

    pd.DataFrame(ccc_summary_rows).to_csv(os.path.join(OUT_DIR, "ccc_summary.csv"), index=False)
    pd.DataFrame(cat_summary_rows).to_csv(os.path.join(OUT_DIR, "ccc_category_shifts.csv"), index=False)
    if pair_shift_rows:
        pd.concat(pair_shift_rows, ignore_index=True).to_csv(
            os.path.join(OUT_DIR, "ccc_ct_pair_flows.csv"), index=False
        )


def safe_read_csv(path: str) -> pd.DataFrame | None:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    try:
        df = pd.read_csv(path)
        return df if not df.empty else None
    except Exception:
        return None


def summarize_receptors_and_seeds():
    """Compare receptor rankings (Script 01) and final phuEGO seed sets (Script 04)."""
    rec_all = []
    seed_all = []
    comb_all = []
    pathway_all = []

    for run_id, run_label, mode, strat, gate in RUNS:
        rdir = os.path.join(RUNS_DIR, run_id)
        for cond in CONDITIONS:
            # 1. Receptor FULL files per cell type
            rec_glob = sorted(
                glob.glob(os.path.join(rdir, "receptor_activity", cond, "global", f"{cond}__*__receptor_activity_from_CCI__FULL.csv"))
            )
            for rf in rec_glob:
                df_r = safe_read_csv(rf)
                if df_r is None:
                    continue
                m = re.search(rf"{cond}__(.+?)__receptor_activity_from_CCI__FULL\.csv$", os.path.basename(rf))
                ct = m.group(1) if m else "unknown"
                df_r["cell_type_file"] = ct
                df_r["run_id"] = run_id
                df_r["run_label"] = run_label
                df_r["mode"] = mode
                df_r["strategy"] = strat
                df_r["condition"] = cond
                rec_all.append(df_r)

            # 2. Seed node files per cell type
            seed_glob = sorted(
                glob.glob(os.path.join(rdir, "seeds", cond, "global", f"*_no_ST_seed_nodes_phuego_activity_cci__{cond}__global.csv"))
            )
            for sf in seed_glob:
                df_s = safe_read_csv(sf)
                if df_s is None:
                    continue
                m = re.search(rf"^(.+?)_no_ST_seed_nodes_phuego_activity_cci__{cond}__global\.csv$", os.path.basename(sf))
                ct = m.group(1) if m else "unknown"
                df_s["cell_type"] = ct
                df_s["run_id"] = run_id
                df_s["run_label"] = run_label
                df_s["mode"] = mode
                df_s["strategy"] = strat
                df_s["condition"] = cond
                seed_all.append(df_s)

            # 3. Combined input (receptors + TFs + DEGs before/after ORA) per cell type
            comb_glob = sorted(
                glob.glob(os.path.join(rdir, "seeds", cond, "global", f"*_no_ST_combined_input_activity_cci__{cond}__global.csv"))
            )
            for cf in comb_glob:
                df_c = safe_read_csv(cf)
                if df_c is None:
                    continue
                m = re.search(rf"^(.+?)_no_ST_combined_input_activity_cci__{cond}__global\.csv$", os.path.basename(cf))
                ct = m.group(1) if m else "unknown"
                df_c["cell_type"] = ct
                df_c["run_id"] = run_id
                df_c["run_label"] = run_label
                df_c["mode"] = mode
                df_c["strategy"] = strat
                df_c["condition"] = cond
                comb_all.append(df_c)

            # 4. Enriched Reactome pathways USED per cell type
            pw_glob = sorted(
                glob.glob(os.path.join(rdir, "rec_tf_pathways", f"{cond}__global", f"no_ST_pathway_enrichment_USED_*_activity_cci__{cond}__global.csv"))
            )
            for pf in pw_glob:
                df_p = safe_read_csv(pf)
                if df_p is None:
                    continue
                m = re.search(rf"^no_ST_pathway_enrichment_USED_(.+?)_activity_cci__{cond}__global\.csv$", os.path.basename(pf))
                ct = m.group(1) if m else "unknown"
                df_p["cell_type"] = ct
                df_p["run_id"] = run_id
                df_p["run_label"] = run_label
                df_p["mode"] = mode
                df_p["strategy"] = strat
                df_p["condition"] = cond
                pathway_all.append(df_p)

    if rec_all:
        df_rec_all = pd.concat(rec_all, ignore_index=True)
        df_rec_all.to_csv(os.path.join(OUT_DIR, "receptor_rankings_all.csv"), index=False)

        # Compute per-(condition, cell_type, run) comparison vs 00_no_spatial
        rec_comp_rows = []
        score_col = "receptor_score" if "receptor_score" in df_rec_all.columns else (
            "rank_score" if "rank_score" in df_rec_all.columns else df_rec_all.select_dtypes(include=[np.number]).columns[0]
        )
        base_rec = df_rec_all[df_rec_all["run_id"] == "00_no_spatial"]
        for (cond, ct), grp_b in base_rec.groupby(["condition", "cell_type_file"]):
            grp_b_sorted = grp_b.sort_values(score_col, ascending=False)
            top20_b = set(grp_b_sorted["receptor"].head(20).astype(str))
            for run_id, run_label, mode, strat, _ in RUNS:
                grp_r = df_rec_all[
                    (df_rec_all["run_id"] == run_id)
                    & (df_rec_all["condition"] == cond)
                    & (df_rec_all["cell_type_file"] == ct)
                ]
                if grp_r.empty:
                    continue
                grp_r_sorted = grp_r.sort_values(score_col, ascending=False)
                top20_r = set(grp_r_sorted["receptor"].head(20).astype(str))
                jacc20 = len(top20_b & top20_r) / max(len(top20_b | top20_r), 1)
                gained20 = sorted(top20_r - top20_b)
                lost20 = sorted(top20_b - top20_r)

                m_sc = grp_b[["receptor", score_col]].merge(
                    grp_r[["receptor", score_col]], on="receptor", suffixes=("_base", "_sp")
                )
                rho = float(spearmanr(m_sc[f"{score_col}_base"], m_sc[f"{score_col}_sp"]).statistic) if len(m_sc) > 2 else np.nan
                rec_comp_rows.append({
                    "run_id": run_id,
                    "run_label": run_label,
                    "mode": mode,
                    "strategy": strat,
                    "condition": cond,
                    "cell_type": ct,
                    "n_receptors_active": len(grp_r),
                    "spearman_receptor_score_vs_base": rho,
                    "top20_jaccard_vs_base": jacc20,
                    "n_top20_shared": len(top20_b & top20_r),
                    "top20_gained": ";".join(gained20),
                    "top20_lost": ";".join(lost20),
                })
        pd.DataFrame(rec_comp_rows).to_csv(os.path.join(OUT_DIR, "receptor_rank_comparison.csv"), index=False)

    if seed_all:
        df_seed_all = pd.concat(seed_all, ignore_index=True)
        df_seed_all.to_csv(os.path.join(OUT_DIR, "seed_nodes_all.csv"), index=False)

    if comb_all:
        df_comb_all = pd.concat(comb_all, ignore_index=True)
        df_comb_all.to_csv(os.path.join(OUT_DIR, "combined_seed_inputs_all.csv"), index=False)

        # Compute seed set similarity vs baseline and 2A vs 2B
        gene_col = "gene_symbol" if "gene_symbol" in df_comb_all.columns else (
            "symbol" if "symbol" in df_comb_all.columns else df_comb_all.columns[0]
        )
        weight_col = "final_weight" if "final_weight" in df_comb_all.columns else (
            "seed_weight" if "seed_weight" in df_comb_all.columns else (
                "weight" if "weight" in df_comb_all.columns else None
            )
        )
        seed_comp_rows = []
        base_comb = df_comb_all[df_comb_all["run_id"] == "00_no_spatial"]
        for (cond, ct), grp_b in base_comb.groupby(["condition", "cell_type"]):
            set_all_b = set(grp_b[gene_col].astype(str))
            for run_id, run_label, mode, strat, _ in RUNS:
                grp_r = df_comb_all[
                    (df_comb_all["run_id"] == run_id)
                    & (df_comb_all["condition"] == cond)
                    & (df_comb_all["cell_type"] == ct)
                ]
                if grp_r.empty:
                    continue
                set_all_r = set(grp_r[gene_col].astype(str))
                jacc_all = len(set_all_b & set_all_r) / max(len(set_all_b | set_all_r), 1)
                gained_all = sorted(set_all_r - set_all_b)
                lost_all = sorted(set_all_b - set_all_r)

                rho_w = np.nan
                if weight_col and weight_col in grp_b.columns and weight_col in grp_r.columns:
                    mw = grp_b[[gene_col, weight_col]].merge(
                        grp_r[[gene_col, weight_col]], on=gene_col, suffixes=("_base", "_sp")
                    )
                    if len(mw) > 2:
                        rho_w = float(spearmanr(mw[f"{weight_col}_base"], mw[f"{weight_col}_sp"]).statistic)

                row_dict = {
                    "run_id": run_id,
                    "run_label": run_label,
                    "mode": mode,
                    "strategy": strat,
                    "condition": cond,
                    "cell_type": ct,
                    "n_seeds_total": len(set_all_r),
                    "seed_jaccard_vs_base": jacc_all,
                    "n_seeds_shared_vs_base": len(set_all_b & set_all_r),
                    "n_seeds_gained_vs_base": len(gained_all),
                    "n_seeds_lost_vs_base": len(lost_all),
                    "spearman_seed_weight_vs_base": rho_w,
                    "seeds_gained_sample": ";".join(gained_all[:15]),
                    "seeds_lost_sample": ";".join(lost_all[:15]),
                }
                seed_comp_rows.append(row_dict)
        pd.DataFrame(seed_comp_rows).to_csv(os.path.join(OUT_DIR, "seed_comparison_summary.csv"), index=False)

    if pathway_all:
        df_pw_all = pd.concat(pathway_all, ignore_index=True)
        df_pw_all.to_csv(os.path.join(OUT_DIR, "enriched_pathways_all.csv"), index=False)


if __name__ == "__main__":
    copy_spatial_priors()
    summarize_ccc()
    summarize_receptors_and_seeds()
    print("Done aggregating benchmark data into", OUT_DIR)
