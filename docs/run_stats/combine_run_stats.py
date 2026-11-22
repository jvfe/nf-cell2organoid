#!/usr/bin/env python3
"""One table of several runs' statistics, from the run_summary.json files written by
collect_run_stats.py: CSV plus a Markdown table to paste into a report or a message.

    combine_run_stats.py --out run_stats_summary run_a/results run_b/results ...
"""
import argparse
import json
import os

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("results", nargs="+", help="results folders (each with pipeline_info/run_stats/run_summary.json)")
ap.add_argument("--out", required=True, help="output prefix (writes <out>.csv and <out>.md)")
a = ap.parse_args()

rows = []
for r in a.results:
    s = json.load(open(os.path.join(r, "pipeline_info", "run_stats", "run_summary.json")))
    rows.append({
        "run": s["label"],
        "compute time (h)": s["wall_clock_h_sum_of_launches"],
        "launches": s["launches"],
        "tasks": s["tasks_executed"],
        "failed tasks": s["tasks_failed"],
        "CPU-h used": s["cpu_h_used"],
        "CPU-h allocated": s["cpu_h_allocated"],
        "CPU efficiency": s["cpu_efficiency"],
        "most tasks at once": s["max_tasks_running"],
        "most CPUs at once": s["max_cpus_allocated"],
        "most memory allocated at once (GB)": s["max_mem_gb_allocated"],
        "most memory used at once (GB)": s["max_peak_rss_gb_sum"],
        "largest task (GB)": s["largest_task_peak_rss_gb"],
        "largest task step": (s["largest_task_process"] or "").replace("CELL2ORGANOID_", ""),
        "longest task (h)": s["longest_task_h"],
        "longest task step": s["longest_task_process"].replace("CELL2ORGANOID_", ""),
        "data read (GB)": s["data_read_gb"],
        "head job (h)": s.get("head_elapsed_h"),
        "head job peak memory (GB)": s.get("head_max_rss_gb"),
    })
t = pd.DataFrame(rows)
t.to_csv(a.out + ".csv", index=False)
with open(a.out + ".md", "w") as fh:
    cols = list(t.columns)
    fh.write("| " + " | ".join(cols) + " |\n|" + "|".join([":---"] + ["---:"] * (len(cols) - 1)) + "|\n")
    for _, row in t.iterrows():
        fh.write("| " + " | ".join("" if pd.isna(v) else str(v) for v in row) + " |\n")
print(t.to_string(index=False))
