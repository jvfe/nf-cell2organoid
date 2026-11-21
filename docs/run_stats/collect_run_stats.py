#!/usr/bin/env python3
"""Run statistics of one finished nf-cell2organoid run: wall time, CPU and memory, per task, per
process and over time, from the Nextflow trace and (on SLURM) the cluster accounting.

Inputs
  <results>/pipeline_info/execution_trace_*.txt   every launch of the run (resumes included)
  sacct                                           requested and used CPU and memory of each task
                                                  job (native_id) and of the head job, when SLURM

Outputs (default <results>/pipeline_info/run_stats/)
  tasks.csv               one row per task execution, cached tasks excluded (they ran in an
                          earlier launch, which is in its own trace)
  per_process.csv         tasks, wall hours, CPU hours used and allocated, CPU efficiency, peak
                          memory, per process
  timeseries.csv          per minute: tasks running, CPUs allocated and used, memory allocated and
                          the sum of the peak memory of the running tasks (an upper bound)
  run_summary.json        the run in one record
  resources_over_time.png, per_process.png

Nextflow's own execution_report_*.html and execution_timeline_*.html sit next to the trace and
show the same tasks interactively.

    collect_run_stats.py --results run_end/results --label "routes, end" --head-job 2278930
"""
import argparse
import glob
import json
import os
import re
import shutil
import subprocess

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True, help="the run's --outdir")
ap.add_argument("--out", default=None, help="default <results>/pipeline_info/run_stats")
ap.add_argument("--label", default=None, help="name of the run in the summary and plots")
ap.add_argument("--head-job", default=None, help="SLURM job id of the Nextflow head job")
ap.add_argument("--no-sacct", action="store_true", help="skip SLURM accounting (local or cloud runs)")
a = ap.parse_args()
out = a.out or os.path.join(a.results, "pipeline_info", "run_stats")
os.makedirs(out, exist_ok=True)
label = a.label or os.path.basename(os.path.abspath(a.results))

UNITS = {"B": 1, "KB": 1e3, "MB": 1e6, "GB": 1e9, "TB": 1e12}


def size_gb(v):
    """'1.2 GB', '345 MB', '0', '-' -> GB."""
    if pd.isna(v) or str(v).strip() in ("", "-"):
        return float("nan")
    m = re.match(r"([\d.]+)\s*([KMGT]?B)?", str(v).strip())
    return float(m.group(1)) * UNITS[m.group(2) or "B"] / 1e9 if m else float("nan")


def duration_s(v):
    """Nextflow durations: '345ms', '12.3s', '1m 3s', '2h 5m 3s', '1d 2h'."""
    if pd.isna(v) or str(v).strip() in ("", "-"):
        return float("nan")
    total = 0.0
    for num, unit in re.findall(r"([\d.]+)\s*(ms|d|h|m|s)", str(v)):
        total += float(num) * {"ms": 1e-3, "s": 1, "m": 60, "h": 3600, "d": 86400}[unit]
    return total


def slurm_s(v):
    """sacct times: '[D-]HH:MM:SS', 'MM:SS.mmm'."""
    if not v or v in ("", "INVALID"):
        return float("nan")
    days = 0
    if "-" in v:
        d, v = v.split("-", 1)
        days = int(d)
    parts = [float(p) for p in v.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return days * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]


def slurm_mem_gb(v, ncpu=1, nnode=1):
    """sacct memory: '8G', '512M', '1234K', ReqMem may end in 'c' (per CPU) or 'n' (per node)."""
    if not v:
        return float("nan")
    m = re.match(r"([\d.]+)([KMGT]?)([cn]?)", v)
    if not m:
        return float("nan")
    gb = float(m.group(1)) * {"": 1e-9, "K": 1e-6, "M": 1e-3, "G": 1, "T": 1e3}[m.group(2)]
    return gb * (ncpu if m.group(3) == "c" else 1)


# ---- trace: every launch of the run
traces = sorted(glob.glob(os.path.join(a.results, "pipeline_info", "execution_trace_*.txt")))
if not traces:
    raise SystemExit(f"no execution_trace_*.txt under {a.results}/pipeline_info")
frames = []
for i, f in enumerate(traces):
    d = pd.read_csv(f, sep="\t", dtype=str)
    d["launch"] = i + 1
    frames.append(d)
tr = pd.concat(frames, ignore_index=True)
tr = tr[tr["status"] != "CACHED"].copy()
# launches can differ in trace fields (e.g. a config change between resumes): fill row by row
for col in ("process", "tag", "start", "complete", "cpus", "memory"):
    if col not in tr.columns:
        tr[col] = pd.NA
tr["process"] = tr["process"].fillna(tr["name"].str.replace(r"\s*\(.*\)$", "", regex=True))
tr["process"] = tr["process"].str.split(":").str[-1]
tr["tag"] = tr["tag"].fillna(tr["name"].str.extract(r"\((.*)\)$", expand=False))
tr["realtime_s"] = tr["realtime"].map(duration_s)
tr["duration_s"] = tr["duration"].map(duration_s)
tr["pct_cpu"] = pd.to_numeric(tr["%cpu"].str.rstrip("%"), errors="coerce")
tr["peak_rss_gb"] = tr["peak_rss"].map(size_gb)
tr["read_gb"] = tr["rchar"].map(size_gb) if "rchar" in tr else float("nan")
tr["written_gb"] = tr["wchar"].map(size_gb) if "wchar" in tr else float("nan")
tr["submit"] = pd.to_datetime(tr["submit"], errors="coerce")
tr["end"] = pd.to_datetime(tr["complete"], errors="coerce").fillna(
    tr["submit"] + pd.to_timedelta(tr["duration_s"], unit="s"))
tr["start"] = pd.to_datetime(tr["start"], errors="coerce").fillna(
    tr["end"] - pd.to_timedelta(tr["realtime_s"], unit="s"))
tr["req_cpus"] = pd.to_numeric(tr["cpus"], errors="coerce")
tr["req_mem_gb"] = tr["memory"].map(size_gb)

# ---- SLURM accounting of the task jobs and the head job
use_sacct = not a.no_sacct and shutil.which("sacct") is not None
acct = pd.DataFrame()
head = {}
if use_sacct:
    fmt = "JobID,State,Elapsed,TotalCPU,ReqCPUS,AllocCPUS,ReqMem,MaxRSS,NNodes,NodeList"
    ids = [x for x in tr["native_id"].dropna().astype(str).unique() if x.isdigit()]
    if a.head_job:
        ids.append(str(a.head_job))
    rows = []
    for k in range(0, len(ids), 200):
        res = subprocess.run(["sacct", "-n", "-P", "-j", ",".join(ids[k:k + 200]), f"--format={fmt}"],
                             capture_output=True, text=True, check=False)
        rows += [r.split("|") for r in res.stdout.strip().splitlines() if r]
    if rows:
        s = pd.DataFrame(rows, columns=fmt.split(","))
        s["job"] = s["JobID"].str.split(".").str[0]
        s["step"] = s["JobID"].str.split(".").str[1].fillna("")
        parent = s[s["step"] == ""].set_index("job")
        batch = s[s["step"] == "batch"].set_index("job")
        acct = pd.DataFrame(index=parent.index)
        acct["slurm_state"] = parent["State"]
        acct["node"] = parent["NodeList"]
        acct["alloc_cpus"] = pd.to_numeric(parent["AllocCPUS"], errors="coerce")
        acct["slurm_req_mem_gb"] = [slurm_mem_gb(m, c) for m, c in zip(parent["ReqMem"], acct["alloc_cpus"].fillna(1))]
        acct["elapsed_s"] = parent["Elapsed"].map(slurm_s)
        acct["cpu_s"] = batch["TotalCPU"].map(slurm_s).reindex(acct.index)
        acct["slurm_max_rss_gb"] = batch["MaxRSS"].map(lambda v: slurm_mem_gb(v)).reindex(acct.index)
        if a.head_job and str(a.head_job) in acct.index:
            h = acct.loc[str(a.head_job)]
            head = dict(head_job=str(a.head_job), head_state=h["slurm_state"], head_elapsed_h=round(h["elapsed_s"] / 3600, 2),
                        head_cpus=int(h["alloc_cpus"]), head_mem_gb=h["slurm_req_mem_gb"],
                        head_max_rss_gb=round(h["slurm_max_rss_gb"], 2))

tr["native_id"] = tr["native_id"].astype(str)
if not acct.empty:
    tr = tr.merge(acct, left_on="native_id", right_index=True, how="left")
    tr["req_cpus"] = tr["req_cpus"].fillna(tr["alloc_cpus"])
    tr["req_mem_gb"] = tr["req_mem_gb"].fillna(tr["slurm_req_mem_gb"])
    tr["peak_rss_gb"] = tr["peak_rss_gb"].fillna(tr["slurm_max_rss_gb"])
else:
    tr["cpu_s"] = float("nan")
    tr["node"] = ""
# CPU time used: SLURM's TotalCPU, else Nextflow's %cpu x run time
tr["cpu_s"] = tr["cpu_s"].where(tr["cpu_s"] > 0, tr["pct_cpu"] / 100 * tr["realtime_s"])
tr["alloc_cpu_s"] = tr["req_cpus"] * tr["realtime_s"]
tr["cpu_efficiency"] = tr["cpu_s"] / tr["alloc_cpu_s"]
tr["mem_efficiency"] = tr["peak_rss_gb"] / tr["req_mem_gb"]

keep = ["launch", "process", "tag", "status", "exit", "native_id", "node", "submit", "start", "end",
        "realtime_s", "req_cpus", "cpu_s", "alloc_cpu_s", "cpu_efficiency", "req_mem_gb", "peak_rss_gb", "mem_efficiency",
        "read_gb", "written_gb"]
tasks = tr[[c for c in keep if c in tr.columns]].sort_values("start")
tasks.to_csv(os.path.join(out, "tasks.csv"), index=False)

# ---- per process
g = tasks.groupby("process")
per = pd.DataFrame({
    "tasks": g.size(),
    "failed": g["status"].apply(lambda s: int((s == "FAILED").sum())),
    "wall_h_total": g["realtime_s"].sum() / 3600,
    "wall_min_max": g["realtime_s"].max() / 60,
    "cpus_requested": g["req_cpus"].max(),
    "cpu_h_used": g["cpu_s"].sum() / 3600,
    "cpu_h_allocated": g["alloc_cpu_s"].sum() / 3600,
    "mem_gb_requested": g["req_mem_gb"].max(),
    "peak_rss_gb_median": g["peak_rss_gb"].median(),
    "peak_rss_gb_max": g["peak_rss_gb"].max(),
})
per["cpu_efficiency"] = per["cpu_h_used"] / per["cpu_h_allocated"]
per = per.sort_values("cpu_h_used", ascending=False).round(3)
per.to_csv(os.path.join(out, "per_process.csv"))

# ---- over time, per minute
t0, t1 = tasks["start"].min(), tasks["end"].max()
grid = pd.date_range(t0.floor("min"), t1.ceil("min"), freq="1min")
ts = pd.DataFrame(index=grid)
ok = tasks.dropna(subset=["start", "end"])
rate = (ok["cpu_s"] / ok["realtime_s"].where(ok["realtime_s"] > 0)).fillna(0)
for col, val in (("tasks_running", pd.Series(1.0, index=ok.index)), ("cpus_allocated", ok["req_cpus"].fillna(0)),
                 ("cpus_used", rate), ("mem_gb_allocated", ok["req_mem_gb"].fillna(0)),
                 ("peak_rss_gb_sum", ok["peak_rss_gb"].fillna(0))):
    ts[col] = [float(val[(ok["start"] <= t) & (ok["end"] > t)].sum()) for t in grid]
ts.index.name = "time"
ts["hours_since_start"] = (ts.index - grid[0]).total_seconds() / 3600
ts.round(3).to_csv(os.path.join(out, "timeseries.csv"))

# ---- the run in one record
first_submit = tr["submit"].min()
# each launch separately: an interrupted launch and the gap before a resume are not compute time
per_launch = [dict(launch=int(k), first_task_submitted=str(d["submit"].min()), last_task_finished=str(d["end"].max()),
                   wall_clock_h=round((d["end"].max() - d["submit"].min()).total_seconds() / 3600, 2),
                   tasks_executed=int(len(d)), cpu_h_used=round(d["cpu_s"].sum() / 3600, 2))
              for k, d in tasks.groupby("launch")]
summary = dict(
    label=label, results=os.path.abspath(a.results), launches=len(traces),
    first_task_submitted=str(first_submit), last_task_finished=str(t1),
    wall_clock_h=round((t1 - first_submit).total_seconds() / 3600, 2),
    tasks_executed=int(len(tasks)), tasks_failed=int((tasks["status"] == "FAILED").sum()),
    cpu_h_used=round(tasks["cpu_s"].sum() / 3600, 2), cpu_h_allocated=round(tasks["alloc_cpu_s"].sum() / 3600, 2),
    cpu_efficiency=round(tasks["cpu_s"].sum() / tasks["alloc_cpu_s"].sum(), 3) if tasks["alloc_cpu_s"].sum() else None,
    max_tasks_running=int(ts["tasks_running"].max()), max_cpus_allocated=float(ts["cpus_allocated"].max()),
    max_mem_gb_allocated=round(float(ts["mem_gb_allocated"].max()), 1),
    max_peak_rss_gb_sum=round(float(ts["peak_rss_gb_sum"].max()), 1),
    largest_task_peak_rss_gb=round(float(tasks["peak_rss_gb"].max()), 2),
    largest_task_process=str(tasks.loc[tasks["peak_rss_gb"].idxmax(), "process"]) if tasks["peak_rss_gb"].notna().any() else None,
    longest_task_h=round(float(tasks["realtime_s"].max()) / 3600, 2),
    longest_task_process=str(tasks.loc[tasks["realtime_s"].idxmax(), "process"]),
    data_read_gb=round(float(tasks["read_gb"].sum()), 1), data_written_gb=round(float(tasks["written_gb"].sum()), 1),
    wall_clock_h_sum_of_launches=round(sum(x["wall_clock_h"] for x in per_launch), 2),
    per_launch=per_launch,
    nodes=sorted(x for x in tasks["node"].dropna().unique() if x) if "node" in tasks else [],
    **head,
)
with open(os.path.join(out, "run_summary.json"), "w") as fh:
    json.dump(summary, fh, indent=2, default=str)

# ---- figures
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ALLOC, USED = "#2a78d6", "#eb6834"  # categorical slots 1-2 of the reference palette, validated
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3de"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})

h = ts["hours_since_start"]
fig, axes = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
axes[0].step(h, ts["tasks_running"], where="post", color=ALLOC, lw=2)
axes[0].set_ylabel("tasks running")
axes[1].step(h, ts["cpus_allocated"], where="post", color=ALLOC, lw=2, label="allocated")
axes[1].step(h, ts["cpus_used"], where="post", color=USED, lw=2, label="used (average per task)")
axes[1].set_ylabel("CPUs")
axes[2].step(h, ts["mem_gb_allocated"], where="post", color=ALLOC, lw=2, label="allocated")
axes[2].step(h, ts["peak_rss_gb_sum"], where="post", color=USED, lw=2, label="peak use (sum over running tasks)")
axes[2].set_ylabel("memory (GB)")
axes[2].set_xlabel("hours since the first task")
for ax in axes:
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_ylim(bottom=0)
for ax in axes[1:]:
    ax.legend(frameon=False, loc="upper right", labelcolor=INK)
fig.suptitle(f"{label}: resources over time (wall clock {summary['wall_clock_h']} h, "
             f"{summary['cpu_h_used']} CPU-h used of {summary['cpu_h_allocated']} allocated)", color=INK, fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(out, "resources_over_time.png"), dpi=150)
plt.close(fig)

top = per.head(15).iloc[::-1]
fig, axes = plt.subplots(1, 2, figsize=(10, 0.35 * len(top) + 1.4), sharey=True)
y = range(len(top))
axes[0].barh(y, top["cpu_h_allocated"], color=ALLOC, height=0.7, label="allocated")
axes[0].barh(y, top["cpu_h_used"], color=USED, height=0.4, label="used")
axes[0].set_xlabel("CPU hours")
axes[0].legend(frameon=False, loc="lower right", labelcolor=INK)
axes[1].barh(y, top["mem_gb_requested"], color=ALLOC, height=0.7, label="requested")
axes[1].barh(y, top["peak_rss_gb_max"], color=USED, height=0.4, label="largest task peak")
axes[1].set_xlabel("memory per task (GB)")
axes[1].legend(frameon=False, loc="lower right", labelcolor=INK)
axes[0].set_yticks(list(y), [p.replace("CELL2ORGANOID_", "") for p in top.index])
for ax in axes:
    ax.grid(axis="x", color=GRID, lw=0.8)
fig.suptitle(f"{label}: resources per process (top {len(top)} by CPU hours)", color=INK, fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(out, "per_process.png"), dpi=150)
plt.close(fig)

print(json.dumps(summary, indent=2, default=str))
print(f"written to {out}")
