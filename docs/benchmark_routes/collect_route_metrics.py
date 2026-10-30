#!/usr/bin/env python3
"""Collect the tables of the spatial benchmark runs into one folder for the report.

Arms
  baseline  run_end      scripts 00-13 without spatial weights
  route1    run_in_loop  B+D spatial weights inside script 00 (so in the seeds)
  both      run_both     route 1, then its networks mapped onto the slides as in route 2
  route2    run_end      the baseline networks mapped onto the Visium slides after phuEGO

Route 2 tables are written as route2_*.csv (baseline networks) and both_route2_*.csv (route 1
networks of the both run).

    collect_route_metrics.py --runs ~/scratch/c2s_routes --data ~/scratch/c2s_routes/data --out report_data
"""
import argparse
import ast
import glob
import os
import shutil

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--runs", required=True, help="folder holding run_end/, run_in_loop/ and run_both/")
ap.add_argument("--data", required=True, help="folder holding the inputs (nuclei_per_celltype.csv)")
ap.add_argument("--out", required=True)
ap.add_argument("--kde", default="KDE_0.7")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

ARMS = {"baseline": "run_end", "route1": "run_in_loop", "both": "run_both"}


def res(arm):
    return os.path.join(a.runs, ARMS[arm], "results")


def write(df, name):
    path = os.path.join(a.out, name)
    df.to_csv(path, index=False)
    print(f"{name}: {len(df)} rows")


def celltype_of(run_name):
    return run_name.split("_no_ST_seed_nodes")[0]


# inputs
shutil.copy(os.path.join(a.data, "nuclei_per_celltype.csv"), os.path.join(a.out, "inputs_nuclei.csv"))
for kind in ("per_slide_summary", "prior_ct", "support_lr"):
    frames = []
    for f in sorted(glob.glob(os.path.join(res("route1"), "spatial_prior", f"*_spatial_{kind}.csv"))):
        d = pd.read_csv(f)
        if "condition" not in d.columns:
            d.insert(0, "condition", os.path.basename(f).split("_spatial_")[0])
        frames.append(d)
    if frames:
        write(pd.concat(frames, ignore_index=True), f"spatial_{kind}.csv")

# script 00 high-confidence edges, both arms
cols = ["source", "target", "ligand", "receptor", "annotation_primary_category", "is_autocrine",
        "is_intracellular", "score", "log_score", "q_perm_norm"]
frames = []
for arm in ARMS:
    for f in glob.glob(os.path.join(res(arm), "ccc*", "global", "*", "CCI_highconf_*.csv")):
        d = pd.read_csv(f, usecols=lambda c: c in cols)
        d.insert(0, "condition", os.path.basename(os.path.dirname(f)).split("_CCC")[0])
        d.insert(0, "arm", arm)
        frames.append(d)
write(pd.concat(frames, ignore_index=True), "ccc_highconf_all.csv.gz")

# receptor rankings of script 01 (top 30 per cell type)
frames = []
for arm in ARMS:
    for f in glob.glob(os.path.join(res(arm), "receptor_activity", "*", "global", "*__TOP30.csv")):
        cond, ct = os.path.basename(f).split("__")[:2]
        d = pd.read_csv(f)
        d.insert(0, "rank", range(1, len(d) + 1))
        d.insert(0, "cell_type", ct)
        d.insert(0, "condition", cond)
        d.insert(0, "arm", arm)
        frames.append(d)
write(pd.concat(frames, ignore_index=True), "receptor_rank_all.csv")

# seeds of script 04
frames = []
for arm in ARMS:
    for f in glob.glob(os.path.join(res(arm), "seeds", "*", "global", "*_seed_nodes_phuego_activity_cci__*.csv")):
        d = pd.read_csv(f)
        d.insert(0, "cell_type", celltype_of(os.path.basename(f)))
        d.insert(0, "condition", f.split(os.sep)[-3])
        d.insert(0, "arm", arm)
        frames.append(d)
write(pd.concat(frames, ignore_index=True), "seeds_all.csv.gz")

# phuEGO networks at the KDE the downstream scripts use
nodes, summary = [], []
for arm in ARMS:
    for d in glob.glob(os.path.join(res(arm), "phuego", "*", "global", "*")):
        cond, ct = d.split(os.sep)[-3], celltype_of(os.path.basename(d))
        net = os.path.join(d, "increased", a.kde, "networks")
        n = pd.read_csv(os.path.join(net, "module_net_nodes_attribute.csv"), index_col=0)
        e = pd.read_csv(os.path.join(net, "module_net_edgelist.csv"), index_col=0)
        mod_cols = [c for c in n.columns if c.startswith("is_module_")]
        n["modules"] = n[mod_cols].apply(lambda r: ";".join(c[len("is_module_"):] for c in mod_cols if bool(r[c])), axis=1)
        nodes.append(pd.DataFrame({"arm": arm, "condition": cond, "cell_type": ct, "gene": n["Protein_GeneName"].astype(str),
                                   "is_seed": n["Protein_is_seed"].astype(bool), "modules": n["modules"]}))
        summary.append(dict(arm=arm, condition=cond, cell_type=ct, n_nodes=n["Protein_GeneName"].nunique(),
                            n_seed_nodes=int(n.loc[n["Protein_is_seed"].astype(bool), "Protein_GeneName"].nunique()),
                            n_edges=len(e), n_modules=len(mod_cols)))
write(pd.concat(nodes, ignore_index=True), "network_nodes_all.csv.gz")
write(pd.DataFrame(summary), "network_summary.csv")

# script 06 edges (communication kept by the networks)
cols6 = ["source", "target", "ligand", "receptor", "annotation_primary_category", "score", "log_score", "q_perm_norm"]
frames = []
for arm in ARMS:
    for f in glob.glob(os.path.join(res(arm), "ccc_after_phuego", "global", "*", "custom_layers_top20_receptors", "allLR", "*__edges.csv")):
        d = pd.read_csv(f, usecols=lambda c: c in cols6)
        d.insert(0, "condition", f.split(os.sep)[-4])
        d.insert(0, "arm", arm)
        frames.append(d)
write(pd.concat(frames, ignore_index=True).drop_duplicates(), "ccc06_edges_all.csv.gz")

# script 09: top terms of the control networks
frames = []
for arm in ARMS:
    for f in glob.glob(os.path.join(res(arm), "enrichment_reference", "*", "tables", "new", "global", a.kde, "*", "*",
                                    "ORxFDR__NH__alpha*__top20.csv")):
        parts = f.split(os.sep)
        d = pd.read_csv(f)
        d.insert(0, "cell_type", parts[-2].replace("_no_ST", ""))
        d.insert(0, "library", parts[-3])
        d.insert(0, "arm", arm)
        frames.append(d)
if frames:
    write(pd.concat(frames, ignore_index=True), "enrichment_top_control.csv")

# route 2: the spatial mapping tables and its spot maps, on the baseline and on the both run
for arm, prefix in (("baseline", "route2_"), ("both", "both_route2_")):
    r2 = os.path.join(res(arm), "spatial_network", "global")
    for f in glob.glob(os.path.join(r2, "*.csv")):
        shutil.copy(f, os.path.join(a.out, prefix + os.path.basename(f)))
    os.makedirs(os.path.join(a.out, prefix + "maps"), exist_ok=True)
    for f in glob.glob(os.path.join(r2, "figures", "map_*.png")):
        shutil.copy(f, os.path.join(a.out, prefix + "maps", os.path.basename(f)))
    print(f"{prefix} tables and maps copied")
