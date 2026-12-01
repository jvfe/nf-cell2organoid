#!/usr/bin/env python3
"""Prepare one seed list for a phuEGO-only run (module PHUEGO).

The logic of steps 0 to 2 of script 05 (bin/05_prepare_phuego_input.sh), for any semantic
similarity and for two seed formats:

  - a phuEGO seed file: two tab-separated columns without a header, the UniProt accession and
    the score; positive scores seed the "increased" networks, negative ones the "decreased";
  - a seed CSV of step 07b (Protein,SYMBOL,RWRS,seed_source): the layer file is then written from
    seed_source (receptor_layer, tf_layer), as script 05 does.

    prepare_seed_list.py --seeds FILE [--layers FILE] --support DIR --semsim resnikbma --out DIR

Writes into --out:
  seeds.txt           the seeds phuEGO can propagate from (phuEGO -i)
  dropped.txt         every other row, with the reason (no <semsim> similarity, zero or invalid score)
  layers.txt          the layer file restricted to seeds.txt (phuEGO -ldpath), when there is one
  seed_summary.tsv    counts: rows, kept, dropped, increased, decreased, per layer
  support_shadow/     the support folder linked whole, with <semsim>_sim/ cut to seeds.txt (phuEGO -sf)
  skipped.txt         only when fewer than 5 seeds remain; phuEGO is then not run

An accession may appear twice with opposite signs (a phosphoprotein with sites going up and down):
phuEGO then seeds it in both directions. Within one direction phuEGO keeps whichever line comes
last; here the largest |score| is kept, so the result does not depend on the row order, and the
other lines go to dropped.txt. A layer file of more than two layers is an error: phuEGO would ignore
the extra layers.
"""
import argparse
import csv
import math
import os
import sys

MIN_SEEDS = 5   # script 05 skips phuEGO below 5 supported seeds
CSV_LAYERS = {"receptor_activity": "receptor_layer", "tf_activity": "tf_layer"}

ap = argparse.ArgumentParser()
ap.add_argument("--seeds", required=True)
ap.add_argument("--layers", help="phuEGO custom layer file: up to two lines of name<TAB>accessions")
ap.add_argument("--support", required=True)
ap.add_argument("--semsim", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()

support = os.path.realpath(a.support)
sim_dir = os.path.join(support, f"{a.semsim}_sim")
if not os.path.isdir(sim_dir):
    sys.exit(f"Missing: {sim_dir} (the support folder has no {a.semsim} similarities)")
os.makedirs(a.out, exist_ok=True)


def number(value):
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


# ---- read the seeds ---------------------------------------------------------------------------
rows, dropped, layers = [], [], []   # rows: (accession, score); layers: [(name, [accessions])]
with open(a.seeds, newline="") as fh:
    first = fh.readline()
    fh.seek(0)
    if first.startswith("Protein,"):   # step 07b seed CSV
        by_layer = {name: [] for name in CSV_LAYERS.values()}
        for r in csv.DictReader(fh):
            acc = (r.get("Protein") or "").strip()
            if acc == "" or acc.lower() in ("na", "nan"):
                continue
            score = number(r.get("RWRS"))
            if score is None:
                dropped.append((acc, r.get("RWRS", ""), "invalid score"))
                continue
            rows.append((acc, score))
            if r.get("seed_source") in CSV_LAYERS:
                by_layer[CSV_LAYERS[r["seed_source"]]].append(acc)
        layers = list(by_layer.items())
    else:   # phuEGO seed file
        for i, line in enumerate(fh, 1):
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                sys.exit(f"{a.seeds} line {i}: expected accession<TAB>score, got {line.strip()!r}")
            acc, score = parts[0].strip(), number(parts[1])
            if score is None:
                dropped.append((acc, parts[1].strip(), "invalid score"))
                continue
            rows.append((acc, score))

# one score per accession and direction (phuEGO's seeds_pos / seeds_neg), the largest |score|
n_rows = len(rows) + len(dropped)
best = {}
for i, (acc, score) in enumerate(rows):
    key = (acc, (score > 0) - (score < 0)) if score else (acc, 0, i)   # zero scores are dropped below
    if key not in best or abs(score) > abs(rows[best[key]][1]):
        best[key] = i
keep = set(best.values())
direction = {1: "increased", -1: "decreased"}
for i, (acc, score) in enumerate(rows):
    if i not in keep:
        sign = (score > 0) - (score < 0)
        dropped.append((acc, score, f"repeated: the {direction[sign]} score of largest magnitude is kept"))
rows = [r for i, r in enumerate(rows) if i in keep]

if a.layers:
    with open(a.layers) as fh:
        lines = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    if len(lines) > 2:
        sys.exit(f"{a.layers}: phuEGO reads at most two layers, the file has {len(lines)}")
    layers = [(ln[0].strip(), [x.strip() for x in ln[1:] if x.strip()]) for ln in lines]


# ---- keep the seeds phuEGO can propagate from ---------------------------------------------------
def sim_file(acc):
    for name in (f"{acc}_all.txt", f"{acc}.txt"):
        if os.path.isfile(os.path.join(sim_dir, name)):
            return name
    return None


kept = []
for acc, score in rows:
    if score == 0:
        dropped.append((acc, score, "zero score"))
    elif sim_file(acc) is None:
        dropped.append((acc, score, f"no {a.semsim} similarity"))
    else:
        kept.append((acc, score))

with open(os.path.join(a.out, "seeds.txt"), "w") as fh:
    fh.writelines(f"{acc}\t{score:g}\n" for acc, score in kept)
with open(os.path.join(a.out, "dropped.txt"), "w") as fh:
    fh.write("accession\tscore\treason\n")
    fh.writelines(f"{acc}\t{score}\t{why}\n" for acc, score, why in dropped)

kept_ids = {acc for acc, _ in kept}
summary = [("rows", n_rows),
           ("kept", len(kept)), ("dropped", len(dropped)),
           ("increased", sum(1 for _, s in kept if s > 0)), ("decreased", sum(1 for _, s in kept if s < 0))]
if layers:
    with open(os.path.join(a.out, "layers.txt"), "w") as fh:
        for name, members in layers:
            members = [m for m in members if m in kept_ids]
            fh.write("\t".join([name] + members) + "\n")
            summary.append((f"layer:{name}", len(members)))
with open(os.path.join(a.out, "seed_summary.tsv"), "w") as fh:
    fh.writelines(f"{k}\t{v}\n" for k, v in summary)
print("; ".join(f"{k}={v}" for k, v in summary))

if len(kept) < MIN_SEEDS:
    msg = f"Too few seeds with {a.semsim} support (N={len(kept)}). Skipping."
    print(msg)
    with open(os.path.join(a.out, "skipped.txt"), "w") as fh:
        fh.write(msg + "\n")
    sys.exit(0)

# ---- shadow support folder: everything linked whole, <semsim>_sim/ cut to the kept seeds -------
shadow = os.path.join(a.out, "support_shadow")
os.makedirs(os.path.join(shadow, f"{a.semsim}_sim"), exist_ok=True)
for item in os.listdir(support):
    if item != f"{a.semsim}_sim":
        os.symlink(os.path.join(support, item), os.path.join(shadow, item))
for acc in sorted(kept_ids):
    os.symlink(os.path.join(sim_dir, sim_file(acc)), os.path.join(shadow, f"{a.semsim}_sim", f"{acc}_all.txt"))
