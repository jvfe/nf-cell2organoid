#!/usr/bin/env python3
"""Cut a small phuEGO support folder for the test profile from the full support_data_045.

The proteins are the test profile's seed proteins plus each seed's strongest network neighbours
(--neighbours), so the subnetwork stays connected. The network, the raw network, the mean/SD
table, the UniProt map and the Fisher gene sets (--genesets) are restricted to these proteins
(the gene-set term counts recomputed over them), and each seed keeps its similarity file over
them. phuEGO always reads 1,000 random networks, which in the real folder are degree-preserving
rewirings holding every protein: --n-random rewirings of the cut network (double edge swaps,
seeded) are written and files 0-999 link to them in turn. Statistically this is no support
folder; it lets the whole pipeline run on the test data.

    make_test_phuego_support.py --support support_data_045 --seeds seeds/*/*.csv --out phuego_support
"""
import argparse
import csv
import os
import random
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument("--support", required=True)
ap.add_argument("--seeds", nargs="+", required=True, help="seed CSVs of the test profile (Protein column)")
ap.add_argument("--out", required=True)
ap.add_argument("--neighbours", type=int, default=4)
ap.add_argument("--n-random", type=int, default=10)
ap.add_argument("--genesets", nargs="+", default=["P", "RT", "K"])
ap.add_argument("--semsim", default="resnikbma")
a = ap.parse_args()
S, O, sem = a.support, a.out, a.semsim

seeds = set()
for f in a.seeds:
    with open(f, newline="") as fh:
        seeds |= {r["Protein"] for r in csv.DictReader(fh)}
seeds = {p for p in seeds if os.path.isfile(f"{S}/{sem}_sim/{p}.txt") or os.path.isfile(f"{S}/{sem}_sim/{p}_all.txt")}


def edges(path):
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 2:
                yield p[0], p[1], line


nbr = defaultdict(list)
for x, y, line in edges(f"{S}/networks/{sem}.txt"):
    w = float(line.split()[2]) if len(line.split()) > 2 else 1.0
    if x in seeds:
        nbr[x].append((w, y))
    if y in seeds:
        nbr[y].append((w, x))
nodes = set(seeds)
for s in seeds:
    nodes |= {y for _, y in sorted(nbr[s], reverse=True)[:a.neighbours]}

os.makedirs(f"{O}/networks/{sem}_random", exist_ok=True)


def cut_network(src, dst):
    n = 0
    with open(dst, "w") as out:
        for x, y, line in edges(src):
            if x in nodes and y in nodes:
                out.write(line)
                n += 1
    return n


n_net = cut_network(f"{S}/networks/{sem}.txt", f"{O}/networks/{sem}.txt")
cut_network(f"{S}/networks/{sem}_raw.txt", f"{O}/networks/{sem}_raw.txt")


def rewire(src, dst, seed, swaps_per_edge=10):
    """Degree-preserving rewiring by double edge swaps; weights travel with their edge slot."""
    rng = random.Random(seed)
    with open(src) as fh:
        e = [line.split() for line in fh if line.strip()]
    pairs = {frozenset((x, y)) for x, y, *_ in e}
    for _ in range(swaps_per_edge * len(e)):
        i, j = rng.randrange(len(e)), rng.randrange(len(e))
        (a1, b1, *w1), (a2, b2, *w2) = e[i], e[j]
        if len({a1, b1, a2, b2}) < 4:
            continue
        n1, n2 = frozenset((a1, b2)), frozenset((a2, b1))
        if n1 in pairs or n2 in pairs:
            continue
        pairs -= {frozenset((a1, b1)), frozenset((a2, b2))}
        pairs |= {n1, n2}
        e[i], e[j] = [a1, b2, *w1], [a2, b1, *w2]
    with open(dst, "w") as out:
        for row in e:
            out.write("\t".join(row) + "\n")


for i in range(a.n_random):
    rewire(f"{O}/networks/{sem}.txt", f"{O}/networks/{sem}_random/{i}.txt", seed=i)
for i in range(a.n_random, 1000):
    link = f"{O}/networks/{sem}_random/{i}.txt"
    if not os.path.lexists(link):
        os.symlink(f"{i % a.n_random}.txt", link)


def filter_rows(src, dst, keep, header=False):
    with open(src) as fh, open(dst, "w") as out:
        if header:
            out.write(fh.readline())
        for line in fh:
            if keep(line.split("\t")):
                out.write(line)


filter_rows(f"{S}/{sem}_mean_std.txt", f"{O}/{sem}_mean_std.txt", lambda p: p[0] in nodes, header=True)
filter_rows(f"{S}/uniprot_to_gene.tab", f"{O}/uniprot_to_gene.tab", lambda p: p[0].strip() in nodes)
os.makedirs(f"{O}/{sem}_sim", exist_ok=True)
for s in seeds:
    name = f"{s}.txt" if os.path.isfile(f"{S}/{sem}_sim/{s}.txt") else f"{s}_all.txt"
    filter_rows(f"{S}/{sem}_sim/{name}", f"{O}/{sem}_sim/{name}", lambda p: p[1].strip() in nodes, header=True)

os.makedirs(f"{O}/intact", exist_ok=True)
for g in a.genesets:
    counts, terms = defaultdict(int), set()
    with open(f"{S}/intact/{g}.txt") as fh, open(f"{O}/intact/{g}.txt", "w") as out:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] in nodes:
                out.write(line)
                for t in filter(None, p[1:]):
                    counts[t] += 1
                    terms.add(t)
    with open(f"{O}/intact/{g}_count.txt", "w") as out:
        for t in sorted(counts):
            out.write(f"{t}\t{counts[t]}\n")
    filter_rows(f"{S}/intact/{g}_descr.txt", f"{O}/intact/{g}_descr.txt", lambda p: p[0] in terms)

print(f"{len(seeds)} seed proteins, {len(nodes)} proteins, {n_net} network edges, "
      f"{a.n_random} random networks linked as 1,000 -> {O}")
