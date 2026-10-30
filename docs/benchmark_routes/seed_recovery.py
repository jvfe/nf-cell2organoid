#!/usr/bin/env python3
"""Are the seeds that only route 1 uses reached by the baseline networks after propagation?

Route 2 maps the baseline networks, so a route 1 seed that is not in a baseline network is one
route 2 cannot check. Everything is compared by gene symbol: phuEGO's start seeds and the
proteins of its RWR universe are UniProt IDs, mapped with the pipeline's uniprot_to_gene.tab;
network nodes carry their gene name.

For every condition, cell type and KDE cutoff:
  route1_only    start-seed symbols of route 1 that are not start seeds of the baseline
  baseline_only  the reverse
  ..._in_base / ..._in_r1   how many of them are nodes of the baseline / route 1 network
  chance_base    share of the non-seed symbols of the universe that are in the baseline network,
                 i.e. how often a random non-seed gene would be reached

    seed_recovery.py --baseline <run_end/results> --route1 <run_in_loop/results> \
        --uniprot-map assets/uniprot_to_gene.tab --out data
"""
import argparse
import glob
import os

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--baseline", required=True, help="results folder of the run without spatial weights (run_end)")
ap.add_argument("--route1", required=True, help="results folder of the in_loop run")
ap.add_argument("--uniprot-map", required=True, help="headerless UniProt <tab> symbol table")
ap.add_argument("--out", required=True)
ap.add_argument("--kde", nargs="+", default=["KDE_0.7", "KDE_0.5", "KDE_optimal"])
a = ap.parse_args()

umap = pd.read_csv(a.uniprot_map, sep="\t", header=None, names=["uniprot", "symbol"]).drop_duplicates("uniprot")
umap = dict(zip(umap.uniprot, umap.symbol))
SOURCE_RANK = {"receptor_activity": 0, "tf_activity": 1, "deg_fill": 2}
ARMS = {"baseline": a.baseline, "route1": a.route1}


def symbols(ids):
    return {umap[i] for i in ids if i in umap}


def phuego_dir(res, cond, ct):
    hits = glob.glob(os.path.join(res, "phuego", cond, "global", f"{ct}_no_ST_seed_nodes*"))
    return hits[0] if hits else None


def seed_sources(res, cond, ct):
    """Symbol -> seed source in script 04's seed table (receptor > TF > DEG fill)."""
    f = glob.glob(os.path.join(res, "seeds", cond, "global", f"{ct}_no_ST_seed_nodes_phuego_activity_cci__*.csv"))[0]
    s = pd.read_csv(f)
    s = s.assign(r=s.seed_source.map(SOURCE_RANK)).sort_values("r").drop_duplicates("SYMBOL")
    return dict(zip(s.SYMBOL, s.seed_source))


counts, genes = [], []
for cond in ["control", "ischemia", "fibrotic"]:
    cts = sorted({os.path.basename(d).split("_no_ST")[0] for d in glob.glob(os.path.join(a.baseline, "phuego", cond, "global", "*"))})
    for ct in cts:
        d = {arm: phuego_dir(res, cond, ct) for arm, res in ARMS.items()}
        if None in d.values():
            continue
        seeds = {arm: symbols(pd.read_csv(os.path.join(p, "start_seeds.txt"), sep="\t").uniprotid) for arm, p in d.items()}
        universe = symbols(pd.read_csv(os.path.join(d["baseline"], "rwr_scores.txt"), sep="\t", usecols=[0]).uniprotid)
        src = {arm: seed_sources(ARMS[arm], cond, ct) for arm in ARMS}
        only = {"route1": seeds["route1"] - seeds["baseline"], "baseline": seeds["baseline"] - seeds["route1"]}
        for kde in a.kde:
            nets = {}
            for arm, p in d.items():
                f = os.path.join(p, "increased", kde, "networks", "module_net_nodes_attribute.csv")
                nets[arm] = pd.read_csv(f, index_col=0) if os.path.exists(f) else None
            if any(n is None for n in nets.values()):
                continue
            nodes = {arm: set(n.Protein_GeneName.astype(str)) for arm, n in nets.items()}
            non_seed = universe - seeds["baseline"]
            counts.append(dict(kde=kde, condition=cond, cell_type=ct,
                               seeds_baseline=len(seeds["baseline"]), seeds_route1=len(seeds["route1"]),
                               route1_only=len(only["route1"]), baseline_only=len(only["baseline"]),
                               route1_only_in_base=len(only["route1"] & nodes["baseline"]),
                               route1_only_in_r1=len(only["route1"] & nodes["route1"]),
                               route1_only_in_both=len(only["route1"] & nodes["baseline"] & nodes["route1"]),
                               baseline_only_in_r1=len(only["baseline"] & nodes["route1"]),
                               baseline_only_in_base=len(only["baseline"] & nodes["baseline"]),
                               chance_base=len(non_seed & nodes["baseline"]) / len(non_seed)))
            mods = {}
            n = nets["baseline"]
            mcols = [c for c in n.columns if c.startswith("is_module_")]
            for g, row in n.set_index("Protein_GeneName")[mcols].iterrows():
                mods.setdefault(str(g), set()).update(c[len("is_module_"):] for c in mcols if bool(row[c]))
            for arm, other in (("route1", "baseline"), ("baseline", "route1")):
                for g in sorted(only[arm]):
                    genes.append(dict(kde=kde, condition=cond, cell_type=ct, seed_of=arm, symbol=g,
                                      seed_source=src[arm].get(g, "unknown"),
                                      in_base_net=g in nodes["baseline"], in_r1_net=g in nodes["route1"],
                                      base_modules=";".join(sorted(mods.get(g, set())))))

counts, genes = pd.DataFrame(counts), pd.DataFrame(genes)
os.makedirs(a.out, exist_ok=True)
counts.to_csv(os.path.join(a.out, "derived_seed_recovery.csv"), index=False)
genes.to_csv(os.path.join(a.out, "derived_seed_recovery_genes.csv"), index=False)

for kde, t in counts.groupby("kde", sort=False):
    s = t.sum(numeric_only=True)
    exp = (t.route1_only * t.chance_base).sum()
    print(f"{kde}: route 1-only seeds {int(s.route1_only)}, in baseline networks {int(s.route1_only_in_base)} "
          f"({s.route1_only_in_base / s.route1_only:.1%}; chance {exp:.1f}), in route 1 networks {int(s.route1_only_in_r1)}; "
          f"baseline-only seeds {int(s.baseline_only)}, in route 1 networks {int(s.baseline_only_in_r1)}")
