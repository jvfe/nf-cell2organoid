#!/usr/bin/env python3
"""Cut the small test dataset of the pipeline from a CELLxGENE h5ad (schema 4+: raw counts in
.raw.X, gene symbols in var['feature_name'], labels in obs['cell_type']).

Two conditions are written, each a subsample of the cells of one group (e.g. a disease label
or a region), restricted to the most frequent cell types and to a gene panel that keeps the
ligands and receptors of the pipeline's table plus the most variable genes, so that script 00
still finds edges at a size of a few hundred KB per file. The output has layers['counts'],
layers['lognorm'] (log1p of counts per 10,000), obs['cell_type'] path-safe, and gene symbols as
var_names, which is the h5ad contract of the pipeline.

    make_test_data.py --h5ad ischemia_snrna.h5ad --lr-db assets/lr_db_curated.csv \
        --group-col major_labl --groups control=CTRL ischemia=IZ \
        --n-types 5 --cells-per-type 60 --n-genes 1500 --outdir test_data/
"""
import argparse
import os
import re

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--lr-db", required=True)
ap.add_argument("--group-col", required=True, help="obs column that defines the conditions")
ap.add_argument("--groups", nargs="+", required=True, help="name=value pairs: output condition name and the obs value to take")
ap.add_argument("--celltype-col", default="cell_type")
ap.add_argument("--n-types", type=int, default=5, help="most frequent cell types kept (shared across conditions)")
ap.add_argument("--cells-per-type", type=int, default=60)
ap.add_argument("--n-genes", type=int, default=1500)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--outdir", required=True)
a = ap.parse_args()

rng = np.random.default_rng(a.seed)
adata = ad.read_h5ad(a.h5ad)
counts = adata.raw.to_adata() if adata.raw is not None else adata.copy()
if "feature_name" in counts.var.columns:
    counts.var_names = counts.var["feature_name"].astype(str).values
counts.var_names_make_unique()
X = counts.X if sp.issparse(counts.X) else sp.csr_matrix(counts.X)
counts = ad.AnnData(X=X.tocsr(), obs=adata.obs.copy(), var=pd.DataFrame(index=counts.var_names))

def safe(x):
    return re.sub(r"^_+|_+$", "", re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x)))

groups = dict(g.split("=", 1) for g in a.groups)
available = set(counts.obs[a.group_col].astype(str))
missing = [v for v in groups.values() if v not in available]
if missing:
    raise SystemExit(f"values {missing} not in obs['{a.group_col}']; available: {sorted(available)}")
in_groups = counts.obs[a.group_col].astype(str).isin(groups.values())
types = counts.obs.loc[in_groups, a.celltype_col].astype(str).value_counts()
# types present in every condition, then the most frequent
per_group = {v: set(counts.obs.loc[counts.obs[a.group_col].astype(str) == v, a.celltype_col].astype(str)) for v in groups.values()}
shared = set.intersection(*per_group.values())
keep_types = [t for t in types.index if t in shared][: a.n_types]
print("cell types kept:", keep_types)

# gene panel: ligands, receptors and their subunits, plus the most variable genes among the rest
lr = pd.read_csv(a.lr_db)
lr_genes = set()
for col in ("ligand", "receptor"):
    for v in lr[col].astype(str):
        lr_genes.update(v.split("_"))
sel = counts[in_groups & counts.obs[a.celltype_col].astype(str).isin(keep_types)].copy()
# ligand and receptor genes detected in at least 1% of the selected cells, most detected first
det = np.asarray((sel.X > 0).mean(axis=0)).ravel()
det = pd.Series(det, index=sel.var_names)
lr_genes = [g for g in sel.var_names if g in lr_genes and det[g] >= 0.01]
lr_genes = sorted(lr_genes, key=lambda g: -det[g])[: a.n_genes]
n_hv = a.n_genes - len(lr_genes)
hv = []
if n_hv > 0:
    rest = sel[:, [g for g in sel.var_names if g not in set(lr_genes)]].copy()
    sc.pp.normalize_total(rest, target_sum=1e4)
    sc.pp.log1p(rest)
    sc.pp.highly_variable_genes(rest, n_top_genes=n_hv)
    hv = list(rest.var_names[rest.var["highly_variable"]])
panel = lr_genes + hv
print(f"gene panel: {len(lr_genes)} ligand/receptor genes + {len(hv)} variable genes = {len(panel)}")

os.makedirs(a.outdir, exist_ok=True)
for name, value in groups.items():
    rows = []
    for t in keep_types:
        idx = np.where((counts.obs[a.group_col].astype(str) == value) & (counts.obs[a.celltype_col].astype(str) == t))[0]
        rows.extend(rng.choice(idx, size=min(a.cells_per_type, len(idx)), replace=False))
    sub = counts[np.sort(rows), panel].copy()
    sub.obs = pd.DataFrame({"cell_type": [safe(x) for x in sub.obs[a.celltype_col].astype(str)],
                            "donor": sub.obs["donor_id"].astype(str).values if "donor_id" in sub.obs else "NA",
                            "condition": name}, index=sub.obs_names)
    sub.layers["counts"] = sub.X.copy()
    ln = sc.pp.normalize_total(sub, target_sum=1e4, inplace=False)["X"]
    sub.layers["lognorm"] = sc.pp.log1p(ln, copy=True) if not sp.issparse(ln) else ln.log1p()
    sub.uns["normalisation"] = {"target_sum": 1e4, "counts_recoverable": True, "source": os.path.basename(a.h5ad)}
    out = os.path.join(a.outdir, f"kuppe_{name}.h5ad")
    sub.write_h5ad(out, compression="gzip")
    print(f"{name}: {sub.n_obs} cells, {sub.n_vars} genes, {sub.obs['cell_type'].nunique()} types -> {out} ({os.path.getsize(out)/1e3:.0f} KB)")
