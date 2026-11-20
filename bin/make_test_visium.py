#!/usr/bin/env python3
"""Cut a small Visium test slide from a deconvolved Visium h5ad, matching the single-cell test
data: a contiguous window of spots (so that neighbourhoods exist), the genes of the
single-cell test h5ad, raw counts in X, obsm['spatial'], obs['in_tissue'], and one abundance
column per single-cell test label, summed from the slide's finer cell2location columns.

    make_test_visium.py --visium control__control_P17.h5ad --sc-h5ad kuppe_control.h5ad \
        --map Cardiomyocyte=Ventr_CM Fibroblast=FB,Act_FB ... --n-spots 400 \
        --out kuppe_control_visium.h5ad
"""
import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--visium", required=True)
ap.add_argument("--sc-h5ad", required=True)
ap.add_argument("--map", nargs="+", required=True, help="label=col1,col2 pairs: test label and the slide columns summed into it")
ap.add_argument("--n-spots", type=int, default=400)
ap.add_argument("--out", required=True)
a = ap.parse_args()

vis = ad.read_h5ad(a.visium)
if "in_tissue" in vis.obs.columns:
    vis = vis[vis.obs["in_tissue"].astype(int) == 1].copy()
genes = ad.read_h5ad(a.sc_h5ad, backed="r").var_names
genes = [g for g in genes if g in set(vis.var_names)]

# the n spots nearest to the tissue centre form one contiguous patch
xy = np.asarray(vis.obsm["spatial"], dtype=float)[:, :2]
order = np.argsort(((xy - np.median(xy, axis=0)) ** 2).sum(axis=1))[: a.n_spots]
sub = vis[np.sort(order), genes].copy()

X = sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)
obs = sub.obs[["in_tissue", "array_row", "array_col"]].copy()
for pair in a.map:
    label, cols = pair.split("=")
    obs[label] = sub.obs[cols.split(",")].astype(float).sum(axis=1).to_numpy()

out = ad.AnnData(X=X.astype(np.float32), obs=obs, var=pd.DataFrame(index=genes))
out.obsm["spatial"] = np.asarray(sub.obsm["spatial"], dtype=float)
out.write_h5ad(a.out, compression="gzip")
print(f"{a.out}: {out.n_obs} spots, {out.n_vars} genes, labels {[p.split('=')[0] for p in a.map]}")
