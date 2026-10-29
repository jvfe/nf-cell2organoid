#!/usr/bin/env python3
"""Build the full-data snRNA-seq inputs of the three-run spatial benchmark (baseline, route 1 with
spatial weights at the seeds, route 2 with spatial mapping after phuEGO) from the Kuppe et al. 2022
CELLxGENE object (raw counts in .raw.X, gene symbols in var['feature_name']).

Every nucleus of the chosen lineages in each region is kept, with the full transcriptome minus genes
detected in fewer than --min-cells nuclei of that condition. Labels are Kuppe's own
`cell_type_original`, so they match the cell2location proportions of the Visium slides. The output
follows the pipeline's h5ad contract: layers['counts'], layers['lognorm'] (log1p of counts per
10,000), a path-safe obs['cell_type'] and gene symbols as var_names.

    build_full_inputs.py --h5ad all_snrna.h5ad --outdir data \\
        --groups control=CTRL ischemia=IZ fibrotic=FZ
"""
import argparse
import os
import re

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

LINEAGES = ["Cardiomyocyte", "Fibroblast", "Endothelial", "Myeloid", "Pericyte",
            "Lymphoid", "Cycling cells", "vSMCs", "Neuronal"]

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--groups", nargs="+", required=True, help="name=value pairs of output condition and major_labl value")
ap.add_argument("--group-col", default="major_labl")
ap.add_argument("--celltype-col", default="cell_type_original")
ap.add_argument("--lineages", nargs="+", default=LINEAGES)
ap.add_argument("--min-cells", type=int, default=10)
a = ap.parse_args()


def safe(x):
    return re.sub(r"^_+|_+$", "", re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x)))


adata = ad.read_h5ad(a.h5ad)
symbols = adata.raw.var["feature_name"].astype(str).values if adata.raw is not None else adata.var["feature_name"].astype(str).values
X = adata.raw.X if adata.raw is not None else adata.X
X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
obs = adata.obs
del adata

groups = dict(g.split("=", 1) for g in a.groups)
os.makedirs(a.outdir, exist_ok=True)
rows = []
for name, value in groups.items():
    keep = (obs[a.group_col].astype(str) == value) & obs[a.celltype_col].astype(str).isin(a.lineages)
    idx = np.flatnonzero(keep.to_numpy())
    Xc = X[idx]
    n_det = np.asarray((Xc > 0).sum(axis=0)).ravel()
    genes = np.flatnonzero(n_det >= a.min_cells)
    Xc = Xc[:, genes].astype(np.float32)
    var = pd.DataFrame(index=pd.Index(symbols[genes], name=None))
    sub = ad.AnnData(X=Xc, var=var, obs=pd.DataFrame({
        "cell_type": [safe(x) for x in obs[a.celltype_col].astype(str).values[idx]],
        "donor": obs["donor_id"].astype(str).values[idx],
        "patient_region_id": obs["patient_region_id"].astype(str).values[idx],
        "condition": name,
    }, index=obs.index[idx]))
    sub.var_names_make_unique()
    sub.layers["counts"] = sub.X.copy()
    lib = np.asarray(sub.X.sum(axis=1)).ravel()
    ln = sp.diags((1e4 / np.maximum(lib, 1)).astype(np.float32)) @ sub.X
    ln = ln.tocsr()
    ln.data = np.log1p(ln.data)
    sub.layers["lognorm"] = ln
    sub.X = sub.layers["lognorm"].copy()
    sub.uns["normalisation"] = {"target_sum": 1e4, "counts_recoverable": True, "source": os.path.basename(a.h5ad)}
    out = os.path.join(a.outdir, f"kuppe_{name}.h5ad")
    sub.write_h5ad(out, compression="gzip")
    counts = sub.obs["cell_type"].value_counts()
    print(f"{name}: {sub.n_obs} nuclei, {sub.n_vars} genes -> {out}")
    print("  " + ", ".join(f"{k} {v}" for k, v in counts.items()))
    rows += [dict(condition=name, cell_type=k, n_nuclei=int(v), n_genes=sub.n_vars,
                  donors=";".join(sorted(sub.obs["donor"].unique()))) for k, v in counts.items()]
pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "nuclei_per_celltype.csv"), index=False)
