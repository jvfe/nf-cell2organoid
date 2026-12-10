#!/usr/bin/env python3
"""Fraction of cells with expression > 0, per gene and cell type, in one condition's h5ad.

Step 10 ranks each cell type's identity markers with it. The cell types are named as the seed and phuEGO steps name
them (characters other than letters, digits, '_', '.' and '-' become '_'), so the columns match the network folders.
Any value above 0 counts, so the log-normalised layer and raw counts give the same table.

    detection_by_celltype.py --adata control.h5ad --layer lognorm --celltype-col cell_type --out detection_control.tsv.gz
"""
import argparse
import re
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def safe_name(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("_")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--adata", required=True)
    ap.add_argument("--layer", default="lognorm", help="layer to read; 'X' for adata.X")
    ap.add_argument("--celltype-col", default="cell_type")
    ap.add_argument("--out", required=True)
    ap.add_argument("--chunk", type=int, default=20000, help="cells read at a time")
    a = ap.parse_args(argv)

    obj = ad.read_h5ad(a.adata, backed="r")
    if a.celltype_col not in obj.obs.columns:
        sys.exit(f"ERROR: no '{a.celltype_col}' column in obs of {a.adata}")
    if a.layer != "X" and a.layer not in obj.layers:
        sys.exit(f"ERROR: no '{a.layer}' layer in {a.adata}")
    src = obj.X if a.layer == "X" else obj.layers[a.layer]
    labels = obj.obs[a.celltype_col].astype(str).map(safe_name).to_numpy()
    cts = sorted(set(labels))
    idx = {c: i for i, c in enumerate(cts)}
    lab_i = np.array([idx[c] for c in labels])
    det = np.zeros((len(cts), obj.n_vars))
    for start in range(0, obj.n_obs, a.chunk):
        block = src[start:start + a.chunk]
        block = block.tocsr() if sp.issparse(block) else sp.csr_matrix(np.asarray(block))
        block = (block > 0).astype(np.float64)
        G = sp.csr_matrix((np.ones(block.shape[0]), (lab_i[start:start + a.chunk], np.arange(block.shape[0]))),
                          shape=(len(cts), block.shape[0]))
        det += (G @ block).toarray()
    n = np.bincount(lab_i, minlength=len(cts)).astype(float)
    frac = det / n[:, None]
    out = pd.DataFrame(frac.T, index=pd.Index(obj.var_names.astype(str), name="gene"), columns=cts)
    out = out[~out.index.duplicated()]
    out.round(6).to_csv(a.out, sep="\t", compression={"method": "gzip", "mtime": 0} if a.out.endswith(".gz") else None)
    print(f"{a.adata}: {obj.n_obs} cells, {len(out)} genes, {len(cts)} cell types ("
          + ", ".join(f"{c} {int(k)}" for c, k in zip(cts, n)) + f") -> {a.out}")


if __name__ == "__main__":
    main()
