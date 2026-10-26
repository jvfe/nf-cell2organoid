#!/usr/bin/env python3
"""Preflight for the cell2organoid scripts: the h5ad must carry the cell-type column and the
log-normalised layer, and that layer must look log-scaled (non-negative, max below 30).
Samples up to 4,000 cells so the check is cheap on large objects.

    check_lognorm.py --adata input.h5ad --layer lognorm --celltype-col cell_type
"""
import argparse
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--adata", required=True)
ap.add_argument("--layer", default="lognorm")
ap.add_argument("--celltype-col", default="cell_type")
ap.add_argument("--n-cells", type=int, default=4000)
ap.add_argument("--max-value", type=float, default=30.0)
a = ap.parse_args()

obj = ad.read_h5ad(a.adata, backed="r")
if a.celltype_col not in obj.obs.columns:
    sys.exit(f"ERROR: no '{a.celltype_col}' column in obs of {a.adata}")
if a.layer not in obj.layers:
    sys.exit(f"ERROR: no '{a.layer}' layer in {a.adata}")
M = obj.layers[a.layer]
idx = np.random.default_rng(0).choice(M.shape[0], size=min(a.n_cells, M.shape[0]), replace=False)
S = M[np.sort(idx)]
S = S.toarray() if sp.issparse(S) else np.asarray(S)
mn, mx = float(S.min()), float(S.max())
if mn < -1e-6 or mx > a.max_value:
    sys.exit(f"ERROR: layer '{a.layer}' does not look log-normalised (min={mn:.3f}, max={mx:.1f})")
un = obj.uns.get("normalisation", {})
n_types = obj.obs[a.celltype_col].nunique()
print(f"preflight OK: {obj.n_obs} cells, {obj.n_vars} genes, {n_types} cell types, "
      f"{a.layer} min={mn:.3f} max={mx:.3f}, target_sum={un.get('target_sum')}")
