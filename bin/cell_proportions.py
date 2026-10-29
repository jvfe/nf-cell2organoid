#!/usr/bin/env python3
"""Cell-type proportions of one condition, in percent, for the --cell-proportions option of
scripts 07 and 08 (which otherwise use the cardiac percentages hard-coded by the authors).

Usage: cell_proportions.py <h5ad> <condition> <celltype_col> <out_csv>
Writes condition,cell_type,proportion with proportion in percent (0-100).
"""
import sys

import anndata as ad

h5ad, condition, celltype_col, out_csv = sys.argv[1:5]

obs = ad.read_h5ad(h5ad, backed="r").obs
if celltype_col not in obs.columns:
    sys.exit(f"obs has no column '{celltype_col}'")

counts = obs[celltype_col].astype(str).value_counts()
table = (100 * counts / counts.sum()).rename("proportion").rename_axis("cell_type").reset_index()
table.insert(0, "condition", condition)
table.to_csv(out_csv, index=False)
