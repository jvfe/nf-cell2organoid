#!/usr/bin/env python3
"""Preflight for the Visium slides of one condition, run at the start of a spatial run so that
a slide the spatial steps cannot use fails in minutes rather than after phuEGO. It reads each
slide with the same helpers as compute_spatial_prior.py (coordinates, in-tissue spots,
cell-type abundance columns, gene symbols) and compares it with the single-cell h5ad of the
condition.

Errors (exit 1): no spot coordinates, no in-tissue spots, no abundance column, no abundance
column matching a single-cell label, or too few genes shared with the single-cell data (for
example Ensembl IDs instead of symbols). Warnings: single-cell labels absent from the slide,
abundance columns that match no label, abundances that look like a one-hot of a label column,
no in_tissue column.

    check_spatial.py --condition control --sc-h5ad control.h5ad \
        --visium-h5ads a.h5ad b.h5ad --slide-ids A B --out control_spatial_check.csv
"""
import argparse
import sys

import anndata as ad
import numpy as np
import pandas as pd

from compute_spatial_prior import (
    extract_spot_abundances,
    extract_visium_lognorm,
    get_sc_celltypes,
    get_spot_coordinates,
)

ap = argparse.ArgumentParser()
ap.add_argument("--condition", required=True)
ap.add_argument("--sc-h5ad", required=True)
ap.add_argument("--sc-celltype-col", default="cell_type")
ap.add_argument("--visium-h5ads", nargs="+", required=True)
ap.add_argument("--slide-ids", nargs="+", required=True)
ap.add_argument("--celltype-cols", default=None, help="explicit abundance columns, as --spatial_celltype_cols")
ap.add_argument("--min-shared-genes", type=int, default=500)
ap.add_argument("--out", required=True)
a = ap.parse_args()

if len(a.slide_ids) != len(a.visium_h5ads):
    sys.exit("ERROR: --slide-ids and --visium-h5ads differ in length")

sc = ad.read_h5ad(a.sc_h5ad, backed="r")
if a.sc_celltype_col not in sc.obs.columns:
    sys.exit(f"ERROR: no '{a.sc_celltype_col}' column in obs of {a.sc_h5ad}")
sc_genes = set(map(str, sc.var_names))
sc_ct_map = get_sc_celltypes(a.sc_h5ad, a.sc_celltype_col)
sc_labels = set(sc_ct_map.values())

rows = []
for slide_id, path in zip(a.slide_ids, a.visium_h5ads):
    errors, warnings = [], []
    vis = ad.read_h5ad(path)
    n_spots = vis.n_obs

    if "in_tissue" in vis.obs.columns:
        vis = vis[(vis.obs["in_tissue"].astype(float) == 1.0).to_numpy()].copy()
        if vis.n_obs == 0:
            errors.append("no spot has in_tissue == 1")
    else:
        warnings.append("no obs['in_tissue'] column, so every spot is treated as tissue")

    coords_source = ""
    try:
        get_spot_coordinates(vis)
        coords_source = "obsm['spatial']" if "spatial" in vis.obsm else "obs['array_row','array_col']"
    except ValueError as exc:
        errors.append(str(exc))

    matched, unmatched, missing, one_hot = [], [], sorted(sc_labels), False
    try:
        ab = extract_spot_abundances(vis, a.celltype_cols, sc_ct_map)
        matched = sorted(c for c in ab.columns if c in sc_labels)
        unmatched = sorted(c for c in ab.columns if c not in sc_labels)
        missing = sorted(sc_labels - set(ab.columns))
        vals = ab.to_numpy(dtype=float)
        one_hot = bool(vals.size) and np.isin(vals, (0.0, 1.0)).all() and np.allclose(vals.sum(axis=1), 1.0)
    except ValueError as exc:
        errors.append(str(exc))
    if a.celltype_cols and not matched and not errors:
        errors.append(f"none of --spatial_celltype_cols ({a.celltype_cols}) is an obs column matching a single-cell label")
    elif not matched and not errors:
        errors.append(f"no abundance column matches a single-cell label of '{a.sc_celltype_col}'")
    if missing and matched:
        warnings.append(f"single-cell labels absent from the slide: {', '.join(missing)}")
    if unmatched:
        warnings.append(f"abundance columns matching no single-cell label: {', '.join(unmatched)}")
    if one_hot:
        warnings.append("abundances are 0/1 with one type per spot: a label column was one-hot encoded, "
                        "not deconvolution proportions")

    _, sym_to_idx = extract_visium_lognorm(vis)
    n_shared = len(sc_genes & set(sym_to_idx))
    if n_shared < a.min_shared_genes:
        errors.append(f"only {n_shared} genes shared with the single-cell data (minimum {a.min_shared_genes}); "
                      "are the slide genes Ensembl IDs without var['feature_name']?")

    for msg in warnings:
        print(f"WARNING [{a.condition}/{slide_id}]: {msg}", file=sys.stderr)
    for msg in errors:
        print(f"ERROR [{a.condition}/{slide_id}]: {msg}", file=sys.stderr)
    rows.append({
        "condition": a.condition,
        "slide_id": slide_id,
        "n_spots": n_spots,
        "n_in_tissue": vis.n_obs,
        "coordinates": coords_source,
        "n_matched_celltypes": len(matched),
        "missing_celltypes": ";".join(missing) if matched else "",
        "unmatched_columns": ";".join(unmatched),
        "n_shared_genes": n_shared,
        "status": "error" if errors else ("warning" if warnings else "ok"),
        "messages": " | ".join(errors + warnings),
    })

report = pd.DataFrame(rows)
report.to_csv(a.out, index=False)
n_err = int((report["status"] == "error").sum())
if n_err:
    sys.exit(f"ERROR: {n_err} of {len(report)} slides of '{a.condition}' cannot be used by the spatial steps; see {a.out}")
print(f"spatial preflight OK: {len(report)} slides of '{a.condition}', "
      f"{int((report['status'] == 'warning').sum())} with warnings")
