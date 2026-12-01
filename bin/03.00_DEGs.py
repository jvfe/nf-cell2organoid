#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
AUTHOR: Iguaracy Sousa, Postdoc EMBL-EBI

Cell-type DEG analysis for scRNA-seq, one h5ad at a time (written for cardiac data; any tissue).

Designed to be driven by a SLURM array job (one task per dataset), mirroring
the 02_tf_activity.py CLI:

    python 03_celltype_degs.py \
        --adata   /path/to/dataset.h5ad \
        --celltype-col cell_type \
        --layer   logcounts \
        --outdir  /path/to/out/<cond>

INPUT : one h5ad file
OUTPUT: one DEG table per cell type, plus a combined table, in --outdir
"""

import argparse
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
def safe_name(x: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x)).strip("_")


def get_matrix(adata, layer=None):
    if layer is not None and layer in adata.layers:
        return adata.layers[layer]
    return adata.X


def looks_log_normalized(matrix, n_sample=2000):
    """Heuristic: does this matrix look log1p-normalized rather than raw counts?

    Returns (is_lognorm: bool, reason: str). Samples up to n_sample rows so it
    stays cheap on large objects.
    """
    m = matrix
    if sp.issparse(m):
        if m.shape[0] > n_sample:
            idx = np.random.default_rng(0).choice(m.shape[0], n_sample, replace=False)
            m = m[idx]
        data = m.data
    else:
        if m.shape[0] > n_sample:
            idx = np.random.default_rng(0).choice(m.shape[0], n_sample, replace=False)
            m = m[idx]
        data = np.asarray(m).ravel()

    if data.size == 0:
        return False, "matrix is empty"

    if np.any(data < 0):
        return False, "contains negative values (not log1p counts)"

    nz = data[data > 0]
    if nz.size == 0:
        return False, "all-zero sample"

    max_val = float(nz.max())
    # raw counts are integers; log-normalized values are fractional
    frac_integer = float(np.mean(np.isclose(nz, np.round(nz))))

    if frac_integer > 0.99:
        return False, f"values look integer-valued (likely raw counts, max={max_val:.1f})"
    if max_val > 30:
        return False, f"max value {max_val:.1f} too large for log1p data (likely linear/normalized counts)"
    return True, f"fractional values, max={max_val:.2f}"


def resolve_de_layer(ad, preferred, counts_layer, target_sum, force_rebuild=False):
    """Pick the matrix to use for DE, mirroring the CCC pipeline's logic.

    Priority:
      1) the preferred log layer, if present and it looks log-normalized
         (skipped when force_rebuild=True);
      2) a log1p matrix built on the fly from the raw counts layer;
      3) adata.X, only if X itself looks log-normalized.
    Returns (layer_name_or_None, description). Raises if nothing is usable.
    """
    # 1) preferred log layer
    if not force_rebuild and preferred in ad.layers:
        is_log, reason = looks_log_normalized(ad.layers[preferred])
        if is_log:
            return preferred, f"existing layer '{preferred}' ({reason})"
        warnings.warn(
            f"Layer '{preferred}' is present but does not look log-normalized "
            f"({reason}); will build from counts instead."
        )

    # 2) build log1p from raw counts
    if counts_layer in ad.layers:
        cmat = ad.layers[counts_layer]
        cmin = cmat.data.min() if (sp.issparse(cmat) and cmat.nnz) else (
            0.0 if sp.issparse(cmat) else float(np.asarray(cmat).min()))
        if cmin < 0:
            raise ValueError(
                f"Counts layer '{counts_layer}' has negative values; it is not raw "
                f"counts and cannot be safely normalized."
            )
        ad.layers["_deg_lognorm"] = cmat.copy()
        sc.pp.normalize_total(ad, target_sum=target_sum, layer="_deg_lognorm")
        sc.pp.log1p(ad, layer="_deg_lognorm")
        return "_deg_lognorm", (f"built from layer '{counts_layer}' "
                                f"(normalize_total target_sum={target_sum:g} + log1p)")

    # 3) fall back to X only if it is already log-normalized
    is_log, reason = looks_log_normalized(ad.X)
    if is_log:
        return None, f"adata.X ({reason})"

    raise ValueError(
        f"No usable expression matrix: layer '{preferred}' absent/not log-normalized, "
        f"counts layer '{counts_layer}' absent, and adata.X does not look "
        f"log-normalized ({reason}). Available layers: {list(ad.layers.keys())}."
    )


def mean_expr(matrix):
    if sp.issparse(matrix):
        return np.asarray(matrix.mean(axis=0)).ravel()
    return np.asarray(matrix.mean(axis=0)).ravel()


def pct_expr(matrix):
    if sp.issparse(matrix):
        return np.asarray((matrix > 0).mean(axis=0)).ravel()
    return np.asarray((matrix > 0).mean(axis=0)).ravel()


def compute_group_stats(adata, cell_type, groupby_key, layer=None):
    x = get_matrix(adata, layer=layer)
    labels = adata.obs[groupby_key].astype(str).values

    mask_in = labels == str(cell_type)
    mask_out = ~mask_in

    x_in = x[mask_in]
    x_out = x[mask_out]

    mean_in = mean_expr(x_in)
    mean_out = mean_expr(x_out)

    pct_in = pct_expr(x_in) * 100.0
    pct_out = pct_expr(x_out) * 100.0

    avg_log2fc = np.log2(mean_in + 1e-9) - np.log2(mean_out + 1e-9)

    return pd.DataFrame({
        "gene": adata.var_names.astype(str),
        "avg_log2FC_manual": avg_log2fc,
        "pct_in": pct_in,
        "pct_out": pct_out,
        "n_in": int(mask_in.sum()),
        "n_out": int(mask_out.sum()),
    })


# -----------------------------------------------------------------------------
# CLI (Jupyter-safe: parse_known_args ignores the kernel's injected -f flag)
# -----------------------------------------------------------------------------
def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="Per-cell-type DEG analysis for a single h5ad file."
    )
    p.add_argument("--adata", required=True,
                   help="Path to the input .h5ad file.")
    p.add_argument("--outdir", required=True,
                   help="Output directory for DEG tables.")
    p.add_argument("--celltype-col", default="cell_type",
                   help="obs column holding cell-type labels (default: cell_type).")
    p.add_argument("--layer", default="logcounts",
                   help="Preferred log-normalized layer for DE. If absent or not "
                        "log-normalized, the script builds one from --counts-layer "
                        "(default: logcounts).")
    p.add_argument("--counts-layer", default="counts",
                   help="Raw-counts layer used to build a log1p matrix when no "
                        "valid log layer is available (default: counts).")
    p.add_argument("--target-sum", type=float, default=1e4,
                   help="target_sum for normalize_total when building log1p from "
                        "counts (default: 1e4).")
    p.add_argument("--normalize-if-counts", action="store_true",
                   help="Force rebuilding the log1p matrix from --counts-layer even "
                        "if the preferred --layer looks log-normalized.")
    p.add_argument("--method", default="wilcoxon",
                   help="rank_genes_groups method (default: wilcoxon).")
    p.add_argument("--min-cells", type=int, default=10,
                   help="Minimum cells per group / reference (default: 3).")
    p.add_argument("--min-pct", type=float, default=0.25,
                   help="Seurat-like min.pct (fraction, default: 0.25).")
    p.add_argument("--logfc-threshold", type=float, default=0.5,
                   help="Seurat-like logfc.threshold (default: 0.5).")
    args, unknown = p.parse_known_args(argv)
    if unknown:
        warnings.warn(f"Ignoring unrecognized args: {unknown}")
    return args


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
def main(argv=None):
    args = parse_args(argv)

    adata_path = Path(args.adata)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    celltype_key = args.celltype_col
    de_method = args.method
    min_cells = args.min_cells
    min_pct = args.min_pct
    logfc_threshold = args.logfc_threshold

    # -------------------------------------------------------------------------
    # Load data
    # -------------------------------------------------------------------------
    print(f"Loading: {adata_path}")
    if not adata_path.exists():
        raise FileNotFoundError(f"Input h5ad not found: {adata_path}")

    ad = sc.read_h5ad(adata_path)

    print(f"Cells x genes: {ad.n_obs} x {ad.n_vars}")
    print(f"obs columns: {list(ad.obs.columns)}")
    print(f"layers: {list(ad.layers.keys())}")

    if celltype_key not in ad.obs.columns:
        raise KeyError(f"Column '{celltype_key}' not found in ad.obs")

    ad.obs["cell_type_for_deg"] = ad.obs[celltype_key].astype(str)

    layer_to_use, how = resolve_de_layer(
        ad,
        preferred=args.layer,
        counts_layer=args.counts_layer,
        target_sum=args.target_sum,
        force_rebuild=args.normalize_if_counts,
    )
    print(f"Using expression matrix for DE: "
          f"{layer_to_use if layer_to_use is not None else 'adata.X'} — {how}")

    markers_list = {}

    # -------------------------------------------------------------------------
    # Run DE per cell type (one-vs-rest)
    # -------------------------------------------------------------------------
    cell_counts = ad.obs["cell_type_for_deg"].value_counts()

    for cell_type, n_cells in cell_counts.items():
        print(f"\nAnalyzing cell type: {cell_type} (n={n_cells})")

        if n_cells < min_cells:
            print(f"Skipping {cell_type} - fewer than {min_cells} cells")
            continue

        n_rest = ad.n_obs - n_cells
        if n_rest < min_cells:
            print(f"Skipping {cell_type} - fewer than {min_cells} cells in reference group")
            continue

        try:
            sc.tl.rank_genes_groups(
                ad,
                groupby="cell_type_for_deg",
                groups=[cell_type],
                reference="rest",
                method=de_method,
                use_raw=False,
                layer=layer_to_use,
                pts=False,
            )

            deg = sc.get.rank_genes_groups_df(ad, group=cell_type)

            stats_df = compute_group_stats(
                ad,
                cell_type=cell_type,
                groupby_key="cell_type_for_deg",
                layer=layer_to_use,
            )

            deg = deg.merge(stats_df, left_on="names", right_on="gene", how="left")

            deg = deg.rename(columns={
                "logfoldchanges": "avg_log2FC",
                "pvals": "pval",
                "pvals_adj": "pval_adj",
            })

            # If Scanpy logFC is missing or weird, fall back to manual
            if "avg_log2FC" not in deg.columns:
                deg["avg_log2FC"] = deg["avg_log2FC_manual"]
            else:
                deg["avg_log2FC"] = deg["avg_log2FC"].fillna(deg["avg_log2FC_manual"])

            # Keep only positive markers
            deg = deg[deg["avg_log2FC"] >= logfc_threshold].copy()

            # Seurat-like min.pct filter
            deg = deg[
                (deg["pct_in"] >= min_pct * 100.0) | (deg["pct_out"] >= min_pct * 100.0)
            ].copy()

            deg["pval_adj_by_group"] = deg["pval_adj"]

            deg = deg[
                [
                    "gene",
                    "avg_log2FC",
                    "pct_in",
                    "pct_out",
                    "scores",
                    "pval",
                    "pval_adj",
                    "pval_adj_by_group",
                    "n_in",
                    "n_out",
                ]
            ].copy()

            deg = deg.sort_values(
                ["pval_adj", "avg_log2FC"], ascending=[True, False]
            ).reset_index(drop=True)

            out_file = outdir / f"{safe_name(cell_type)}_DEGs.csv"
            deg.to_csv(out_file, index=False)

            markers_list[str(cell_type)] = deg
            print(f"Saved: {out_file}")

        except Exception as e:
            warnings.warn(f"Failed for cell_type={cell_type}: {e}")

    print("\nDone.")
    print(f"Saved DEG tables to: {outdir}")
    print(f"Total DEG result tables: {len(markers_list)}")


if __name__ == "__main__":
    main()