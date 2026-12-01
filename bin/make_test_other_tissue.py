#!/usr/bin/env python3
"""Write the "other tissue" copies of the test data: the cells of assets/test_data/kuppe_*.h5ad
with cell-type labels and condition names that are not the heart's, so that a test can check
that no step depends on cardiac names (a cardiomyocyte receiver, a reference called NH or
control). The expression data are unchanged; only obs['cell_type'] and obs['condition'] differ.

    make_test_other_tissue.py --src assets/test_data --outdir assets/test_data \
        --map Cardiomyocyte=Hepatocyte Endothelial=LSEC-like Fibroblast=Stellate \
              Myeloid=Kupffer.cell Pericyte=Cholangiocyte \
        --conditions healthy=control disease=ischemia
"""
import argparse
import os

import anndata as ad

ap = argparse.ArgumentParser()
ap.add_argument("--src", required=True, help="folder with kuppe_<condition>.h5ad")
ap.add_argument("--outdir", required=True)
ap.add_argument("--map", nargs="+", required=True, help="old=new cell-type labels")
ap.add_argument("--conditions", nargs="+", required=True, help="new=old condition names")
a = ap.parse_args()

labels = dict(kv.split("=", 1) for kv in a.map)
for new, old in (kv.split("=", 1) for kv in a.conditions):
    x = ad.read_h5ad(os.path.join(a.src, f"kuppe_{old}.h5ad"))
    missing = set(x.obs["cell_type"].astype(str)) - set(labels)
    if missing:
        raise SystemExit(f"no new label for {sorted(missing)}")
    x.obs["cell_type"] = x.obs["cell_type"].astype(str).map(labels).astype("category")
    x.obs["condition"] = new
    x.uns["normalisation"] = dict(x.uns.get("normalisation", {}), relabelled_from=f"kuppe_{old}.h5ad")
    out = os.path.join(a.outdir, f"other_tissue_{new}.h5ad")
    x.write_h5ad(out, compression="gzip")
    print(f"{old} -> {new}: {x.obs['cell_type'].value_counts().to_dict()} -> {out} ({os.path.getsize(out) / 1e3:.0f} KB)")
