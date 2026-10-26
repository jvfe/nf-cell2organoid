#!/usr/bin/env python
import os, argparse
import pandas as pd
import scanpy as sc
import decoupler as dc

def ensure_layer_exists(adata, layer="logcounts"):
    if layer not in adata.layers:
        adata.layers[layer] = adata.X.copy()

def load_collectri_net(csv_path=None):
    # Local change: compute nodes cannot reach OmniPath, so the CollecTRI table can be read from
    # a CSV (source, target, mor, weight) exported by scripts/cell2organoid/cache_libraries.sh.
    if csv_path:
        net = pd.read_csv(csv_path).copy()
    else:
        net = dc.op.collectri(organism="human").copy()
    if "tf" in net.columns: net = net.rename(columns={"tf":"source"})
    if "likelihood" in net.columns: net = net.rename(columns={"likelihood":"weight"})
    if "mor" not in net.columns: net["mor"] = 1.0
    if "weight" not in net.columns: net["weight"] = 1.0
    keep = [c for c in ["source","target","mor","weight"] if c in net.columns]
    return net[keep].dropna().drop_duplicates()

def run_ulm_legacy(adata, net, layer="logcounts"):
    if ("score_ulm" in adata.obsm) or ("ulm_estimate" in adata.obsm):
        # already computed
        pass
    else:
        # Try the loosest call first (no kw), then add options if needed
        tried = []
        try:
            tried.append("dc.mt.ulm(data, net)")
            dc.mt.ulm(adata, net)  # some very old builds accept positional only
        except Exception as e1:
            try:
                tried.append("dc.mt.ulm(data=adata, net=net)")
                dc.mt.ulm(data=adata, net=net)
            except Exception as e2:
                try:
                    tried.append("dc.mt.ulm(data=adata, net=net, layer=...)")
                    dc.mt.ulm(data=adata, net=net, layer=layer)
                except Exception as e3:
                    try:
                        tried.append("dc.mt.ulm(data=adata, net=net, layer=..., use_raw=False)")
                        dc.mt.ulm(data=adata, net=net, layer=layer, use_raw=False)
                    except Exception as e4:
                        raise RuntimeError(
                            "decoupler.mt.ulm could not be called with legacy signatures.\n"
                            f"Tried: {tried}\nLast error: {repr(e4)}"
                        )

    # Read back estimates
    if "score_ulm" in adata.obsm:
        acts = adata.obsm["score_ulm"]
    elif "ulm_estimate" in adata.obsm:
        acts = adata.obsm["ulm_estimate"]
    else:
        raise KeyError(f"ULM ran but no estimates found. obsm keys: {list(adata.obsm.keys())}")

    # Ensure DataFrame with TF columns
    if not isinstance(acts, pd.DataFrame):
        # best-effort TF names
        tf_names = None
        for cand in ("X_name","ulm_sources","decoupler_features","tf_names"):
            if cand in adata.uns:
                tf_names = list(adata.uns[cand])
                break
        if tf_names is None:
            tf_names = sorted(pd.unique(net["source"]))[:acts.shape[1]]
        acts = pd.DataFrame(acts, index=adata.obs_names, columns=tf_names)
    return acts

def main():
    ap = argparse.ArgumentParser(description="Compute TF activity (ULM, legacy-friendly) and save per-CT top-20.")
    ap.add_argument("--adata", required=True)
    ap.add_argument("--celltype-col", default="cell_type")
    ap.add_argument("--layer", default="logcounts")
    ap.add_argument("--tf-dir", required=True)
    ap.add_argument("--collectri-csv", default=None, help="CollecTRI CSV (source,target,mor,weight); default fetches from OmniPath")
    args = ap.parse_args()

    # basic guard to avoid placeholder paths
    if ("..." in args.tf_dir) or args.tf_dir.strip() == "" or args.tf_dir.rstrip("/") == "/nfs":
        raise SystemExit(f"Refusing to write to suspicious path: {args.tf_dir}")

    os.makedirs(args.tf_dir, exist_ok=True)

    adata = sc.read_h5ad(args.adata)
    ensure_layer_exists(adata, args.layer)
    net = load_collectri_net(args.collectri_csv)

    print("⚙️  Computing TF activity with decoupler.mt.ulm (legacy-friendly)...")
    acts = run_ulm_legacy(adata, net, layer=args.layer)

    # Average per cell type
    acts = acts.copy()
    acts[args.celltype_col] = adata.obs[args.celltype_col].values
    grouped = acts.groupby(args.celltype_col).mean(numeric_only=True)
    grouped.to_csv(os.path.join(args.tf_dir, "TF_activity_by_celltype.csv"))

    # Top-20 per CT
    for ct in grouped.index:
        top20 = grouped.loc[ct].sort_values(ascending=False).head(20).reset_index()
        top20.columns = ["SYMBOL", "RWRS"]
        top20.to_csv(os.path.join(args.tf_dir, f"{ct}_TF_activity_top20.csv"), index=False)

    print("✅ Done. TF activity tables saved.")

if __name__ == "__main__":
    main()
