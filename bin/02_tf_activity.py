#!/usr/bin/env python
"""
05_tf_activity.py  (was project/scripts/02_tf_activity.py)

TF activity per cell: decoupler ULM on CollecTRI, computed on the REQUESTED layer, then averaged per cell
type. Outputs (unchanged format):
    <tf-dir>/TF_activity_by_celltype.csv          rows = cell types, columns = TFs (mean ULM score)
    <tf-dir>/TF_activity_by_celltype_zscore.csv   same, z-scored per TF across the cell types of the condition
    <tf-dir>/<CT>_TF_activity_top20.csv           SYMBOL, RWRS (+ mean_activity, zscore); RWRS = ranking score
                                                  (--rank-by zscore: specificity z; --rank-by mean: mean ULM)
    <tf-dir>/TF_activity_run_info.csv             provenance: object, layer, matrix stats, decoupler call, n cells per CT

FIX vs 02_tf_activity.py
    The old run_ulm_legacy() first called dc.mt.ulm(adata, net) WITHOUT a layer; that call succeeded,
    so --layer was never used and ULM always ran on adata.X (raw counts in the old NH object, z-scored
    data in the old DCM/HCM/MI objects). Now:
      * the layer is passed explicitly to decoupler (no silent fallback to .X)
      * the layer must exist (no copying .X into it) and must look log-normalised
        (min >= 0, max <= 30, non-integer values) -- otherwise the script stops
      * the decoupler call actually used is printed and saved

Jupyter:
    import importlib.util
    spec = importlib.util.spec_from_file_location("tf", ".../scripts/pipeline/05_tf_activity.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    m.main(["--adata", ".../sn_Heart_NH_lognorm.h5ad", "--layer", "lognorm", "--tf-dir", ".../Table_TF_activities/NH"])
Cluster:  05_tf_activity.slurm
"""
import os
import argparse

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import decoupler as dc


def check_layer(adata, layer: str, n_sample: int = 4000) -> dict:
    if layer not in adata.layers:
        raise SystemExit(f"ERROR: layer '{layer}' not in object (have: {list(adata.layers)}). "
                         f"Refusing to fall back to .X.")
    M = adata.layers[layer]
    idx = np.sort(np.random.default_rng(0).choice(M.shape[0], size=min(n_sample, M.shape[0]), replace=False))
    S = M[idx]
    S = S.toarray() if sp.issparse(S) else np.asarray(S)
    nz = S[S != 0]
    info = dict(layer=layer, min=float(S.min()), max=float(S.max()),
                nonzero_median=float(np.median(nz)) if nz.size else np.nan,
                frac_integer=float(np.mean(np.isclose(nz, np.round(nz)))) if nz.size else np.nan)
    if info["min"] < -1e-6:
        raise SystemExit(f"ERROR: layer '{layer}' has negative values (min={info['min']:.3f}) -> z-scored, not log-normalised.")
    if info["max"] > 30:
        raise SystemExit(f"ERROR: layer '{layer}' max={info['max']:.1f} -> looks like raw counts, not log-normalised.")
    if info["frac_integer"] > 0.95:
        raise SystemExit(f"ERROR: layer '{layer}' is {info['frac_integer']:.0%} integers -> looks like counts.")
    print(f"  layer check OK: '{layer}' min={info['min']:.2f} max={info['max']:.2f} "
          f"nonzero median={info['nonzero_median']:.2f} integer frac={info['frac_integer']:.2f}")
    return info


def load_collectri_net(csv_path=None) -> pd.DataFrame:
    # Local change: compute nodes cannot reach OmniPath, so the CollecTRI table can be read from
    # a CSV (source, target, mor, weight) exported by scripts/cell2organoid/cache_libraries.sh.
    if csv_path:
        net = pd.read_csv(csv_path).copy()
    else:
        net = dc.op.collectri(organism="human").copy()
    if "tf" in net.columns:
        net = net.rename(columns={"tf": "source"})
    if "likelihood" in net.columns:
        net = net.rename(columns={"likelihood": "weight"})
    if "mor" not in net.columns:
        net["mor"] = 1.0
    if "weight" not in net.columns:
        net["weight"] = 1.0
    keep = [c for c in ["source", "target", "mor", "weight"] if c in net.columns]
    return net[keep].dropna().drop_duplicates()


def run_ulm(adata, net: pd.DataFrame, layer: str):
    """Run ULM on `layer`. Every attempted signature passes the layer; none falls back to .X."""
    for k in ("score_ulm", "ulm_estimate"):
        if k in adata.obsm:
            del adata.obsm[k]                                 # never reuse estimates stored in the object
    calls = [
        ("dc.mt.ulm(data=adata, net=net, layer=layer)",
         lambda: dc.mt.ulm(data=adata, net=net, layer=layer)),
        ("dc.mt.ulm(data=adata, net=net, layer=layer, raw=False)",
         lambda: dc.mt.ulm(data=adata, net=net, layer=layer, raw=False)),
        ("dc.run_ulm(mat=adata, net=net, layer=layer, use_raw=False)",            # decoupler 1.x
         lambda: dc.run_ulm(mat=adata, net=net, source="source", target="target",
                            weight="weight", layer=layer, use_raw=False)),
    ]
    errors = []
    for label, fn in calls:
        if label.startswith("dc.mt") and not hasattr(dc, "mt"):
            continue
        if label.startswith("dc.run_ulm") and not hasattr(dc, "run_ulm"):
            continue
        try:
            fn()
            used = label
            break
        except Exception as e:                                # noqa: BLE001
            errors.append(f"{label}: {e!r}")
    else:
        raise RuntimeError("decoupler ULM could not be run on the requested layer:\n  " + "\n  ".join(errors))
    print(f"  decoupler call: {used}")

    acts = adata.obsm.get("score_ulm", adata.obsm.get("ulm_estimate"))
    if acts is None:
        raise KeyError(f"ULM ran but no estimates found. obsm keys: {list(adata.obsm.keys())}")
    if not isinstance(acts, pd.DataFrame):
        tf_names = next((list(adata.uns[c]) for c in ("X_name", "ulm_sources", "decoupler_features", "tf_names")
                         if c in adata.uns), None)
        if tf_names is None:
            raise KeyError("ULM estimates are an array without TF names; cannot label columns safely.")
        acts = pd.DataFrame(acts, index=adata.obs_names, columns=tf_names)
    return acts, used



def group_vs_rest(acts: pd.DataFrame, labels: np.ndarray) -> dict:
    """Welch t-statistic of per-cell TF activity, each cell type vs all other cells (vectorised over TFs).
    Same idea as decoupler's rankby_group(reference='rest'): marker TFs of a cell type."""
    X = acts.to_numpy(dtype=float)
    n_all = X.shape[0]; s1_all = X.sum(0); s2_all = (X * X).sum(0)
    out = {}
    for ct in pd.unique(labels):
        m = labels == ct
        n1 = int(m.sum()); n0 = n_all - n1
        if n1 < 3 or n0 < 3:
            continue
        g = X[m]; s1 = g.sum(0); s2 = (g * g).sum(0)
        mu1 = s1 / n1; mu0 = (s1_all - s1) / n0
        v1 = np.maximum(s2 / n1 - mu1 ** 2, 0) * n1 / (n1 - 1)
        v0 = np.maximum((s2_all - s2) / n0 - mu0 ** 2, 0) * n0 / (n0 - 1)
        t = (mu1 - mu0) / np.sqrt(v1 / n1 + v0 / n0 + 1e-12)
        out[str(ct)] = pd.DataFrame({"t": t, "meanchange": mu1 - mu0}, index=acts.columns)
    return out

def main(argv=None):
    ap = argparse.ArgumentParser(description="TF activity (ULM, CollecTRI) on an explicit log-normalised layer; per-CT mean + top-20.")
    ap.add_argument("--adata", required=True)
    ap.add_argument("--celltype-col", default="cell_type")
    ap.add_argument("--layer", default="lognorm")
    ap.add_argument("--tf-dir", required=True)
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--collectri-csv", default=None, help="CollecTRI CSV (source,target,mor,weight); default fetches from OmniPath")
    ap.add_argument("--rank-by", choices=["group_t", "specific", "zscore", "mean"], default="group_t",
                    help="group_t (default): marker TFs -- Welch t of per-cell activity, cell type vs all other cells, "
                         "TFs higher in the cell type (and mean activity > --min-activity), ranked by t; "
                         "specific: TFs with z >= --min-z across cell-type means, ranked by mean ULM; "
                         "zscore: rank by z alone (saturates near sqrt(n_celltypes-1), favours small regulons); "
                         "mean: raw mean ULM (old behaviour, hub TFs everywhere)")
    ap.add_argument("--min-tf-expr-frac", type=float, default=0.05,
                    help="keep only TFs whose own gene is detected (expr > 0) in at least this fraction of the "
                         "cell type's cells (0 = off). Removes TFs scored only through shared targets "
                         "(e.g. skeletal-muscle MYOD1/MYOG/MYF6 in cardiomyocytes, which share targets with cardiac TFs).")
    ap.add_argument("--exclude-tfs", default="",
                    help="comma-separated TFs never reported in the top-N (e.g. MYOD1,MYOG,MYF5,MYF6)")
    ap.add_argument("--min-z", type=float, default=1.0,
                    help="with --rank-by specific: minimum cell-type z-score of the TF")
    ap.add_argument("--min-activity", type=float, default=0.0,
                    help="with --rank-by zscore: keep only TFs whose mean ULM score in the cell type is above this")
    args, _ = ap.parse_known_args(argv)

    if ("..." in args.tf_dir) or args.tf_dir.strip() == "" or args.tf_dir.rstrip("/") == "/nfs":
        raise SystemExit(f"Refusing to write to suspicious path: {args.tf_dir}")
    os.makedirs(args.tf_dir, exist_ok=True)

    print(f">>> {args.adata}")
    adata = sc.read_h5ad(args.adata)
    print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes | layers: {list(adata.layers)}")
    info = check_layer(adata, args.layer)
    net = load_collectri_net(args.collectri_csv)
    print(f"  CollecTRI: {net['source'].nunique():,} TFs, {len(net):,} edges")

    acts, used = run_ulm(adata, net, args.layer)
    acts = acts.copy()
    acts[args.celltype_col] = adata.obs[args.celltype_col].astype(str).values
    grouped = acts.groupby(args.celltype_col).mean(numeric_only=True)
    grouped.to_csv(os.path.join(args.tf_dir, "TF_activity_by_celltype.csv"))          # mean ULM score (unchanged)

    # Cell-type specificity: z-score each TF across the cell types of this condition.
    # Mean ULM on log-normalised data ranks TFs with large, broadly expressed regulons (SP1, TP53, AR, ESR1 ...)
    # high in EVERY cell type; the z-score ranks what is specific to the cell type (ERG in EC, SPI1 in myeloid,
    # MEF2/NKX2-5/GATA4 in CM). --rank-by specific (default) keeps TFs with z >= --min-z and ranks them by mean activity; --min-activity keeps only
    # TFs whose mean score in that cell type is above the threshold (activity must also be positive).
    sd = grouped.std(axis=0, ddof=0).replace(0, np.nan)
    z = (grouped - grouped.mean(axis=0)) / sd
    z.to_csv(os.path.join(args.tf_dir, "TF_activity_by_celltype_zscore.csv"))

    gvr = group_vs_rest(acts.drop(columns=[args.celltype_col]), acts[args.celltype_col].to_numpy()) \
        if args.rank_by == "group_t" else {}
    if gvr:
        pd.DataFrame({ct: d["t"] for ct, d in gvr.items()}).T.to_csv(os.path.join(args.tf_dir, "TF_activity_by_celltype_group_t.csv"))
    excl = {x.strip().upper() for x in args.exclude_tfs.split(",") if x.strip()}

    # fraction of cells in each cell type expressing the TF gene itself (expr > 0 in the layer)
    labels = adata.obs[args.celltype_col].astype(str).to_numpy()
    tf_genes = [t for t in grouped.columns if t in adata.var_names]
    gi = adata.var_names.get_indexer(tf_genes)
    M = adata.layers[args.layer]
    expr_frac = {}
    for ct in grouped.index:
        sub = M[labels == str(ct)][:, gi]
        nz = (sub > 0).sum(axis=0)
        expr_frac[ct] = pd.Series(np.asarray(nz).ravel() / max(sub.shape[0], 1), index=tf_genes)
    expr_frac = pd.DataFrame(expr_frac).T.reindex(columns=grouped.columns)        # TFs not in var -> NaN
    expr_frac.to_csv(os.path.join(args.tf_dir, "TF_gene_expression_fraction_by_celltype.csv"))

    for ct in grouped.index:
        if args.rank_by == "group_t":
            d = gvr.get(str(ct))
            if d is None:
                ranked = pd.Series(dtype=float)
            else:
                ok = (d["meanchange"] > 0) & (grouped.loc[ct] > args.min_activity)
                ranked = d["t"][ok].dropna().sort_values(ascending=False)
        elif args.rank_by == "specific":
            # specific to this cell type (z >= min_z) AND ranked by how active it is (mean ULM)
            ok = (z.loc[ct] >= args.min_z) & (grouped.loc[ct] > args.min_activity)
            ranked = grouped.loc[ct][ok].dropna().sort_values(ascending=False)
        elif args.rank_by == "zscore":
            ok = grouped.loc[ct] > args.min_activity
            ranked = z.loc[ct][ok].dropna().sort_values(ascending=False)
        else:
            ranked = grouped.loc[ct].sort_values(ascending=False)
        ranked = ranked[[i for i in ranked.index if str(i).upper() not in excl]]
        if args.min_tf_expr_frac > 0:
            ef = expr_frac.loc[ct].reindex(ranked.index)
            ranked = ranked[ef.fillna(0) >= args.min_tf_expr_frac]
        top = ranked.head(args.top).reset_index()
        top.columns = ["SYMBOL", "RWRS"]
        top["mean_activity"] = grouped.loc[ct, top["SYMBOL"]].values
        top["zscore"] = z.loc[ct, top["SYMBOL"]].values
        top["tf_gene_expr_frac"] = expr_frac.loc[ct, top["SYMBOL"]].values
        if gvr and str(ct) in gvr:
            top["group_t"] = gvr[str(ct)].loc[top["SYMBOL"], "t"].values
            top["meanchange_vs_rest"] = gvr[str(ct)].loc[top["SYMBOL"], "meanchange"].values
        top.to_csv(os.path.join(args.tf_dir, f"{ct}_TF_activity_top{args.top}.csv"), index=False)

    n_ct = adata.obs[args.celltype_col].astype(str).value_counts()
    pd.DataFrame([dict(adata=args.adata, n_cells=adata.n_obs, n_genes=adata.n_vars, decoupler_call=used,
                       rank_by=args.rank_by, min_activity=args.min_activity, min_z=args.min_z, exclude_tfs=args.exclude_tfs, min_tf_expr_frac=args.min_tf_expr_frac,
                       decoupler_version=getattr(dc, "__version__", "?"), n_tfs=grouped.shape[1],
                       **{f"layer_{k}": v for k, v in info.items()},
                       **{f"n_{ct}": int(n) for ct, n in n_ct.items()})]
                 ).to_csv(os.path.join(args.tf_dir, "TF_activity_run_info.csv"), index=False)
    print(f"✅ Done: {grouped.shape[0]} cell types x {grouped.shape[1]} TFs -> {args.tf_dir}")


if __name__ == "__main__":
    main()
