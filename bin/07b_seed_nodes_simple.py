#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
07b_seed_nodes_simple.py  —  simple seed rule (no ORA, no pathway gate)

Per cell type, three layers:
  receptor_activity : top --n-rec receptors from the receptor-activity table (same table, ranking,
                      complex splitting and UniProt filter as 07_seed_nodes.py -> the paper's 20 receptors)
  tf_activity       : top --n-tf identity TFs from <ct>_TF_activity_top20.csv (ranked by group_t),
                      dissociation-stress TFs (JUN/JUNB/FOS/FOSB/EGR1/ATF3/NR4A1-3) removed
  deg_fill          : top --n-deg DEGs by the DEG table's score, after removing every receptor in the
                      receptor-activity table, every LR-database receptor, every TF in the TF table
                      (and the TF universe when given)

With --support-dir, every layer is counted over resnikbma-supported proteins only (the ones 08 keeps),
so the networks are built from exactly n-rec / n-tf / n-deg seeds.

Seed scores (phuEGO rescales each layer):
  receptors = 07's min-max rescaled receptor score; TFs = rank score 1.0 -> 0.5; DEGs = DEG score
  (rank score 1.0 -> 0.5 instead when any DEG score is <= 0).

Output names are identical to 07, so 08 / 09 / 10 / 11 / 11b run unchanged on OUT_DIR:
  <out-dir>/<CT>_no_ST_seed_nodes_phuego_activity_cci__<run_tag>.csv   Protein,SYMBOL,RWRS,seed_source
  <out-dir>/<CT>_no_ST_seed_nodes_phuego_activity_cci__<run_tag>.txt   Protein<TAB>RWRS
  <out-dir>/seed_summary__<run_tag>.tsv                                one row per cell type / source

Jupyter:
    import importlib.util
    spec = importlib.util.spec_from_file_location("s07b", ".../scripts/pipeline/07b_seed_nodes_simple.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    m.main(["--deg-dir", ..., "--rec-dir", ..., "--tf-dir", ..., "--out-dir", ..., "--uniprot-map", ...,
            "--prefix", "control", "--run-tag", "control__global"])
Cluster: 07b_seed_nodes_simple.slurm
"""
import argparse
import glob
import os
import re
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd

STRESS_TFS = {"JUN", "JUNB", "FOS", "FOSB", "EGR1", "ATF3", "NR4A1", "NR4A2", "NR4A3"}
DEFAULT_LR_DB = ("/nfs/research/petsalaki/users/iguaracy/scRNA_seq_analysis/R/L_R_databases/"
                 "LIANA_CellChatDB_CellphoneDB_database.csv")


# ───────────────────────── helpers copied from 07_seed_nodes.py (same behaviour) ─────────────────────────
def safe_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("_")


def safe_read_csv(path, **kw) -> pd.DataFrame:
    try:
        if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
            return pd.DataFrame()
        return pd.read_csv(path, **kw)
    except Exception as e:
        print(f"  ! could not read {path} ({e})")
        return pd.DataFrame()


def _glob_first(patterns):
    for pat in patterns:
        hits = sorted(h for h in glob.glob(pat, recursive=True) if os.path.isfile(h))
        if hits:
            return hits[0]
    return None


_COMPLEX_SPLIT_RE = re.compile(r"[_:+|&;,/ \t]+")


def normalize_to_symbol_rwrs(df: pd.DataFrame, keep_complex: bool = False) -> pd.DataFrame:
    """07's normaliser: SYMBOL + RWRS columns, complexes split into subunits (max score per symbol)."""
    if df is None or df.empty:
        return pd.DataFrame(columns=["SYMBOL", "RWRS"])
    df = df.copy()
    if "SYMBOL" not in df.columns:
        for alt in ["gene", "Gene", "GENE", "symbol", "Symbol", "node", "Node", "name", "Name",
                    "receptor", "Receptor", "tf", "TF"]:
            if alt in df.columns:
                df = df.rename(columns={alt: "SYMBOL"}); break
    if "RWRS" not in df.columns:
        for alt in ["rwrs", "rank_score", "Rank_score", "activity", "Receptor_activity", "utilization",
                    "Utilization", "inflow_post", "Inflow_post", "avg_log2FC", "logFC", "LogFC", "score", "Score"]:
            if alt in df.columns:
                df = df.rename(columns={alt: "RWRS"}); break
    if not {"SYMBOL", "RWRS"}.issubset(df.columns):
        return pd.DataFrame(columns=["SYMBOL", "RWRS"])
    df = df[["SYMBOL", "RWRS"]].dropna()
    rows = []
    for sym, v in zip(df["SYMBOL"].astype(str).str.strip(), pd.to_numeric(df["RWRS"], errors="coerce")):
        if not sym or pd.isna(v):
            continue
        parts = [p for p in _COMPLEX_SPLIT_RE.split(sym) if p]
        if len(parts) <= 1 or keep_complex:
            rows.append((sym, v))
        if len(parts) > 1:
            rows += [(p, v) for p in parts]
    out = pd.DataFrame(rows, columns=["SYMBOL", "RWRS"])
    out["SYMBOL"] = out["SYMBOL"].str.upper()
    return out.groupby("SYMBOL", as_index=False)["RWRS"].max()


def find_deg_file(deg_dir, ct):
    p = os.path.join(deg_dir, f"{ct}_DEGs.csv")
    return p if os.path.exists(p) else _glob_first([os.path.join(deg_dir, "**", f"{ct}_DEGs.csv"),
                                                   os.path.join(deg_dir, "**", f"*{ct}*DEG*csv")])


def find_receptor_file(rec_dir, ct, source_tag, prefix=None):
    key = {"cci": "receptor_activity_from_CCI", "deg": "receptor_activity_onlyDEG"}[source_tag]
    pre = safe_name(prefix) + "__" if prefix else ""
    for kind in ("FULL", "TOP*"):
        f = _glob_first([os.path.join(rec_dir, f"{pre}{ct}__{key}__{kind}.csv"),
                         os.path.join(rec_dir, f"{ct}__{key}__{kind}.csv"),
                         os.path.join(rec_dir, "**", f"{pre}{ct}__{key}__{kind}.csv"),
                         os.path.join(rec_dir, "**", f"{ct}__{key}__{kind}.csv")])
        if f:
            return f, ("FULL" if kind == "FULL" else "TOP_FALLBACK")
    return None, "MISSING"


def load_receptors(rec_dir, ct, source_tag, prefix, keep_complex) -> Tuple[pd.DataFrame, Optional[str]]:
    f, mode = find_receptor_file(rec_dir, ct, source_tag, prefix)
    if f is None:
        return pd.DataFrame(columns=["SYMBOL", "RWRS"]), None
    if mode != "FULL":
        print(f"  ! FULL receptor table missing for {ct} [{source_tag}] -> {os.path.basename(f)}")
    df = normalize_to_symbol_rwrs(safe_read_csv(f), keep_complex)
    if df.empty:
        return df, f
    df = df.sort_values("RWRS", ascending=False).drop_duplicates("SYMBOL")
    mn, mx = df.RWRS.min(), df.RWRS.max()     # 07: min-max to [1e-6, 1], rank order kept
    df["RWRS"] = ((df.RWRS - mn) / (mx - mn)).clip(lower=1e-6) if mx > mn else 1e-6
    return df.reset_index(drop=True), f


def load_lr_receptor_set(path) -> Set[str]:
    db = safe_read_csv(path)
    if db.empty:
        print(f"  ! LR database not found/empty: {path} -> LR receptors not excluded from DEGs")
        return set()
    low = {c.lower(): c for c in db.columns}
    col = next((low[c] for c in ["receptor", "receptor_gene_symbol", "receptor_symbol", "receptor_name",
                                 "receptor_genesymbol", "receptor_gene"] if c in low), None)
    if col is None:
        print(f"  ! no receptor column in {path}"); return set()
    out = set()
    for r in db[col].astype(str):
        full = r.strip().upper()
        out.add(full); out.update(p for p in re.split(r"[_:;|+&,\s/]+", full) if p)
    return out


def load_tf_universe(path) -> Set[str]:
    if not path or not os.path.exists(path):
        return set()
    cols = pd.read_csv(path, nrows=0).columns
    return {str(c).strip().upper() for c in cols if str(c).strip().lower() != "cell_type"}


# ───────────────────────── new: identity TFs, support filter, writer ─────────────────────────
def find_tf_file(tf_dir, ct, prefer=(20, 10)):
    for n in prefer:
        p = os.path.join(tf_dir, f"{ct}_TF_activity_top{n}.csv")
        if os.path.exists(p):
            return p
    return _glob_first([os.path.join(tf_dir, "**", f"{ct}_TF_activity_top*.csv"),
                        os.path.join(tf_dir, "**", f"*{ct}*TF*csv")])


def load_identity_tfs(path) -> List[str]:
    """TF symbols ranked by group_t (else RWRS/score/t, else file order) — the identity TFs of the test."""
    df = safe_read_csv(path)
    if df.empty:
        return []
    sym = next((c for c in df.columns if str(c).upper() in ("SYMBOL", "TF", "SOURCE", "NAMES", "GENE")), df.columns[0])
    sc = next((c for c in ("group_t", "RWRS", "score", "t") if c in df.columns), None)
    if sc is not None:
        df = df.assign(_s=pd.to_numeric(df[sc], errors="coerce")).sort_values("_s", ascending=False)
    out = []
    for s in df[sym].astype(str).str.strip().str.upper():
        if s and s not in out:
            out.append(s)
    return out


def load_uniprot(path) -> pd.DataFrame:
    uni = pd.read_csv(path, sep="\t", dtype=str)
    if not {"Protein", "SYMBOL"}.issubset(uni.columns):
        uni = pd.read_csv(path, sep="\t", header=None, names=["Protein", "SYMBOL"], dtype=str)
    uni = uni.dropna(subset=["Protein", "SYMBOL"])
    uni["Protein"] = uni.Protein.str.strip(); uni["SYMBOL"] = uni.SYMBOL.str.strip().str.upper()
    return uni[(uni.Protein != "") & (uni.SYMBOL != "")].drop_duplicates(["Protein", "SYMBOL"])


def supported_proteins(support_dir) -> Optional[Set[str]]:
    if not support_dir:
        return None
    d = os.path.join(support_dir, "resnikbma_sim")
    if not os.path.isdir(d):
        raise FileNotFoundError(f"--support-dir has no resnikbma_sim/: {support_dir}")
    out = set()
    for f in os.listdir(d):
        if f.endswith(".txt"):
            out.add(f[:-8] if f.endswith("_all.txt") else f[:-4])
    print(f"resnikbma-supported proteins: {len(out):,}")
    return out


def take(symbols: List[str], n: int, s2p: Dict[str, List[str]], taken: Set[str], exclude: Set[str] = frozenset()):
    """first n symbols that are not complexes, not excluded, not already used and have >=1 usable protein."""
    out = []
    for s in symbols:
        if len(out) >= n:
            break
        if s in taken or s in exclude or _COMPLEX_SPLIT_RE.search(s) or not s2p.get(s):
            continue
        out.append(s); taken.add(s)
    return out


def rank_scores(n):
    return list(np.linspace(1.0, 0.5, n)) if n > 1 else [1.0] * n


def build_one(ct, source_tag, rec_df, tf_syms, deg_df, s2p, args, lr_set, tf_universe, run_tag):
    taken: Set[str] = set()
    recs = take(rec_df.SYMBOL.tolist(), args.n_rec, s2p, taken)
    rec_score = dict(zip(rec_df.SYMBOL, rec_df.RWRS))

    tf_pool = [t for t in tf_syms if args.keep_stress_tfs or t not in STRESS_TFS]
    tfs = take(tf_pool, args.n_tf, s2p, taken)

    exclude = set(rec_df.SYMBOL) | lr_set | set(tf_syms) | tf_universe
    deg_df = deg_df.sort_values("RWRS", ascending=False).drop_duplicates("SYMBOL")
    degs = take(deg_df.SYMBOL.tolist(), args.n_deg, s2p, taken, exclude)
    deg_score = dict(zip(deg_df.SYMBOL, deg_df.RWRS))
    dvals = [deg_score[g] for g in degs]
    deg_rank = bool(dvals) and min(dvals) <= 0
    if deg_rank:
        print(f"  note: DEG scores <= 0 present -> DEG layer uses rank scores 1.0 -> 0.5")

    rows = [(s, rec_score[s], "receptor_activity") for s in recs]
    rows += [(s, v, "tf_activity") for s, v in zip(tfs, rank_scores(len(tfs)))]
    rows += [(s, v, "deg_fill") for s, v in zip(degs, rank_scores(len(degs)) if deg_rank else dvals)]
    out, seen = [], set()
    for s, v, src in rows:
        for p in s2p[s]:
            if p not in seen:
                seen.add(p); out.append((p, s, float(v), src))
    seeds = pd.DataFrame(out, columns=["Protein", "SYMBOL", "RWRS", "seed_source"])

    stem = f"{ct}_no_ST_seed_nodes_phuego_activity_{source_tag}__{run_tag}"
    seeds.to_csv(os.path.join(args.out_dir, stem + ".csv"), index=False, float_format="%.6g")
    seeds[["Protein", "RWRS"]].to_csv(os.path.join(args.out_dir, stem + ".txt"), sep="\t", index=False,
                                      header=False, float_format="%.6g")
    short = [f"rec={len(recs)}/{args.n_rec}", f"tf={len(tfs)}/{args.n_tf}", f"deg={len(degs)}/{args.n_deg}"]
    flag = "" if (len(recs), len(tfs), len(degs)) == (args.n_rec, args.n_tf, args.n_deg) else "   <-- SHORT"
    print(f"  {ct} [{source_tag}] {' '.join(short)} proteins={len(seeds)} | TFs: {','.join(tfs)}{flag}")
    return dict(run_tag=run_tag, cell_type=ct, source=source_tag, n_rec=len(recs), n_tf=len(tfs), n_deg=len(degs),
                n_proteins=len(seeds), receptors=",".join(recs), tfs=",".join(tfs),
                stress_tfs_removed=",".join(t for t in tf_syms[:args.n_tf + 5] if t in STRESS_TFS and not args.keep_stress_tfs),
                first_degs=",".join(degs[:15]), deg_score=("rank" if deg_rank else "DEG table"))


def parse(argv=None):
    ap = argparse.ArgumentParser(description="Simple seeds: top receptors + identity TFs + top DEGs (no ORA)")
    ap.add_argument("--deg-dir", required=True)
    ap.add_argument("--rec-dir", required=True)
    ap.add_argument("--tf-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--uniprot-map", required=True)
    ap.add_argument("--support-dir", default="", help="phuEGO support folder; count layers over resnikbma-supported proteins")
    ap.add_argument("--prefix", default="")
    ap.add_argument("--run-tag", default="")
    ap.add_argument("--celltypes", nargs="*", default=None)
    ap.add_argument("--sources", default="cci", help="cci, deg or cci,deg (08 only reads activity_cci)")
    ap.add_argument("--n-rec", type=int, default=20)
    ap.add_argument("--n-tf", type=int, default=5)
    ap.add_argument("--n-deg", type=int, default=100)
    ap.add_argument("--keep-stress-tfs", action="store_true")
    ap.add_argument("--keep-complex", action="store_true", help="as in 07 (complex strings never become seeds)")
    ap.add_argument("--lr-db", default=DEFAULT_LR_DB)
    ap.add_argument("--tf-universe", default="", help="wide TF matrix; its TFs are kept out of the DEG layer")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    run_tag = safe_name(args.run_tag) if args.run_tag else safe_name(os.path.basename(args.out_dir.rstrip("/")))
    print(f"simple seeds: {args.n_rec} receptors + {args.n_tf} identity TFs (group_t"
          f"{'' if args.keep_stress_tfs else ', stress TFs removed'}) + {args.n_deg} DEGs | no ORA | run {run_tag}")

    uni = load_uniprot(args.uniprot_map)
    sup = supported_proteins(args.support_dir)
    if sup is not None:
        uni = uni[uni.Protein.isin(sup)]
    s2p: Dict[str, List[str]] = uni.groupby("SYMBOL").Protein.apply(list).to_dict()
    lr_set = load_lr_receptor_set(args.lr_db)
    tf_universe = load_tf_universe(args.tf_universe)
    print(f"UniProt symbols usable: {len(s2p):,} | LR receptors excluded from DEGs: {len(lr_set):,} | "
          f"TF universe: {len(tf_universe):,}")

    cts = args.celltypes or [os.path.basename(f)[:-len("_DEGs.csv")]
                             for f in sorted(glob.glob(os.path.join(args.deg_dir, "*_DEGs.csv")))]
    if not cts:
        raise FileNotFoundError(f"no *_DEGs.csv in {args.deg_dir}")
    prefix = args.prefix.strip() or None
    summary = []
    for ct in map(safe_name, cts):
        deg_f, tf_f = find_deg_file(args.deg_dir, ct), find_tf_file(args.tf_dir, ct)
        if deg_f is None or tf_f is None:
            print(f"  ! {ct}: missing {'DEG' if deg_f is None else 'TF'} table -> skip"); continue
        deg_df = normalize_to_symbol_rwrs(safe_read_csv(deg_f), args.keep_complex)
        tf_syms = load_identity_tfs(tf_f)
        if deg_df.empty or not tf_syms:
            print(f"  ! {ct}: empty {'DEG' if deg_df.empty else 'TF'} table -> skip"); continue
        for src in [s.strip() for s in args.sources.split(",") if s.strip()]:
            rec_df, rec_f = load_receptors(args.rec_dir, ct, src, prefix, args.keep_complex)
            if rec_df.empty:
                print(f"  ! {ct} [{src}]: no receptor table -> skip"); continue
            row = build_one(ct, src, rec_df, tf_syms, deg_df, s2p, args, lr_set, tf_universe, run_tag)
            row.update(deg_file=deg_f, tf_file=tf_f, rec_file=rec_f)
            summary.append(row)
    out = os.path.join(args.out_dir, f"seed_summary__{run_tag}.tsv")
    pd.DataFrame(summary).to_csv(out, sep="\t", index=False)
    print(f"\n{len(summary)} seed files -> {args.out_dir}\nsummary -> {out}")


if __name__ == "__main__":
    main()
