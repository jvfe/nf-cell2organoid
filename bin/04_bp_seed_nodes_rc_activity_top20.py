#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
03_bp_seed_nodes_rc_activity.py

PATHWAY-AWARE MODE (simplified, no rescue):

Per cell type (CT) and source (activity_cci / activity_deg):

1) Load TOP receptors + TOP TFs
   - Receptors: load FULL receptor activity table, then keep top{--top-receptors} by rank score.
     Score column: rank_score (preferred) > receptor_activity > activity > utilization > inflow_post > score
   - TFs: load TF activity file (prefer top{--top-tfs}), then take TOP{--top-tfs}
   - Complex gene symbols (e.g. ITGAV_ITGB5) are always split into subunits;
     optionally also kept as-is with --keep-complex

2) Background gene universe (per CT, from AnnData)
   - Subset AnnData to cells of this CT
   - Compute per-gene expression fraction (fraction of cells with expr > 0)
   - Apply adaptive threshold to select ~{--target-min-genes} to {--target-max-genes} expressed genes
   - This set is used as the ORA background and for gene list intersection

3) ORA enrichment (Reactome via Enrichr/gseapy)
   - gene_list = (top{--top-receptors} receptors ∪ TOP TFs) ∩ background_genes
   - Run overrepresentation analysis against {--reactome-lib}
   - Keep pathways with adj p / FDR <= {--alpha}
   - USED pathways = FDR-significant pathways containing BOTH >=1 receptor AND >=1 TF.
     (full pathway annotation ∩ background). TFs and receptors from the universe
     files are stripped at point-of-use so only true DEG candidates fill seed slots.
     After assembly, a post-hoc replacement loop removes any TF/receptor that still
     slipped into the DEG fill and replaces them with the next-best clean DEGs

4) Final seed nodes (3-tier dispatch, no rescue)
   - TIER 1 (used_pathways exist; co-occurrence >=1 receptor + >=1 TF):
       TFs filtered to USED-pathway members; DEG fill from USED pathway genes.
       Receptors are NOT pathway-filtered: the top {--top-receptor-seeds} receptors
       (by rank) are always kept as seeds for every cell type.
   - TIER 2 (no co-occurrence but sig pathways exist):
       TFs filtered to ANY sig-pathway members; DEG fill from sig pathway genes.
       Receptors are NOT pathway-filtered: the top {--top-receptor-seeds} receptors
       (by rank) are always kept as seeds for every cell type.
   - TIER 3 (no sig pathways at all):
       full fallback -- top {--top-receptor-seeds} receptors + top-N TFs unfiltered,
       rank-based DEG fill.

   In all tiers, receptors are kept as the top {--top-receptor-seeds} by rank score
   (decoupled from --top-receptors, which only controls the ORA gene-list size).

   - Seed CSV includes a `seed_source` column with values:
       receptor_activity | tf_activity | deg_fill
     The .txt output is unchanged (Protein, RWRS -- phuego2 input format preserved).

Outputs:
  - no_ST_pathway_enrichment_<CT>_<source>__<run_tag>.csv          (full ORA results)
  - no_ST_pathway_enrichment_sig_<CT>_<source>__<run_tag>.csv      (FDR-filtered, annotated receptor+TF overlaps)
  - no_ST_pathway_enrichment_USED_<CT>_<source>__<run_tag>.csv     (FDR-filtered AND has >=1 receptor AND >=1 TF;
                                                                     this is the strict co-occurrence subset that drives DEG fill)
  - <CT>_no_ST_combined_input_<source>__<run_tag>.csv              (receptor+TF gene list used as ORA input)
  - <CT>_no_ST_pathway_DEGs_added_<source>__<run_tag>.csv          (DEGs added to fill seeds, with fill mode annotation)
  - <CT>_no_ST_seed_nodes_phuego_<source>__<run_tag>.csv/.txt      (final seed nodes with UniProt mapping)
  - background_universe_stats__<run_tag>.csv                       (per-CT background gene counts and thresholds)
"""

import os
import re
import glob
import argparse
from typing import Optional, Dict, Tuple, List, Set

import numpy as np
import pandas as pd
import scanpy as sc
import gseapy as gp
import scipy.sparse as sp
from pandas.errors import EmptyDataError

# -------------------- gseapy download_library  --------------------
def _patch_gseapy_download_library():
    """
    gseapy <=1.1.x calls response.iter_lines(decode_unicode="utf-8") on a
    requests.Response whose encoding is None (Enrichr doesn't set charset),
    so bytes leak through and line.strip().split("\\t") crashes with:
        TypeError: a bytes-like object is required, not 'str'
    This replaces download_library with a safe version that sets
    response.encoding = 'utf-8' and also decodes defensively.
    """
    import os as _os
    import requests as _req
    import gseapy as _gp
    import gseapy.parser as _pp
    from gseapy.utils import DEFAULT_CACHE_PATH as _CACHE

    _DEFAULT = ["human", "mouse", "hs", "mm",
                "homo sapiens", "mus musculus", "h. sapiens", "m. musculus"]
    _ORGANISMS = {
        "Fly":   ["fly", "d. melanogaster", "drosophila melanogaster"],
        "Yeast": ["yeast", "s. cerevisiae", "saccharomyces cerevisiae"],
        "Worm":  ["worm", "c. elegans", "caenorhabditis elegans", "nematode"],
        "Fish":  ["fish", "d. rerio", "danio rerio", "zebrafish"],
    }

    def _resolve_db(organism: str) -> str:
        o = str(organism).lower()
        if o in _DEFAULT:
            return "Enrichr"
        for k, v in _ORGANISMS.items():
            if o in v:
                return k
        raise ValueError(
            f"Unknown organism: {organism}. "
            f"Expected one of: Human, Mouse, Yeast, Fly, Fish, Worm"
        )

    def download_library_fixed(name, organism="human", filename=None):
        database = _resolve_db(organism)
        _os.makedirs(_CACHE, exist_ok=True)
        cache_file = _os.path.join(_CACHE, f"{database}.{name}.gmt")

        # local cache hit
        if _os.path.isfile(cache_file) and _os.path.getsize(cache_file) > 0:
            gs = {}
            with open(cache_file) as fh:
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 3 or not parts[0]:
                        continue
                    gs[parts[0]] = [p for p in parts[2:] if p]
            return gs

        # online fetch
        url = (f"http://maayanlab.cloud/{database}/geneSetLibrary"
               f"?mode=text&libraryName={name}")
        r = _req.get(url, timeout=None, stream=True)
        if not r.ok:
            raise Exception(
                f"Error fetching gene set library '{name}' for organism "
                f"'{organism}' (HTTP {r.status_code}). Check the library name."
            )
        r.encoding = "utf-8"  # <-- the actual fix

        gs = {}
        with open(cache_file, "w") as fout:
            for raw in r.iter_lines(chunk_size=1024, decode_unicode=True):
                if raw is None:
                    continue
                if isinstance(raw, bytes):              # defensive belt-and-braces
                    raw = raw.decode("utf-8", errors="replace")
                parts = raw.rstrip("\n").split("\t")
                if len(parts) < 3 or not parts[0]:
                    continue
                k = parts[0]
                v = [x.split(",")[0] for x in parts[2:] if x]
                gs[k] = v
                fout.write(f"{k}\t\t" + "\t".join(v) + "\n")

        if not gs:
            # don't leave an empty file in cache - it'd poison future runs
            try:
                _os.remove(cache_file)
            except OSError:
                pass
            raise Exception(
                f"Library '{name}' returned no gene sets for organism "
                f"'{organism}'. The library name is likely wrong."
            )
        return gs

    _pp.download_library = download_library_fixed
    _gp.parser.download_library = download_library_fixed


_patch_gseapy_download_library()
# --------------------------------------------------------------------------------

# -------------------------- utils --------------------------
def safe_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("_")


def safe_read_csv(path: str, **kwargs) -> pd.DataFrame:
    try:
        if path is None or (not os.path.exists(path)) or os.path.getsize(path) == 0:
            return pd.DataFrame()
        return pd.read_csv(path, **kwargs)
    except EmptyDataError:
        return pd.DataFrame()
    except Exception as e:
        print(f"  ⚠️ Could not read CSV: {path} ({e})")
        return pd.DataFrame()


def _first_existing(paths):
    for p in paths:
        if p and os.path.exists(p):
            return p
    return None


def _glob_first(patterns):
    for pat in patterns:
        hits = sorted([h for h in glob.glob(pat, recursive=True) if os.path.isfile(h)])
        if hits:
            return hits[0]
    return None


def _canon(s: str) -> str:
    return str(s).strip().upper()


# -------------------------- complex SYMBOL expansion --------------------------
_COMPLEX_SPLIT_RE = re.compile(r"[_:+|&;,/ \t]+")


def expand_symbol_complexes_symbol_rwrs(df: pd.DataFrame, keep_complex: bool = False) -> pd.DataFrame:
    if df is None or df.empty:
        return pd.DataFrame(columns=["SYMBOL", "RWRS"])

    rows = []
    for _, r in df.iterrows():
        sym = str(r["SYMBOL"]).strip()
        if not sym:
            continue
        rwrs = r["RWRS"]
        parts = [p for p in _COMPLEX_SPLIT_RE.split(sym) if p]

        if len(parts) <= 1:
            rows.append((sym, rwrs))
            continue

        if keep_complex:
            rows.append((sym, rwrs))

        for p in parts:
            rows.append((p, rwrs))

    out = pd.DataFrame(rows, columns=["SYMBOL", "RWRS"])
    out["SYMBOL"] = out["SYMBOL"].astype(str).str.strip().str.upper()
    out["RWRS"] = pd.to_numeric(out["RWRS"], errors="coerce")
    out = out.dropna(subset=["RWRS"])
    out = out[out["SYMBOL"] != ""]
    out = out.groupby("SYMBOL", as_index=False)["RWRS"].max()
    return out


def normalize_to_symbol_rwrs(df: pd.DataFrame, keep_complex: bool = False) -> pd.DataFrame:
    """Normalize any table to columns SYMBOL, RWRS, then expand complexes."""
    if df is None or df.empty:
        return pd.DataFrame(columns=["SYMBOL", "RWRS"])

    df = df.copy()

    # SYMBOL column
    if "SYMBOL" not in df.columns:
        for alt in [
            "gene", "Gene", "GENE", "symbol", "Symbol",
            "node", "Node", "name", "Name",
            "receptor", "Receptor",
            "tf", "TF"
        ]:
            if alt in df.columns:
                df = df.rename(columns={alt: "SYMBOL"})
                break

    # RWRS column (score)
    if "RWRS" not in df.columns:
        for alt in [
            "RWRS", "rwrs",
            "rank_score", "Rank_score",
            "activity", "Receptor_activity",
            "utilization", "Utilization",
            "inflow_post", "Inflow_post",
            "avg_log2FC", "logFC", "LogFC",
            "score", "Score"
        ]:
            if alt in df.columns:
                df = df.rename(columns={alt: "RWRS"})
                break

    if not {"SYMBOL", "RWRS"}.issubset(df.columns):
        return pd.DataFrame(columns=["SYMBOL", "RWRS"])

    df = df[["SYMBOL", "RWRS"]].dropna()
    df["SYMBOL"] = df["SYMBOL"].astype(str).str.strip().str.upper()
    df["RWRS"] = pd.to_numeric(df["RWRS"], errors="coerce")
    df = df.dropna(subset=["RWRS"])
    df = df[df["SYMBOL"] != ""]

    # Expand complexes
    df = expand_symbol_complexes_symbol_rwrs(df, keep_complex=keep_complex)
    return df


def detect_adj_p_col(res: pd.DataFrame) -> Optional[str]:
    if res is None or res.empty:
        return None
    cols = list(res.columns)
    for c in cols:
        cl = c.lower().replace("_", " ").strip()
        if "adjust" in cl and "p" in cl:
            return c
    for c in cols:
        cl = c.lower().replace("_", " ").strip()
        if cl in {"fdr", "qval", "q-value", "q value"}:
            return c
        if "fdr" in cl and ("val" in cl or "value" in cl):
            return c
    return None


# -------------------------- LR DB receptor set (exclude receptors from DEG-add) --------------------------
_LR_SPLIT_RE = re.compile(r"[_:;|+&,\s/]+")


def _lr_components(symbol: str) -> List[str]:
    full = _canon(symbol)
    parts = [p for p in _LR_SPLIT_RE.split(full) if p]
    out = []
    for x in [full] + parts:
        if x and x not in out:
            out.append(x)
    return out


def _infer_lr_receptor_col(db: pd.DataFrame) -> Optional[str]:
    cols = list(db.columns)
    low = {c.lower(): c for c in cols}
    rec_candidates = [
        "receptor", "receptor_gene_symbol", "receptor_symbol", "receptor_name",
        "receptor_genesymbol", "receptor_gene"
    ]
    return next((low[c] for c in rec_candidates if c in low), None)


def load_lr_receptor_set(lr_db_path: str) -> Set[str]:
    if (not lr_db_path) or (not os.path.exists(lr_db_path)) or os.path.getsize(lr_db_path) == 0:
        print(f"  ⚠️ LR_DB not found/empty: {lr_db_path} -> receptor exclusion disabled.")
        return set()

    db = safe_read_csv(lr_db_path)
    if db.empty:
        print(f"  ⚠️ LR_DB read empty: {lr_db_path} -> receptor exclusion disabled.")
        return set()

    rec_col = _infer_lr_receptor_col(db)
    if rec_col is None:
        print(f"  ⚠️ Could not infer receptor column in LR_DB. Columns: {list(db.columns)}")
        return set()

    rec_set = set()
    for r in db[rec_col].astype(str).tolist():
        for c in _lr_components(r):
            rec_set.add(c)
    return rec_set


# ---- TF universe loader -----------------------------------------------
def load_tf_universe(tf_universe_path: str) -> Set[str]:
    """
    Load the full TF universe from the wide-format TF activity matrix
    (rows = cell types, columns = TF gene symbols, first column = 'cell_type').

    The column *headers* (excluding the first 'cell_type' column) are treated as
    the canonical TF universe and used to block TF symbols from entering the DEG fill.

    Returns an upper-cased set of TF symbols, or an empty set if the file is
    missing / unreadable.
    """
    if (not tf_universe_path) or (not os.path.exists(tf_universe_path)) or os.path.getsize(tf_universe_path) == 0:
        print(f"  ⚠️ TF universe file not found/empty: {tf_universe_path} -> TF universe exclusion disabled.")
        return set()

    try:
        # Only read the header row -- no need to load all the numeric data
        header_df = pd.read_csv(tf_universe_path, nrows=0)
        tf_cols = [c for c in header_df.columns if c.strip().lower() != "cell_type"]
        tf_set = {str(c).strip().upper() for c in tf_cols if str(c).strip()}
        print(f"  🧬 TF universe loaded: {len(tf_set):,} TF symbols from {os.path.basename(tf_universe_path)}")
        return tf_set
    except Exception as e:
        print(f"  ⚠️ Could not read TF universe file: {tf_universe_path} ({e}) -> TF universe exclusion disabled.")
        return set()


# -------------------------- file finders --------------------------
def find_deg_file(deg_dir, ct):
    ct_safe = safe_name(ct)
    p1 = os.path.join(deg_dir, f"{ct_safe}_DEGs.csv")
    if os.path.exists(p1):
        return p1
    return _glob_first([
        os.path.join(deg_dir, "**", f"{ct_safe}_DEGs.csv"),
        os.path.join(deg_dir, "**", f"*{ct_safe}*DEG*csv"),
    ])


def find_tf_file(tf_dir, ct, top_tfs: int = 20):
    """Prefer top{top_tfs}, fallback top10, then any top* / TF csv."""
    ct_safe = safe_name(ct)

    pN = os.path.join(tf_dir, f"{ct_safe}_TF_activity_top{int(top_tfs)}.csv")
    if os.path.exists(pN):
        return pN

    p10 = os.path.join(tf_dir, f"{ct_safe}_TF_activity_top10.csv")
    if os.path.exists(p10):
        return p10

    return _glob_first([
        os.path.join(tf_dir, "**", f"{ct_safe}_TF_activity_top*.csv"),
        os.path.join(tf_dir, "**", f"*{ct_safe}*TF*csv"),
        os.path.join(tf_dir, "**", f"*{ct_safe}*tf*csv"),
    ])


def find_receptor_activity_full_file(rec_act_dir, ct, source_tag, prefix=None):
    """
    Find FULL receptor activity file only.
    Falls back to TOP files if FULL is not present (with a warning).
    """
    ct_safe = safe_name(ct)
    pre = safe_name(prefix) + "__" if prefix else ""

    if source_tag == "cci":
        key = "receptor_activity_from_CCI"
    elif source_tag == "deg":
        key = "receptor_activity_onlyDEG"
    else:
        raise ValueError("source_tag must be 'cci' or 'deg'")

    # FULL (preferred)
    full_path = _first_existing([
        os.path.join(rec_act_dir, f"{pre}{ct_safe}__{key}__FULL.csv"),
        os.path.join(rec_act_dir, f"{ct_safe}__{key}__FULL.csv"),
    ]) or _glob_first([
        os.path.join(rec_act_dir, f"{pre}{ct_safe}__{key}__FULL.csv"),
        os.path.join(rec_act_dir, f"{ct_safe}__{key}__FULL.csv"),
        os.path.join(rec_act_dir, "**", f"{pre}{ct_safe}__{key}__FULL.csv"),
        os.path.join(rec_act_dir, "**", f"{ct_safe}__{key}__FULL.csv"),
    ])

    if full_path:
        return full_path, "FULL"

    # Fallback to TOP if FULL not present
    top_path = _glob_first([
        os.path.join(rec_act_dir, f"{pre}{ct_safe}__{key}__TOP*.csv"),
        os.path.join(rec_act_dir, f"{ct_safe}__{key}__TOP*.csv"),
        os.path.join(rec_act_dir, "**", f"{pre}{ct_safe}__{key}__TOP*.csv"),
        os.path.join(rec_act_dir, "**", f"{ct_safe}__{key}__TOP*.csv"),
    ])

    if top_path:
        print(f"  ⚠️ FULL receptor file not found for {ct_safe} [{source_tag}]; falling back to TOP file: {os.path.basename(top_path)}")
        return top_path, "TOP_FALLBACK"

    return None, "MISSING"


def rescale_rwrs_minmax(df: pd.DataFrame, eps: float = 1e-6) -> pd.DataFrame:
    """Rescale RWRS to [eps, 1] to eliminate z-score negatives while preserving rank order."""
    df = df.copy()
    mn, mx = df["RWRS"].min(), df["RWRS"].max()
    if mx > mn:
        df["RWRS"] = (df["RWRS"] - mn) / (mx - mn)
        df["RWRS"] = df["RWRS"].clip(lower=eps)
    else:
        # all values identical -- assign uniform small positive value
        df["RWRS"] = eps
    return df


def load_receptor_activity_full(
    rec_act_dir, ct, source_tag, prefix=None, keep_complex=False
) -> Tuple[pd.DataFrame, Optional[str], str]:
    f, mode = find_receptor_activity_full_file(rec_act_dir, ct, source_tag, prefix=prefix)
    if f is None:
        return pd.DataFrame(columns=["SYMBOL", "RWRS"]), None, "MISSING"

    df = normalize_to_symbol_rwrs(safe_read_csv(f), keep_complex=keep_complex)
    if df.empty:
        return df, f, "MISSING"

    # Sort by RWRS descending; keep all (no truncation)
    df = df.sort_values("RWRS", ascending=False).drop_duplicates(subset=["SYMBOL"], keep="first")

    # Rescale to [eps, 1] to eliminate z-score negatives while preserving rank order
    df = rescale_rwrs_minmax(df)

    return df.reset_index(drop=True), f, mode


# -------------------------- AnnData CT background (expr fraction) --------------------------
def infer_celltype_col(obs: pd.DataFrame, preferred: str = "cell_type") -> str:
    if preferred in obs.columns:
        return preferred
    for c in ["cell_type", "celltype", "Cell_type", "CellType", "celltype_final", "annotation", "cell_ontology_class"]:
        if c in obs.columns:
            return c
    for c in obs.columns:
        if "cell" in c.lower() and "type" in c.lower():
            return c
    raise ValueError("Could not infer cell type column in adata.obs.")


def _norm_label(x: str) -> str:
    x = str(x).strip().lower()
    x = x.replace(" ", "_").replace("-", "_")
    x = re.sub(r"_+", "_", x)
    return x


def match_celltype_label(target: str, labels: List[str]) -> Optional[str]:
    t = str(target).strip()
    if t in labels:
        return t
    tn = _norm_label(t)
    lut = {_norm_label(x): x for x in labels}
    if tn in lut:
        return lut[tn]
    for k, v in lut.items():
        if tn in k or k in tn:
            return v
    return None


def _pick_expr_matrix(sub, layer: Optional[str]) -> Tuple[object, str]:
    if layer and layer in sub.layers:
        return sub.layers[layer], f"layer:{layer}"
    for cand in ["counts", "raw_counts", "logcounts"]:
        if cand in sub.layers:
            return sub.layers[cand], f"layer:{cand}"
    return sub.X, "X"


def _count_genes_at_frac(frac_per_gene: np.ndarray, frac_threshold: float) -> int:
    return int(np.sum(frac_per_gene >= float(frac_threshold)))


def choose_frac_threshold_above_floor(
    frac_per_gene: np.ndarray,
    floor_frac: float,
    target_min_genes: int,
    target_max_genes: int,
) -> Tuple[float, int]:
    floor_frac = float(floor_frac)
    floor_frac = max(0.0, min(1.0, floor_frac))

    c_floor = _count_genes_at_frac(frac_per_gene, floor_frac)
    if c_floor <= int(target_max_genes):
        return floor_frac, c_floor

    lo, hi = floor_frac, 1.0
    best_f = hi
    best_c = _count_genes_at_frac(frac_per_gene, best_f)

    for _ in range(30):
        mid = (lo + hi) / 2.0
        c_mid = _count_genes_at_frac(frac_per_gene, mid)
        if c_mid <= int(target_max_genes):
            best_f, best_c = mid, c_mid
            hi = mid
        else:
            lo = mid

    return float(best_f), int(best_c)


def build_background_for_celltype(
    adata,
    celltype_value: str,
    celltype_col: str,
    layer: Optional[str],
    expr_frac_min: float,
    target_min_genes: int,
    target_max_genes: int,
) -> Tuple[List[str], float, int, int, str]:
    mask = (adata.obs[celltype_col].astype(str) == str(celltype_value)).values
    n_cells = int(np.sum(mask))
    if n_cells == 0:
        return [], float(expr_frac_min), 0, 0, "NA"

    sub = adata[mask]
    X, mat_label = _pick_expr_matrix(sub, layer)

    if sp.issparse(X):
        nnz = np.asarray((X > 0).sum(axis=0)).ravel().astype(np.int64)
    else:
        nnz = np.asarray((X > 0).sum(axis=0)).ravel().astype(np.int64)

    frac = nnz / max(n_cells, 1)
    frac_used, _ = choose_frac_threshold_above_floor(
        frac_per_gene=frac,
        floor_frac=float(expr_frac_min),
        target_min_genes=int(target_min_genes),
        target_max_genes=int(target_max_genes),
    )

    genes = np.asarray(sub.var_names, dtype=str)
    keep = genes[frac >= frac_used].tolist()
    keep = [str(g).strip().upper() for g in keep if str(g).strip()]
    return keep, float(frac_used), int(len(keep)), int(n_cells), mat_label


# -------------------------- enrichment --------------------------
def run_enrichr_ora(gene_list: List[str], background: List[str], genesets_dict: dict) -> pd.DataFrame:
    if not gene_list or len(set(gene_list)) < 3:
        return pd.DataFrame()
    if not background or len(set(background)) < 50:
        return pd.DataFrame()
    try:
        enr = gp.enrich(
            gene_list=gene_list,
            gene_sets=genesets_dict,
            background=background,
            outdir=None,
            cutoff=1.0,
            verbose=False,
        )
        res = enr.results if hasattr(enr, "results") else None
        return res if res is not None else pd.DataFrame()
    except Exception as e:
        print(f"  ⚠️ gseapy.enrich failed: {e}")
        return pd.DataFrame()


def _write_seed_outputs(final_df: pd.DataFrame, uni_map_df: pd.DataFrame, out_dir: str,
                        ct_safe: str, source_tag: str, run_tag: str, top_n: int):
    final = final_df.copy()
    final["SYMBOL"] = final["SYMBOL"].astype(str).str.strip().str.upper()
    final["RWRS"] = pd.to_numeric(final["RWRS"], errors="coerce")
    final = final.dropna(subset=["RWRS"])
    final = final[final["SYMBOL"] != ""]

    has_source = "seed_source" in final.columns

    final = final.sort_values("RWRS", ascending=False)
    final_gene = final.drop_duplicates(subset=["SYMBOL"], keep="first").head(int(top_n))

    if uni_map_df is not None and {"Protein", "SYMBOL"}.issubset(uni_map_df.columns):
        final2 = final_gene.merge(uni_map_df[["Protein", "SYMBOL"]], on="SYMBOL", how="inner")
    else:
        cols = ["Protein", "SYMBOL", "RWRS"] + (["seed_source"] if has_source else [])
        final2 = pd.DataFrame(columns=cols)

    if not final2.empty:
        final2["Protein"] = final2["Protein"].astype(str).str.strip()
        final2 = final2.replace({"Protein": {"nan": "", "NA": "", "None": ""}})
        final2 = final2.dropna(subset=["Protein"])
        final2 = final2[final2["Protein"] != ""]
        final2 = final2.sort_values("RWRS", ascending=False).drop_duplicates(subset=["Protein"], keep="first")

    seed_csv = os.path.join(out_dir, f"{ct_safe}_no_ST_seed_nodes_phuego_{source_tag}__{run_tag}.csv")
    seed_txt = os.path.join(out_dir, f"{ct_safe}_no_ST_seed_nodes_phuego_{source_tag}__{run_tag}.txt")

    csv_cols = ["Protein", "SYMBOL", "RWRS"] + (["seed_source"] if has_source else [])
    final2[csv_cols].to_csv(seed_csv, index=False)
    final2[["Protein", "RWRS"]].to_csv(seed_txt, sep="\t", index=False, header=False)

    n_genes = final_gene["SYMBOL"].nunique() if not final_gene.empty else 0
    n_prot  = len(final2)
    print(f"  🧾 wrote: genes={n_genes} (<=top_n={top_n}) -> proteins={n_prot}")
    if n_prot == 0:
        print("  ⚠️ 0 proteins after UniProt mapping (phuego2 would have nothing to run).")


def build_seed_for_source(
    ct: str,
    source_tag: str,
    recs_full_df: pd.DataFrame,
    top_receptors: int,
    top_receptor_seeds: int,
    tf_df: pd.DataFrame,
    degs_df: pd.DataFrame,
    genesets_dict: dict,
    background_genes: List[str],
    uni_map_df: pd.DataFrame,
    out_dir: str,
    pth_dir_run: str,
    run_tag: str,
    alpha: float,
    top_n: int,
    lr_receptor_set: Set[str],
    tf_universe_set: Set[str],
    save_debug_deg_add: bool = True,
):
    ct_safe = safe_name(ct)

    if recs_full_df.empty:
        print(f"  ⚠️ {ct_safe} [{source_tag}] receptors empty -> skip")
        return
    if tf_df.empty:
        print(f"  ⚠️ {ct_safe} [{source_tag}] TF empty -> skip")
        return
    if degs_df is None or degs_df.empty:
        print(f"  ⚠️ {ct_safe} [{source_tag}] DEGs empty -> skip")
        return

    bg = [str(g).strip().upper() for g in background_genes if str(g).strip()]
    bg_set = set(bg)

    recs_full_df = recs_full_df.copy()
    tf_df        = tf_df.copy()
    degs_df      = degs_df.copy()

    recs_full_df["SYMBOL"] = recs_full_df["SYMBOL"].astype(str).str.strip().str.upper()
    tf_df["SYMBOL"]        = tf_df["SYMBOL"].astype(str).str.strip().str.upper()
    degs_df["SYMBOL"]      = degs_df["SYMBOL"].astype(str).str.strip().str.upper()

    recs_full_df = recs_full_df.sort_values("RWRS", ascending=False).drop_duplicates(subset=["SYMBOL"], keep="first")
    tf_df        = tf_df.sort_values("RWRS", ascending=False).drop_duplicates(subset=["SYMBOL"], keep="first")
    degs_df      = degs_df.sort_values("RWRS", ascending=False).drop_duplicates(subset=["SYMBOL"], keep="first")

    tf_set = set(tf_df["SYMBOL"].tolist()); tf_set.discard("")

    # Truncate to top_receptors BEFORE building the ORA gene list.
    # The FULL table is loaded to preserve all receptor symbols for exclusion
    # purposes, but only the top_receptors are used for ORA.
    # NOTE: receptor *seeds* are controlled separately by top_receptor_seeds (below)
    # and are NOT pathway-filtered.
    full_rec_set = set(recs_full_df["SYMBOL"].tolist()); full_rec_set.discard("")
    recs_top_df  = recs_full_df.head(int(top_receptors)).copy()
    top_rec_set  = set(recs_top_df["SYMBOL"].tolist()); top_rec_set.discard("")

    comb = pd.concat([recs_top_df, tf_df], ignore_index=True)
    comb = comb[comb["SYMBOL"] != ""].drop_duplicates(subset=["SYMBOL"])

    comb_out = os.path.join(out_dir, f"{ct_safe}_no_ST_combined_input_{source_tag}__{run_tag}.csv")
    comb.to_csv(comb_out, index=False)

    gene_list = [g for g in comb["SYMBOL"].tolist() if g in bg_set]
    print(
        f"  🧪 {ct_safe} [{source_tag}] ORA gene_list={len(set(gene_list))} / combined={len(comb)} "
        f"(top_recs={len(recs_top_df)}, tfs={len(tf_df)}) | background={len(bg_set)}"
    )

    full_enr_out = os.path.join(pth_dir_run, f"no_ST_pathway_enrichment_{ct_safe}_{source_tag}__{run_tag}.csv")
    sig_enr_out  = os.path.join(pth_dir_run, f"no_ST_pathway_enrichment_sig_{ct_safe}_{source_tag}__{run_tag}.csv")
    used_out     = os.path.join(pth_dir_run, f"no_ST_pathway_enrichment_USED_{ct_safe}_{source_tag}__{run_tag}.csv")

    # USED pathways (strict, tier 1) = FDR-sig AND has >=1 receptor AND >=1 TF.
    pathway_deg_universe: Set[str] = set()
    pathway_rec_set:      Set[str] = set()
    pathway_tf_set:       Set[str] = set()
    used_pathways_found:  bool = False
    used_rows:            List[str] = []

    # Sig pathways (relaxed, tier 2) = ALL FDR-sig pathways.
    sig_pathway_deg_universe: Set[str] = set()
    sig_pathway_rec_set:      Set[str] = set()
    sig_pathway_tf_set:       Set[str] = set()
    sig_pathways_found:       bool = False
    sig_rows:                 List[str] = []

    res = run_enrichr_ora(gene_list=gene_list, background=bg, genesets_dict=genesets_dict)
    if res is None or res.empty:
        pd.DataFrame().to_csv(full_enr_out, index=False)
        pd.DataFrame().to_csv(sig_enr_out, index=False)
        pd.DataFrame().to_csv(used_out, index=False)
        print(f"  ⚠️ {ct_safe} [{source_tag}] ORA empty -> fallback mode (top{top_receptors} receptors, all TFs, rank-based DEGs).")
    else:
        res.to_csv(full_enr_out, index=False)

        adj_col = detect_adj_p_col(res)
        if adj_col is not None:
            res[adj_col] = pd.to_numeric(res[adj_col], errors="coerce")
            res_sig = res.loc[res[adj_col] <= float(alpha)].copy()
        else:
            res_sig = res.copy()

        if res_sig.empty or "Term" not in res_sig.columns:
            res_sig.to_csv(sig_enr_out, index=False)
            pd.DataFrame().to_csv(used_out, index=False)
            print(f"  ⚠️ {ct_safe} [{source_tag}] no significant pathways -> fallback mode.")
        else:
            term_list = [str(t) for t in res_sig["Term"].astype(str).tolist()]

            n_rec    = []
            n_tf     = []
            rec_hits = []
            tf_hits  = []

            for term in term_list:
                genes    = set([str(g).strip().upper() for g in genesets_dict.get(term, []) if str(g).strip()])
                genes_bg = genes & bg_set

                rh = sorted(list(genes_bg & top_rec_set))
                th = sorted(list(genes_bg & tf_set))

                n_rec.append(len(rh))
                n_tf.append(len(th))
                rec_hits.append(";".join(rh[:50]))
                tf_hits.append(";".join(th[:50]))

                # Sig-level tracking (broad, tier 2 fallback gate -- ALL sig pathways).
                sig_rows.append(term)
                sig_pathway_deg_universe.update(genes_bg)
                sig_pathway_rec_set.update(rh)
                sig_pathway_tf_set.update(th)

                # USED-level tracking (strict, tier 1 gate -- co-occurrence required).
                if len(rh) > 0 and len(th) > 0:
                    used_rows.append(term)
                    pathway_deg_universe.update(genes_bg)
                    pathway_rec_set.update(rh)
                    pathway_tf_set.update(th)

            res_sig = res_sig.copy()
            res_sig["n_overlap_receptors"] = n_rec
            res_sig["n_overlap_tfs"]       = n_tf
            res_sig["overlap_receptors"]   = rec_hits
            res_sig["overlap_tfs"]         = tf_hits
            res_sig.to_csv(sig_enr_out, index=False)

            res_used = res_sig.loc[res_sig["Term"].astype(str).isin(set(used_rows))].copy()
            res_used.to_csv(used_out, index=False)

            if len(used_rows) > 0:
                used_pathways_found = True
            if len(sig_rows) > 0:
                sig_pathways_found = True

            print(
                f"  ✅ {ct_safe} [{source_tag}] pathways: sig={len(res_sig)} | "
                f"used(>=1 receptor & >=1 TF)={len(res_used)} | "
                f"pathway_gene_universe(raw)={len(pathway_deg_universe)} | "
                f"pathway_recs={len(pathway_rec_set)} | pathway_tfs={len(pathway_tf_set)}"
            )

    # ── SEEDS ──────────────────────────────────────────────────────────────────

    broad_exclude_set = lr_receptor_set | tf_universe_set
    if broad_exclude_set:
        print(
            f"  🔒 DEG exclusion: {len(lr_receptor_set)} LR-db receptor universe symbols + "
            f"{len(tf_universe_set)} TF-universe symbols = {len(broad_exclude_set)} total excluded from DEG pool"
        )

    # ── TIER DISPATCH ─────────────────────────────────────────────────────────
    # Tier dispatch now only governs TF filtering and the DEG-fill pathway gate.
    # Receptor seeds are ALWAYS the top `top_receptor_seeds` receptors (see below),
    # regardless of tier.
    # Tier 1 (USED): co-occurrence pathways exist           -> strict TF gate
    # Tier 2 (sig):  sig pathways exist, no co-occurrence   -> relaxed TF gate
    # Tier 3 (full fallback): no sig pathways               -> TFs unfiltered, rank-based DEGs
    if used_pathways_found:
        tier_label           = "tier1_USED"
        active_tf_set        = pathway_tf_set
        active_deg_universe  = pathway_deg_universe
    elif sig_pathways_found:
        tier_label           = "tier2_sig"
        active_tf_set        = sig_pathway_tf_set
        active_deg_universe  = sig_pathway_deg_universe
    else:
        tier_label           = "tier3_fallback"
        active_tf_set        = None
        active_deg_universe  = None

    # ── active-TF filtering ─────────────────────────────────────────────────────
    # TFs are still gated by the active tier's pathway membership.
    if tier_label != "tier3_fallback":
        tfs_df = tf_df.loc[tf_df["SYMBOL"].isin(active_tf_set)].copy()
    else:
        tfs_df = tf_df.copy()

    # ── Receptor seeds (NOT pathway-filtered) ──────────────────────────────────
    # Always keep the top `top_receptor_seeds` receptors by rank for EVERY cell type.
    # Restrict to receptors that will actually survive the symbol->Protein merge in
    # _write_seed_outputs: must exist in the UniProt map, and must not be a complex
    # string (kept by --keep-complex, which can never map to a single Protein).
    # Without this, the top-N includes symbols that get silently dropped at mapping,
    # so the realized receptor-seed count comes out below top_receptor_seeds.
    if uni_map_df is not None and "SYMBOL" in uni_map_df.columns:
        _mappable = set(uni_map_df["SYMBOL"].astype(str).str.upper())
    else:
        _mappable = set(recs_full_df["SYMBOL"])
    recs_seedable = recs_full_df[
        recs_full_df["SYMBOL"].isin(_mappable)
        & ~recs_full_df["SYMBOL"].str.contains(r"[_:+|&;,/ ]", regex=True)
    ].copy()
    recs_df = recs_seedable.head(int(top_receptor_seeds)).copy()
    seed_rec_set = set(recs_df["SYMBOL"].tolist()); seed_rec_set.discard("")

    # ── DEG pool (exclude all top-N receptors, all top-N TFs, LR + TF universe) ──
    # Note: top_rec_set (top_receptors) is a superset of the receptor seeds, so the
    # full top-receptors block still keeps every receptor seed out of the DEG fill.
    used_rec_tf_set = top_rec_set | seed_rec_set | tf_set
    deg_pool = degs_df.loc[~degs_df["SYMBOL"].isin(used_rec_tf_set | broad_exclude_set)].copy()

    n_fixed = len(recs_df) + len(tfs_df)
    need = max(0, int(top_n) - int(n_fixed))

    # ── DEG fill ─────────────────────────────────────────────────────────────
    if tier_label != "tier3_fallback":
        pathway_deg_universe_clean = active_deg_universe - broad_exclude_set
        deg_pool_pathway = deg_pool.loc[
            deg_pool["SYMBOL"].isin(pathway_deg_universe_clean)
        ].copy()

        if len(deg_pool_pathway) >= need:
            deg_add      = deg_pool_pathway.head(int(need)).copy()
            deg_add_mode = f"{tier_label}_pathway_aware_clean"
        else:
            already      = set(deg_pool_pathway["SYMBOL"].tolist())
            deg_fallback = deg_pool.loc[~deg_pool["SYMBOL"].isin(already)].copy()
            n_fallback   = need - len(deg_pool_pathway)
            deg_add      = pd.concat(
                [deg_pool_pathway, deg_fallback.head(int(n_fallback))],
                ignore_index=True
            )
            deg_add_mode = f"{tier_label}_pathway_aware_clean({len(deg_pool_pathway)})+fallback({n_fallback})"
    else:
        deg_add      = deg_pool.head(int(need)).copy()
        deg_add_mode = "tier3_fallback_no_pathways"

    print(
        f"  🔬 Tier: {tier_label} | "
        f"receptors used as seeds={len(recs_df)} (top{top_receptor_seeds}, not pathway-filtered) | "
        f"TFs used as seeds={len(tfs_df)} (top{len(tf_df)}, not pathway-filtered)"
    )

    # ── POST-HOC CONTAMINATION REMOVAL ────────────────────────────────────────
    tf_exclude_posthoc = tf_universe_set if tf_universe_set else set(tf_df["SYMBOL"].tolist())
    posthoc_exclude    = tf_exclude_posthoc | lr_receptor_set | full_rec_set

    contaminated   = deg_add["SYMBOL"].isin(posthoc_exclude)
    n_contaminated = int(contaminated.sum())
    if n_contaminated > 0:
        contaminant_syms = sorted(deg_add.loc[contaminated, "SYMBOL"].tolist())
        print(f"  ⚠️  Post-hoc: {n_contaminated} TF/receptor contaminants found in DEG fill "
              f"-> removing and refilling: {contaminant_syms}")

        deg_add = deg_add.loc[~contaminated].copy()

        already_used = (
            set(deg_add["SYMBOL"].tolist())
            | set(recs_df["SYMBOL"].tolist())
            | set(tfs_df["SYMBOL"].tolist())
        )
        replacement_pool = (
            degs_df
            .loc[~degs_df["SYMBOL"].isin(already_used | posthoc_exclude)]
            .sort_values("RWRS", ascending=False)
            .reset_index(drop=True)
        )
        replacements = replacement_pool.head(n_contaminated).copy()
        n_replaced   = len(replacements)
        if n_replaced < n_contaminated:
            print(f"  ⚠️  Post-hoc: only {n_replaced}/{n_contaminated} slots could be refilled "
                  f"(replacement pool exhausted)")
        else:
            print(f"  ✅ Post-hoc: refilled {n_replaced} slots with clean DEGs: "
                  f"{replacements['SYMBOL'].tolist()}")

        deg_add = pd.concat([deg_add, replacements], ignore_index=True)

    print(f"  🧬 DEG fill mode: {deg_add_mode} | DEGs added={len(deg_add)}")

    if save_debug_deg_add:
        deg_add["_deg_add_mode"] = deg_add_mode
        deg_add_out = os.path.join(out_dir, f"{ct_safe}_no_ST_pathway_DEGs_added_{source_tag}__{run_tag}.csv")
        deg_add.to_csv(deg_add_out, index=False)

    # build final deduplicated seed list with seed_source tracking
    # priority order: receptors -> active TFs -> DEG fill
    seed_layers = [
        (recs_df, "receptor_activity"),
        (tfs_df,  "tf_activity"),
        (deg_add, "deg_fill"),
    ]

    seen = set()
    rows = []
    for df_part, source_label in seed_layers:
        if df_part is None or df_part.empty:
            continue
        for _, r in df_part.iterrows():
            s = str(r["SYMBOL"]).strip().upper()
            if not s or s in seen:
                continue
            seen.add(s)
            rows.append({
                "SYMBOL": s,
                "RWRS": float(r["RWRS"]) if pd.notna(r["RWRS"]) else np.nan,
                "seed_source": source_label,
            })
    final = pd.DataFrame(rows, columns=["SYMBOL", "RWRS", "seed_source"])

    _write_seed_outputs(final, uni_map_df, out_dir, ct_safe, source_tag, run_tag, top_n)

    print(
        f"  ✅ {ct_safe} [{source_tag}] seeds: "
        f"recs(activity)={len(recs_df)} | TFs(activity)={len(tfs_df)} | "
        f"DEG_fill={len(deg_add)} total={len(final)}"
    )


# -------------------------- main --------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Seed nodes: top-receptor ORA. 3-tier dispatch (USED -> sig -> fallback) governs TF filtering and the DEG-fill pathway gate. Receptor seeds are ALWAYS the top --top-receptor-seeds receptors (not pathway-filtered). USED pathways = FDR-sig AND contain BOTH >=1 receptor AND >=1 TF."
    )

    ap.add_argument("--adata", required=True)
    ap.add_argument("--deg-dir", required=True)
    ap.add_argument("--rec-dir", required=True)
    ap.add_argument("--tf-dir", required=True)
    ap.add_argument("--pth-dir", required=True)
    ap.add_argument("--out-dir", required=True)

    ap.add_argument("--uniprot-map", required=True)
    ap.add_argument("--uniprot-id", default="")

    ap.add_argument("--prefix", default="")
    ap.add_argument("--run-tag", default="")
    ap.add_argument("--celltypes", nargs="*", default=None)
    ap.add_argument("--no-debug-deg-add", action="store_true")

    ap.add_argument("--top-n", type=int, default=300)
    ap.add_argument("--top-receptors", type=int, default=30,
                    help="Top receptors used for the ORA gene list (and pathway co-occurrence counting). Does NOT control how many receptors become seeds -- see --top-receptor-seeds.")
    ap.add_argument("--top-receptor-seeds", type=int, default=15,
                    help="Number of top receptors (by rank score) ALWAYS kept as seed nodes for every "
                         "cell type, regardless of pathway membership / tier. Decoupled from "
                         "--top-receptors, which only sizes the ORA gene list.")
    ap.add_argument("--top-tfs", type=int, default=10)

    ap.add_argument("--pval-cutoff", type=float, default=0.05, help="FDR cutoff for enriched pathways (alias).")
    ap.add_argument("--alpha", type=float, default=None, help="FDR cutoff for enriched pathways (preferred).")

    ap.add_argument("--reactome-lib", default="Reactome_Pathways_2024")
    ap.add_argument("--organism", default="Human")

    ap.add_argument("--lr-db", default="/nfs/research/petsalaki/users/iguaracy/scRNA_seq_analysis/R/L_R_databases/LIANA_CellChatDB_CellphoneDB_database.csv")

    ap.add_argument(
        "--tf-universe",
        default="",
        help=(
            "Path to the wide-format TF activity matrix whose column headers define the full TF "
            "universe (e.g. TF_activity_by_celltype.csv). TF symbols found here will be excluded "
            "from the DEG fill pool, preventing any TF (even one not in the per-CT top-N list) "
            "from entering seeds via the DEG slot. Leave blank to disable."
        ),
    )

    ap.add_argument("--celltype-col", default="cell_type")
    ap.add_argument("--adata-layer", default="", help="Layer for expr>0 detection; blank=auto.")
    ap.add_argument("--expr-frac-min", type=float, default=0.20)
    ap.add_argument("--target-min-genes", type=int, default=5000)
    ap.add_argument("--target-max-genes", type=int, default=7000)

    ap.add_argument("--keep-complex", action="store_true",
                    help="Keep complex symbols (e.g., ITGAV_ITGB5) in addition to split subunits.")

    args = ap.parse_args()

    alpha = float(args.alpha) if args.alpha is not None else float(args.pval_cutoff)

    os.makedirs(args.out_dir, exist_ok=True)
    run_tag = safe_name(args.run_tag) if args.run_tag else safe_name(os.path.basename(args.out_dir.rstrip("/")))
    pth_dir_run = os.path.join(args.pth_dir, run_tag)
    os.makedirs(pth_dir_run, exist_ok=True)

    adata = sc.read_h5ad(args.adata)
    ct_col = args.celltype_col if args.celltype_col in adata.obs.columns else infer_celltype_col(adata.obs, args.celltype_col)
    available_cts = list(pd.Series(adata.obs[ct_col].astype(str)).unique())
    layer = args.adata_layer.strip() if args.adata_layer.strip() else None

    print(f"🧬 AnnData: {args.adata}")
    print(f"🧾 CT column: {ct_col}")
    print(f"🧪 expr matrix: {'auto' if layer is None else ('layer:'+layer)}")
    print(f"📌 expressed gene cutoff floor: >= {args.expr_frac_min:.2f} of CT cells (expr>0)")
    print(f"🎯 target background genes: {args.target_min_genes}-{args.target_max_genes}")
    print(f"🧪 enrichment FDR cutoff (alpha): {alpha}")
    print(f"🧩 keep_complex={args.keep_complex} (complex splitting always ON)")
    print(f"🧬 ORA input: top{args.top_receptors} receptors + TOP{args.top_tfs} TFs")
    print(
        f"🧬 seeds (3-tier, no rescue): "
        f"tier1=USED(receptor+TF co-occurrence) | tier2=sig(any FDR-sig) | tier3=full fallback. "
        f"Top{args.top_receptor_seeds} receptors ALWAYS kept (NOT pathway-filtered, all tiers); "
        f"top{args.top_tfs} TFs filtered by active tier's pathway gate. "
        f"DEG fill up to TOP{args.top_n}."
    )
    print(f"🔄 fallback (no sig pathways): top{args.top_receptor_seeds} receptors + TFs unfiltered + rank-based DEG fill")
    print(f"📚 Enrichr library: {args.reactome_lib} | organism={args.organism}")

    try:
        genesets = gp.get_library(name=args.reactome_lib, organism=args.organism)
    except Exception as e:
        raise RuntimeError(f"Failed to fetch Enrichr library '{args.reactome_lib}'. Error: {e}")

    lr_receptor_set = load_lr_receptor_set(args.lr_db)
    print(f"🧬 LR receptor symbols loaded: {len(lr_receptor_set):,}")

    tf_universe_set = load_tf_universe(args.tf_universe) if args.tf_universe else set()
    if not tf_universe_set:
        print("  ℹ️  --tf-universe not provided or empty; TF universe exclusion from DEG pool disabled.")

    if args.celltypes is None:
        deg_files = sorted(glob.glob(os.path.join(args.deg_dir, "*_DEGs.csv")))
        args.celltypes = [os.path.basename(f).replace("_DEGs.csv", "") for f in deg_files]
    if not args.celltypes:
        raise FileNotFoundError(f"No cell types found. Expected *_DEGs.csv under: {args.deg_dir}")

    # UniProt mapping
    uni = pd.read_csv(args.uniprot_map, sep="\t", dtype=str)
    if not {"Protein", "SYMBOL"}.issubset(uni.columns):
        uni = pd.read_csv(args.uniprot_map, sep="\t", header=None, names=["Protein", "SYMBOL"], dtype=str)

    uni["Protein"] = uni["Protein"].astype(str).str.strip()
    uni["SYMBOL"]  = uni["SYMBOL"].astype(str).str.strip().str.upper()
    uni = uni.dropna(subset=["Protein", "SYMBOL"])
    uni = uni[(uni["Protein"] != "") & (uni["SYMBOL"] != "")]
    uni = uni.drop_duplicates(subset=["Protein", "SYMBOL"])

    if args.uniprot_id and os.path.exists(args.uniprot_id) and os.path.getsize(args.uniprot_id) > 0:
        uni_ids = pd.read_csv(args.uniprot_id, sep="\t", dtype=str)
        if "Protein" not in uni_ids.columns and "Entry" in uni_ids.columns:
            uni_ids = uni_ids.rename(columns={"Entry": "Protein"})
        if "Protein" not in uni_ids.columns:
            raise ValueError(f"--uniprot-id must contain a 'Protein' or 'Entry' column: {args.uniprot_id}")
        uni_ids = uni_ids[["Protein"]].dropna()
        uni_ids["Protein"] = uni_ids["Protein"].astype(str).str.strip()
        uni_ids = uni_ids[uni_ids["Protein"] != ""].drop_duplicates()
        uni_map_df = uni.merge(uni_ids, on="Protein", how="inner").drop_duplicates(subset=["Protein", "SYMBOL"])
        print(f"🔒 UniProt whitelist enabled: {len(uni_ids)} proteins; mapping rows kept: {len(uni_map_df)}")
    else:
        uni_map_df = uni.copy()

    if uni_map_df.empty:
        raise ValueError("UniProt mapping is empty after filtering. Check --uniprot-map / --uniprot-id.")

    prefix   = args.prefix.strip() or None
    save_debug = not args.no_debug_deg_add

    bg_cache: Dict[str, Tuple[List[str], float, int, int, str]] = {}
    bg_stats_rows = []

    for ct in args.celltypes:
        ct_safe = safe_name(ct)
        print(f"\n▶️ {ct_safe}")

        ct_match = match_celltype_label(ct_safe, available_cts)
        if ct_match is None:
            print(f"  ⚠️ Could not match CT '{ct_safe}' to AnnData labels in obs[{ct_col}] -> skip")
            continue

        if ct_match not in bg_cache:
            bg, frac_used, n_genes, n_cells, mat_label = build_background_for_celltype(
                adata=adata,
                celltype_value=ct_match,
                celltype_col=ct_col,
                layer=layer,
                expr_frac_min=float(args.expr_frac_min),
                target_min_genes=int(args.target_min_genes),
                target_max_genes=int(args.target_max_genes),
            )
            bg_cache[ct_match] = (bg, frac_used, n_genes, n_cells, mat_label)

        bg, frac_used, n_genes, n_cells, mat_label = bg_cache[ct_match]
        bg_stats_rows.append({
            "run_tag": run_tag,
            "celltype_requested": ct_safe,
            "celltype_matched": ct_match,
            "celltype_col": ct_col,
            "expr_matrix_used": mat_label,
            "expr_frac_min_floor": float(args.expr_frac_min),
            "frac_used": float(frac_used),
            "n_cells_in_ct": int(n_cells),
            "background_n_genes": int(n_genes),
        })

        if not bg:
            print("  ⚠️ Background empty -> skip CT")
            continue
        print(f"  🧠 Background genes={n_genes} | n_cells={n_cells} | frac_used={frac_used:.3f} | matrix={mat_label}")

        deg_file = find_deg_file(args.deg_dir, ct_safe)
        tf_file  = find_tf_file(args.tf_dir, ct_safe, top_tfs=int(args.top_tfs))
        if deg_file is None:
            print("  ⚠️ Missing DEG file -> skip CT")
            continue
        if tf_file is None:
            print("  ⚠️ Missing TF file -> skip CT")
            continue

        degs_df = normalize_to_symbol_rwrs(safe_read_csv(deg_file), keep_complex=args.keep_complex)
        tf_df   = normalize_to_symbol_rwrs(safe_read_csv(tf_file), keep_complex=args.keep_complex)

        if degs_df.empty:
            print("  ⚠️ DEG table empty after normalization -> skip CT")
            continue
        if tf_df.empty:
            print("  ⚠️ TF table empty after normalization -> skip CT")
            continue

        tf_df = (
            tf_df.sort_values("RWRS", ascending=False)
                .drop_duplicates(subset=["SYMBOL"], keep="first")
                .head(int(args.top_tfs))
                .reset_index(drop=True)
        )
        print(f"  🧠 TF file: {os.path.basename(tf_file)} | TFs loaded/used={len(tf_df)}")

        # receptors CCI source
        recs_full_cci, rec_file_cci, rec_mode_cci = load_receptor_activity_full(
            args.rec_dir, ct_safe, "cci",
            prefix=prefix,
            keep_complex=args.keep_complex
        )
        if not recs_full_cci.empty:
            print(f"  • Receptors CCI: mode={rec_mode_cci} | total_in_table={len(recs_full_cci)} | file={os.path.basename(rec_file_cci) if rec_file_cci else 'NA'}")
            build_seed_for_source(
                ct=ct_safe,
                source_tag="activity_cci",
                recs_full_df=recs_full_cci,
                top_receptors=int(args.top_receptors),
                top_receptor_seeds=int(args.top_receptor_seeds),
                tf_df=tf_df,
                degs_df=degs_df,
                genesets_dict=genesets,
                background_genes=bg,
                uni_map_df=uni_map_df,
                out_dir=args.out_dir,
                pth_dir_run=pth_dir_run,
                run_tag=run_tag,
                alpha=alpha,
                top_n=int(args.top_n),
                lr_receptor_set=lr_receptor_set,
                tf_universe_set=tf_universe_set,
                save_debug_deg_add=save_debug,
            )
        else:
            print("  • Receptors CCI: empty/missing (skip)")

        # receptors DEG source
        recs_full_deg, rec_file_deg, rec_mode_deg = load_receptor_activity_full(
            args.rec_dir, ct_safe, "deg",
            prefix=prefix,
            keep_complex=args.keep_complex
        )
        if not recs_full_deg.empty:
            print(f"  • Receptors DEG: mode={rec_mode_deg} | total_in_table={len(recs_full_deg)} | file={os.path.basename(rec_file_deg) if rec_file_deg else 'NA'}")
            build_seed_for_source(
                ct=ct_safe,
                source_tag="activity_deg",
                recs_full_df=recs_full_deg,
                top_receptors=int(args.top_receptors),
                top_receptor_seeds=int(args.top_receptor_seeds),
                tf_df=tf_df,
                degs_df=degs_df,
                genesets_dict=genesets,
                background_genes=bg,
                uni_map_df=uni_map_df,
                out_dir=args.out_dir,
                pth_dir_run=pth_dir_run,
                run_tag=run_tag,
                alpha=alpha,
                top_n=int(args.top_n),
                lr_receptor_set=lr_receptor_set,
                tf_universe_set=tf_universe_set,
                save_debug_deg_add=save_debug,
            )
        else:
            print("  • Receptors DEG: empty/missing (skip)")

    bg_stats = pd.DataFrame(bg_stats_rows)
    bg_out = os.path.join(args.out_dir, f"background_universe_stats__{run_tag}.csv")
    bg_stats.to_csv(bg_out, index=False)
    print(f"\n📌 Background stats written: {bg_out}")
    print("\n✅ Done.")


if __name__ == "__main__":
    main()