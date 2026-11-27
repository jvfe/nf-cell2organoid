#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Modified for nf-cell2organoid (nf-core style pipeline task); analysis/plotting logic unchanged:
#   - argparse CLI (cli()) sets the existing module-level globals; defaults equal the
#     original hard-coded values: --results-dir (RESULTS), --phuego-root (NEW_PHUEGO_ROOT),
#     --lr-db (LR_DB_PATH), --modes (MODES), --keep-file (KEEP_FILE), --conditions
#     (KNOWN_CONDS), --kde-target (KDE_TARGET), --targets (TARGETS),
#     --out-subdir (OUT_SUBDIR_NAME), --top-ligands (TOP_LIGANDS).
#   - receivers: the ligand ranking runs for every receiver cell type by default (--targets limits
#     it), instead of one cardiomyocyte-like label picked from CM_PRIORITY, so the script works on
#     any tissue; the receiver-independent outputs (the network-filtered edges, the in/out table,
#     the score histogram) are written once per CCI file, named without a receiver.
#   - main() itself is unchanged and still runs under `if __name__ == "__main__":`.
#

"""
cardiac_phuego_validated_cci_analysis.py
=========================================
Pipeline that filters CCI interactions by downstream phuego network support,
then runs the full liver-style ligand prioritisation analysis for each
receiver cell type (all of them unless --targets limits them).

OVERVIEW
--------
For each dataset (condition × mode) found under RESULTS:

  1. LOAD CCI
     Load CCI_highconf_permNorm_q_0.01__rankpct_0.0zz.csv

  2. LOAD PHUEGO NETWORKS (KDE_0.7, NEW networks only)
     Crawl NEW_PHUEGO_ROOT/<cond>/<scope>/<run_folder>/increased/KDE_0.7/
         networks/module_net_nodes_attribute.csv
     Collect all network genes per cell type.

  3. BUILD LIGAND / RECEPTOR GENE SETS (full LIANA DB)
     From LIANA_CellChatDB_CellphoneDB_database.csv identify ligand genes
     and receptor genes present in each cell type's network nodes.

  4. STRICT NETWORK FILTER
     Keep a CCI edge (source→ligand→receptor→target) only if:
       - ligand  gene is in source cell type's network genes, AND
       - receptor gene is in target cell type's network genes
     Save filtered table as the "after_phuego" CCI.

  5. OUTPUT FOLDER
     <RESULTS>/<mode>/sn_Heart_<COND>_CCC_no_spatial/CCI_highconf_permNorm_q_0.01__rankpct_0.00_after_phuego_net/
         allLR/          ← network-filtered, all LR
         secretedLigand/ ← network-filtered + non-intracellular only
                            (uses `is_intracellular` flag from CCC v3.2+
                            output; no separate secreted-ligand DB needed)

  6. LIVER-STYLE ANALYSIS (×2: allLR and secretedLigand)
     Full ligand ranking, all plots, all CSVs — identical to the liver
     pipeline, once per receiver cell type.

KEY SETTINGS  (top of script)
  RESULTS, NEW_PHUEGO_ROOT, LR_DB_PATH,
  TARGETS, TOP_LIGANDS, OUT_SUBDIR_NAME
"""

import os
import glob
import re
import hashlib
import warnings
import traceback

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    from scipy.stats import fisher_exact
except Exception:
    fisher_exact = None

warnings.filterwarnings("ignore", category=FutureWarning)

# ==================== USER SETTINGS ====================
plt.style.use("classic")

BASE    = "/nfs/research/petsalaki/users/iguaracy/scRNA_seq_analysis/R/Cardiac_organoid/project"
RESULTS = os.path.join(BASE, "results", "CCC_results_v3_3_lognorm")
MODES   = ["global", "within_ct"]
KEEP_FILE = "CCI_highconf_permNorm_q_0.01__rankpct_0.0.csv"

# New phuego networks root (KDE_0.7 only)
# RUN_TAG / PHUEGO_NET_DIR / CCC_SUBDIR can be set from the environment (run_paper_pipeline.sh does this)
RUN_TAG = os.environ.get("RUN_TAG", "simple_idTF_275DEG_withStress")
NEW_PHUEGO_ROOT = os.environ.get(
    "PHUEGO_NET_DIR",
    os.path.join(BASE, "results", "scphuego_networks", f"custom_layers_{RUN_TAG}"),
)

# Full LIANA LR database (ligand + receptor columns)
LR_DB_PATH = (
    "/nfs/research/petsalaki/users/iguaracy/scRNA_seq_analysis/R/L_R_databases/"
    "LIANA_CellChatDB_CellphoneDB_database_curated.csv"
)

# Note: the separate secreted-ligand DB (LIANA_..._secreted_ligands_only.csv)
# is no longer used. CCC v3.2+ writes an `is_intracellular` boolean per edge
# that we use directly to split secreted vs intracellular interactions.

# Known cardiac conditions (must match folder names under NEW_PHUEGO_ROOT)
KNOWN_CONDS  = {"DCM", "HCM", "MI_fibrotic", "MI_ischaemic", "NH", "control", "NF"}
# run_config.sh exports CCC_FOLDER_MAP (cond=folder;...): conditions of the data version and their exact folders
_FOLDER_TO_COND = {kv.split("=", 1)[1]: kv.split("=", 1)[0]
                   for kv in os.environ.get("CCC_FOLDER_MAP", "").split(";") if "=" in kv}
KNOWN_CONDS |= set(_FOLDER_TO_COND.values())
SCOPE_TOKENS = {"global", "within_ct"}
KDE_TARGET   = os.environ.get("KDE", "KDE_0.7")   # only this KDE is used (env KDE)
NODE_FILE    = "module_net_nodes_attribute.csv"

# Receivers of the ligand ranking: None ranks ligands for every receiver cell type in the CCI file
TARGETS = None

TOP_LIGANDS       = 20
MAX_SOURCES_STACK = 12
MAX_SENDERS_PLOT  = 90
TITLE_FONTSIZE    = 10
TITLE_PAD         = 6
EPS               = 1e-9

# Output folder name created inside each dataset run directory
OUT_SUBDIR_NAME = os.environ.get("CCC_SUBDIR", f"custom_layers_{RUN_TAG}")

# Multi-subunit ligands / receptors (e.g. TGFBR1_TGFBR2), env COMPLEX_RULE:
#   exact  old behaviour: the whole string must be a network gene, so no multi-subunit pair can pass
#   all    every subunit must be in the network
#   any    at least one subunit must be in the network
# exact keeps the old cell-type substring fallback; all / any match cell types exactly.
COMPLEX_RULE = os.environ.get("COMPLEX_RULE", "exact")
if COMPLEX_RULE not in ("exact", "all", "any"):
    raise ValueError(f"COMPLEX_RULE must be exact, all or any, got {COMPLEX_RULE}")
DRY_RUN = os.environ.get("DRY_RUN", "0") == "1"   # compare the three rules, write one table, change nothing else

# Tags (mirror liver script)
ALL_TAG = "allLR"
SEC_TAG = "secretedLigand"
LOG_TAG = "logScore"
# =======================================================


# ── safe filenames ──────────────────────────────────────────────────────────
_BAD_FS = re.compile(r"[^A-Za-z0-9._-]+")

def safe_slug(s: str, maxlen: int = 120) -> str:
    s2 = _BAD_FS.sub("_", str(s)).strip("_") or "NA"
    if len(s2) > maxlen:
        h = hashlib.md5(s.encode()).hexdigest()[:8]
        s2 = s2[:maxlen - 9] + "_" + h
    return s2

def _base_no_ext(fn: str) -> str:
    return os.path.splitext(fn)[0]


# ── path helpers ────────────────────────────────────────────────────────────
def infer_mode_from_path(path: str) -> str:
    p = path.replace("\\", "/")
    for m in MODES:
        if f"/{m}/" in p:
            return m
    return "unknown"

def dataset_folder_from_path(path: str) -> str:
    parts = path.replace("\\", "/").split("/")
    for anchor in ("CCC_results",):
        if anchor in parts:
            i = parts.index(anchor)
            if i + 2 < len(parts):
                return parts[i + 2]
    return os.path.basename(os.path.dirname(path))

def infer_cond_from_dataset(dataset_folder: str) -> str:
    """
    Extract condition (DCM, HCM, MI_fibrotic, MI_ischaemic, NH, control) from
    the dataset folder name, e.g.:
        'sn_Heart_MI_fibrotic_CCC_no_spatial' -> 'MI_fibrotic'
        'sn_Heart_MI_ischaemic_CCC_no_spatial'  -> 'MI_ischaemic'
        'sn_Heart_NH_CCC_no_spatial'          -> 'NH'

    Sorts candidates by length descending so that 'MI_fibrotic' is
    tested before a shorter token like 'MI' would ever be, preventing
    any partial mis-match.
    """
    name = os.path.basename(dataset_folder.rstrip("/"))
    if name in _FOLDER_TO_COND:          # exact folder from run_config.sh
        return _FOLDER_TO_COND[name]
    for cond in sorted(KNOWN_CONDS, key=len, reverse=True):
        if cond in ("NF",):              # too short for a substring match; only via CCC_FOLDER_MAP or a _NF_ token
            if f"_{cond}_" in f"_{name}_":
                return cond
            continue
        if cond in dataset_folder:
            return cond
    return "unknown"


# ── column harmonization (from liver script v5) ─────────────────────────────
def _pick_col(df, candidates, required=True, label="column"):
    low = {c.lower(): c for c in df.columns}
    for c in candidates:
        if c.lower() in low:
            return low[c.lower()]
    if required:
        raise ValueError(f"Missing {label}. Tried: {candidates}. Got: {list(df.columns)}")
    return None

def harmonize_columns(df: pd.DataFrame) -> pd.DataFrame:
    src = _pick_col(df, ["source","sender","from","source_cell_type","cell_type_source"], True, "source")
    tgt = _pick_col(df, ["target","receiver","to","target_cell_type","cell_type_target"], True, "target")
    lig = _pick_col(df, ["ligand","ligand_gene_symbol","ligand_symbol","ligand_name"], True, "ligand")
    rec = _pick_col(df, ["receptor","receptor_gene_symbol","receptor_symbol","receptor_name"], True, "receptor")
    log_c = _pick_col(df, ["log_score","logscore","log_score_permnorm","log_score_permNorm",
                            "log_score_norm","log_score_normalized"], False, "log_score")
    sc_c  = _pick_col(df, ["score","raw_score","interaction_score","cci_score",
                            "perm_score","mean_score"], False, "score")

    out = df.copy()
    out["source"]   = out[src].astype(str)
    out["target"]   = out[tgt].astype(str)
    out["ligand"]   = out[lig].astype(str)
    out["receptor"] = out[rec].astype(str)
    out["score"]    = pd.to_numeric(out[sc_c], errors="coerce").fillna(0.0) if sc_c else 0.0

    if log_c:
        out["log_score"] = pd.to_numeric(out[log_c], errors="coerce").fillna(0.0)
    elif sc_c:
        warnings.warn("log_score not found — using log1p(score).", UserWarning, stacklevel=2)
        out["log_score"] = np.log1p(out["score"].fillna(0.0))
    else:
        warnings.warn("No score columns — log_score=0.", UserWarning, stacklevel=2)
        out["log_score"] = 0.0

    def opt_num(name, candidates):
        c = _pick_col(out, candidates, required=False, label=name)
        out[name] = pd.to_numeric(out[c], errors="coerce") if c is not None else np.nan

    opt_num("q_perm_norm",     ["q_perm_norm","q_perm","qvalue","q_value","fdr","padj","adj_p"])
    opt_num("score_potential", ["score_potential","potential","pot_score","score_pot"])
    opt_num("mean_lig_expr",   ["mean_lig_expr"])
    opt_num("lig_abundance",   ["lig_abundance"])
    opt_num("mean_rec_expr",   ["mean_rec_expr"])
    opt_num("rec_abundance",   ["rec_abundance"])

    return out


# ── phuego network discovery (KDE_0.7, new only) ────────────────────────────
def _extract_ct_from_run_folder(folder_name: str) -> str:
    """
    'Act_FB_no_ST_seed_nodes_phuego_activity_cci__DCM__global'
    -> 'Act_FB_no_ST'  (everything before _seed_nodes_phuego)
    Falls back to splitting on first '__'.
    """
    if "_seed_nodes_phuego" in folder_name:
        return folder_name.split("_seed_nodes_phuego")[0]
    if "__" in folder_name:
        return folder_name.split("__")[0]
    return folder_name

def _norm_ct(s: str) -> str:
    s = str(s).strip().lower()
    s = s.replace(" ", "_").replace("-", "_")
    s = re.sub(r"_+", "_", s)
    s = re.sub(r"_?no_st_?", "_", s)
    s = re.sub(r"_+", "_", s).strip("_")
    return s

def strip_no_st(ct: str) -> str:
    ct0 = str(ct).strip()
    ct0 = re.sub(r"(?i)_no_st$",  "",  ct0)
    ct0 = re.sub(r"(?i)_no_st_",  "_", ct0)
    ct0 = re.sub(r"(?i)no_st",    "",  ct0)
    ct0 = re.sub(r"_+", "_", ct0).strip("_")
    return ct0

def discover_network_genes(phuego_root: str) -> dict:
    """
    Crawl NEW_PHUEGO_ROOT for KDE_0.7 node files.
    Returns nested dict:
        {cond: {scope: {cell_type_norm: set(gene_names)}}}

    Cell type key is normalised (_norm_ct) for robust matching.
    Raw CT names are stored separately in a flat lookup for logging.
    """
    result = {}   # cond -> scope -> ct_norm -> set of genes
    ct_raw_lookup = {}  # ct_norm -> original string (for logging)

    root = phuego_root.rstrip("/")
    if not os.path.isdir(root):
        warnings.warn(f"[WARN] Phuego root does not exist: {root}", UserWarning)
        return result

    for cond in sorted(os.listdir(root)):
        cond_dir = os.path.join(root, cond)
        if not os.path.isdir(cond_dir) or cond not in KNOWN_CONDS:
            continue

        for scope in sorted(os.listdir(cond_dir)):
            scope_dir = os.path.join(cond_dir, scope)
            if not os.path.isdir(scope_dir):
                continue
            scope_norm = scope.lower().replace("-", "_")
            if scope_norm not in SCOPE_TOKENS:
                continue

            for run_folder in sorted(os.listdir(scope_dir)):
                run_dir = os.path.join(scope_dir, run_folder)
                if not os.path.isdir(run_dir):
                    continue

                node_path = os.path.join(
                    run_dir, "increased", KDE_TARGET, "networks", NODE_FILE
                )
                if not os.path.isfile(node_path):
                    continue

                ct_raw  = _extract_ct_from_run_folder(run_folder)
                ct_clean = strip_no_st(ct_raw)
                ct_norm  = _norm_ct(ct_clean)
                ct_raw_lookup[ct_norm] = ct_clean

                # load gene names
                try:
                    hdr = pd.read_csv(node_path, nrows=0)
                    preferred = ["GeneName","gene","Gene","symbol","Symbol",
                                 "Protein_GeneName","node","Node","name","Name",
                                 "Protein","protein"]
                    col = next((c for c in preferred if c in hdr.columns), hdr.columns[0])
                    df_nodes = pd.read_csv(node_path, usecols=[col])
                    genes = set(
                        df_nodes[col].astype(str).str.strip()
                        .replace("", np.nan).dropna().tolist()
                    )
                    genes = {g for g in genes
                             if g and g.lower() not in ("na","nan","none","")}
                except Exception as e:
                    warnings.warn(f"[WARN] Could not load {node_path}: {e}", UserWarning)
                    genes = set()

                result.setdefault(cond, {}).setdefault(scope_norm, {})
                result[cond][scope_norm].setdefault(ct_norm, set())
                result[cond][scope_norm][ct_norm] |= genes   # union across run folders

    # summary
    n_files = sum(
        1
        for cond in result
        for scope in result[cond]
        for ct in result[cond][scope]
        if result[cond][scope][ct]
    )
    print(f"[phuego] Discovered network genes: {n_files} (cond×scope×CT) entries "
          f"across {len(result)} conditions  (KDE={KDE_TARGET})")
    for cond in sorted(result):
        for scope in sorted(result[cond]):
            cts = sorted(result[cond][scope])
            sizes = [len(result[cond][scope][ct]) for ct in cts]
            print(f"    {cond}/{scope}: {len(cts)} CTs, "
                  f"gene counts [{min(sizes) if sizes else 0}–{max(sizes) if sizes else 0}]")

    return result


# ── LR database loading ──────────────────────────────────────────────────────
def _canon(s: str) -> str:
    return str(s).strip().upper()

def load_lr_db(db_path: str):
    """
    Load the full LIANA/CellChatDB/CellPhoneDB LR database.
    Returns:
        ligand_set  — frozenset of canonical ligand gene symbols
        receptor_set — frozenset of canonical receptor gene symbols
    """
    db = pd.read_csv(db_path)
    low = {c.lower(): c for c in db.columns}
    lig_col = next(
        (low[c] for c in ["ligand","ligand_gene_symbol","ligand_symbol",
                           "ligand_name","ligand_genesymbol"] if c in low), None
    )
    rec_col = next(
        (low[c] for c in ["receptor","receptor_gene_symbol","receptor_symbol",
                           "receptor_name","receptor_genesymbol"] if c in low), None
    )
    if lig_col is None or rec_col is None:
        raise ValueError(f"Cannot find ligand/receptor columns in LR DB. Got: {list(db.columns)}")

    ligand_set   = frozenset(db[lig_col].map(_canon).dropna())
    receptor_set = frozenset(db[rec_col].map(_canon).dropna())
    print(f"[LR DB] {len(ligand_set):,} unique ligands, "
          f"{len(receptor_set):,} unique receptors loaded from {db_path}")
    return ligand_set, receptor_set


# ── network-based CCI filter ─────────────────────────────────────────────────
_SUBUNIT_SEP = re.compile(r"[_+&:]")

def subunits(name: str) -> list:
    return [x for x in _SUBUNIT_SEP.split(_canon(name)) if x]


def in_lr_set(name: str, lr_set: frozenset) -> bool:
    """Whole name in the database, or every subunit in it."""
    c = _canon(name)
    return c in lr_set or all(x in lr_set for x in subunits(name))


def in_network(name: str, genes_upper: set, rule: str) -> bool:
    if rule == "exact":
        return _canon(name) in genes_upper
    parts = subunits(name)
    if not parts:
        return False
    hits = [x in genes_upper for x in parts]
    return all(hits) if rule == "all" else any(hits)


def network_mask(df, scope_map, ligand_set, receptor_set, rule, missing=None):
    """Boolean mask: LR pair known, ligand in the sender network, receptor in the receiver network."""
    upper = {}

    def genes_of(ct):
        key = _norm_ct(ct)
        if key not in upper:
            g = _get_ct_genes(scope_map, key, strict=rule != "exact")
            upper[key] = {x.upper() for x in g}
            if not g and missing is not None:
                missing.add(str(ct))
        return upper[key]

    out = []
    for src, tgt, lig, rec in zip(df["source"], df["target"], df["ligand"], df["receptor"]):
        if rule == "exact":
            known = _canon(lig) in ligand_set and _canon(rec) in receptor_set
        else:
            known = in_lr_set(lig, ligand_set) and in_lr_set(rec, receptor_set)
        out.append(known and in_network(lig, genes_of(src), rule) and in_network(rec, genes_of(tgt), rule))
    return np.array(out, dtype=bool)


def filter_cci_by_networks(
    df: pd.DataFrame,
    cond: str,
    scope: str,
    network_genes: dict,
    ligand_set: frozenset,
    receptor_set: frozenset,
) -> pd.DataFrame:
    """
    Strict filter: keep edge (source, ligand, receptor, target) only if the LR pair is in the database,
    the ligand is in the source CT network and the receptor in the target CT network.
    Multi-subunit names follow COMPLEX_RULE.

    network_genes: {cond: {scope: {ct_norm: set(genes)}}}
    """
    scope_map = network_genes.get(cond, {}).get(scope, {})

    if not scope_map:
        warnings.warn(
            f"[filter] No network genes for cond='{cond}' scope='{scope}'. "
            f"All edges will be dropped.", UserWarning
        )
        return df.iloc[0:0].copy()

    missing = set()
    keep_mask = network_mask(df, scope_map, ligand_set, receptor_set, COMPLEX_RULE, missing)
    n_before = len(df)
    n_after  = int(keep_mask.sum())
    print(f"    [network filter, COMPLEX_RULE={COMPLEX_RULE}] {n_before:,} → {n_after:,} edges retained "
          f"({100*n_after/n_before if n_before else 0:.1f}%)")
    if missing:
        print(f"    [network filter] cell types with no network, their edges are dropped: {sorted(missing)}")
    return df.loc[keep_mask].copy()


def _get_ct_genes(scope_map: dict, ct_norm: str, strict: bool = False) -> set:
    """
    Gene set of a cell type by exact normalised key. strict=False also tries the old substring
    fallback, which can give the wrong network: mast_cell has no network in MI and contains t_cell.
    """
    if ct_norm in scope_map:
        return scope_map[ct_norm]
    if strict:
        return set()
    for key, genes in scope_map.items():
        if ct_norm in key or key in ct_norm:
            return genes
    return set()


def compare_rules(csv_files, network_genes, ligand_set, receptor_set, out_tsv):
    """DRY_RUN: edges kept by each rule, in total and for the pairs of interest. Writes one table only."""
    rows = []
    groups = {"all_edges": lambda d: pd.Series(True, index=d.index),
              "multi_subunit": lambda d: d.receptor.str.contains(_SUBUNIT_SEP) | d.ligand.str.contains(_SUBUNIT_SEP),
              "TGFBR": lambda d: d.receptor.str.contains("TGFBR"),
              "TGFBR1_or_2": lambda d: d.receptor.str.contains("TGFBR1|TGFBR2"),
              "integrin": lambda d: d.receptor.str.contains("ITG"),
              "into_FB": lambda d: d.target == "FB", "into_Act_FB": lambda d: d.target == "Act_FB",
              "into_Ventr_CM": lambda d: d.target == "Ventr_CM"}
    for fp in csv_files:
        if infer_mode_from_path(fp) != "global":
            continue
        cond = infer_cond_from_dataset(dataset_folder_from_path(fp))
        df = harmonize_columns(pd.read_csv(fp))
        scope_map = network_genes.get(cond, {}).get("global", {})
        masks = {r: network_mask(df, scope_map, ligand_set, receptor_set, r) for r in ("exact", "all", "any")}
        for g, fn in groups.items():
            sel = fn(df).values
            rows.append(dict(condition=cond, group=g, raw=int(sel.sum()), raw_score=float(df.score[sel].sum()),
                             **{f"kept_{r}": int((m & sel).sum()) for r, m in masks.items()},
                             **{f"score_{r}": float(df.score[m & sel].sum()) for r, m in masks.items()}))
    t = pd.DataFrame(rows)
    t.to_csv(out_tsv, sep="\t", index=False)
    print(t.round(3).to_string())
    print(f"[dry run] {out_tsv}")
    return t


# ── secreted (= non-intracellular) filter ────────────────────────────────────
# Replaces the old `filter_to_secreted_ligands` that used a separate
# secreted-ligands-only DB. CCC v3.2+ writes an `is_intracellular` boolean
# per edge (= True when annotation_primary_category == 'intracellular_signaling',
# False otherwise), which is the same partition used internally for
# saturation pools (sat_pool == 'secreted' / 'intracellular').
def _to_bool(x) -> bool:
    """Robust True/False conversion regardless of CSV-roundtripped dtype."""
    if isinstance(x, bool):
        return x
    if isinstance(x, (int, float)) and not isinstance(x, bool):
        return bool(x) if not pd.isna(x) else False
    return str(x).strip().lower() in ("true", "1", "yes", "t")


def filter_to_secreted_interactions(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep secreted (non-intracellular) interactions using the `is_intracellular`
    flag from the v3.2+ CCC output. No external secreted-ligand DB needed.
    """
    if df is None or df.empty:
        return df.iloc[0:0].copy() if df is not None else df

    if "is_intracellular" not in df.columns:
        raise ValueError(
            "Column 'is_intracellular' not found in CCI output. "
            "This filter requires ccc_heart v3.2 or later. "
            "Older outputs would need the legacy secreted-DB lookup."
        )

    is_intra = df["is_intracellular"].map(_to_bool).astype(bool)
    mask = ~is_intra
    n_before, n_after = len(df), int(mask.sum())
    print(f"    [secreted filter] {n_before:,} → {n_after:,} "
          f"({100*n_after/n_before if n_before else 0:.1f}% retained, "
          f"using is_intracellular==False)")
    return df.loc[mask].copy()


# ── stats helpers (from liver script v5) ─────────────────────────────────────
def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p  = np.asarray(pvals, dtype=float)
    q  = np.full_like(p, np.nan, dtype=float)
    ok = np.isfinite(p)
    if not np.any(ok):
        return q
    pv    = p[ok]
    m     = pv.size
    order = np.argsort(pv)
    qv    = pv[order] * m / (np.arange(1, m + 1))
    qv    = np.minimum.accumulate(qv[::-1])[::-1]
    qv    = np.clip(qv, 0.0, 1.0)
    out   = np.empty_like(pv)
    out[order] = qv
    q[ok] = out
    return q

def q_weight(df: pd.DataFrame) -> np.ndarray:
    q  = pd.to_numeric(df.get("q_perm_norm", np.nan), errors="coerce").to_numpy(dtype=float)
    w  = np.ones_like(q, dtype=float)
    ok = np.isfinite(q) & (q > 0)
    w[ok] = -np.log10(np.clip(q[ok], 1e-300, 1.0))
    return w

def normalized_entropy(weights: np.ndarray) -> float:
    w = np.asarray(weights, dtype=float)
    w = w[np.isfinite(w) & (w > 0)]
    if w.size <= 1:
        return 0.0
    p = w / w.sum()
    H = -np.sum(p * np.log(p + EPS))
    return float(H / np.log(p.size + EPS))

def ensure_supply_demand(df: pd.DataFrame) -> pd.DataFrame:
    if df is None or df.empty:
        return df
    if "supply_edge" not in df.columns:
        ml = pd.to_numeric(df.get("mean_lig_expr", 0.0), errors="coerce").fillna(0.0)
        al = pd.to_numeric(df.get("lig_abundance",  0.0), errors="coerce").fillna(0.0)
        df = df.copy()
        df["supply_edge"] = ml * al
    if "demand_edge" not in df.columns:
        mr = pd.to_numeric(df.get("mean_rec_expr",  0.0), errors="coerce").fillna(0.0)
        ar = pd.to_numeric(df.get("rec_abundance",  0.0), errors="coerce").fillna(0.0)
        df["demand_edge"] = mr * ar
    return df


# ── IO helpers ───────────────────────────────────────────────────────────────
def write_empty_csv(path: str, cols):
    pd.DataFrame(columns=list(cols)).to_csv(path, index=False)

def placeholder_png(out_png: str, title: str, msg: str):
    fig, ax = plt.subplots(figsize=(8.0, 2.8))
    ax.axis("off")
    ax.text(0.01, 0.72, title, fontsize=11, fontweight="bold", transform=ax.transAxes)
    ax.text(0.01, 0.35, msg,   fontsize=10, transform=ax.transAxes, wrap=True)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)

def _set_title(ax, title: str):
    ax.set_title(title, fontsize=TITLE_FONTSIZE, pad=TITLE_PAD, wrap=True)


# ── ligand→receptor table ────────────────────────────────────────────────────
def write_ligand_receptor_table(edges: pd.DataFrame, out_csv: str) -> None:
    cols = ["ligand","receptor","total_log_score","total_score","total_potential",
            "n_sources","n_edges","q_min","q_median",
            "mean_rec_expr_median","rec_abundance_median",
            "demand_edge_median","demand_edge_sum"]
    if edges is None or edges.empty:
        write_empty_csv(out_csv, cols)
        return

    edges = ensure_supply_demand(edges.copy())
    if "score_potential" not in edges.columns:
        edges["score_potential"] = np.nan

    g = edges.groupby(["ligand","receptor"], observed=True)
    out = g.agg(
        total_log_score      = ("log_score",      "sum"),
        total_score          = ("score",           "sum"),
        total_potential      = ("score_potential", "sum"),
        n_sources            = ("source",          "nunique"),
        n_edges              = ("log_score",       "size"),
        q_min                = ("q_perm_norm",     "min"),
        q_median             = ("q_perm_norm",     "median"),
        mean_rec_expr_median = ("mean_rec_expr",   "median"),
        rec_abundance_median = ("rec_abundance",   "median"),
        demand_edge_median   = ("demand_edge",     "median"),
        demand_edge_sum      = ("demand_edge",     "sum"),
    ).reset_index()

    for c in ["total_log_score","total_score","total_potential",
              "mean_rec_expr_median","rec_abundance_median",
              "demand_edge_median","demand_edge_sum"]:
        out[c] = pd.to_numeric(out[c], errors="coerce").fillna(0.0)
    for c in ["n_sources","n_edges"]:
        out[c] = pd.to_numeric(out[c], errors="coerce").fillna(0).astype(int)

    out = out.sort_values(["total_log_score","ligand","receptor"],
                          ascending=[False, True, True])
    out.to_csv(out_csv, index=False)


# ── plotting functions (from liver script v5) ────────────────────────────────
def plot_logscore_distribution(df_full: pd.DataFrame, out_png: str):
    x = pd.to_numeric(df_full["log_score"], errors="coerce").fillna(0.0).values
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.hist(x, bins=60, color="steelblue", edgecolor="white", linewidth=0.4)
    ax.set_xlabel("log_score", fontsize=11)
    ax.set_ylabel("Count", fontsize=11)
    _set_title(ax, "log_score distribution (network-filtered)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

def compute_celltype_in_out(df_subset: pd.DataFrame) -> pd.DataFrame:
    inbound  = df_subset.groupby("target", observed=True)["log_score"].sum()
    outbound = df_subset.groupby("source", observed=True)["log_score"].sum()
    cts = sorted(set(inbound.index.astype(str)).union(set(outbound.index.astype(str))))
    out = pd.DataFrame({"cell_type": cts})
    out["in_log_score"]  = out["cell_type"].map(inbound).fillna(0.0)
    out["out_log_score"] = out["cell_type"].map(outbound).fillna(0.0)
    return out.sort_values("in_log_score", ascending=False).reset_index(drop=True)

def plot_in_out_dumbbell(inout_df: pd.DataFrame, out_png: str, label: str):
    if inout_df is None or inout_df.empty:
        return placeholder_png(out_png, "Incoming vs Outgoing signal", "Empty.")
    df = inout_df.sort_values("in_log_score", ascending=False).reset_index(drop=True)
    y, x_in, x_out = np.arange(len(df)), df["in_log_score"].values, df["out_log_score"].values
    fig_h = max(4, 0.28 * len(df))
    fig, ax = plt.subplots(figsize=(8.4, fig_h))
    for yi, xo, xi in zip(y, x_out, x_in):
        ax.plot([xo, xi], [yi, yi], color="red", linewidth=1.3, zorder=1)
    ax.scatter(x_in,  y, s=55, marker="o", color="steelblue", edgecolor="black",
               linewidth=0.7, label="Incoming", zorder=3)
    ax.scatter(x_out, y, s=55, marker="s", color="orange",    edgecolor="black",
               linewidth=0.7, label="Outgoing",  zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(df["cell_type"].tolist(), fontsize=10)
    ax.invert_yaxis()
    ax.set_xlabel("Total log_score", fontsize=11)
    ax.set_ylabel("Cell type", fontsize=11)
    _set_title(ax, f"Incoming vs Outgoing signal per cell type [{label}]")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", frameon=False)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

def dotplot_senders(target_label, rank_df, xcol, out_png, xlabel):
    if rank_df is None or rank_df.empty:
        return placeholder_png(out_png, f"Senders → {target_label}", "Empty.")
    df = rank_df.sort_values(xcol, ascending=False).head(MAX_SENDERS_PLOT).reset_index(drop=True)
    y, x = np.arange(len(df)), df[xcol].values
    fig_h = max(4, 0.25 * len(df))
    fig, ax = plt.subplots(figsize=(7.6, fig_h))
    ax.scatter(x, y, s=55, color="steelblue", edgecolor="black", linewidth=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(df["source"].tolist(), fontsize=10)
    ax.set_xlabel(xlabel, fontsize=11)
    ax.set_ylabel("Sender cell type", fontsize=11)
    ax.invert_yaxis()
    _set_title(ax, f"Senders → {target_label}")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    xmin = float(x.min()) if len(x) else 0.0
    xmax = float(x.max()) if len(x) else 1.0
    span = max(xmax - xmin, 1e-6)
    ax.set_xlim(xmin - 0.12 * span, xmax + 0.12 * span)
    for xi, yi in zip(x, y):
        ax.text(xi + 0.015 * span, yi, f"{xi:.2f}", va="center", ha="left", fontsize=9)
    plt.subplots_adjust(left=0.34, right=0.98, top=0.90, bottom=0.12)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

def lollipop(out_png, target, df, xcol, xlabel, title_prefix, color="steelblue"):
    if df is None or df.empty:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "Empty.")
    df2 = df.sort_values(xcol, ascending=False).head(TOP_LIGANDS).iloc[::-1].copy()
    if df2.empty:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "No rows.")
    names = df2["ligand"].astype(str).tolist()
    xvals = df2[xcol].values
    y     = np.arange(len(df2))
    fig_h = max(4, 0.35 * len(df2))
    fig, ax = plt.subplots(figsize=(8.4, fig_h))
    ax.hlines(y, xmin=0, xmax=xvals, colors=color, linewidth=2.0, zorder=1)
    ax.plot(xvals, y, "o", color=color, markeredgecolor="black", linewidth=0.7, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=9)
    ax.set_xlabel(xlabel, fontsize=11)
    _set_title(ax, f"{title_prefix} → {target}")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    xmax = float(np.max(xvals)) if len(xvals) else 1.0
    span = max(xmax, 1e-6)
    ax.set_xlim(0, xmax + 0.12 * span)
    for xv, yi in zip(xvals, y):
        ax.text(xv + 0.02 * span, yi, f"{xv:.3f}", va="center", ha="left", fontsize=9)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

def heatmap_sender_by_ligand(out_png, target, sub_tgt, ligands=None,
                              title_prefix="Sender × ligand"):
    if sub_tgt is None or sub_tgt.empty:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "No edges.")
    pivot = (sub_tgt.pivot_table(index="source", columns="ligand", values="log_score",
                                  aggfunc="sum", fill_value=0.0, observed=True).sort_index())
    if pivot.empty:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "Pivot empty.")
    if ligands is None:
        lig_keep = list(pivot.sum(axis=0).sort_values(ascending=False)
                             .index[:min(TOP_LIGANDS, pivot.shape[1])])
    else:
        lig_keep = [l for l in ligands if l in pivot.columns]
        if not lig_keep:
            return placeholder_png(out_png, f"{title_prefix} → {target}", "Ligands not in pivot.")
    M, sources = pivot[lig_keep].to_numpy(), pivot.index.tolist()
    h = max(4, 0.35 * len(sources))
    w = max(6, 0.35 * len(lig_keep))
    fig, ax = plt.subplots(figsize=(w, h))
    im = ax.imshow(M, aspect="auto", interpolation="nearest", cmap="Blues", vmin=0)
    ax.set_xticks(np.arange(len(lig_keep)))
    ax.set_xticklabels(lig_keep, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(sources)))
    ax.set_yticklabels(sources, fontsize=9)
    _set_title(ax, f"{title_prefix} → {target}")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.ax.set_ylabel("total_log_score", rotation=90, va="center", fontsize=10)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

def stacked_sender_fraction(out_png, target, ligands_df, sub_tgt, title_prefix):
    if ligands_df is None or ligands_df.empty:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "Empty ligands.")
    if sub_tgt is None or sub_tgt.empty:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "No edges.")
    lig_order = (ligands_df.sort_values("paracrine_log_sum", ascending=False)["ligand"]
                           .drop_duplicates().head(TOP_LIGANDS).tolist())
    if not lig_order:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "No ligands.")
    edges = sub_tgt[sub_tgt["ligand"].isin(lig_order)].copy()
    if edges.empty:
        return placeholder_png(out_png, f"{title_prefix} → {target}", "No edges.")
    g     = edges.groupby(["ligand","source"], observed=True)["log_score"].sum().reset_index()
    pivot = g.pivot(index="ligand", columns="source", values="log_score").fillna(0.0).reindex(lig_order)
    cols  = [c for c in pivot.columns if c != str(target)]
    if str(target) in pivot.columns:
        cols = cols + [str(target)]
    col_totals = pivot[cols].sum(axis=0).sort_values(ascending=False)
    top_src    = col_totals.index[:min(MAX_SOURCES_STACK, len(col_totals))].tolist()
    other      = [s for s in cols if s not in top_src]
    pivot2     = pivot[top_src].copy()
    if other:
        pivot2["Other"] = pivot[other].sum(axis=1)
    frac = pivot2.div(pivot2.sum(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    x    = np.arange(len(frac))
    fig, ax = plt.subplots(figsize=(max(9, 0.75 * len(frac)), 5.8))
    bottom = np.zeros(len(frac))
    for src in frac.columns:
        vals  = frac[src].values
        hatch = "///" if src == str(target) else None
        ax.bar(x, vals, bottom=bottom, label=src, hatch=hatch)
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels(frac.index.tolist(), rotation=45, ha="right", fontsize=8.5)
    ax.set_ylabel("Fraction of total log_score to target", fontsize=11)
    ax.set_ylim(0, 1.05)
    _set_title(ax, f"{title_prefix} → {target}")
    ax.legend(title="Sender cell type", bbox_to_anchor=(1.02, 1.0), loc="upper left",
              borderaxespad=0.0, fontsize=8.5, title_fontsize=9)
    plt.tight_layout(rect=[0.05, 0.05, 0.80, 0.95])
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


# ── ligand ranking (from liver script v5) ────────────────────────────────────
RANK_COLS = [
    "ligand","total_log_score","total_score","n_sources_total","n_receptors",
    "pref_to_tgt","paracrine_sender_entropy",
    "paracrine_log_sum","paracrine_score_sum","paracrine_log_qw",
    "paracrine_n_edges","paracrine_n_sources","paracrine_q_min","paracrine_q_median",
    "autocrine_log_sum","autocrine_score_sum","autocrine_log_qw",
    "autocrine_n_edges","autocrine_n_sources","autocrine_q_min","autocrine_q_median",
    "autocrine_fraction","log2_auto_over_para",
    "paracrine_supply_total","autocrine_supply",
    "fisher_autocrine_OR","fisher_autocrine_p","fisher_autocrine_q",
]

def compute_ligand_rank(sub_: pd.DataFrame, df_edges: pd.DataFrame,
                        target: str) -> pd.DataFrame:
    auto_edges = sub_[sub_["source"] == target].copy()
    para_edges = sub_[sub_["source"] != target].copy()

    # specificity
    lig_tgt = (df_edges.groupby(["ligand","target"], observed=True)["log_score"]
                       .sum().reset_index(name="lig_to_tgt"))
    lig_tgt["lig_total"] = lig_tgt.groupby("ligand")["lig_to_tgt"].transform("sum")
    pref_df = (lig_tgt.loc[lig_tgt["target"] == target, ["ligand","lig_to_tgt","lig_total"]]
                      .copy()
                      .assign(pref_to_tgt=lambda d:
                          (d["lig_to_tgt"] / d["lig_total"].replace(0, np.nan)).fillna(0.0))
                      [["ligand","pref_to_tgt"]])

    # paracrine sender entropy
    if not para_edges.empty:
        tmp = para_edges.groupby(["ligand","source"], observed=True)["log_score"].sum().reset_index()
        ent = tmp.groupby("ligand", observed=True)["log_score"].apply(
            lambda w: normalized_entropy(w.to_numpy()))
    else:
        ent = pd.Series(dtype=float)

    lig_rank = (sub_.groupby("ligand", observed=True)
                    .agg(total_log_score = ("log_score", "sum"),
                         total_score     = ("score",     "sum"),
                         n_sources_total = ("source",    "nunique"),
                         n_receptors     = ("receptor",  "nunique"))
                    .reset_index())
    for c in ["total_log_score","total_score"]:
        lig_rank[c] = pd.to_numeric(lig_rank[c], errors="coerce").fillna(0.0)

    lig_rank = lig_rank.merge(pref_df, on="ligand", how="left")
    lig_rank["pref_to_tgt"]              = lig_rank["pref_to_tgt"].fillna(0.0)
    lig_rank["paracrine_sender_entropy"] = lig_rank["ligand"].map(ent).fillna(0.0)

    def split_summaries(edges: pd.DataFrame, prefix: str) -> pd.DataFrame:
        if edges.empty:
            return pd.DataFrame({
                "ligand":              lig_rank["ligand"].values,
                f"{prefix}_log_sum":   0.0,
                f"{prefix}_score_sum": 0.0,
                f"{prefix}_log_qw":    0.0,
                f"{prefix}_n_edges":   0,
                f"{prefix}_n_sources": 0,
                f"{prefix}_q_min":     np.nan,
                f"{prefix}_q_median":  np.nan,
            })
        w  = q_weight(edges)
        e2 = edges.copy()
        e2["_log_qw"] = e2["log_score"].to_numpy(dtype=float) * w
        g = e2.groupby("ligand", observed=True).agg(
            log_sum   = ("log_score",  "sum"),
            score_sum = ("score",      "sum"),
            log_qw    = ("_log_qw",    "sum"),
            n_edges   = ("log_score",  "size"),
            n_sources = ("source",     "nunique"),
            q_min     = ("q_perm_norm","min"),
            q_median  = ("q_perm_norm","median"),
        ).reset_index()
        g.rename(columns={
            "log_sum":   f"{prefix}_log_sum",
            "score_sum": f"{prefix}_score_sum",
            "log_qw":    f"{prefix}_log_qw",
            "n_edges":   f"{prefix}_n_edges",
            "n_sources": f"{prefix}_n_sources",
            "q_min":     f"{prefix}_q_min",
            "q_median":  f"{prefix}_q_median",
        }, inplace=True)
        return g

    lig_rank = lig_rank.merge(split_summaries(para_edges, "paracrine"), on="ligand", how="left")
    lig_rank = lig_rank.merge(split_summaries(auto_edges, "autocrine"), on="ligand", how="left")

    for c in ["paracrine_n_edges","autocrine_n_edges",
              "paracrine_n_sources","autocrine_n_sources"]:
        lig_rank[c] = pd.to_numeric(lig_rank.get(c, 0), errors="coerce").fillna(0).astype(int)
    for c in ["paracrine_log_sum","autocrine_log_sum",
              "paracrine_score_sum","autocrine_score_sum",
              "paracrine_log_qw","autocrine_log_qw"]:
        lig_rank[c] = pd.to_numeric(lig_rank.get(c, 0.0), errors="coerce").fillna(0.0)

    denom = lig_rank["paracrine_log_sum"] + lig_rank["autocrine_log_sum"]
    lig_rank["autocrine_fraction"]  = np.where(denom > 0,
        lig_rank["autocrine_log_sum"] / denom, 0.0)
    lig_rank["log2_auto_over_para"] = np.log2(
        (lig_rank["autocrine_log_sum"] + EPS) / (lig_rank["paracrine_log_sum"] + EPS))

    def supply_total(edges: pd.DataFrame) -> pd.Series:
        if edges.empty:
            return pd.Series(dtype=float)
        edges = ensure_supply_demand(edges)
        tmp = edges.groupby(["ligand","source"], observed=True)["supply_edge"].first()
        return tmp.groupby("ligand", observed=True).sum()

    lig_rank["paracrine_supply_total"] = lig_rank["ligand"].map(supply_total(para_edges)).fillna(0.0)
    lig_rank["autocrine_supply"]       = lig_rank["ligand"].map(supply_total(auto_edges)).fillna(0.0)

    if fisher_exact is not None:
        A_all = int(lig_rank["autocrine_n_edges"].sum())
        P_all = int(lig_rank["paracrine_n_edges"].sum())
        pvals, ors = [], []
        for _, r in lig_rank.iterrows():
            a = int(r["autocrine_n_edges"])
            b = int(r["paracrine_n_edges"])
            c = A_all - a
            d = P_all - b
            if (a + b) == 0 or (c + d) == 0:
                pvals.append(np.nan); ors.append(np.nan); continue
            OR, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
            pvals.append(float(p)); ors.append(float(OR))
        lig_rank["fisher_autocrine_OR"] = ors
        lig_rank["fisher_autocrine_p"]  = pvals
        lig_rank["fisher_autocrine_q"]  = bh_fdr(np.asarray(pvals, dtype=float))
    else:
        lig_rank["fisher_autocrine_OR"] = np.nan
        lig_rank["fisher_autocrine_p"]  = np.nan
        lig_rank["fisher_autocrine_q"]  = np.nan

    return lig_rank

def pick_rank_col(lig_rank: pd.DataFrame, prefix: str) -> str:
    qw_col  = f"{prefix}_log_qw"
    log_col = f"{prefix}_log_sum"
    if qw_col in lig_rank.columns and np.any(np.isfinite(lig_rank[qw_col]) & (lig_rank[qw_col] > 0)):
        return qw_col
    return log_col


# ── liver-style full analysis (runs on any filtered edge table) ──────────────
def run_liver_analysis(
    df_edges: pd.DataFrame,
    tag: str,
    label: str,
    target: str,
    out_dir: str,
    slug_prefix: str,
    shared_prefix: str = None,
    write_shared: bool = True,
):
    """
    Full liver-script v5 analysis for a given edge table and tag (allLR / secretedLigand).
    out_dir: base output directory — a subfolder named <tag> is created inside it.
    """
    tag_dir = os.path.join(out_dir, tag)
    os.makedirs(tag_dir, exist_ok=True)

    tgt_slug = safe_slug(target)

    def pp(*parts):
        return os.path.join(tag_dir, "__".join(str(p) for p in parts))

    # file paths
    # receiver-independent outputs: named without the receiver and written for the first one only
    shared_prefix  = shared_prefix or slug_prefix
    edges_csv_     = pp(shared_prefix, "edges.csv")
    inout_csv_     = pp(shared_prefix, "celltype_in_vs_out.csv")
    inout_png_     = pp(shared_prefix, "celltype_in_vs_out.png")
    csv_snd_       = pp(slug_prefix, f"{tgt_slug}_senders_log_sums.csv")
    png_snd_       = pp(slug_prefix, f"{tgt_slug}_senders_total_log_scores.png")
    hm_png_        = pp(slug_prefix, f"{tgt_slug}_sender_by_ligand_heatmap.png")
    lr_rank_csv_   = pp(slug_prefix, f"{tgt_slug}_ligand_rank.csv")
    para_csv_      = pp(slug_prefix, f"{tgt_slug}_paracrine_ligand_rank.csv")
    auto_csv_      = pp(slug_prefix, f"{tgt_slug}_autocrine_ligand_rank.csv")
    para_lr_csv_   = pp(slug_prefix, f"{tgt_slug}_PARACRINE_ligand_to_receptors.csv")
    auto_lr_csv_   = pp(slug_prefix, f"{tgt_slug}_AUTOCRINE_ligand_to_receptors.csv")
    lr_csv_        = pp(slug_prefix, f"{tgt_slug}_LRpair_rank.csv")
    para_lol_png_  = pp(slug_prefix, f"{tgt_slug}_paracrine_ligands.png")
    para_frac_png_ = pp(slug_prefix, f"{tgt_slug}_paracrine_sender_fraction.png")
    auto_png_      = pp(slug_prefix, f"{tgt_slug}_autocrine_ligands.png")

    empty_csvs = [
        (lr_rank_csv_, RANK_COLS),
        (para_csv_,    RANK_COLS),
        (auto_csv_,    RANK_COLS),
        (para_lr_csv_, ["ligand","receptor"]),
        (auto_lr_csv_, ["ligand","receptor"]),
        (lr_csv_,      ["ligand","receptor","total_log_score","total_score","n_sources","n_edges"]),
    ]
    all_pngs = [png_snd_, hm_png_, para_lol_png_, para_frac_png_, auto_png_]

    if df_edges is None or df_edges.empty:
        if write_shared:
            write_empty_csv(edges_csv_, [])
            write_empty_csv(inout_csv_, ["cell_type","in_log_score","out_log_score"])
            placeholder_png(inout_png_, label, f"{label} — no edges.")
        for path, cols in empty_csvs:
            write_empty_csv(path, cols)
        for fn in all_pngs:
            placeholder_png(fn, f"→ {target}", f"{label} — no edges.")
        return

    if write_shared:
        df_edges.to_csv(edges_csv_, index=False)
        # in/out dumbbell
        inout_ = compute_celltype_in_out(df_edges)
        inout_.to_csv(inout_csv_, index=False)
        plot_in_out_dumbbell(inout_, inout_png_, label)

    # senders to target
    sub_ = df_edges[df_edges["target"] == target].copy()
    if sub_.empty:
        write_empty_csv(csv_snd_, ["source","total_log_score"])
        for path, cols in empty_csvs:
            write_empty_csv(path, cols)
        for fn in [png_snd_, hm_png_, para_lol_png_, para_frac_png_, auto_png_]:
            placeholder_png(fn, f"→ {target}", f"No {label} edges to target.")
        return

    sr_ = (sub_.groupby("source", observed=True)
               .agg(total_log_score=("log_score","sum"))
               .reset_index())
    sr_["total_log_score"] = pd.to_numeric(sr_["total_log_score"], errors="coerce").fillna(0.0)
    sr_.sort_values("total_log_score", ascending=False).to_csv(csv_snd_, index=False)
    dotplot_senders(target, sr_, "total_log_score", png_snd_, "Total log_score")

    # ligand ranking
    lig_rank_ = compute_ligand_rank(sub_, df_edges, target)
    lig_rank_.sort_values("paracrine_log_sum", ascending=False).to_csv(lr_rank_csv_, index=False)
    print(f"    [{label}] {len(lig_rank_)} ligands ranked → {os.path.basename(lr_rank_csv_)}")

    para_xcol   = pick_rank_col(lig_rank_, "paracrine")
    auto_xcol   = pick_rank_col(lig_rank_, "autocrine")
    para_xlabel = ("Paracrine Σ log_score × −log10(q)"
                   if para_xcol.endswith("_log_qw") else "Paracrine Σ log_score")
    auto_xlabel = ("Autocrine Σ log_score × −log10(q)"
                   if auto_xcol.endswith("_log_qw") else "Autocrine Σ log_score")

    # paracrine
    para_top_ = lig_rank_[lig_rank_["paracrine_log_sum"] > 0].copy()
    para_top_.sort_values(para_xcol, ascending=False).to_csv(para_csv_, index=False)
    lollipop(para_lol_png_, target, para_top_, para_xcol,
             para_xlabel, "Paracrine-dominant ligands", color="steelblue")
    stacked_sender_fraction(para_frac_png_, target, para_top_, sub_, "Paracrine ligands")

    # autocrine
    auto_top_ = lig_rank_[lig_rank_["autocrine_log_sum"] > 0].copy()
    auto_top_.sort_values(auto_xcol, ascending=False).to_csv(auto_csv_, index=False)
    lollipop(auto_png_, target, auto_top_, auto_xcol,
             auto_xlabel, "Autocrine-dominant ligands", color="mediumseagreen")

    # heatmaps
    para_ligs_ = (para_top_.sort_values(para_xcol, ascending=False)["ligand"]
                            .drop_duplicates().head(TOP_LIGANDS).astype(str).tolist())
    auto_ligs_ = (auto_top_.sort_values(auto_xcol, ascending=False)["ligand"]
                            .drop_duplicates().head(TOP_LIGANDS).astype(str).tolist())

    heatmap_sender_by_ligand(hm_png_, target, sub_,
                              ligands=para_ligs_ if para_ligs_ else None,
                              title_prefix="Sender × ligand (paracrine-ranked)")

    if auto_ligs_:
        hm_auto_png_ = pp(slug_prefix, f"{tgt_slug}_sender_by_ligand_heatmap_autocrine.png")
        heatmap_sender_by_ligand(hm_auto_png_, target, sub_,
                                  ligands=auto_ligs_,
                                  title_prefix="Sender × ligand (autocrine-ranked)")

    # LR tables
    auto_edges_ = sub_[sub_["source"] == target].copy()
    para_edges_ = sub_[sub_["source"] != target].copy()
    write_ligand_receptor_table(para_edges_, para_lr_csv_)
    write_ligand_receptor_table(auto_edges_, auto_lr_csv_)

    # LR pair rank
    lr_rank_ = (sub_.groupby(["ligand","receptor"], observed=True)
                    .agg(total_log_score=("log_score","sum"),
                         total_score    =("score",    "sum"),
                         n_sources      =("source",   "nunique"),
                         n_edges        =("log_score","size"))
                    .reset_index()
                    .sort_values("total_log_score", ascending=False))
    for c in ["total_log_score","total_score"]:
        lr_rank_[c] = pd.to_numeric(lr_rank_[c], errors="coerce").fillna(0.0)
    lr_rank_.to_csv(lr_csv_, index=False)

    print(f"    [{label}] Done → {tag_dir}")


# ── per-file processing ───────────────────────────────────────────────────────
def process_csv_file(
    csv_path: str,
    network_genes: dict,
    ligand_set: frozenset,
    receptor_set: frozenset,
    manifest_rows: list,
):
    run_dir        = os.path.dirname(csv_path)
    csv_basename   = os.path.basename(csv_path)
    mode           = infer_mode_from_path(csv_path)
    dataset_folder = dataset_folder_from_path(csv_path)
    cond           = infer_cond_from_dataset(dataset_folder)
    base_slug      = safe_slug(_base_no_ext(csv_basename), 50)

    row = dict(csv_path=csv_path, mode=mode, dataset_folder=dataset_folder,
               cond=cond, n_raw=0, n_net_filtered=0, n_secreted=0,
               target="", error="")

    # Output root for this file
    out_root = os.path.join(run_dir, OUT_SUBDIR_NAME)
    os.makedirs(out_root, exist_ok=True)

    try:
        print(f"\n{'─'*60}")
        print(f"Processing: {csv_path}")
        print(f"  cond={cond}  mode={mode}  dataset={dataset_folder}")

        df_raw  = pd.read_csv(csv_path)
        df_full = harmonize_columns(df_raw)
        # carry through the is_intracellular flag if present (used by the
        # secreted filter below)
        if "is_intracellular" in df_raw.columns and "is_intracellular" not in df_full.columns:
            df_full["is_intracellular"] = df_raw["is_intracellular"].values
        row["n_raw"] = len(df_full)
        if df_full.empty:
            print("    Empty file — skipping.")
            return

        # receivers of the ligand ranking: every receiver cell type, or those given
        targets = list(TARGETS) if TARGETS else sorted(map(str, df_full["target"].unique()))
        row["target"] = ";".join(targets)
        print(f"  Receivers: {len(targets)} ({', '.join(targets)})  |  Raw rows: {len(df_full):,}")

        # slug prefix for the receiver-independent filenames; each receiver adds its own
        slug_pref = f"{mode}_{base_slug}"

        # ── Step 1: QC histogram on raw CCI ──────────────────────────────
        dist_png = os.path.join(out_root, f"{slug_pref}_logscore_distribution_raw.png")
        plot_logscore_distribution(df_full, dist_png)

        # ── Step 2: Network filter ────────────────────────────────────────
        if cond == "unknown":
            warnings.warn(
                f"[WARN] Could not infer condition from dataset folder '{dataset_folder}'. "
                f"Network filter will drop all edges.", UserWarning
            )
        df_net = filter_cci_by_networks(
            df_full, cond, mode, network_genes, ligand_set, receptor_set
        )
        row["n_net_filtered"] = len(df_net)

        if df_net.empty:
            print("    Network filter removed all edges — writing empty outputs.")

        # save filtered CCI (before secreted split)
        net_cci_csv = os.path.join(out_root, f"{slug_pref}_CCI_after_phuego_net.csv")
        df_net.to_csv(net_cci_csv, index=False)
        print(f"    Saved network-filtered CCI → {os.path.basename(net_cci_csv)}")

        # Now uses the `is_intracellular` flag from CCC v3.2+ instead of
        # cross-referencing a separate secreted-ligand DB.
        df_sec = filter_to_secreted_interactions(df_net)
        row["n_secreted"] = len(df_sec)

        for k, target in enumerate(targets):
            tgt_pref = f"{safe_slug(target)}_{slug_pref}"
            # ── Step 3: allLR analysis (network-filtered) ─────────────────
            run_liver_analysis(
                df_edges     = df_net,
                tag          = ALL_TAG,
                label        = "allLR (network-filtered)",
                target       = target,
                out_dir      = out_root,
                slug_prefix  = tgt_pref,
                shared_prefix= slug_pref,
                write_shared = k == 0,
            )
            # ── Step 4: secretedLigand analysis ──────────────────────────
            run_liver_analysis(
                df_edges     = df_sec,
                tag          = SEC_TAG,
                label        = "secretedLigand (network + non-intracellular)",
                target       = target,
                out_dir      = out_root,
                slug_prefix  = tgt_pref,
                shared_prefix= slug_pref,
                write_shared = k == 0,
            )

        manifest_rows.append(row)

    except Exception as e:
        row["error"] = f"{type(e).__name__}: {e}"
        manifest_rows.append(row)
        try:
            with open(os.path.join(out_root, "ERROR.txt"), "a") as fh:
                fh.write(f"\n---\nCSV: {csv_path}\n{row['error']}\n")
        except Exception:
            pass
        traceback.print_exc()


# ── main ─────────────────────────────────────────────────────────────────────
def main():
    # ── 1. Load phuego network genes ──────────────────────────────────────
    print(f"\n{'='*60}")
    print("Step 1: Discovering phuego network genes (KDE_0.7, NEW)...")
    network_genes = discover_network_genes(NEW_PHUEGO_ROOT)

    # ── 2. Load LR database ───────────────────────────────────────────────
    print(f"\n{'='*60}")
    print("Step 2: Loading LR database...")
    ligand_set, receptor_set = load_lr_db(LR_DB_PATH)
    # The secreted-ligand DB is no longer loaded — secreted vs intracellular
    # split now uses the `is_intracellular` flag from CCC v3.2+ output.

    # ── 3. Discover CCI files ─────────────────────────────────────────────
    print(f"\n{'='*60}")
    print("Step 3: Discovering CCI files...")
    if not os.path.isdir(RESULTS):
        raise FileNotFoundError(f"RESULTS folder not found: {RESULTS}")

    candidates = []
    for mode in MODES:
        # Primary: sn_Heart_<COND>_CCC_no_spatial/<KEEP_FILE>
        candidates.extend(
            glob.glob(os.path.join(RESULTS, mode, "*_CCC_no_spatial", KEEP_FILE))
        )
        # Secondary: one sub-folder deeper
        candidates.extend(
            glob.glob(os.path.join(RESULTS, mode, "*_CCC_no_spatial", "*", KEEP_FILE))
        )
        # Fallback: fully recursive (catches any other layout)
        candidates.extend(
            glob.glob(os.path.join(RESULTS, mode, "**", KEEP_FILE), recursive=True)
        )

    # deduplicate by realpath
    seen, csv_files = set(), []
    for p in candidates:
        rp = os.path.realpath(p)
        if rp not in seen and os.path.isfile(p):
            seen.add(rp)
            csv_files.append(p)
    csv_files = sorted(csv_files)

    # DCM/HCM: use only the rebuilt full-gene CCC when it exists (skip the superseded 14k-gene folders)
    def _has_fullgenes_sibling(p):
        d = os.path.dirname(p)
        if "_fullgenes_" in os.path.basename(d):
            return False
        sib = os.path.join(os.path.dirname(d), os.path.basename(d).replace("_lognorm_CCC", "_lognorm_fullgenes_CCC"))
        return sib != d and os.path.isdir(sib)
    skipped = [p for p in csv_files if _has_fullgenes_sibling(p)]
    csv_files = [p for p in csv_files if p not in skipped]
    for p in skipped:
        print(f"  [skip] superseded by _fullgenes_ folder: {p}")

    # run_config.sh exports CCC_FOLDER_MAP: process exactly one CCC folder per condition
    _ccc_map = os.environ.get("CCC_FOLDER_MAP", "")
    if _ccc_map:
        wanted = {kv.split("=", 1)[1] for kv in _ccc_map.split(";") if "=" in kv}
        keep = [p for p in csv_files if os.path.basename(os.path.dirname(p)) in wanted]
        for p in sorted(set(csv_files) - set(keep)):
            print(f"  [skip] not in CCC_FOLDER_MAP: {p}")
        csv_files = keep
        found = {os.path.basename(os.path.dirname(p)) for p in csv_files}
        for w in sorted(wanted - found):
            print(f"  [warn] CCC_FOLDER_MAP folder has no {KEEP_FILE}: {w}")

    if not csv_files:
        raise FileNotFoundError(
            f"No '{KEEP_FILE}' found under {RESULTS}/{{global,within_ct}}/**"
        )

    print(f"\nFound {len(csv_files)} CCI file(s):")
    for p in csv_files:
        print(f"  - {p}")

    if DRY_RUN:
        compare_rules(csv_files, network_genes, ligand_set, receptor_set,
                      os.path.join(RESULTS, f"complex_rule_comparison__{RUN_TAG}.tsv"))
        return

    # ── 4. Process each file ──────────────────────────────────────────────
    print(f"\n{'='*60}")
    print("Step 4: Processing CCI files...")
    manifest_rows = []
    for fp in csv_files:
        process_csv_file(
            csv_path      = fp,
            network_genes = network_genes,
            ligand_set    = ligand_set,
            receptor_set  = receptor_set,
            manifest_rows = manifest_rows,
        )

    # ── 5. Write manifest ─────────────────────────────────────────────────
    manifest_csv = os.path.join(RESULTS, f"cardiac_phuego_validated_cci__manifest__{OUT_SUBDIR_NAME}.csv")
    mdf = pd.DataFrame(manifest_rows)
    mdf.to_csv(manifest_csv, index=False)

    print(f"\n{'='*60}")
    print(f"Manifest: {manifest_csv}")
    print(f"Processed: {len(manifest_rows)} file(s)")
    bad = mdf[mdf["error"] != ""]
    if not bad.empty:
        print(f"\nWARNING: {len(bad)} file(s) had errors:")
        for _, r in bad.iterrows():
            print(f"  {r['csv_path']}\n    -> {r['error']}")

    print(f"\nSummary of retained edges:")
    for _, r in mdf[mdf["error"] == ""].iterrows():
        pct_net = (100 * r["n_net_filtered"] / r["n_raw"]) if r["n_raw"] > 0 else 0
        pct_sec = (100 * r["n_secreted"]     / r["n_raw"]) if r["n_raw"] > 0 else 0
        print(f"  {r['dataset_folder']} | {r['mode']}")
        print(f"    raw={r['n_raw']:,}  "
              f"after_network={r['n_net_filtered']:,} ({pct_net:.1f}%)  "
              f"after_secreted={r['n_secreted']:,} ({pct_sec:.1f}%)")
    print("="*60)


# ── command line (nf-cell2organoid) ───────────────────────────────────────────────
def _build_parser():
    import argparse
    p = argparse.ArgumentParser(
        description="Filter CCI edges by phuEGO network support and rank ligands per receiver cell type "
                    "(cell2organoid script 06). Defaults are the original hard-coded settings.")
    p.add_argument("--results-dir", default=RESULTS,
                   help="Root holding <mode>/<dataset>_CCC_no_spatial/<keep-file>; outputs are written "
                        "next to each CCI file, the manifest in this folder")
    p.add_argument("--phuego-root", default=NEW_PHUEGO_ROOT,
                   help="phuEGO results laid out as <condition>/<scope>/<run>/increased/<kde>/networks/")
    p.add_argument("--lr-db", default=LR_DB_PATH, help="Ligand-receptor table (ligand and receptor columns)")
    p.add_argument("--modes", nargs="+", default=list(MODES), help="Abundance modes to look for")
    p.add_argument("--keep-file", default=KEEP_FILE, help="Name of the high-confidence CCI file")
    p.add_argument("--conditions", nargs="+", default=sorted(KNOWN_CONDS),
                   help="Condition names; must match the phuEGO folder names and occur in the dataset folder name")
    p.add_argument("--kde-target", default=KDE_TARGET, help="phuEGO KDE folder to read")
    p.add_argument("--targets", nargs="+", default=TARGETS,
                   help="Receiver cell types of the ligand ranking (default: every receiver in the CCI file)")
    p.add_argument("--out-subdir", default=OUT_SUBDIR_NAME, help="Output folder created next to each CCI file")
    p.add_argument("--top-ligands", type=int, default=TOP_LIGANDS, help="Ligands kept in the rankings and plots")
    return p


def _configure_from_args(args) -> None:
    global RESULTS, NEW_PHUEGO_ROOT, LR_DB_PATH, MODES, KEEP_FILE, KNOWN_CONDS
    global KDE_TARGET, TARGETS, OUT_SUBDIR_NAME, TOP_LIGANDS
    RESULTS         = args.results_dir
    NEW_PHUEGO_ROOT = args.phuego_root
    LR_DB_PATH      = args.lr_db
    MODES           = list(args.modes)
    KEEP_FILE       = args.keep_file
    KNOWN_CONDS     = set(args.conditions)
    KDE_TARGET      = args.kde_target
    TARGETS         = list(args.targets) if args.targets else None
    OUT_SUBDIR_NAME = args.out_subdir
    TOP_LIGANDS     = args.top_ligands


def cli(argv=None) -> None:
    _configure_from_args(_build_parser().parse_args(argv))
    main()


if __name__ == "__main__":
    cli()