#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# Modified for nf-cell2organoid (nf-core style pipeline task); analysis logic unchanged:
#   - --cond-folder COND=FOLDER (repeatable) replaces the built-in COND_TO_FOLDER map,
#     which only knows the authors' condition names; without it a condition missing
#     from the map has its CCC results silently skipped. Without the flag the script
#     behaves as the original.
#
"""
15_ccc_guided_receptor_module_targets.py
========================================

CCC-guided receptor-module target discovery for propagated scphuEGO networks.
"""

import argparse
import ast
import glob
import math
import re
import warnings
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import networkx as nx

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

warnings.filterwarnings("ignore", category=FutureWarning)

# ----------------------------- constants -----------------------------
EDGE_FILE = "module_net_edgelist.csv"
NODE_FILE = "module_net_nodes_attribute.csv"
VALID_SCOPES = {"global", "within_ct"}
DEFAULT_CONDITIONS = ["DCM", "HCM", "MI_fibrotic", "MI_ischaemic", "NH"]
DEFAULT_REFERENCE = "NH"

COND_TO_FOLDER = {
    "NH": "sn_Heart_NH_CCC_no_spatial",
    "DCM": "Heart_DCM_QC_filt_MT_RB_annotated_cells_CCC_no_spatial",
    "HCM": "Heart_HCM_QC_filt_MT_RB_annotated_cells_CCC_no_spatial",
    "MI_fibrotic": "heart_MI_fibrotic_heart_CCC_no_spatial",
    "MI_ischaemic": "heart_MI_ischaemic_heart_CCC_no_spatial",
}

FLOW_SCORE_PRIORITY = [
    "flow_value", "clean_flow", "score", "total_score", "interaction_score",
    "inflow_post", "total_potential", "log_score", "rank_score",
    "raw_score", "weight"
]

SOURCE_COLS = ["source", "sender", "sender_cell", "source_cell", "from", "cell_from"]
TARGET_COLS = ["target", "receiver", "receiver_cell", "target_cell", "to", "cell_to"]
LIGAND_COLS = ["ligand", "ligand_symbol", "ligand_gene", "ligand_genesymbol"]
RECEPTOR_COLS = ["receptor", "receptor_symbol", "receptor_gene", "receptor_genesymbol"]
CONDITION_COLS = ["condition", "cond", "disease", "context"]

RECEPTOR_SPLIT = re.compile(r"[_&:+/|;,\s]+")

Z_HUB = 2.5
P_NONHUB = [0.05, 0.62, 0.80]
P_HUB = [0.30, 0.75]
CONNECTOR_ROLES = {"R3_connector", "R4_kinless", "R6_connector_hub", "R7_kinless_hub"}

DEFAULT_ADAPTIVE_PENALTY_GENES = {
    "SRC", "AKT1", "AKT2", "MTOR", "RPTOR", "RICTOR", "PIK3CA", "PIK3R1",
    "MAPK1", "MAPK3", "MAPK14", "TP53", "CDK1", "CDK2", "CDK4", "CDK6",
    "RYR2", "CAMK2D", "PRKACA", "NOS3", "SIRT1", "STAT3", "RELA", "NFKB1",
    "MYH6", "MYH7", "TNNT2", "TNNI3", "ACTC1", "PLN"
}

ROLE_COLORS = {
    "R1_ultraperipheral": "#cccccc", "R2_peripheral": "#7fb3d5",
    "R3_connector": "#f39c12", "R4_kinless": "#e74c3c",
    "R5_provincial_hub": "#2980b9", "R6_connector_hub": "#d35400",
    "R7_kinless_hub": "#c0392b",
}

# ----------------------------- utilities -----------------------------
def safe_mkdir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


def sanitize(s: str, max_len: int = 140) -> str:
    s0 = re.sub(r"[^\w\-.+]+", "_", str(s).strip())
    s0 = re.sub(r"_+", "_", s0).strip("_")
    return (s0 or "NA")[:max_len].rstrip("_")


def norm_gene(s: str) -> str:
    return str(s).strip().upper()


def _find_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    low = {str(c).lower(): c for c in df.columns}
    for c in candidates:
        if c.lower() in low:
            return low[c.lower()]
    return None


def pos_norm(s: pd.Series) -> pd.Series:
    v = pd.to_numeric(s, errors="coerce").fillna(0.0).clip(lower=0)
    mx = float(v.max()) if len(v) else 0.0
    return v / mx if mx > 0 else v * 0.0


def rank_pct(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce").rank(pct=True, na_option="keep").fillna(0.0)


def jaccard(a: Set[str], b: Set[str]) -> float:
    return len(a & b) / len(a | b) if (a or b) else 0.0


def experiment_base(experiment: str, cond: str) -> str:
    s = str(experiment)
    m = re.match(rf"^(.*)__{re.escape(cond)}__(global|within_ct)$", s)
    if m:
        return m.group(1)
    for suffix in ("__global", "__within_ct"):
        if s.endswith(suffix):
            return s[: -len(suffix)]
    return s


def network_ct_to_ccc_ct(ct: str) -> str:
    s = str(ct).split("_seed_nodes")[0]
    for suf in ("_no_ST", "_noST", "_ST", "_global", "_within_ct"):
        s = s.replace(suf, "")
    return s.strip("_")


def match_ccc_ct(ct: str, ccc_targets: Set[str]) -> Optional[str]:
    cand = network_ct_to_ccc_ct(ct)
    if cand in ccc_targets:
        return cand
    low = {t.lower(): t for t in ccc_targets}
    if cand.lower() in low:
        return low[cand.lower()]
    if ct in ccc_targets:
        return ct
    return None


def _modkey(m: str):
    try:
        return (0, int(m))
    except Exception:
        return (1, str(m))


def parse_modules(val) -> List[str]:
    if isinstance(val, list):
        return [str(x).strip() for x in val if str(x).strip()]
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return []
    s = str(val).strip()
    if s in ("", "[]", "nan", "None"):
        return []
    try:
        parsed = ast.literal_eval(s)
        if isinstance(parsed, (list, tuple, set)):
            return [str(x).strip() for x in parsed if str(x).strip()]
        return [str(parsed).strip()]
    except Exception:
        return [x.strip().strip("'\"") for x in re.split(r"[,;\s]+", s.strip("[]")) if x.strip()]


# ----------------------------- network IO -----------------------------
@dataclass
class NetRecord:
    cond: str
    scope: str
    kde: str
    cell_type: str
    experiment: str
    edge_file: Path
    G: nx.Graph
    modules: Dict[str, Set[str]]
    node_modules: Dict[str, Set[str]]
    partition: Dict[str, str]
    inter_edges_per_node: Dict[str, int]
    importance: Dict[str, float]


def _infer_gene_col(columns: List[str]) -> str:
    for c in ["Protein_GeneName", "GeneName", "gene", "Gene",
              "symbol", "Symbol", "name", "Name", "node", "Node"]:
        if c in columns:
            return c
    return columns[0]


def _infer_weight_col(df: pd.DataFrame, gene_col: str) -> Optional[str]:
    for c in ["score", "Score", "importance", "Importance", "weight", "Weight",
              "kde", "KDE", "attribute", "Attribute", "centrality", "Centrality"]:
        if c in df.columns and pd.api.types.is_numeric_dtype(df[c]):
            return c
    for c in df.columns:
        if c != gene_col and pd.api.types.is_numeric_dtype(df[c]):
            return c
    return None


def read_node_importance(node_file: Path) -> Dict[str, float]:
    if not node_file.exists():
        return {}
    try:
        df = pd.read_csv(node_file)
    except Exception:
        return {}
    if df.empty:
        return {}
    gcol = _infer_gene_col(list(df.columns))
    wcol = _infer_weight_col(df, gcol)
    if wcol is None:
        return {}
    df = df[[gcol, wcol]].copy()
    df[gcol] = df[gcol].astype(str).str.strip()
    df = df[df[gcol] != ""].dropna()
    df[wcol] = pd.to_numeric(df[wcol], errors="coerce")
    df = df.dropna().drop_duplicates(subset=[gcol], keep="first")
    return dict(zip(df[gcol].values, df[wcol].astype(float).values))


def load_network(edge_file: Path, cond: str, scope: str, kde: str, experiment: str) -> Optional[NetRecord]:
    try:
        df = pd.read_csv(edge_file)
    except Exception as e:
        print(f"    [WARN] cannot read {edge_file}: {e}")
        return None
    if df.empty:
        return None

    if "ProteinA_GeneName" in df.columns and "ProteinB_GeneName" in df.columns:
        a_col, b_col = "ProteinA_GeneName", "ProteinB_GeneName"
    elif "ProteinA" in df.columns and "ProteinB" in df.columns:
        a_col, b_col = "ProteinA", "ProteinB"
    else:
        a_col, b_col = df.columns[0], df.columns[1]

    w_col = "weight" if "weight" in df.columns else None
    mod_col = "all_modules" if "all_modules" in df.columns else None
    inter_col = "inter_module" if "inter_module" in df.columns else None

    G = nx.Graph()
    modules: Dict[str, Set[str]] = defaultdict(set)
    node_modules: Dict[str, Set[str]] = defaultdict(set)
    nm_edge_count: Dict[Tuple[str, str], int] = defaultdict(int)
    inter_edges_per_node: Dict[str, int] = defaultdict(int)

    for _, row in df.iterrows():
        a, b = str(row[a_col]).strip(), str(row[b_col]).strip()
        if not a or not b or a in {"nan", "None"} or b in {"nan", "None"} or a == b:
            continue
        try:
            w = float(row[w_col]) if (w_col and pd.notna(row[w_col])) else 1.0
        except Exception:
            w = 1.0
        if G.has_edge(a, b):
            G[a][b]["weight"] = max(float(G[a][b].get("weight", 1.0)), w)
        else:
            G.add_edge(a, b, weight=w)

        mods = parse_modules(row[mod_col]) if mod_col else []
        is_inter = bool(row[inter_col]) if inter_col is not None else (len(mods) == 0)
        if is_inter:
            inter_edges_per_node[a] += 1
            inter_edges_per_node[b] += 1
        for m in mods:
            modules[m].add(a)
            modules[m].add(b)
            node_modules[a].add(m)
            node_modules[b].add(m)
            nm_edge_count[(a, m)] += 1
            nm_edge_count[(b, m)] += 1

    if G.number_of_nodes() == 0:
        return None

    for n in G.nodes():
        node_modules.setdefault(n, set())
        inter_edges_per_node.setdefault(n, 0)

    partition: Dict[str, str] = {}
    for n in G.nodes():
        ms = node_modules.get(n, set())
        if not ms:
            partition[n] = "_bridge"
        else:
            partition[n] = sorted(ms, key=lambda m: (-nm_edge_count.get((n, m), 0), _modkey(m)))[0]

    importance = read_node_importance(edge_file.parent / NODE_FILE)
    return NetRecord(
        cond=cond, scope=scope, kde=kde, cell_type=experiment_base(experiment, cond),
        experiment=experiment, edge_file=edge_file, G=G,
        modules={k: set(v) for k, v in modules.items()},
        node_modules={k: set(v) for k, v in node_modules.items()},
        partition=partition,
        inter_edges_per_node=dict(inter_edges_per_node),
        importance=importance,
    )


def discover_networks(net_dir: Path, conditions: List[str], scopes: List[str], kde_tags: Optional[List[str]]) -> Dict[Tuple[str, str, str], Dict[str, NetRecord]]:
    cond_set = set(conditions)
    scope_set = set(scopes)
    kde_set = set(kde_tags) if kde_tags else None
    groups: Dict[Tuple[str, str, str], Dict[str, NetRecord]] = defaultdict(dict)
    edge_files = list(net_dir.rglob(EDGE_FILE))
    print(f"[INFO] found {len(edge_files)} '{EDGE_FILE}' files under {net_dir}")

    for ef in edge_files:
        try:
            rel = ef.relative_to(net_dir)
        except Exception:
            continue
        parts = rel.parts
        if len(parts) < 7:
            continue
        cond, scope, experiment = parts[0], parts[1], parts[2]
        if cond not in cond_set or scope not in VALID_SCOPES or scope not in scope_set:
            continue
        if "increased" not in parts:
            continue
        i = parts.index("increased")
        kde = parts[i + 1] if i + 1 < len(parts) else "NA"
        if kde_set and kde not in kde_set:
            continue
        rec = load_network(ef, cond, scope, kde, experiment)
        if rec is None:
            continue
        key = (rec.cell_type, scope, kde)
        if cond in groups[key] and ef.stat().st_mtime <= groups[key][cond].edge_file.stat().st_mtime:
            continue
        groups[key][cond] = rec

    print(f"[INFO] discovered {len(groups)} cell_type x scope x kde groups")
    return groups


# ----------------------------- CCC IO -----------------------------
def normalize_ccc_table(path: Path, conditions: List[str]) -> pd.DataFrame:
    df = pd.read_csv(path)
    if df.empty:
        return pd.DataFrame(columns=["condition", "source", "target", "ligand", "receptor", "flow_value"])

    source_col = _find_col(df, SOURCE_COLS)
    target_col = _find_col(df, TARGET_COLS)
    ligand_col = _find_col(df, LIGAND_COLS)
    receptor_col = _find_col(df, RECEPTOR_COLS)
    condition_col = _find_col(df, CONDITION_COLS)
    flow_col = _find_col(df, FLOW_SCORE_PRIORITY)

    required = {"source": source_col, "target": target_col, "ligand": ligand_col, "receptor": receptor_col}
    missing = [k for k, v in required.items() if v is None]
    if missing:
        raise ValueError(f"CCC table missing required columns {missing}. Available columns: {list(df.columns)}")
    if condition_col is None:
        raise ValueError("CCC table needs a condition column when using a single --ccc_table CSV.")
    if flow_col is None:
        print("[WARN] no numeric flow/score column detected in CCC table; using flow_value=1 for all rows")
        df["__flow_value__"] = 1.0
        flow_col = "__flow_value__"

    out = pd.DataFrame({
        "condition": df[condition_col].astype(str),
        "source": df[source_col].astype(str),
        "target": df[target_col].astype(str),
        "ligand": df[ligand_col].astype(str).str.upper(),
        "receptor": df[receptor_col].astype(str).str.upper(),
        "flow_value": pd.to_numeric(df[flow_col], errors="coerce").replace([np.inf, -np.inf], np.nan).fillna(0.0).clip(lower=0),
    })
    out = out[out["condition"].isin(conditions)].copy()
    out = out[(out["target"] != "") & (out["receptor"] != "") & (out["flow_value"] > 0)].copy()
    return out.reset_index(drop=True)


def get_condition_alllr_dir(ccc_results: str, condition: str, mode: str, ccc_subdir: str) -> Optional[str]:
    mode_dir = Path(ccc_results) / mode
    folder = COND_TO_FOLDER.get(condition)
    if folder is None:
        return None
    cci = mode_dir / folder / ccc_subdir
    if not cci.is_dir():
        cands = sorted(glob.glob(str(mode_dir / folder / "CCI_highconf_permNorm_q_*__rankpct_*_after_phuego_net")))
        cands = [c for c in cands if Path(c).is_dir()]
        if not cands:
            return None
        cci = Path(cands[0])
    alllr = cci / "allLR"
    return str(alllr) if alllr.is_dir() else None


def normalize_ccc_edges_df(df: pd.DataFrame, condition: str) -> pd.DataFrame:
    if df is None or df.empty:
        return pd.DataFrame(columns=["condition", "source", "target", "ligand", "receptor", "flow_value"])

    source_col = _find_col(df, SOURCE_COLS)
    target_col = _find_col(df, TARGET_COLS)
    ligand_col = _find_col(df, LIGAND_COLS)
    receptor_col = _find_col(df, RECEPTOR_COLS)
    flow_col = _find_col(df, FLOW_SCORE_PRIORITY)

    required = {"source": source_col, "target": target_col, "ligand": ligand_col, "receptor": receptor_col}
    missing = [k for k, v in required.items() if v is None]
    if missing:
        raise ValueError(f"CCC edge file missing required columns {missing}. Available columns: {list(df.columns)}")

    if flow_col is None:
        print("    [WARN] no numeric flow/score column detected in CCC edge file; using flow_value=1")
        flow = pd.Series(1.0, index=df.index)
    else:
        flow = pd.to_numeric(df[flow_col], errors="coerce").replace([np.inf, -np.inf], np.nan).fillna(0.0).clip(lower=0)

    out = pd.DataFrame({
        "condition": str(condition),
        "source": df[source_col].astype(str),
        "target": df[target_col].astype(str),
        "ligand": df[ligand_col].astype(str).str.upper(),
        "receptor": df[receptor_col].astype(str).str.upper(),
        "flow_value": flow,
    })
    out = out[(out["target"] != "") & (out["receptor"] != "") & (out["flow_value"] > 0)].copy()
    return out.reset_index(drop=True)


def load_ccc_from_results(ccc_results: str, conditions: List[str], mode: str, ccc_subdir: str) -> pd.DataFrame:
    frames: List[pd.DataFrame] = []
    for cond in conditions:
        alllr = get_condition_alllr_dir(ccc_results, cond, mode, ccc_subdir)
        if alllr is None:
            print(f"  [CCC] {cond}: no allLR dir found under {ccc_results}/{mode}; skipping")
            continue
        files = sorted(glob.glob(str(Path(alllr) / f"*_{mode}_*__edges.csv"))) or sorted(glob.glob(str(Path(alllr) / "*__edges.csv")))
        print(f"  [CCC] {cond}: {len(files)} edge files from {alllr}")
        for path in files:
            try:
                raw = pd.read_csv(path)
                norm = normalize_ccc_edges_df(raw, cond)
            except Exception as e:
                print(f"    [WARN] {path}: {e}")
                continue
            if not norm.empty:
                norm["ccc_file"] = Path(path).name
                frames.append(norm)
    if not frames:
        return pd.DataFrame(columns=["condition", "source", "target", "ligand", "receptor", "flow_value", "ccc_file"])
    return pd.concat(frames, ignore_index=True)


# ----------------------------- metrics -----------------------------
def node_centralities(G: nx.Graph) -> pd.DataFrame:
    deg = dict(G.degree())
    wdeg = dict(G.degree(weight="weight"))
    n = G.number_of_nodes()
    norm = (n - 1) if n > 1 else 1
    deg_cent = {k: v / norm for k, v in deg.items()}
    try:
        btw = nx.betweenness_centrality(G, weight=None, normalized=True)
    except Exception:
        btw = {k: 0.0 for k in G.nodes()}
    try:
        pr = nx.pagerank(G, weight="weight", max_iter=500)
    except Exception:
        pr = {k: np.nan for k in G.nodes()}
    try:
        core = nx.core_number(G)
    except Exception:
        core = {k: 0 for k in G.nodes()}
    df = pd.DataFrame({
        "degree": pd.Series(deg),
        "weighted_degree": pd.Series(wdeg),
        "degree_cent": pd.Series(deg_cent),
        "betweenness": pd.Series(btw),
        "pagerank": pd.Series(pr),
        "kcore": pd.Series(core),
    })
    df.index.name = "node"
    return df.reset_index()


def _role(z: float, P: float) -> str:
    if z < Z_HUB:
        if P <= P_NONHUB[0]:
            return "R1_ultraperipheral"
        if P <= P_NONHUB[1]:
            return "R2_peripheral"
        if P <= P_NONHUB[2]:
            return "R3_connector"
        return "R4_kinless"
    if P <= P_HUB[0]:
        return "R5_provincial_hub"
    if P <= P_HUB[1]:
        return "R6_connector_hub"
    return "R7_kinless_hub"


def cartography(rec: NetRecord) -> pd.DataFrame:
    G, part = rec.G, rec.partition
    mod_nodes: Dict[str, List[str]] = defaultdict(list)
    for n, m in part.items():
        mod_nodes[m].append(n)
    kin: Dict[str, int] = {}
    for n in G.nodes():
        m = part.get(n, "_bridge")
        kin[n] = sum(1 for nb in G.neighbors(n) if part.get(nb, "_bridge") == m)
    z: Dict[str, float] = {}
    for m, nodes in mod_nodes.items():
        vals = np.array([kin[x] for x in nodes], dtype=float)
        mu, sd = vals.mean(), vals.std()
        for x in nodes:
            z[x] = 0.0 if sd == 0 else float((kin[x] - mu) / sd)
    P: Dict[str, float] = {}
    for n in G.nodes():
        k = G.degree(n)
        if k == 0:
            P[n] = 0.0
            continue
        counts: Dict[str, int] = defaultdict(int)
        for nb in G.neighbors(n):
            counts[part.get(nb, "_bridge")] += 1
        P[n] = 1.0 - sum((v / k) ** 2 for v in counts.values())
    df = pd.DataFrame({
        "node": list(G.nodes()),
        "within_module_degree": [kin[n] for n in G.nodes()],
        "z_within_module": [z[n] for n in G.nodes()],
        "participation_P": [P[n] for n in G.nodes()],
        "role": [_role(z[n], P[n]) for n in G.nodes()],
        "primary_module": [part.get(n, "_bridge") for n in G.nodes()],
        "n_modules": [len(rec.node_modules.get(n, set())) for n in G.nodes()],
        "inter_module_edges": [rec.inter_edges_per_node.get(n, 0) for n in G.nodes()],
    })
    return df


def per_node_metrics(rec: NetRecord) -> pd.DataFrame:
    cen = node_centralities(rec.G).set_index("node")
    car = cartography(rec).set_index("node")
    out = cen.join(car, how="outer")
    out["scphuego_importance"] = [rec.importance.get(n, np.nan) for n in out.index]
    return out.reset_index()


def match_modules(ref: NetRecord, dz: NetRecord, thr: float) -> Tuple[pd.DataFrame, Set[str], Set[str], Dict[str, Tuple[str, float]]]:
    rows = []
    emergent: Set[str] = set()
    matched: Dict[str, Tuple[str, float]] = {}
    matched_ref: Set[str] = set()
    for dm, dn in sorted(dz.modules.items(), key=lambda kv: _modkey(kv[0])):
        if not ref.modules:
            best_ref, best_j = None, 0.0
        else:
            best_ref = max(ref.modules, key=lambda rm: jaccard(ref.modules[rm], dn))
            best_j = jaccard(ref.modules[best_ref], dn)
        if best_j >= thr and best_ref is not None:
            matched[dm] = (best_ref, best_j)
            matched_ref.add(best_ref)
            flag = "matched"
        else:
            emergent.add(dm)
            flag = "EMERGENT"
        rows.append({
            "dz_module": dm, "dz_size": len(dn), "best_ref_module": best_ref,
            "ref_size": len(ref.modules.get(best_ref, set())) if best_ref is not None else 0,
            "jaccard": best_j, "flag": flag,
            "dz_top_nodes": ";".join(sorted(dn)[:25]),
        })
    lost = set(ref.modules) - matched_ref
    return pd.DataFrame(rows), emergent, lost, matched


# ------------------------- receptor enrichment -------------------------
def match_receptor_to_net_multi(receptor: str, G: nx.Graph) -> List[str]:
    if not receptor or str(receptor).lower() == "nan":
        return []
    lut = {norm_gene(n): n for n in G.nodes()}
    candidates = []
    full = norm_gene(receptor)
    if full in lut:
        candidates.append(lut[full])
    for part in RECEPTOR_SPLIT.split(str(receptor)):
        p = norm_gene(part)
        if p and p in lut and lut[p] not in candidates:
            candidates.append(lut[p])
    return candidates


def ccc_receptor_nodes_for_context(ccc_df: pd.DataFrame, target_ct: str, conditions: List[str], G: nx.Graph) -> Set[str]:
    if ccc_df is None or ccc_df.empty or target_ct is None:
        return set()
    cond_set = {str(c) for c in conditions}
    sub = ccc_df[(ccc_df["target"] == target_ct) & (ccc_df["condition"].astype(str).isin(cond_set))]
    nodes: Set[str] = set()
    if sub.empty:
        return nodes
    for rec in sub["receptor"].dropna().astype(str).unique():
        for n in match_receptor_to_net_multi(rec, G):
            nodes.add(n)
    return nodes


def summarize_receptors(ccc_df: pd.DataFrame, target_ct: str, cond: str, reference: str, G: nx.Graph,
                        min_flow: float, min_log2fc: float, min_delta_pct: float,
                        top_receptors: int, min_flow_pct: float = 25.0,
                        pseudocount: float = 0.0) -> pd.DataFrame:
    sub_dz = ccc_df[(ccc_df["target"] == target_ct) & (ccc_df["condition"] == cond)].copy()
    sub_ref = ccc_df[(ccc_df["target"] == target_ct) & (ccc_df["condition"] == reference)].copy()
    if sub_dz.empty:
        return pd.DataFrame()

    tot_dz = float(sub_dz["flow_value"].sum())
    tot_ref = float(sub_ref["flow_value"].sum()) if not sub_ref.empty else 0.0

    def agg(sub: pd.DataFrame, prefix: str) -> pd.DataFrame:
        if sub.empty:
            return pd.DataFrame(columns=["receptor", f"{prefix}_flow", f"{prefix}_pct",
                                         f"{prefix}_n_ligands", f"{prefix}_n_senders",
                                         f"{prefix}_top_ligands", f"{prefix}_top_senders"])
        total = float(sub["flow_value"].sum())
        rows = []
        for rec, g in sub.groupby("receptor"):
            flow = float(g["flow_value"].sum())
            ligs = g.groupby("ligand")["flow_value"].sum().sort_values(ascending=False)
            senders = g.groupby("source")["flow_value"].sum().sort_values(ascending=False)
            rows.append({
                "receptor": rec,
                f"{prefix}_flow": flow,
                f"{prefix}_pct": 100.0 * flow / total if total > 0 else 0.0,
                f"{prefix}_n_ligands": int(g["ligand"].nunique()),
                f"{prefix}_n_senders": int(g["source"].nunique()),
                f"{prefix}_top_ligands": ";".join(ligs.head(5).index.astype(str)),
                f"{prefix}_top_senders": ";".join(senders.head(5).index.astype(str)),
            })
        return pd.DataFrame(rows)

    dz = agg(sub_dz, "disease")
    rf = agg(sub_ref, "ref")
    tab = dz.merge(rf, on="receptor", how="left")
    for c in ["ref_flow", "ref_pct", "ref_n_ligands", "ref_n_senders"]:
        if c not in tab.columns:
            tab[c] = 0.0
        tab[c] = pd.to_numeric(tab[c], errors="coerce").fillna(0.0)
    for c in ["ref_top_ligands", "ref_top_senders"]:
        if c not in tab.columns:
            tab[c] = ""
        tab[c] = tab[c].fillna("")

    # scale-aware pseudocount: tempers zero-NH log2FC blow-up (no more eps=1e-9)
    pos_flows = pd.concat([tab["disease_flow"], tab["ref_flow"]])
    pos_flows = pos_flows[pos_flows > 0]
    if pseudocount and pseudocount > 0:
        pc = float(pseudocount)
    elif len(pos_flows):
        pc = max(float(np.quantile(pos_flows, 0.25)), 1e-6)
    else:
        pc = 1.0

    tab["delta_flow"] = tab["disease_flow"] - tab["ref_flow"]
    tab["delta_pct"] = tab["disease_pct"] - tab["ref_pct"]
    tab["log2fc_flow"] = np.log2((tab["disease_flow"] + pc) / (tab["ref_flow"] + pc))

    tab["flow_rank_component"] = pos_norm(np.log1p(tab["disease_flow"]))
    tab["gain_rank_component"] = pos_norm(tab["log2fc_flow"])
    tab["delta_pct_rank_component"] = pos_norm(tab["delta_pct"])
    tab["receptor_enrichment_score"] = (
        0.45 * tab["gain_rank_component"] +
        0.35 * tab["delta_pct_rank_component"] +
        0.20 * tab["flow_rank_component"]
    )

    matches = []
    for r in tab["receptor"].astype(str):
        ns = match_receptor_to_net_multi(r, G)
        matches.append(ns)
    tab["network_nodes"] = [";".join(x) for x in matches]
    tab["n_network_nodes"] = [len(x) for x in matches]
    tab["in_network"] = tab["n_network_nodes"] > 0

    # data-driven absolute flow floor: max(user floor, percentile of positive disease flow)
    dz_pos = tab["disease_flow"][tab["disease_flow"] > 0]
    flow_floor = float(min_flow)
    if min_flow_pct and min_flow_pct > 0 and len(dz_pos):
        flow_floor = max(flow_floor, float(np.percentile(dz_pos, float(min_flow_pct))))

    n_before = int(tab.shape[0])
    keep = (
        (tab["disease_flow"] >= flow_floor) &
        tab["in_network"] &
        ((tab["log2fc_flow"] >= float(min_log2fc)) | (tab["delta_pct"] >= float(min_delta_pct)))
    )
    tab = tab[keep].copy()
    tab = tab.sort_values(["receptor_enrichment_score", "delta_pct", "disease_flow"], ascending=False)
    if top_receptors and top_receptors > 0:
        tab = tab.head(int(top_receptors)).copy()
    tab.attrs["pseudocount"] = pc
    tab.attrs["flow_floor"] = flow_floor
    tab.attrs["n_before_floor"] = n_before
    return tab.reset_index(drop=True)


# ------------------------- receptor-module scoring -------------------------
def weighted_pagerank_from_receptors(G: nx.Graph, receptor_seed_weights: Dict[str, float], alpha: float) -> Dict[str, float]:
    seed = {n: max(0.0, float(w)) for n, w in receptor_seed_weights.items() if n in G and float(w) > 0}
    if not seed:
        return {n: 0.0 for n in G.nodes()}
    total = sum(seed.values())
    pers = {n: seed.get(n, 0.0) / total for n in G.nodes()}
    try:
        return nx.pagerank(G, alpha=float(alpha), personalization=pers, weight="weight", max_iter=1000, tol=1e-9)
    except Exception:
        return nx.pagerank(G, alpha=0.85, personalization=pers, weight=None, max_iter=1000)


def receptor_node_weights(rec_tab: pd.DataFrame) -> Tuple[Dict[str, float], Dict[str, List[str]], Dict[str, dict]]:
    node_weight: Dict[str, float] = defaultdict(float)
    node_to_rec: Dict[str, List[str]] = defaultdict(list)
    receptor_info: Dict[str, dict] = {}
    for _, r in rec_tab.iterrows():
        rec = str(r["receptor"])
        nodes = [x for x in str(r.get("network_nodes", "")).split(";") if x]
        if not nodes:
            continue
        w = float(r.get("receptor_enrichment_score", 0.0))
        if w <= 0:
            w = max(0.0, float(r.get("delta_pct", 0.0))) + max(0.0, float(r.get("log2fc_flow", 0.0)))
        split_w = w / max(1, len(nodes))
        receptor_info[rec] = r.to_dict()
        for n in nodes:
            node_weight[n] += split_w
            node_to_rec[n].append(rec)
    return dict(node_weight), dict(node_to_rec), receptor_info


def shortest_hops_from_receptors(G: nx.Graph, receptor_nodes: List[str], cutoff: int) -> Dict[str, Dict[str, int]]:
    out = {}
    for r in receptor_nodes:
        if r in G:
            out[r] = nx.single_source_shortest_path_length(G, r, cutoff=int(cutoff))
    return out


def compute_receptor_modules(rec: NetRecord, rec_tab: pd.DataFrame, emergent_modules: Set[str],
                             module_hops: int, ppr: Dict[str, float]) -> Tuple[pd.DataFrame, Set[str], Dict[str, float]]:
    G = rec.G
    node_weights, node_to_rec, receptor_info = receptor_node_weights(rec_tab)
    distances = shortest_hops_from_receptors(G, list(node_weights), module_hops)
    module_score: Dict[str, float] = defaultdict(float)
    module_receptors: Dict[str, Set[str]] = defaultdict(set)
    module_receptor_nodes: Dict[str, Set[str]] = defaultdict(set)

    for rnode, distmap in distances.items():
        rw = node_weights.get(rnode, 0.0)
        for n, d in distmap.items():
            prox = 1.0 / (1.0 + float(d))
            mods = rec.node_modules.get(n, set()) or {rec.partition.get(n, "_bridge")}
            for m in mods:
                module_score[m] += rw * prox
                module_receptor_nodes[m].add(rnode)
                for rn in node_to_rec.get(rnode, []):
                    module_receptors[m].add(rn)

    if not module_score:
        return pd.DataFrame(), set(), {}

    rows = []
    for m, score in module_score.items():
        nodes = rec.modules.get(m, set()) if m != "_bridge" else {n for n, mm in rec.partition.items() if mm == "_bridge"}
        top_nodes = sorted(nodes, key=lambda x: ppr.get(x, 0.0), reverse=True)[:20]
        rows.append({
            "module": m,
            "module_status": "emergent" if m in emergent_modules else ("bridge" if m == "_bridge" else "shared"),
            "module_size": len(nodes),
            "module_receptor_score": float(score),
            "n_receptors": len(module_receptors[m]),
            "receptors": ";".join(sorted(module_receptors[m])),
            "receptor_nodes": ";".join(sorted(module_receptor_nodes[m])),
            "top_ppr_nodes": ";".join(top_nodes),
        })
    df = pd.DataFrame(rows).sort_values("module_receptor_score", ascending=False).reset_index(drop=True)
    receptor_modules = set(df["module"].astype(str))
    return df, receptor_modules, dict(module_score)


# ------------------------- target scoring -------------------------
def module_fragmentation_scores(G: nx.Graph, module_nodes: Set[str]) -> Dict[str, float]:
    nodes = [n for n in module_nodes if n in G]
    H = G.subgraph(nodes).copy()
    out = {n: 0.0 for n in nodes}
    nH = H.number_of_nodes()
    if nH <= 2:
        return out
    base_lcc = max((len(c) for c in nx.connected_components(H)), default=0)
    for v in nodes:
        Hm = H.copy()
        Hm.remove_node(v)
        lcc = max((len(c) for c in nx.connected_components(Hm)), default=0) if Hm.number_of_nodes() else 0
        out[v] = max(0.0, (base_lcc - lcc) / max(1, nH - 1))
    return out


def top_module_sink_nodes(rec: NetRecord, module_df: pd.DataFrame, ppr: Dict[str, float], n_per_module: int,
                          max_modules: int) -> List[str]:
    sinks: List[str] = []
    if module_df.empty:
        return sinks
    for _, row in module_df.head(int(max_modules)).iterrows():
        m = str(row["module"])
        nodes = rec.modules.get(m, set()) if m != "_bridge" else {n for n, mm in rec.partition.items() if mm == "_bridge"}
        nodes = [n for n in nodes if n in rec.G]
        nodes = sorted(nodes, key=lambda n: (ppr.get(n, 0.0), rec.G.degree(n)), reverse=True)
        for n in nodes[:int(n_per_module)]:
            if n not in sinks:
                sinks.append(n)
    return sinks


def distance_graph(G: nx.Graph) -> nx.Graph:
    H = nx.Graph()
    for u, v, d in G.edges(data=True):
        w = float(d.get("weight", 1.0)) if d.get("weight", 1.0) is not None else 1.0
        H.add_edge(u, v, distance=1.0 / max(w, 1e-9), weight=w)
    return H


def receptor_path_counts(G: nx.Graph, receptor_nodes: List[str], receptor_weights: Dict[str, float], sinks: List[str],
                         max_path_len: int) -> Tuple[Dict[str, float], Dict[str, List[str]]]:
    H = distance_graph(G)
    counts: Dict[str, float] = defaultdict(float)
    example_paths: Dict[str, List[str]] = defaultdict(list)
    for r in receptor_nodes:
        if r not in H:
            continue
        rw = receptor_weights.get(r, 1.0)
        try:
            paths = nx.single_source_dijkstra_path(H, r, weight="distance")
        except Exception:
            continue
        for s in sinks:
            if s == r or s not in paths:
                continue
            p = paths[s]
            if len(p) - 1 > int(max_path_len):
                continue
            inc = rw / max(1, len(p) - 1)
            for n in p[1:]:
                counts[n] += inc
                if len(example_paths[n]) < 5:
                    example_paths[n].append("->".join(p))
    return dict(counts), dict(example_paths)


def receptor_upstream_for_node(distances: Dict[str, Dict[str, int]], node_to_rec: Dict[str, List[str]], receptor_info: Dict[str, dict],
                               node: str, max_hops: int) -> Tuple[str, str, str, str, int, float]:
    rec_scores: Dict[str, float] = defaultdict(float)
    rec_min_dist: Dict[str, int] = {}
    ligands: Set[str] = set()
    senders: Set[str] = set()
    receptor_nodes: Set[str] = set()
    for rnode, dmap in distances.items():
        if node not in dmap or dmap[node] > int(max_hops):
            continue
        receptor_nodes.add(rnode)
        for rec in node_to_rec.get(rnode, []):
            info = receptor_info.get(rec, {})
            score = float(info.get("receptor_enrichment_score", 0.0))
            rec_scores[rec] += score / (1.0 + dmap[node])
            rec_min_dist[rec] = min(rec_min_dist.get(rec, 10**9), dmap[node])
            for x in str(info.get("disease_top_ligands", "")).split(";"):
                if x:
                    ligands.add(x)
            for x in str(info.get("disease_top_senders", "")).split(";"):
                if x:
                    senders.add(x)
    top_recs = [r for r, _ in sorted(rec_scores.items(), key=lambda kv: -kv[1])[:10]]
    min_dist = min(rec_min_dist.values()) if rec_min_dist else np.nan
    conv = float(sum(rec_scores.values()))
    return (
        ";".join(top_recs),
        ";".join(sorted(receptor_nodes)),
        ";".join(sorted(ligands)[:20]),
        ";".join(sorted(senders)[:20]),
        len(top_recs),
        float(min_dist) if not pd.isna(min_dist) else np.nan,
    )


def reachability_score(G: nx.Graph, receptor_nodes: List[str], module_nodes: Dict[str, Set[str]], module_scores: Dict[str, float],
                       max_hops: int) -> float:
    if not receptor_nodes or not module_nodes:
        return 0.0
    seen: Dict[str, Set[str]] = {m: set() for m in module_nodes}
    for r in receptor_nodes:
        if r not in G:
            continue
        dmap = nx.single_source_shortest_path_length(G, r, cutoff=int(max_hops))
        reached = set(dmap)
        for m, nodes in module_nodes.items():
            seen[m].update(nodes & reached)
    score = 0.0
    for m, nodes in module_nodes.items():
        if not nodes:
            continue
        frac = len(seen[m]) / max(1, len(nodes))
        score += float(module_scores.get(m, 0.0)) * frac
    return score


def compute_removal_drops(G: nx.Graph, candidates: List[str], receptor_nodes: List[str], module_nodes: Dict[str, Set[str]],
                          module_scores: Dict[str, float], max_hops: int) -> Dict[str, float]:
    base = reachability_score(G, receptor_nodes, module_nodes, module_scores, max_hops)
    if base <= 0:
        return {c: 0.0 for c in candidates}
    out = {}
    for c in candidates:
        if c not in G:
            out[c] = 0.0
            continue
        H = G.copy()
        H.remove_node(c)
        rnodes = [r for r in receptor_nodes if r != c and r in H]
        sc = reachability_score(H, rnodes, module_nodes, module_scores, max_hops)
        out[c] = max(0.0, (base - sc) / base)
    return out


def compute_targets(rec: NetRecord, ref: NetRecord, rec_tab: pd.DataFrame, module_df: pd.DataFrame,
                    module_scores: Dict[str, float], emergent_modules: Set[str], ppr: Dict[str, float],
                    metrics_dz: pd.DataFrame, metrics_ref: pd.DataFrame, penalty_genes: Set[str],
                    args, all_receiver_receptor_nodes: Optional[Set[str]] = None) -> pd.DataFrame:
    G = rec.G
    if rec_tab.empty or module_df.empty:
        return pd.DataFrame()
    receptor_weights, node_to_rec, receptor_info = receptor_node_weights(rec_tab)
    receptor_nodes = list(receptor_weights)
    distances = shortest_hops_from_receptors(G, receptor_nodes, args.max_hops)
    receptor_modules = set(module_df.head(args.max_modules)["module"].astype(str))

    candidate_nodes: Set[str] = set()
    module_nodes_for_removal: Dict[str, Set[str]] = {}
    frag: Dict[str, float] = {}
    for m in receptor_modules:
        nodes = rec.modules.get(m, set()) if m != "_bridge" else {n for n, mm in rec.partition.items() if mm == "_bridge"}
        nodes = {n for n in nodes if n in G}
        module_nodes_for_removal[m] = nodes
        candidate_nodes.update(nodes)
        if len(nodes) <= args.max_module_size_for_fragmentation:
            for n, v in module_fragmentation_scores(G, nodes).items():
                frag[n] = max(frag.get(n, 0.0), v)

    sinks = top_module_sink_nodes(rec, module_df, ppr, args.sink_nodes_per_module, args.max_modules)
    path_counts, example_paths = receptor_path_counts(G, receptor_nodes, receptor_weights, sinks, args.max_path_len)
    candidate_nodes.update(path_counts.keys())

    selected_receptor_nodes = set(receptor_nodes)
    all_receiver_receptor_nodes = set(all_receiver_receptor_nodes or set())

    if not args.include_receptors_as_targets:
        candidate_nodes -= selected_receptor_nodes
    if args.exclude_all_ccc_receptors_as_targets:
        candidate_nodes -= all_receiver_receptor_nodes
    candidate_nodes = {n for n in candidate_nodes if n in G}

    mref = metrics_ref.set_index("node") if metrics_ref is not None and not metrics_ref.empty else pd.DataFrame()
    mdz = metrics_dz.set_index("node") if metrics_dz is not None and not metrics_dz.empty else pd.DataFrame()

    if not mref.empty:
        ref_central = pd.DataFrame(index=mref.index)
        ref_central["nh_centrality_penalty"] = 0.5 * rank_pct(mref.get("degree_cent", pd.Series(0, index=mref.index))) + 0.5 * rank_pct(mref.get("betweenness", pd.Series(0, index=mref.index)))
    else:
        ref_central = pd.DataFrame(columns=["nh_centrality_penalty"])

    rows = []
    for n in sorted(candidate_nodes):
        primary_module = rec.partition.get(n, "_bridge")
        modules = rec.node_modules.get(n, set()) or {primary_module}
        module_receptor_score = max([module_scores.get(m, 0.0) for m in modules] + [0.0])
        neighbor_modules = {rec.partition.get(nb, "_bridge") for nb in G.neighbors(n)}
        connected_receptor_modules = sorted(neighbor_modules & receptor_modules)
        up_recs, up_rnodes, up_ligs, up_senders, n_up, min_dist = receptor_upstream_for_node(
            distances, node_to_rec, receptor_info, n, args.max_hops
        )
        if n_up == 0 and not args.keep_unreached_candidates:
            continue
        dz_degree = int(mdz.at[n, "degree"]) if n in mdz.index and "degree" in mdz.columns and pd.notna(mdz.at[n, "degree"]) else G.degree(n)
        dz_btw = float(mdz.at[n, "betweenness"]) if n in mdz.index and "betweenness" in mdz.columns and pd.notna(mdz.at[n, "betweenness"]) else 0.0
        P = float(mdz.at[n, "participation_P"]) if n in mdz.index and "participation_P" in mdz.columns and pd.notna(mdz.at[n, "participation_P"]) else 0.0
        role = str(mdz.at[n, "role"]) if n in mdz.index and "role" in mdz.columns else "NA"
        inter_edges = int(mdz.at[n, "inter_module_edges"]) if n in mdz.index and "inter_module_edges" in mdz.columns and pd.notna(mdz.at[n, "inter_module_edges"]) else 0
        nh_penalty = float(ref_central.at[n, "nh_centrality_penalty"]) if n in ref_central.index else 0.0
        rows.append({
            "node": n,
            "candidate_class": (
                "selected_disease_receptor" if n in selected_receptor_nodes else
                "ccc_receptor_nonselected" if n in all_receiver_receptor_nodes else
                "downstream_module_disruptor"
            ),
            "is_selected_disease_receptor": bool(n in selected_receptor_nodes),
            "is_any_ccc_receptor_in_receiver": bool(n in all_receiver_receptor_nodes),
            "cell_type": rec.cell_type,
            "condition": rec.cond,
            "scope": rec.scope,
            "kde": rec.kde,
            "primary_module": primary_module,
            "module_status": "emergent" if primary_module in emergent_modules else ("bridge" if primary_module == "_bridge" else "shared"),
            "all_modules": ";".join(sorted(modules)),
            "upstream_receptors": up_recs,
            "upstream_receptor_nodes": up_rnodes,
            "upstream_ligands": up_ligs,
            "upstream_senders": up_senders,
            "n_upstream_receptors": n_up,
            "min_hops_from_receptor": min_dist,
            "receptor_exposure_ppr": float(ppr.get(n, 0.0)),
            "receptor_path_score": float(path_counts.get(n, 0.0)),
            "module_receptor_score": float(module_receptor_score),
            "n_connected_receptor_modules": len(connected_receptor_modules),
            "connected_receptor_modules": ";".join(connected_receptor_modules),
            "participation_P": P,
            "role": role,
            "is_connector_role": role in CONNECTOR_ROLES,
            "inter_module_edges": inter_edges,
            "local_module_keystone": float(frag.get(n, 0.0)),
            "dz_degree": dz_degree,
            "dz_betweenness": dz_btw,
            "nh_centrality_penalty": nh_penalty,
            "adaptive_penalty": 1.0 if norm_gene(n) in penalty_genes else 0.0,
            "example_paths": ";".join(example_paths.get(n, [])[:5]),
        })
    t = pd.DataFrame(rows)
    if t.empty:
        return t

    t["receptor_exposure_norm"] = pos_norm(t["receptor_exposure_ppr"])
    t["receptor_path_norm"] = pos_norm(t["receptor_path_score"])
    t["module_receptor_norm"] = pos_norm(t["module_receptor_score"])
    t["module_bridge_raw"] = (
        t["n_connected_receptor_modules"].astype(float) +
        2.0 * t["participation_P"].astype(float) +
        0.25 * t["inter_module_edges"].astype(float) +
        t["is_connector_role"].astype(float)
    )
    t["module_bridge_norm"] = pos_norm(t["module_bridge_raw"])
    t["multi_receptor_norm"] = pos_norm(t["n_upstream_receptors"])
    t["keystone_norm"] = pos_norm(t["local_module_keystone"])
    t["emergent_module_bonus"] = (t["module_status"] == "emergent").astype(float)

    t["prelim_disruption_score"] = (
        args.w_receptor_exposure * t["receptor_exposure_norm"] +
        args.w_receptor_path * t["receptor_path_norm"] +
        args.w_module_bridge * t["module_bridge_norm"] +
        args.w_keystone * t["keystone_norm"] +
        args.w_multi_receptor * t["multi_receptor_norm"] +
        args.w_module_receptor * t["module_receptor_norm"] +
        args.w_emergent * t["emergent_module_bonus"] -
        args.w_nh_penalty * t["nh_centrality_penalty"] -
        args.w_adaptive_penalty * t["adaptive_penalty"]
    )
    t["prelim_disruption_score"] = t["prelim_disruption_score"].clip(lower=0)

    t["node_removal_drop"] = 0.0
    top_for_removal = t.sort_values("prelim_disruption_score", ascending=False).head(args.removal_top_n)["node"].tolist()
    if args.removal_top_n > 0 and top_for_removal:
        drops = compute_removal_drops(G, top_for_removal, receptor_nodes, module_nodes_for_removal, module_scores, args.max_hops)
        t.loc[t["node"].isin(drops.keys()), "node_removal_drop"] = t.loc[t["node"].isin(drops.keys()), "node"].map(drops).fillna(0.0)
    t["node_removal_drop_norm"] = pos_norm(t["node_removal_drop"])
    t["final_disruption_score"] = (
        (1.0 - args.w_removal_drop) * t["prelim_disruption_score"] +
        args.w_removal_drop * t["node_removal_drop_norm"]
    ).clip(lower=0)

    def rationale(row) -> str:
        tags = []
        if row["n_upstream_receptors"] >= 2:
            tags.append("multi_receptor_convergence")
        if row["receptor_path_norm"] > 0:
            tags.append("on_receptor_to_module_path")
        if row["n_connected_receptor_modules"] >= 2 or row["is_connector_role"]:
            tags.append("module_bridge")
        if row["local_module_keystone"] > 0 or row["node_removal_drop"] > 0:
            tags.append("module_disruption")
        if row["module_status"] == "emergent":
            tags.append("emergent_module")
        if row["nh_centrality_penalty"] < 0.4:
            tags.append("low_NH_centrality")
        if row["adaptive_penalty"] > 0:
            tags.append("adaptive_penalty")
        return ";".join(tags) if tags else "receptor_module_member"

    t["rationale"] = t.apply(rationale, axis=1)
    return t.sort_values("final_disruption_score", ascending=False).reset_index(drop=True)


# ----------------------------- plotting -----------------------------
def repel_labels(ax, xs, ys, labels, fontsize=7, pad_px=2.0, color="0.55") -> None:
    xs = np.asarray(xs, float)
    ys = np.asarray(ys, float)
    labels = [str(l) for l in labels]
    if not labels:
        return
    try:
        fig = ax.figure
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        sizes = np.zeros((len(labels), 2))
        for i, lab in enumerate(labels):
            tmp = ax.text(xs[i], ys[i], lab, fontsize=fontsize, ha="center", va="center")
            bb = tmp.get_window_extent(renderer)
            sizes[i] = [bb.width + 2 * pad_px, bb.height + 2 * pad_px]
            tmp.remove()
        fig.canvas.draw()
        trans = ax.transData
        anchors = trans.transform(np.column_stack([xs, ys])).astype(float)
        ab = ax.get_window_extent(renderer)
        placed = [(px - 3, px + 3, py - 3, py + 3) for px, py in anchors]
        angles = np.deg2rad([90, 270, 45, 135, 315, 225, 0, 180])
        final = np.zeros((len(labels), 2))

        def hit(cx, cy, w, h):
            x0, x1, y0, y1 = cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2
            for bx0, bx1, by0, by1 in placed:
                if not (x1 <= bx0 or bx1 <= x0 or y1 <= by0 or by1 <= y0):
                    return True
            return False

        for i in range(len(labels)):
            ax_, ay_ = anchors[i]
            w, h = sizes[i]
            done = False
            for rstep in range(24):
                rad = h * 0.9 + rstep * max(h + 4, 14)
                for a in angles:
                    cx = min(max(ax_ + rad * np.cos(a), ab.x0 + w / 2), ab.x1 - w / 2)
                    cy = min(max(ay_ + rad * np.sin(a), ab.y0 + h / 2), ab.y1 - h / 2)
                    if not hit(cx, cy, w, h):
                        final[i] = [cx, cy]
                        placed.append((cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2))
                        done = True
                        break
                if done:
                    break
            if not done:
                final[i] = [ax_, ay_]
        data_pos = trans.inverted().transform(final)
        for i, lab in enumerate(labels):
            ax.annotate(lab, xy=(xs[i], ys[i]), xytext=(data_pos[i, 0], data_pos[i, 1]),
                        textcoords="data", fontsize=fontsize, ha="center", va="center",
                        arrowprops=dict(arrowstyle="-", lw=0.35, color=color, shrinkA=1, shrinkB=1))
    except Exception:
        for x, y, lab in zip(xs, ys, labels):
            ax.annotate(lab, (x, y), fontsize=fontsize)


def plot_receptor_modules(module_df: pd.DataFrame, out_png: Path, title: str, top_n: int) -> None:
    if module_df.empty:
        return
    d = module_df.head(int(top_n)).copy()[::-1]
    colors = ["#e74c3c" if s == "emergent" else ("#777777" if s == "bridge" else "#7fb3d5") for s in d["module_status"]]
    labels = [f"M{m} ({s})\n{str(r)[:55]}" for m, s, r in zip(d["module"], d["module_status"], d["receptors"])]
    plt.figure(figsize=(9.5, max(4.0, 0.45 * len(d))))
    plt.barh(range(len(d)), d["module_receptor_score"], color=colors, alpha=0.85)
    plt.yticks(range(len(d)), labels, fontsize=7)
    plt.xlabel("receptor-module exposure score")
    plt.title(title, fontsize=10)
    plt.tight_layout()
    plt.savefig(out_png, dpi=160)
    plt.close()


def plot_target_scatter(
    targets: pd.DataFrame,
    out_png: Path,
    title: str,
    top_label: int,
    min_receptor_exposure: float = 0.20,
    min_bridge_path: float = 0.60,
    top_quadrant: int = 40,
) -> None:
    if targets.empty:
        return

    d = targets.copy()
    d["_scatter_x"] = d["receptor_exposure_norm"].astype(float)
    d["_scatter_y"] = d["module_bridge_norm"].astype(float) + d["receptor_path_norm"].astype(float)

    x = d["_scatter_x"]
    y = d["_scatter_y"]
    c = d["final_disruption_score"]
    sizes = 25 + 120 * pos_norm(d["node_removal_drop"] + d["local_module_keystone"])

    plt.figure(figsize=(7.8, 6.4))
    sc = plt.scatter(x, y, c=c, s=sizes, alpha=0.8, edgecolor="none", cmap="viridis")
    plt.colorbar(sc, label="final disruption score", shrink=0.75)

    # dashed guide lines for the labelled quadrant
    ax = plt.gca()
    ax.axvline(float(min_receptor_exposure), ls="--", lw=0.7, color="0.65")
    ax.axhline(float(min_bridge_path), ls="--", lw=0.7, color="0.65")

    # label top final-score targets plus all upper-right / upper-middle candidates
    top = d.head(int(top_label)).copy()

    quadrant = d[
        (d["_scatter_x"] >= float(min_receptor_exposure)) &
        (d["_scatter_y"] >= float(min_bridge_path))
    ].copy()

    quadrant = quadrant.sort_values(
        ["_scatter_y", "_scatter_x", "final_disruption_score"],
        ascending=False
    ).head(int(top_quadrant))

    lab = (
        pd.concat([top, quadrant], ignore_index=True)
        .drop_duplicates(subset=["node"])
        .sort_values(["_scatter_y", "_scatter_x", "final_disruption_score"], ascending=False)
    )

    repel_labels(ax, lab["_scatter_x"], lab["_scatter_y"], lab["node"])

    plt.xlabel("receptor exposure from disease-enriched CCC receptors")
    plt.ylabel("module bridge + receptor path score")
    plt.title(title, fontsize=10)
    plt.tight_layout()
    plt.savefig(out_png, dpi=160)
    plt.close()


def build_path_subgraph(G: nx.Graph, receptor_nodes: List[str], target_nodes: List[str], max_path_len: int,
                        max_nodes: int) -> Tuple[Set[str], Set[Tuple[str, str]], Dict[str, List[str]]]:
    H = distance_graph(G)
    nodes: Set[str] = set()
    edges: Set[Tuple[str, str]] = set()
    paths_by_target: Dict[str, List[str]] = defaultdict(list)
    for t in target_nodes:
        best = []
        for r in receptor_nodes:
            if r not in H or t not in H or r == t:
                continue
            try:
                p = nx.shortest_path(H, r, t, weight="distance")
            except Exception:
                continue
            if len(p) - 1 <= int(max_path_len):
                best.append(p)
        best = sorted(best, key=len)[:3]
        for p in best:
            nodes.update(p)
            paths_by_target[t].append("->".join(p))
            for a, b in zip(p[:-1], p[1:]):
                edges.add(tuple(sorted((a, b))))
        if len(nodes) > max_nodes:
            break
    return nodes, edges, paths_by_target


def draw_network_plot(G: nx.Graph, rec: NetRecord, receptor_nodes: List[str], targets: pd.DataFrame,
                      out_png: Path, out_nodes_csv: Path, out_edges_csv: Path,
                      title: str, max_path_len: int, max_nodes: int,
                      label_mode: str = "key", label_degree: int = 3,
                      label_top_intermediates: int = 0) -> None:
    if targets.empty or not receptor_nodes:
        return
    target_nodes = [n for n in targets["node"].head(25).astype(str).tolist() if n in G]
    nodes, edges, paths = build_path_subgraph(G, receptor_nodes, target_nodes, max_path_len, max_nodes)
    if not nodes:
        return
    for t in target_nodes[:8]:
        if len(nodes) >= max_nodes:
            break
        tm = rec.partition.get(t, "_bridge")
        for nb in G.neighbors(t):
            if len(nodes) >= max_nodes:
                break
            if rec.partition.get(nb, "_bridge") == tm:
                nodes.add(nb)
                edges.add(tuple(sorted((t, nb))))
    SG = nx.Graph()
    for n in nodes:
        SG.add_node(n)
    for a, b in edges:
        if a in G and b in G and G.has_edge(a, b):
            SG.add_edge(a, b, weight=G[a][b].get("weight", 1.0))

    if SG.number_of_nodes() == 0:
        return

    pos = nx.spring_layout(SG, seed=42, weight="weight", k=0.8 / math.sqrt(max(1, SG.number_of_nodes())))
    target_set = set(target_nodes)
    receptor_set = set(receptor_nodes)
    candidate_label_set = set(target_nodes)

    node_rows = []
    for n in SG.nodes():
        role = "target" if n in target_set else ("receptor" if n in receptor_set else "intermediate")
        node_rows.append({
            "node": n,
            "role": role,
            "module": rec.partition.get(n, "_bridge"),
            "degree_in_plot": SG.degree(n),
            "target_score": float(targets.set_index("node")["final_disruption_score"].get(n, np.nan)) if n in target_set else np.nan,
            "example_paths": ";".join(paths.get(n, [])),
        })
    pd.DataFrame(node_rows).to_csv(out_nodes_csv, index=False)
    edge_rows = []
    for a, b, d in SG.edges(data=True):
        edge_rows.append({"source": a, "target": b, "weight": d.get("weight", 1.0), "type": "intracellular"})
    pd.DataFrame(edge_rows).to_csv(out_edges_csv, index=False)

    plt.figure(figsize=(11, 9))
    ax = plt.gca()
    ax.axis("off")
    nx.draw_networkx_edges(SG, pos, width=[0.6 + 1.5 * min(1.0, float(SG[a][b].get("weight", 1.0))) for a, b in SG.edges()],
                           alpha=0.45, edge_color="#999999", ax=ax)

    groups = {
        "intermediate": [n for n in SG.nodes() if n not in receptor_set and n not in target_set],
        "receptor": [n for n in SG.nodes() if n in receptor_set],
        "target": [n for n in SG.nodes() if n in target_set],
    }
    nx.draw_networkx_nodes(SG, pos, nodelist=groups["intermediate"], node_size=90, node_color="#cfd3d6", edgecolors="white", linewidths=0.4, ax=ax)
    nx.draw_networkx_nodes(SG, pos, nodelist=groups["receptor"], node_size=260, node_color="#f39c12", node_shape="s", edgecolors="black", linewidths=0.6, ax=ax)
    score_map = targets.set_index("node")["final_disruption_score"].to_dict()
    t_sizes = [250 + 450 * score_map.get(n, 0.0) / max(1e-9, targets["final_disruption_score"].max()) for n in groups["target"]]
    nx.draw_networkx_nodes(SG, pos, nodelist=groups["target"], node_size=t_sizes, node_color="#e74c3c", node_shape="D", edgecolors="black", linewidths=0.6, ax=ax)

    if label_mode == "all":
        labels = {n: n for n in SG.nodes()}
        font_size = 5
    elif label_mode == "none":
        labels = {}
        font_size = 7
    else:
        labels = {n: n for n in SG.nodes()
                  if n in receptor_set or n in candidate_label_set or SG.degree(n) >= int(label_degree)}
        if int(label_top_intermediates) > 0:
            target_index = targets.set_index("node")
            inter = [n for n in SG.nodes() if n not in receptor_set and n not in target_set]
            def _inter_score(n):
                if n in target_index.index:
                    return float(target_index.at[n, "final_disruption_score"])
                return float(SG.degree(n))
            for n in sorted(inter, key=_inter_score, reverse=True)[:int(label_top_intermediates)]:
                labels[n] = n
        font_size = 7
    if labels:
        nx.draw_networkx_labels(SG, pos, labels=labels, font_size=font_size, ax=ax)
    ax.set_title(title, fontsize=11)
    handles = [
        Line2D([0], [0], marker="s", ls="", color="#f39c12", markeredgecolor="black", label="disease-enriched receptor"),
        Line2D([0], [0], marker="D", ls="", color="#e74c3c", markeredgecolor="black", label="candidate disruptor"),
        Line2D([0], [0], marker="o", ls="", color="#cfd3d6", markeredgecolor="white", label="path/intermediate"),
    ]
    ax.legend(handles=handles, fontsize=8, loc="best", frameon=True)
    plt.tight_layout()
    plt.savefig(out_png, dpi=180)
    plt.close()


def draw_single_target_network(G: nx.Graph, rec: NetRecord, receptor_nodes: List[str], target: str,
                               out_png: Path, title: str, max_path_len: int, max_nodes: int,
                               label_mode: str = "key", label_degree: int = 3) -> None:
    if target not in G or not receptor_nodes:
        return
    nodes, edges, _ = build_path_subgraph(G, receptor_nodes, [target], max_path_len, max_nodes)
    if not nodes:
        return
    tm = rec.partition.get(target, "_bridge")
    for nb in G.neighbors(target):
        if len(nodes) >= max_nodes:
            break
        if rec.partition.get(nb, "_bridge") == tm:
            nodes.add(nb)
            edges.add(tuple(sorted((target, nb))))
    SG = nx.Graph()
    SG.add_nodes_from(nodes)
    for a, b in edges:
        if G.has_edge(a, b):
            SG.add_edge(a, b, weight=G[a][b].get("weight", 1.0))
    if SG.number_of_nodes() == 0:
        return
    pos = nx.spring_layout(SG, seed=42, weight="weight")
    receptor_set = set(receptor_nodes)
    plt.figure(figsize=(8.5, 7.0))
    ax = plt.gca()
    ax.axis("off")
    nx.draw_networkx_edges(SG, pos, alpha=0.5, edge_color="#999999", ax=ax)
    nx.draw_networkx_nodes(SG, pos, nodelist=[n for n in SG.nodes() if n not in receptor_set and n != target],
                           node_size=100, node_color="#cfd3d6", edgecolors="white", linewidths=0.4, ax=ax)
    nx.draw_networkx_nodes(SG, pos, nodelist=[n for n in SG.nodes() if n in receptor_set],
                           node_size=260, node_color="#f39c12", node_shape="s", edgecolors="black", linewidths=0.6, ax=ax)
    nx.draw_networkx_nodes(SG, pos, nodelist=[target], node_size=420, node_color="#e74c3c", node_shape="D", edgecolors="black", linewidths=0.7, ax=ax)
    if label_mode == "all":
        labels = {n: n for n in SG.nodes()}
        font_size = 6
    elif label_mode == "none":
        labels = {}
        font_size = 7
    else:
        labels = {n: n for n in SG.nodes() if n in receptor_set or n == target or SG.degree(n) >= int(label_degree)}
        font_size = 7
    if labels:
        nx.draw_networkx_labels(SG, pos, labels=labels, font_size=font_size, ax=ax)
    ax.set_title(title, fontsize=10)
    handles = [
        Line2D([0], [0], marker="s", ls="", color="#f39c12", markeredgecolor="black", label="disease-enriched receptor"),
        Line2D([0], [0], marker="D", ls="", color="#e74c3c", markeredgecolor="black", label="candidate disruptor"),
        Line2D([0], [0], marker="o", ls="", color="#cfd3d6", markeredgecolor="white", label="path/intermediate"),
    ]
    ax.legend(handles=handles, fontsize=8, loc="best", frameon=True)
    plt.tight_layout()
    plt.savefig(out_png, dpi=180)
    plt.close()


# ------------------- microenvironment signalling backbone -------------------
# Senders -> ligands -> kept disease-enriched receptors -> minimal intracellular
# path -> candidate targets. Receptors are exactly the receptors this script keeps
# (rec_tab); targets are the top candidate disruptors for the context.
CELL_COLORS = {
    "Ventr_CM": "#2775C1", "Act_FB": "#E8872A", "Macrophage": "#83078C",
    "Art_EC": "#C03A3A", "FB": "#8B5CF6", "SMC": "#333333", "T_Cell": "#06B6D4",
    "NC": "#84CC16", "PC": "#64748B", "Cap_EC": "#10B981", "Monocyte": "#8B4513",
    "Adipocyte": "#FFE119", "Mast_Cell": "#FF1493", "NK": "#800000",
    "Endocardial_EC": "#000075", "Lymphatic_EC": "#008080", "Ven_EC": "#0B1FD9",
    "B_Cell": "#000000", "B_cell": "#000000", "Epicardial_EC": "#F032E6",
    "Epicardial_Cell": "#F032E6",
}
_CELL_FALLBACK = ["#e6194b", "#3cb44b", "#4363d8", "#f58231", "#911eb4", "#42d4f4"]


def cell_color(name: str) -> str:
    if name in CELL_COLORS:
        return CELL_COLORS[name]
    return _CELL_FALLBACK[abs(hash(name)) % len(_CELL_FALLBACK)]


def top_lr_for_receptor(ccc_df, target_ct, cond, receptor, n=2) -> List[tuple]:
    """Top (ligand, sender, flow) feeding `receptor` on `target_ct` in `cond`."""
    sub = ccc_df[(ccc_df["target"] == target_ct) & (ccc_df["condition"] == cond)
                 & (ccc_df["receptor"] == receptor)]
    if sub.empty:
        return []
    g = (sub.groupby(["ligand", "source"])["flow_value"].sum().reset_index()
         .sort_values("flow_value", ascending=False).head(n))
    return list(zip(g["ligand"], g["source"], g["flow_value"]))


def minimal_backbone(G: nx.Graph, receptors: Set[str], targets: List[str],
                     max_hops: int) -> Optional[dict]:
    """Union of shortest paths from the nearest receptor to each target.
    Edge distance = 1/weight (stronger phuego edge -> shorter)."""
    H = nx.Graph()
    for u, v, d in G.edges(data=True):
        w = float(d.get("weight", 1.0)) or 1.0
        H.add_edge(u, v, distance=1.0 / max(w, 1e-6))
    recs = {r for r in receptors if r in H}
    tgts = [t for t in targets if t in H]
    if not recs or not tgts:
        return None
    try:
        _, paths = nx.multi_source_dijkstra(H, recs, weight="distance")
    except Exception:
        return None
    nodes: Set[str] = set()
    edges: Set[tuple] = set()
    used: Dict[str, list] = {}
    unreached: List[str] = []
    for t in tgts:
        p = paths.get(t)
        if not p or (max_hops and (len(p) - 1) > max_hops):
            unreached.append(t)
            continue
        used[t] = p
        nodes.update(p)
        for a, b in zip(p[:-1], p[1:]):
            edges.add((a, b))
    if not nodes:
        return None
    entry = {p[0] for p in used.values()}
    return {"nodes": nodes, "edges": edges, "paths": used,
            "entry": entry, "reached": set(used), "unreached": unreached}


def _layer_positions(nodes, bb_edges, entry) -> Dict[str, Tuple[float, float]]:
    """Left->right layered layout: receptors at x=0, intermediates by BFS depth,
    barycenter ordering. Every node gets a position, even isolated ones."""
    from collections import deque
    B = nx.Graph()
    B.add_nodes_from(nodes)
    B.add_edges_from(bb_edges)
    seeds = [n for n in entry if n in B]
    if not seeds and B.number_of_nodes():
        seeds = sorted(B.nodes())[:1]
    stage = {n: 0 for n in seeds}
    q = deque(seeds)
    while q:
        n = q.popleft()
        for nb in B.neighbors(n):
            if nb not in stage:
                stage[nb] = stage[n] + 1
                q.append(nb)
    for n in B.nodes():
        stage.setdefault(n, 0)
    cols: Dict[int, List[str]] = defaultdict(list)
    for n, s in stage.items():
        cols[s].append(n)
    pos: Dict[str, Tuple[float, float]] = {}
    ys: Dict[str, float] = {}
    for s in sorted(cols):
        col = cols[s]
        if s == 0:
            col = sorted(col)
        else:
            def bc(n):
                v = [ys[m] for m in B.neighbors(n) if m in ys]
                return float(np.mean(v)) if v else 0.5
            col = sorted(col, key=bc)
        k = len(col)
        col_y = [0.5] if k == 1 else list(np.linspace(0.05, 0.95, k))
        for n, y in zip(col, col_y):
            ys[n] = y
            pos[n] = (float(s), y)
    return pos


def draw_microenv_backbone(rec: NetRecord, ccc_df: pd.DataFrame, ccc_ct: str, cond: str,
                           reference: str, rec_tab: pd.DataFrame, targets: pd.DataFrame,
                           out_png: Path, out_nodes_csv: Path, out_edges_csv: Path,
                           top_targets: int = 15, max_path_len: int = 6, max_lig: int = 2) -> None:
    """Backbone figure driven by THIS script's kept receptors and candidate targets."""
    G = rec.G
    if rec_tab.empty or targets.empty:
        return
    # kept disease-enriched receptors -> network nodes, with node->receptor-name map
    node_to_recnames: Dict[str, List[str]] = defaultdict(list)
    rec_nodes: Set[str] = set()
    for _, r in rec_tab.iterrows():
        rname = str(r["receptor"])
        for n in str(r.get("network_nodes", "")).split(";"):
            if n:
                rec_nodes.add(n)
                node_to_recnames[n].append(rname)
    tgt_scores = dict(zip(targets["node"].astype(str),
                          targets["final_disruption_score"].astype(float)))
    tgt_list = [t for t in targets.head(int(top_targets))["node"].astype(str) if t in G]
    bb = minimal_backbone(G, rec_nodes, tgt_list, max_path_len)
    if bb is None:
        print(f"  [backbone] {ccc_ct} | {cond}: no receptor->target backbone")
        return

    # ligand layer only for receptors that became entry points
    lig_layer = []
    for enode in bb["entry"]:
        for rname in node_to_recnames.get(enode, [enode]):
            for ligand, sender, flow in top_lr_for_receptor(ccc_df, ccc_ct, cond, rname, max_lig):
                lig_layer.append((sender, ligand, enode, flow))

    pos = _layer_positions(bb["nodes"], bb["edges"], bb["entry"])
    if not pos:
        return
    entry = bb["entry"]
    reached = bb["reached"]
    inter = set(pos) - entry - reached
    tgt_color = "#e74c3c"

    lig_pos: Dict[str, Tuple[float, float]] = {}
    snd_pos: Dict[str, Tuple[float, float]] = {}
    lig_meta: Dict[str, tuple] = {}
    by_rec: Dict[str, List[tuple]] = defaultdict(list)
    for sender, ligand, rnode, flow in lig_layer:
        by_rec[rnode].append((sender, ligand, flow))
    for rnode, items in by_rec.items():
        ry = pos.get(rnode, (0, 0.5))[1]
        # Key ligand AND sender nodes by (sender, ligand, rnode) so the same ligand
        # arriving from several senders does not collide (which previously dropped
        # edges and left orphan sender dots). Spread widens with more items.
        spread = min(0.05 + 0.03 * (len(items) - 1), 0.13)
        offs = np.linspace(-spread, spread, len(items)) if len(items) > 1 else [0.0]
        for (sender, ligand, flow), off in zip(items, offs):
            lid = f"LIG::{sender}::{ligand}::{rnode}"
            lig_pos[lid] = (-1.0, min(max(ry + off, 0.02), 0.98))
            lig_meta[lid] = (sender, ligand, rnode, flow)
            sid = f"CELL::{sender}::{ligand}::{rnode}"
            snd_pos[sid] = (-2.0, min(max(ry + off, 0.02), 0.98))

    xs_all = [p[0] for p in pos.values()] + [-1.0, -2.0]
    xmax = max(xs_all)
    fig_w = max(7.0, 2.0 * (xmax + 2) + 2)
    fig_h = max(5.0, 0.5 * max(len(set(round(p[1], 3) for p in pos.values())), 6))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.axis("off")

    def edge(p0, p1, color, lw, alpha, style="-|>"):
        ax.annotate("", xy=p1, xytext=p0,
                    arrowprops=dict(arrowstyle=style, color=color, lw=lw,
                                    alpha=alpha, shrinkA=7, shrinkB=7))

    for a, b in bb["edges"]:
        if a in pos and b in pos:
            w = G[a][b].get("weight", 1.0) if G.has_edge(a, b) else 1.0
            edge(pos[a], pos[b], "#9aa0a6", 0.8 + 1.6 * min(w, 1.0), 0.7)
    for lid, (sender, ligand, rnode, flow) in lig_meta.items():
        if rnode in pos:
            edge(lig_pos[lid], pos[rnode], cell_color(sender), 1.4, 0.8)
        sid = f"CELL::{sender}::{ligand}::{rnode}"
        if sid in snd_pos:
            edge(snd_pos[sid], lig_pos[lid], cell_color(sender), 1.0, 0.5, style="-")

    def scatter(ns, posd, marker, color, size, ec="white"):
        ns = [n for n in ns if n in posd]
        if not ns:
            return
        xs = [posd[n][0] for n in ns]
        ys = [posd[n][1] for n in ns]
        cols = color(ns) if callable(color) else [color] * len(ns)
        ax.scatter(xs, ys, marker=marker, s=size, c=cols, edgecolors=ec, linewidths=0.6, zorder=4)

    scatter(list(inter), pos, "o", "#c7ccd1", 90)
    scatter(list(entry), pos, "s", "#E8872A", 150)
    scatter(list(reached), pos, "o", tgt_color, 240)
    scatter(list(lig_pos), lig_pos, "D", "#2ca02c", 70)
    scatter(list(snd_pos), snd_pos, "o",
            lambda ns: [cell_color(n.split("::")[1]) for n in ns], 120)

    for n in inter:
        if n in pos:
            ax.text(pos[n][0], pos[n][1] + 0.018, n, ha="center", va="bottom", fontsize=6.5, color="#444")
    for n in entry:
        if n in pos:
            ax.text(pos[n][0], pos[n][1] + 0.022, n, ha="center", va="bottom",
                    fontsize=7.5, color="#b35900", fontweight="bold")
    for n in reached:
        if n in pos:
            ax.text(pos[n][0] + 0.05, pos[n][1], n, ha="left", va="center",
                    fontsize=8.5, color=tgt_color, fontweight="bold")
    seen_snd = set()
    for lid, (sender, ligand, rnode, flow) in lig_meta.items():
        ax.text(lig_pos[lid][0], lig_pos[lid][1] + 0.016, ligand, ha="center",
                va="bottom", fontsize=6.5, color="#1d6f1d")
        sid = f"CELL::{sender}::{ligand}::{rnode}"
        if sid in snd_pos and sid not in seen_snd:
            ax.text(snd_pos[sid][0] - 0.05, snd_pos[sid][1], sender, ha="right",
                    va="center", fontsize=7, color=cell_color(sender))
            seen_snd.add(sid)

    ax.text(-2.0, 1.02, "senders", ha="center", fontsize=8, color="#666")
    ax.text(-1.0, 1.02, "ligands", ha="center", fontsize=8, color="#666")
    ax.text(0.0, 1.02, "receptors", ha="center", fontsize=8, color="#666")
    ax.text(xmax, 1.02, "candidate targets", ha="center", fontsize=8, color=tgt_color)
    legend_handles = [
        Line2D([0], [0], marker="o", ls="", color="#7f7f7f", markeredgecolor="white",
               markersize=9, label="sender (colour = cell type)"),
        Line2D([0], [0], marker="D", ls="", color="#2ca02c", markeredgecolor="white",
               markersize=8, label="ligand"),
        Line2D([0], [0], marker="s", ls="", color="#E8872A", markeredgecolor="white",
               markersize=9, label="disease-enriched receptor"),
        Line2D([0], [0], marker="o", ls="", color="#c7ccd1", markeredgecolor="white",
               markersize=9, label="signalling intermediate"),
        Line2D([0], [0], marker="o", ls="", color=tgt_color, markeredgecolor="white",
               markersize=10, label="candidate target"),
    ]
    ax.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.13),
              ncol=5, frameon=False, fontsize=8, handletextpad=0.3, columnspacing=1.3)
    ax.set_xlim(-2.7, xmax + 0.9)
    ax.set_ylim(-0.03, 1.07)
    ax.set_title(f"Microenvironment -> {ccc_ct} backbone to candidate targets | {cond} vs {reference}",
                 fontsize=10)
    plt.tight_layout()
    plt.savefig(out_png, dpi=160, bbox_inches="tight")
    plt.close()

    # tables for Cytoscape
    roles = {n: ("receptor" if n in entry else "target" if n in reached else "intermediate")
             for n in bb["nodes"]}
    node_rows = [{"node": n, "role": roles[n], "target_score": tgt_scores.get(n, np.nan)}
                 for n in bb["nodes"]]
    for sender, ligand, enode, flow in lig_layer:
        node_rows.append({"node": ligand, "role": "ligand", "sender": sender,
                          "ccc_flow": flow, "into_receptor": enode})
    pd.DataFrame(node_rows).to_csv(out_nodes_csv, index=False)
    edge_rows = [{"source": a, "target": b, "type": "intracellular",
                  "weight": G[a][b].get("weight", 1.0)} for a, b in bb["edges"]]
    for sender, ligand, enode, flow in lig_layer:
        edge_rows.append({"source": ligand, "target": enode, "type": "ligand_receptor", "weight": flow})
        edge_rows.append({"source": sender, "target": ligand, "type": "sender_ligand", "weight": flow})
    pd.DataFrame(edge_rows).to_csv(out_edges_csv, index=False)
    print(f"  [backbone] {ccc_ct} | {cond}: {len(reached)}/{len(tgt_list)} targets reached, "
          f"{len(bb['nodes'])} nodes, {len(bb['unreached'])} unreached")


# ----------------------------- main processing -----------------------------
def load_penalty_genes(path: Optional[str], use_default: bool) -> Set[str]:
    genes = set(DEFAULT_ADAPTIVE_PENALTY_GENES) if use_default else set()
    if path:
        p = Path(path)
        if p.exists() and p.stat().st_size > 0:
            try:
                if p.suffix.lower() in {".csv", ".tsv", ".txt"}:
                    sep = "\t" if p.suffix.lower() == ".tsv" else None
                    df = pd.read_csv(p, sep=sep, engine="python")
                    if df.shape[1] == 1:
                        vals = df.iloc[:, 0].astype(str).tolist()
                    else:
                        col = _find_col(df, ["gene", "symbol", "node", "target"]) or df.columns[0]
                        vals = df[col].astype(str).tolist()
                    genes.update(norm_gene(x) for x in vals if str(x).strip())
            except Exception:
                with open(p) as fh:
                    genes.update(norm_gene(line.strip().split()[0]) for line in fh if line.strip())
    return genes


def process_context(key: Tuple[str, str, str], recs: Dict[str, NetRecord], ccc_df: pd.DataFrame,
                    args, penalty_genes: Set[str], out_base: Path, fig_base: Path,
                    global_receptors: List[dict], global_modules: List[dict], global_targets: List[dict], manifest: List[dict]) -> None:
    ct, scope, kde = key
    if args.reference not in recs:
        manifest.append({"cell_type": ct, "scope": scope, "kde": kde, "status": "missing_reference"})
        return
    ccc_ct = match_ccc_ct(ct, set(ccc_df["target"].unique()))
    if ccc_ct is None:
        manifest.append({"cell_type": ct, "scope": scope, "kde": kde, "status": "no_matching_ccc_target"})
        return

    sub_out = out_base / sanitize(ct) / scope / kde
    sub_fig = fig_base / sanitize(ct) / scope / kde
    safe_mkdir(sub_out)
    safe_mkdir(sub_fig)

    ref = recs[args.reference]
    metrics_ref = per_node_metrics(ref)

    for cond, dz in sorted(recs.items()):
        if cond == args.reference:
            continue
        print(f"[CTX] {ct} | {scope} | {kde} | {cond} vs {args.reference}")
        module_match, emergent, lost, matched = match_modules(ref, dz, args.jaccard_thr)
        module_match.to_csv(sub_out / f"module_matching_{sanitize(cond)}_vs_{sanitize(args.reference)}.csv", index=False)
        metrics_dz = per_node_metrics(dz)

        rec_tab = summarize_receptors(
            ccc_df, ccc_ct, cond, args.reference, dz.G,
            min_flow=args.min_receptor_flow,
            min_log2fc=args.min_receptor_log2fc,
            min_delta_pct=args.min_receptor_delta_pct,
            top_receptors=args.top_receptors,
            min_flow_pct=args.min_receptor_flow_pct,
            pseudocount=args.receptor_flow_pseudocount,
        )
        if rec_tab.empty:
            print("  [skip] no disease-enriched receptors mapped to network")
            manifest.append({"cell_type": ct, "scope": scope, "kde": kde, "condition": cond, "status": "no_receptors"})
            continue
        print(f"  [receptors] pseudocount={rec_tab.attrs.get('pseudocount', float('nan')):.4g} "
              f"flow_floor={rec_tab.attrs.get('flow_floor', float('nan')):.4g} "
              f"kept {len(rec_tab)}/{rec_tab.attrs.get('n_before_floor', len(rec_tab))} receptors")
        rec_tab.insert(0, "cell_type", ct)
        rec_tab.insert(1, "ccc_cell_type", ccc_ct)
        rec_tab.insert(2, "scope", scope)
        rec_tab.insert(3, "kde", kde)
        rec_tab.insert(4, "condition", cond)
        rec_tab.to_csv(sub_out / f"disease_enriched_receptors_{sanitize(cond)}.csv", index=False)
        global_receptors.extend(rec_tab.to_dict("records"))

        rweights, node_to_rec, receptor_info = receptor_node_weights(rec_tab)
        ppr = weighted_pagerank_from_receptors(dz.G, rweights, args.pagerank_alpha)
        module_df, receptor_modules, module_scores = compute_receptor_modules(
            dz, rec_tab, emergent, args.module_hops, ppr
        )
        if module_df.empty:
            print("  [skip] no receptor-associated modules")
            manifest.append({"cell_type": ct, "scope": scope, "kde": kde, "condition": cond, "status": "no_modules"})
            continue
        n_scored = int((module_df["module_receptor_score"] > 0).sum())
        n_total = len(dz.modules)
        frac = (100.0 * n_scored / n_total) if n_total else 0.0
        print(f"  [modules] {n_scored}/{n_total} modules receptor-associated "
              f"({frac:.0f}%, hops={args.module_hops}); using top {min(args.max_modules, n_scored)}")
        module_df.insert(0, "cell_type", ct)
        module_df.insert(1, "ccc_cell_type", ccc_ct)
        module_df.insert(2, "scope", scope)
        module_df.insert(3, "kde", kde)
        module_df.insert(4, "condition", cond)
        module_df.to_csv(sub_out / f"receptor_module_summary_{sanitize(cond)}.csv", index=False)
        global_modules.extend(module_df.to_dict("records"))
        plot_receptor_modules(module_df, sub_fig / f"receptor_modules_{sanitize(cond)}.png",
                              title=f"Disease-enriched receptor modules | {ct} | {cond} vs {args.reference}",
                              top_n=args.plot_top_modules)

        all_receiver_receptor_nodes = ccc_receptor_nodes_for_context(
            ccc_df, ccc_ct, [cond, args.reference], dz.G
        )
        targets = compute_targets(
            dz, ref, rec_tab, module_df, module_scores, emergent, ppr,
            metrics_dz, metrics_ref, penalty_genes, args,
            all_receiver_receptor_nodes=all_receiver_receptor_nodes,
        )
        if targets.empty:
            print("  [skip] no candidate targets")
            manifest.append({"cell_type": ct, "scope": scope, "kde": kde, "condition": cond, "status": "no_targets"})
            continue
        targets.to_csv(sub_out / f"ccc_guided_module_gate_targets_{sanitize(cond)}_vs_{sanitize(args.reference)}.csv", index=False)
        global_targets.extend(targets.to_dict("records"))
        plot_target_scatter(
            targets=targets,
            out_png=sub_fig / f"target_scatter_{sanitize(cond)}.png",
            title=f"CCC-guided receptor-module targets | {ct} | {cond} vs {args.reference}",
            top_label=args.plot_top_targets,
            min_receptor_exposure=args.scatter_label_min_receptor_exposure,
            min_bridge_path=args.scatter_label_min_bridge_path,
            top_quadrant=args.scatter_label_top_quadrant,
        )

        receptor_nodes = list(rweights)
        draw_network_plot(
            dz.G, dz, receptor_nodes, targets.head(args.network_top_targets),
            sub_fig / f"context_network_{sanitize(cond)}.png",
            sub_out / f"context_network_{sanitize(cond)}_nodes.csv",
            sub_out / f"context_network_{sanitize(cond)}_edges.csv",
            title=f"Disease receptor modules and candidate disruptors | {ct} | {cond}",
            max_path_len=args.plot_max_path_len,
            max_nodes=args.plot_max_nodes,
            label_mode=args.context_label_mode,
            label_degree=args.context_label_degree,
            label_top_intermediates=args.label_top_intermediates,
        )
        if not args.no_backbone:
            draw_microenv_backbone(
                dz, ccc_df, ccc_ct, cond, args.reference, rec_tab, targets,
                sub_fig / f"microenv_backbone_{sanitize(cond)}.png",
                sub_out / f"microenv_backbone_{sanitize(cond)}_nodes.csv",
                sub_out / f"microenv_backbone_{sanitize(cond)}_edges.csv",
                top_targets=args.backbone_top_targets,
                max_path_len=args.backbone_max_path_len,
                max_lig=args.backbone_max_ligands,
            )
        for gene in targets.head(args.per_target_networks)["node"].astype(str):
            draw_single_target_network(
                dz.G, dz, receptor_nodes, gene,
                sub_fig / f"target_network_{sanitize(cond)}_{sanitize(gene)}.png",
                title=f"{gene}: receptors to module gate | {ct} | {cond}",
                max_path_len=args.plot_max_path_len,
                max_nodes=args.per_target_max_nodes,
                label_mode=args.target_label_mode,
                label_degree=args.context_label_degree,
            )
        manifest.append({
            "cell_type": ct, "ccc_cell_type": ccc_ct, "scope": scope, "kde": kde,
            "condition": cond, "status": "ok", "n_receptors": len(rec_tab),
            "n_receptor_modules": len(module_df), "n_targets": len(targets),
            "top_target": str(targets.iloc[0]["node"]),
            "top_score": float(targets.iloc[0]["final_disruption_score"]),
        })


def build_consensus(targets: pd.DataFrame) -> pd.DataFrame:
    if targets.empty:
        return pd.DataFrame()
    agg = (targets.groupby("node")
           .agg(n_contexts=("final_disruption_score", "size"),
                mean_score=("final_disruption_score", "mean"),
                max_score=("final_disruption_score", "max"),
                mean_receptor_exposure=("receptor_exposure_norm", "mean"),
                mean_module_bridge=("module_bridge_norm", "mean"),
                mean_receptor_path=("receptor_path_norm", "mean"),
                mean_removal_drop=("node_removal_drop", "mean"),
                n_cell_types=("cell_type", "nunique"),
                n_conditions=("condition", "nunique"),
                cell_types=("cell_type", lambda s: ";".join(sorted(set(map(str, s))))),
                conditions=("condition", lambda s: ";".join(sorted(set(map(str, s))))),
                modules=("primary_module", lambda s: ";".join(sorted(set(map(str, s))))),
                upstream_receptors=("upstream_receptors", lambda s: ";".join(sorted({x for v in s for x in str(v).split(";") if x}))),
                rationales=("rationale", lambda s: ";".join(sorted({x for v in s for x in str(v).split(";") if x}))))
           .reset_index()
           .sort_values(["n_conditions", "n_cell_types", "mean_score", "max_score"], ascending=False))
    return agg


# ----------------------------- CLI -----------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description="CCC-guided receptor-module disruptor target discovery")
    ap.add_argument("--net_dir", required=True, help="Root containing scphuEGO/phuEGO networks")
    ap.add_argument("--ccc_table", default="", help="Optional single cleaned CCC CSV table with condition/source/target/ligand/receptor/flow")
    ap.add_argument("--ccc_results", default="", help="CCC_results_v3 root containing <mode>/<condition_folder>/<ccc_subdir>/allLR edge files")
    ap.add_argument("--ccc_mode", default="global", help="CCC mode subfolder and filename token, usually global")
    ap.add_argument("--ccc_subdir", default="custom_layers_top20_receptors", help="Cleaned CCC subdir under each condition folder")
    ap.add_argument("--cond-folder", dest="cond_folder", action="append", metavar="COND=FOLDER",
                    default=None, help="Condition -> CCC results folder; repeatable, replaces the "
                                       "built-in COND_TO_FOLDER map (nf-cell2organoid)")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--fig_dir", required=True)
    ap.add_argument("--conditions", nargs="+", default=DEFAULT_CONDITIONS)
    ap.add_argument("--reference", default=DEFAULT_REFERENCE)
    ap.add_argument("--scopes", nargs="+", default=["global"])
    ap.add_argument("--kde_tags", nargs="*", default=None)
    ap.add_argument("--celltypes", nargs="*", default=None, help="Optional network cell_type keys to keep")
    ap.add_argument("--jaccard-thr", dest="jaccard_thr", type=float, default=0.25)

    # receptor enrichment
    ap.add_argument("--top_receptors", type=int, default=12, help="Disease-enriched receptors kept per context")
    ap.add_argument("--min_receptor_flow", type=float, default=0.0, help="Absolute floor on disease receptor flow")
    ap.add_argument("--min_receptor_flow_pct", type=float, default=25.0,
                    help="Percentile of positive disease receptor flow used as a data-driven floor (0 disables)")
    ap.add_argument("--receptor_flow_pseudocount", type=float, default=0.0,
                    help="Pseudocount for log2FC. 0 = auto (25th percentile of positive flows); set >0 to fix it")
    ap.add_argument("--min_receptor_log2fc", type=float, default=0.25)
    ap.add_argument("--min_receptor_delta_pct", type=float, default=0.25,
                    help="Minimum disease-reference percentage point gain, OR log2FC threshold")

    # module / network propagation
    ap.add_argument("--module_hops", type=int, default=2, help="Hops from receptor nodes used to assign receptor-associated modules")
    ap.add_argument("--max_hops", type=int, default=4, help="Candidate must be reachable from receptors within this many hops unless --keep_unreached_candidates")
    ap.add_argument("--max_path_len", type=int, default=5, help="Max receptor-to-module sink path length for path score")
    ap.add_argument("--pagerank_alpha", type=float, default=0.85)
    ap.add_argument("--max_modules", type=int, default=10, help="Top receptor-associated modules used for candidate target discovery")
    ap.add_argument("--sink_nodes_per_module", type=int, default=8)
    ap.add_argument("--max_module_size_for_fragmentation", type=int, default=250)
    ap.add_argument("--removal_top_n", type=int, default=80)
    ap.add_argument("--include_receptors_as_targets", action="store_true",
                    help="Allow selected disease-enriched receptor entry-point nodes to appear as candidate targets. Default: exclude them.")
    ap.add_argument("--exclude_all_ccc_receptors_as_targets", action="store_true",
                    help="Exclude every CCC receptor gene mapped in this receiver/context from candidate targets, not only the selected disease-enriched receptor entry points.")
    ap.add_argument("--keep_unreached_candidates", action="store_true")

    # score weights
    ap.add_argument("--w_receptor_exposure", type=float, default=0.22)
    ap.add_argument("--w_receptor_path", type=float, default=0.18)
    ap.add_argument("--w_module_bridge", type=float, default=0.22)
    ap.add_argument("--w_keystone", type=float, default=0.12)
    ap.add_argument("--w_multi_receptor", type=float, default=0.10)
    ap.add_argument("--w_module_receptor", type=float, default=0.10)
    ap.add_argument("--w_emergent", type=float, default=0.06)
    ap.add_argument("--w_nh_penalty", type=float, default=0.20)
    ap.add_argument("--w_adaptive_penalty", type=float, default=0.25)
    ap.add_argument("--w_removal_drop", type=float, default=0.15)
    ap.add_argument("--no_default_penalty_genes", action="store_true")
    ap.add_argument("--penalty_gene_file", default="")

    # plots
    ap.add_argument("--plot_top_modules", type=int, default=12)
    ap.add_argument("--plot_top_targets", type=int, default=15)
    ap.add_argument("--network_top_targets", type=int, default=12)
    ap.add_argument("--per_target_networks", type=int, default=5)
    ap.add_argument("--plot_max_path_len", type=int, default=5)
    ap.add_argument("--plot_max_nodes", type=int, default=90)
    ap.add_argument("--per_target_max_nodes", type=int, default=40)
    ap.add_argument("--context_label_mode", choices=["key", "all", "none"], default="key")
    ap.add_argument("--target_label_mode", choices=["key", "all", "none"], default="key")
    ap.add_argument("--context_label_degree", type=int, default=3)
    ap.add_argument("--label_top_intermediates", type=int, default=0)
    ap.add_argument("--scatter_label_min_receptor_exposure", type=float, default=0.20,
                help="Also label scatter genes with receptor_exposure_norm >= this value")
    ap.add_argument("--scatter_label_min_bridge_path", type=float, default=0.60,
                help="Also label scatter genes with module_bridge_norm + receptor_path_norm >= this value")
    ap.add_argument("--scatter_label_top_quadrant", type=int, default=40,
                help="Maximum additional high-exposure/high-bridge labels to add")               
    # microenvironment backbone plot
    ap.add_argument("--no_backbone", action="store_true", help="Disable the senders->ligands->receptors->targets backbone figure")
    ap.add_argument("--backbone_top_targets", type=int, default=15, help="Candidate targets shown as sinks in the backbone figure")
    ap.add_argument("--backbone_max_path_len", type=int, default=6, help="Max hops receptor->target in the backbone figure")
    ap.add_argument("--backbone_max_ligands", type=int, default=2, help="Top ligand/sender pairs shown per receptor")

    args, _ = ap.parse_known_args()
    if args.cond_folder:  # nf-cell2organoid: --cond-folder replaces the built-in map
        COND_TO_FOLDER.clear()
        for item in args.cond_folder:
            cond, sep, folder = item.partition("=")
            if not sep or not cond.strip() or not folder.strip():
                raise SystemExit(f"--cond-folder: expected COND=FOLDER, got '{item}'")
            COND_TO_FOLDER[cond.strip()] = folder.strip()

    out_base = Path(args.out_dir)
    fig_base = Path(args.fig_dir)
    safe_mkdir(out_base)
    safe_mkdir(fig_base)

    if args.ccc_table:
        print("[INFO] loading CCC from single table")
        ccc_df = normalize_ccc_table(Path(args.ccc_table), args.conditions)
    elif args.ccc_results:
        print("[INFO] loading CCC from CCC_results tree")
        ccc_df = load_ccc_from_results(args.ccc_results, args.conditions, args.ccc_mode, args.ccc_subdir)
    else:
        raise ValueError("Provide either --ccc_table or --ccc_results")
    print(f"[INFO] CCC rows: {len(ccc_df)} | targets: {len(set(ccc_df['target']))} | conditions: {sorted(ccc_df['condition'].unique()) if not ccc_df.empty else []}")

    print("[INFO] discovering networks")
    groups = discover_networks(Path(args.net_dir), args.conditions, args.scopes, args.kde_tags)
    if args.celltypes:
        keep = set(args.celltypes)
        groups = {k: v for k, v in groups.items() if k[0] in keep or network_ct_to_ccc_ct(k[0]) in keep}
        print(f"[INFO] kept {len(groups)} groups after --celltypes filter")

    penalty_genes = load_penalty_genes(args.penalty_gene_file, use_default=not args.no_default_penalty_genes)
    print(f"[INFO] adaptive/essential penalty genes: {len(penalty_genes)}")

    global_receptors: List[dict] = []
    global_modules: List[dict] = []
    global_targets: List[dict] = []
    manifest: List[dict] = []

    for key in sorted(groups.keys()):
        process_context(key, groups[key], ccc_df, args, penalty_genes, out_base, fig_base,
                        global_receptors, global_modules, global_targets, manifest)

    if global_receptors:
        pd.DataFrame(global_receptors).to_csv(out_base / "disease_enriched_receptors_all_contexts.csv", index=False)
    if global_modules:
        pd.DataFrame(global_modules).to_csv(out_base / "receptor_module_summary_all_contexts.csv", index=False)
    if global_targets:
        tgt = pd.DataFrame(global_targets)
        tgt.to_csv(out_base / "ccc_guided_module_gate_targets_all_contexts.csv", index=False)
        cons = build_consensus(tgt)
        cons.to_csv(out_base / "ccc_guided_module_gate_targets_consensus.csv", index=False)
        print(f"[INFO] global targets: {len(tgt)} rows | consensus genes: {len(cons)}")
    pd.DataFrame(manifest).to_csv(out_base / "run_manifest.csv", index=False)

    print(f"[DONE] tables -> {out_base}")
    print(f"[DONE] figures -> {fig_base}")


if __name__ == "__main__":
    main()