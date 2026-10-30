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
06_couple_ccc_modules_targets.py
================================

Three multimodal analyses that build on the scphuEGO cross-condition pipeline
(05_scnetwork_analysis.py), the CCC after-phuego outputs, and the ORA machinery.

  A) COUPLE  intracellular networks <-> CCC
       For each (cell_type, disease), trace each incoming CCC receptor to the
       intracellular module / connector it feeds, and flag whether that module
       is disease-emergent. Chains: disease-gained ligand (from sender X)
       -> receptor R -> module M (emergent?) -> downstream module hubs.

  B) MATRIX  cell_type x condition target matrix
       Stack the per-context target_candidates_<COND>_vs_<REF>.csv files written
       by 05_scnetwork_analysis.py into a genes x (cell_type, condition) matrix,
       with a Tau specificity score (broad vs cell-type-selective targets).

  C) ANNOTATE  functional annotation of emergent / lost modules
       For every emergent (disease-specific) and lost (NH-specific) module, run
       ORA on its member genes against the restricted phuego/resnikbma
       background -> "what biology does this module represent".

Each analysis is independent; choose with --analyses (default: all three).
Network discovery, module extraction and module matching mirror
05_scnetwork_analysis.py; CCC discovery/flow mirror the CCC plotting script;
ORA mirrors enrichment_diff_vs_NH.py.

Self-contained, Agg backend, argparse with parse_known_args (Jupyter-safe).
"""

import argparse
import ast
import glob
import json
import re
import warnings
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

warnings.filterwarnings("ignore", category=FutureWarning)


# ============================================================
# Constants / study design  (kept consistent with your scripts)
# ============================================================
EDGE_FILENAME = "module_net_edgelist.csv"

COND_COLORS = {
    "NH": "#185FA5", "DCM": "#1D9E75", "HCM": "#BA7517",
    "MI_fibrotic": "#D85A30", "MI_ischaemic": "#D4537E", "organoids": "#B8A50B",
}

# sender cell-type palette (subset of the CCC plotting script, for the backbone plot)
CELL_COLORS = {
    "Ventr_CM": "#2775C1", "Act_FB": "#E8872A", "Macrophage": "#83078C",
    "Art_EC": "#C03A3A", "FB": "#8B5CF6", "SMC": "#333333", "T_Cell": "#06B6D4",
    "NC": "#84CC16", "PC": "#64748B", "Cap_EC": "#10B981", "Monocyte": "#8B4513",
    "Adipocyte": "#FFE119", "Mast_Cell": "#FF1493", "NK": "#800000",
    "Endocardial_EC": "#000075", "Lymphatic_EC": "#008080", "Ven_EC": "#0B1FD9",
    "B_Cell": "#000000", "Epicardial_EC": "#F032E6", "Epicardial_Cell": "#F032E6",
}
_CELL_FALLBACK = ["#e6194b", "#3cb44b", "#4363d8", "#f58231", "#911eb4", "#42d4f4"]


def cell_color(name: str) -> str:
    if name in CELL_COLORS:
        return CELL_COLORS[name]
    return _CELL_FALLBACK[abs(hash(name)) % len(_CELL_FALLBACK)]

# CCC results folder per condition (from the CCC plotting script)
COND_TO_FOLDER = {
    "NH": "sn_Heart_NH_CCC_no_spatial",
    "DCM": "Heart_DCM_QC_filt_MT_RB_annotated_cells_CCC_no_spatial",
    "HCM": "Heart_HCM_QC_filt_MT_RB_annotated_cells_CCC_no_spatial",
    "MI_fibrotic": "heart_MI_fibrotic_heart_CCC_no_spatial",
    "MI_ischaemic": "heart_MI_ischaemic_heart_CCC_no_spatial",
}

FLOW_SCORE_PRIORITY = [
    "score", "total_score", "interaction_score",
    "inflow_post", "total_potential", "log_score",
]

# receptor-complex subunit delimiters
_RECEPTOR_SPLIT = re.compile(r"[_&:+/|]")


# ============================================================
# Generic helpers
# ============================================================
def safe_mkdir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


def sanitize(s: str, max_len: int = 80) -> str:
    s0 = re.sub(r"[^\w\-.+]+", "_", str(s).strip())
    s0 = re.sub(r"_+", "_", s0).strip("_")
    return (s0[:max_len].rstrip("_") if s0 else "NA")


def network_ct_to_ccc_ct(ct: str) -> str:
    """Map an intracellular-network cell-type token to the CCC cell-type name."""
    s = str(ct).split("_seed_nodes")[0]
    for suf in ("_no_ST", "_noST", "_ST", "_global", "_within_ct"):
        s = s.replace(suf, "")
    return s.strip("_")


# ============================================================
# Intracellular network loading + modules  (mirrors 05)
# ============================================================
@dataclass
class NetRecord:
    cell_type: str
    condition: str
    G: nx.Graph
    modules: Dict[str, Set[str]]          # module_id -> set(gene nodes)
    node_modules: Dict[str, Set[str]]     # gene -> set(module_ids)
    partition: Dict[str, str]             # gene -> primary module id ("_bridge" if none)
    seeds: Set[str]


def _parse_modules(val) -> List[str]:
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
        return [x.strip().strip("'\"") for x in s.strip("[]").split(",") if x.strip()]


def _truthy(v) -> bool:
    return str(v).strip().lower() in ("true", "1", "1.0", "yes", "t")


def load_network(path: str, cell_type: str, condition: str) -> NetRecord:
    df = pd.read_csv(path)
    ga = "ProteinA_GeneName" if "ProteinA_GeneName" in df.columns else "ProteinA"
    gb = "ProteinB_GeneName" if "ProteinB_GeneName" in df.columns else "ProteinB"
    has_mod = "all_modules" in df.columns
    has_w = "weight" in df.columns
    a_seed = "A_is_seed" in df.columns
    b_seed = "B_is_seed" in df.columns

    G = nx.Graph()
    modules: Dict[str, Set[str]] = defaultdict(set)
    node_modules: Dict[str, Set[str]] = defaultdict(set)
    intra: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    seeds: Set[str] = set()

    for _, r in df.iterrows():
        a, b = str(r[ga]).strip(), str(r[gb]).strip()
        if not a or not b or a in ("nan", "None") or b in ("nan", "None"):
            continue
        w = float(r["weight"]) if (has_w and pd.notna(r["weight"])) else 1.0
        if G.has_edge(a, b):
            G[a][b]["weight"] = max(G[a][b]["weight"], w)
        else:
            G.add_edge(a, b, weight=w)
        mods = _parse_modules(r["all_modules"]) if has_mod else []
        for m in mods:
            modules[m].add(a); modules[m].add(b)
            node_modules[a].add(m); node_modules[b].add(m)
            intra[a][m] += 1; intra[b][m] += 1
        if a_seed and _truthy(r["A_is_seed"]):
            seeds.add(a)
        if b_seed and _truthy(r["B_is_seed"]):
            seeds.add(b)

    partition: Dict[str, str] = {}
    for n in G.nodes():
        c = intra.get(n, {})
        if c:
            mx = max(c.values())
            partition[n] = sorted([m for m, v in c.items() if v == mx])[0]
        else:
            partition[n] = "_bridge"

    return NetRecord(cell_type, condition, G,
                     {k: set(v) for k, v in modules.items()},
                     {k: set(v) for k, v in node_modules.items()},
                     partition, seeds)


def compute_topology(net: NetRecord) -> Dict[str, Dict[str, float]]:
    """Per-node degree and Guimera-Amaral participation coefficient P
    (using primary-module membership of neighbours)."""
    G, part = net.G, net.partition
    out: Dict[str, Dict[str, float]] = {}
    for n in G.nodes():
        k = G.degree(n)
        if k == 0:
            out[n] = {"degree": 0, "P": 0.0}
            continue
        counts: Dict[str, int] = defaultdict(int)
        for nb in G.neighbors(n):
            counts[part.get(nb, "_bridge")] += 1
        P = 1.0 - sum((c / k) ** 2 for c in counts.values())
        out[n] = {"degree": int(k), "P": float(P)}
    return out


def jaccard(a: Set[str], b: Set[str]) -> float:
    if not a and not b:
        return 0.0
    u = len(a | b)
    return len(a & b) / u if u else 0.0


def match_modules(ref_mods: Dict[str, Set[str]], dz_mods: Dict[str, Set[str]],
                  thr: float) -> Tuple[List[str], List[str], Dict[str, Tuple[str, float]]]:
    """Return (emergent dz module ids, lost ref module ids, matched{dz->(ref,J)})."""
    matched: Dict[str, Tuple[str, float]] = {}
    emergent: List[str] = []
    for dz_id, dz_set in dz_mods.items():
        best, best_ref = 0.0, None
        for ref_id, ref_set in ref_mods.items():
            j = jaccard(dz_set, ref_set)
            if j > best:
                best, best_ref = j, ref_id
        if best >= thr and best_ref is not None:
            matched[dz_id] = (best_ref, best)
        else:
            emergent.append(dz_id)
    used_ref = {v[0] for v in matched.values()}
    lost = [r for r in ref_mods if r not in used_ref]
    return emergent, lost, matched


def discover_networks(net_dir: str, conditions: List[str],
                      scopes: List[str], kde_tags: Optional[List[str]]
                      ) -> Dict[Tuple[str, str, str], Dict[str, str]]:
    """{(cell_type, scope, kde) -> {condition -> edgelist_path}} (new layout)."""
    files = list(Path(net_dir).rglob(EDGE_FILENAME))
    print(f"  [discover] {len(files)} '{EDGE_FILENAME}' files under {net_dir}")
    groups: Dict[Tuple[str, str, str], Dict[str, str]] = defaultdict(dict)
    for f in files:
        parts = f.parts
        try:
            ni = parts.index("networks")
        except ValueError:
            continue
        if ni < 5 or parts[ni - 2] != "increased":
            continue
        kde, exp, scope, cond = parts[ni - 1], parts[ni - 3], parts[ni - 4], parts[ni - 5]
        if scope not in scopes:
            continue
        if kde_tags and kde not in kde_tags:
            continue
        if cond not in conditions:
            continue
        suffix = f"__{cond}__{scope}"
        ct = exp[:-len(suffix)] if exp.endswith(suffix) else exp
        groups[(ct, scope, kde)][cond] = str(f)
    print(f"  [discover] {len(groups)} (cell_type x scope x kde) groups")
    return groups


# ============================================================
# CCC loading  (mirrors the CCC plotting script)
# ============================================================
def _find_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    low = {c.lower(): c for c in df.columns}
    for c in candidates:
        if c.lower() in low:
            return low[c.lower()]
    return None


def choose_flow_score_column(df: pd.DataFrame) -> Optional[str]:
    for col in FLOW_SCORE_PRIORITY:
        if col in df.columns and pd.to_numeric(df[col], errors="coerce").notna().any():
            return col
    return None


def _sanitize_flow(s: pd.Series) -> pd.Series:
    v = pd.to_numeric(s, errors="coerce").replace([np.inf, -np.inf], np.nan).fillna(0.0)
    return v.clip(lower=0).astype(float)


def get_condition_alllr_dir(ccc_results: str, condition: str, mode: str,
                            ccc_subdir: str) -> Optional[str]:
    mode_dir = Path(ccc_results) / mode
    folder = COND_TO_FOLDER.get(condition)
    if folder is None:
        return None
    cci = mode_dir / folder / ccc_subdir
    if not cci.is_dir():
        # fallback: any after_phuego dir
        cands = sorted(glob.glob(str(mode_dir / folder /
                       "CCI_highconf_permNorm_q_*__rankpct_*_after_phuego_net")))
        cands = [c for c in cands if Path(c).is_dir()]
        if not cands:
            return None
        cci = Path(cands[0])
    alllr = cci / "allLR"
    return str(alllr) if alllr.is_dir() else None


def load_ccc(ccc_results: str, conditions: List[str], mode: str,
             ccc_subdir: str) -> pd.DataFrame:
    frames = []
    for cond in conditions:
        alllr = get_condition_alllr_dir(ccc_results, cond, mode, ccc_subdir)
        if alllr is None:
            print(f"  [CCC] {cond}: no allLR dir found, skipping")
            continue
        files = sorted(glob.glob(str(Path(alllr) / f"*_{mode}_*__edges.csv"))) \
            or sorted(glob.glob(str(Path(alllr) / "*__edges.csv")))
        print(f"  [CCC] {cond}: {len(files)} edge files")
        for path in files:
            try:
                df = pd.read_csv(path)
            except Exception as e:
                print(f"    [WARN] {path}: {e}")
                continue
            if not {"source", "target", "ligand", "receptor"}.issubset(df.columns):
                continue
            fc = choose_flow_score_column(df)
            if fc is None:
                continue
            df["flow_value"] = _sanitize_flow(df[fc])
            if df["flow_value"].sum() <= 0:
                continue
            df["condition"] = cond
            for c in ("source", "target", "ligand", "receptor"):
                df[c] = df[c].astype(str)
            frames.append(df[["source", "target", "ligand", "receptor",
                              "flow_value", "condition"]])
    if not frames:
        return pd.DataFrame(columns=["source", "target", "ligand", "receptor",
                                     "flow_value", "condition"])
    return pd.concat(frames, ignore_index=True)


def ccc_incoming(df: pd.DataFrame, target_ct: str, condition: str) -> Dict[str, dict]:
    """Per-receptor incoming flow to target_ct under condition, with top senders/ligands."""
    sub = df[(df["target"] == target_ct) & (df["condition"] == condition)]
    if sub.empty:
        return {}
    tot = float(sub["flow_value"].sum())
    out: Dict[str, dict] = {}
    for rec, g in sub.groupby("receptor"):
        fl = float(g["flow_value"].sum())
        senders = (g.groupby("source")["flow_value"].sum()
                   .sort_values(ascending=False).head(3).index.tolist())
        ligs = (g.groupby("ligand")["flow_value"].sum()
                .sort_values(ascending=False).head(3).index.tolist())
        out[rec] = {"flow": fl, "pct": 100 * fl / tot if tot else 0.0,
                    "top_senders": ";".join(senders), "top_ligands": ";".join(ligs)}
    return out


def match_receptor_to_net(receptor: str, G: nx.Graph) -> Optional[str]:
    """Map a receptor (possibly a complex) to a network gene node."""
    if receptor in G:
        return receptor
    for sub in _RECEPTOR_SPLIT.split(receptor):
        sub = sub.strip()
        if sub and sub in G:
            return sub
    return None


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


# ============================================================
# Label repel (compact greedy placement; no overlaps)
# ============================================================
def _repel_labels(ax, xs, ys, labels, fontsize=7, pad_px=2.0, color="0.55") -> None:
    xs = np.asarray(xs, float); ys = np.asarray(ys, float)
    labels = [str(l) for l in labels]
    n = len(labels)
    if n == 0:
        return
    try:
        fig = ax.figure
        fig.canvas.draw()
        rnd = fig.canvas.get_renderer()
        sizes = np.zeros((n, 2))
        for i, lab in enumerate(labels):
            t = ax.text(xs[i], ys[i], lab, fontsize=fontsize, ha="center", va="center")
            bb = t.get_window_extent(rnd)
            sizes[i] = [bb.width + 2 * pad_px, bb.height + 2 * pad_px]
            t.remove()
        fig.canvas.draw()
        rnd = fig.canvas.get_renderer()
        trans = ax.transData
        anchors = trans.transform(np.column_stack([xs, ys])).astype(float)
        ab = ax.get_window_extent(rnd)

        def hit(cx, cy, w, h, boxes):
            x0, x1, y0, y1 = cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2
            for b0, b1, c0, c1 in boxes:
                if not (x1 <= b0 or b1 <= x0 or y1 <= c0 or c1 <= y0):
                    return True
            return False

        placed = [(p - 3, p + 3, q - 3, q + 3) for p, q in anchors]
        angles = np.deg2rad([90, 270, 45, 135, 315, 225, 0, 180])
        final = np.zeros((n, 2))
        for i in range(n):
            axx, ayy = anchors[i]; w, h = sizes[i]
            base, step, done = h * 0.9, max(h + 4.0, 14.0), False
            for rs in range(24):
                r = base + rs * step
                for a in angles:
                    cx = min(max(axx + r * np.cos(a), ab.x0 + w / 2), ab.x1 - w / 2)
                    cy = min(max(ayy + r * np.sin(a), ab.y0 + h / 2), ab.y1 - h / 2)
                    if not hit(cx, cy, w, h, placed):
                        final[i] = [cx, cy]
                        placed.append((cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2))
                        done = True
                        break
                if done:
                    break
            if not done:
                final[i] = [min(max(axx, ab.x0 + w / 2), ab.x1 - w / 2), ab.y1 - h / 2]
                placed.append((final[i, 0] - w / 2, final[i, 0] + w / 2,
                               final[i, 1] - h / 2, final[i, 1] + h / 2))
        data_pos = trans.inverted().transform(final)
        disp = np.hypot(final[:, 0] - anchors[:, 0], final[:, 1] - anchors[:, 1])
        for i, lab in enumerate(labels):
            lead = disp[i] > (0.5 * sizes[i, 1] + 3.0)
            ax.annotate(lab, xy=(xs[i], ys[i]), xytext=(data_pos[i, 0], data_pos[i, 1]),
                        textcoords="data", fontsize=fontsize, ha="center", va="center",
                        arrowprops=(dict(arrowstyle="-", lw=0.4, color=color,
                                         shrinkA=1, shrinkB=1) if lead else None))
    except Exception:
        for i, lab in enumerate(labels):
            ax.annotate(lab, (xs[i], ys[i]), fontsize=fontsize)


# ============================================================
# ANALYSIS A — couple CCC receptors to intracellular modules
# ============================================================
def plot_couple_scatter(rows_df: pd.DataFrame, out_png: Path, title: str,
                        top_label: int = 14) -> None:
    d = rows_df[rows_df["in_network"]].copy()
    if d.empty:
        return
    colors = ["#e74c3c" if s == "emergent" else "#7fb3d5" for s in d["module_status"]]
    sizes = 30 + 60 * (d["receptor_degree"] / max(d["receptor_degree"].max(), 1))
    plt.figure(figsize=(7.6, 6))
    plt.axvline(0, ls="--", lw=0.7, color="k")
    plt.scatter(d["delta_in_flow"], d["receptor_participation_P"], s=sizes,
                c=colors, alpha=0.78, edgecolor="none")
    lab = d.reindex(d["delta_in_flow"].abs().sort_values(ascending=False).index).head(top_label)
    _repel_labels(plt.gca(), lab["delta_in_flow"], lab["receptor_participation_P"], lab["receptor"])
    plt.legend(handles=[
        Line2D([0], [0], marker="o", ls="", color="#e74c3c", label="feeds emergent module"),
        Line2D([0], [0], marker="o", ls="", color="#7fb3d5", label="feeds shared module")],
        fontsize=7, loc="upper left", framealpha=0.6)
    plt.xlabel("Δ incoming CCC flow (disease − NH)")
    plt.ylabel("Receptor participation P in disease network")
    plt.title(title, fontsize=10)
    plt.tight_layout(); plt.savefig(out_png, dpi=150); plt.close()


def analysis_couple(groups, ccc_df, reference, jthr, out_base, fig_base) -> None:
    print("\n[A] Coupling CCC receptors -> intracellular modules")
    out_base = Path(out_base) / "couple"; fig_base = Path(fig_base) / "couple"
    safe_mkdir(out_base); safe_mkdir(fig_base)
    ccc_targets = set(ccc_df["target"].unique()) if not ccc_df.empty else set()
    all_rows: List[dict] = []

    for (ct, scope, kde), cond_paths in sorted(groups.items()):
        if reference not in cond_paths:
            continue
        ccc_ct = match_ccc_ct(ct, ccc_targets)
        ref = load_network(cond_paths[reference], ct, reference)
        nh_rec = ccc_incoming(ccc_df, ccc_ct, reference) if ccc_ct else {}

        for cond, path in cond_paths.items():
            if cond == reference:
                continue
            dz = load_network(path, ct, cond)
            emergent, lost, matched = match_modules(ref.modules, dz.modules, jthr)
            emergent_set = set(emergent)
            dz_topo = compute_topology(dz)
            dz_rec = ccc_incoming(ccc_df, ccc_ct, cond) if ccc_ct else {}
            if not dz_rec:
                continue

            rows: List[dict] = []
            for receptor, info in dz_rec.items():
                node = match_receptor_to_net(receptor, dz.G)
                in_net = node is not None
                mid = dz.partition.get(node) if in_net else None
                if not in_net:
                    status = "absent_in_net"
                elif mid in emergent_set:
                    status = "emergent"
                elif mid == "_bridge":
                    status = "bridge"
                elif mid is not None:
                    status = "shared"
                else:
                    status = "none"
                deg = dz_topo.get(node, {}).get("degree", 0) if in_net else 0
                P = dz_topo.get(node, {}).get("P", np.nan) if in_net else np.nan
                nh_flow = nh_rec.get(receptor, {}).get("flow", 0.0)
                d_flow = info["flow"] - nh_flow

                hubs = ""
                if in_net and mid in dz.modules:
                    mod_nodes = dz.modules[mid]
                    sub = dz.G.subgraph(mod_nodes)
                    degs = sorted(((m, sub.degree(m)) for m in mod_nodes if m != node),
                                  key=lambda x: -x[1])[:5]
                    hubs = ";".join(m for m, _ in degs)

                rows.append({
                    "cell_type": ct, "ccc_cell_type": ccc_ct, "scope": scope, "kde": kde,
                    "condition": cond, "receptor": receptor, "network_node": node,
                    "in_network": in_net, "is_seed": (node in dz.seeds) if in_net else False,
                    "ccc_in_flow": info["flow"], "ccc_in_flow_pct": info["pct"],
                    "ccc_in_flow_NH": nh_flow, "delta_in_flow": d_flow,
                    "gained_vs_NH": d_flow > 0,
                    "top_senders": info["top_senders"], "top_ligands": info["top_ligands"],
                    "receptor_module": mid, "module_status": status,
                    "module_size": len(dz.modules.get(mid, set())) if mid else 0,
                    "receptor_degree": deg, "receptor_participation_P": P,
                    "module_downstream_hubs": hubs,
                })
            rdf = pd.DataFrame(rows).sort_values(
                ["module_status", "delta_in_flow"], ascending=[True, False])
            sub_out = out_base / sanitize(ct) / scope / kde
            sub_fig = fig_base / sanitize(ct) / scope / kde
            safe_mkdir(sub_out); safe_mkdir(sub_fig)
            rdf.to_csv(sub_out / f"receptor_to_module_{sanitize(cond)}.csv", index=False)
            plot_couple_scatter(
                rdf, sub_fig / f"receptor_entrypoints_{sanitize(cond)}.png",
                title=f"CCC receptor entry-points — {ct} | {cond} vs {reference}")
            all_rows.extend(rows)

    if all_rows:
        alldf = pd.DataFrame(all_rows)
        alldf.to_csv(out_base / "receptor_to_module_all_contexts.csv", index=False)
        # headline: disease-gained receptors that feed emergent modules
        hot = alldf[(alldf["in_network"]) & (alldf["gained_vs_NH"]) &
                    (alldf["module_status"] == "emergent")].copy()
        hot = hot.sort_values("delta_in_flow", ascending=False)
        hot.to_csv(out_base / "gained_receptors_into_emergent_modules.csv", index=False)
        print(f"  -> {len(alldf)} receptor rows; "
              f"{len(hot)} disease-gained receptors feeding emergent modules")
    else:
        print("  [A] no rows produced (check CCC cell-type name matching)")


# ============================================================
# ANALYSIS B — cell_type x condition target matrix
# ============================================================
def _tau(row: np.ndarray) -> float:
    x = np.asarray(row, float)
    x = x[~np.isnan(x)]
    if x.size <= 1:
        return np.nan
    mx = x.max()
    if mx <= 0:
        return np.nan
    xhat = x / mx
    return float(np.sum(1.0 - xhat) / (x.size - 1))


def analysis_target_matrix(target_dir, out_base, fig_base, top_genes: int = 40) -> None:
    print("\n[B] Building cell_type x condition target matrix")
    out_base = Path(out_base) / "target_matrix"; fig_base = Path(fig_base) / "target_matrix"
    safe_mkdir(out_base); safe_mkdir(fig_base)

    files = list(Path(target_dir).rglob("target_candidates_*_vs_*.csv"))
    print(f"  [B] {len(files)} target_candidates files under {target_dir}")
    recs: List[dict] = []
    pat = re.compile(r"target_candidates_(.+)_vs_(.+)\.csv$")
    for f in files:
        m = pat.match(f.name)
        if not m:
            continue
        cond = m.group(1)
        parts = f.parts
        kde = parts[-2] if len(parts) >= 2 else "NA"
        scope = parts[-3] if len(parts) >= 3 else "NA"
        ct = parts[-4] if len(parts) >= 4 else "NA"
        try:
            df = pd.read_csv(f)
        except Exception as e:
            print(f"    [WARN] {f}: {e}")
            continue
        if "node" not in df.columns or "target_score" not in df.columns:
            continue
        for _, r in df.iterrows():
            recs.append({
                "gene": str(r["node"]), "cell_type": ct, "scope": scope, "kde": kde,
                "condition": cond, "target_score": float(r.get("target_score", np.nan)),
                "revert_subscore": float(r.get("revert_subscore", np.nan)),
                "collapse_subscore": float(r.get("collapse_subscore", np.nan)),
                "rationale": str(r.get("rationale", "")),
            })
    if not recs:
        print("  [B] no target_candidates rows found; skipping")
        return
    long = pd.DataFrame(recs)
    long.to_csv(out_base / "target_matrix_long.csv", index=False)

    # gene x cell_type mean score (pooled over conditions) -> Tau specificity
    piv = long.groupby(["gene", "cell_type"])["target_score"].mean().reset_index()
    wide = piv.pivot(index="gene", columns="cell_type", values="target_score").fillna(0.0)
    wide.to_csv(out_base / "target_matrix_gene_by_celltype.csv")
    tau = wide.apply(lambda r: _tau(r.values), axis=1)

    agg = (long.groupby("gene")
           .agg(n_contexts=("target_score", "size"),
                n_cell_types=("cell_type", "nunique"),
                n_conditions=("condition", "nunique"),
                mean_target_score=("target_score", "mean"),
                max_target_score=("target_score", "max"),
                cell_types=("cell_type", lambda s: ";".join(sorted(set(s)))),
                conditions=("condition", lambda s: ";".join(sorted(set(s)))),
                rationales=("rationale",
                            lambda s: ";".join(sorted({t for r in s
                                                       for t in str(r).split(";") if t}))))
           .reset_index())
    agg["breadth"] = agg["n_cell_types"]
    agg["tau_specificity"] = agg["gene"].map(tau)
    agg = agg.sort_values(["breadth", "mean_target_score"], ascending=False).reset_index(drop=True)
    agg.to_csv(out_base / "target_specificity.csv", index=False)

    # condition-specific wide matrices (gene x cell_type)
    for cond, sub in long.groupby("condition"):
        cw = (sub.groupby(["gene", "cell_type"])["target_score"].mean()
              .reset_index().pivot(index="gene", columns="cell_type", values="target_score"))
        cw = cw.loc[cw.max(axis=1).sort_values(ascending=False).index]
        cw.to_csv(out_base / f"target_matrix_{sanitize(cond)}_gene_by_celltype.csv")

    # --- figures ---
    # heatmap: top genes (by mean score) x cell_type
    top = agg.sort_values("mean_target_score", ascending=False).head(top_genes)["gene"].tolist()
    hm = wide.loc[[g for g in top if g in wide.index]]
    if not hm.empty:
        fig_h = max(4.0, 0.28 * len(hm))
        fig_w = max(5.0, 0.7 * hm.shape[1] + 3)
        plt.figure(figsize=(fig_w, fig_h))
        plt.imshow(hm.values, aspect="auto", cmap="magma", vmin=0)
        plt.colorbar(label="mean target_score", shrink=0.6)
        plt.yticks(range(len(hm)), hm.index, fontsize=6)
        plt.xticks(range(hm.shape[1]), hm.columns, rotation=45, ha="right", fontsize=7)
        plt.title("Target score: top genes × cell types", fontsize=10)
        plt.tight_layout()
        plt.savefig(fig_base / "target_heatmap_gene_by_celltype.png", dpi=150)
        plt.close()

    # breadth vs specificity scatter
    plt.figure(figsize=(7, 5.5))
    plt.scatter(agg["breadth"], agg["tau_specificity"], s=18 + 60 * (
        agg["mean_target_score"] / max(agg["mean_target_score"].max(), 1e-9)),
        c=agg["mean_target_score"], cmap="viridis", alpha=0.8, edgecolor="none")
    plt.colorbar(label="mean target_score", shrink=0.7)
    lab = agg.sort_values("mean_target_score", ascending=False).head(18)
    _repel_labels(plt.gca(), lab["breadth"], lab["tau_specificity"], lab["gene"])
    plt.xlabel("breadth (n cell types flagged)")
    plt.ylabel("Tau specificity (1 = cell-type-selective)")
    plt.title("Target breadth vs specificity", fontsize=10)
    plt.tight_layout()
    plt.savefig(fig_base / "target_breadth_vs_specificity.png", dpi=150)
    plt.close()
    print(f"  -> {long['gene'].nunique()} genes across "
          f"{long['cell_type'].nunique()} cell types, {long['condition'].nunique()} conditions")


# ============================================================
# ANALYSIS C — functional annotation of emergent / lost modules
# ============================================================
# ---- ORA machinery (mirrors enrichment_diff_vs_NH.py) ----
UNIPROT_RE = re.compile(r"^[A-NR-Z][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]{5}$|^A0A")


def looks_like_uniprot(x: str) -> bool:
    return bool(UNIPROT_RE.match(str(x).strip()))


def load_uniprot_map(path: Path) -> Dict[str, Set[str]]:
    df = pd.read_csv(path, sep="\t", dtype=str, header=None)
    if df.shape[1] >= 2 and str(df.iloc[0, 0]) in {"Protein", "protein"}:
        df = pd.read_csv(path, sep="\t", dtype=str)
        pc, sc = "Protein", "SYMBOL"
    else:
        df = df.iloc[:, :2].copy(); df.columns = ["Protein", "SYMBOL"]
        pc, sc = "Protein", "SYMBOL"
    df[pc] = df[pc].astype(str).str.strip()
    df[sc] = df[sc].astype(str).str.strip()
    df = df[(df[pc] != "") & (df[sc] != "")].dropna().drop_duplicates()
    mp: Dict[str, Set[str]] = {}
    for p, g in zip(df[pc], df[sc]):
        mp.setdefault(p, set()).add(g)
    return mp


def map_ids_to_genes(ids: Set[str], prot2gene: Dict[str, Set[str]]) -> Set[str]:
    out: Set[str] = set()
    for x in ids:
        x = str(x).strip()
        if not x:
            continue
        if x in prot2gene:
            out |= prot2gene[x]
        elif not looks_like_uniprot(x):
            out.add(x)
    return out


def build_global_protein_universe(support_dir: Path,
                                  cache_proteins: Optional[Path] = None) -> Set[str]:
    resnik_dir = support_dir / "resnikbma_sim"
    if not resnik_dir.exists():
        raise RuntimeError(f"Missing resnikbma_sim under: {support_dir}")
    if cache_proteins and cache_proteins.exists() and cache_proteins.stat().st_size > 0:
        prots = set(pd.read_csv(cache_proteins, header=None)[0].astype(str).str.strip())
        return {p for p in prots if p}
    prots: Set[str] = set()
    for f in sorted(resnik_dir.rglob("*.txt")):
        stem = f.stem.strip()
        if stem and stem.lower() not in {"na", "nan", "none"}:
            prots.add(stem)
        try:
            with open(f) as fh:
                fh.readline()
                for line in fh:
                    for p in line.rstrip("\n").split("\t")[:2]:
                        p = p.strip()
                        if p and p.lower() not in {"na", "nan", "none"}:
                            prots.add(p)
        except Exception:
            continue
    if not prots:
        raise RuntimeError(f"No proteins found under: {resnik_dir}")
    if cache_proteins:
        cache_proteins.parent.mkdir(parents=True, exist_ok=True)
        pd.Series(sorted(prots)).to_csv(cache_proteins, index=False, header=False)
    return prots


def compute_pathway_bg_sizes(gene_sets: dict, gene_bg_set: Set[str]) -> Dict[str, int]:
    return {term: len(set(genes) & gene_bg_set) for term, genes in gene_sets.items()}


def _infer_adj_col(cols):
    if "Adjusted P-value" in cols:
        return "Adjusted P-value"
    low = {c.lower(): c for c in cols}
    for k in ["adjusted p-value", "fdr", "q-value", "padj", "p_adj"]:
        if k in low:
            return low[k]
    return None


def _infer_or_col(cols):
    for c in ["Odds Ratio", "OddsRatio", "odds_ratio", "OR"]:
        if c in cols:
            return c
    return None


def _infer_term_col(cols):
    if "Term" in cols:
        return "Term"
    for c in cols:
        if c.lower() in {"term", "pathway", "name"}:
            return c
    return None


def _parse_overlap_hits(res: pd.DataFrame) -> pd.Series:
    cols = list(res.columns)
    if "Overlap" in cols:
        return res["Overlap"].astype(str).str.split("/").str[0].apply(
            lambda x: int(x) if str(x).strip().isdigit() else np.nan)
    gene_col = next((c for c in ["Genes", "genes"] if c in cols), None)
    if gene_col is not None:
        return res[gene_col].astype(str).apply(
            lambda s: 0 if s.strip() in ("", "nan")
            else len([g for g in re.split(r"[;,]", s) if g.strip()]))
    return pd.Series([np.nan] * len(res), index=res.index)


def normalize_enrich_df(res, bg_size, q_size, pathway_bg_sizes=None,
                        min_hits=0, min_size=0, max_size=0) -> pd.DataFrame:
    cols_out = ["Term", "FDR", "OR", "log2_OR", "neglog10_FDR", "score", "Genes"]
    _empty = pd.DataFrame(columns=cols_out)
    if res is None or res.empty:
        return _empty
    df = res.copy()
    cols = list(df.columns)
    term_col, adj_col, or_col = _infer_term_col(cols), _infer_adj_col(cols), _infer_or_col(cols)
    if term_col is None or adj_col is None:
        return _empty
    gene_col = next((c for c in ["Genes", "genes"] if c in cols), None)
    hits = _parse_overlap_hits(df)
    df = df.rename(columns={term_col: "Term", adj_col: "FDR"})
    df["__hits__"] = hits.values
    df["Genes"] = df[gene_col].astype(str) if gene_col else ""
    df["FDR"] = pd.to_numeric(df["FDR"], errors="coerce")
    df = df.dropna(subset=["Term", "FDR"]).copy()
    if or_col:
        df = df.rename(columns={or_col: "OR"})
        df["OR"] = pd.to_numeric(df["OR"], errors="coerce")
    else:
        df["OR"] = np.nan
    df = df.dropna(subset=["OR"]).copy()
    if df.empty:
        return _empty
    if min_hits > 0:
        df = df[df["__hits__"].fillna(0) >= min_hits]
    if pathway_bg_sizes is not None and (min_size > 0 or max_size > 0):
        keff = df["Term"].map(lambda t: pathway_bg_sizes.get(t, 0))
        mask = pd.Series(True, index=df.index)
        if min_size > 0:
            mask &= (keff >= min_size)
        if max_size > 0:
            mask &= (keff <= max_size)
        df = df[mask]
    if df.empty:
        return _empty
    df["neglog10_FDR"] = -np.log10(np.maximum(df["FDR"].values, 1e-300))
    df["log2_OR"] = np.log2(np.maximum(df["OR"].values, 1e-300))
    df["score"] = df["log2_OR"] * df["neglog10_FDR"]
    return df[cols_out].copy()


def run_ora(gene_list, gene_sets, background):
    import gseapy as gp
    if not gene_list or len(gene_list) < 3 or len(background) < 200:
        return pd.DataFrame()
    enr = gp.enrich(gene_list=gene_list, gene_sets=gene_sets,
                    background=background, outdir=None, cutoff=1.0, verbose=False)
    res = getattr(enr, "results", None)
    return res if res is not None else pd.DataFrame()


@dataclass
class OraContext:
    genesets: dict
    gene_bg: list
    gene_bg_set: Set[str]
    prot2gene: Dict[str, Set[str]]
    pathway_bg_sizes: dict
    min_hits: int
    min_size: int
    max_size: int
    alpha: float


def build_ora_context(args) -> Optional[OraContext]:
    if not args.support_dir or not args.uniprot_map:
        print("  [C] --support_dir / --uniprot_map not given -> ORA disabled "
              "(module membership still written)")
        return None
    try:
        import gseapy as gp
    except Exception as e:
        print(f"  [C] gseapy unavailable ({e}) -> ORA disabled")
        return None
    libs = [("Reactome", args.reactome_lib), ("GO_BP", args.gobp_lib),
            ("BioPlanet", args.bioplanet_lib)]
    genesets = {}
    for tag, lib in libs:
        try:
            genesets[tag] = gp.get_library(name=lib, organism=args.organism)
            print(f"  [C][lib] {lib}: {len(genesets[tag])} terms")
        except Exception as e:
            print(f"  [C][lib] WARNING could not load {lib}: {e}")
    if not genesets:
        print("  [C] no libraries loaded -> ORA disabled")
        return None
    prot2gene = load_uniprot_map(Path(args.uniprot_map))
    cache_prot = cache_gene = None
    if args.universe_cache_prefix.strip():
        pref = Path(args.universe_cache_prefix)
        cache_prot = Path(str(pref) + "_proteins.txt")
        cache_gene = Path(str(pref) + "_genes.txt")
    protein_univ = build_global_protein_universe(Path(args.support_dir), cache_prot)
    if cache_gene and cache_gene.exists() and cache_gene.stat().st_size > 0:
        gene_univ = {g for g in pd.read_csv(cache_gene, header=None)[0].astype(str).str.strip() if g}
    else:
        gene_univ = map_ids_to_genes(protein_univ, prot2gene)
        if cache_gene:
            cache_gene.parent.mkdir(parents=True, exist_ok=True)
            pd.Series(sorted(gene_univ)).to_csv(cache_gene, index=False, header=False)
    gene_bg = sorted(gene_univ)
    gene_bg_set = set(gene_bg)
    pbs = {tag: compute_pathway_bg_sizes(gs, gene_bg_set) for tag, gs in genesets.items()}
    print(f"  [C] background: {len(gene_bg)} genes | {len(protein_univ)} proteins")
    return OraContext(genesets, gene_bg, gene_bg_set, prot2gene, pbs,
                      args.min_hits, args.min_pathway_size, args.max_pathway_size, args.alpha)


def ora_for_genes(genes: List[str], ctx: OraContext) -> pd.DataFrame:
    q = sorted(g for g in genes if g in ctx.gene_bg_set)
    frames = []
    for tag, gs in ctx.genesets.items():
        res = normalize_enrich_df(run_ora(q, gs, ctx.gene_bg), len(ctx.gene_bg), len(q),
                                  ctx.pathway_bg_sizes[tag], ctx.min_hits,
                                  ctx.min_size, ctx.max_size)
        if not res.empty:
            res = res[res["FDR"] <= ctx.alpha].copy()
            res.insert(0, "library", tag)
            frames.append(res)
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True)
    return out.sort_values("score", ascending=False).reset_index(drop=True)


def plot_module_annotation(top_terms_df: pd.DataFrame, out_png: Path, title: str,
                           per_module: int = 4) -> None:
    if top_terms_df.empty:
        return
    rows = []
    for (mid, status), g in top_terms_df.groupby(["module", "status"]):
        for _, t in g.sort_values("neglog10_FDR", ascending=False).head(per_module).iterrows():
            rows.append((f"[{status[:4]} M{mid}] {t['Term'][:42]}", t["neglog10_FDR"],
                         status, t.get("__hits__", 5)))
    if not rows:
        return
    rows = rows[::-1]
    labels = [r[0] for r in rows]
    vals = [r[1] for r in rows]
    cols = ["#e74c3c" if r[2] == "emergent" else "#2980b9" for r in rows]
    plt.figure(figsize=(8.5, max(3.5, 0.32 * len(rows))))
    plt.barh(range(len(rows)), vals, color=cols, alpha=0.85)
    plt.yticks(range(len(rows)), labels, fontsize=6.5)
    plt.xlabel("−log10 FDR")
    plt.title(title, fontsize=9)
    plt.legend(handles=[
        Line2D([0], [0], marker="s", ls="", color="#e74c3c", label="emergent (disease)"),
        Line2D([0], [0], marker="s", ls="", color="#2980b9", label="lost (NH)")],
        fontsize=7, loc="lower right", framealpha=0.6)
    plt.tight_layout(); plt.savefig(out_png, dpi=150); plt.close()


def analysis_annotate(groups, reference, jthr, min_mod_size, top_terms,
                      ctx: Optional[OraContext], out_base, fig_base) -> None:
    print("\n[C] Annotating emergent / lost modules")
    out_base = Path(out_base) / "module_annotation"; fig_base = Path(fig_base) / "module_annotation"
    safe_mkdir(out_base); safe_mkdir(fig_base)
    membership: List[dict] = []
    enrich_rows: List[dict] = []
    summary_rows: List[dict] = []

    for (ct, scope, kde), cond_paths in sorted(groups.items()):
        if reference not in cond_paths:
            continue
        ref = load_network(cond_paths[reference], ct, reference)
        for cond, path in cond_paths.items():
            if cond == reference:
                continue
            dz = load_network(path, ct, cond)
            emergent, lost, matched = match_modules(ref.modules, dz.modules, jthr)

            tasks = [("emergent", mid, dz.modules[mid], cond) for mid in emergent]
            tasks += [("lost", mid, ref.modules[mid], reference) for mid in lost]
            grp_terms: List[dict] = []
            for status, mid, genes, src_cond in tasks:
                genes = sorted(genes)
                membership.append({
                    "cell_type": ct, "scope": scope, "kde": kde, "condition": cond,
                    "module": mid, "status": status, "module_source": src_cond,
                    "n_genes": len(genes), "genes": ";".join(genes)})
                if ctx is None or len(genes) < min_mod_size:
                    continue
                res = ora_for_genes(genes, ctx)
                if res.empty:
                    continue
                res = res.head(top_terms).copy()
                res["__hits__"] = res["Genes"].apply(
                    lambda s: len([g for g in str(s).split(";") if g.strip()]))
                top1 = res.iloc[0]
                summary_rows.append({
                    "cell_type": ct, "scope": scope, "kde": kde, "condition": cond,
                    "module": mid, "status": status, "n_genes": len(genes),
                    "top_term": top1["Term"], "top_library": top1["library"],
                    "top_FDR": top1["FDR"], "top_OR": top1["OR"]})
                for _, t in res.iterrows():
                    row = {"cell_type": ct, "scope": scope, "kde": kde, "condition": cond,
                           "module": mid, "status": status, "n_genes": len(genes), **t.to_dict()}
                    enrich_rows.append(row)
                    grp_terms.append(row)

            if grp_terms:
                sub_fig = fig_base / sanitize(ct) / scope / kde
                safe_mkdir(sub_fig)
                plot_module_annotation(
                    pd.DataFrame(grp_terms),
                    sub_fig / f"module_pathways_{sanitize(cond)}.png",
                    title=f"Emergent/lost module pathways — {ct} | {cond} vs {reference}")

    if membership:
        pd.DataFrame(membership).to_csv(out_base / "module_membership.csv", index=False)
    if enrich_rows:
        pd.DataFrame(enrich_rows).to_csv(out_base / "module_enrichment_all.csv", index=False)
    if summary_rows:
        pd.DataFrame(summary_rows).to_csv(out_base / "module_top_term_summary.csv", index=False)
    print(f"  -> {len(membership)} modules annotated "
          f"({'ORA on' if ctx else 'membership only;'} "
          f"{len(summary_rows)} with enrichment)")


# ============================================================
# ANALYSIS D — microenvironment -> network signalling backbone
# ============================================================
def read_backbone_targets(target_dir, ct, scope, kde, cond, reference,
                          mode, top_n) -> Dict[str, float]:
    """Read the sink genes: gained knockdown targets (disease) or lost genes (NH)."""
    base = Path(target_dir) / sanitize(ct) / scope / kde
    if mode == "gained":
        f = base / f"target_candidates_{sanitize(cond)}_vs_{sanitize(reference)}.csv"
        if not f.exists():
            return {}
        df = pd.read_csv(f)
        if "node" not in df.columns or "target_score" not in df.columns:
            return {}
        df = df.sort_values("target_score", ascending=False).head(top_n)
        return dict(zip(df["node"].astype(str), df["target_score"].astype(float)))
    # lost: genes present in NH but lost in disease (restore_candidates from 05)
    f = base / f"restore_candidates_{sanitize(cond)}.csv"
    if not f.exists():
        return {}
    df = pd.read_csv(f)
    if "node" not in df.columns:
        return {}
    sc = "nh_betweenness" if "nh_betweenness" in df.columns else (
        "nh_degree_cent" if "nh_degree_cent" in df.columns else None)
    if sc:
        df = df.sort_values(sc, ascending=False)
    df = df.head(top_n)
    vals = df[sc].astype(float) if sc else pd.Series(1.0, index=df.index)
    return dict(zip(df["node"].astype(str), vals))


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
    with a barycenter ordering pass to reduce crossings. y in [0,1].
    Every node in `nodes` gets a position, even if isolated (e.g. a receptor
    that is itself a target -> zero-length path -> no edges)."""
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


def draw_backbone(net, bb, lig_layer, tgt_scores, mode, out_png, title) -> None:
    """lig_layer: list of (sender, ligand, receptor_node, flow)."""
    pos = _layer_positions(bb["nodes"], bb["edges"], bb["entry"])
    if not pos:
        return
    entry = bb["entry"]
    reached = bb["reached"]
    inter = set(pos) - entry - reached

    # ligand / sender columns to the left of receptors (x = -1, -2)
    lig_pos: Dict[str, Tuple[float, float]] = {}
    snd_pos: Dict[str, Tuple[float, float]] = {}
    lig_meta: Dict[str, tuple] = {}
    by_rec: Dict[str, List[tuple]] = defaultdict(list)
    for sender, ligand, rnode, flow in lig_layer:
        by_rec[rnode].append((sender, ligand, flow))
    for rnode, items in by_rec.items():
        ry = pos.get(rnode, (0, 0.5))[1]
        offs = np.linspace(-0.05, 0.05, len(items)) if len(items) > 1 else [0.0]
        for (sender, ligand, flow), off in zip(items, offs):
            lid = f"LIG::{ligand}::{rnode}"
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

    # intracellular edges (receptor -> ... -> target direction)
    for a, b in bb["edges"]:
        if a in pos and b in pos:
            w = net.G[a][b].get("weight", 1.0) if net.G.has_edge(a, b) else 1.0
            edge(pos[a], pos[b], "#9aa0a6", 0.8 + 1.6 * min(w, 1.0), 0.7)
    # sender -> ligand -> receptor
    for lid, (sender, ligand, rnode, flow) in lig_meta.items():
        if rnode in pos:
            edge(lig_pos[lid], pos[rnode], cell_color(sender), 1.4, 0.8)
        sid = f"CELL::{sender}::{ligand}::{rnode}"
        if sid in snd_pos:
            edge(snd_pos[sid], lig_pos[lid], cell_color(sender), 1.0, 0.5, style="-")

    def scatter(nodes, posd, marker, color, size, ec="white"):
        nodes = [n for n in nodes if n in posd]
        if not nodes:
            return
        xs = [posd[n][0] for n in nodes]
        ys = [posd[n][1] for n in nodes]
        cols = color(nodes) if callable(color) else [color] * len(nodes)
        ax.scatter(xs, ys, marker=marker, s=size, c=cols, edgecolors=ec,
                   linewidths=0.6, zorder=4)

    scatter(list(inter), pos, "o", "#c7ccd1", 90)
    scatter(list(entry), pos, "s", "#E8872A", 150)
    tgt_color = "#e74c3c" if mode == "gained" else "#2980b9"
    scatter(list(reached), pos, "o", tgt_color, 240)
    scatter(list(lig_pos), lig_pos, "D", "#2ca02c", 70)
    scatter(list(snd_pos), snd_pos, "o",
            lambda ns: [cell_color(n.split("::")[1]) for n in ns], 120)

    # labels
    for n in inter:
        if n in pos:
            ax.text(pos[n][0], pos[n][1] + 0.018, n, ha="center", va="bottom",
                    fontsize=6.5, color="#444")
    for n in entry:
        if n in pos:
            ax.text(pos[n][0], pos[n][1] + 0.022, n, ha="center", va="bottom",
                    fontsize=7.5, color="#b35900", fontweight="bold")
    for n in reached:
        if n in pos:
            ax.text(pos[n][0] + 0.05, pos[n][1], f"{n}", ha="left", va="center",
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

    # column captions
    ax.text(-2.0, 1.02, "senders", ha="center", fontsize=8, color="#666")
    ax.text(-1.0, 1.02, "ligands", ha="center", fontsize=8, color="#666")
    ax.text(0.0, 1.02, "receptors", ha="center", fontsize=8, color="#666")
    ax.text(xmax, 1.02, f"{'gained' if mode == 'gained' else 'lost'} targets",
            ha="center", fontsize=8, color=tgt_color)
    ax.set_xlim(-2.7, xmax + 0.9)
    ax.set_ylim(-0.03, 1.07)
    ax.set_title(title, fontsize=10)
    plt.tight_layout()
    plt.savefig(out_png, dpi=160)
    plt.close()


def analysis_backbone(groups, ccc_df, target_dir, reference, modes,
                      top_targets, max_path_len, max_lig, out_base, fig_base) -> None:
    print("\n[D] Microenvironment -> network signalling backbone")
    out_base = Path(out_base) / "backbone"; fig_base = Path(fig_base) / "backbone"
    safe_mkdir(out_base); safe_mkdir(fig_base)
    if target_dir is None:
        print("  [D] skipped: --target_dir not provided")
        return
    ccc_targets = set(ccc_df["target"].unique()) if not ccc_df.empty else set()

    for (ct, scope, kde), cond_paths in sorted(groups.items()):
        if reference not in cond_paths:
            continue
        ccc_ct = match_ccc_ct(ct, ccc_targets)
        for cond, path in cond_paths.items():
            if cond == reference:
                continue
            for mode in modes:
                if mode == "gained":
                    net = load_network(path, ct, cond)
                    rec_cond = cond
                else:
                    net = load_network(cond_paths[reference], ct, reference)
                    rec_cond = reference
                tgt_scores = read_backbone_targets(
                    target_dir, ct, scope, kde, cond, reference, mode, top_targets)
                if not tgt_scores:
                    continue
                rec_info = ccc_incoming(ccc_df, ccc_ct, rec_cond) if ccc_ct else {}
                rec_node = {r: match_receptor_to_net(r, net.G) for r in rec_info}
                rec_node = {r: n for r, n in rec_node.items() if n is not None}
                rec_nodes = set(rec_node.values())
                tgt_nodes = [t for t in tgt_scores if t in net.G]
                bb = minimal_backbone(net.G, rec_nodes, tgt_nodes, max_path_len)
                if bb is None:
                    continue

                # ligand layer only for receptors that became entry points
                node_to_recnames = defaultdict(list)
                for r, n in rec_node.items():
                    node_to_recnames[n].append(r)
                lig_layer = []
                for enode in bb["entry"]:
                    for rname in node_to_recnames.get(enode, [enode]):
                        for ligand, sender, flow in top_lr_for_receptor(
                                ccc_df, ccc_ct, rec_cond, rname, max_lig):
                            lig_layer.append((sender, ligand, enode, flow))

                sub_out = out_base / sanitize(ct) / scope / kde
                sub_fig = fig_base / sanitize(ct) / scope / kde
                safe_mkdir(sub_out); safe_mkdir(sub_fig)
                tag = f"{sanitize(cond)}_{mode}"

                # node / edge tables (for Cytoscape etc.)
                roles = {}
                for n in bb["nodes"]:
                    roles[n] = ("receptor" if n in bb["entry"] else
                                "target" if n in bb["reached"] else "intermediate")
                node_rows = [{"node": n, "role": roles[n],
                              "target_score": tgt_scores.get(n, np.nan)}
                             for n in bb["nodes"]]
                for sender, ligand, enode, flow in lig_layer:
                    node_rows.append({"node": ligand, "role": "ligand",
                                      "sender": sender, "ccc_flow": flow,
                                      "into_receptor": enode})
                pd.DataFrame(node_rows).to_csv(
                    sub_out / f"backbone_{tag}_nodes.csv", index=False)
                edge_rows = [{"source": a, "target": b, "type": "intracellular",
                              "weight": net.G[a][b].get("weight", 1.0)}
                             for a, b in bb["edges"]]
                for sender, ligand, enode, flow in lig_layer:
                    edge_rows.append({"source": ligand, "target": enode,
                                      "type": "ligand_receptor", "weight": flow})
                    edge_rows.append({"source": sender, "target": ligand,
                                      "type": "sender_ligand", "weight": flow})
                pd.DataFrame(edge_rows).to_csv(
                    sub_out / f"backbone_{tag}_edges.csv", index=False)

                draw_backbone(
                    net, bb, lig_layer, tgt_scores, mode,
                    sub_fig / f"backbone_{tag}.png",
                    title=(f"Microenvironment → {network_ct_to_ccc_ct(ct)} backbone to "
                           f"{'gained' if mode == 'gained' else 'lost'} targets | "
                           f"{cond} vs {reference}"))
                print(f"  [D] {network_ct_to_ccc_ct(ct)} | {cond} | {mode}: "
                      f"{len(bb['reached'])}/{len(tgt_nodes)} targets reached, "
                      f"{len(bb['nodes'])} backbone nodes, "
                      f"{len(bb['unreached'])} unreached")


# ============================================================
# Main
# ============================================================
def main() -> None:
    ap = argparse.ArgumentParser(
        description="Couple CCC<->modules, target matrix, and module annotation")
    ap.add_argument("--net_dir", required=True,
                    help="scphuEGO networks root (same as 05 --net_dir)")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--fig_dir", required=True)
    ap.add_argument("--analyses", nargs="+",
                    default=["couple", "matrix", "annotate", "backbone"],
                    choices=["couple", "matrix", "annotate", "backbone"])

    ap.add_argument("--conditions", nargs="+",
                    default=["DCM", "HCM", "MI_fibrotic", "MI_ischaemic", "NH"])
    ap.add_argument("--reference", default="NH")
    ap.add_argument("--scopes", nargs="+", default=["global"])
    ap.add_argument("--kde_tags", nargs="*", default=None)
    ap.add_argument("--jaccard-thr", dest="jaccard_thr", type=float, default=0.25)

    # A — CCC
    ap.add_argument("--ccc_results", default=None,
                    help="CCC after-phuego results root (e.g. .../results/CCC_results_v3)")
    ap.add_argument("--ccc_subdir", default="custom_layers_top20_receptors")
    ap.add_argument("--cond-folder", dest="cond_folder", action="append", metavar="COND=FOLDER",
                    default=None, help="Condition -> CCC results folder; repeatable, replaces the "
                                       "built-in COND_TO_FOLDER map (nf-cell2organoid)")
    ap.add_argument("--ccc_mode", default="global")

    # B — target matrix
    ap.add_argument("--target_dir", default=None,
                    help="05_scnetwork_analysis.py out_dir (target_candidates_*.csv)")
    ap.add_argument("--top_genes", type=int, default=40)

    # D — signalling backbone
    ap.add_argument("--backbone_modes", nargs="+", default=["gained", "lost"],
                    choices=["gained", "lost"])
    ap.add_argument("--top_targets", type=int, default=12,
                    help="sink genes per backbone (gained targets / lost genes)")
    ap.add_argument("--max_path_len", type=int, default=6,
                    help="max hops from a receptor to a target")
    ap.add_argument("--max_ligands_per_receptor", type=int, default=2)

    # C — ORA
    ap.add_argument("--support_dir", default=None)
    ap.add_argument("--uniprot_map", default=None)
    ap.add_argument("--universe_cache_prefix", default="")
    ap.add_argument("--reactome_lib", default="Reactome_Pathways_2024")
    ap.add_argument("--gobp_lib", default="GO_Biological_Process_2025")
    ap.add_argument("--bioplanet_lib", default="BioPlanet_2019")
    ap.add_argument("--organism", default="Human")
    ap.add_argument("--alpha", type=float, default=0.01)
    ap.add_argument("--min_hits", type=int, default=3)
    ap.add_argument("--min_pathway_size", type=int, default=10)
    ap.add_argument("--max_pathway_size", type=int, default=0)
    ap.add_argument("--min_module_size", type=int, default=5)
    ap.add_argument("--top_terms", type=int, default=15)

    args, _ = ap.parse_known_args()
    if args.cond_folder:  # nf-cell2organoid: --cond-folder replaces the built-in map
        COND_TO_FOLDER.clear()
        for item in args.cond_folder:
            cond, sep, folder = item.partition("=")
            if not sep or not cond.strip() or not folder.strip():
                raise SystemExit(f"--cond-folder: expected COND=FOLDER, got '{item}'")
            COND_TO_FOLDER[cond.strip()] = folder.strip()
    out_dir, fig_dir = Path(args.out_dir), Path(args.fig_dir)
    safe_mkdir(out_dir); safe_mkdir(fig_dir)

    print(f"[INFO] analyses: {args.analyses}")
    print(f"[INFO] reference: {args.reference} | conditions: {args.conditions}")

    need_net = {"couple", "annotate", "backbone"} & set(args.analyses)
    groups = discover_networks(args.net_dir, args.conditions, args.scopes, args.kde_tags) \
        if need_net else {}

    # CCC is shared by couple + backbone; load once
    ccc_df = pd.DataFrame()
    if ({"couple", "backbone"} & set(args.analyses)) and args.ccc_results:
        ccc_df = load_ccc(args.ccc_results, args.conditions, args.ccc_mode, args.ccc_subdir)
        print(f"[INFO] CCC rows: {len(ccc_df)} | "
              f"targets: {sorted(ccc_df['target'].unique()) if not ccc_df.empty else []}")

    if "couple" in args.analyses:
        if args.ccc_results:
            analysis_couple(groups, ccc_df, args.reference, args.jaccard_thr, out_dir, fig_dir)
        else:
            print("[A] skipped: --ccc_results not provided")

    if "matrix" in args.analyses:
        if args.target_dir:
            analysis_target_matrix(args.target_dir, out_dir, fig_dir, args.top_genes)
        else:
            print("[B] skipped: --target_dir not provided")

    if "annotate" in args.analyses:
        ctx = build_ora_context(args)
        analysis_annotate(groups, args.reference, args.jaccard_thr,
                          args.min_module_size, args.top_terms, ctx, out_dir, fig_dir)

    if "backbone" in args.analyses:
        if args.ccc_results and args.target_dir:
            analysis_backbone(groups, ccc_df, args.target_dir, args.reference,
                              args.backbone_modes, args.top_targets, args.max_path_len,
                              args.max_ligands_per_receptor, out_dir, fig_dir)
        else:
            print("[D] skipped: needs both --ccc_results and --target_dir")

    print(f"\n[DONE] tables -> {out_dir}\n       figures -> {fig_dir}")


if __name__ == "__main__":
    main()