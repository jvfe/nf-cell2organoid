#!/usr/bin/env python3
"""
11_enrichment_diff_vs_reference.py (originally 11_enrichment_diff_vs_NH.py; the author's
07.03_enrichment_diff_vs_NH.py)

Differential pathway enrichment, each condition vs the reference condition (--baseline), per
cell type. Drop-in replacement for the permutation step of the author's earlier script: writes
    ORxFDR__<reference>_vs_<cond>__alpha<a>__ALL.csv
with the new test columns. Columns of the reference network are prefixed ref_, those of the
other condition dis_.

WHY THE CHANGE
  The old permutation null drew random gene sets from the whole background. Random sets almost
  never enrich anything, so the null Δ was ~0 for every term, every term got p = 1/(n_perm+1),
  BH left q = 0.0099 for all of them, and `sig_perm` reduced to |Δ| >= 25 — a gate on a score
  (log2 OR x -log10 FDR) that grows with network size.

THE TEST (per cell type, per library, per reference-vs-condition pair)
  Genes in both networks cannot tell the two conditions apart, so the test uses only genes
  unique to one network (symmetric difference):

                         in term     not in term
      reference-only genes   a            b
      condition-only genes   c            d

  * p_diff  : two-sided Fisher exact test on [[a, b], [c, d]]
  * diff_OR : (a+.5)(d+.5) / ((b+.5)(c+.5))   (Haldane-corrected; >1 = reference advantage)
  * q_diff  : BH over the tested terms (terms with FDR <= alpha in either network)
  * sig_diff: q_diff < Q_ALPHA  AND  diff_OR >= MIN_DIFF_OR or <= 1/MIN_DIFF_OR
              AND  a + c >= MIN_HITS  AND  sign(log diff_OR) == sign(Δ)
  Both gates are needed: q alone flags large-network, small-effect terms; diff_OR alone flags
  small terms with no support. Δ = ref_score - dis_score is kept for colouring the heatmap.

  Caveat for the Methods: network genes are not independent draws (they are connected by
  construction), so p_diff is a calibrated *ranking* statistic rather than an exact error rate.

OUTPUT  <out_dir>/<scope>/<kde>/<library>/<cell_type>/ORxFDR__<reference>_vs_<cond>__alpha<a>__ALL.csv
        <out_dir>/decision_summary__<reference>_vs_diseases_fisher.csv
"""
import glob
import argparse
import re
from pathlib import Path
from typing import Dict, List, Set

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

NODE_FILENAME = "module_net_nodes_attribute.csv"
UNIPROT_RE = re.compile(r"^[A-NR-Z][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]{5}$|^A0A")
GENE_COLS = ["Protein_GeneName", "protein_genename", "GeneName", "gene", "Gene", "symbol", "Symbol",
             "Protein", "protein", "node", "Node", "name", "Name"]


# ── IO helpers (same conventions as 07 / 07.01) ─────────────────────────────
def load_node_set(f: Path) -> Set[str]:
    cols = list(pd.read_csv(f, nrows=0).columns)
    col = next((c for c in GENE_COLS if c in cols), cols[0])
    g = pd.read_csv(f, usecols=[col], dtype=str)[col].dropna().str.strip()
    return set(g[g != ""])


def load_uniprot_map(path: Path) -> Dict[str, Set[str]]:
    df = pd.read_csv(path, sep="\t", dtype=str, header=None)
    if df.iloc[0, 0] in {"Protein", "protein"}:
        df = df.iloc[1:]
    df = df.iloc[:, :2].dropna(); df.columns = ["p", "g"]
    mp: Dict[str, Set[str]] = {}
    for p, g in zip(df.p.str.strip(), df.g.str.strip()):
        mp.setdefault(p, set()).add(g)
    return mp


def to_genes(ids: Set[str], p2g: Dict[str, Set[str]]) -> Set[str]:
    out = set()
    for x in ids:
        if x in p2g:
            out |= p2g[x]
        elif not UNIPROT_RE.match(x):
            out.add(x)
    return out


def find_networks(net_dir: Path, scope: str, kde: str) -> pd.DataFrame:
    rows = []
    # fixed depth, so condition folders that are links are followed (rglob does not follow them)
    for f in map(Path, glob.glob(str(net_dir / "*" / "*" / "*" / "increased" / "*" / "networks" / NODE_FILENAME))):
        p = f.parts
        try:
            i = p.index("networks")
        except ValueError:
            continue
        if p[i - 1] != kde or p[i - 2] != "increased" or p[i - 4] != scope:
            continue
        exp, cond = p[i - 3], p[i - 5]
        ct = exp.split("_seed_nodes")[0] if "_seed_nodes" in exp else exp.split("__")[0]
        rows.append(dict(cond=cond, cell_type=ct, exp=exp, node_file=str(f)))
    return pd.DataFrame(rows)


# ── ORA (gseapy, identical call to 07 / 07.01) ─────────────────────────────
def run_ora(genes: List[str], gene_sets: dict, background: List[str]) -> pd.DataFrame:
    import gseapy as gp
    if len(genes) < 3:
        return pd.DataFrame()
    enr = gp.enrich(gene_list=genes, gene_sets=gene_sets, background=background,
                    outdir=None, cutoff=1.0, verbose=False)
    res = getattr(enr, "results", None)
    # Local change: gseapy returns an empty list, not a DataFrame, when no term overlaps the list
    return res if isinstance(res, pd.DataFrame) else pd.DataFrame()


def normalize(res: pd.DataFrame) -> pd.DataFrame:
    cols = ["Term", "FDR", "OR", "score"]
    if res is None or res.empty:
        return pd.DataFrame(columns=cols)
    d = res.rename(columns={"Adjusted P-value": "FDR", "Odds Ratio": "OR"})
    d["FDR"] = pd.to_numeric(d["FDR"], errors="coerce")
    d["OR"] = pd.to_numeric(d["OR"], errors="coerce")
    d = d.dropna(subset=["Term", "FDR", "OR"])
    d["score"] = np.log2(np.maximum(d.OR, 1e-300)) * -np.log10(np.maximum(d.FDR, 1e-300))
    return d[cols]


# ── differential test ──────────────────────────────────────────────────────
def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return p
    o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1.0)
    return out


def diff_test(terms: List[str], gene_sets: dict, nh_only: Set[str], dis_only: Set[str],
              bg: Set[str]) -> pd.DataFrame:
    nA, nB = len(nh_only), len(dis_only)
    rows = []
    for t in terms:
        gs = set(gene_sets.get(t, ())) & bg
        a = len(nh_only & gs); c = len(dis_only & gs)
        b = nA - a; d = nB - c
        if nA == 0 or nB == 0:
            p = 1.0
        else:
            _, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        orr = (a + 0.5) * (d + 0.5) / ((b + 0.5) * (c + 0.5))
        rows.append(dict(Term=t, a_hits=a, b_rest=b, c_hits=c, d_rest=d, diff_OR=orr, p_diff=p))
    df = pd.DataFrame(rows)
    df["q_diff"] = bh(df.p_diff.values) if len(df) else []
    return df


def compare(nh_g, dis_g, gs, bg_list, bg_set, alpha, q_alpha, min_or, min_hits):
    nh_q = sorted(nh_g & bg_set); dis_q = sorted(dis_g & bg_set)
    REF = normalize(run_ora(nh_q, gs, bg_list)).rename(columns={"FDR": "ref_FDR", "OR": "ref_OR", "score": "ref_score"})
    DS = normalize(run_ora(dis_q, gs, bg_list)).rename(columns={"FDR": "dis_FDR", "OR": "dis_OR", "score": "dis_score"})
    REF = REF[REF.ref_FDR <= alpha]; DS = DS[DS.dis_FDR <= alpha]
    m = REF.merge(DS, on="Term", how="outer")
    if m.empty:
        return m, len(nh_q), len(dis_q), 0, 0
    for c in ["ref_score", "dis_score"]:
        m[c] = m[c].fillna(0.0)
    m["delta_ref_minus_dis"] = m.ref_score - m.dis_score
    nh_only, dis_only = set(nh_q) - set(dis_q), set(dis_q) - set(nh_q)
    t = diff_test(m.Term.tolist(), gs, nh_only, dis_only, bg_set)
    m = m.merge(t, on="Term", how="left")
    eff = (m.diff_OR >= min_or) | (m.diff_OR <= 1 / min_or)
    agree = np.sign(np.log(m.diff_OR)) == np.sign(m.delta_ref_minus_dis)
    m["sig_diff"] = (m.q_diff < q_alpha) & eff & ((m.a_hits + m.c_hits) >= min_hits) & agree
    m["n_ref_only"], m["n_dis_only"] = len(nh_only), len(dis_only)
    return m.sort_values("delta_ref_minus_dis", ascending=False), len(nh_q), len(dis_q), len(nh_only), len(dis_only)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--net_dir", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--uniprot_map", required=True)
    ap.add_argument("--gene_universe_file", required=True, help="one gene per line (support045 resnikbma genes)")
    ap.add_argument("--baseline", required=True, help="the reference condition")
    ap.add_argument("--diseases", nargs="+", required=True, help="the conditions compared with the reference")
    ap.add_argument("--scope", default="global")
    ap.add_argument("--kde", default="KDE_0.7")
    ap.add_argument("--reactome_lib", default="Reactome_Pathways_2024")
    ap.add_argument("--gobp_lib", default="GO_Biological_Process_2025")
    ap.add_argument("--bioplanet_lib", default="BioPlanet_2019")
    ap.add_argument("--libs", nargs="+", default=["Reactome", "GO_BP", "BioPlanet"])
    ap.add_argument("--organism", default="Human")
    ap.add_argument("--alpha", type=float, default=0.01, help="ORA FDR to call a term enriched")
    ap.add_argument("--q_alpha", type=float, default=0.05, help="BH threshold for the differential test")
    ap.add_argument("--min_diff_or", type=float, default=2.0)
    ap.add_argument("--min_hits", type=int, default=3)
    args, _ = ap.parse_known_args(argv)

    import gseapy as gp
    names = {"Reactome": args.reactome_lib, "GO_BP": args.gobp_lib, "BioPlanet": args.bioplanet_lib}
    libs = {k: gp.get_library(name=names[k], organism=args.organism) for k in args.libs}
    p2g = load_uniprot_map(Path(args.uniprot_map))
    bg_file = Path(args.gene_universe_file)
    if not bg_file.exists():
        # 07 / 07.01 write the cache as <prefix>_genes.txt; accept either layout
        alts = [bg_file.parent.parent / f"{bg_file.parent.name}_genes.txt",
                bg_file.with_name(bg_file.parent.name + "_genes.txt")]
        alt = next((a for a in alts if a.exists()), None)
        if alt is None:
            raise FileNotFoundError(f"gene universe not found: {bg_file} (also tried {', '.join(map(str, alts))}). "
                                    f"List the cache with: ls {bg_file.parent.parent}")
        print(f"[bg] {bg_file} not found -> using {alt}")
        bg_file = alt
    bg_list = sorted({g.strip() for g in bg_file.read_text().split() if g.strip()})
    bg_set = set(bg_list)
    print(f"[bg] {len(bg_list):,} genes | libs: {', '.join(f'{k}={len(v)}' for k, v in libs.items())}")

    nets = find_networks(Path(args.net_dir), args.scope, args.kde)
    print(f"[nets] {len(nets)} networks for {args.scope}/{args.kde}")
    out_root = Path(args.out_dir) / args.scope / args.kde
    summary = []
    for ct, g in nets.groupby("cell_type"):
        byc = dict(zip(g.cond, g.node_file))
        if args.baseline not in byc:
            continue
        nh_g = to_genes(load_node_set(Path(byc[args.baseline])), p2g)
        for dis in [d for d in args.diseases if d in byc]:
            dis_g = to_genes(load_node_set(Path(byc[dis])), p2g)
            for lib, gs in libs.items():
                m, nn, nd, no, do = compare(nh_g, dis_g, gs, bg_list, bg_set, args.alpha,
                                            args.q_alpha, args.min_diff_or, args.min_hits)
                od = out_root / lib / ct; od.mkdir(parents=True, exist_ok=True)
                m.to_csv(od / f"ORxFDR__{args.baseline}_vs_{dis}__alpha{args.alpha}__ALL.csv", index=False)
                ns = int(m.sig_diff.sum()) if len(m) else 0
                summary.append(dict(cell_type=ct, disease=dis, library=lib, ref_genes=nn, dis_genes=nd,
                                    ref_only=no, dis_only=do, n_terms_tested=len(m), n_sig_diff=ns,
                                    n_sig_ref=int((m.sig_diff & (m.delta_ref_minus_dis > 0)).sum()) if len(m) else 0,
                                    n_sig_dis=int((m.sig_diff & (m.delta_ref_minus_dis < 0)).sum()) if len(m) else 0))
                print(f"  {ct:16s} {dis:13s} {lib:9s} ref-only {no:4d} | dis-only {do:4d} | "
                      f"tested {len(m):4d} | sig {ns:3d}")
    pd.DataFrame(summary).to_csv(Path(args.out_dir) / f"decision_summary__{args.baseline}_vs_diseases_fisher.csv", index=False)
    print(f"[DONE] {out_root}")


if __name__ == "__main__":
    main()
