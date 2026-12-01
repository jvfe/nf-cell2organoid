#!/usr/bin/env python3
"""
12_enrichment_organise_heatmaps.py (the author's organize_enrichment_by_commonality.py)

Organize reference-vs-condition pathway enrichment (ORxFDR ... __ALL.csv, step 11) into an
interpretable commonality / condition-specificity structure, for every cell
type at once, and render a styled Δ(reference − condition) heatmap per cell type.
"Healthy" below means more enriched in the reference condition (--baseline), "disease" more
enriched in the other conditions.

Four ordered bands (each pathway appears once):

  1. COMMON HEALTHY               sig & reference-advantaged (Δ>0) in >= MIN_UNIVERSAL conds
                                  -> top N by mean significant Δ
  2. CONDITION-SPECIFIC HEALTHY    reference-advantaged but NOT common; the most
                                  condition-distinctive healthy pathways
                                  -> top N by specificity, tagged by condition
  3. COMMON DISEASE               sig & disease-advantaged (Δ<0) in >= MIN_UNIVERSAL conds
                                  -> top N by mean significant Δ
  4. CONDITION-SPECIFIC DISEASE    -> top K disease pathways PER condition by specificity

  Δ = ref_score - dis_score  (`delta_ref_minus_dis`):  Δ>0 healthy (green), Δ<0 disease (red)
  sig = `sig_perm` (permutation-significant differential).
  specificity(cond) = Δ_cond - mean(Δ in other conditions present)

  Near-identical Δ-profiles are collapsed via _dedup_by_profile() (cosine > 0.999)
  within each band's candidate list, so redundant sub-pathways don't crowd the plot.

Self-resolving: --root points at the Reactome dir holding per-cell-type subdirs.
Cell types and conditions are auto-discovered from filenames.

Notebook-safe: import and call `run(...)`, or it ignores Jupyter's injected args.

Tables  -> <out-dir>/<cell_type>/...
Figures -> <fig-dir>/<cell_type>__delta_heatmap_organized.png   (with --plot)
"""

from __future__ import annotations
import argparse, re, sys
from pathlib import Path
import numpy as np
import pandas as pd

# --------------------------------------------------------------------------- config
BASELINE = "reference"   # set by --baseline (set_baseline)
FNAME_RE = re.compile(r"ORxFDR__reference_vs_(?P<cond>.+?)__alpha.+?__ALL.*\.csv$")
DELTA_COL = "delta_ref_minus_dis"
SIG_COL_PREFERENCE = ["sig_diff", "sig_perm"]   # sig_diff = Fisher differential test (07.03); sig_perm = legacy
SIG_CAPTIONS = {
    "sig_diff": "\u2605 differential (Fisher on network-specific genes, BH q<0.05, diff-OR \u22652)   |   - not enriched in either",
    "sig_perm": "\u2605 permutation-significant differential (legacy)   |   - not enriched in either",
}

COND_COLORS: dict[str, str] = {}   # conditions are coloured from FALLBACK_PALETTE in --cond-order
FALLBACK_PALETTE = ["#2E86C1", "#CA6F1E", "#7D3C98", "#1ABC9C", "#C0392B", "#5D6D7E"]

BAND_STYLE = {  # band -> (label, bg tint, text colour, bold labels?)
    "common_healthy":  ("More enriched in reference — common",      "#E8F0FE", "#1A56DB", True),
    "diff_healthy":    ("More enriched in reference — condition-specific",  "#EAF2FF", "#1A56DB", True),
    "common_disease":  ("More enriched in disease — common",         "#FDECEA", "#C0392B", False),
    "diff_disease":    ("More enriched in disease — by condition",   "#FEF1EF", "#C0392B", False),
}


def set_baseline(name: str) -> None:
    """Reference condition: which ORxFDR files are read and how the reference is named on the plots."""
    global BASELINE, FNAME_RE
    BASELINE = name
    FNAME_RE = re.compile(rf"ORxFDR__{re.escape(name)}_vs_(?P<cond>.+?)__alpha.+?__ALL.*\.csv$")
    for band in ("common_healthy", "diff_healthy"):
        label, *rest = BAND_STYLE[band]
        BAND_STYLE[band] = (label.replace("More enriched in reference", f"More enriched in {name}"), *rest)


# --------------------------------------------------------------------------- discovery / IO
def discover_celltypes(root: Path) -> dict[str, dict[str, Path]]:
    out: dict[str, dict[str, Path]] = {}
    for csv in sorted(root.rglob(f"ORxFDR__{BASELINE}_vs_*__ALL*.csv")):
        m = FNAME_RE.search(csv.name)
        if m:
            out.setdefault(csv.parent.name, {})[m.group("cond")] = csv
    return out


def pick_sig_col(cond_files: dict[str, Path], forced: str | None = None) -> str | None:
    """The significance column of the cell type's tables, or None when no table has terms: step 11
    writes only the ORA columns when neither network of a pair enriches any term."""
    cols = set().union(*(pd.read_csv(f, nrows=0).columns for f in cond_files.values()))
    if DELTA_COL not in cols:
        return None
    if forced:
        if forced not in cols:
            raise SystemExit(f"[error] --sig-col {forced} not in {sorted(cols)}")
        return forced
    for c in SIG_COL_PREFERENCE:
        if c in cols:
            return c
    raise SystemExit(f"[error] no significance column ({SIG_COL_PREFERENCE}) in {sorted(cols)}")


def load_matrices(cond_files: dict[str, Path], sig_col: str = "sig_diff"):
    conds = sorted(cond_files)
    delta, sig = {}, {}
    for c in conds:
        d = pd.read_csv(cond_files[c]).drop_duplicates("Term").set_index("Term")
        if DELTA_COL not in d.columns:     # no term enriched in either network of the pair
            d = d.iloc[0:0].assign(**{DELTA_COL: pd.Series(dtype=float)})
        delta[c] = d[DELTA_COL]
        sig[c] = (d[sig_col].astype(bool) if sig_col in d.columns
                  else pd.Series(False, index=d.index, dtype=bool))
    delta = pd.DataFrame(delta)
    # reindex each column to the union index with fill_value=False -> stays bool, no fillna downcast
    sig = pd.DataFrame({c: sig[c].reindex(delta.index, fill_value=False).astype(bool) for c in conds})
    return delta, sig, conds


# --------------------------------------------------------------------------- classify
def _dedup_by_profile(terms, delta, conds, thresh=0.999):
    """Drop terms whose Δ-profile (across conds) is ~identical (cosine>thresh)
    to one already kept. `terms` must be in rank order; keeps the first."""
    kept, profs = [], []
    for t in terms:
        v = delta.loc[t, conds].fillna(0.0).to_numpy(dtype=float)
        nv = np.linalg.norm(v); dup = False
        for kv in profs:
            nkv = np.linalg.norm(kv)
            if nv == 0 and nkv == 0:
                dup = True; break
            if nv and nkv and float(np.dot(v, kv) / (nv * nkv)) > thresh:
                dup = True; break
        if not dup:
            kept.append(t); profs.append(v)
    return kept


def classify(delta, sig, conds, n_common_healthy=5, n_diff_healthy=5,
             n_common_disease=5, n_disease_per_cond=3, min_universal=3,
             diff_healthy_per_cond=0):
    # a term missing from a reference-vs-X table was enriched in neither network -> its delta there is 0.
    # Use the 0-filled matrix for specificity; keep NaN in `delta` so the heatmap still shows "-".
    delta0 = delta.fillna(0.0)
    sig_delta = delta.where(sig)
    n_sig = sig.sum(axis=1)
    pos_sig = (sig_delta > 0).sum(axis=1)
    neg_sig = (sig_delta < 0).sum(axis=1)
    mean_sig_delta = sig_delta.mean(axis=1)

    rows, used = [], set()

    def emit(term, band, cond_tag, rank, score):
        used.add(term)
        rec = {"band": band, "band_label": BAND_STYLE[band][0], "condition_tag": cond_tag,
               "rank": rank, "pathway": term, "score": round(float(score), 2),
               "n_sig": int(n_sig[term])}
        for c in conds:
            rec[f"delta_{c}"] = (None if pd.isna(delta.at[term, c]) else round(float(delta.at[term, c]), 1))
            rec[f"sig_{c}"] = bool(sig.at[term, c])
        rows.append(rec)

    # 1) common healthy  (+ dedup)
    heal = mean_sig_delta[(n_sig >= min_universal) & (pos_sig >= min_universal) & (neg_sig == 0)] \
            .sort_values(ascending=False)
    heal_terms = _dedup_by_profile(heal.index.tolist(), delta, conds)[:n_common_healthy]
    for r, t in enumerate(heal_terms, 1):
        emit(t, "common_healthy", "shared", r, heal[t])

    # 3) common disease  (+ dedup; selected now so diff bands can exclude them)
    dise = mean_sig_delta[(n_sig >= min_universal) & (neg_sig >= min_universal) & (pos_sig == 0)] \
            .sort_values()
    common_disease = _dedup_by_profile(dise.index.tolist(), delta, conds)[:n_common_disease]
    used.update(common_disease)

    # 2) condition-specific healthy  (+ dedup)
    if diff_healthy_per_cond and diff_healthy_per_cond > 0:
        for c in conds:
            others = [o for o in conds if o != c]
            spec = delta0[c] - delta0[others].mean(axis=1)
            ser = spec[sig[c] & (delta[c] > 0)].dropna().sort_values(ascending=False)
            cands = _dedup_by_profile([t for t in ser.index if t not in used], delta, conds)
            for r, t in enumerate(cands[:diff_healthy_per_cond], 1):
                emit(t, "diff_healthy", c, r, spec[t])
    else:
        cand = []
        for c in conds:
            others = [o for o in conds if o != c]
            spec = delta0[c] - delta0[others].mean(axis=1)
            for t, s in spec[sig[c] & (delta[c] > 0)].dropna().items():
                if t not in used:
                    cand.append((t, c, s))
        cand.sort(key=lambda x: x[2], reverse=True)
        ranked = []
        seen = set()
        for t, c, s in cand:                      # keep best (term, cond) per term
            if t not in seen:
                seen.add(t); ranked.append((t, c, s))
        keep = set(_dedup_by_profile([t for t, _, _ in ranked], delta, conds))
        rank = 0
        for t, c, s in ranked:
            if t in used or t not in keep:
                continue
            rank += 1
            emit(t, "diff_healthy", c, rank, s)
            if rank >= n_diff_healthy:
                break

    # 3b) emit common disease
    for r, t in enumerate(common_disease, 1):
        rec = {"band": "common_disease", "band_label": BAND_STYLE["common_disease"][0],
               "condition_tag": "shared", "rank": r, "pathway": t,
               "score": round(float(mean_sig_delta[t]), 2), "n_sig": int(n_sig[t])}
        for c in conds:
            rec[f"delta_{c}"] = (None if pd.isna(delta.at[t, c]) else round(float(delta.at[t, c]), 1))
            rec[f"sig_{c}"] = bool(sig.at[t, c])
        rows.append(rec)

    # 4) condition-specific disease: top-K per condition  (+ dedup)
    for c in conds:
        others = [o for o in conds if o != c]
        spec = delta0[c] - delta0[others].mean(axis=1)
        ser = spec[sig[c] & (delta[c] < 0)].dropna().sort_values()
        cands = _dedup_by_profile([t for t in ser.index if t not in used], delta, conds)
        for r, t in enumerate(cands[:n_disease_per_cond], 1):
            emit(t, "diff_disease", c, r, spec[t])

    cols = (["band", "band_label", "condition_tag", "rank", "pathway", "score", "n_sig"]
            + [x for c in conds for x in (f"delta_{c}", f"sig_{c}")])
    return pd.DataFrame(rows, columns=cols)


# --------------------------------------------------------------------------- plotting
def _cell_color(v, vmax, cmap_pos, cmap_neg):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "#f6f6f6"
    frac = min(abs(v) / vmax, 1.0) if vmax else 0.0
    cmap = cmap_pos if v >= 0 else cmap_neg
    return cmap(0.12 + 0.80 * frac)


def plot_styled_heatmap(long, conds, title, out_png, star_caption=None, cond_colors=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch, Rectangle

    cmap_pos = matplotlib.colormaps["Greens"]
    cmap_neg = matplotlib.colormaps["Reds"]
    cond_colors = cond_colors or {}
    if long.empty:
        return

    vals = long[[f"delta_{c}" for c in conds]].to_numpy(dtype=float)
    vmax = np.nanmax(np.abs(vals))
    vmax = float(np.ceil(vmax / 10) * 10) if np.isfinite(vmax) else 1.0

    display = []
    for band in ["common_healthy", "diff_healthy", "common_disease", "diff_disease"]:
        sub = long[long["band"] == band]
        if sub.empty:
            continue
        display.append(("band", BAND_STYLE[band]))

        # Only the disease-by-condition band gets condition subtitles.
        # The following rows are already emitted by classify() in condition order,
        # so each subtitle marks the next block of ranked pathways for that condition.
        if band == "diff_disease":
            last_cond = None
            for _, r in sub.iterrows():
                cond_tag = str(r.get("condition_tag", ""))
                if cond_tag and cond_tag != "shared" and cond_tag != last_cond:
                    display.append(("cond_subtitle", cond_tag))
                    last_cond = cond_tag
                display.append(("row", r))
        else:
            for _, r in sub.iterrows():
                display.append(("row", r))

    n, ncol = len(display), len(conds)

    # Larger typography, matching the earlier plot style.
    FS_TITLE = 18
    FS_COL = 13.5
    FS_BAND = 14.0
    FS_COND_SUB = 12.0
    FS_PATHWAY = 17.0
    FS_CELL = 14.5
    FS_LEGEND = 13.5

    # Compact enrichment-value columns: small GAP keeps heatmap squares close.
    CW, GAP = 1.45, 0.02
    PITCH = CW + GAP
    TOTW = ncol * CW + max(ncol - 1, 0) * GAP
    xleft = lambda j: j * PITCH
    xmid = lambda j: j * PITCH + CW / 2

    LEFT = 10.2
    LABEL_X = -0.22

    fig, ax = plt.subplots(figsize=(6.8 + 1.70 * ncol, 0.58 * n + 3.25))
    ax.set_xlim(-LEFT, TOTW + 0.1)
    ax.set_ylim(-3.8, n + 0.85)
    ax.invert_yaxis()
    ax.axis("off")

    for j, c in enumerate(conds):
        ax.text(xmid(j), -0.45, c, ha="center", va="bottom", fontsize=FS_COL,
                fontweight="bold", color=cond_colors.get(c, "#333"))

    data_i = 0
    for i, (kind, payload) in enumerate(display):
        if kind == "band":
            label, bg, fg, _ = payload
            ax.add_patch(Rectangle((-LEFT, i - 0.45), LEFT + TOTW, 0.9, facecolor=bg,
                                    edgecolor="none", zorder=0))
            ax.text(-LEFT + 0.15, i, label, ha="left", va="center",
                    fontsize=FS_BAND, fontweight="bold", color=fg)
            continue

        if kind == "cond_subtitle":
            cond_tag = str(payload)
            ax.add_patch(Rectangle((-LEFT, i - 0.38), LEFT + TOTW, 0.76,
                                    facecolor="#fff7f4", edgecolor="none", zorder=0))
            ax.text(-LEFT + 0.35, i, cond_tag, ha="left", va="center",
                    fontsize=FS_COND_SUB, fontweight="bold",
                    color=cond_colors.get(cond_tag, "#555"))
            continue

        r = payload
        if data_i % 2 == 0:
            ax.add_patch(Rectangle((-LEFT, i - 0.45), LEFT + TOTW, 0.9, facecolor="#f4f4f4",
                                    edgecolor="none", zorder=0))
        data_i += 1

        lab = r["pathway"]
        lab = lab if len(lab) <= 72 else lab[:71] + "..."
        ax.text(LABEL_X, i, lab, ha="right", va="center", fontsize=FS_PATHWAY,
                fontweight="bold", color="#222")

        for j, c in enumerate(conds):
            v = r[f"delta_{c}"]
            ax.add_patch(FancyBboxPatch((xleft(j), i - 0.40), CW, 0.80,
                         boxstyle="round,pad=0.0,rounding_size=0.08",
                         facecolor=_cell_color(v, vmax, cmap_pos, cmap_neg),
                         edgecolor="none", zorder=2))
            if v is None or (isinstance(v, float) and np.isnan(v)):
                ax.text(xmid(j), i, "-", ha="center", va="center", fontsize=FS_CELL,
                        color="#aaa", zorder=3)
            else:
                star = "\u2605" if r[f"sig_{c}"] else ""
                frac = min(abs(v) / vmax, 1.0) if vmax else 0.0
                tcol = "white" if frac > 0.72 else "#1a1a1a"
                ax.text(xmid(j), i, f"{v:+.1f}{star}", ha="center", va="center",
                        fontsize=FS_CELL, color=tcol, zorder=3)

    ax.text(-LEFT, -2.55, title, ha="left", va="bottom", fontsize=FS_TITLE, fontweight="bold")

    # bottom dual-gradient legend
    seg, y0, bw, bh = 22, n + 1.00, 0.11, 0.62
    gx = 0.0
    for k in range(seg):
        ax.add_patch(Rectangle((gx + k * bw, y0), bw, bh,
                     facecolor=cmap_pos(0.12 + 0.80 * k / (seg - 1)), edgecolor="none"))
    ax.text(gx, y0 - 0.18, "0", fontsize=FS_LEGEND, ha="center")
    ax.text(gx + seg * bw, y0 - 0.18, f"+{vmax:.0f}", fontsize=FS_LEGEND, ha="center")
    ax.text(gx + seg * bw / 2, y0 + bh + 0.30, f"{BASELINE} advantage", fontsize=FS_LEGEND,
            ha="center", color="#1B7837")
    rx = gx + seg * bw + 0.7
    for k in range(seg):
        ax.add_patch(Rectangle((rx + k * bw, y0), bw, bh,
                     facecolor=cmap_neg(0.12 + 0.80 * k / (seg - 1)), edgecolor="none"))
    ax.text(rx, y0 - 0.18, "0", fontsize=FS_LEGEND, ha="center")
    ax.text(rx + seg * bw, y0 - 0.18, f"\u2212{vmax:.0f}", fontsize=FS_LEGEND, ha="center")
    ax.text(rx + seg * bw / 2, y0 + bh + 0.30, "disease advantage", fontsize=FS_LEGEND,
            ha="center", color="#B2182B")

    cap = star_caption or "\u2605 permutation-significant differential   |   - not enriched in either"
    ax.text((gx + rx + seg * bw) / 2, y0 + bh + 0.85, cap,
            fontsize=FS_LEGEND, ha="center", color="#555")

    fig.savefig(out_png, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


# --------------------------------------------------------------------------- runner
def run(root, out_dir=None, fig_dir=None, cell_type=None,
        n_common_healthy=5, n_diff_healthy=5, n_common_disease=5, n_disease_per_cond=3,
        min_universal=3, diff_healthy_per_cond=0, plot=False, title_tags="new | global | KDE_0.7 | alpha=0.01",
        star_caption=None, sig_col=None, cond_order=None):
    root = Path(root)
    if not root.is_dir():
        raise SystemExit(f"[error] root not found: {root}")
    out_dir = Path(out_dir) if out_dir else root / "_organized"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = Path(fig_dir) if fig_dir else out_dir / "figures"
    if plot:
        fig_dir.mkdir(parents=True, exist_ok=True)

    catalog = discover_celltypes(root)
    if cell_type:
        catalog = {k: v for k, v in catalog.items() if k == cell_type}
    if not catalog:
        raise SystemExit(f"[error] no ORxFDR__{BASELINE}_vs_*__ALL*.csv under {root}")

    print(f"[info] {len(catalog)} cell type(s) under {root}")
    combined = []
    for cell, cond_files in sorted(catalog.items()):
        sc = pick_sig_col(cond_files, sig_col)
        if sc is None:
            print(f"[skip] {cell}: no term enriched in any pair")
            continue
        delta, sig, conds = load_matrices(cond_files, sc)
        if cond_order:
            conds = [c for c in cond_order if c in conds] + [c for c in conds if c not in cond_order]
        cap = star_caption or SIG_CAPTIONS.get(sc)
        long = classify(delta, sig, conds, n_common_healthy=n_common_healthy,
                        n_diff_healthy=n_diff_healthy, n_common_disease=n_common_disease,
                        n_disease_per_cond=n_disease_per_cond, min_universal=min_universal,
                        diff_healthy_per_cond=diff_healthy_per_cond)
        cdir = out_dir / cell; cdir.mkdir(exist_ok=True)
        long.insert(0, "cell_type", cell)
        long.to_csv(cdir / f"{cell}__organized_long.csv", index=False)
        if plot:
            cc, pal = dict(COND_COLORS), iter(FALLBACK_PALETTE)
            for c in conds:
                cc.setdefault(c, next(pal, "#555"))
            title = f"Reactome | \u0394 ({BASELINE} \u2212 disease) heatmap | {cell} | {title_tags}"
            plot_styled_heatmap(long, conds, title,
                                fig_dir / f"{cell}__delta_heatmap_organized.png",
                                star_caption=cap, cond_colors=cc)
        combined.append(long)
        print(f"  [{cell}] conds={conds}  rows={len(long)}  sig_col={sc}")

    combined = [df for df in combined if not df.empty]   # skip single-condition cell types (0 rows)
    if combined:
        pd.concat(combined, ignore_index=True).to_csv(
            out_dir / "ALL_celltypes__organized_long.csv", index=False)
    print(f"[done] tables -> {out_dir}" + (f" | figures -> {fig_dir}" if plot else ""))


def main(argv=None):
    ap = argparse.ArgumentParser(description="Organize reference-vs-condition enrichment by commonality.")
    ap.add_argument("--root", required=True, help="the step 11 Reactome folder of one KDE")
    ap.add_argument("--baseline", required=True, help="the reference condition")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--fig-dir", default=None, help="default: <out-dir>/figures")
    ap.add_argument("--cell-type", default=None)
    ap.add_argument("--n-common-healthy", type=int, default=3)
    ap.add_argument("--n-diff-healthy", type=int, default=5)
    ap.add_argument("--n-common-disease", type=int, default=5)
    ap.add_argument("--n-disease-per-cond", type=int, default=3)
    ap.add_argument("--min-universal", type=int, default=3)
    ap.add_argument("--diff-healthy-per-cond", type=int, default=0,
                    help="0 = top-N healthy-specific overall; >0 = that many per condition")
    ap.add_argument("--title-tags", default="new | global | KDE_0.7 | alpha=0.01")
    ap.add_argument("--star-caption", default=None)
    ap.add_argument("--sig-col", default=None, help="default: sig_diff if present, else sig_perm")
    ap.add_argument("--cond-order", nargs="+", default=None, help="column order of the heatmap (default: as found)")
    ap.add_argument("--plot", action="store_true")
    args, unknown = ap.parse_known_args(argv)  # ignore Jupyter's --f=...kernel.json
    if unknown:
        print(f"[warn] ignoring unrecognized args (Jupyter?): {unknown}", file=sys.stderr)
    set_baseline(args.baseline)
    run(root=args.root, out_dir=args.out_dir, fig_dir=args.fig_dir, cell_type=args.cell_type,
        n_common_healthy=args.n_common_healthy, n_diff_healthy=args.n_diff_healthy,
        n_common_disease=args.n_common_disease, n_disease_per_cond=args.n_disease_per_cond,
        min_universal=args.min_universal, diff_healthy_per_cond=args.diff_healthy_per_cond,
        plot=args.plot,
        title_tags=args.title_tags, star_caption=args.star_caption,
        sig_col=args.sig_col, cond_order=args.cond_order)


if __name__ == "__main__":
    main()