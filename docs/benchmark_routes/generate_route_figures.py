#!/usr/bin/env python3
"""Figures of the three-run spatial benchmark report (baseline, route 1: spatial weights in the
seeds, route 2: spatial mapping after phuEGO, both: route 1 then the mapping), from the tables in
data/ written by collect_route_metrics.py."""

from __future__ import annotations

import glob
import os
import shutil

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
mpl.rcParams["axes.edgecolor"] = "#333333"
mpl.rcParams["axes.linewidth"] = 0.8
mpl.rcParams["axes.spines.top"] = False
mpl.rcParams["axes.spines.right"] = False

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
FIG = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)

OI = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "vermilion": "#D55E00",
      "purple": "#CC79A7", "skyblue": "#56B4E9", "yellow": "#F0E442", "black": "#000000", "grey": "#7F7F7F"}
ARM_COLOR = {"baseline": OI["grey"], "route1": OI["blue"], "route2": OI["vermilion"], "both": OI["purple"]}
COND_ORDER = ["control", "ischemia", "fibrotic"]
COND_LABEL = {"control": "Control", "ischemia": "Ischaemic zone (IZ)", "fibrotic": "Fibrotic zone (FZ)"}
COND_COLOR = {"control": OI["blue"], "ischemia": OI["vermilion"], "fibrotic": OI["green"]}
CT_ORDER = ["Cardiomyocyte", "Fibroblast", "Endothelial", "Pericyte", "vSMCs", "Myeloid", "Lymphoid",
            "Cycling_cells", "Neuronal"]
CT_COLOR = dict(zip(CT_ORDER, ["#B22222", OI["green"], OI["blue"], OI["skyblue"], OI["purple"], OI["orange"],
                               OI["yellow"], OI["vermilion"], OI["grey"]]))
SUPPORT_ORDER = ["strong", "supported", "proximity_only", "unsupported", "range_unknown", "not_testable"]
SUPPORT_COLOR = {"strong": "#00573F", "supported": OI["green"], "proximity_only": OI["orange"],
                 "unsupported": "#BBBBBB", "range_unknown": OI["skyblue"], "not_testable": "#EEEEEE"}
SUPPORT_LABEL = {"strong": "Strong (C1+C2+C3)", "supported": "Supported (C1 + C2 or C3)",
                 "proximity_only": "Proximity only", "unsupported": "Unsupported (no proximity)",
                 "range_unknown": "Range unknown", "not_testable": "Not testable"}
KEY = ["condition", "source", "target", "ligand", "receptor"]


def read(name):
    for n in (name, name + ".gz"):
        p = os.path.join(DATA, n)
        if os.path.exists(p):
            return pd.read_csv(p)
    raise FileNotFoundError(name)


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else np.nan


def save(fig, name):
    fig.savefig(os.path.join(FIG, name), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


# ── Figure 1: data ───────────────────────────────────────────────────────────
def fig1_data():
    nuc = read("inputs_nuclei.csv")
    slides = read("spatial_per_slide_summary.csv")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={"width_ratios": [1, 1.6]})

    ax = axes[0]
    piv = nuc.pivot_table(index="condition", columns="cell_type", values="n_nuclei").reindex(COND_ORDER)[CT_ORDER]
    left = np.zeros(len(piv))
    for ct in CT_ORDER:
        ax.barh(range(len(piv)), piv[ct], left=left, color=CT_COLOR[ct], edgecolor="white", linewidth=0.5, label=ct.replace("_", " "))
        left += piv[ct].to_numpy()
    ax.set_yticks(range(len(piv)), [COND_LABEL[c] for c in piv.index])
    ax.invert_yaxis()
    ax.set_xlabel("snRNA-seq nuclei")
    ax.set_title("A  snRNA-seq nuclei per lineage", loc="left", fontweight="bold")
    for i, tot in enumerate(left):
        ax.text(tot + 400, i, f"{int(tot):,}", va="center", fontsize=9)
    ax.set_xlim(0, left.max() * 1.15)

    ax = axes[1]
    sl = slides.copy()
    sl["order"] = sl["condition"].map({c: i for i, c in enumerate(COND_ORDER)})
    sl = sl.sort_values(["order", "slide_id"]).reset_index(drop=True)
    pm = sl[[f"mean_prop_{ct}" for ct in CT_ORDER]].copy()
    pm.columns = CT_ORDER
    pm = pm.div(pm.sum(axis=1), axis=0)          # the 9 benchmark lineages, renormalised
    bottom = np.zeros(len(pm))
    for ct in CT_ORDER:
        ax.bar(range(len(pm)), pm[ct], bottom=bottom, color=CT_COLOR[ct], edgecolor="white", linewidth=0.5)
        bottom += pm[ct].to_numpy()
    ax.set_xticks(range(len(pm)), sl["slide_id"], rotation=45, ha="right")
    for lab, c in zip(ax.get_xticklabels(), sl["condition"]):
        lab.set_color(COND_COLOR[c])
    ax.set_ylabel("mean cell2location proportion (9 lineages)")
    ax.set_ylim(0, 1)
    ax.set_title("B  Visium slides: mean composition per slide", loc="left", fontweight="bold")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=9, frameon=False, bbox_to_anchor=(0.5, -0.06), fontsize=9)
    save(fig, "fig1_data.png")


# ── Figure 2: route 1 against the baseline, stage by stage ───────────────────
def fig2_route1_cascade():
    h = read("ccc_highconf_all.csv")
    rr = read("receptor_rank_all.csv")
    rcol = [c for c in rr.columns if c.lower() in ("receptor", "receptor_gene")][0]
    seeds = read("seeds_all.csv")
    nodes = read("network_nodes_all.csv")
    e6 = read("ccc06_edges_all.csv")

    rows = []
    for c in COND_ORDER:
        hb, hr = h[(h.condition == c) & (h.arm == "baseline")], h[(h.condition == c) & (h.arm == "route1")]
        rows.append(dict(condition=c, stage="00\nhigh-conf.\nedges", J=jaccard(map(tuple, hb[KEY[1:]].values), map(tuple, hr[KEY[1:]].values))))
        js = []
        for ct in CT_ORDER:
            t = rr[(rr.condition == c) & (rr.cell_type == ct) & (rr["rank"] <= 20)]
            js.append(jaccard(t[t.arm == "baseline"][rcol], t[t.arm == "route1"][rcol]))
        rows.append(dict(condition=c, stage="01\ntop-20\nreceptors", J=np.nanmedian(js)))
        js = []
        for ct in CT_ORDER:
            t = seeds[(seeds.condition == c) & (seeds.cell_type == ct) & (seeds.seed_source == "receptor_activity")]
            js.append(jaccard(t[t.arm == "baseline"]["SYMBOL"], t[t.arm == "route1"]["SYMBOL"]))
        rows.append(dict(condition=c, stage="07b\nreceptor\nseeds", J=np.nanmedian(js)))
        js = []
        for ct in CT_ORDER:
            t = nodes[(nodes.condition == c) & (nodes.cell_type == ct)]
            js.append(jaccard(t[t.arm == "baseline"]["gene"], t[t.arm == "route1"]["gene"]))
        rows.append(dict(condition=c, stage="05\nphuEGO\nnetworks", J=np.nanmedian(js)))
        eb, er = e6[(e6.condition == c) & (e6.arm == "baseline")], e6[(e6.condition == c) & (e6.arm == "route1")]
        rows.append(dict(condition=c, stage="06\ninteractions\nkept", J=jaccard(map(tuple, eb[KEY[1:]].values), map(tuple, er[KEY[1:]].values))))
    cas = pd.DataFrame(rows)
    cas.to_csv(os.path.join(DATA, "derived_route1_cascade.csv"), index=False)

    fig, axes = plt.subplots(1, 3, figsize=(17, 5), gridspec_kw={"width_ratios": [1.2, 1, 1.2]})
    ax = axes[0]
    stages = list(dict.fromkeys(cas["stage"]))
    for c in COND_ORDER:
        d = cas[cas.condition == c]
        ax.plot(range(len(stages)), d["J"], "-o", color=COND_COLOR[c], label=COND_LABEL[c], lw=2)
    ax.set_xticks(range(len(stages)), stages, fontsize=9)
    ax.set_ylabel("Jaccard similarity, route 1 vs baseline")
    ax.set_ylim(0.5, 1.0)
    ax.axhline(1, color="#cccccc", lw=0.8)
    ax.legend(frameon=False, fontsize=9, loc="lower left")
    ax.set_title("A  Where route 1 diverges from the baseline", loc="left", fontweight="bold")

    ax = axes[1]
    mat = []
    for ct in CT_ORDER:
        row = []
        for c in COND_ORDER:
            t = rr[(rr.condition == c) & (rr.cell_type == ct) & (rr["rank"] <= 20)]
            row.append(jaccard(t[t.arm == "baseline"][rcol], t[t.arm == "route1"][rcol]))
        mat.append(row)
    mat = np.array(mat)
    im = ax.imshow(mat, cmap="Blues_r", vmin=0.5, vmax=1.0, aspect="auto")
    for (i, j), v in np.ndenumerate(mat):
        ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=9, color="white" if v < 0.7 else "black")
    ax.set_xticks(range(3), [COND_LABEL[c].split(" (")[0] for c in COND_ORDER])
    ax.set_yticks(range(len(CT_ORDER)), [c.replace("_", " ") for c in CT_ORDER])
    fig.colorbar(im, ax=ax, shrink=0.8, label="Jaccard")
    ax.set_title("B  Top-20 receptors (script 01)", loc="left", fontweight="bold")

    ax = axes[2]
    m = h.pivot_table(index=KEY + ["annotation_primary_category"], columns="arm", values="score").reset_index()
    m = m[(m.source != m.target)].dropna(subset=["baseline", "route1"])
    m["l2fc"] = np.log2((m["route1"] + 1e-12) / (m["baseline"] + 1e-12))
    cats = ["cell_cell_contact", "ecm_receptor", "neurotransmitter_receptor", "secreted_protein_signaling", "other_nonclassical_protein_receptor", "hormone_receptor"]
    w = 0.25
    for k, c in enumerate(COND_ORDER):
        med = [m[(m.condition == c) & (m.annotation_primary_category == cat)]["l2fc"].median() for cat in cats]
        ax.bar(np.arange(len(cats)) + (k - 1) * w, med, w, color=COND_COLOR[c], label=COND_LABEL[c])
    ax.set_xticks(range(len(cats)), ["contact", "ECM", "neuro-\ntransmitter", "secreted", "other\nprotein", "hormone"], fontsize=9)
    ax.axhline(0, color="#333333", lw=0.8)
    ax.set_ylabel("median log2(route 1 / baseline) score")
    ax.set_title("C  Paracrine score change by ligand category", loc="left", fontweight="bold")
    fig.tight_layout()
    save(fig, "fig2_route1_cascade.png")


# ── Figure 3: route 2 localisation ───────────────────────────────────────────
def fig3_route2_localisation():
    loc = read("route2_module_localisation.csv")
    net = loc[loc.unit == "network"]
    fig = plt.figure(figsize=(17, 10))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.1], hspace=0.45, wspace=0.35)
    top = gs[0, :].subgridspec(1, 3, width_ratios=[1, 1, 0.5], wspace=0.5)
    lim = 25
    for k, (variant, title) in enumerate([("all", "all network genes"), ("seed", "seed genes")]):
        ax = fig.add_subplot(top[0, k])
        d = net[net.variant == variant].pivot_table(index="cell_type", columns="condition", values="z_combined").reindex(index=CT_ORDER, columns=COND_ORDER)
        loc_flag = net[net.variant == variant].pivot_table(index="cell_type", columns="condition", values="localised", aggfunc="first").reindex(index=CT_ORDER, columns=COND_ORDER)
        im = ax.imshow(d.to_numpy(), cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
        for (i, j), v in np.ndenumerate(d.to_numpy()):
            star = "*" if bool(loc_flag.iloc[i, j]) else ""
            ax.text(j, i, f"{v:.1f}{star}", ha="center", va="center", fontsize=8.5, color="white" if abs(v) > 15 else "black")
        ax.set_xticks(range(3), ["Control", "IZ", "FZ"])
        ax.set_yticks(range(len(CT_ORDER)), [c.replace("_", " ") for c in CT_ORDER])
        ax.set_title(f"{'AB'[k]}  Localisation z, {title}", loc="left", fontweight="bold", fontsize=10.5)
    fig.colorbar(im, ax=fig.axes[:2], shrink=0.8, label="combined z (* localised)")

    zc = [f"z__{ct}" for ct in CT_ORDER]
    for k, c in enumerate(COND_ORDER):
        ax = fig.add_subplot(gs[1, k])
        d = net[(net.variant == "all") & (net.condition == c)].set_index("cell_type").reindex(CT_ORDER)
        mat = d[[z for z in zc if z in d.columns]].to_numpy(dtype=float)
        im2 = ax.imshow(mat, cmap="RdBu_r", vmin=-8, vmax=8, aspect="auto")
        for i in range(len(CT_ORDER)):
            ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=1.2))
        ax.set_xticks(range(len(CT_ORDER)), [c.replace("_", " ") for c in CT_ORDER], rotation=45, ha="right", fontsize=8.5)
        ax.set_yticks(range(len(CT_ORDER)), [c.replace("_", " ") for c in CT_ORDER], fontsize=8.5)
        ax.set_xlabel("abundance of (per slide)")
        if k == 0:
            ax.set_ylabel("phuEGO network of")
        ax.set_title(f"{'CDE'[k]}  Specificity, {COND_LABEL[c]}", loc="left", fontweight="bold", fontsize=10.5)
    fig.colorbar(im2, ax=fig.axes[3:], shrink=0.8, label="z against random gene sets")
    save(fig, "fig3_route2_localisation.png")


# ── Figure 4: route 2 interactions ───────────────────────────────────────────
def fig4_route2_interactions():
    s = read("route2_interaction_support.csv")
    fig = plt.figure(figsize=(17, 10))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.8, 1.2], hspace=0.5, wspace=0.35)

    ax = fig.add_subplot(gs[0, 0:2])
    cnt = pd.crosstab(s.condition, s.support).reindex(COND_ORDER).reindex(columns=SUPPORT_ORDER, fill_value=0)
    left = np.zeros(len(cnt))
    for cls in SUPPORT_ORDER:
        ax.barh(range(len(cnt)), cnt[cls], left=left, color=SUPPORT_COLOR[cls], edgecolor="white", label=SUPPORT_LABEL[cls])
        for i, (l0, v) in enumerate(zip(left, cnt[cls])):
            if v >= 25:
                ax.text(l0 + v / 2, i, str(v), ha="center", va="center", fontsize=8.5, color="white" if cls in ("strong", "supported") else "black")
        left += cnt[cls].to_numpy()
    ax.set_yticks(range(len(cnt)), [COND_LABEL[c] for c in cnt.index])
    ax.invert_yaxis()
    ax.set_xlabel("script 06 interactions of the baseline")
    ax.legend(frameon=False, fontsize=8.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.25))
    ax.set_title("A  Spatial support of the final interactions", loc="left", fontweight="bold")

    ax = fig.add_subplot(gs[0, 2])
    cats = {"contact": "contact", "secreted": "secreted"}
    frac = s[s.spatial_range.isin(cats)].assign(ok=lambda d: d.support.isin(["strong", "supported"]))
    frac = frac.groupby(["spatial_range", "condition"])["ok"].mean().unstack().reindex(index=list(cats), columns=COND_ORDER)
    w = 0.25
    for k, c in enumerate(COND_ORDER):
        ax.bar(np.arange(len(cats)) + (k - 1) * w, frac[c], w, color=COND_COLOR[c], label=COND_LABEL[c].split(" (")[0])
    ax.set_xticks(range(len(cats)), list(cats.values()), fontsize=9)
    ax.set_ylabel("share strong or supported")
    ax.set_ylim(0, 1)
    ax.legend(frameon=False, fontsize=8.5)
    ax.set_title("B  By signalling range", loc="left", fontweight="bold")

    for k, c in enumerate(COND_ORDER):
        ax = fig.add_subplot(gs[1, k])
        d = s[s.condition == c].assign(ok=lambda x: x.support.isin(["strong", "supported"]))
        piv = d.pivot_table(index="source", columns="target", values="ok", aggfunc="mean").reindex(index=CT_ORDER, columns=CT_ORDER)
        n = d.pivot_table(index="source", columns="target", values="ok", aggfunc="size").reindex(index=CT_ORDER, columns=CT_ORDER)
        im = ax.imshow(piv.to_numpy(dtype=float), cmap="Greens", vmin=0, vmax=1, aspect="auto")
        for (i, j), v in np.ndenumerate(n.to_numpy(dtype=float)):
            if np.isfinite(v):
                ax.text(j, i, int(v), ha="center", va="center", fontsize=7, color="black")
        ax.set_xticks(range(len(CT_ORDER)), [x.replace("_", " ") for x in CT_ORDER], rotation=45, ha="right", fontsize=8.5)
        ax.set_yticks(range(len(CT_ORDER)), [x.replace("_", " ") for x in CT_ORDER], fontsize=8.5)
        ax.set_xlabel("receiver")
        if k == 0:
            ax.set_ylabel("sender")
        ax.set_title(f"{'CDE'[k]}  {COND_LABEL[c]}", loc="left", fontweight="bold", fontsize=10.5)
    fig.colorbar(im, ax=fig.axes[-3:], shrink=0.8, label="share strong or supported (numbers: interactions)")
    save(fig, "fig4_route2_interactions.png")


# ── Figure 5: the two routes side by side ────────────────────────────────────
def fig5_routes_compared():
    s = read("route2_interaction_support.csv")
    e6 = read("ccc06_edges_all.csv")
    swap = read("route2_condition_swap.csv")
    b = e6[e6.arm == "baseline"][KEY].drop_duplicates()
    r = e6[e6.arm == "route1"][KEY].drop_duplicates()
    m = b.merge(r.assign(in_route1=True), on=KEY, how="left")
    m["in_route1"] = m["in_route1"].eq(True)
    m = m.merge(s[KEY + ["support"]], on=KEY, how="left")
    m.to_csv(os.path.join(DATA, "derived_route1_vs_route2_interactions.csv"), index=False)

    fig, axes = plt.subplots(1, 3, figsize=(17, 5), gridspec_kw={"width_ratios": [1.1, 1.3, 0.9]})
    ax = axes[0]
    rows = []
    for c in COND_ORDER:
        eb = set(map(tuple, b[b.condition == c][KEY[1:]].values))
        er = set(map(tuple, r[r.condition == c][KEY[1:]].values))
        sup = set(map(tuple, s[(s.condition == c) & s.support.isin(["strong", "supported"])][KEY[1:]].values))
        rows.append(dict(condition=c, baseline=len(eb), route1=len(er), route2=len(sup), shared_r1=len(eb & er)))
    t = pd.DataFrame(rows).set_index("condition").reindex(COND_ORDER)
    t.to_csv(os.path.join(DATA, "derived_interaction_counts.csv"))
    w = 0.27
    for k, (arm, lab) in enumerate([("baseline", "Baseline"), ("route1", "Route 1 (spatial in seeds)"), ("route2", "Route 2 (spatially supported)")]):
        ax.bar(np.arange(3) + (k - 1) * w, t[arm], w, color=ARM_COLOR[arm], label=lab)
        for i, v in enumerate(t[arm]):
            ax.text(i + (k - 1) * w, v + 10, str(v), ha="center", fontsize=8)
    ax.set_xticks(range(3), [COND_LABEL[c].split(" (")[0] for c in COND_ORDER])
    ax.set_ylabel("final interactions (script 06)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, 1.18), ncol=1)
    ax.set_title("A  Interactions each arm ends with", loc="left", fontweight="bold", pad=48)

    ax = axes[1]
    groups = [("kept by route 1", True), ("dropped by route 1", False)]
    xt, xl = [], []
    x = 0
    for c in COND_ORDER:
        for lab, flag in groups:
            d = m[(m.condition == c) & (m.in_route1 == flag)]["support"].value_counts(normalize=True).reindex(SUPPORT_ORDER, fill_value=0)
            bottom = 0
            for cls in SUPPORT_ORDER:
                ax.bar(x, d[cls], bottom=bottom, color=SUPPORT_COLOR[cls], edgecolor="white", width=0.8)
                bottom += d[cls]
            xt.append(x)
            xl.append(f"{'kept' if flag else 'dropped'}\n(n={int((m.condition.eq(c) & m.in_route1.eq(flag)).sum())})")
            x += 1
        x += 0.6
    ax.set_xticks(xt, xl, fontsize=8)
    for k, c in enumerate(COND_ORDER):
        ax.text(k * 2.6 + 0.5, 1.04, COND_LABEL[c].split(" (")[0], ha="center", fontsize=9.5, fontweight="bold")
    ax.set_ylim(0, 1.1)
    ax.set_ylabel("share of baseline interactions by route 2 class")
    ax.set_title("B  Route 2 support of interactions route 1 keeps or drops", loc="left", fontweight="bold", pad=22)

    ax = axes[2]
    piv = swap.groupby(["network_condition", "slide_condition"])["z_combined"].median().unstack().reindex(index=COND_ORDER, columns=COND_ORDER)
    im = ax.imshow(piv.to_numpy(), cmap="viridis", aspect="auto")
    for (i, j), v in np.ndenumerate(piv.to_numpy()):
        ax.text(j, i, f"{v:.1f}", ha="center", va="center", color="white" if v < piv.to_numpy().max() * 0.7 else "black", fontweight="bold" if i == j else "normal")
    ax.set_xticks(range(3), ["Control", "IZ", "FZ"])
    ax.set_yticks(range(3), ["Control", "IZ", "FZ"])
    ax.set_xlabel("slides of")
    ax.set_ylabel("networks of")
    fig.colorbar(im, ax=ax, shrink=0.8, label="median localisation z")
    ax.set_title("C  Condition swap (route 2)", loc="left", fontweight="bold", pad=22)
    fig.tight_layout()
    save(fig, "fig5_routes_compared.png")


# ── Figure 6: both routes in one run ─────────────────────────────────────────
def fig6_both():
    ok = lambda d: d.support.isin(["strong", "supported"])
    b = read("route2_interaction_support.csv").assign(ok=ok)
    r = read("both_route2_interaction_support.csv").assign(ok=ok)
    r = r.merge(b[KEY].assign(in_baseline=True), on=KEY, how="left")
    r["in_baseline"] = r["in_baseline"].eq(True)
    lb = read("route2_module_localisation.csv")
    lr = read("both_route2_module_localisation.csv")
    z = (lb[(lb.unit == "network") & (lb.variant == "all")].set_index(["condition", "cell_type"])["z_combined"].rename("baseline").to_frame()
         .join(lr[(lr.unit == "network") & (lr.variant == "all")].set_index(["condition", "cell_type"])["z_combined"].rename("both"))
         .reset_index())
    z.to_csv(os.path.join(DATA, "derived_both_network_z.csv"), index=False)

    fig, axes = plt.subplots(1, 2, figsize=(15, 5.6), gridspec_kw={"width_ratios": [1, 1.5]})
    ax = axes[0]
    for c in COND_ORDER:
        d = z[z.condition == c]
        ax.scatter(d["baseline"], d["both"], s=40, color=COND_COLOR[c], label=COND_LABEL[c], edgecolor="white", lw=0.5, zorder=3)
    for _, row in z[(z["both"] - z["baseline"]).abs() >= 1.5].iterrows():
        up = row["both"] > row["baseline"]
        ax.annotate(f"{row.cell_type.replace('_', ' ')} ({ {'control': 'control', 'ischemia': 'IZ', 'fibrotic': 'FZ'}[row.condition]})", (row["baseline"], row["both"]), xytext=(-6, 6) if up else (6, -10),
                    textcoords="offset points", fontsize=7.5, ha="right" if up else "left")
    lo, hi = min(z["baseline"].min(), z["both"].min()) - 1, max(z["baseline"].max(), z["both"].max()) + 1
    ax.plot([lo, hi], [lo, hi], color="#999999", lw=0.8, ls="--", zorder=1)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("baseline networks (route 2)")
    ax.set_ylabel("route 1 networks (both)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    ax.set_title("A  Network localisation z, all genes", loc="left", fontweight="bold")

    ax = axes[1]
    groups = [("Baseline\n(route 2)", lambda c: b[b.condition == c], ARM_COLOR["route2"]),
              ("Both:\nall", lambda c: r[r.condition == c], ARM_COLOR["both"]),
              ("Both: shared\nwith baseline", lambda c: r[(r.condition == c) & r.in_baseline], "#E3B5CF"),
              ("Both: added\nby route 1", lambda c: r[(r.condition == c) & ~r.in_baseline], "#7A3A62")]
    w = 0.2
    rows = []
    for k, (lab, sel, col) in enumerate(groups):
        for i, c in enumerate(COND_ORDER):
            d = sel(c)
            v = d["ok"].mean()
            rows.append(dict(condition=c, group=lab.replace("\n", " "), n=len(d), supported=int(d["ok"].sum()), share=v))
            ax.bar(i + (k - 1.5) * w, v, w, color=col, label=lab.replace("\n", " ") if i == 0 else None)
            ax.text(i + (k - 1.5) * w, v + 0.01, f"{int(d['ok'].sum())}/{len(d)}", ha="center", fontsize=7, rotation=90, va="bottom")
    pd.DataFrame(rows).to_csv(os.path.join(DATA, "derived_both_support.csv"), index=False)
    ax.set_xticks(range(3), [COND_LABEL[c].split(" (")[0] for c in COND_ORDER])
    ax.set_ylim(0, 0.75)
    ax.set_ylabel("share strong or supported")
    ax.legend(frameon=False, fontsize=8.5, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.1))
    ax.set_title("B  Spatial support of the final interactions", loc="left", fontweight="bold")
    fig.tight_layout()
    save(fig, "fig6_both.png")


def copy_maps():
    for f in glob.glob(os.path.join(DATA, "route2_maps", "*.png")):
        shutil.copy(f, os.path.join(FIG, os.path.basename(f)))


if __name__ == "__main__":
    fig1_data()
    fig2_route1_cascade()
    fig3_route2_localisation()
    fig4_route2_interactions()
    fig5_routes_compared()
    fig6_both()
    copy_maps()
