#!/usr/bin/env python3
"""Add the signalling range of every ligand-receptor pair to the ligand-receptor table, for the
spatial code only (the spatial prior, script 00's spatial weights, and the spatial mapping of the
networks). `annotation_primary_category` is left untouched, because script 00 also uses it for its
non-spatial scoring (intracellular pairs).

Columns added
  spatial_range         contact | secreted | longrange | intracellular | unknown
  spatial_range_source  curated     the pair's own annotation_primary_category
                        ligand      the category the ligand has in its other pairs (ligands
                                    almost never carry more than one category)
                        family_rule collagen (COL*) and laminin (LAM*) ligands are ECM
                        none        no evidence; the range stays unknown

Range of each category
  contact        cell_cell_contact, ecm_receptor, other_nonclassical_protein_receptor,
                 neurotransmitter_receptor
                 (nonclassical are mostly membrane-bound ADAMs and immune surface proteins;
                 neurotransmitters act across synaptic clefts / <= 100 um immediate neighbours)
  secreted       secreted_protein_signaling, metabolite_lipid_receptor
  longrange      hormone_receptor
  intracellular  intracellular_signaling (curated only; a ligand's intracellular pairs do not make
                 an uncategorised pair intracellular, because script 00 scores it as paracrine)

Usage: annotate_lr_range.py <lr_db.csv> <out.csv>
"""
import re
import sys

import pandas as pd

RANGE = {
    "cell_cell_contact": "contact",
    "ecm_receptor": "contact",
    "other_nonclassical_protein_receptor": "contact",
    "secreted_protein_signaling": "secreted",
    "metabolite_lipid_receptor": "secreted",
    "hormone_receptor": "longrange",
    "neurotransmitter_receptor": "contact",
    "intracellular_signaling": "intracellular",
}
FAMILY_RULES = [(re.compile(r"^(COL\d|LAM[ABC]\d)"), "contact")]

lr_in, out = sys.argv[1:3]
lr = pd.read_csv(lr_in)
cat = lr["annotation_primary_category"].fillna("").astype(str).str.strip()

# the most common curated category of each ligand, from its categorised pairs
lig_cat = (pd.DataFrame({"ligand": lr["ligand"], "cat": cat})[cat.ne("")]
           .groupby("ligand")["cat"].agg(lambda s: s.value_counts().index[0]))

ranges, sources = [], []
for ligand, c in zip(lr["ligand"].astype(str), cat):
    if c:
        ranges.append(RANGE.get(c, "unknown"))
        sources.append("curated")
        continue
    inherited = RANGE.get(lig_cat.get(ligand, ""), "")
    if inherited and inherited != "intracellular":
        ranges.append(inherited)
        sources.append("ligand")
        continue
    rule = next((r for pat, r in FAMILY_RULES if pat.match(ligand)), "")
    if rule:
        ranges.append(rule)
        sources.append("family_rule")
        continue
    ranges.append("unknown")
    sources.append("none")

lr["spatial_range"] = ranges
lr["spatial_range_source"] = sources
lr.to_csv(out, index=False)
summary = lr.groupby(["spatial_range_source", "spatial_range"]).size()
print(summary.to_string())
