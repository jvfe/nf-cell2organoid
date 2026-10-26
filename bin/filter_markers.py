#!/usr/bin/env python
"""Removes depth-artefact genes from the marker tables of script 03 before script 04 fills the seed
sets with them. Ribosomal proteins, heat-shock proteins, tubulins, proteasome subunits and
mitochondrial genes come out as one-versus-rest markers only because sequencing depth differs
between cohorts, and they are hubs in the protein network; the earlier phuEGO run of this project
returned ribosome and proteasome modules as artefacts. The cleaned tables keep the same columns
and names, so script 04 reads them unchanged from the new folder.

    python scripts/cell2organoid/filter_markers.py results/cell2organoid/degs/SjD results/cell2organoid/degs_filtered/SjD
"""
import sys, os, re, glob
import pandas as pd

BLACKLIST = re.compile(
    r"^(RP[LS]\d+[A-Z]{0,2}\d*|RPLP\d|RPSA|MRP[LS]\d+|"  # cytoplasmic and mitochondrial ribosomal proteins
    r"HSP[ABDEH]\d*[A-Z]?\d*|HSP90[AB][AB]\d|HSPA\d+[A-Z]?|DNAJ[ABC]\d+|"   # heat-shock proteins and co-chaperones
    r"TUB[AB]\d[A-Z]?|TUBB|TUBA\d[A-Z]|"                 # tubulins
    r"PSM[ABCDEFG]\d+|"                                  # proteasome subunits
    r"MT-.*|MTRNR.*|"                                    # mitochondrial genome
    r"EEF1[ABDG]\d?|EEF2|EIF[1-6][A-Z]?\d*[A-Z]?\d*)$"   # translation elongation and initiation factors
)

# Kept despite matching: the interferon-induced immunoproteasome, the PKR family, and the ER-resident
# chaperones of the plasma-cell unfolded-protein response, which are biology rather than depth.
KEEP = {"PSMB8", "PSMB9", "PSMB10", "PSME1", "PSME2", "EIF2AK1", "EIF2AK2", "EIF2AK3", "EIF2AK4",
        "HSPA5", "HSP90B1", "HSPA13", "DNAJB9", "DNAJB11", "DNAJC1", "DNAJC3", "DNAJC10"}

def main(src, dst):
    os.makedirs(dst, exist_ok=True)
    summary = []
    for f in sorted(glob.glob(os.path.join(src, "*_DEGs.csv"))):
        d = pd.read_csv(f)
        drop = d["gene"].astype(str).str.match(BLACKLIST) & ~d["gene"].isin(KEEP)
        d[~drop].to_csv(os.path.join(dst, os.path.basename(f)), index=False)
        summary.append((os.path.basename(f).replace("_DEGs.csv", ""), len(d), int(drop.sum()), ", ".join(d.loc[drop, "gene"].head(8))))
    s = pd.DataFrame(summary, columns=["cell_type", "markers", "removed", "examples"])
    s.to_csv(os.path.join(dst, "filter_summary.csv"), index=False)
    print(s.to_string(index=False))

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
