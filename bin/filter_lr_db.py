#!/usr/bin/env python
"""Writes a copy of the curated ligand-receptor table without the receptors listed in
excluded_receptors.txt. RPSA (the 67 kDa laminin receptor) is listed because it is also ribosomal
protein SA, a hub in the protein network that produced artefact modules in the project's earlier
phuEGO run; it entered the seed sets as a receptor-layer seed through the laminin edges, which the
marker blacklist cannot touch. A row is dropped when the receptor or any receptor subunit (split
on '_') is excluded. The authors' file is left unchanged.

    python scripts/cell2organoid/filter_lr_db.py \
        cell2organoid/cell2organoid_scripts/database/LIANA_CellChatDB_CellphoneDB_database_curated.csv \
        scripts/cell2organoid/excluded_receptors.txt results/cell2organoid/lr_db_filtered.csv
"""
import sys
import pandas as pd

src, excl, dst = sys.argv[1:4]
excluded = {l.strip() for l in open(excl) if l.strip() and not l.startswith("#")}
db = pd.read_csv(src)
drop = db["receptor"].astype(str).apply(lambda r: any(s in excluded for s in r.split("_")))
db[~drop].to_csv(dst, index=False)
print(f"{src}: {len(db)} rows; dropped {int(drop.sum())} with receptor in {sorted(excluded)}; wrote {dst} ({int((~drop).sum())} rows)")
print(db.loc[drop, ["ligand", "receptor", "evidence_strength"]].to_string(index=False))
