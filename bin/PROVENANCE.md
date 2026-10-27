# Provenance of the scripts in `bin/`

The pipeline does not reimplement the method. The analysis scripts are the files of the
cell2organoid pipeline by Iguaracy Sousa (EMBL-EBI), copied here so that each Nextflow
module calls one of them by name. They are listed with the MD5 of the copy so that any later
edit is visible.

| File | Origin | Changes in this copy | MD5 |
|---|---|---|---|
| `00_ccc_heart_3.py` | cell2organoid script 00 (CCC v3.3: competition, saturation, evidence weighting, permutation null) | one optional addition (`CHANGE 6`): `--spatial-strategy` (`none` default), `--spatial-prior-ct`, `--spatial-support-lr`, `--spatial-prior-power`, `--spatial-prior-floor`, `--spatial-min-support` for in-loop spatial competition & reachability weighting (2B). With default `--spatial-strategy none`, behaves identically to the original (`5ef9a511f269f6048529b2f824cb4422`). | `d22d8c943591d7cfa1820297d637726e` |
| `01.01_receptors_activity.py` | cell2organoid script 01 (receptor rank score per receiving cell type) | none | `da82da20cb7692e027da35b48bf16023` |
| `02_tf_activity.py` | cell2organoid script 02 (decoupler ULM on CollecTRI) | one addition: `--collectri-csv` reads the CollecTRI table from a CSV (source, target, mor, weight) instead of fetching it from OmniPath at run time, so that tasks need no network. Without the flag the script behaves as the original. | `88e91cd83b01b9c116f0905f1015fc04` |
| `03.00_DEGs.py` | cell2organoid script 03 (one-versus-rest Wilcoxon markers) | none | `f2cc6f48f29728ee1bdbf9a24c709f04` |
| `04_bp_seed_nodes_rc_activity_top20.py` | cell2organoid script 04 (three-layer phuEGO seeds with Reactome ORA gating) | none | `63d25747c3ef7f9f38f64e91cd096434` |
| `check_lognorm.py` | this pipeline | preflight that the h5ad has the cell-type column and a log-scaled layer (formerly a heredoc in the SLURM driver) | |
| `filter_lr_db.py` | this pipeline (sjogren_downstream `scripts/cell2organoid/`) | removes ligand-receptor rows whose receptor, or any `_`-joined subunit, is in an exclusion list | |
| `filter_markers.py` | this pipeline (sjogren_downstream `scripts/cell2organoid/`) | removes depth-artefact genes (ribosomal, heat-shock, tubulin, proteasome, mitochondrial, translation factors) from the script 03 marker tables | |
| `compute_spatial_prior.py` | this pipeline | computes per-condition cell-type co-localisation priors (Strategy A), ligand-class distance decay priors (Strategy B), and spot-level LR co-expression permutation support (Strategy D) from Visium `.h5ad` slides | `b9536deb6e3dd06873bc05eb49c576a6` |
| `apply_spatial_ccc.py` | this pipeline | applies spatial priors and/or Strategy D support post-hoc to script 00 CCC tables (Design Choice 2A) | `340dfa6c7c935065b8a46d8542576f20` |

The two tables in `assets/` come from the same source: `lr_db_curated.csv` is
`database/LIANA_CellChatDB_CellphoneDB_database_curated.csv` (MD5
`669adb1dc799bfa99666b3502faaa01d`) and `uniprot_to_gene.tab` is `database/uniprot_to_gene.tab`
(MD5 `b676cf4ee1fcbb28d8e275c3c577fc8d`).

Licence: the original scripts were shared without a licence file. Redistribution terms are
being confirmed with the author; until then this repository stays private.
