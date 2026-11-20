# Provenance of the scripts in `bin/`

The pipeline does not reimplement the method. The analysis scripts are the files of the
cell2organoid pipeline by Iguaracy Sousa (EMBL-EBI), copied here so that each Nextflow
module calls one of them by name. They are listed with the MD5 of the copy so that any later
edit is visible.

On 2026-11-20 the author sent a renumbered version of the scripts (steps 03 to 12). Scripts it
leaves unchanged keep their earlier copy here (00 = `03_ccc_v3_3.py`, 01.01 = `06_receptor_activity.py`,
03.00 = `04_degs.py`, 09 = `10_enrichment_NH_baseline.py`; identical apart from trailing
whitespace). Changed scripts replace the earlier copy under the file name the pipeline already
uses, and new scripts keep their own names; the table gives the author's new name of each.
Scripts 07, 08, 11, 12 and 13 are not in that version and stay as they were.

| File | Origin | Changes in this copy | MD5 |
|---|---|---|---|
| `00_ccc_heart_3.py` | cell2organoid script 00 (CCC v3.3: competition, saturation, evidence weighting, permutation null) | one optional addition (`CHANGE 6`): `--spatial-strategy` (`none` default), `--spatial-prior-ct`, `--spatial-support-lr`, `--spatial-prior-power`, `--spatial-prior-floor`, `--spatial-min-support` for in-loop spatial competition & reachability weighting (2B); the range of each pair comes from the `spatial_range` column of the ligand-receptor table when present (pairs of unknown range get no proximity weight, only the co-expression weight). With default `--spatial-strategy none`, behaves identically to the original (`5ef9a511f269f6048529b2f824cb4422`). | `11cde263597c105a15cee0a214cba5a9` |
| `01.01_receptors_activity.py` | cell2organoid script 01 (receptor rank score per receiving cell type) | none | `da82da20cb7692e027da35b48bf16023` |
| `02_tf_activity.py` | cell2organoid step 05, `05_tf_activity.py` of 2026-11-20 (decoupler ULM on CollecTRI on the requested layer; replaces script 02, which ignored `--layer` and scored `X`), TF ranking per cell type by a Welch t-test against all other cells (`--rank-by group_t`), TFs whose gene is detected in fewer than 5% of the cell type dropped | one addition, as in the earlier copy: `--collectri-csv` reads the CollecTRI table from a CSV (source, target, mor, weight) instead of fetching it from OmniPath at run time, so that tasks need no network. Without the flag the script behaves as the original (original `51f6b03f69561c248653f89a74482d76`) | `2e42b7cb016e10db15dd5bb803ce2452` |
| `03.00_DEGs.py` | cell2organoid script 03 (one-versus-rest Wilcoxon markers) | none | `f2cc6f48f29728ee1bdbf9a24c709f04` |
| `07b_seed_nodes_simple.py` | cell2organoid step 07b of 2026-11-20 (simple seed rule: top receptors, identity TFs without dissociation-stress TFs, top DEGs; no ORA or pathway gate). Replaces script 04 (`04_bp_seed_nodes_rc_activity_top20.py`, step 07 `07_seed_nodes_outdated.py`), which the author no longer uses | none | `110b4ecb8aa64085efdd443f1cd3d02d` |
| `05_prepare_phuego_input.sh` | cell2organoid script 05 (`05_scphuego_net_filtered_re_activity_custom_layers.slurm`), steps 0 to 2 | the seed parsing, resnikbma support filter and shadow support folder of the SLURM driver, unchanged, with the paths as arguments instead of array-index arithmetic and a `skipped.txt` marker where the driver exited early. The `phuego2` call itself is in the module. | `1d29d312f9bc9526c4c7ebc002af0cef` |
| `06_CCC_after_phuego.py` | cell2organoid step 09, `09_phuego_validated_cci.py` of 2026-11-20 (CCI edges kept when ligand and receptor are in the phuEGO networks, CM ligand ranking; adds `COMPLEX_RULE` for multi-subunit pairs, exact cell-type lookup with `all`/`any`, `CCC_FOLDER_MAP`, `DRY_RUN`, read from the environment) | the argparse CLI of the earlier copy re-applied by a three-way merge (original 06 `764e542a217a0f264a1d93b460b565d2` → our CLI, original 06 → step 09), with no conflicts: the header note, `_build_parser()`, `_configure_from_args()` and `cli()`, and `cli()` instead of `main()` under `__main__`. CLI defaults read the step 09 module constants; `main()` is the author's (original `d6d1e1ec6d593d3fba61c991e13a3054`) | `bd9f2e2b36967b5baf000cf440328095` |
| `07_CCC_after_phuego_plots_v2.py` | cell2organoid script 07 (communication figures per receiver and sender across conditions) | Agg backend; no folder creation at import; argparse CLI for the constants (`--results-dir`, `--figures-dir`, `--modes`, `--conditions`, `--reference`, `--ccc-subdir`, `--cond-folder`, `--cond-label`, `--cond-color`, `--cell-proportions`), defaults equal to the original values; the literal `NH` delta reference became `--reference`; unknown conditions get their own name as label and a tab10 colour instead of a KeyError (original `a70efb353b6c9dba49ea6009bebcee53`) | `64ea3d44dcad54ab92cfb3cf5d1cbb2f` |
| `08_CCC_after_phuego_plots_v2_paracrine.py` | cell2organoid script 08 (script 07 without autocrine edges) | the same changes as 07 (original `31864db0c1425084f464cd0441c772f2`) | `c2e2e46d8451f17ab3783ce270a1775e` |
| `09_summarize_enrichr_NH.py` | cell2organoid script 09 (ORA of the reference networks) | none; the libraries are passed as local `.gmt` files, which gseapy reads without the network | `ac2bb54817ae9051cb03866455080f10` |
| `11_CCC_outgoing_top_ligand_sankey.py` | cell2organoid script 11 (outgoing top-ligand Sankeys per sender, tissue-wide top-ligand sender composition) | the same changes as 07 for its settings: Agg backend, no folder creation at import, argparse CLI (`--results-dir`, `--figures-dir`, `--modes`, `--conditions`, `--ccc-subdir`, `--cond-folder`, `--cond-label`, `--cond-color`, `--cell-proportions`) with the original values as defaults, and a label and tab10 colour fallback for conditions without one; script 11 has no reference condition (original `4553ddb6a6ee6bef2dbdcce6140e4a13`) | `f93cca5c627b8304adc2e33e918b6703` |
| `12_Downstrean_scnetwork_analysis.py` | cell2organoid script 12 (receptor-to-module coupling, target matrix, module annotation, backbone; the file name is the authors') | `--cond-folder COND=FOLDER` replaces the built-in condition-to-folder map of the CCC results, which only knows the authors' conditions and otherwise skips the rest silently; without the flag the script behaves as the original. The pipeline runs the couple and annotate analyses: matrix and backbone read the target tables of `05_scnetwork_analysis.py`, which is not available (original `8f6388ff2d2ae3d2d8f50e50601e9a95`) | `7c19de2eead04a0228143a4a5c43a558` |
| `13_ccc_guided_receptor_module_targets.py` | cell2organoid script 13 (CCC-guided receptor-module target scoring) | the same `--cond-folder` option as 12 (original `920a5b4b7675e3039f148f5ad38c6628`) | `512fa526d06f3fb425f4ae0eecf2c64b` |
| `check_lognorm.py` | this pipeline | preflight that the h5ad has the cell-type column and a log-scaled layer (formerly a heredoc in the SLURM driver) | |
| `check_spatial.py` | this pipeline | preflight of the Visium slides of a condition against its single-cell h5ad (coordinates, in-tissue spots, abundance columns matching the labels, shared gene symbols), using the slide helpers of `compute_spatial_prior.py` | |
| `make_test_visium.py` | this pipeline | cuts the small Visium test slides in `assets/test_data/` from deconvolved Kuppe slides | |
| `filter_lr_db.py` | this pipeline (sjogren_downstream `scripts/cell2organoid/`) | removes ligand-receptor rows whose receptor, or any `_`-joined subunit, is in an exclusion list | |
| `filter_markers.py` | this pipeline (sjogren_downstream `scripts/cell2organoid/`) | removes depth-artefact genes (ribosomal, heat-shock, tubulin, proteasome, mitochondrial, translation factors) from the script 03 marker tables | |
| `compute_spatial_prior.py` | this pipeline | computes per-condition cell-type co-localisation priors (Strategy A), ligand-class distance decay priors (Strategy B), and spot-level LR co-expression permutation support (Strategy D) from Visium `.h5ad` slides; reads `spatial_range` when present (kernel of the Strategy D test, long-range and intracellular exemption from the co-expression weight) | `a844f100b3e12daa85301f6a3dccc666` |
| `map_networks_to_space.py` | this pipeline | route 2 of the spatial benchmark (`--spatial_mode end`): maps the final phuEGO networks and script 06 interactions onto the Visium slides (module localisation of all and seed genes against expression-matched random gene sets, cell-type specificity, interaction proximity/co-expression/receiver response, condition swap); imports the kernels, abundance handling and Strategy D test of `compute_spatial_prior.py`; ranges from `spatial_range`, with a `range_unknown` class | `e5371024b645a08633ed8524e132ad4f` |
| `annotate_lr_range.py` | this pipeline | adds `spatial_range` (contact, secreted, longrange, intracellular, unknown) and `spatial_range_source` (curated, ligand, family_rule, none) to the ligand-receptor table for the spatial code: the curated category's range, else the ligand's category in its other pairs, else collagen/laminin as ECM, else unknown; `annotation_primary_category` stays untouched | `1a8acce660da688250cd87e991ea7a02` |
| `cell_proportions.py` | this pipeline | cell-type percentages of one condition from the h5ad, for the `--cell-proportions` option of scripts 07 and 08 (which otherwise use the authors' cardiac percentages) | |

The two tables in `assets/` come from the same source: `lr_db_curated.csv` is
`database/LIANA_CellChatDB_CellphoneDB_database_curated.csv` (MD5
`669adb1dc799bfa99666b3502faaa01d`) and `uniprot_to_gene.tab` is `database/uniprot_to_gene.tab`
(MD5 `b676cf4ee1fcbb28d8e275c3c577fc8d`).

phuEGO itself (`phuego2` 2.0.1, Giudice, Chen and Petsalaki, EMBL-EBI; bioRxiv
10.1101/2023.08.07.552249) is not on PyPI or bioconda. The package is vendored unchanged in
`modules/local/cell2organoid/phuego/resources/usr/bin/phuego/` (MD5 of the sorted per-file MD5 list:
`8607193f48cd49888ea6719b1695eac2`), with a launcher `phuego2` next to it and its licence (GPL-3.0-only)
in `modules/local/cell2organoid/phuego/resources/LICENSE_phuego2`. Its own `--version` prints 2.0.0.

Licence: the original scripts were shared without a licence file. Redistribution terms are
being confirmed with the author; until then this repository stays private.
