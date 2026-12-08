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
The communication figures (07, 08), the outgoing Sankeys (11), the module coupling and annotation
(12) and the receptor-guided target scoring (13) have successors among the author's downstream
analyses (`d02` to `d06`), which are kept apart from this pipeline; they were removed from `bin/`
together with `cell_proportions.py`, which only fed the figures.

In v1.5.0 the pipeline became tissue-agnostic (human data, any tissue). Scripts named after the
heart or the authors' reference condition (NH) were renamed (`00_ccc_heart_3.py` → `00_ccc.py`,
`09_summarize_enrichr_NH.py` → `09_enrichment_reference.py`, `11_enrichment_diff_vs_NH.py` →
`11_enrichment_diff_vs_reference.py`, `11b_enrichment_plots_vs_NH.py` →
`11b_enrichment_plots_vs_reference.py`), and the cardiac defaults, labels and file names left in
the scripts were replaced by the reference condition's name or neutral words; the analysis is
unchanged. Each row lists these edits under "tissue-agnostic", and the MD5 before them.

After v1.6.1 the remaining heart-specific names inside the scripts went too: comments, docstrings
and help texts, variables named after NH (now `ref_*`), `run_liver_analysis` (now
`run_ligand_analysis`), the fibroblast and cardiomyocyte groups of script 06's `DRY_RUN` table, and
the default paths into the authors' projects (06 and 07b now require their input paths). The
analysis is unchanged; the MD5s before these edits are in this file at v1.6.1.

The outputs also lost the name parts of the authors' own runs: `_no_ST` and `phuego_activity_cci` in
the seed and network names (07b, read by 06, 09, 11 and `map_networks_to_space.py`), `_no_spatial` in
the communication tables (00), and the `old`/`new` network level of script 09, which now takes one
`--net_dir`. Script 06 no longer strips `no_st` from cell-type names, which also cut labels that
contain it (`Mono_stromal`).

Two behaviours of script 06 changed at the same time: `COMPLEX_RULE` defaults to `all` instead of
`exact`, and a cell type is matched to its network by its whole name with every rule (`exact` fell
back to a part of the name, so `Mast_cell` without a network took that of `T_cell`).

| File | Origin | Changes in this copy | MD5 |
|---|---|---|---|
| `00_ccc.py` (was `00_ccc_heart_3.py`) | cell2organoid script 00 (CCC v3.3: competition, saturation, evidence weighting, permutation null) | one optional addition (`CHANGE 6`): `--spatial-strategy` (`none` default), `--spatial-prior-ct`, `--spatial-support-lr`, `--spatial-prior-power`, `--spatial-prior-floor`, `--spatial-min-support` for in-loop spatial competition & reachability weighting (2B); the range of each pair comes from the `spatial_range` column of the ligand-receptor table when present (pairs of unknown range get no proximity weight, only the co-expression weight). With default `--spatial-strategy none`, behaves identically to the original (`5ef9a511f269f6048529b2f824cb4422`). Tissue-agnostic: the docstring names the file (before: `9a32bcff4c417949cb9736a032a17a7a`). | `a1f503fa5948e365f871441946be0cbb` |
| `01.01_receptors_activity.py` | cell2organoid script 01 (receptor rank score per receiving cell type) | tissue-agnostic: without `--condition` the condition is `UNK` instead of read from a `Heart_<cond>_` folder name; the pipeline always passes it (before: `da82da20cb7692e027da35b48bf16023`) | `a60bf27b54e494c3064f3428e6d71492` |
| `02_tf_activity.py` | cell2organoid step 05, `05_tf_activity.py` of 2026-11-20 (decoupler ULM on CollecTRI on the requested layer; replaces script 02, which ignored `--layer` and scored `X`), TF ranking per cell type by a Welch t-test against all other cells (`--rank-by group_t`), TFs whose gene is detected in fewer than 5% of the cell type dropped | one addition, as in the earlier copy: `--collectri-csv` reads the CollecTRI table from a CSV (source, target, mor, weight) instead of fetching it from OmniPath at run time, so that tasks need no network. Without the flag the script behaves as the original (original `51f6b03f69561c248653f89a74482d76`). Tissue-agnostic: one help text (before: `2e42b7cb016e10db15dd5bb803ce2452`) | `ea9fdb9d99c1c107a7eebebea35f2309` |
| `03.00_DEGs.py` | cell2organoid script 03 (one-versus-rest Wilcoxon markers) | tissue-agnostic: docstring (before: `f2cc6f48f29728ee1bdbf9a24c709f04`) | `3daebe709f42e9623522165c451f4b28` |
| `07b_seed_nodes_simple.py` | cell2organoid step 07b of 2026-11-20 (simple seed rule: top receptors, identity TFs without dissociation-stress TFs, top DEGs; no ORA or pathway gate). Replaces script 04 (`04_bp_seed_nodes_rc_activity_top20.py`, step 07 `07_seed_nodes_outdated.py`), which the author no longer uses | tissue-agnostic: the usage example in the docstring (before: `110b4ecb8aa64085efdd443f1cd3d02d`) | `e729de6910d0b27479c632590c12caee` |
| `05_prepare_phuego_input.sh` | cell2organoid script 05 (`05_scphuego_net_filtered_re_activity_custom_layers.slurm`), steps 0 to 2 | the seed parsing, resnikbma support filter and shadow support folder of the SLURM driver, unchanged, with the paths as arguments instead of array-index arithmetic and a `skipped.txt` marker where the driver exited early. The `phuego2` call itself is in the module. | `1d29d312f9bc9526c4c7ebc002af0cef` |
| `06_CCC_after_phuego.py` | cell2organoid step 09, `09_phuego_validated_cci.py` of 2026-11-20 (CCI edges kept when ligand and receptor are in the phuEGO networks, ligand ranking, now towards every receiver cell type instead of a cardiomyocyte-like label (`--targets` limits it; receiver-independent tables written once); adds `COMPLEX_RULE` for multi-subunit pairs, exact cell-type lookup with `all`/`any`, `CCC_FOLDER_MAP`, `DRY_RUN`, read from the environment) | the argparse CLI of the earlier copy re-applied by a three-way merge (original 06 `764e542a217a0f264a1d93b460b565d2` → our CLI, original 06 → step 09), with no conflicts: the header note, `_build_parser()`, `_configure_from_args()` and `cli()`, and `cli()` instead of `main()` under `__main__`. CLI defaults read the step 09 module constants; `main()` is the author's (original `d6d1e1ec6d593d3fba61c991e13a3054`). Tissue-agnostic: `--conditions` is required (no cardiac default set), names of three characters or fewer match only as whole tokens (as `NF` did), the DCM/HCM skip of superseded `_fullgenes_` folders is removed, and the manifest is `phuego_validated_cci__manifest__*.csv` (before: `bd9f2e2b36967b5baf000cf440328095`) | `5ebc8d584f5b3a0df38991d08263b570` |
| `09_enrichment_reference.py` (was `09_summarize_enrichr_NH.py`) | cell2organoid script 09 (ORA of the reference networks; unchanged in the version of 2026-11-20, there step 10) | one fix: `run_ora` returns an empty table when gseapy returns its empty list for a gene list that hits no term of a library, which the script otherwise fails on (`'list' object has no attribute 'empty'`); the libraries are passed as local `.gmt` files, which gseapy reads without the network (original `ac2bb54817ae9051cb03866455080f10`). Tissue-agnostic: `--baseline` is required, and the reference condition's name replaces the literal `NH` in the file names (`ORxFDR__<reference>__alpha*`, `<reference>_top_pathways__*.png`, `decision_summary__<reference>_only.csv`), the plot title and legend, and the summary column (`ref_genes_n`) (before: `71fe7c4ce323179e1a0cf148f2bdecb3`) | `c1df404a386be249b36990debc90a7c3` |
| `11_enrichment_diff_vs_reference.py` (was `11_enrichment_diff_vs_NH.py`) | cell2organoid step 11 of 2026-11-20 (pathway enrichment of each condition's networks against the reference condition's, per cell type and library, with a two-sided Fisher test on the genes found in only one of the two networks; writes the `ORxFDR__<reference>_vs_<condition>` tables) | the same `run_ora` fix as script 09 for libraries without hits (original `58a2843af4137724ebe76222bb6efb48`). Tissue-agnostic: `--baseline` and `--diseases` are required (no cardiac defaults), and the reference network's columns are prefixed `ref_` instead of `NH_` (`ref_FDR`, `ref_OR`, `ref_score`, `delta_ref_minus_dis`, `n_ref_only`; summary `ref_genes`, `ref_only`, `n_sig_ref`) (before: `46d0d5cd248cbe955c407da7420d1c72`) | `1d1418334e92286f0b5aef58b437f1fe` |
| `11b_enrichment_plots_vs_reference.py` (was `11b_enrichment_plots_vs_NH.py`) | cell2organoid step 11b of 2026-11-20 (mirror, split and heatmap plots of the step 11 tables, stars from the Fisher test) | tissue-agnostic: reads the `ref_` columns of step 11; `--baseline` and `--diseases` required; the Δ heatmap title names the reference instead of a literal `NH`; conditions coloured from the default palette instead of a cardiac colour map (before: `9efba2517d0682d32c7d48ebb5673263`) | `997e125d30199067c50d6013060f65a1` |
| `12_enrichment_organise_heatmaps.py` | cell2organoid step 12 of 2026-11-20, earlier `10_summarize_enrichr_disease_vs_NH.py` (script 10: Reactome terms of the step 11 tables in four bands, common and condition-specific, reference- and disease-enriched, with a Δ heatmap per cell type) | tissue-agnostic: reads the `ref_` columns of step 11; `--root` and `--baseline` required, no default paths into the authors' cardiac project, figures default to `<out-dir>/figures`, no cardiac colour map, short names or `--cond-order` default (before: `366adf705606f9319e20fbf5526a60a8`). One fix: a cell type whose step 11 tables hold no term (step 11 then writes only the ORA columns) is skipped, and such a table counts as no terms for its condition, instead of stopping the script with "no significance column" | `0ca688b12f8b9dc39146bd50e5803e59` |
| `check_lognorm.py` | this pipeline | preflight that the h5ad has the cell-type column and a log-scaled layer (formerly a heredoc in the SLURM driver) | |
| `check_spatial.py` | this pipeline | preflight of the Visium slides of a condition against its single-cell h5ad (coordinates, in-tissue spots, abundance columns matching the labels, shared gene symbols), using the slide helpers of `compute_spatial_prior.py` | |
| `make_test_visium.py` | this pipeline | cuts the small Visium test slides in `assets/test_data/` from deconvolved Kuppe slides | |
| `prepare_seed_list.py` | this pipeline | prepares one seed list for a phuEGO-only run (module `PHUEGO`): steps 0 to 2 of `05_prepare_phuego_input.sh` (the seeds with a similarity file, the layer file cut to them, the shadow support folder, `skipped.txt` below 5 seeds) for any semantic similarity, from a phuEGO seed file or a step 07b seed CSV; an accession repeated in one direction keeps its largest |score| (opposite signs seed both directions, as in phuEGO), and more than two layers is an error | |
| `make_test_phuego_support.py` | this pipeline | cuts the small phuEGO support folder of the test profile (`assets/test_data/phuego_support/`) from `support_data_045`: the test seeds and their strongest network neighbours, the network, mean/SD, UniProt map and Fisher gene sets restricted to them, the seeds' similarity files, and degree-preserving rewirings of the cut network as the random networks | |
| `filter_lr_db.py` | this pipeline (sjogren_downstream `scripts/cell2organoid/`) | removes ligand-receptor rows whose receptor, or any `_`-joined subunit, is in an exclusion list | |
| `filter_markers.py` | this pipeline (sjogren_downstream `scripts/cell2organoid/`) | removes depth-artefact genes (ribosomal, heat-shock, tubulin, proteasome, mitochondrial, translation factors) from the script 03 marker tables | |
| `compute_spatial_prior.py` | this pipeline | computes per-condition cell-type co-localisation priors (Strategy A), ligand-class distance decay priors (Strategy B), and spot-level LR co-expression permutation support (Strategy D) from Visium `.h5ad` slides; reads `spatial_range` when present (kernel of the Strategy D test, long-range and intracellular exemption from the co-expression weight) | `685d538619bbb102002baba102ba6f9b` |
| `map_networks_to_space.py` | this pipeline | route 2 of the spatial benchmark (`--spatial_mode end`): maps the final phuEGO networks and script 06 interactions onto the Visium slides (module localisation of all and seed genes against expression-matched random gene sets, cell-type specificity, interaction proximity/co-expression/receiver response, condition swap); imports the kernels, abundance handling and Strategy D test of `compute_spatial_prior.py`; ranges from `spatial_range`, with a `range_unknown` class | `b0828937d97bc0b8544ac1ce349c631f` |
| `annotate_lr_range.py` | this pipeline | adds `spatial_range` (contact, secreted, longrange, intracellular, unknown) and `spatial_range_source` (curated, ligand, family_rule, none) to the ligand-receptor table for the spatial code: the curated category's range, else the ligand's category in its other pairs, else collagen/laminin as ECM, else unknown; `annotation_primary_category` stays untouched | `751d17b0885248635c2c326c82bacab0` |

The two tables in `assets/` come from the same source: `lr_db_curated.csv` is
`database/LIANA_CellChatDB_CellphoneDB_database_curated.csv` (MD5
`669adb1dc799bfa99666b3502faaa01d`) and `uniprot_to_gene.tab` is `database/uniprot_to_gene.tab`
(MD5 `b676cf4ee1fcbb28d8e275c3c577fc8d`).

phuEGO itself (`phuego2` 2.0.1, Giudice, Chen and Petsalaki, EMBL-EBI; bioRxiv
10.1101/2023.08.07.552249) is not on PyPI or bioconda. The package is vendored in
`modules/local/cell2organoid/phuego/resources/usr/bin/phuego/`, with a launcher `phuego2` next to it and its
licence (GPL-3.0-only) in `modules/local/cell2organoid/phuego/resources/LICENSE_phuego2`. Its own
`--version` prints 2.0.0.

One local change, in `generate_net.py`: the module files of each KDE cutoff are sorted by module
number before the module network is written (once for the increased and once for the decreased
network). The original took them in `os.listdir()` order, which depends on the filesystem, so the
same run wrote a different `module_net.graphml` on NFS than on BeeGFS: the order of the module
attributes, the module colours and the labels of nodes in two modules changed, while the networks,
the module memberships and every CSV output stayed the same (the CSV writer already sorts). No
pipeline step reads the graphml files.

| File | Original MD5 | Patched MD5 |
|---|---|---|
| `generate_net.py` | `940e4ba79cbbc584c44949d4ad35a7eb` | `b3b8a0d4eb9480e8d52543839764e3bc` |
| package (`LC_ALL=C md5sum *.py \| sort \| md5sum` in `phuego/`) | `54a01927dbd271e6abad3a449aa567f1` | `16e5c1e5300985045057105fa3113087` |

(An earlier version of this file gave `8607193f48cd49888ea6719b1695eac2` for the unchanged package,
computed with a command that was not recorded.)

phuEGO 2.0.0 (the phuEGO package rewritten for single-cell data: `-ld sc`, the optimal KDE
cutoff search, input validation; Giudice, Chen, Koutsandreas, Petsalaki and Cavalcante, EMBL-EBI)
runs the phuEGO-only routes (`--seeds`, `--analysis phuego`); the full analysis keeps `phuego2`
2.0.1. It is not on PyPI yet, so it is vendored unchanged from haoqichen20/phuego, branch `v2`,
commit `13e847c` ("chore: release 2.0.0 metadata"), in
`modules/local/phuego/resources/usr/bin/phuego_pkg/phuego/`, with a launcher `phuego` in
`resources/usr/bin/` and its licence (GPL-3.0-only) in `modules/local/phuego/resources/LICENSE_phuego`.
Package MD5 (`LC_ALL=C md5sum *.py | sort | md5sum` in `phuego/`): `7c041e72b6b92b923b237cbb3d52fefc`,
the same as the commit's. Once it is published, the module installs it from PyPI instead.

Licence: the original scripts were shared without a licence file. Redistribution terms are
being confirmed with the author; until then this repository stays private.
