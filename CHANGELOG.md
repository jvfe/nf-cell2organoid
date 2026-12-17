# jvfe/nf-cell2organoid: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v3.3.0 - 2026-12-17

### `Changed`

- Step 10 draws one heatmap per comparison, `<cell type>_<condition>_vs_<reference>_network_pathways_heatmap`, with the 10 pathways that differ most in the test (lowest q), their scores in the two networks and the direction; the note under it gives how many pathways differ in all. Before, the heatmaps showed the pathways chosen by theme in every condition, and a pathway that differed was only visible when it was also among them (in one liver dataset, 9 of 79). The theme heatmaps are drawn only when there is nothing to compare (a single condition). The layers heatmaps (`_layers_heatmap`) are gone; the scores of each seed layer stay in the tables. The tables are unchanged, apart from the new `in_figure` column in `<cell type>_diff_tests.tsv` and `stars_in_figure` in `diff_test_summary.tsv`
- Each of step 10's heatmaps has its own colour scale, from 0 to its largest score, instead of one scale for all the heatmaps of a cell type, so that the differences within a figure stay visible

## v3.2.0 - 2026-12-16

### `Changed`

- `--collectri` defaults to the human CollecTRI table shipped with the pipeline, so it is only needed to use another version. The table moved from `assets/test_data/` to `assets/collectri_human.csv`, unchanged

## v3.1.0 - 2026-12-15

### `Added`

- Step 10 tests which pathways differ between each condition and the reference: a Fisher exact test on the genes found in only one of the two networks, per cell type, with FDR over the pathways with at least 5 such genes. New files in `network_enrichment/<mode>/`: `<cell type>/<cell type>_diff_tests.tsv` and `diff_test_summary.tsv`; new `star` columns in the tables of chosen pathways

### `Changed`

- Step 10's heatmaps show a star where the test finds a difference (q < 0.05, odds ratio of at least 1.5) instead of the up and down marks, which were a rule on the scores and not a test. The marks stay in the tables (`mark` columns), unchanged. The heatmaps of a cell type share one colour scale
- `--enrich_floor_conditions` also tests its two conditions against each other: a pathway that differs between them gets no star. When one of the two is the reference, the marks of the other are no longer limited by their own difference. The `floor` column is now `normal_floor`

### `Fixed`

- `npad` profile: tasks run their containers with Apptainer (`assets/npad/singularity`), because on sc2 Singularity 3.7.1 can hang at start, so that the task never ends and the node goes out of service

## v3.0.0 - 2026-12-11

### `Added`

- `--condition_order` sets the order of the conditions in the pathway tables and heatmaps (default: the reference, then the samplesheet's order)
- `--enrich_floor_conditions` names two conditions, for example two healthy groups; a pathway is then marked as changed only when its change against the reference is larger than the difference between those two. Off by default
- Gene detection per cell type (`network_enrichment/detection/`), computed from each condition's h5ad, for the identity pathways of step 10

### `Changed`

- The comparison of pathways across conditions is one step, step 10, in place of scripts 09, 11, 11b and 12. For each cell type and condition, Reactome pathways are tested in the whole phuEGO network and in its proteins supported by each seed layer, against random protein sets matched on network degree, with FDR over the pathways with at least `--enrich_min_hits` network proteins. Each cell type gets the same rows in every condition, in three themes (identity, tissue interface, signalling), with up and down marks where the score changes by `--enrich_min_fold` against the reference. All conditions are compared in one table and heatmap per cell type, in `network_enrichment/<mode>/`; `enrichment_reference/`, `enrichment_diff/` and `enrichment_bands/` are gone. The step reads the `--ccc_kde_target` network (default `KDE_optimal`)
- Gene sets: Reactome_2022 with Reactome's pathway hierarchy (`--reactome_gmt`, `--reactome_relation`) replace Reactome_Pathways_2024, GO Biological Process 2025 and BioPlanet 2019
- Removed parameters: `--gobp_gmt`, `--bioplanet_gmt`, `--enrich_kde_tags`, `--enrich_alpha`, `--enrich_top_terms`, `--enrich_diff_q`, `--enrich_diff_min_or`, `--enrich_diff_min_hits`. New: `--enrich_fdr`, `--enrich_min_hits`, `--enrich_layer_support`, `--enrich_rows_per_theme`, `--enrich_min_fold`
- `--ccc_kde_target` and `--spatial_network_kde` now default to `KDE_optimal`, the cutoff phuEGO chose for each network (was `KDE_0.7`). Interactions after phuEGO, the comparison with the reference, its plots and the spatial mapping change, and their output folders are named `KDE_optimal`. Set both to `KDE_0.7` to reproduce earlier runs
- Docs: how to set the reference condition
- phuEGO is installed from PyPI (`phuego==2.0.0`) in both phuEGO steps, with new containers. The two vendored copies are gone: `phuego2` 2.0.1 for the full analysis, and phuEGO 2.0.0 from its development branch for phuEGO-only runs. On 16 healthy-heart cell types and phuEGO's EGF example, the networks, RWR scores and modules are byte-identical to those of `phuego2` 2.0.1. The ego and Fisher files list the same members in another order, and each KDE network gets its own Fisher files (`<direction>/KDE_*/fisher/`). The software versions report names `phuego` 2.0.0 (was `phuego2` 2.0.1)
- Docs: the phuego_support pipeline link points to its release, `haoqichen20/phuego_support` v2.0.0

### `Fixed`

- A `--reference_condition` that is not a condition of the samplesheet stops the run at the start, not after phuEGO
- Script 05's log counted no shadow links, because the phuEGO container has no `find`
- Docs: phuEGO alone on seed lists (`--seeds`) also works for mouse, with the support folder `support_data_03`

## v2.0.0 - 2026-12-08

### `Changed`

- Output names no longer carry the name parts of the authors' own runs; code that reads these files needs the new names. The renaming itself changes no result
  - seed sets and phuEGO results: `<cell type>_seed_nodes__<condition>__<mode>` (was `<cell type>_no_ST_seed_nodes_phuego_activity_cci__<condition>__<mode>`)
  - communication: `<condition>_CCC/original_scores.csv` and `CCI_significant_*.csv` (was `<condition>_CCC_no_spatial/original_scores_no_spatial.csv` and `CCI_significant_no_spatial_*.csv`), also in `ccc_spatial/`
  - communication after phuEGO: `ccc_after_phuego/<mode>/<condition>/allLR` and `secretedLigand`, without the `custom_layers_top20_receptors` folder
  - reference enrichment: `tables/<mode>/...` and `figures/<mode>/...`, without the `new` folder, with plain cell-type names; `decision_summary__*_only.csv` has no `net_label` column
- `--ccc_complex_rule` defaults to `all` (was `exact`): multi-subunit ligands and receptors (e.g. `TGFBR1_TGFBR2`) are kept when every subunit is in the network, instead of never. On healthy-heart data it keeps 1,977 interactions (`exact` keeps 1,657). Runs with the defaults keep more interactions after phuEGO than before
- The heart-specific names left inside the scripts (comments, help texts, variables, default paths) are gone; scripts 06 and 07b require their input paths

### `Fixed`

- Script 06 with `--ccc_complex_rule exact`: a cell type without a network no longer borrows the network of another whose name is part of its own (`Mast_cell` took that of `T_cell`); its interactions are dropped, as with `all` and `any`
- Script 06 finds the network of cell types whose label has characters that file names replace (`CD4+ T cell`)

## v1.6.1 - 2026-12-07

### `Fixed`

- phuEGO runs with leidenalg 0.11.0 (was 0.12.0), scipy 1.14.1 (was 1.18.1) and numpy 2.2.6 (was 2.3.5, which scipy 1.14 does not support), in the full analysis and the phuEGO-only routes. These versions reproduce the networks of the authors' runs: leidenalg 0.12 groups the same network into different modules, and from scipy 1.15 on rounding differences can drop a seed and its neighbours

## v1.6.0 - 2026-12-01

### `Added`

- phuEGO alone, with phuEGO 2.0.0 (vendored in `modules/local/phuego/` until it is on PyPI; the full analysis keeps `phuego2` 2.0.1). Two routes, both without the steps after phuEGO:
  - `--seeds`: a samplesheet of the user's own seed lists (`sample,seeds[,layers]`; UniProt accession and score), instead of `--input`, with `--phuego_preset` `sc` (the full analysis's phuEGO settings) or `phospho` (phuEGO's defaults: gic similarity, kinase layers); each preset fixes every phuEGO option
  - `--input` with `--analysis phuego`: the seed steps (00 to 04 and 07b), then phuEGO 2.0.0 on each seed set
- `bin/prepare_seed_list.py`: script 05's seed filter (seeds with a similarity file, at least 5) for any similarity, from a phuEGO seed file or a step 07b seed CSV. It keeps one score per protein and direction, the largest |score|, so phosphosite tables with repeated proteins work
- The `test_phuego` profile and tests of both routes; the test support folder gains `receptor_tf.txt` and `pfam_domains.txt` from `support_data_045`

### `Changed`

- `--input`, `--collectri` and `--reference_condition` are no longer required by the schema; the pipeline checks at the start what each route needs (`--input` or `--seeds`; `--collectri` with `--input`; `--reference_condition` for the full analysis)

## v1.5.0 - 2026-12-01

### `Changed`

- Tissue-agnostic: the scope is human data of any tissue (see the scope section of `docs/usage.md`). The scripts named after the heart or the authors' reference (NH) are renamed (`00_ccc.py`, `09_enrichment_reference.py`, `11_enrichment_diff_vs_reference.py`, `11b_enrichment_plots_vs_reference.py`), and the cardiac defaults, colour maps, paths and labels left in the scripts are gone; the analysis is unchanged
- Outputs name the reference condition instead of `NH`: step 09 writes `ORxFDR__<reference>__alpha*`, `<reference>_top_pathways__*.png` and `decision_summary__<reference>_only.csv`, and its plots' legend and the step 11b heatmap title name the reference. The reference network's columns in steps 09 and 11 start with `ref_` instead of `NH_` (`ref_score`, `delta_ref_minus_dis`, `n_sig_ref`, ...); code that reads these tables needs the new names
- Script 06's manifest is `phuego_validated_cci__manifest__*.csv`

### `Fixed`

- Step 12 stopped with "no significance column" when a cell type had no enriched term in some reference-vs-condition pair (step 11 then writes a table without the test columns); such pairs now count as no terms, and a cell type without any is skipped

### `Added`

- A pipeline test on the test cells relabelled as another tissue, with three conditions and a reference named `healthy`; it also runs step 12

## v1.4.0 - 2026-11-27

### `Added`

- `-profile codon` for the EMBL-EBI codon cluster (SLURM, Singularity), adapted from nf-core/configs' `ebi_codon_slurm` (MIT): it also retries tasks killed for memory or time, so the base config's larger requests apply

## v1.3.0 - 2026-11-27

### `Changed`

- Script 06 ranks ligands towards every receiver cell type by default instead of a cardiomyocyte-like label, so the pipeline needs no tissue-specific label; `--ccc_targets` limits the ranking to some receivers. One task per condition and mode; the receiver-independent tables (`<mode>_<cci>_CCI_after_phuego_net.csv`, `__edges.csv`, `__celltype_in_vs_out.*`) are written once and named without a receiver, and the per-receiver rankings keep their names. The cardiomyocyte rankings are unchanged

## v1.2.0 - 2026-11-25

### `Changed`

- The Reactome, GO BP and BioPlanet gene-set libraries are shipped in `assets/gene_sets/` (Enrichr copies of 2026-11-25) and are the defaults of `--reactome_gmt`, `--gobp_gmt` and `--bioplanet_gmt`, which are no longer required: Enrichr changes a library's genes without renaming it, so a fixed copy keeps runs comparable

## v1.1.0 - 2026-11-25

### `Added`

- phuEGO propagation of every seed set (script 05, phuEGO 2.0.1 vendored in the module)
- Scripts 06 to 09: communication edges kept by the networks, figures across conditions and pathway enrichment of the control networks
- Scripts 11, 12 (analyses couple and annotate) and 13: outgoing top-ligand Sankeys, receptor-to-module coupling with module annotation, and receptor-guided target scoring

### `Changed`

- Renamed from cell2seeds to nf-cell2organoid
- phuEGO is no longer optional: `--phuego_support`, `--reference_condition`, `--reactome_gmt`, `--gobp_gmt` and `--bioplanet_gmt` are required, and a run without them fails at the start instead of stopping at the seeds

## v1.0.0 - 2026-10-26


Initial release (as jvfe/cell2seeds), created with the [nf-core](https://nf-co.re/) template: cell2organoid scripts 00 to 04 as modules, test profile on Kuppe 2022 subsets, NPAD profile, regression-checked against the SLURM drivers on the gland data (89 of 90 seed files byte-identical, the other equal to 1e-16).

### `Added`

### `Fixed`

### `Dependencies`

### `Deprecated`
