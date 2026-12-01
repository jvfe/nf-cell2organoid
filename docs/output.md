# jvfe/nf-cell2organoid: Output

## Introduction

This document describes the output produced by the pipeline. The directories listed below
are created in the results directory after the pipeline has finished.

## Pipeline overview

The pipeline runs the cell2organoid scripts 00 to 03 and the seed step 07b once per condition
(and, for 00, 01 and 07b, once per abundance mode), then phuEGO once per seed set (05), script 06 per condition and mode, script 09 once on the reference
networks, and steps 11, 11b and 12 per mode across conditions. A phuEGO-only run writes the
seed steps' outputs (with `--analysis phuego`) or nothing before phuEGO (with `--seeds`), then
[phuEGO only](#phuego-only), MultiQC and the pipeline information:

- [Ligand-receptor table](#ligand-receptor-table) - the table used for scoring, when receptors were excluded
- [Communication scoring](#communication-scoring) - script 00
- [Receptor activity](#receptor-activity) - script 01
- [TF activity](#tf-activity) - script 02
- [Markers](#markers) - scripts 03 and 03b
- [Seed nodes](#seed-nodes) - step 07b
- [phuEGO networks](#phuego-networks) - script 05
- [phuEGO only](#phuego-only) - with `--seeds` or `--analysis phuego`, instead of script 05 and everything after it
- [Communication after phuEGO](#communication-after-phuego) - script 06
- [Reference enrichment](#reference-enrichment) - script 09
- [Enrichment against the reference](#enrichment-against-the-reference) - steps 11 and 11b
- [Pathway bands](#pathway-bands) - step 12
- [Spatial mapping of the networks](#spatial-mapping-of-the-networks) - with `--spatial_mode end` or `both`
- [MultiQC](#multiqc) - software versions and the parameter summary
- [Pipeline information](#pipeline-information) - report metrics generated during the workflow execution

### Ligand-receptor table

<details markdown="1">
<summary>Output files</summary>

- `lr_db/`
  - `*.filtered.csv`: the ligand-receptor table without the rows whose receptor (or a subunit) is in `--excluded_receptors`. Only written when the parameter is set.

</details>

### Communication scoring

<details markdown="1">
<summary>Output files</summary>

- `ccc/<mode>/<condition>_CCC_no_spatial/`
  - `original_scores_no_spatial.csv`: every ligand-receptor and sender-receiver combination with supply, demand, competition-normalised score and evidence weight.
  - `CCI_significant_no_spatial_zscore_<z>.csv`: edges above the z-score threshold.
  - `CCI_significant_no_spatial_permNorm_q_<q>.csv`: edges with permutation p and BH q below the threshold (needs `--n_perm > 0`).
  - `CCI_highconf_permNorm_q_<q>__rankpct_<r>.csv`: the high-confidence table that scripts 01 and 04 read.
- `spatial_check/` (whenever `--spatial_mode` is not `none`)
  - `<condition>_spatial_check.csv`: one row per slide from the preflight (`bin/check_spatial.py`): spots in tissue, where the coordinates came from, the cell types matched and missing, abundance columns that match no label, genes shared with the single-cell data, `status` (`ok`, `warning`, `error`) and the messages.
- `spatial_prior/` (only with `--spatial_mode in_loop` or `both`)
  - `<condition>_spatial_prior_ct.csv`: cell-type pair spatial priors (`prior_A`, `prior_contact`, `prior_secreted`, `prior_longrange`) and observed-over-expected spatial enrichment ratios aggregated across slides (median and IQR).
  - `<condition>_spatial_support_lr.csv`: spot-level bivariate $(L, R)$ co-expression permutation statistics (`spatial_lr_support_frac`, `spatial_lr_median_z`, `spatial_lr_weight`) across slides.
  - `<condition>_spatial_per_slide_summary.csv`: per-slide QC and cell-type abundance summary.
- `ccc_spatial/<mode>/<condition>_CCC_no_spatial/` (only with `--spatial_mode in_loop` or `both`)
  - The CCC tables above, scored with the spatial weights inside script 00, including `spatial_strategy`, `spatial_ct_prior`, `spatial_lr_support_frac`, `spatial_lr_median_z`, `spatial_lr_weight`, and `spatial_weight`.

</details>

`<mode>` is `global` or `within_ct`. The `global` mode divides the number of cells expressing
a gene by all cells, `within_ct` by the cells of that type, which changes the supply and demand
of rare cell types.

### Receptor activity

<details markdown="1">
<summary>Output files</summary>

- `receptor_activity/<condition>/<mode>/`
  - `<condition>__<cell_type>__receptor_activity_from_CCI__FULL.csv`: every receptor of the receiving cell type with inflow, capacity, utilisation and the rank score.
  - `<condition>__<cell_type>__receptor_activity_from_CCI__TOP30.csv`: the top receptors (`--top_n_receptors_table`).

</details>

### TF activity

<details markdown="1">
<summary>Output files</summary>

- `tf_activity/<condition>/`
  - `TF_activity_by_celltype.csv`: ULM activity of every CollecTRI regulon on the log-normalised layer, averaged per cell type.
  - `TF_activity_by_celltype_zscore.csv`: the same, z-scored per TF across the cell types of the condition.
  - `TF_activity_by_celltype_group_t.csv`: Welch t of per-cell activity, each cell type against all other cells (with `--tf_rank_by group_t`).
  - `TF_gene_expression_fraction_by_celltype.csv`: fraction of each cell type's cells in which the TF's own gene is detected.
  - `<cell_type>_TF_activity_top20.csv`: the top 20 TFs of each cell type as ranked by `--tf_rank_by` (`SYMBOL`, `RWRS` = ranking score), with mean activity, z-score, expression fraction and the group t-statistic.
  - `TF_activity_run_info.csv`: the layer and its value range, the decoupler call used, the ranking settings and the cells per type.

</details>

### Markers

<details markdown="1">
<summary>Output files</summary>

- `degs/<condition>/`
  - `<cell_type>_DEGs.csv`: one-versus-rest Wilcoxon markers within the condition (these are markers of the type, not disease-versus-control genes).
- `degs_filtered/<condition>/` (only with `--filter_markers`)
  - `<cell_type>_DEGs.csv`: the same tables without the blacklisted gene families.
  - `filter_summary.csv`: how many genes were removed per cell type, with examples.

</details>

### Seed nodes

<details markdown="1">
<summary>Output files</summary>

- `seeds/<condition>/<mode>/`
  - `<cell_type>_no_ST_seed_nodes_phuego_activity_cci__<condition>__<mode>.csv`: the seed set of the cell type (`Protein`, `SYMBOL`, `RWRS` weight, `seed_source`: `receptor_activity`, `tf_activity` or `deg_fill`); this is the phuEGO input.
  - `<cell_type>_no_ST_seed_nodes_phuego_activity_cci__<condition>__<mode>.txt`: the same seeds in phuEGO's two-column format.
  - `seed_summary__<condition>__<mode>.tsv`: per cell type, how many receptors, TFs and DEGs became seeds (against `--seed_n_rec`, `--seed_n_tf`, `--seed_n_deg`), which ones, the stress TFs removed and the input tables used.

</details>

### phuEGO networks

<details markdown="1">
<summary>Output files</summary>

- `phuego/<condition>/<mode>/<seed file stem>/`: one phuEGO result per seed set, as the `phuego2` CLI writes it.
  - `rwr_scores.txt`, `pvalues.txt`, `start_seeds.txt`: propagation scores and empirical p-values against the 1,000 random networks.
  - `increased/`: the network of the positively weighted seeds (all seeds of step 07b are positive, so `decreased/` stays empty).
    - `rwr_net.graphml`, `seed_fisher/`, `rwr_fisher/`: the propagated network and enrichment of the seeds and of the network.
    - `KDE_<cutoff>/networks/`: `module_net_edgelist.csv`, `module_net_nodes_attribute.csv`, `KDE.graphml`, `module_net.graphml`, `supernodes_net.txt`; one folder per `--phuego_kde_cutoff` value.
    - `KDE_<cutoff>/modules/module_<n>/`: the nodes and enrichment of each module.
- `phuego_input/<condition>/<mode>/<seed file stem>/`: the files script 05 prepared from the seed CSV: all seeds, the seeds with a Resnik similarity file (the phuEGO input), the seeds dropped for lacking one, and the layer definitions. A `skipped.txt` here means fewer than 5 seeds remained and phuEGO was not run for that cell type.

</details>

### phuEGO only

<details markdown="1">
<summary>Output files</summary>

Runs with `--seeds` or `--analysis phuego` (see [usage](usage.md#running-phuego-alone)) write
phuEGO 2.0.0 results and nothing after them.

- `phuego/<sample>/` (`--seeds`) or `phuego/<condition>/<mode>/<seed file stem>/` (`--analysis phuego`): the phuEGO result, laid out as above; `decreased/` holds the networks of negatively scored seeds. `optimization_results.txt` gives the KDE cutoff phuEGO chose for each direction (`KDE_optimal/`).
- `phuego_input/<sample>/` (or the same path as the result): `seeds.txt`, the seeds given to phuEGO; `dropped.txt`, the others with the reason (no similarity file in the support data, a score of 0, a score that is not a number); `layers.txt`, the layer file cut to the seeds, when there is one; `seed_summary.tsv`, the counts; and `skipped.txt` when fewer than 5 seeds remained and phuEGO was not run.

</details>

### Communication after phuEGO

<details markdown="1">
<summary>Output files</summary>

- `ccc_after_phuego/<mode>/<condition>/custom_layers_top20_receptors/` (script 06)
  - `<mode>_<cci>_CCI_after_phuego_net.csv`: the high-confidence CCI edges whose ligand is in the sender's network and receptor in the receiver's (KDE folder `--ccc_kde_target`), for every sender and receiver.
  - `allLR/` and `secretedLigand/`: all edges and non-intracellular edges. `<mode>_<cci>__edges.csv` (the filtered edges, the input of the spatial mapping and of downstream analyses) and `<mode>_<cci>__celltype_in_vs_out.*` are written once; the ligand rankings, tables and plots are written per receiver, prefixed with its name.

</details>

### Reference enrichment

<details markdown="1">
<summary>Output files</summary>

- `enrichment_reference/<reference condition>/`
  - `tables/new/<mode>/<KDE>/<library>/<cell type>/ORxFDR__<reference>__alpha<alpha>__{ALL,top20,plot_top20}.csv`: over-representation of the network genes of each reference cell type in Reactome, GO BP and BioPlanet, scored as log2(odds ratio) × −log10(FDR).
  - `tables/decision_summary__<reference>_only.csv`: one row per network, library and cell type.
  - `figures/`: top-term bar plots.
  - `universe/`: the protein and gene background, every protein of the phuEGO support data; step 11 reuses the gene universe.

</details>

### Enrichment against the reference

<details markdown="1">
<summary>Output files</summary>

- `enrichment_diff/` (step 11, one run per mode, KDE folder `--ccc_kde_target`)
  - `<mode>/<KDE>/<library>/<cell type>/ORxFDR__<reference>_vs_<condition>__alpha<alpha>__ALL.csv`: every term enriched (FDR ≤ `--enrich_alpha`) in the reference's or the condition's network of the cell type, with both enrichment scores (log2 odds ratio × −log10 FDR), their difference `delta_ref_minus_dis` (reference minus condition; columns of the reference network start with `ref_`, those of the condition with `dis_`), the Fisher test on the genes found in only one network (`a_hits` … `d_rest`, `diff_OR`, `p_diff`, `q_diff`) and `sig_diff`. Libraries: `Reactome`, `GO_BP`, `BioPlanet`.
  - `decision_summary__<reference>_vs_diseases_fisher__<mode>.csv`: one row per cell type, condition and library with the network sizes, the genes unique to each network, the terms tested and the differential terms in each direction.
- `enrichment_diff/plots/<mode>/` (step 11b, one run per mode)
  - `figures/<mode>/<KDE>/<library>/<cell type>/`: mirror plots of the reference against each condition (`mirror__…__top<n>.png`, and split by direction), against all conditions together, and a heatmap of the score differences; stars mark `sig_diff`.
  - `tables/…`: the step 11 tables with the rows of each plot next to them.

</details>

### Pathway bands

<details markdown="1">
<summary>Output files</summary>

- `enrichment_bands/<mode>/` (step 12, Reactome; only with two or more conditions besides the reference)
  - `tables/<cell type>/<cell type>__organized_long.csv` and `tables/ALL_celltypes__organized_long.csv`: the terms of each band (more enriched in the reference, common or condition-specific; more enriched in the conditions, common or per condition) with the score difference per condition and its significance.
  - `figures/<cell type>__delta_heatmap_organized.png`: the bands as a heatmap of score differences per condition.

</details>

### Spatial mapping of the networks

<details markdown="1">
<summary>Output files</summary>

- `spatial_network/<mode>/` (only with `--spatial_mode end` or `both`)
  - `module_localisation.csv`: per condition, cell type and unit (the whole network or a phuEGO module) and gene variant (all genes or seed genes): mean correlation with the own cell type, combined z, p, q, slides agreeing, the `localised` call, and the z-score against every cell type with the specificity derived from it. `module_localisation_per_slide.csv` holds the per-slide values.
  - `interaction_support.csv`: per script 06 interaction, the proximity percentile, co-expression z, receiver response correlation (and the module used), their q-values and the support class. The per-slide and per-module tables (`interaction_c*_per_slide.csv`, `interaction_response_per_module.csv`) hold the details.
  - `condition_swap.csv`: whole-network localisation of every condition's networks on every condition's slides.
  - `spatial_networks/<condition>/<cell type>/module_net_edgelist_spatial.csv`: the phuEGO edge list with the localised modules of each edge; edges in localised modules make up the spatially supported network.
  - `figures/`: specificity matrices, interaction support by sender and receiver, support classes, the condition swap, and spot maps of the best-localised modules next to their cell type's abundance.

</details>

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.

</details>

The report holds the software versions of every task and the parameter summary of the run.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
