# jvfe/cell2seeds: Output

## Introduction

This document describes the output produced by the pipeline. The directories listed below
are created in the results directory after the pipeline has finished.

## Pipeline overview

The pipeline runs the cell2organoid scripts 00 to 04 once per condition (and, for 00, 01 and
04, once per abundance mode):

- [Ligand-receptor table](#ligand-receptor-table) - the table used for scoring, when receptors were excluded
- [Communication scoring](#communication-scoring) - script 00
- [Receptor activity](#receptor-activity) - script 01
- [TF activity](#tf-activity) - script 02
- [Markers](#markers) - scripts 03 and 03b
- [Seed nodes](#seed-nodes) - script 04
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
- `spatial_prior/` (only with `--spatial_input`)
  - `<condition>_spatial_prior_ct.csv`: cell-type pair spatial priors (`prior_A`, `prior_contact`, `prior_secreted`, `prior_longrange`) and observed-over-expected spatial enrichment ratios aggregated across slides (median and IQR).
  - `<condition>_spatial_support_lr.csv`: spot-level bivariate $(L, R)$ co-expression permutation statistics (`spatial_lr_support_frac`, `spatial_lr_median_z`, `spatial_lr_weight`) across slides.
  - `<condition>_spatial_per_slide_summary.csv`: per-slide QC and cell-type abundance summary.
- `ccc_spatial/<mode>/<condition>_CCC_no_spatial/` (only with `--spatial_input`)
  - Spatially weighted/filtered versions of the CCC tables above, including `spatial_strategy`, `spatial_ct_prior`, `spatial_lr_support_frac`, `spatial_lr_median_z`, `spatial_lr_weight`, and `spatial_weight`.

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
  - `TF_activity_by_celltype.csv`: ULM activity of every CollecTRI regulon averaged per cell type.
  - `<cell_type>_TF_activity_top20.csv`: the 20 most active TFs of each cell type with their score.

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
  - `<cell_type>_no_ST_seed_nodes_phuego_activity_cci__<condition>__<mode>.csv`: the seed set of the cell type with a `seed_source` column (receptor, TF or marker layer) and the weight; this is the phuEGO input.
  - `<cell_type>_no_ST_seed_nodes_phuego_activity_cci__<condition>__<mode>.txt`: the same seeds in phuEGO's two-column format.
  - `background_universe_stats__<condition>__<mode>.csv`: size of the background gene universe per cell type.
  - combined-input and markers-added tables used to build the seeds.
- `rec_tf_pathways/<condition>__<mode>/`
  - Reactome over-representation tables of the top receptors plus TFs per cell type, which gate the TF seeds.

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
