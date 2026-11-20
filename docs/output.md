# jvfe/nf-cell2organoid: Output

## Introduction

This document describes the output produced by the pipeline. The directories listed below
are created in the results directory after the pipeline has finished.

## Pipeline overview

The pipeline runs the cell2organoid scripts 00 to 04 once per condition (and, for 00, 01 and
04, once per abundance mode). With `--phuego_support` it continues with phuEGO once per seed set
(05), script 06 per condition and mode, scripts 07, 08, 11, 12 and 13 per mode across conditions, and
script 09 once on the control networks:

- [Ligand-receptor table](#ligand-receptor-table) - the table used for scoring, when receptors were excluded
- [Communication scoring](#communication-scoring) - script 00
- [Receptor activity](#receptor-activity) - script 01
- [TF activity](#tf-activity) - script 02
- [Markers](#markers) - scripts 03 and 03b
- [Seed nodes](#seed-nodes) - script 04
- [phuEGO networks](#phuego-networks) - script 05
- [Communication after phuEGO](#communication-after-phuego) - scripts 06, 07, 08 and 11
- [Reference enrichment](#reference-enrichment) - script 09
- [Module coupling](#module-coupling) - script 12
- [Receptor-guided targets](#receptor-guided-targets) - script 13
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

### phuEGO networks

<details markdown="1">
<summary>Output files</summary>

- `phuego/<condition>/<mode>/<seed file stem>/`: one phuEGO result per seed set, as the `phuego2` CLI writes it.
  - `rwr_scores.txt`, `pvalues.txt`, `start_seeds.txt`: propagation scores and empirical p-values against the 1,000 random networks.
  - `increased/`: the network of the positively weighted seeds (all seeds of script 04 are positive, so `decreased/` stays empty).
    - `rwr_net.graphml`, `seed_fisher/`, `rwr_fisher/`: the propagated network and enrichment of the seeds and of the network.
    - `KDE_<cutoff>/networks/`: `module_net_edgelist.csv`, `module_net_nodes_attribute.csv`, `KDE.graphml`, `module_net.graphml`, `supernodes_net.txt`; one folder per `--phuego_kde_cutoff` value.
    - `KDE_<cutoff>/modules/module_<n>/`: the nodes and enrichment of each module.
- `phuego_input/<condition>/<mode>/<seed file stem>/`: the files script 05 prepared from the seed CSV: all seeds, the seeds with a Resnik similarity file (the phuEGO input), the seeds dropped for lacking one, and the layer definitions. A `skipped.txt` here means fewer than 5 seeds remained and phuEGO was not run for that cell type.

</details>

### Communication after phuEGO

<details markdown="1">
<summary>Output files</summary>

- `ccc_after_phuego/<mode>/<condition>/custom_layers_top20_receptors/` (script 06), or one
  `ccc_after_phuego/<mode>/<condition>/<receiver>/` per receiver of `--ccc_targets`; the filtered
  edges are the same in each, and scripts 07 to 13 read those of the first receiver
  - `<target>_<mode>_<cci>_CCI_after_phuego_net.csv`: the high-confidence CCI edges whose ligand is in the sender's network and receptor in the receiver's (KDE folder `--ccc_kde_target`).
  - `allLR/` and `secretedLigand/`: ligand rankings, tables and plots for the receiver, all edges and non-intracellular edges; `*__edges.csv` holds the filtered edges for every receiver and feeds scripts 07 and 08.
- `ccc_after_phuego/cell_proportions/`: cell-type percentages per condition, used to size the nodes of the figures.
- `ccc_after_phuego/figures_all/<mode>/<cell type>/` (script 07) and `figures_paracrine/<mode>/<cell type>/` (script 08): dot plots, heatmaps, Sankeys, delta lollipops against `--reference_condition` and network diagrams, with the summary tables behind them.
- `ccc_after_phuego/figures_sankey/<mode>/` (script 11): per sender (`<cell type>/`), the top secreted and ECM ligands it sends, the receivers and their receptors, per condition and side by side; `_tissue_top_ligands/` holds the tissue-wide top ligands with the share each sender contributes.

</details>

### Reference enrichment

<details markdown="1">
<summary>Output files</summary>

- `enrichment_reference/<reference condition>/`
  - `tables/new/<mode>/<KDE>/<library>/<cell type>/ORxFDR__NH__alpha<alpha>__{ALL,top20,plot_top20}.csv`: over-representation of the network genes of each control cell type in Reactome, GO BP and BioPlanet, scored as log2(odds ratio) × −log10(FDR). The `NH` in the file name is the authors' and stands for the reference condition.
  - `tables/decision_summary__NH_only.csv`: one row per network, library and cell type.
  - `figures/`: top-term bar plots.
  - `universe/`: the protein and gene background, every protein of the phuEGO support data; script 12 reuses it.

</details>

### Module coupling

<details markdown="1">
<summary>Output files</summary>

- `module_coupling/<mode>/` (script 12, analyses couple and annotate, KDE folder `--ccc_kde_target`)
  - `tables/couple/receptor_to_module_all_contexts.csv`: every receptor of the script 06 edges into a cell type, the phuEGO module of the disease network it falls in, and whether that module is shared with the reference network, emergent (no reference module with Jaccard ≥ 0.25), or `bridge` when the receptor is in no module; with the receptor's inflow in both conditions. Per cell type in `couple/<cell type>/<mode>/<KDE>/`.
  - `tables/couple/gained_receptors_into_emergent_modules.csv`: receptors that gain inflow against the reference and feed an emergent module. Columns named `..._NH` refer to `--reference_condition`.
  - `tables/module_annotation/`: membership of the emergent and lost modules (`module_membership.csv`), their over-representation in Reactome, GO BP and BioPlanet against the support-data universe (`module_enrichment_all.csv`) and the top terms per module (`module_top_term_summary.csv`).
  - `figures/`: receptor-to-module and module annotation plots.

</details>

### Receptor-guided targets

<details markdown="1">
<summary>Output files</summary>

- `receptor_targets/<mode>/` (script 13, KDE folder `--ccc_kde_target`)
  - `tables/disease_enriched_receptors_all_contexts.csv`: receptors whose inflow rises against `--reference_condition`, per cell type and condition.
  - `tables/receptor_module_summary_all_contexts.csv`: the modules those receptors reach.
  - `tables/ccc_guided_module_gate_targets_all_contexts.csv` and `..._consensus.csv`: network nodes scored as targets (receptor exposure, receptor paths, module bridging, keystone value, penalties for genes central in the reference network and for a fixed list of promiscuous hubs such as SRC, AKT1 and MTOR), per context and as a consensus across contexts.
  - `tables/<cell type>/`: the per-context tables; `figures/`: target scatter plots, receptor-module networks and the sender → ligand → receptor → target backbone.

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
