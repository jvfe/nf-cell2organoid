# jvfe/nf-cell2organoid: Output

The results folder (`--outdir`) holds one folder per stage. `<mode>` is the abundance mode,
`global` (expression fractions over all cells) or `within_ct` (within each cell type).

- [Communication scoring](#communication-scoring)
- [Receptor activity](#receptor-activity)
- [TF activity](#tf-activity)
- [Markers](#markers)
- [Seed sets](#seed-sets)
- [phuEGO networks](#phuego-networks)
- [Communication after phuEGO](#communication-after-phuego)
- [Reference enrichment](#reference-enrichment)
- [Enrichment against the reference](#enrichment-against-the-reference)
- [Pathway bands](#pathway-bands)
- [Spatial mapping](#spatial-mapping), with `--spatial_mode end` or `both`
- [phuEGO alone](#phuego-alone), with `--seeds` or `--analysis phuego`
- [MultiQC and pipeline information](#multiqc-and-pipeline-information)

### Communication scoring

- `ccc/<mode>/<condition>_CCC_no_spatial/`
  - `original_scores_no_spatial.csv`: every ligand-receptor pair between every sender and receiver, with its score.
  - `CCI_significant_no_spatial_permNorm_q_<q>.csv`: the edges significant in the permutation test.
  - `CCI_highconf_permNorm_q_<q>__rankpct_<r>.csv`: the high-confidence edges used in the rest of the pipeline.
- `ccc_spatial/<mode>/...` (`--spatial_mode in_loop` or `both`): the same tables, scored with spatial weights.
- `spatial_prior/` (`in_loop` or `both`): the spatial weights per cell-type pair and ligand-receptor pair.
- `spatial_check/` (any spatial mode): the start-up check of each slide.
- `lr_db/*.filtered.csv` (with `--excluded_receptors`): the ligand-receptor table used.

### Receptor activity

- `receptor_activity/<condition>/<mode>/<condition>__<cell_type>__receptor_activity_from_CCI__FULL.csv`: every receptor of the receiving cell type with its inflow, capacity, utilisation and rank score; `__TOP30.csv` holds the top receptors.

### TF activity

- `tf_activity/<condition>/`
  - `TF_activity_by_celltype.csv` (and `_zscore`, `_group_t`): TF activity per cell type.
  - `<cell_type>_TF_activity_top20.csv`: the top TFs of each cell type, as ranked by `--tf_rank_by`.
  - `TF_gene_expression_fraction_by_celltype.csv`: how often each TF's own gene is detected.

### Markers

- `degs/<condition>/<cell_type>_DEGs.csv`: markers of each cell type against the other cell types of the condition (not disease-versus-control genes).
- `degs_filtered/<condition>/` (with `--filter_markers`): the same, without the depth-related gene families, and a `filter_summary.csv`.

### Seed sets

- `seeds/<condition>/<mode>/`
  - `<cell_type>_..._seed_nodes_...csv`: the seed set of each cell type (`Protein`, `SYMBOL`, weight, and whether it came from the receptors, TFs or markers).
  - `seed_summary__<condition>__<mode>.tsv`: how many receptors, TFs and markers became seeds per cell type.

### phuEGO networks

- `phuego/<condition>/<mode>/<seed set>/`: one phuEGO result per cell type.
  - `increased/KDE_<cutoff>/networks/module_net_edgelist.csv` and `module_net_nodes_attribute.csv`: the network.
  - `increased/KDE_<cutoff>/modules/module_<n>/`: the nodes and enrichment of each module.
  - `rwr_scores.txt`, `pvalues.txt`: propagation scores and p-values.
- `phuego_input/<condition>/<mode>/<seed set>/`: the seeds given to phuEGO and those dropped for lacking similarity data. `skipped.txt` means fewer than 5 seeds were left and phuEGO did not run for that cell type.

### Communication after phuEGO

- `ccc_after_phuego/<mode>/<condition>/custom_layers_top20_receptors/`
  - `<mode>_<cci>_CCI_after_phuego_net.csv`: the high-confidence edges whose ligand is in the sender's network and receptor in the receiver's.
  - `allLR/` and `secretedLigand/`: all edges, and those with a secreted ligand: `<mode>_<cci>__edges.csv` and, per receiver cell type, its ligand ranking with tables and plots.

### Reference enrichment

- `enrichment_reference/<reference>/`
  - `tables/.../ORxFDR__<reference>__alpha<alpha>__ALL.csv`: Reactome, GO BP and BioPlanet terms enriched in each reference cell type's network.
  - `tables/decision_summary__<reference>_only.csv`: one row per network, library and cell type.
  - `figures/`: top-term bar plots.

### Enrichment against the reference

- `enrichment_diff/<mode>/.../ORxFDR__<reference>_vs_<condition>__alpha<alpha>__ALL.csv`: per cell type and library, the terms enriched in the reference's or the condition's network, the difference of their scores (`delta_ref_minus_dis`; reference columns start with `ref_`, condition columns with `dis_`) and whether it is significant (`sig_diff`).
- `enrichment_diff/decision_summary__<reference>_vs_diseases_fisher__<mode>.csv`: the number of differential terms per cell type, condition and library.
- `enrichment_diff/plots/<mode>/figures/`: mirror plots and heatmaps of the reference against each condition.

### Pathway bands

With two or more conditions besides the reference:

- `enrichment_bands/<mode>/tables/`: the Reactome terms of each cell type sorted into bands, more enriched in the reference or in the conditions, common to all conditions or specific to one.
- `enrichment_bands/<mode>/figures/<cell type>__delta_heatmap_organized.png`: the bands as a heatmap.

### Spatial mapping

With `--spatial_mode end` or `both`:

- `spatial_network/<mode>/`
  - `module_localisation.csv`: whether each network and phuEGO module is localised with its cell type on the slides (`localised`), and how specific it is to it.
  - `interaction_support.csv`: the spatial support of each communication edge after phuEGO (proximity, ligand-receptor co-expression, receiver response) and its class: strong, supported, proximity_only, unsupported, range_unknown or not_testable.
  - `condition_swap.csv`: each condition's networks scored on every condition's slides.
  - `spatial_networks/<condition>/<cell type>/module_net_edgelist_spatial.csv`: the network edges with their localised modules.
  - `figures/`: summary plots and spot maps.

### phuEGO alone

- `phuego/<sample>/` (`--seeds`) or `phuego/<condition>/<mode>/<seed set>/` (`--analysis phuego`): the phuEGO result, as above, with `increased/` and `decreased/` networks. `optimization_results.txt` gives the KDE cutoff phuEGO chose (`KDE_optimal/`).
- `phuego_input/<sample>/`: `seeds.txt` (the seeds used), `dropped.txt` (the others, with the reason), `layers.txt`, `seed_summary.tsv`, and `skipped.txt` when fewer than 5 seeds were left.

### MultiQC and pipeline information

- `multiqc/multiqc_report.html`: the software versions and the parameters of the run.
- `pipeline_info/`: Nextflow's execution report, timeline and trace, and the parameters used (`params_*.json`).
