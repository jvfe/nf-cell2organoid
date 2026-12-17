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
- [Pathways in the networks](#pathways-in-the-networks)
- [Spatial mapping](#spatial-mapping), with `--spatial_mode end` or `both`
- [phuEGO alone](#phuego-alone), with `--seeds` or `--analysis phuego`
- [MultiQC and pipeline information](#multiqc-and-pipeline-information)

### Communication scoring

- `ccc/<mode>/<condition>_CCC/`
  - `original_scores.csv`: every ligand-receptor pair between every sender and receiver, with its score.
  - `CCI_significant_permNorm_q_<q>.csv`: the edges significant in the permutation test.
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
  - `<cell_type>_seed_nodes__<condition>__<mode>.csv`: the seed set of each cell type (`Protein`, `SYMBOL`, weight, and whether it came from the receptors, TFs or markers).
  - `seed_summary__<condition>__<mode>.tsv`: how many receptors, TFs and markers became seeds per cell type.

### phuEGO networks

- `phuego/<condition>/<mode>/<seed set>/`: one phuEGO result per cell type.
  - `increased/KDE_<cutoff>/networks/module_net_edgelist.csv` and `module_net_nodes_attribute.csv`: the network.
  - `increased/KDE_<cutoff>/modules/module_<n>/`: the nodes and enrichment of each module.
  - `rwr_scores.txt`, `pvalues.txt`: propagation scores and p-values.
- `phuego_input/<condition>/<mode>/<seed set>/`: the seeds given to phuEGO and those dropped for lacking similarity data. `skipped.txt` means fewer than 5 seeds were left and phuEGO did not run for that cell type.

### Communication after phuEGO

- `ccc_after_phuego/<mode>/<condition>/`
  - `<mode>_<cci>_CCI_after_phuego_net.csv`: the high-confidence edges whose ligand is in the sender's network and receptor in the receiver's.
  - `allLR/` and `secretedLigand/`: all edges, and those with a secreted ligand: `<mode>_<cci>__edges.csv` and, per receiver cell type, its ligand ranking with tables and plots.

### Pathways in the networks

- `network_enrichment/<mode>/<cell type>/`
  - `<cell type>_network_pathways_all.tsv.gz`: every Reactome pathway tested, per condition and part (the whole network, and its proteins supported by each seed layer: `CCC`, `TF`, `DEG`): network proteins in the pathway (`hits`), the number expected for degree-matched random sets, odds ratio, p-value, FDR and score (log2 odds ratio × −log10 FDR, 0 when depleted).
  - `<cell type>_network_pathway_rows.tsv`: the pathways chosen for the cell type, by theme (identity, tissue interface, signalling), with their score, hits, FDR and odds ratio in each condition and part (`score|<part>|<condition>`), the test against the reference (`star|<condition>`: `up`, `down` or empty; `star_q`, `star_diff_or`), and the score change by `--enrich_min_fold` (`mark|<condition>`: `up`, `down` or empty). `in_main_panel` flags the first rows of each theme, for a shorter figure. With `--enrich_floor_conditions`, `normal_floor` holds the score difference between the two conditions named, and `star_normal|<condition>` says whether the pathway also differs between them.
  - `<cell type>_diff_tests.tsv`: the test of every pathway enriched in either network, per condition against the reference: the genes of only one network inside and outside the pathway (`a_ref_only_hits`, `b_ref_only_rest`, `c_cond_only_hits`, `d_cond_only_rest`), odds ratio (`diff_or`, above 1 when the reference has more), p, q (empty for pathways with fewer than 5 such genes), direction, `star` `fold_mark`, and `in_figure` (drawn in the comparison's heatmap). With `--enrich_floor_conditions`, `<cell type>_normal_pair_diff_tests.tsv` holds the test between the two conditions named.
  - `<cell type>_identity_markers.tsv`: the cell type's most specific genes, from which the identity pathways come.
  - `<cell type>_<condition>_vs_<reference>_network_pathways_heatmap.{png,pdf}`, one per condition compared with the reference: the 10 pathways that differ most in the test (lowest q), with their scores in the two networks, the direction (▲ more, ▼ fewer of the pathway's genes among those found only in the condition's network), q, and the genes found in only one network. The note under it gives how many pathways differ in all. When none differs, the figure says so and gives how many were tested.
  - `<cell type>_<condition>_vs_<reference>_network_pathways_layers_heatmap.{png,pdf}`: the network proteins in the same pathways, for the whole network and each seed layer (not written when no pathway differs).
  - With a single condition, there is nothing to compare, and the heatmaps show the chosen pathways instead: `<cell type>_network_pathways_heatmap.{png,pdf}` (scores) and `<cell type>_network_pathways_layers_heatmap.{png,pdf}` (network proteins in the whole network and each seed layer).
- `network_enrichment/<mode>/all_cell_types_network_pathway_rows.tsv`: the chosen pathways of every cell type in one table.
- `network_enrichment/<mode>/diff_test_summary.tsv`: per cell type and condition, how many pathways were tested, starred and marked, and how many of the starred ones are drawn (`stars_in_figure`).
- `network_enrichment/detection/detection_<condition>.tsv.gz`: the fraction of each cell type's cells expressing each gene.

The conditions appear in the order of `--condition_order`, by default the reference first and then
the samplesheet's order.

A cell type whose network is empty at `--ccc_kde_target` in every condition gets no folder. When no
pathway passes in any theme, the folder has no table of chosen pathways (and, with a single
condition, no heatmaps).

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
