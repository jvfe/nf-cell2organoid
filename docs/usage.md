# jvfe/nf-cell2organoid: Usage

## Introduction

The pipeline takes one AnnData file per condition. For each condition and cell type it scores
ligand-receptor communication, ranks receptors, scores TF activity, finds markers and builds a
phuEGO seed set. phuEGO propagates each seed set into a network. The networks then filter the
communication edges, and the Reactome pathways enriched in each cell type's networks are compared
between each condition and the reference condition.

**Scope.** Human data of any tissue. The ligand-receptor table, CollecTRI and the gene-set
gene sets are human, so give human gene symbols. The exception is
[phuEGO alone on your own seed lists](#from-your-own-seed-lists), which also works for mouse. The scientific defaults were calibrated on human
heart snRNA-seq (about 35,000 to 41,000 nuclei per condition). For shallow data (few genes per
cell), check how often known ligands and receptors are detected: `--pct_pos_floor` (default
0.10) drops genes detected in fewer cells than that.

## Samplesheet input

```bash
--input samplesheet.csv
```

```csv title="samplesheet.csv"
condition,h5ad
control,/data/control.h5ad
disease_a,/data/disease_a.h5ad
disease_b,/data/disease_b.h5ad
```

| Column      | Description                                                                          |
| ----------- | ------------------------------------------------------------------------------------ |
| `condition` | Condition name, used in output paths: letters, digits, `_`, `.` and `-` only.         |
| `h5ad`      | Path to the AnnData file of that condition.                                          |

### What the h5ad must contain

- `obs['cell_type']` (`--celltype_col`): the cell-type label. It is used in file names, so prefer
  path-safe labels such as `CD4_T_cell`.
- `layers['lognorm']`: log1p of counts per 10,000.
- `layers['counts']`: raw counts, strongly recommended. They are used to rebuild `lognorm` when it
  is missing. An object without raw counts was often exported after integration, scaling or batch
  correction, which the pipeline cannot detect: check where it comes from.
- `var_names`: HGNC gene symbols.

Keep the layer names `lognorm` and `counts`: the communication scoring reads them by these names.
The run stops at the start when the cell-type column or `lognorm` is missing, or `lognorm` is not
log-scaled.

### Optional Visium slides (`--spatial_input`)

```csv title="spatial_samplesheet.csv"
condition,slide_id,visium_h5ad
control,control_P1,/data/visium/control_P1.h5ad
disease_a,disease_P3,/data/visium/disease_P3.h5ad
```

Each slide needs spot coordinates (`obsm['spatial']`, or `obs['array_row']` and
`obs['array_col']`), gene symbols (as `var_names` or in `var['feature_name']`), and one numeric
column per cell type with its abundance (for example cell2location q05 values), named like the
single-cell labels. If the slide has other numeric columns, name the abundance columns with
`--spatial_celltype_cols`. The run checks every slide at the start and stops when a slide has no
coordinates, no matching cell type or few genes in common with the single-cell data; other
problems are reported in `spatial_check/`.

The slides are only used with `--spatial_mode`:

- `none` (default): no spatial information.
- `in_loop`: spatial weights inside the communication scoring. They change the receptor ranking,
  and so the seeds and networks. Every condition needs at least one slide.
- `end`: the final networks and communication edges are mapped onto the slides: whether each
  network is localised with its cell type, and which edges have spatial support. Conditions
  without slides are left out of the mapping.
- `both`: `in_loop` and `end` together.

`--spatial_strategy` sets the weights of `in_loop` and `both`: `B` (default, distance decay at the
signalling range of each ligand-receptor pair), `A` (cell-type co-localisation), `D` (spot-level
ligand-receptor co-expression) or `BD` (`B` and `D` combined).

## Reference tables

Nothing is downloaded during a run, so give these once:

- `--phuego_support`: the phuEGO support folder, `support_data_045` (about 30 GB), from
  [Zenodo](https://doi.org/10.5281/zenodo.24835194). Keep it on storage the
  compute nodes can read; each phuEGO task links it rather than copying it. To build your own,
  for example from newer IntAct and GO releases, use
  the [phuego_support](https://github.com/haoqichen20/phuego_support) pipeline
  (`nextflow run haoqichen20/phuego_support -r v2.0.0`); networks from another
  support folder are not comparable with those from `support_data_045`. The mouse folder on the same
  page, `support_data_03`, works only with `--seeds`.
- `--reference_condition`: the samplesheet condition used as control, for example `control`.
  See [The reference condition](#the-reference-condition).

The ligand-receptor table, the CollecTRI regulons, the UniProt map and the Reactome gene sets and
pathway hierarchy ship with the pipeline. `--excluded_receptors` takes a file of receptor symbols,
one per line, to drop from the ligand-receptor table.

To use another version of CollecTRI, give `--collectri` a CSV with the columns
`source,target,mor,weight`, for example exported with decoupler on a machine with network access:

```python
import decoupler as dc
net = dc.op.collectri(organism="human")
net.assign(weight=net["mor"]).to_csv("collectri_human.csv", index=False)
```

## Main options

`--help_full` lists every parameter.

- **KDE network.** phuEGO writes one network per KDE cutoff (`--phuego_kde_cutoff`, by default
  `optimal`, `0.7` and `0.5`). `--ccc_kde_target` picks the one that filters the interactions
  and is compared between conditions; `--spatial_network_kde` picks the one mapped onto the
  slides. Both default to `KDE_optimal`, the cutoff phuEGO chose for each network. `KDE_0.7` and
  `KDE_0.5` usually give larger networks.
- **Abundance modes.** Communication is scored twice, with expression fractions over all cells
  (`global`) and within each cell type (`within_ct`). `--abundance_modes global` halves the work.
- **Permutations.** `--n_perm` (default 500) sets the permutation test of the communication
  scoring. Lower it only for quick trials: with `0` no high-confidence edges are written and the
  run cannot build seeds.
- **TF ranking.** `--tf_rank_by` ranks each cell type's TFs: `group_t` (default, cell type against
  all other cells, which favours marker TFs), `specific`, `zscore` or `mean`. TFs whose gene is
  detected in fewer than `--tf_min_expr_frac` of the cells are dropped; `--tf_exclude_tfs`
  removes named TFs.
- **Markers.** `--filter_markers` removes gene families that track sequencing depth from the
  markers.
- **Seed sets.** Each seed set holds the top `--seed_n_rec` receptors, the top `--seed_n_tf` TFs
  and the top `--seed_n_deg` markers that are neither receptors nor TFs. Dissociation-stress TFs
  (JUN, JUNB, FOS, FOSB, EGR1, ATF3, NR4A1-3) are left out unless `--seed_keep_stress_tfs` is
  set. A cell type with fewer than 5 usable seeds is skipped.
- **Communication after phuEGO.** Ligands are ranked towards every receiver cell type;
  `--ccc_targets` limits the ranking to some receivers (`--ccc_targets Ductal_cell,Endothelial_cell`).
  `--ccc_complex_rule` decides how multi-subunit ligands and receptors (e.g. `TGFBR1_TGFBR2`)
  are matched against the networks: `all` (default; every subunit must be in the network), `any` (at least one) or `exact` (such pairs never match).
- **Pathways in the networks.** For each cell type and condition, a Reactome pathway is enriched
  when its network proteins exceed those of random protein sets matched on network degree, with
  FDR below `--enrich_fdr` (default 0.05). Only pathways with at least `--enrich_min_hits`
  (default 3) network proteins enter the FDR correction: pathways with fewer cannot reach a small
  p-value, and leaving them out keeps the correction from diluting the others. The same test runs
  on the network proteins supported by each seed layer (receptors, TFs, DEGs), those beating at
  least `--enrich_layer_support` of phuEGO's 1,000 random seed sets.
- **Chosen pathways.** Each cell type gets up to `--enrich_rows_per_theme` (default 6) pathways
  in three themes, the same rows in every condition: identity (pathways enriched among the cell
  type's most specific genes, from the fraction of its cells expressing each gene), tissue
  interface (under Extracellular matrix organization or Cell-Cell communication) and signalling
  (under Signal Transduction). They are the rows of the `network_pathway_rows` tables, and of the
  heatmaps when the samplesheet has a single condition.
- **Differences from the reference.** Each condition's network is tested against the reference's,
  per cell type, with the genes found in only one of the two networks: a two-sided Fisher exact
  test asks whether the pathway's share of the condition-only genes differs from its share of the
  reference-only genes. The pathways enriched in either network are tested, and those with at
  least 5 such genes enter the FDR correction. A pathway differs (gets a star in the `star`
  columns, `up` or `down`) when q < 0.05, the odds ratio is at least 1.5 in either direction, and
  the direction agrees with the scores. Each comparison gets its own heatmap with the 10 pathways
  of lowest q; the note under it gives how many differ in all, and `<cell type>_diff_tests.tsv`
  lists every one. Genes of one network are not independent, so read q as a ranking rather than
  an exact error rate. Small networks leave few genes to test, so no difference found does not
  mean no change.
- **Score changes.** The tables also mark a pathway up or down (`mark` columns) when its score
  differs from the reference's by a fold of at least `--enrich_min_fold` (default 1.5). This is a
  rule on the scores, not a test, and the heatmaps do not show it.
- **Two healthy groups.** `--enrich_floor_conditions` takes two conditions, for example two groups
  of healthy donors. They are tested against each other too; a pathway that differs between them
  gets no star, and a score change must be larger than the difference between them to be marked.

## The reference condition

The full analysis compares every condition with one reference, set with `--reference_condition`.
It must be one of the `condition` values of the samplesheet, written exactly the same way. For
a samplesheet with the conditions `control`, `MASLD` and `MASH`:

```yaml
reference_condition: control
```

The reference is not picked by name or order: the run stops at the start if it is missing or not
in the samplesheet.

The tables and heatmaps of the pathway comparison show the reference first, then the other
conditions in the samplesheet's order. `--condition_order` sets another order; it must list every
condition of the samplesheet once:

```yaml
reference_condition: control
condition_order: control,MASLD,MASH
```

## Running phuEGO alone

If you only want phuEGO networks, without the communication and pathway analyses, there are two
ways to run the pipeline:

- **From your own seed lists**, such as phosphoproteomics or bulk differential expression
  results: give them with `--seeds` instead of `--input`.
- **From your h5ads**: add `--analysis phuego` to a normal run. The pipeline builds the seed sets
  as usual, runs phuEGO on them and stops there.

Both need `--phuego_support`. `--reference_condition` is not needed.

### From your own seed lists

Write one seed file per sample: tab-separated, no header, a UniProt accession and a score per
line. Positive scores build the `increased` network, negative scores the `decreased` one. A
protein listed with both a positive and a negative score (e.g. phosphosites going up and down)
goes into both; a protein listed twice with the same sign keeps its largest score.

Then list the files in a samplesheet:

```csv title="seeds.csv"
sample,seeds,layers
egf_15min,egf_15min.txt,
my_bulk_de,bulk_de_seeds.txt,bulk_de_layers.txt
```

- `sample`: a name for the results folder (letters, digits, `_`, `.`, `-`).
- `seeds`: the seed file.
- `layers` (optional): phuEGO's layer file, to group the seeds yourself: up to two lines, each a
  layer name followed by its accessions, tab-separated.

Choose the settings for your data with `--phuego_preset`:

| Preset         | Use for                              | phuEGO settings                                                     |
| -------------- | ------------------------------------ | ------------------------------------------------------------------- |
| `sc` (default) | single-cell or other expression data | the full analysis's; seeds grouped as receptors, TFs and the rest    |
| `phospho`      | phosphoproteomics                    | phuEGO's defaults; seeds grouped as tyrosine kinases, ser/thr kinases and the rest |

**Mouse seeds.** Give mouse UniProt accessions and the mouse support folder, `support_data_03`
(about 3 GB to download, 9 GB unpacked), from the same
[Zenodo page](https://doi.org/10.5281/zenodo.24835194). Both presets work. The mouse protein
network is smaller than the human one (9,437 proteins against 15,179), so network sizes are not
comparable between the two.

Seeds that phuEGO has no data for are dropped and listed in `phuego_input/<sample>/dropped.txt`.
A sample with fewer than 5 seeds left is skipped.

```bash
nextflow run jvfe/nf-cell2organoid -r v3.2.0 -profile singularity \
    --seeds seeds.csv --phuego_preset phospho \
    --phuego_support /path/to/support_data_045 --outdir results
```

### From your h5ads

Use the samplesheet and references of a normal run, without `--reference_condition`, and add
`--analysis phuego`. phuEGO runs with the `sc` preset. Spatial modes are not available here.

## Running the pipeline

Put the parameters in a YAML file: it keeps the run reproducible and carries real numbers and
booleans.

```yaml title="params.yaml"
input: samplesheet.csv
outdir: results
reference_condition: control
phuego_support: /path/to/support_data_045
filter_markers: true
```

```bash
nextflow run jvfe/nf-cell2organoid -r v3.2.0 -profile singularity -params-file params.yaml
```

Pin a release with `-r` and keep `params.yaml` with the results. Nextflow 26.04 or later is
required. `-profile test` runs the whole pipeline on small bundled test data; its networks only
exercise the code.

## Profiles

Choose with `-profile`; several can be combined, e.g. `-profile slurm,singularity`.

- `docker`, `singularity`, `apptainer`, `podman`, `charliecloud`, `shifter`: run every task in
  its container (recommended).
- `conda`: only when containers are not available.
- `wave`: build containers with [Wave](https://seqera.io/wave/), with one of the above.
- `test`: the bundled test data; needs no other parameters.
- `codon`: the EMBL-EBI codon cluster (SLURM, Singularity). Submit the Nextflow job itself with
  `sbatch`, never on a login node:

  ```bash
  module load nextflow singularityce
  export NXF_SINGULARITY_CACHEDIR=/hps/software/users/<group>/<user>/nextflow_software_cache/singularity
  sbatch -c 2 --mem 8G -t 48:00:00 --wrap 'nextflow run jvfe/nf-cell2organoid -r v3.2.0 -profile codon -params-file params.yaml'
  ```

- `npad`: the NPAD cluster (UFRN). Submit the Nextflow job with `sbatch`. Tasks run their
  containers with sc2's Apptainer, because its Singularity (3.7.1) can hang at start and take the
  node out of service. The command and the image cache stay the same.
- `slurm`: any other SLURM cluster. Give the partition, account and largest node in a config,
  e.g. `process { queue = 'long'; clusterOptions = '--account=mylab'; resourceLimits = [ cpus: 32, memory: 256.GB, time: 48.h ] }`,
  and run with `-profile slurm,singularity -c cluster.config`.

Institutional profiles from [nf-core/configs](https://github.com/nf-core/configs) also work.

**Cloud (AWS, Google or Azure Batch).** Set the executor, queue and region in a config passed with
`-c`, use a remote work directory (`-work-dir s3://bucket/work`) and put the inputs and the
phuEGO support folder on object storage. Use `-profile docker,wave` (the phuEGO module needs
Wave on the cloud), and enable Fusion (`fusion.enabled = true`) so phuEGO tasks read only the
part of the support folder they need.

## Other Nextflow options

- `-resume`: reuse the results of finished tasks when re-running.
- `-c custom.config`: change resources or tool arguments. For example, more resources for the
  communication scoring:

  ```groovy
  process {
      withName: 'CELL2ORGANOID_CCC' {
          cpus   = 32
          memory = 64.GB
          time   = 48.h
      }
  }
  ```

- `-bg`, or `screen`/`tmux`, keeps Nextflow running after you log out; on a cluster, submit it as
  a job.
- If Nextflow itself uses too much memory, set `export NXF_OPTS='-Xms1g -Xmx4g'`.

Parameters go in `-params-file`, not in `-c` configs.
