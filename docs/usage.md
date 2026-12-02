# jvfe/nf-cell2organoid: Usage

## Introduction

The pipeline takes one AnnData file per condition. For each condition and cell type it scores
ligand-receptor communication, ranks receptors, scores TF activity, finds markers and builds a
phuEGO seed set. phuEGO propagates each seed set into a network. The networks then filter the
communication edges, and their pathway enrichment is compared between each condition and the
reference condition.

**Scope.** Human data of any tissue. The ligand-receptor table, CollecTRI, the gene-set
libraries and phuEGO's protein network are human, so give human gene symbols; other species are
not supported. The scientific defaults are those of the published method, calibrated on human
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

- `--collectri`: the CollecTRI regulons as CSV (`source,target,mor,weight`). Export them on a
  machine with network access:

  ```python
  import decoupler as dc
  net = dc.op.collectri(organism="human")
  net.assign(weight=net["mor"]).to_csv("collectri_human.csv", index=False)
  ```

- `--phuego_support`: the phuEGO support folder (`support_data_045`). Keep it on storage the
  compute nodes can read; each phuEGO task links it rather than copying it.
- `--reference_condition`: the samplesheet condition used as control, for example `control`.

The ligand-receptor table, the UniProt map and the Reactome, GO BP and BioPlanet libraries ship
with the pipeline. `--excluded_receptors` takes a file of receptor symbols, one per line, to drop
from the ligand-receptor table.

## Main options

The defaults reproduce the published method; `--help_full` lists every parameter.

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
  are matched against the networks: `exact` (default, as published; such pairs never match),
  `all` (every subunit) or `any` (at least one).
- **Comparison with the reference.** A pathway counts as differential when a Fisher test on the
  genes found in only one of the two networks passes `--enrich_diff_q`, with an odds ratio of at
  least `--enrich_diff_min_or` and at least `--enrich_diff_min_hits` such genes. The common and
  condition-specific pathway bands need at least two conditions besides the reference.

## Running phuEGO alone

Both routes build phuEGO networks and stop: they need `--phuego_support` but no
`--reference_condition`. They use phuEGO 2.0.0.

**Your own seed lists (`--seeds`)**, for example from phosphoproteomics, bulk differential
expression or your own single-cell analysis. `--seeds` replaces `--input`:

```csv title="seeds.csv"
sample,seeds,layers
egf_15min,egf_15min.txt,
my_bulk_de,bulk_de_seeds.txt,bulk_de_layers.txt
```

- `sample`: a name used in output paths (letters, digits, `_`, `.`, `-`).
- `seeds`: a tab-separated file without a header: UniProt accession and score. Positive scores
  seed the `increased` network, negative ones the `decreased`. A protein with both a positive and
  a negative score (e.g. phosphosites going up and down) seeds both; if it is repeated in the
  same direction, the largest score is kept.
- `layers` (optional): phuEGO's layer file, up to two lines of a layer name and its accessions,
  tab-separated. It replaces the preset's layers.

`--phuego_preset` fixes every phuEGO option:

| Preset         | For                                  | phuEGO settings                                                                  |
| -------------- | ------------------------------------ | -------------------------------------------------------------------------------- |
| `sc` (default) | single-cell or other expression data | those of the full analysis; layers: receptors, TFs, the rest                      |
| `phospho`      | phosphoproteomics                    | phuEGO's defaults: gic similarity; layers: tyrosine kinases, ser/thr kinases, the rest |

Seeds without similarity data in the support folder are dropped and listed in
`phuego_input/<sample>/dropped.txt`; a list with fewer than 5 seeds left is skipped.

```bash
nextflow run nf-cell2organoid -profile singularity \
    --seeds seeds.csv --phuego_preset phospho --phuego_support /path/to/support_data_045 \
    --outdir results
```

**From h5ads (`--input` with `--analysis phuego`)**: the pipeline's seed steps on your
samplesheet, then phuEGO on each seed set with the `sc` preset. It needs `--collectri`, and no
spatial mode.

## Running the pipeline

Put the parameters in a YAML file: it keeps the run reproducible and carries real numbers and
booleans.

```yaml title="params.yaml"
input: samplesheet.csv
outdir: results
reference_condition: control
collectri: collectri_human.csv
phuego_support: /path/to/support_data_045
filter_markers: true
```

```bash
git -C nf-cell2organoid checkout v1.6.0
nextflow run nf-cell2organoid -profile singularity -params-file params.yaml
```

Check out a release tag and keep `params.yaml` with the results. Nextflow 26.04 or later is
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
  sbatch -c 2 --mem 8G -t 48:00:00 --wrap 'nextflow run nf-cell2organoid -profile codon -params-file params.yaml'
  ```

- `npad`: the NPAD cluster (UFRN). Submit the Nextflow job with `sbatch`.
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
