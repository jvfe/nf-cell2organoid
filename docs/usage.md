# jvfe/nf-cell2organoid: Usage

## Introduction

nf-cell2organoid runs the cell2organoid method on one AnnData file per condition:
ligand-receptor communication scoring with competition, receptor saturation and a permutation
null (00), receptor ranking per receiving cell type (01), transcription-factor activity (02),
one-versus-rest markers (03, optional blacklist 03b) and the assembly of phuEGO seed sets per
cell type with the simple seed rule (07b), then the phuEGO propagation of every seed set (05), the
purpose of the method, the filtering of the communication edges by the networks
(06), pathway enrichment of the reference networks (09), and the pathway enrichment of every
other condition's networks against the reference's (11, with plots 11b and, with two or more
conditions besides the reference, the pathway bands 12). Scripts 00 to 06 treat conditions
independently; 09 runs on `--reference_condition` alone, and 11, 11b and 12 compare the other
conditions with it. The step numbers follow the authors' version of 2026-11-20 (see
`bin/PROVENANCE.md`); their downstream analyses of the networks are not part of the pipeline.

### Scope: human data, any tissue

- **Any tissue.** No step assumes a tissue: the conditions, the reference condition and the cell
  types all come from your samplesheet and h5ad files, and script 06 ranks ligands towards every
  receiver cell type (`--ccc_targets` limits it). The method was developed on human heart
  snRNA-seq, and the test data are heart subsets, but nothing in the code depends on that; the
  test suite also runs the pipeline on the test data relabelled as another tissue.
- **Human only.** The ligand-receptor table, CollecTRI, the UniProt-to-gene map, the gene-set
  libraries and phuEGO's protein network (`support_data_045`) are all human. Mouse or other
  data would need orthologue mapping and another network, which the pipeline does not do; give
  it human gene symbols.
- **Defaults.** The scientific defaults are the published run's, calibrated on human heart
  snRNA-seq (about 35,000 to 41,000 nuclei per condition). They are the method and apply to
  any tissue, but the detection floor of script 00 (`--pct_pos_floor`, 0.10) assumes a
  reasonably deep dataset: with few genes per cell, check how often known ligands and
  receptors are detected before running (see the parameter's help).

## Samplesheet input

```bash
--input '[path to samplesheet file]'
```

A comma-separated file with a header and one row per condition:

```csv title="samplesheet.csv"
condition,h5ad
HV,/data/HV.h5ad
sicca,/data/sicca.h5ad
SjD,/data/SjD.h5ad
```

| Column      | Description                                                                                                                    |
| ----------- | ------------------------------------------------------------------------------------------------------------------------------ |
| `condition` | Name of the condition or context. It becomes `meta.id` and appears in output paths, so only letters, digits, `_`, `.` and `-`. |
| `h5ad`      | Path to the AnnData file of that condition.                                                                                    |

### What the h5ad must contain

- `obs[celltype_col]` (default `cell_type`): the cell-type label, used verbatim in output file
  names, so path-safe labels such as `CD4_T_cell` are best.
- `layers[layer]` (default `lognorm`): log1p of counts per 10,000. Every step reads this layer.
- `layers[counts_layer]` (default `counts`): raw counts, strongly recommended. Scripts 00 and 03
  use them only to rebuild `lognorm` when it is missing or not log-scaled, so a file with a
  sound `lognorm` runs without them. But an object without raw counts has often been exported
  after integration, scaling or ambient or batch correction, which the pipeline cannot detect
  from `lognorm` alone: check where it comes from before running it.
- Script 00 reads the layers `counts` and `lognorm` by those names, so renaming the layers only
  affects scripts 02 and 03.
- `var_names` as HGNC gene symbols (the ligand-receptor table, CollecTRI and the Reactome
  library are symbol-based).

The first task of every condition runs `bin/check_lognorm.py`, which fails early when the
column or the layer is missing or the layer is not log-scaled.

### Optional spatial samplesheet (`--spatial_input`)

To weight or filter cell-cell communication using paired Visium (or spatial transcriptomics)
`.h5ad` slides, pass `--spatial_input`:

```csv title="spatial_samplesheet.csv"
condition,slide_id,visium_h5ad
control,control_P1,/data/visium/control_P1.h5ad
control,control_P7,/data/visium/control_P7.h5ad
ischemia,IZ_P3,/data/visium/IZ_P3.h5ad
ischemia,IZ_P10,/data/visium/IZ_P10.h5ad
```

Each slide needs spot coordinates (`obsm['spatial']`, or `obs['array_row']` and
`obs['array_col']`), optionally `obs['in_tissue']`, gene symbols (as `var_names` or in
`var['feature_name']`) and one numeric column per cell type with its abundance (for example the
cell2location q05 values), named as the single-cell labels. When the slide carries other numeric
columns, name the abundance columns with `--spatial_celltype_cols`: without it, columns whose names
match no label are kept only if they look like proportions (all values within 0 to 1), so stray
columns such as `q05_<type>` duplicates of rare types can enter as extra cell types. At the start
of a spatial run, `bin/check_spatial.py` checks every slide against the single-cell file of its
condition and stops the run when a slide has no coordinates, no in-tissue spot, no abundance column
matching a label, or few genes in common with the single-cell data (for example Ensembl IDs); the
other findings are warnings in `spatial_check/`.

Every condition of `--spatial_input` must be a condition of `--input`. With `--spatial_mode in_loop`
or `both`, every condition of `--input` also needs at least one slide, since script 00 scores each
condition with its slides; the run stops at the start otherwise. With `end`, conditions without
slides are scored and only left out of the mapping, with a warning.

By default the pipeline uses no spatial information, even when `--spatial_input` is given.
`--spatial_mode` chooses where the slides enter:

- `--spatial_mode`:
  - `none` (default): the slides are not used.
  - `in_loop`: spatial weights inside script 00, in the paracrine competition denominator, IPF
    receptor saturation, the permutation null and post-saturation reachability. They change the
    receptor ranking, so the seeds and every network after them.
  - `end`: no spatial weights; the final phuEGO networks and script 06 interactions are mapped onto
    the slides (see below).
  - `both`: the `in_loop` weights and the `end` mapping, of the spatially weighted networks. The
    mapping's proximity and co-expression evidence then repeats what the weights already used, so
    only its localisation, receiver response and condition swap are independent of them.
- `--spatial_strategy` (`in_loop` and `both`):
  - `A`: abundance-normalised cell-type co-localisation prior ($0\text{--}1$ spot hops)
  - `B` (default): distance decay at the signalling range of each pair (`spatial_range`, see below: contact $0\text{--}1$ hops, secreted $\exp(-d/\lambda)$ decay, long range and intracellular unconstrained)
  - `D`: gene-level spot-neighbourhood $(L, R)$ co-expression permutation test across slides
  - `BD`: combined range-specific cell-type prior (`B`) and spot-level LR support (`D`)

## Reference tables

Nothing is fetched from the network during a run, so the CollecTRI table has to be provided
(the gene-set libraries ship in `assets/gene_sets/`):

```bash
--collectri collectri_human.csv      # columns source,target,mor,weight
```

Export CollecTRI once on a machine with network access:

```python
import decoupler as dc
net = dc.op.collectri(organism="human")
net.assign(weight=net["mor"]).to_csv("collectri_human.csv", index=False)
```

`--lr_db` and `--uniprot_map` default to the cell2organoid tables shipped in `assets/`.
`--excluded_receptors` takes a text file with one receptor symbol per line to drop from the
ligand-receptor table before scoring.

## phuEGO networks and downstream analyses

Every run propagates its seed sets with phuEGO, so `--phuego_support` is required: the phuEGO
support data folder (`support_data_045`). With the authors' settings (`--phuego_semsim resnikbma`) a run
reads `uniprot_to_gene.tab`, `resnikbma_mean_std.txt`, `networks/resnikbma*.txt`, the 1,000
random networks in `networks/resnikbma_random/`, `intact/` and one `resnikbma_sim/<UniProt>.txt`
per seed; the `gic*` and `consensus*` folders are not read (the `phospho` preset of a phuEGO-only
run reads the `gic*` files and `pfam_domains.txt` instead, see [Running phuEGO alone](#running-phuego-alone)). The folder is linked into each task,
not copied, so keep it on storage the compute nodes see. phuEGO reads the 1,000 random networks
once per seed set, so its tasks are I/O-bound and run on one CPU each.

The full analysis also needs `--reference_condition`, the samplesheet condition used as control
(for example `control` or `healthy`); phuEGO-only runs do not. The enrichment analyses after phuEGO read three Enrichr libraries,
`Reactome_Pathways_2024` (`--reactome_gmt`), `GO_Biological_Process_2025` (`--gobp_gmt`) and
`BioPlanet_2019` (`--bioplanet_gmt`), which the pipeline ships in `assets/gene_sets/`: Enrichr
changes a library's contents without renaming it, so a fixed copy keeps runs comparable (see
`assets/gene_sets/README.md` for the download date, checksums, licences and citations). No task
contacts Enrichr.

Script 06 keeps the communication edges whose ligand and receptor lie in the sender's and
receiver's networks, for every pair of cell types, and ranks ligands towards each receiver cell
type, so it needs no tissue-specific label. `--ccc_targets` limits the ranking to some receivers,
separated by commas (`--ccc_targets Ductal_cell,Endothelial_cell`); the kept edges do not depend
on it. `--ccc_complex_rule`
sets how multi-subunit ligands and receptors (e.g. `TGFBR1_TGFBR2`) are checked against the
networks: `exact` (default, the authors' earlier behaviour: the whole string must be a network
gene, so no multi-subunit pair passes), `all` (every subunit in the network) or `any` (at least
one); with `all` and `any`, cell types are also matched to their networks exactly, which avoids
the substring match that can give a cell type another's network (`mast_cell` contains `t_cell`).

Step 11 compares every other condition with `--reference_condition`, per cell type and library
(Reactome, GO BP, BioPlanet), on the networks of the `--ccc_kde_target` folder. Each network is
enriched against the gene universe of script 09 (FDR `--enrich_alpha`), and a term counts as
differential when a two-sided Fisher test on the genes found in only one of the two networks gives
BH q below `--enrich_diff_q`, a differential odds ratio of at least `--enrich_diff_min_or` (or at
most its inverse) with at least `--enrich_diff_min_hits` such genes, in the same direction as the
difference of the enrichment scores. Network genes are connected by construction, so the p-value
ranks terms rather than giving an exact error rate. Step 11b draws the mirror, split and heatmap
plots of these tables (`--enrich_top_terms` terms). Step 12 organises the Reactome terms of each
cell type into four bands, common and condition-specific, more enriched in the reference or in the
conditions; the condition-specific bands compare each condition with the mean of the others, so
step 12 runs only with at least two conditions besides the reference.

## Running phuEGO alone

The pipeline can also build phuEGO networks without the rest of the analysis. These runs use
phuEGO 2.0.0 (vendored in `modules/local/phuego/` until it is on PyPI); the full analysis keeps
`phuego2` 2.0.1, the version of the published method. Both routes need `--phuego_support`, and
neither runs steps 06, 09, 11, 11b or 12, so they need no `--reference_condition`.

**Your own seed lists (`--seeds`)**, e.g. from phosphoproteomics, bulk differential expression or
your own single-cell analysis. `--seeds` replaces `--input` (giving both is an error): a
comma-separated samplesheet with the columns

- `sample`: a name used in output paths (letters, digits, `_`, `.`, `-`);
- `seeds`: a tab-separated file without a header, the UniProt accession and the score of each
  protein. Positive scores seed the `increased` networks, negative ones the `decreased`; scores of
  0 are dropped. An accession may appear once per direction: with both a positive and a negative
  score (a phosphoprotein with sites going up and down) it seeds both networks, as in phuEGO. If it
  is repeated in one direction, the score of largest magnitude is kept and the other lines are
  listed in `dropped.txt`;
- `layers` (optional): phuEGO's layer file, up to two lines of a layer name and its accessions,
  tab-separated. It replaces the preset's layer division.

```csv title="seeds.csv"
sample,seeds,layers
egf_15min,egf_15min.txt,
my_bulk_de,bulk_de_seeds.txt,bulk_de_layers.txt
```

`--phuego_preset` sets every phuEGO option at once, so runs stay comparable:

| Preset | For | phuEGO options |
|---|---|---|
| `sc` (default) | seeds from single-cell or other expression data | the full analysis's: `--phuego_semsim` (resnikbma), `-ld sc` (receptors, TFs, the rest), `--phuego_damping_seed`, `--phuego_kde_cutoff`, `--phuego_fisher_geneset` |
| `phospho` | phosphoproteomics | phuEGO's defaults: gic similarity, `-ld phos` (tyrosine kinases, ser/thr kinases, the rest), `-k optimal`, `-fg K` |

The `phospho` preset reads the `gic*` files of `support_data_045` instead of the `resnikbma*` ones.
Seeds without a similarity file in the support data are dropped and listed with the reason in
`phuego_input/<sample>/dropped.txt`; a list with fewer than 5 remaining seeds is not run
(`skipped.txt`), as in the full analysis.

```bash
nextflow run jvfe/nf-cell2organoid -r v1.6.0 -profile <docker/singularity/institute> \
    --seeds seeds.csv --phuego_preset phospho --phuego_support /path/to/support_data_045 \
    --outdir results
```

**From h5ads (`--input` with `--analysis phuego`)**: the pipeline's own seed protocol (steps 00 to
04 and 07b: communication scoring, receptor and TF activity, markers and seed sets) on the
samplesheet of [Samplesheet input](#samplesheet-input), then phuEGO 2.0.0 on each seed set with the
`sc` preset and the receptor and TF layers of the seed set, and nothing after. It needs
`--collectri` but no `--reference_condition`, and no spatial mode.

## TF activity and seed sets

Script 02 scores TF activity with decoupler ULM on CollecTRI on the log-normalised layer
(`--layer`) and averages it per cell type. `--tf_rank_by` sets how the top TFs of each cell type
are ranked: `group_t` (default; Welch t of per-cell activity, cell type against all other cells,
which gives marker TFs such as SPI1 in myeloid cells), `specific`, `zscore`, or `mean` (mean
activity, which ranks hub TFs with large regulons first in every cell type). TFs whose own gene is
detected in fewer than `--tf_min_expr_frac` of the cell type's cells are dropped, and
`--tf_exclude_tfs` removes named TFs.

The seed set of each cell type (step 07b) is the top `--seed_n_rec` receptors of the receptor
activity table, the top `--seed_n_tf` TFs of the TF table without the dissociation-stress TFs
(JUN, JUNB, FOS, FOSB, EGR1, ATF3, NR4A1-3; kept with `--seed_keep_stress_tfs`) and the top
`--seed_n_deg` markers after removing every receptor, ligand-receptor database receptor and TF,
each mapped to its UniProt accessions. Every layer is counted over the proteins phuEGO can
propagate from, so the networks start from exactly that many seeds; cell types with few markers
can still come out short of `--seed_n_deg`, as the seed summary in `seeds/<condition>/<mode>/`
reports.

## Signalling ranges in the spatial modes

With `--spatial_input`, the ligand-receptor table gets a `spatial_range` column
(`bin/annotate_lr_range.py`, published as `lr_db/*.range.csv`) that every spatial step reads; the
curated `annotation_primary_category` is not changed. Ranges: contact (`cell_cell_contact`,
`ecm_receptor`, `other_nonclassical_protein_receptor`, `neurotransmitter_receptor`), secreted (`secreted_protein_signaling`,
`metabolite_lipid_receptor`), long range (`hormone_receptor`),
intracellular (`intracellular_signaling`). Pairs without a curated category take the category of
their ligand from its other pairs, collagen and laminin ligands are treated as ECM, and the rest
keep an unknown range: in `in_loop` they get no proximity weight (only the co-expression weight of
Strategy D), in `end` they are classed `range_unknown`.

## Spatial evidence after phuEGO (`--spatial_mode end` or `both`)

With `--spatial_mode end` the communication scoring runs without spatial weights (with `both`, with
the `in_loop` weights), and after phuEGO and script 06 the final networks and interactions are mapped onto the
Visium slides of each condition (`bin/map_networks_to_space.py`, one task per abundance mode across
all conditions):

- module localisation: per slide, each detected gene (smoothed over its spot and 0-1 hop
  neighbours) is correlated with each cell type's abundance (smoothed the same way); a network or
  phuEGO module is localised when the mean correlation of its genes with its own cell type beats
  `--spatial_network_n_null` random gene sets matched in size and expression bin, combined across
  slides (Stouffer) with BH correction, and positive on at least half of the slides. It is computed
  on all genes and on seed genes (propagated genes alone are not tested: they are mostly signalling
  intermediates whose transcripts need not follow the cell type);
- specificity: the same z-score against every cell type; own minus the highest other;
- interaction support per script 06 edge: proximity (co-occurrence of sender and receiver
  abundances under the kernel of the ligand category, ranked against all cell-type pairs of the
  slide, since proportions sum to one per spot), ligand-receptor co-expression (the Strategy D
  test) and receiver response (the receiver's module holding the receptor, minus all ligand and
  receptor genes, against the neighbourhood ligand level, weighted by receiver abundance), giving
  the classes strong, supported, proximity_only, unsupported, range_unknown and not_testable;
- condition swap: each condition's networks scored on every condition's slides.

## Running the pipeline

```bash
nextflow run jvfe/nf-cell2organoid \
   -profile <docker/singularity/conda> \
   --input samplesheet.csv \
   --reference_condition control \
   --collectri collectri_human.csv \
   --phuego_support support_data_045 \
   --outdir <OUTDIR>
```

The defaults of every scientific parameter are the values of the published run of
cell2organoid (`nextflow run jvfe/nf-cell2organoid --help_full` lists them). Prefer a params file
over command-line flags: it keeps a run reproducible, and since Nextflow 26.04 every
command-line value arrives as a string (the pipeline casts them against the schema, but a
YAML file carries real booleans and numbers):

```yaml title="params.yaml"
input: "samplesheet.csv"
outdir: "results"
reference_condition: "control"
collectri: "collectri_human.csv"
phuego_support: "support_data_045"
pct_pos_floor: 0.05
filter_markers: true
excluded_receptors: "excluded_receptors.txt"
```

```bash
nextflow run jvfe/nf-cell2organoid -profile singularity -params-file params.yaml
```

On the full Kuppe et al. (2022) data (35,000 to 41,000 nuclei per condition) script 00 took one to
two minutes per condition at 500 permutations and phuEGO a few minutes per seed set; a whole run
with both stages took a little over an hour on the NPAD cluster. `--abundance_modes global`
halves the work when only one abundance mode is needed, and `--n_perm` can be lowered for
calibration runs, but note that with `--n_perm 0` no high-confidence table is written and
scripts 01 and 07b cannot run.

### Test data

`-profile test` runs on two 400-cell subsets of the human myocardial infarction snRNA-seq atlas
of Kuppe et al. 2022 (CELLxGENE, CC BY 4.0), shipped in `assets/test_data/` together with the
CollecTRI and Reactome tables and the intermediate outputs the module tests use. They were cut
with `bin/make_test_data.py`. The profile runs the whole pipeline: phuEGO uses
`assets/test_data/phuego_support/`, a folder cut from `support_data_045` around the test seeds
(`bin/make_test_phuego_support.py --neighbours 10`: 775 proteins and their network, the seeds'
similarity files, and 10 degree-preserving rewirings of the network linked as phuEGO's 1,000
random networks), with smaller seed sets (`--seed_n_rec 5 --seed_n_tf 2 --seed_n_deg 10`) and the
GO BP and BioPlanet sets that touch those proteins. The networks it produces only exercise the
code; they carry no biological meaning. The pipeline is a local repository for now, so the data
travel with it; they will move to a test-datasets repository if the pipeline is published.

### Updating the pipeline

The pipeline is run from its local checkout (`nextflow run /path/to/nf-cell2organoid`); update it
with `git pull` in that folder.

### Reproducibility

Pin the pipeline version with `-r` and keep the params file with the results:

```bash
nextflow run /path/to/nf-cell2organoid -r v1.6.0 -profile singularity -params-file params.yaml
```

Nextflow 26.04 or later is required (`nf-schema` 2.8 casts the command-line strings of the
new parser).

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://hpc.github.io/charliecloud/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.
- `codon`
  - The EMBL-EBI codon cluster (SLURM, Singularity), adapted from nf-core/configs'
    `ebi_codon_slurm` so that tasks killed for memory or time are retried with more
    (`conf/codon.config`). It needs nothing else: `-profile codon`. Load the modules, keep the
    container cache under `/hps/software` and submit the head job with `sbatch`; never run
    Nextflow on a login node:
    ```bash
    module load nextflow singularityce
    export NXF_SINGULARITY_CACHEDIR=/hps/software/users/<group>/<user>/nextflow_software_cache/singularity
    sbatch -c 2 --mem 8G -t 48:00:00 --wrap 'nextflow run jvfe/nf-cell2organoid -profile codon -params-file params.yaml'
    ```
- `npad`
  - The SLURM profile of the NPAD cluster (UFRN) this pipeline was first run on: `amd-512`
    partition, Singularity, resource limits of the partition. Run the head job itself under
    `sbatch`, the login node allows one CPU.
- `slurm`
  - Any other SLURM cluster: every task is submitted to SLURM, and the partition, account and
    resource ceiling come from a config passed with `-c`, e.g.
    `process { queue = 'long'; clusterOptions = '--account=mylab'; resourceLimits = [ cpus: 32, memory: 256.GB, time: 48.h ] }`.
    Combine with a container profile: `-profile slurm,singularity -c cluster.config`.

### Cloud batch services

The pipeline runs on AWS Batch, Google Batch or Azure Batch with Nextflow's own executors: give
the executor, queue and region in a config passed with `-c`, a remote work directory
(`-work-dir s3://bucket/work`), and put the inputs, reference tables and the phuEGO support folder
on object storage. Use `-profile docker,wave`: the phuEGO module ships its package as module
binaries, which reach cloud tasks only through Wave. Each phuEGO task links the support folder and
reads about 5 GB of its 30 GB, so enable Fusion (`fusion.enabled = true`) to avoid every task
downloading the whole folder.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Script 00 carries the labels `process_high` and `process_long` (12 CPUs, 72 GB, 20 h by
default, scaled on retry); the other steps are `process_medium` or lower. To change what a
label means on your system, override it in a config file passed with `-c`:

```groovy
process {
    withName: 'CELL2ORGANOID_CCC' {
        cpus   = 32
        memory = 64.GB
        time   = 48.h
    }
}
```

See the [nf-core configuration docs](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) for the general mechanism.

### Custom Containers

Each module declares its conda environment in `environment.yml` and the matching Seqera
container, so no tool is expected on the host. See the
[nf-core containers docs](https://nf-co.re/docs/usage/configuration#updating-tool-versions) to swap an image.

### Custom Tool Arguments

Every flag the modules pass to the scripts comes from `conf/modules.config` through
`ext.args`, built from the pipeline parameters. Flags that are not exposed as parameters can be
appended with a custom config, for example:

```groovy
process {
    withName: 'CELL2ORGANOID_CCC' {
        ext.args = { "--disable-evidence-weighting" }
    }
}
```

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to have all of the above configuration options available for everyone to use then it can be beneficial to add a config to [nf-core/configs](https://github.com/nf-core/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
