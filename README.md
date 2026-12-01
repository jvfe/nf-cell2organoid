# jvfe/nf-cell2organoid

[![GitHub Actions CI Status](https://github.com/jvfe/nf-cell2organoid/actions/workflows/nf-test.yml/badge.svg)](https://github.com/jvfe/nf-cell2organoid/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/jvfe/nf-cell2organoid/actions/workflows/linting.yml/badge.svg)](https://github.com/jvfe/nf-cell2organoid/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.1.0-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.1.0)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/jvfe/nf-cell2organoid)

## Introduction

<p align="center">
  <img src="docs/images/nf_cell2organoid_metro.svg" alt="jvfe/nf-cell2organoid metro map" width="100%">
</p>

**jvfe/nf-cell2organoid** is a Nextflow implementation of the
[cell2organoid](bin/PROVENANCE.md) method (Iguaracy Sousa, EMBL-EBI) on human single-cell RNA-seq data
of any tissue, split into conditions. For every condition and cell type it scores ligand-receptor communication,
ranks the receptors each cell type receives through, scores transcription-factor activity, finds
markers, and assembles seed sets. phuEGO then propagates each seed set over the protein network;
the resulting networks filter the communication edges, are tested for pathway enrichment in the
reference condition, and each other condition's networks are compared with the reference's for the
pathways they gain and lose. The analysis scripts are the authors' own files in `bin/` (the
version of 2026-11-20; scripts named after the heart were renamed); script 06 received a
command line whose defaults are the original settings, scripts 00 and 02 one or a few options, and
every change is listed in [bin/PROVENANCE.md](bin/PROVENANCE.md). The pipeline adds the plumbing:
one process per script, per-process conda environments and containers, parameters with the
published defaults, a samplesheet, a test profile and resume. The authors' downstream analyses of
the networks (communication figures, Sankeys, module coupling and dynamics, target scoring) are
kept apart from this pipeline. The pipeline can also run phuEGO alone, on the user's own seed lists
or after the seed steps (see [phuEGO alone](#phuego-alone)).

1. Optional: drop excluded receptors from the ligand-receptor table (`filter_lr_db.py`)
2. Communication scoring with competition, receptor saturation and a permutation null (script 00), once per condition and abundance mode
3. Receptor ranking per receiving cell type (script 01)
4. Transcription-factor activity with decoupler ULM and CollecTRI on the log-normalised layer, TFs ranked per cell type against all other cells (script 02)
5. One-versus-rest markers (script 03), optionally without depth-artefact gene families (`filter_markers.py`)
6. phuEGO seed sets per cell type with the simple seed rule: top receptors, identity TFs without dissociation-stress TFs, top DEGs, UniProt expansion (step 07b)
7. phuEGO network propagation of every seed set (script 05)
8. Communication edges kept when ligand and receptor sit in the sender's and receiver's networks, with a ligand ranking towards every receiver cell type (script 06)
9. Pathway enrichment of the reference networks against Reactome, GO BP and BioPlanet (script 09)
10. Pathway enrichment of each condition's networks against the reference's, per cell type, with a Fisher test on the genes found in only one of the two networks, and its plots (steps 11 and 11b)
11. With two or more conditions besides the reference: the Reactome terms of step 11 in common and condition-specific bands, per cell type (step 12)
12. Optional, with `--spatial_input` and `--spatial_mode`: Visium evidence as spatial weights inside the communication scoring (`in_loop`), as a mapping of the final networks and interactions onto the slides (`end`), or both (`both`); see [docs/usage.md](docs/usage.md)
13. Software versions and the parameter summary in a MultiQC report

phuEGO alone (`--seeds`, or `--input --analysis phuego`): each seed list, the user's own or from
step 07b, cut to the seeds the support folder has similarities for, then phuEGO 2.0.0 with a fixed
preset, and the MultiQC report; no step after phuEGO runs.

The map above is drawn with [nf-metro](https://github.com/seqeralabs/nf-metro) from
`docs/images/nf_cell2organoid_metro.mmd`; its stations are mapped to the process names, so
`nf-metro serve docs/images/nf_cell2organoid_metro.mmd` together with `-with-weblog` shows a live run
on it. Regenerate it with nf-metro 2.1.0 (later versions fail to route this map):
`uvx nf-metro@2.1.0 render docs/images/nf_cell2organoid_metro.mmd -o docs/images/nf_cell2organoid_metro.svg -o docs/images/nf_cell2organoid_metro.png -o docs/images/nf_cell2organoid_metro.html`.

### Roadmap

The `test` profile runs the whole pipeline, phuEGO and the comparison against the reference
included, on a 4.6 MB phuEGO support folder cut around its seeds (`bin/make_test_phuego_support.py`);
its networks are small and statistically meaningless, so the stages after phuEGO are also tested on
trimmed real phuEGO networks of the Kuppe et al. (2022) data in `assets/test_data/phuego/` and on
the full data. Spatial evidence from Visium slides (`--spatial_mode`)
is under development on this branch and benchmarked in
[docs/benchmark_routes/](docs/benchmark_routes/spatial_routes_report.qmd); the paired data and the design options are in
[docs/spatial_data.md](docs/spatial_data.md) and [docs/spatial_strategies.md](docs/spatial_strategies.md).

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data.

Prepare a samplesheet with one row per condition:

```csv title="samplesheet.csv"
condition,h5ad
HV,/data/HV.h5ad
SjD,/data/SjD.h5ad
```

Each h5ad needs log1p(CP10k) in `layers['lognorm']`, gene symbols as `var_names` and the
cell-type label in `obs['cell_type']`, and should carry its raw counts in `layers['counts']`
(used to rebuild `lognorm`; without them, check that the object was not integrated or corrected,
see [usage](docs/usage.md)). Column and layer names are parameters. Two references are given once, so that no task touches the network:
the CollecTRI regulons as CSV and the phuEGO support folder (see [docs/usage.md](docs/usage.md)).
The Reactome, GO BP and BioPlanet gene-set libraries are shipped in `assets/gene_sets/`.

Now, you can run the pipeline using:

```bash
nextflow run /path/to/nf-cell2organoid \
   -profile <docker/singularity/.../institute> \
   -params-file params.yaml
```

with `params.yaml` naming at least `input`, `outdir`, `reference_condition`, `collectri` and
`phuego_support` for the full analysis (phuEGO alone needs less, see below). Every
scientific parameter defaults to the value of the published run (human heart); the parameter groups
follow the scripts (`--help_full`). Nextflow 26.04 or later. `-profile test` needs nothing
else: the test data are in `assets/test_data/`.

The pipeline takes human data of any tissue; the scope and what the defaults were calibrated on
are in [docs/usage.md](docs/usage.md#scope-human-data-any-tissue).

At EMBL-EBI, `-profile codon` sets up the codon cluster (SLURM and Singularity); see
[docs/usage.md](docs/usage.md).

### phuEGO alone

To build phuEGO networks without the rest of the analysis, give your own seed lists with
`--seeds` (with the `sc` or `phospho` preset), or your h5ads with `--input --analysis phuego` (the
pipeline's seed protocol, then phuEGO). These runs use phuEGO 2.0.0; see
[docs/usage.md](docs/usage.md#running-phuego-alone).

### Run it with an agent

New to Nextflow? [nf-cell2organoid-agent](https://github.com/jvfe/nf-cell2organoid-agent) checks
and prepares your data, writes the samplesheet and settings, launches and reads the results with
you, without changing the method. Its README has a five-minute quickstart.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

## Credits

jvfe/nf-cell2organoid was written by João Vitor Cavalcante (NPAD and the Bioinformatics
Multidisciplinary Environment, UFRN). The method and the analysis scripts are by Iguaracy
Sousa (EMBL-EBI); see [bin/PROVENANCE.md](bin/PROVENANCE.md) for what was copied and every
edit made. The scripts were shared without a licence file and their redistribution terms are
being confirmed with the author, which is why this repository is private for now.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use jvfe/nf-cell2organoid for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
