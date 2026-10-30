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
[cell2organoid](bin/PROVENANCE.md) method (Iguaracy Sousa, EMBL-EBI): it runs the method's
scripts 00 to 09 and 11 to 13 on single-cell RNA-seq data split into conditions. For every condition and cell type it scores ligand-receptor
communication, ranks the receptors each cell type receives through, scores transcription-factor
activity, finds markers, and assembles seed sets. phuEGO then propagates each seed set over the
protein network, and the resulting networks filter the communication edges, are drawn across
conditions, are tested for pathway enrichment in the control, and are compared with the control
for the modules incoming receptors feed and the targets they expose. The analysis scripts are the
authors' own files in `bin/`; the scripts that had no command line (06, 07, 08, 11) received one
whose defaults are the original settings, a few others one or two options (02, 12, 13), and
every change is listed in [bin/PROVENANCE.md](bin/PROVENANCE.md). The pipeline adds the plumbing: one process per script,
per-process conda environments and containers, parameters with the published defaults, a
samplesheet, a test profile and resume.

1. Optional: drop excluded receptors from the ligand-receptor table (`filter_lr_db.py`)
2. Communication scoring with competition, receptor saturation and a permutation null (script 00), once per condition and abundance mode
3. Receptor ranking per receiving cell type (script 01)
4. Transcription-factor activity with decoupler and CollecTRI (script 02)
5. One-versus-rest markers (script 03), optionally without depth-artefact gene families (`filter_markers.py`)
6. phuEGO seed sets per cell type: top receptors, Reactome-gated top TFs, marker fill, UniProt expansion (script 04)
7. With `--phuego_support`: phuEGO network propagation of every seed set (script 05)
8. Communication edges kept when ligand and receptor sit in the sender's and receiver's networks, with a ligand ranking for the cardiomyocyte receiver (script 06)
9. Communication figures across conditions, all edges and paracrine only, against `--reference_condition` (scripts 07 and 08)
10. Pathway enrichment of the control networks against Reactome, GO BP and BioPlanet (script 09)
11. Outgoing top-ligand Sankeys of every sending cell type across conditions (script 11)
12. Receptors coupled to the phuEGO modules they feed, and pathway annotation of the modules gained and lost against the control (script 12, analyses couple and annotate)
13. Receptor-guided target scoring in the networks of each disease condition (script 13)
14. Optional, with `--spatial_input` and `--spatial_mode`: Visium evidence as spatial weights inside the communication scoring (`in_loop`), as a mapping of the final networks and interactions onto the slides (`end`), or both (`both`); see [docs/usage.md](docs/usage.md)
15. Software versions and the parameter summary in a MultiQC report

The map above is drawn with [nf-metro](https://github.com/seqeralabs/nf-metro) from
`docs/images/nf_cell2organoid_metro.mmd`; its stations are mapped to the process names, so
`nf-metro serve docs/images/nf_cell2organoid_metro.mmd` together with `-with-weblog` shows a live run
on it. Regenerate it with
`nf-metro render docs/images/nf_cell2organoid_metro.mmd -o docs/images/nf_cell2organoid_metro.svg -o docs/images/nf_cell2organoid_metro.png`.

### Roadmap

Script 10 (condition-versus-control pathway bands) and two of the four analyses of script 12
(the cell type × condition target matrix and the backbone) read files from producer scripts that
are not in the authors' folder yet, so they are not run. phuEGO needs about 5 GB of its 30 GB
support data, so the `test` profile stops at the seed sets; the stages after it are tested with
stubs and on the full Kuppe et al. (2022) data. Spatial evidence from Visium slides (`--spatial_mode`)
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

Each h5ad needs raw counts in `layers['counts']`, log1p(CP10k) in `layers['lognorm']`, gene
symbols as `var_names` and the cell-type label in `obs['cell_type']` (column and layer names
are parameters). Two reference tables are given once, so that no task touches the network:
the CollecTRI regulons as CSV and the Reactome library as an Enrichr GMT file
(see [docs/usage.md](docs/usage.md) for how to export them).

Now, you can run the pipeline using:

```bash
nextflow run /path/to/nf-cell2organoid \
   -profile <docker/singularity/.../institute> \
   -params-file params.yaml
```

with `params.yaml` naming at least `input`, `collectri`, `reactome_gmt` and `outdir`. Every
scientific parameter defaults to the value of the published cardiac run; the parameter groups
follow the scripts (`--help_full`). Nextflow 26.04 or later. `-profile test` needs nothing
else: the test data are in `assets/test_data/`.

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
