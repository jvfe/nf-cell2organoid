# jvfe/nf-cell2organoid

[![GitHub Actions CI Status](https://github.com/jvfe/nf-cell2organoid/actions/workflows/nf-test.yml/badge.svg)](https://github.com/jvfe/nf-cell2organoid/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/jvfe/nf-cell2organoid/actions/workflows/linting.yml/badge.svg)](https://github.com/jvfe/nf-cell2organoid/actions/workflows/linting.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)
[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

<p align="center">
  <img src="docs/images/nf_cell2organoid_metro.svg" alt="jvfe/nf-cell2organoid metro map" width="100%">
</p>

**jvfe/nf-cell2organoid** runs the cell2organoid method on human single-cell RNA-seq data, one
file per condition. For each condition and cell type it:

1. scores ligand-receptor communication and ranks the receptors each cell type receives through;
2. scores transcription-factor activity and finds markers;
3. builds a seed set from the top receptors, TFs and markers, and propagates it over the protein
   network with phuEGO;
4. keeps the communication edges whose ligand and receptor lie in the networks;
5. compares the pathways enriched in each condition's networks with those of a reference condition.

Visium slides can optionally add spatial evidence. The pipeline can also run phuEGO alone, on
your own seed lists or after the seed steps.

## Usage

> [!NOTE]
> New to Nextflow? See [installation](https://nf-co.re/docs/usage/installation), and check your
> setup with `-profile test,docker` (or `singularity`) before running your own data.

Prepare a samplesheet with one row per condition:

```csv title="samplesheet.csv"
condition,h5ad
control,/data/control.h5ad
disease,/data/disease.h5ad
```

Each h5ad needs log1p(CP10k) in `layers['lognorm']`, raw counts in `layers['counts']`, gene
symbols as `var_names` and the cell type in `obs['cell_type']`. You also need the CollecTRI
regulons and the phuEGO support folder ([usage](docs/usage.md#reference-tables)).

```yaml title="params.yaml"
input: samplesheet.csv
outdir: results
reference_condition: control
collectri: collectri_human.csv
phuego_support: /path/to/support_data_045
```

```bash
git clone git@github.com:jvfe/nf-cell2organoid.git && git -C nf-cell2organoid checkout v1.6.0
nextflow run nf-cell2organoid -profile <docker/singularity/institute> -params-file params.yaml
```

The scientific settings default to the published method. See [usage](docs/usage.md) for the
inputs, options and cluster profiles, and [output](docs/output.md) for the results.

### phuEGO alone

To build only phuEGO networks, give your own seed lists with `--seeds`, or your h5ads with
`--input --analysis phuego`. See [Running phuEGO alone](docs/usage.md#running-phuego-alone).

### Run it with an agent

[nf-cell2organoid-agent](https://github.com/jvfe/nf-cell2organoid-agent) checks and prepares your
data, writes the samplesheet and settings, launches the run and reads the results with you.

## Credits

The method and the analysis scripts are by Iguaracy
Sousa (EMBL-EBI). jvfe/nf-cell2organoid was written by João Vitor Cavalcante (Bioinformatics
Multidisciplinary Environment, UFRN).

## Contributions and Support

To contribute, see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

The tools the pipeline uses are listed in [`CITATIONS.md`](CITATIONS.md).

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
