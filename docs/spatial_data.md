# Paired single-cell and spatial data for the spatial stage

This page is the hand-over for whoever adds a spatial term to the pipeline. It says which
paired dataset was chosen and why, where every file sits, how the single-cell and Visium halves
pair up, what the pipeline expects today, and where the design discussion lives. Nothing in the
pipeline reads spatial data yet; the authors' own scripts name every output `*_no_spatial` and
`*_no_ST_*`, which is the slot a spatial variant is meant to fill.

## The dataset

Kuppe C, Ramirez Flores RO, Li Z, et al. *Spatial multi-omic map of human myocardial infarction.*
Nature 2022;608:766-777. PubMed: https://pubmed.ncbi.nlm.nih.gov/35948637/. Human heart, left
ventricle; snRNA-seq, snATAC-seq and Visium from the same tissue samples; 31 samples from 23
patients, zones labelled control, ischaemic (IZ), border (BZ), remote (RZ) and fibrotic (FZ),
with GT marking samples taken at a later time point. Licence CC BY 4.0 (Zenodo record
10.5281/zenodo.6578047 and the CELLxGENE collection). It was chosen over the alternatives
(10x breast FFPE Xenium, 10x colorectal Visium HD, Ji 2020 cSCC, the tonsil atlas) because it
is human, truly same-sample paired, carries published cell-type labels in the h5ad itself, has
more than one condition, and the method this pipeline wraps was developed on cardiac data.

CELLxGENE collection: `8191c283-0816-424b-9b61-c3e1d6258a77`
(https://cellxgene.cziscience.com/collections/8191c283-0816-424b-9b61-c3e1d6258a77).
The collection metadata behind the table below was read on 2026-10-26 from
`https://api.cellxgene.cziscience.com/curation/v1/collections/<id>`.

### Every dataset in the collection

| Assay | Dataset | Cells or spots | MB | URL |
|---|---|---|---|---|
| 10x 3' v3 | All-snRNA | 191,795 | 1863 | https://datasets.cellxgene.cziscience.com/4780eb7d-4c7c-4630-8705-471f0de8e27a.h5ad |
| 10x 3' v3 | Ischemia-snRNA | 19,722 | 160 | https://datasets.cellxgene.cziscience.com/77b1bc1e-175f-48bf-8d95-1d97ad4429dc.h5ad |
| 10x scATAC-seq | All-snATAC | 46,086 | 3688 | https://datasets.cellxgene.cziscience.com/febd9a43-ebb8-4776-b15a-535544c28dfe.h5ad |
| Visium V1 | control_P1 (10X001) | 4,992 | 168 | https://datasets.cellxgene.cziscience.com/5262ff55-fd18-46cb-8e68-7cff5fd76c47.h5ad |
| Visium V1 | control_P7 (ACH003) | 4,992 | 183 | https://datasets.cellxgene.cziscience.com/661054b2-c6bd-4f4f-a6a6-681ac1a47c3d.h5ad |
| Visium V1 | control_P8 (ACH004) | 4,992 | 161 | https://datasets.cellxgene.cziscience.com/6f7b96ec-bf1d-4414-9625-1ecaa8797e52.h5ad |
| Visium V1 | control_P17 (ACH002) | 4,992 | 158 | https://datasets.cellxgene.cziscience.com/889e6502-9eb4-4f8a-9d0b-b75bb7b506e8.h5ad |
| Visium V1 | IZ_P3 (10X0017) | 4,992 | 168 | https://datasets.cellxgene.cziscience.com/19484a73-b2c7-4568-8be2-a22a2309252e.h5ad |
| Visium V1 | IZ_P10 (ACH0014) | 4,992 | 199 | https://datasets.cellxgene.cziscience.com/39c7871c-7808-42fe-84c2-8684b295f5c8.h5ad |
| Visium V1 | IZ_P15 (ACH0015) | 4,992 | 224 | https://datasets.cellxgene.cziscience.com/78800106-7316-443c-be27-3f1a792320a7.h5ad |
| Visium V1 | IZ_P16 (ACH0016) | 4,992 | 222 | https://datasets.cellxgene.cziscience.com/a96a26c5-7fd6-4578-ba2d-23f1c46973a8.h5ad |
| Visium V1 | IZ_BZ_P2 (10X0018) | 4,992 | 169 | https://datasets.cellxgene.cziscience.com/9081ff7f-a51a-43f5-83dc-11cdd2247ed2.h5ad |
| Visium V1 | GT_IZ_P9 (ACH0012) | 4,992 | 237 | https://datasets.cellxgene.cziscience.com/11e82612-24b9-4490-813a-bd0970df0a98.h5ad |
| Visium V1 | GT_IZ_P9_rep2 (ACH0013) | 4,992 | 265 | https://datasets.cellxgene.cziscience.com/9ef2a0ca-7ad4-4d94-a52d-ed68464bd0f0.h5ad |
| Visium V1 | GT_IZ_P13 (ACH0010) | 4,992 | 172 | https://datasets.cellxgene.cziscience.com/99996d08-f658-4fcc-b39f-d0eb3d955068.h5ad |
| Visium V1 | GT_IZ_P15 (ACH0011) | 4,992 | 237 | https://datasets.cellxgene.cziscience.com/f46f3cc7-b241-441f-bf92-3cb9b0e7f7db.h5ad |
| Visium V1 | RZ_P3 (10X0020) | 4,992 | 169 | https://datasets.cellxgene.cziscience.com/f9320145-30d3-466b-a9c9-95cea632e6ce.h5ad |
| Visium V1 | RZ_P6 (ACH0021) | 4,992 | 169 | https://datasets.cellxgene.cziscience.com/893ff891-ecf5-4de7-9c65-537e7b604fdf.h5ad |
| Visium V1 | RZ_P6 (ACH0022) | 4,992 | 205 | https://datasets.cellxgene.cziscience.com/9a88b65a-4271-4887-a0c9-d848d6d49463.h5ad |
| Visium V1 | RZ_P9 (ACH0023) | 4,992 | 187 | https://datasets.cellxgene.cziscience.com/9f1d5486-5316-4fc7-a5ee-3b5c0dcc2845.h5ad |
| Visium V1 | RZ_P11 (ACH0019) | 4,992 | 126 | https://datasets.cellxgene.cziscience.com/b85a7f42-a12b-47c0-9a34-f75fe70d3aa5.h5ad |
| Visium V1 | RZ_BZ_P2 (10X0025) | 4,992 | 150 | https://datasets.cellxgene.cziscience.com/68bd001c-90e4-4dea-973b-a7bcb740de3b.h5ad |
| Visium V1 | RZ_BZ_P3 (10X0026) | 4,992 | 195 | https://datasets.cellxgene.cziscience.com/67a7c158-a4bd-4fb4-ac31-69ab872c4c2b.h5ad |
| Visium V1 | RZ_BZ_P12 (ACH0024) | 4,992 | 199 | https://datasets.cellxgene.cziscience.com/ab705943-954a-48db-8d4b-42facbc6da3a.h5ad |
| Visium V1 | RZ_FZ_P5 (10X0027) | 4,992 | 147 | https://datasets.cellxgene.cziscience.com/d96ceabc-479f-4259-b004-fbcdf2a9db25.h5ad |
| Visium V1 | RZ_GT_P2 (ACH0028) | 4,992 | 200 | https://datasets.cellxgene.cziscience.com/368ad3c0-65b9-43f5-abbc-4f2b412c9be7.h5ad |
| Visium V1 | FZ_P14 (ACH005) | 4,992 | 193 | https://datasets.cellxgene.cziscience.com/6867bedb-b30d-475c-9d4e-266f37b5e17e.h5ad |
| Visium V1 | FZ_P18 (ACH006) | 4,992 | 170 | https://datasets.cellxgene.cziscience.com/776d5574-44f4-4c64-8efb-277040f2afdd.h5ad |
| Visium V1 | FZ_P20 (ACH007) | 4,992 | 201 | https://datasets.cellxgene.cziscience.com/dbb17b4d-c887-4b5a-85e2-ca48d8a8c528.h5ad |
| Visium V1 | FZ_GT_P4 (10X009) | 4,992 | 149 | https://datasets.cellxgene.cziscience.com/dc068866-ca64-48f0-9fbd-970fe79ee240.h5ad |
| Visium V1 | FZ_GT_P19 (ACH008) | 4,992 | 183 | https://datasets.cellxgene.cziscience.com/63a04d6a-166b-4f02-bf41-b3ba954025d5.h5ad |

Raw Space Ranger and Cell Ranger outputs, the authors' own cell2location results and their
processed objects are on Zenodo (10.5281/zenodo.6578047, 25 GB in total; Visium per-sample h5ad
67 to 348 MB each), if the CELLxGENE versions lack something.

## Where the files are

Everything lives on sc2 under `~/cell2seeds_testdata/` (login node downloads; compute nodes
cannot reach CELLxGENE):

| Path | Content |
|---|---|
| `all_snrna.h5ad` | the full snRNA-seq atlas, 191,795 nuclei, 1.9 GB |
| `ischemia_snrna.h5ad` | the IZ-only snRNA-seq subset, 19,722 nuclei, 160 MB |
| `visium/control_P1.h5ad`, `control_P7`, `control_P8`, `control_P17` | the four control Visium slides |
| `visium/IZ_P3.h5ad`, `IZ_P10`, `IZ_P15`, `IZ_P16` | the four pure ischaemic-zone Visium slides |
| `visium/download.log` | the curl log of those eight |
| `make_test_data.py`, `inspect_kuppe.py` | the scripts used below |
| `out/kuppe_control.h5ad`, `out/kuppe_ischemia.h5ad` | the subsets now in `assets/test_data/` |

The eight slides were chosen because the bundled test subsets are cut from the control and IZ
zones; the other 20 slides are one `curl -sL -o <name>.h5ad <url>` away using the table above.
Local copies: the repo's `assets/test_data/` holds only the two snRNA-seq subsets (5.7 MB total
with the tables). Keep it that way; spatial test data belong on the cluster until a subset
small enough for the repo is cut.

## How the two halves pair

- snRNA-seq `obs` carries `patient_region_id` (e.g. `IZ_P21_ext1`, `control_P1`), `donor_id`
  (`P1` to `P23`), `major_labl` (zone: `CTRL`, `IZ`, `BZ`, `RZ`, `FZ`), `sample` (library id
  such as `KL001`), `cell_type_original` (the authors' labels: Cardiomyocyte, Fibroblast,
  Endothelial, Myeloid, Pericyte, Lymphoid, vSMCs, Neuronal, Cycling cells, and in the full
  atlas also Adipocyte, Mast, Endocardial), and the CELLxGENE `cell_type` ontology labels.
- Visium `obs` has no `patient_region_id` or `sample` column. Pair by `donor_id` (one per
  slide, e.g. `P1`, `P10`) together with the zone in the dataset title (`uns['title']`, e.g.
  `IZ_P10 (ACH0014)-...`): the nuclei of `IZ_P10` are the snRNA-seq rows with
  `patient_region_id == "IZ_P10"` (or `donor_id == "P10"` and `major_labl == "IZ"`). Not every
  snRNA-seq sample has a slide and a donor can have slides from more than one zone, so check
  both tables before assuming a one-to-one match.

### Structure of a Visium file (checked on control_P1 and IZ_P10, 2026-10-27)

- 4,992 spots × 35,477 genes per slide; `var` index is Ensembl, symbols in
  `var['feature_name']`, `var['feature_is_filtered']` marks genes the authors dropped.
- `.raw.X` holds integer UMI counts (max 745 in control_P1), `.X` holds the normalised,
  log-scaled values (max about 6). Build `layers['counts']` from `.raw` the way
  `bin/make_test_data.py` does for the nuclei.
- `obs['in_tissue']` is 1 for spots under tissue (4,279 of 4,992 in control_P1; 3,656 in
  IZ_P10). Off-tissue spots have NaN in every cell-type column; drop them first.
- `obs['array_row']`, `obs['array_col']` give the hexagonal grid position;
  `obsm['spatial']` the pixel coordinates in the full-resolution image.
- Eleven columns `Adipocyte`, `Cardiomyocyte`, `Endothelial`, `Fibroblast`, `Lymphoid`,
  `Mast`, `Myeloid`, `Neuronal`, `Pericyte`, `Cycling.cells`, `vSMCs` hold the authors'
  per-spot cell-type proportions (cell2location, summing to 1 on in-tissue spots). This is
  the deconvolution that strategy A of `docs/spatial_strategies.md` would otherwise have to
  compute. `obs['cell_type_original']` is the dominant type per spot (matches the argmax of
  the eleven columns on 99.7% of in-tissue spots); `obs['cell_type']` is its CELLxGENE
  ontology label, `unknown` where there is no dominant type.
- `uns['spatial'][<library id>]` holds `images['hires']` (about 2000 × 2000 × 3) and
  `images['fullres']` (about 8000 to 10000 px square), and `scalefactors`
  (`spot_diameter_fullres`, `tissue_hires_scalef`). `uns['spatial_metadata']` records
  Space Ranger 4.0, chemistry "Spatial 3' v1". The library id differs per slide
  (`AKK006_II_healthycontrol_V19T05022_rep2`, `Visium_7_CK285`).
- Usual QC columns: `n_counts`, `n_genes`, `percent.mt`. The `obs` cell-type names follow the
  snRNA-seq `cell_type_original` vocabulary, which is also what the bundled test subsets use
  (with `Cycling.cells` written `Cycling cells` in the nuclei table).
- `inspect_visium.py` in `~/cell2seeds_testdata/visium/` on sc2 prints all of this for any
  slide.

## What the pipeline expects today

- One h5ad per condition with `layers['lognorm']` (log1p of counts per 10,000), raw counts in
  `layers['counts']` (strongly recommended), HGNC symbols as `var_names`, and
  `obs['cell_type']` (path-safe). The test subsets were cut with
  `bin/make_test_data.py --h5ad all_snrna.h5ad --lr-db assets/lr_db_curated.csv --group-col major_labl --groups control=CTRL ischemia=IZ --celltype-col cell_type_original --n-types 5 --cells-per-type 80 --n-genes 2000 --outdir out`:
  five cell types shared by both zones, 80 cells per type, 1,078 ligand and receptor genes
  plus 922 most variable genes. A spatial subset for the test profile would want the same
  gene panel so that the two halves share a vocabulary.
- Script 00 (`bin/00_ccc_heart_3.py`) computes, per ligand-receptor pair and sender-receiver
  pair, supply × demand / competing demand, with saturation, evidence weights and a label
  permutation null. Its outputs are `<cond>_CCC_no_spatial/original_scores_no_spatial.csv`
  and the significant and high-confidence tables. The pipeline's `CELL2ORGANOID_CCC` module
  wraps it unchanged; its `ext.args` in `conf/modules.config` is where new flags would be
  passed.
- Everything downstream (01 receptor ranking, 04 seeds) consumes the high-confidence table,
  so a spatial term that changes scores inside 00, or a flag added to the edge table, flows
  through without further changes. A spatial term applied after 04 would belong to the planned
  propagation stage (scripts 05 to 13, `docs/usage.md` roadmap).

## Where the design discussion is

`docs/spatial_strategies.md` (copied from the analysis repository, written 2026-10-22, PubMed
references at the end) lays out the three places a proximity term can enter script 00's score
(the competition denominator, a multiplicative factor like the evidence tier, or the null
itself) and four ways to build it: a co-localisation prior from deconvolution (A), distance
decay by ligand class using the `annotation_primary_category` column of the ligand-receptor
table (B), per-neighbourhood scoring (C), and an after-the-fact spatial support flag per edge
(D). It recommends starting with D, then A as a multiplicative factor, then B on top of A. That
document was written for salivary-gland Visium; the heart dataset here removes its main
limitation, because every zone has both nuclei and slides from the same samples.

## Suggested shape of the spatial stage in this pipeline

- A second samplesheet column (or a second samplesheet) listing Visium h5ad files with their
  condition and sample id, validated by `assets/schema_input.json`; the samplesheet already
  resolves paths relative to itself.
- A local module per spatial step under `modules/local/`, following the existing ones: pinned
  `environment.yml`, Seqera container, `meta.yml`, stub, nf-test on a few hundred spots. The
  conda environments in `modules/local/cell2organoid/ccc/environment.yml` are the baseline
  (scanpy 1.11.5, anndata 0.12.19, numpy 2.4.6); squidpy or cell2location would be new
  environments.
- A parameter such as `--spatial_strategy` (`none`, `flag`, `prior`) with `none` as default so
  the regression against the SLURM drivers (89 of 90 seed files byte-identical, see
  `CHANGELOG.md`) stays valid.
- Keep the authors' scripts unchanged where possible; `bin/PROVENANCE.md` records the only
  edit so far. A spatial weight that enters script 00 will need either a new flag in that
  script (documented there) or a wrapper that rewrites the ligand-receptor or abundance inputs.
- Add the new stations to `docs/images/nf_cell2organoid_metro.mmd` and re-render the map.
