# Reactome files

Step 10 (pathways in the phuEGO networks) reads these two files. The pipeline ships fixed copies
because Enrichr updates a library's contents without renaming it, so every run uses the same gene
sets unless `--reactome_gmt` or `--reactome_relation` points elsewhere.

| File | Contents | MD5 |
| --- | --- | --- |
| `Reactome_2022.gmt` | Enrichr's Reactome_2022 library: 1,816 human pathways, each name ending in its Reactome ID (e.g. `Cell-Cell Communication R-HSA-1500931`) | `5d07a9ddc1d9ba922ba54c201bccedbb` |
| `ReactomePathwaysRelation_human.txt` | Reactome's pathway hierarchy (parent, child), the 2,899 human links of `ReactomePathwaysRelation.txt` | `e154fe2c8f3764b555e69a14bc23f392` |

Both are the copies the cell2organoid authors' runs used: the GMT unchanged, downloaded from
`https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=Reactome_2022`; the
hierarchy cut to its human (`R-HSA`) lines from `https://reactome.org/download/current/ReactomePathwaysRelation.txt`
(full file MD5 `4cd76055c4ea7d18308d5993f160533d`, a later Reactome release than the GMT).
Step 10 finds each pathway's place in the hierarchy from the ID in its name, and with it the
pathways under Extracellular matrix organization, Cell-Cell communication and Signal Transduction.
1,802 of the GMT's 1,816 pathways are in this hierarchy; the other 14 were retired or renamed in
later Reactome releases and are still tested, but cannot be grouped under those parents.

A replacement GMT must keep the Reactome ID at the end of each term name.

## Licences and citation

- Reactome: data and files derived from it are CC0 (https://reactome.org/license). Cite Milacic et
  al. (2024) Nucleic Acids Res 52:D672 (doi:10.1093/nar/gkad1025).
- Enrichr asks users of its library files to cite it: Chen et al. (2013) BMC Bioinformatics
  14:128; Kuleshov et al. (2016) Nucleic Acids Res 44:W90 (doi:10.1093/nar/gkw377); Xie et al.
  (2021) Curr Protoc 1:e90 (doi:10.1002/cpz1.90).
