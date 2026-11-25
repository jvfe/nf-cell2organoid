# Gene-set libraries

The enrichment analyses after phuEGO (scripts 09, 11 and 12) read these three Enrichr libraries.
The pipeline ships fixed copies because Enrichr updates a library's contents without renaming it:
a Reactome_Pathways_2024 downloaded on 2026-10-26 and one downloaded on 2026-11-25 differ in the
genes of 43 of their 2,105 terms. Every run therefore uses the same gene sets unless
`--reactome_gmt`, `--gobp_gmt` or `--bioplanet_gmt` points elsewhere.

| File | Terms | Downloaded | MD5 |
| --- | --- | --- | --- |
| `Reactome_Pathways_2024.gmt` | 2,104 | 2026-11-25 | `c30ddaf5ce1a1e8fd7f7850b39ebe4f6` |
| `GO_Biological_Process_2025.gmt` | 5,342 | 2026-11-25 | `7044b3eaf493cea941c1dbb4111236ec` |
| `BioPlanet_2019.gmt` | 1,509 | 2026-11-25 | `3730a17aed59a6bb6f952a0f76eb9e61` |

Source: `https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=<name>`, unchanged.

## Licences and citation

- Enrichr asks users of its library files to cite it: Chen et al. (2013) BMC Bioinformatics
  14:128; Kuleshov et al. (2016) Nucleic Acids Res 44:W90 (doi:10.1093/nar/gkw377); Xie et al.
  (2021) Curr Protoc 1:e90 (doi:10.1002/cpz1.90). It states no licence for redistributing them.
- Gene Ontology: GO data and data products are licensed under CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/; https://geneontology.org/docs/go-citation-policy/).
  Cite Ashburner et al. (2000) Nat Genet 25:25 (doi:10.1038/75556) and The Gene Ontology
  Consortium, "The Gene Ontology knowledgebase in 2026", Nucleic Acids Res (2025)
  (doi:10.1093/nar/gkaf1292). The file is provided as is, without warranty; the GO release it
  was built from is not stated by Enrichr.
- Reactome: data and files derived from it are CC0 (https://reactome.org/license).
- BioPlanet (NCATS): no licence is stated on https://tripod.nih.gov/bioplanet/.
