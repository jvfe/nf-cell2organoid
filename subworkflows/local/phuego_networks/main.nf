include { CELL2ORGANOID_PHUEGO              } from '../../../modules/local/cell2organoid/phuego/main'
include { CELL2ORGANOID_CCCAFTERPHUEGO      } from '../../../modules/local/cell2organoid/cccafterphuego/main'
include { CELL2ORGANOID_CELLPROPORTIONS     } from '../../../modules/local/cell2organoid/cellproportions/main'
include { CELL2ORGANOID_CCCPLOTS            } from '../../../modules/local/cell2organoid/cccplots/main'
include { CELL2ORGANOID_CCCPLOTSPARACRINE   } from '../../../modules/local/cell2organoid/cccplotsparacrine/main'
include { CELL2ORGANOID_ENRICHREFERENCE     } from '../../../modules/local/cell2organoid/enrichreference/main'

workflow PHUEGO_NETWORKS {

    take:
    ch_seeds       // channel: [ val(meta), val(mode), [ path(csv) ] ] seed sets of script 04
    ch_highconf    // channel: [ val(meta), val(mode), path(csv) ] high-confidence CCI of script 00
    ch_h5ad        // channel: [ val(meta), path(h5ad) ]
    ch_lr_db       // channel: path(csv), value
    support_dir    // path: phuEGO support data folder
    uniprot_map    // path: UniProt accession to symbol map
    reactome_gmt   // path: Reactome GMT
    gobp_gmt       // path: GO Biological Process GMT
    bioplanet_gmt  // path: BioPlanet GMT
    reference      // string: control condition the others are compared with
    celltype_col   // string: cell-type column of obs
    skip_ccc_plots // boolean: leave out the figures of scripts 07 and 08

    main:

    //
    // MODULE: phuEGO, one run per seed file (script 05)
    //
    CELL2ORGANOID_PHUEGO(ch_seeds.transpose(), support_dir)

    // every network of a condition and mode, for the scripts that read them together
    def ch_networks = CELL2ORGANOID_PHUEGO.out.network.groupTuple(by: [0, 1])

    //
    // MODULE: CCI edges kept when ligand and receptor sit in the phuEGO networks (script 06)
    //
    CELL2ORGANOID_CCCAFTERPHUEGO(
        ch_highconf.join(ch_networks, by: [0, 1]),
        ch_lr_db
    )

    //
    // MODULES: communication figures across conditions, all edges and paracrine only (scripts 07 and 08)
    //
    if (!skip_ccc_plots) {
        CELL2ORGANOID_CELLPROPORTIONS(ch_h5ad, celltype_col)
        def ch_proportions = CELL2ORGANOID_CELLPROPORTIONS.out.proportions
            .map { _meta, csv -> csv }
            .collectFile(name: 'cell_proportions.csv', keepHeader: true, skip: 1, sort: true)

        def ch_by_mode = CELL2ORGANOID_CCCAFTERPHUEGO.out.results
            .map { meta, mode, dir -> [ mode, meta.id, dir ] }
            .groupTuple(by: 0)
            .map { mode, conditions, dirs ->
                if (!conditions.contains(reference)) {
                    error("--reference_condition '${reference}' has no script 06 result for mode '${mode}'; conditions: ${conditions.join(', ')}")
                }
                // sorted as pairs, so each condition keeps its own folder
                def pairs = [ conditions, dirs ].transpose().sort { pair -> pair[0] }
                [ mode, pairs.collect { pair -> pair[0] }, pairs.collect { pair -> pair[1] } ]
            }

        CELL2ORGANOID_CCCPLOTS(ch_by_mode, ch_proportions, reference)
        CELL2ORGANOID_CCCPLOTSPARACRINE(ch_by_mode, ch_proportions, reference)
    }

    //
    // MODULE: pathway enrichment of the control networks (script 09)
    //
    def ch_reference_networks = CELL2ORGANOID_PHUEGO.out.network
        .filter { meta, _mode, _dir -> meta.id == reference }
        .map { meta, _mode, dir -> [ meta, dir ] }
        .groupTuple()

    CELL2ORGANOID_ENRICHREFERENCE(
        ch_reference_networks,
        support_dir,
        uniprot_map,
        reactome_gmt,
        gobp_gmt,
        bioplanet_gmt
    )

    emit:
    networks   = ch_networks                                    // channel: [ val(meta), val(mode), [ path(dir) ] ]
    ccc_phuego = CELL2ORGANOID_CCCAFTERPHUEGO.out.results       // channel: [ val(meta), val(mode), path(dir) ]
    enrichment = CELL2ORGANOID_ENRICHREFERENCE.out.tables       // channel: [ val(meta), path(dir) ]
}
