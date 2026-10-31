include { CELL2ORGANOID_PHUEGO              } from '../../../modules/local/cell2organoid/phuego/main'
include { CELL2ORGANOID_CCCAFTERPHUEGO      } from '../../../modules/local/cell2organoid/cccafterphuego/main'
include { CELL2ORGANOID_CELLPROPORTIONS     } from '../../../modules/local/cell2organoid/cellproportions/main'
include { CELL2ORGANOID_CCCPLOTS            } from '../../../modules/local/cell2organoid/cccplots/main'
include { CELL2ORGANOID_CCCPLOTSPARACRINE   } from '../../../modules/local/cell2organoid/cccplotsparacrine/main'
include { CELL2ORGANOID_ENRICHREFERENCE     } from '../../../modules/local/cell2organoid/enrichreference/main'
include { CELL2ORGANOID_CCCSANKEY           } from '../../../modules/local/cell2organoid/cccsankey/main'
include { CELL2ORGANOID_MODULECOUPLING      } from '../../../modules/local/cell2organoid/modulecoupling/main'
include { CELL2ORGANOID_RECEPTORTARGETS     } from '../../../modules/local/cell2organoid/receptortargets/main'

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
    ccc_targets    // list: receiver cell types of script 06; empty picks the cardiomyocyte-like label
    skip_ccc_plots // boolean: leave out the figures of scripts 07 and 08

    main:

    //
    // MODULE: phuEGO, one run per seed file (script 05)
    //
    CELL2ORGANOID_PHUEGO(ch_seeds.transpose(), support_dir)

    // every network of a condition and mode, for the scripts that read them together
    def ch_networks = CELL2ORGANOID_PHUEGO.out.network.groupTuple(by: [0, 1])

    //
    // MODULE: CCI edges kept when ligand and receptor sit in the phuEGO networks, and the ligand
    // ranking towards each receiver (script 06), one task per condition, mode and receiver
    //
    def receivers = ccc_targets ?: [ '' ]
    CELL2ORGANOID_CCCAFTERPHUEGO(
        ch_highconf.join(ch_networks, by: [0, 1]).combine(channel.fromList(receivers)),
        ch_lr_db
    )

    // the network-filtered edges (allLR/*__edges.csv), which scripts 07 to 13 and the spatial
    // mapping read, are the same for every receiver, so these take the first receiver's folder
    def ch_ccc_phuego = CELL2ORGANOID_CCCAFTERPHUEGO.out.results
        .filter { _meta, _mode, target, _dir -> target == receivers[0] }
        .map { meta, mode, _target, dir -> [ meta, mode, dir ] }

    // script 06 results of every condition, per mode, for the scripts that compare conditions
    def ch_by_mode = ch_ccc_phuego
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

    //
    // MODULES: communication figures across conditions, all edges and paracrine only (scripts 07
    // and 08), and the outgoing top-ligand Sankeys of every sender (script 11)
    //
    if (!skip_ccc_plots) {
        CELL2ORGANOID_CELLPROPORTIONS(ch_h5ad, celltype_col)
        def ch_proportions = CELL2ORGANOID_CELLPROPORTIONS.out.proportions
            .map { _meta, csv -> csv }
            .collectFile(name: 'cell_proportions.csv', keepHeader: true, skip: 1, sort: true)

        CELL2ORGANOID_CCCPLOTS(ch_by_mode, ch_proportions, reference)
        CELL2ORGANOID_CCCPLOTSPARACRINE(ch_by_mode, ch_proportions, reference)
        CELL2ORGANOID_CCCSANKEY(ch_by_mode, ch_proportions)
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

    //
    // MODULES: receptors coupled to the intracellular modules they feed, and annotation of the
    // modules gained and lost against the reference (script 12, analyses couple and annotate), and
    // the receptor-guided target scoring (script 13); both read every condition's networks and
    // script 06 edges of a mode
    //
    def ch_mode_networks = CELL2ORGANOID_PHUEGO.out.network
        .map { _meta, mode, dir -> [ mode, dir ] }
        .groupTuple()
    def ch_compare_in = ch_by_mode.join(ch_mode_networks)   // [ mode, conditions, results, networks ]

    // the gene and protein universe that script 09 builds from the support data
    def ch_universe = CELL2ORGANOID_ENRICHREFERENCE.out.universe
        .map { _meta, files -> files }
        .first()

    CELL2ORGANOID_MODULECOUPLING(
        ch_compare_in,
        support_dir,
        uniprot_map,
        ch_universe,
        reactome_gmt,
        gobp_gmt,
        bioplanet_gmt,
        reference
    )
    CELL2ORGANOID_RECEPTORTARGETS(ch_compare_in, reference)

    emit:
    networks   = ch_networks                                    // channel: [ val(meta), val(mode), [ path(dir) ] ]
    ccc_phuego = ch_ccc_phuego                                  // channel: [ val(meta), val(mode), path(dir) ], first receiver
    enrichment = CELL2ORGANOID_ENRICHREFERENCE.out.tables       // channel: [ val(meta), path(dir) ]
    coupling   = CELL2ORGANOID_MODULECOUPLING.out.tables        // channel: [ val(mode), path(dir) ]
    targets    = CELL2ORGANOID_RECEPTORTARGETS.out.tables       // channel: [ val(mode), path(dir) ]
}
