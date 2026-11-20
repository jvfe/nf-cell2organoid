include { CELL2ORGANOID_PHUEGO              } from '../../../modules/local/cell2organoid/phuego/main'
include { CELL2ORGANOID_CCCAFTERPHUEGO      } from '../../../modules/local/cell2organoid/cccafterphuego/main'
include { CELL2ORGANOID_ENRICHREFERENCE     } from '../../../modules/local/cell2organoid/enrichreference/main'
include { CELL2ORGANOID_ENRICHDIFF          } from '../../../modules/local/cell2organoid/enrichdiff/main'
include { CELL2ORGANOID_ENRICHDIFFPLOTS     } from '../../../modules/local/cell2organoid/enrichdiffplots/main'
include { CELL2ORGANOID_ENRICHBANDS         } from '../../../modules/local/cell2organoid/enrichbands/main'

workflow PHUEGO_NETWORKS {

    take:
    ch_seeds       // channel: [ val(meta), val(mode), [ path(csv) ] ] seed sets of step 07b
    ch_highconf    // channel: [ val(meta), val(mode), path(csv) ] high-confidence CCI of script 00
    ch_lr_db       // channel: path(csv), value
    support_dir    // path: phuEGO support data folder
    uniprot_map    // path: UniProt accession to symbol map
    reactome_gmt   // path: Reactome GMT
    gobp_gmt       // path: GO Biological Process GMT
    bioplanet_gmt  // path: BioPlanet GMT
    reference      // string: control condition the others are compared with
    ccc_targets    // list: receiver cell types of script 06; empty picks the cardiomyocyte-like label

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

    // the network-filtered edges (allLR/*__edges.csv), which the spatial mapping reads, are the
    // same for every receiver, so these take the first receiver's folder
    def ch_ccc_phuego = CELL2ORGANOID_CCCAFTERPHUEGO.out.results
        .filter { _meta, _mode, target, _dir -> target == receivers[0] }
        .map { meta, mode, _target, dir -> [ meta, mode, dir ] }

    //
    // MODULE: pathway enrichment of the reference networks (script 09)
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
    // MODULES: pathway enrichment of each condition's networks against the reference's, per cell
    // type, with a Fisher test on the genes found in only one network (step 11), its plots (11b)
    // and the Reactome terms organised in common and condition-specific bands (12); one task per
    // mode, over every condition, and only when there is a condition besides the reference
    //
    def ch_mode_networks = CELL2ORGANOID_PHUEGO.out.network
        .map { meta, mode, dir -> [ mode, meta.id, dir ] }
        .groupTuple(by: 0)
        .map { mode, conditions, dirs ->
            def present = conditions.unique(false).sort()
            if (!present.contains(reference)) {
                error("--reference_condition '${reference}' has no phuEGO network for mode '${mode}'; conditions: ${present.join(', ')}")
            }
            [ mode, present, dirs ]
        }
        .filter { _mode, conditions, _dirs -> conditions.size() > 1 }

    // the gene universe that script 09 builds from the support data
    def ch_gene_universe = CELL2ORGANOID_ENRICHREFERENCE.out.universe
        .map { _meta, files -> [ files ].flatten().find { f -> f.name.endsWith('_genes.txt') } }
        .first()

    CELL2ORGANOID_ENRICHDIFF(
        ch_mode_networks,
        uniprot_map,
        ch_gene_universe,
        reactome_gmt,
        gobp_gmt,
        bioplanet_gmt,
        reference
    )

    def ch_diff_tables = ch_mode_networks
        .map { mode, conditions, _dirs -> [ mode, conditions ] }
        .join(CELL2ORGANOID_ENRICHDIFF.out.tables)   // [ mode, conditions, tables ]

    CELL2ORGANOID_ENRICHDIFFPLOTS(ch_diff_tables, reference)

    // the condition-specific bands compare each condition with the mean of the others, so they
    // need at least two conditions besides the reference
    CELL2ORGANOID_ENRICHBANDS(
        ch_diff_tables.filter { _mode, conditions, _tables -> conditions.size() > 2 },
        reference
    )

    emit:
    networks   = ch_networks                                    // channel: [ val(meta), val(mode), [ path(dir) ] ]
    ccc_phuego = ch_ccc_phuego                                  // channel: [ val(meta), val(mode), path(dir) ], first receiver
    enrichment = CELL2ORGANOID_ENRICHREFERENCE.out.tables       // channel: [ val(meta), path(dir) ]
    enrichment_diff = CELL2ORGANOID_ENRICHDIFF.out.tables       // channel: [ val(mode), path(dir) ]
    enrichment_bands = CELL2ORGANOID_ENRICHBANDS.out.tables     // channel: [ val(mode), path(dir) ]
}
