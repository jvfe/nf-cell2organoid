include { CELL2ORGANOID_PHUEGO              } from '../../../modules/local/cell2organoid/phuego/main'
include { CELL2ORGANOID_CCCAFTERPHUEGO      } from '../../../modules/local/cell2organoid/cccafterphuego/main'
include { CELL2ORGANOID_DETECTION           } from '../../../modules/local/cell2organoid/detection/main'
include { CELL2ORGANOID_NETWORKENRICH       } from '../../../modules/local/cell2organoid/networkenrich/main'

workflow PHUEGO_NETWORKS {

    take:
    ch_seeds       // channel: [ val(meta), val(mode), [ path(csv) ] ] seed sets of step 07b
    ch_highconf    // channel: [ val(meta), val(mode), path(csv) ] high-confidence CCI of script 00
    ch_lr_db       // channel: path(csv), value
    ch_h5ad        // channel: [ val(meta), path(h5ad) ] one snRNA-seq object per condition
    ch_cond_order  // channel: [ val(condition) ] every condition, in the order of the figures; value
    support_dir    // path: phuEGO support data folder
    semsim         // string: semantic similarity of the phuEGO runs; its raw network gives the degrees
    uniprot_map    // path: UniProt accession to symbol map
    reactome_gmt   // path: Reactome GMT whose term names end in their R-HSA ID
    reactome_relation // path: Reactome pathway hierarchy (parent, child)
    reference      // string: control condition the others are compared with
    ccc_targets    // list: receiver cell types of script 06's ligand ranking; empty ranks every receiver

    main:

    //
    // MODULE: phuEGO, one run per seed file (script 05)
    //
    CELL2ORGANOID_PHUEGO(ch_seeds.transpose(), support_dir)

    // every network of a condition and mode, for the scripts that read them together
    def ch_networks = CELL2ORGANOID_PHUEGO.out.network.groupTuple(by: [0, 1])

    //
    // MODULE: CCI edges kept when ligand and receptor sit in the phuEGO networks, and the ligand
    // ranking towards each receiver (script 06), one task per condition and mode
    //
    CELL2ORGANOID_CCCAFTERPHUEGO(
        ch_highconf.join(ch_networks, by: [0, 1]).map { meta, mode, cci, networks -> [ meta, mode, cci, networks, ccc_targets ] },
        ch_lr_db
    )
    def ch_ccc_phuego = CELL2ORGANOID_CCCAFTERPHUEGO.out.results

    //
    // MODULE: fraction of cells expressing each gene, per cell type and condition, from which
    // step 10 picks each cell type's identity markers
    //
    CELL2ORGANOID_DETECTION(ch_h5ad)

    //
    // MODULE: Reactome pathways in each cell type's networks, per condition, and those that
    // differ from the reference (step 10); one task per mode, over every condition
    //
    def ch_mode_networks = CELL2ORGANOID_PHUEGO.out.network
        .map { meta, mode, dir -> [ mode, meta.id, dir ] }
        .groupTuple(by: 0)
        .combine(ch_cond_order.map { order -> [ order ] })
        .map { mode, conditions, dirs, order ->
            def present = conditions.unique(false)
            if (!present.contains(reference)) {
                error("--reference_condition '${reference}' has no phuEGO network for mode '${mode}'; conditions: ${present.sort(false).join(', ')}")
            }
            [ mode, order.findAll { cond -> cond in present }, dirs ]
        }

    def ppi = file("${support_dir}/networks/${semsim}_raw.txt", checkIfExists: true)
    CELL2ORGANOID_NETWORKENRICH(
        ch_mode_networks,
        CELL2ORGANOID_DETECTION.out.table.map { _meta, table -> table }.collect(),
        uniprot_map,
        reactome_gmt,
        reactome_relation,
        ppi,
        reference
    )

    emit:
    networks   = ch_networks                                    // channel: [ val(meta), val(mode), [ path(dir) ] ]
    ccc_phuego = ch_ccc_phuego                                  // channel: [ val(meta), val(mode), path(dir) ]
    enrichment = CELL2ORGANOID_NETWORKENRICH.out.results        // channel: [ val(mode), path(dir) ]
}
