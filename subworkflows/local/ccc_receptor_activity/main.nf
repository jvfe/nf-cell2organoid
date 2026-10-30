//
// Communication scoring (script 00), with spatial weights inside it for spatial_mode in_loop or
// both, and receptor ranking (script 01), one run per condition and abundance mode
//

include { CELL2ORGANOID_CCC              } from '../../../modules/local/cell2organoid/ccc/main'
include { CELL2ORGANOID_CCCSPATIAL       } from '../../../modules/local/cell2organoid/cccspatial/main'
include { CELL2ORGANOID_SPATIALPRIOR     } from '../../../modules/local/cell2organoid/spatialprior/main'
include { CELL2ORGANOID_RECEPTORACTIVITY } from '../../../modules/local/cell2organoid/receptoractivity/main'

workflow CCC_RECEPTOR_ACTIVITY {

    take:
    ch_h5ad          // channel: [ val(meta), path(h5ad) ]
    ch_modes         // channel: val(mode), one item per abundance mode
    ch_lr_db         // channel: path(lr_db), value channel
    ch_spatial       // channel: [ val(meta), val(slide_ids), path(visium_h5ads) ] (empty when spatial_input is null)
    spatial_mode     // string: 'none', 'in_loop', 'end' or 'both'
    has_spatial      // boolean: true when spatial_input is provided and spatial_mode != 'none'

    main:

    def ch_ccc_dir  = channel.empty()
    def ch_highconf = channel.empty()

    // spatial weights enter script 00 only for in_loop and both; end scores without them and maps
    // the networks onto the slides after phuEGO
    if (has_spatial && spatial_mode in [ 'in_loop', 'both' ]) {
        def ch_spatial_in = ch_h5ad
            .join(ch_spatial, by: 0)
            .map { meta, h5ad, slide_ids, visium_h5ads -> [ meta, h5ad, slide_ids, visium_h5ads ] }

        CELL2ORGANOID_SPATIALPRIOR(ch_spatial_in, ch_lr_db)

        def ch_inloop_in = ch_h5ad
            .combine(ch_modes)
            .combine(CELL2ORGANOID_SPATIALPRIOR.out.prior_ct, by: 0)
            .combine(CELL2ORGANOID_SPATIALPRIOR.out.support_lr, by: 0)
            .map { meta, h5ad, mode, prior_ct, support_lr -> [ meta, mode, h5ad, prior_ct, support_lr ] }

        CELL2ORGANOID_CCCSPATIAL(ch_inloop_in, ch_lr_db)
        ch_ccc_dir  = CELL2ORGANOID_CCCSPATIAL.out.ccc_dir
        ch_highconf = CELL2ORGANOID_CCCSPATIAL.out.highconf
    } else {
        def ch_h5ad_by_mode = ch_h5ad
            .combine(ch_modes)
            .map { meta, h5ad, mode -> [ meta, mode, h5ad ] }

        CELL2ORGANOID_CCC(ch_h5ad_by_mode, ch_lr_db)
        ch_ccc_dir  = CELL2ORGANOID_CCC.out.ccc_dir
        ch_highconf = CELL2ORGANOID_CCC.out.highconf
    }

    CELL2ORGANOID_RECEPTORACTIVITY(ch_highconf)

    emit:
    ccc_dir  = ch_ccc_dir                                 // channel: [ val(meta), val(mode), path(dir) ]
    highconf = ch_highconf                                // channel: [ val(meta), val(mode), path(csv) ]
    rec_dir  = CELL2ORGANOID_RECEPTORACTIVITY.out.rec_dir // channel: [ val(meta), val(mode), path(dir) ]
}
