//
// Communication scoring (script 00), optional spatial weighting (2A post or 2B in_loop),
// and receptor ranking (script 01), one run per condition and abundance mode
//

include { CELL2ORGANOID_CCC              } from '../../../modules/local/cell2organoid/ccc/main'
include { CELL2ORGANOID_CCCSPATIAL       } from '../../../modules/local/cell2organoid/cccspatial/main'
include { CELL2ORGANOID_SPATIALPRIOR     } from '../../../modules/local/cell2organoid/spatialprior/main'
include { CELL2ORGANOID_SPATIALCCC       } from '../../../modules/local/cell2organoid/spatialccc/main'
include { CELL2ORGANOID_RECEPTORACTIVITY } from '../../../modules/local/cell2organoid/receptoractivity/main'

workflow CCC_RECEPTOR_ACTIVITY {

    take:
    ch_h5ad          // channel: [ val(meta), path(h5ad) ]
    ch_modes         // channel: val(mode), one item per abundance mode
    ch_lr_db         // channel: path(lr_db), value channel
    ch_spatial       // channel: [ val(meta), val(slide_ids), path(visium_h5ads) ] (empty when spatial_input is null)
    spatial_strategy // string: 'none', 'A', 'B', 'D', 'BD'
    spatial_mode     // string: 'post' (2A) or 'in_loop' (2B)
    has_spatial      // boolean: true when spatial_input is provided and spatial_strategy != 'none'

    main:

    def ch_ccc_dir  = channel.empty()
    def ch_highconf = channel.empty()

    // route 2 (--spatial_mode end) scores without spatial weights; its spatial step comes after phuEGO
    if (!has_spatial || spatial_strategy == 'none' || spatial_mode == 'end') {
        def ch_h5ad_by_mode = ch_h5ad
            .combine(ch_modes)
            .map { meta, h5ad, mode -> [ meta, mode, h5ad ] }

        CELL2ORGANOID_CCC(ch_h5ad_by_mode, ch_lr_db)
        ch_ccc_dir  = CELL2ORGANOID_CCC.out.ccc_dir
        ch_highconf = CELL2ORGANOID_CCC.out.highconf
    } else {
        def ch_spatial_in = ch_h5ad
            .join(ch_spatial, by: 0)
            .map { meta, h5ad, slide_ids, visium_h5ads -> [ meta, h5ad, slide_ids, visium_h5ads ] }

        CELL2ORGANOID_SPATIALPRIOR(ch_spatial_in, ch_lr_db)

        if (spatial_mode == 'in_loop') {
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

            def ch_post_in = CELL2ORGANOID_CCC.out.ccc_dir
                .combine(CELL2ORGANOID_SPATIALPRIOR.out.prior_ct, by: 0)
                .combine(CELL2ORGANOID_SPATIALPRIOR.out.support_lr, by: 0)
                .map { meta, mode, ccc_dir, prior_ct, support_lr -> [ meta, mode, ccc_dir, prior_ct, support_lr ] }

            CELL2ORGANOID_SPATIALCCC(ch_post_in)
            ch_ccc_dir  = CELL2ORGANOID_SPATIALCCC.out.ccc_dir
            ch_highconf = CELL2ORGANOID_SPATIALCCC.out.highconf
        }
    }

    CELL2ORGANOID_RECEPTORACTIVITY(ch_highconf)

    emit:
    ccc_dir  = ch_ccc_dir                                 // channel: [ val(meta), val(mode), path(dir) ]
    highconf = ch_highconf                                // channel: [ val(meta), val(mode), path(csv) ]
    rec_dir  = CELL2ORGANOID_RECEPTORACTIVITY.out.rec_dir // channel: [ val(meta), val(mode), path(dir) ]
}
