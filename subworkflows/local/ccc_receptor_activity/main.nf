//
// Communication scoring (script 00) and receptor ranking (script 01), one run per condition
// and abundance mode
//

include { CELL2ORGANOID_CCC              } from '../../../modules/local/cell2organoid/ccc/main'
include { CELL2ORGANOID_RECEPTORACTIVITY } from '../../../modules/local/cell2organoid/receptoractivity/main'

workflow CCC_RECEPTOR_ACTIVITY {

    take:
    ch_h5ad  // channel: [ val(meta), path(h5ad) ]
    ch_modes // channel: val(mode), one item per abundance mode
    ch_lr_db // channel: path(lr_db), value channel

    main:

    // every condition is scored under every abundance mode
    def ch_h5ad_by_mode = ch_h5ad
        .combine(ch_modes)
        .map { meta, h5ad, mode -> [ meta, mode, h5ad ] }

    CELL2ORGANOID_CCC(ch_h5ad_by_mode, ch_lr_db)

    CELL2ORGANOID_RECEPTORACTIVITY(CELL2ORGANOID_CCC.out.highconf)

    emit:
    ccc_dir  = CELL2ORGANOID_CCC.out.ccc_dir              // channel: [ val(meta), val(mode), path(dir) ]
    highconf = CELL2ORGANOID_CCC.out.highconf             // channel: [ val(meta), val(mode), path(csv) ]
    rec_dir  = CELL2ORGANOID_RECEPTORACTIVITY.out.rec_dir // channel: [ val(meta), val(mode), path(dir) ]
}
