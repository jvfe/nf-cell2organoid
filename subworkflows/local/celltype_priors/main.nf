//
// Per-condition priors that do not depend on the abundance mode: TF activity (script 02),
// one-versus-rest markers (script 03) and the optional marker blacklist (script 03b)
//

include { CELL2ORGANOID_TFACTIVITY    } from '../../../modules/local/cell2organoid/tfactivity/main'
include { CELL2ORGANOID_DEGS          } from '../../../modules/local/cell2organoid/degs/main'
include { CELL2ORGANOID_FILTERMARKERS } from '../../../modules/local/cell2organoid/filtermarkers/main'

workflow CELLTYPE_PRIORS {

    take:
    ch_h5ad        // channel: [ val(meta), path(h5ad) ]
    ch_collectri   // channel: path(collectri_csv), value channel
    filter_markers // boolean: remove depth-artefact genes from the marker tables

    main:

    CELL2ORGANOID_TFACTIVITY(ch_h5ad, ch_collectri)

    CELL2ORGANOID_DEGS(ch_h5ad)

    def ch_deg_dir = CELL2ORGANOID_DEGS.out.deg_dir
    if (filter_markers) {
        CELL2ORGANOID_FILTERMARKERS(CELL2ORGANOID_DEGS.out.deg_dir)
        ch_deg_dir = CELL2ORGANOID_FILTERMARKERS.out.deg_dir
    }

    emit:
    tf_dir  = CELL2ORGANOID_TFACTIVITY.out.tf_dir // channel: [ val(meta), path(dir) ]
    deg_dir = ch_deg_dir                          // channel: [ val(meta), path(dir) ]
}
