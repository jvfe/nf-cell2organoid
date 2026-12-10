#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    jvfe/nf-cell2organoid
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/jvfe/nf-cell2organoid
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { NF_CELL2ORGANOID  } from './workflows/nf_cell2organoid'
include { PHUEGO_ONLY       } from './workflows/phuego_only'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_nf_cell2organoid_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_nf_cell2organoid_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow JVFE_NF_CELL2ORGANOID {

    take:
    samplesheet         // channel: samplesheet read in from --input
    spatial_samplesheet // channel: optional spatial samplesheet read in from --spatial_input
    seed_lists          // channel: seed lists read in from --seeds

    main:

    def ch_multiqc_report = channel.empty()

    //
    // WORKFLOW: phuEGO alone on seed lists
    //
    if (params.seeds) {
        PHUEGO_ONLY (
            seed_lists,
            params.phuego_support,
            params.multiqc_config,
            params.multiqc_logo,
            params.multiqc_methods_description,
            params.outdir,
        )
        ch_multiqc_report = PHUEGO_ONLY.out.multiqc_report
    } else {
        //
        // WORKFLOW: Run pipeline (the full analysis, or the seed steps and phuEGO with --analysis phuego)
        //
        NF_CELL2ORGANOID (
            samplesheet,
            spatial_samplesheet,
            params.spatial_mode,
            params.spatial_input != null && params.spatial_mode != 'none',
            params.lr_db,
            params.excluded_receptors,
            params.collectri,
            params.reactome_gmt,
            params.reactome_relation,
            params.uniprot_map,
            params.abundance_modes,
            params.filter_markers.toString().toBoolean(),   // Nextflow 26 passes CLI params as strings
            params.phuego_support,
            params.reference_condition,
            params.condition_order ? params.condition_order.toString().tokenize(',')*.trim() : [],
            params.phuego_semsim,
            params.ccc_targets ? params.ccc_targets.toString().tokenize(',')*.trim() : [],
            params.analysis,
            params.multiqc_config,
            params.multiqc_logo,
            params.multiqc_methods_description,
            params.outdir,
        )
        ch_multiqc_report = NF_CELL2ORGANOID.out.multiqc_report
    }

    emit:
    multiqc_report = ch_multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    JVFE_NF_CELL2ORGANOID (
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.spatial_samplesheet,
        PIPELINE_INITIALISATION.out.seed_lists
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        JVFE_NF_CELL2ORGANOID.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
