/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { CELL2ORGANOID_FILTERLRDB } from '../modules/local/cell2organoid/filterlrdb/main'
include { CELL2ORGANOID_LRRANGE    } from '../modules/local/cell2organoid/lrrange/main'
include { CELL2ORGANOID_SEEDNODES  } from '../modules/local/cell2organoid/seednodes/main'
include { CCC_RECEPTOR_ACTIVITY    } from '../subworkflows/local/ccc_receptor_activity/main'
include { CELLTYPE_PRIORS          } from '../subworkflows/local/celltype_priors/main'
include { PHUEGO_NETWORKS          } from '../subworkflows/local/phuego_networks/main'
include { PHUEGO                   } from '../modules/local/phuego/main'
include { CELL2ORGANOID_SPATIALNETWORK } from '../modules/local/cell2organoid/spatialnetwork/main'
include { CELL2ORGANOID_CHECKSPATIAL   } from '../modules/local/cell2organoid/checkspatial/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_nf_cell2organoid_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NF_CELL2ORGANOID {

    take:
    ch_samplesheet     // channel: [ val(meta), path(h5ad) ] read in from --input
    ch_spatial         // channel: [ val(meta), val(slide_ids), path(visium_h5ads) ] from --spatial_input
    spatial_mode       // string: 'none', 'in_loop' (weights in script 00), 'end' (mapping after phuEGO) or 'both'
    has_spatial        // boolean: true when --spatial_input is provided and spatial_mode != 'none'
    lr_db              // string: ligand-receptor table
    excluded_receptors // string: optional receptor exclusion list
    collectri          // string: CollecTRI CSV
    reactome_gmt       // string: Reactome GMT whose term names end in their R-HSA ID (step 10)
    reactome_relation  // string: Reactome pathway hierarchy (step 10)
    uniprot_map        // string: UniProt accession to symbol map
    abundance_modes    // string: comma-separated abundance modes
    filter_markers     // boolean: apply the marker blacklist
    phuego_support     // string: phuEGO support data folder (required)
    reference_condition // string: control condition the others are compared with (scripts 06 and 10)
    condition_order    // list: conditions in the order of the figures; empty puts the reference first, then the samplesheet's order
    phuego_semsim      // string: semantic similarity of the phuEGO runs
    ccc_targets        // list: receiver cell types of script 06's ligand ranking; empty ranks every receiver
    analysis           // string: 'full', or 'phuego' (the seed steps, then phuEGO 2.0.0, and nothing after)
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // Ligand-receptor table, optionally without the excluded receptors
    //
    def ch_lr_db = channel.value(file(lr_db, checkIfExists: true))
    if (excluded_receptors) {
        CELL2ORGANOID_FILTERLRDB(ch_lr_db, channel.value(file(excluded_receptors, checkIfExists: true)))
        ch_lr_db = CELL2ORGANOID_FILTERLRDB.out.lr_db
    }

    //
    // Signalling range of every pair (spatial_range), read only by the spatial code; the
    // non-spatial run keeps the table as it is
    //
    if (has_spatial) {
        CELL2ORGANOID_LRRANGE(ch_lr_db)
        ch_lr_db = CELL2ORGANOID_LRRANGE.out.lr_db

        //
        // MODULE: preflight of the slides of each condition, so that a slide the spatial steps
        // cannot read fails at the start rather than after phuEGO; nothing waits on it
        //
        CELL2ORGANOID_CHECKSPATIAL(ch_samplesheet.join(ch_spatial, by: 0))
    }

    //
    // SUBWORKFLOW: communication scoring and receptor ranking, per condition and abundance mode
    //
    def ch_modes = channel.fromList(abundance_modes.tokenize(','))
    CCC_RECEPTOR_ACTIVITY(
        ch_samplesheet,
        ch_modes,
        ch_lr_db,
        ch_spatial,
        spatial_mode,
        has_spatial,
    )

    //
    // SUBWORKFLOW: TF activity and markers, per condition
    //
    CELLTYPE_PRIORS(ch_samplesheet, channel.value(file(collectri, checkIfExists: true)), filter_markers)

    //
    // MODULE: seed nodes, per condition and abundance mode, joining the three layers on the condition
    //
    def ch_seed_input = CCC_RECEPTOR_ACTIVITY.out.rec_dir
        .combine(CELLTYPE_PRIORS.out.deg_dir, by: 0)
        .combine(CELLTYPE_PRIORS.out.tf_dir, by: 0)
        .map { meta, mode, rec_dir, deg_dir, tf_dir -> [ meta, mode, deg_dir, rec_dir, tf_dir ] }

    // the seed layers are counted over the proteins phuEGO can propagate from
    def support_dir = file(phuego_support, checkIfExists: true, type: 'dir')
    CELL2ORGANOID_SEEDNODES(
        ch_seed_input,
        ch_lr_db,
        channel.value(file(uniprot_map, checkIfExists: true)),
        channel.value(support_dir),
    )

    //
    // MODULE: phuEGO 2.0.0 on each seed set, and nothing after (--analysis phuego); the layer
    // file comes from the seed CSV's seed_source, as in script 05
    //
    if (analysis == 'phuego') {
        PHUEGO(
            CELL2ORGANOID_SEEDNODES.out.seeds
                .transpose()
                .map { meta, mode, csv -> [ meta + [ run: "${meta.id}/${mode}/${csv.baseName}" ], csv, [] ] },
            support_dir
        )
    }

    //
    // SUBWORKFLOW: phuEGO networks and the analyses that read them (scripts 05, 06 and 10)
    //
    if (analysis == 'full') {
        // the conditions of the figures: --condition_order, or the reference first and the rest in
        // the samplesheet's order
        def ch_cond_order = condition_order
            ? channel.value(condition_order)
            : ch_samplesheet
                .map { meta, _h5ad -> meta.id }
                .toList()
                .map { ids -> [ reference_condition ] + ids.unique(false).findAll { id -> id != reference_condition } }

        PHUEGO_NETWORKS(
            CELL2ORGANOID_SEEDNODES.out.seeds,
            CCC_RECEPTOR_ACTIVITY.out.highconf,
            ch_lr_db,
            ch_samplesheet,
            ch_cond_order,
            support_dir,
            phuego_semsim,
            file(uniprot_map, checkIfExists: true),
            file(reactome_gmt, checkIfExists: true),
            file(reactome_relation, checkIfExists: true),
            reference_condition,
            ccc_targets,
        )

        //
        // MODULE: the final networks and interactions mapped onto the Visium slides (end, both)
        //
        if (has_spatial && spatial_mode in [ 'end', 'both' ]) {
            def ch_mode_networks = PHUEGO_NETWORKS.out.networks
                .map { _meta, mode, dirs -> [ mode, dirs ] }
                .groupTuple()
                .map { mode, dirs -> [ mode, dirs.flatten() ] }
            def ch_mode_edges = PHUEGO_NETWORKS.out.ccc_phuego
                .map { meta, mode, dir -> [ mode, meta.id, dir ] }
                .groupTuple()
            def ch_slides = ch_spatial
                .map { meta, slide_ids, visium -> [ meta.id, slide_ids, visium instanceof List ? visium : [visium] ] }
                .toList()
                .map { conds ->
                    def rows  = conds.collectMany { cond, ids, files -> [ ids, files ].transpose().collect { id, f -> [ cond, id, f.name ] } }
                    def files = conds.collectMany { _cond, _ids, files -> files }
                    [ rows, files ]
                }

            CELL2ORGANOID_SPATIALNETWORK(
                ch_mode_networks.join(ch_mode_edges),
                ch_slides,
                ch_lr_db,
            )
        }
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'nf_cell2organoid_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'nf-cell2organoid'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:
    seeds          = CELL2ORGANOID_SEEDNODES.out.seeds                                       // channel: [ val(meta), val(mode), path(csv) ]
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                                                     // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
