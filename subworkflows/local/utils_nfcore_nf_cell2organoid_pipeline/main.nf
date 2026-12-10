//
// Subworkflow with functionality specific to the jvfe/nf-cell2organoid pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        true  // cast CLI strings to the schema types (Nextflow 26 passes CLI params as strings)
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // The route: the h5ads of --input (the full analysis, or the seed steps and phuEGO with
    // --analysis phuego) or the seed lists of --seeds (phuEGO alone); each needs its own inputs,
    // so they are checked here instead of in the schema
    //
    if (params.input && params.seeds) {
        error("--input (h5ads) and --seeds (seed lists) are two different runs; give one of them")
    }
    if (!params.input && !params.seeds) {
        error("Give --input, a samplesheet of h5ads, or --seeds, a samplesheet of seed lists for phuEGO alone")
    }
    if (params.input) {
        if (!params.collectri) {
            error("--collectri is required with --input (the TF activity of the seed steps)")
        }
        if (params.analysis == 'full' && !params.reference_condition) {
            error("--reference_condition is required for the full analysis (or use --analysis phuego for the seed steps and phuEGO only)")
        }
        if (params.analysis == 'phuego' && params.spatial_mode != 'none') {
            error("--spatial_mode ${params.spatial_mode} needs the full analysis; --analysis phuego runs the seed steps and phuEGO only")
        }
        if (params.phuego_preset != 'sc') {
            error("--phuego_preset ${params.phuego_preset} is for --seeds runs; seeds built from h5ads always use the 'sc' preset")
        }
    }
    if (params.seeds && params.spatial_input) {
        log.warn("--spatial_input is ignored with --seeds: a phuEGO-only run reads no slides")
    }

    //
    // The spatial inputs are checked up front, not after hours of scoring (the schema requires the
    // phuEGO references)
    //
    if (!params.seeds && params.spatial_mode != 'none' && !params.spatial_input) {
        error("--spatial_mode ${params.spatial_mode} needs the Visium slides of --spatial_input")
    }
    if (!params.seeds && params.spatial_input && params.spatial_mode == 'none') {
        log.warn("--spatial_input is given but --spatial_mode is 'none', so the slides are not used")
    }

    //
    // Create channel from input file provided through params.input
    //

    // h5ad paths may be absolute, URLs, or relative to the samplesheet's own folder
    def samplesheet_dir = input ? file(input).parent : null
    def input_rows = input ? samplesheetToList(input, "${projectDir}/assets/schema_input.json") : []
    def spatial_rows = params.spatial_input && !params.seeds
        ? samplesheetToList(params.spatial_input, "${projectDir}/assets/schema_spatial_input.json")
        : []

    //
    // The reference must be a condition of the samplesheet: otherwise the run would only stop
    // after phuEGO, when the comparison looks for its networks
    //
    if (params.input && params.analysis == 'full') {
        def conditions = input_rows.collect { row -> row[0].id }.unique()
        if (!(params.reference_condition in conditions)) {
            error("--reference_condition '${params.reference_condition}' is not a condition of --input; conditions: ${conditions.join(', ')}")
        }
        // step 10 draws the conditions in this order, so it must name each of them once
        if (params.condition_order) {
            def order = params.condition_order.toString().tokenize(',')*.trim()
            if (order.size() != order.unique(false).size() || order.toSet() != conditions.toSet()) {
                error("--condition_order '${params.condition_order}' must list every condition of --input once; conditions: ${conditions.join(', ')}")
            }
        }
        if (params.enrich_floor_conditions) {
            def floor = params.enrich_floor_conditions.toString().tokenize(',')*.trim()
            if (floor.size() != 2 || floor[0] == floor[1] || !conditions.containsAll(floor)) {
                error("--enrich_floor_conditions '${params.enrich_floor_conditions}' must name two different conditions of --input; conditions: ${conditions.join(', ')}")
            }
        }
    }

    //
    // Conditions and slides must pair up: the spatial steps join on the condition, so a
    // condition without slides would drop out of in_loop and both runs, and slides of an
    // unknown condition would be ignored, both without a message
    //
    if (!params.seeds && params.spatial_input && params.spatial_mode != 'none') {
        def conditions       = input_rows.collect { row -> row[0].id }.unique()
        def slide_conditions = spatial_rows.collect { row -> row[0].id }.unique()
        def unknown = slide_conditions - conditions
        if (unknown) {
            error("--spatial_input has slides for conditions that are not in --input: ${unknown.join(', ')}")
        }
        def without = conditions - slide_conditions
        if (without && params.spatial_mode in [ 'in_loop', 'both' ]) {
            error("--spatial_mode ${params.spatial_mode} scores every condition with its slides, but these conditions have none in --spatial_input: ${without.join(', ')}. Add their slides, or use --spatial_mode end")
        }
        if (without) {
            log.warn("Conditions without slides in --spatial_input are not mapped onto the tissue: ${without.join(', ')}")
        }
    }

    channel
        .fromList(input_rows)
        .map { meta, h5ad ->
            def h5ad_path = file(h5ad)
            if (!h5ad_path.exists() && samplesheet_dir) {
                h5ad_path = samplesheet_dir.resolve(h5ad.toString())
            }
            if (!h5ad_path.exists()) {
                error("Samplesheet entry '${meta.id}': h5ad file not found: ${h5ad}")
            }
            [ meta, h5ad_path ]
        }
        .set { ch_samplesheet }

    //
    // Create channel from the seed lists of params.seeds (paths as for the h5ads)
    //
    def ch_seed_lists = channel.empty()
    if (params.seeds) {
        def seeds_dir = file(params.seeds).parent
        ch_seed_lists = channel
            .fromList(samplesheetToList(params.seeds, "${projectDir}/assets/schema_seeds.json"))
            .map { meta, seeds, layers ->
                [ meta, seedsheetFile(meta.id, seeds, seeds_dir), layers ? seedsheetFile(meta.id, layers, seeds_dir) : [] ]
            }
    }

    //
    // Create channel from optional spatial input file provided through params.spatial_input
    //
    def ch_spatial_samplesheet = channel.empty()
    if (params.spatial_input && !params.seeds) {
        def spatial_dir = file(params.spatial_input).parent
        ch_spatial_samplesheet = channel
            .fromList(spatial_rows)
            .map { meta, visium_h5ad ->
                def vis_path = file(visium_h5ad)
                if (!vis_path.exists() && spatial_dir) {
                    vis_path = spatial_dir.resolve(visium_h5ad.toString())
                }
                if (!vis_path.exists()) {
                    error("Spatial samplesheet entry '${meta.id}' / '${meta.slide_id}': file not found: ${visium_h5ad}")
                }
                [ [ id: meta.id ], meta.slide_id, vis_path ]
            }
            .groupTuple(by: 0)
    }

    emit:
    samplesheet         = ch_samplesheet
    spatial_samplesheet = ch_spatial_samplesheet
    seed_lists          = ch_seed_lists
    versions            = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.getVal(),
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

//
// A file of the seeds samplesheet: absolute, a URL, or relative to the samplesheet's folder
//
def seedsheetFile(id, value, sheet_dir) {
    def f = file(value)
    if (!f.exists() && sheet_dir) {
        f = sheet_dir.resolve(value.toString())
    }
    if (!f.exists()) {
        error("Seeds samplesheet entry '${id}': file not found: ${value}")
    }
    return f
}
