process CELL2ORGANOID_ENRICHDIFFPLOTS {
    tag "${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(mode), val(conditions), path(tables, stageAs: 'tables_in/*')   // step 11's <mode> folder, as tables_in/<mode>
    val reference

    output:
    tuple val(mode), path("enrichment_diff_plots/figures"), emit: figures
    tuple val(mode), path("enrichment_diff_plots/tables") , emit: tables
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                         , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('matplotlib'), eval("python3 -c 'import matplotlib; print(matplotlib.__version__)'"), topic: versions, emit: versions_matplotlib

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def diseases = conditions.findAll { cond -> cond != reference }.join(' ')
    """
    # script 11b writes the rows of each plot next to the step 11 tables, so it gets a copy of them
    # rather than the staged links into the upstream task
    mkdir -p enrichment_diff_plots
    cp -rL tables_in enrichment_diff_plots/tables
    # the FDR cutoff exactly as step 11 spelled it in its file names (ORxFDR__..._alpha<a>__ALL.csv);
    # -print -quit rather than a pipe into head, which ends find with SIGPIPE under pipefail
    f=\$(find enrichment_diff_plots/tables -name 'ORxFDR__*__ALL.csv' -print -quit)
    alpha=\${f##*__alpha}
    alpha=\${alpha%__ALL.csv}

    export MPLBACKEND=Agg
    11b_enrichment_plots_vs_reference.py \\
        --tab_root enrichment_diff_plots/tables \\
        --fig_dir enrichment_diff_plots/figures \\
        --baseline ${reference} \\
        --diseases ${diseases} \\
        --scope ${mode} \\
        --libs Reactome GO_BP BioPlanet \\
        --alpha \$alpha \\
        ${args}
    """

    stub:
    """
    mkdir -p enrichment_diff_plots/figures enrichment_diff_plots/tables
    """
}
