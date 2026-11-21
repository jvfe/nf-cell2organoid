process CELL2ORGANOID_ENRICHBANDS {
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
    tuple val(mode), path("enrichment_bands/tables") , emit: tables
    tuple val(mode), path("enrichment_bands/figures"), emit: figures
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                         , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('matplotlib'), eval("python3 -c 'import matplotlib; print(matplotlib.__version__)'"), topic: versions, emit: versions_matplotlib

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''
    def cond_order = conditions.findAll { cond -> cond != reference }.join(' ')
    """
    # step 11 writes one KDE folder per run: <tables>/<mode>/<kde>/Reactome/<cell type>/
    root=\$(ls -d tables_in/${mode}/*/Reactome)

    export MPLBACKEND=Agg
    12_enrichment_organise_heatmaps.py \\
        --root \$root \\
        --baseline ${reference} \\
        --out-dir enrichment_bands/tables \\
        --fig-dir enrichment_bands/figures \\
        --cond-order ${cond_order} \\
        --plot \\
        ${args}
    """

    stub:
    """
    mkdir -p enrichment_bands/tables enrichment_bands/figures
    """
}
