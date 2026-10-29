process CELL2ORGANOID_CCCPLOTSPARACRINE {
    tag "${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(mode), val(conditions), path(results, stageAs: 'results??/*')
    path proportions
    val reference

    output:
    tuple val(mode), path("figures/${mode}"), emit: figures
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                         , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('matplotlib'), eval("python3 -c 'import matplotlib; print(matplotlib.__version__)'"), topic: versions, emit: versions_matplotlib

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    // one script 06 result folder per condition, in the order of the condition list
    def results_list = results instanceof List ? results : [results]
    def link_tree = [conditions, results_list].transpose().collect { cond, dir ->
        "mkdir -p ccc/${mode}/${cond}_CCC_no_spatial && cp -rs \$(readlink -f ${dir}) ccc/${mode}/${cond}_CCC_no_spatial/"
    }.join('\n    ')
    def folders = conditions.collect { cond -> "--cond-folder ${cond}=${cond}_CCC_no_spatial" }.join(' ')
    """
    ${link_tree}

    export MPLBACKEND=Agg PYTHONHASHSEED=0
    08_CCC_after_phuego_plots_v2_paracrine.py \\
        --results-dir ccc \\
        --figures-dir figures \\
        --modes ${mode} \\
        --conditions ${conditions.join(' ')} \\
        --reference ${reference} \\
        --ccc-subdir custom_layers_top20_receptors \\
        ${folders} \\
        --cell-proportions ${proportions} \\
        ${args}
    """

    stub:
    """
    mkdir -p figures/${mode}
    touch figures/${mode}/stub.pdf
    """
}
