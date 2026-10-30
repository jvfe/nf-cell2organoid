process CELL2ORGANOID_RECEPTORTARGETS {
    tag "${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(mode), val(conditions), path(results, stageAs: 'results??/*'), path(networks, stageAs: 'networks/*')
    val reference

    output:
    tuple val(mode), path("targets/tables") , emit: tables
    tuple val(mode), path("targets/figures"), emit: figures
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                     , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('networkx'), eval("python3 -c 'import networkx; print(networkx.__version__)'"), topic: versions, emit: versions_networkx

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

    # script 13 walks <root>/<condition>/<scope>/<run>/increased/<kde>/networks; the run folders are
    # named <cell type>_..._seed_nodes_...__<condition>__<mode>, and pathlib does not descend
    # directory links, so the tree is rebuilt here as real folders
    for run in networks/*; do
        name=\$(basename \$run)
        rest=\${name%__*}
        cond=\${rest##*__}
        mkdir -p net/\$cond/${mode}
        cp -rs \$(readlink -f \$run) net/\$cond/${mode}/
    done

    # fixed hash seed, as in the authors' SLURM driver of script 13
    export MPLBACKEND=Agg PYTHONHASHSEED=0
    13_ccc_guided_receptor_module_targets.py \\
        --net_dir net \\
        --ccc_results ccc \\
        --ccc_mode ${mode} \\
        --ccc_subdir custom_layers_top20_receptors \\
        ${folders} \\
        --out_dir targets/tables \\
        --fig_dir targets/figures \\
        --conditions ${conditions.join(' ')} \\
        --reference ${reference} \\
        --scopes ${mode} \\
        ${args}
    """

    stub:
    """
    mkdir -p targets/tables targets/figures
    touch targets/tables/ccc_guided_module_gate_targets_consensus.csv
    touch targets/tables/disease_enriched_receptors_all_contexts.csv
    """
}
