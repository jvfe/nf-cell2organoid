process CELL2ORGANOID_MODULECOUPLING {
    tag "${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(mode), val(conditions), path(results, stageAs: 'results??/*'), path(networks, stageAs: 'networks/*')
    path support_dir
    path uniprot_map
    path universe, stageAs: 'universe/*'
    path reactome_gmt, stageAs: 'gmt_in/reactome/*'
    path gobp_gmt, stageAs: 'gmt_in/gobp/*'
    path bioplanet_gmt, stageAs: 'gmt_in/bioplanet/*'
    val reference

    output:
    tuple val(mode), path("coupling/tables") , emit: tables
    tuple val(mode), path("coupling/figures"), emit: figures
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                     , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('gseapy'), eval("python3 -c 'import gseapy; print(gseapy.__version__)'")    , topic: versions, emit: versions_gseapy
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

    # script 12 walks <root>/<condition>/<scope>/<run>/increased/<kde>/networks; the run folders are
    # named <cell type>_..._seed_nodes_...__<condition>__<mode>, and pathlib does not descend
    # directory links, so the tree is rebuilt here as real folders
    for run in networks/*; do
        name=\$(basename \$run)
        rest=\${name%__*}
        cond=\${rest##*__}
        mkdir -p net/\$cond/${mode}
        cp -rs \$(readlink -f \$run) net/\$cond/${mode}/
    done

    # local GMT files keep gseapy off the network: get_library reads a path only when it ends in .gmt;
    # the gene and protein universe of script 09 saves rescanning the support data
    mkdir -p gmt
    ln -s \$(readlink -f ${reactome_gmt}) gmt/reactome.gmt
    ln -s \$(readlink -f ${gobp_gmt}) gmt/gobp.gmt
    ln -s \$(readlink -f ${bioplanet_gmt}) gmt/bioplanet.gmt
    prefix=\$(ls universe/*_genes.txt | head -1)
    prefix=\${prefix%_genes.txt}

    # fixed hash seed, as in the authors' SLURM driver of script 12
    export MPLBACKEND=Agg PYTHONHASHSEED=0
    12_Downstrean_scnetwork_analysis.py \\
        --net_dir net \\
        --ccc_results ccc \\
        --ccc_subdir custom_layers_top20_receptors \\
        --ccc_mode ${mode} \\
        ${folders} \\
        --out_dir coupling/tables \\
        --fig_dir coupling/figures \\
        --conditions ${conditions.join(' ')} \\
        --reference ${reference} \\
        --scopes ${mode} \\
        --support_dir ${support_dir} \\
        --uniprot_map ${uniprot_map} \\
        --universe_cache_prefix \$prefix \\
        --reactome_lib gmt/reactome.gmt \\
        --gobp_lib gmt/gobp.gmt \\
        --bioplanet_lib gmt/bioplanet.gmt \\
        ${args}
    """

    stub:
    """
    mkdir -p coupling/tables/couple coupling/tables/module_annotation coupling/figures
    touch coupling/tables/couple/receptor_to_module_all_contexts.csv
    touch coupling/tables/module_annotation/module_membership.csv
    """
}
