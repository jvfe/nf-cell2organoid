process CELL2ORGANOID_ENRICHREFERENCE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(meta), path(networks, stageAs: 'networks/*')
    path support_dir
    path uniprot_map
    path reactome_gmt, stageAs: 'gmt_in/reactome/*'
    path gobp_gmt, stageAs: 'gmt_in/gobp/*'
    path bioplanet_gmt, stageAs: 'gmt_in/bioplanet/*'

    output:
    tuple val(meta), path("enrichment/tables") , emit: tables
    tuple val(meta), path("enrichment/figures"), emit: figures
    tuple val(meta), path("enrichment/universe/*.txt"), emit: universe
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('gseapy'), eval("python3 -c 'import gseapy; print(gseapy.__version__)'"), topic: versions, emit: versions_gseapy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    # script 09 walks <root>/<condition>/<scope>/<run>/increased/<kde>/networks; the run folders are
    # named <cell type>_..._seed_nodes_...__<condition>__<mode>, and pathlib does not descend
    # directory links, so the tree is rebuilt here as real folders
    for run in networks/*; do
        name=\$(basename \$run)
        mode=\${name##*__}
        mkdir -p net/${meta.id}/\$mode
        cp -rs \$(readlink -f \$run) net/${meta.id}/\$mode/
    done
    modes=\$(ls net/${meta.id})

    # local GMT files keep gseapy off the network: get_library reads a path only when it ends in .gmt
    mkdir -p gmt enrichment/universe
    ln -s \$(readlink -f ${reactome_gmt}) gmt/reactome.gmt
    ln -s \$(readlink -f ${gobp_gmt}) gmt/gobp.gmt
    ln -s \$(readlink -f ${bioplanet_gmt}) gmt/bioplanet.gmt

    export MPLBACKEND=Agg PYTHONHASHSEED=0
    09_summarize_enrichr_NH.py \\
        --old_net_dir /dev/null \\
        --new_net_dir net \\
        --out_dir enrichment/tables \\
        --fig_dir enrichment/figures \\
        --support_dir ${support_dir} \\
        --uniprot_map ${uniprot_map} \\
        --universe_cache_prefix enrichment/universe/support_resnikbma \\
        --baseline ${meta.id} \\
        --scopes \$modes \\
        --reactome_lib gmt/reactome.gmt \\
        --gobp_lib gmt/gobp.gmt \\
        --bioplanet_lib gmt/bioplanet.gmt \\
        ${args}
    """

    stub:
    """
    mkdir -p enrichment/tables enrichment/figures enrichment/universe
    touch enrichment/tables/decision_summary__NH_only.csv
    touch enrichment/universe/support_resnikbma_genes.txt enrichment/universe/support_resnikbma_proteins.txt
    """
}
