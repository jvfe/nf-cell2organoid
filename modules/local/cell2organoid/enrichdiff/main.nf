process CELL2ORGANOID_ENRICHDIFF {
    tag "${mode}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(mode), val(conditions), path(networks, stageAs: 'networks/*')
    path uniprot_map
    path gene_universe
    path reactome_gmt, stageAs: 'gmt_in/reactome/*'
    path gobp_gmt, stageAs: 'gmt_in/gobp/*'
    path bioplanet_gmt, stageAs: 'gmt_in/bioplanet/*'
    val reference

    output:
    // the mode folder and the summary rather than enrichment_diff/ as a whole: one task per mode, and
    // a published enrichment_diff/ of the second mode would replace the first's (Nextflow publishes
    // a declared folder whole, so files inside it can't be routed apart)
    tuple val(mode), path("enrichment_diff/${mode}")                                                           , emit: tables
    tuple val(mode), path("enrichment_diff/decision_summary__*_vs_diseases_fisher.csv")                        , emit: summary
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('gseapy'), eval("python3 -c 'import gseapy; print(gseapy.__version__)'"), topic: versions, emit: versions_gseapy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def diseases = conditions.findAll { cond -> cond != reference }.join(' ')
    """
    # script 11 walks <root>/<condition>/<scope>/<run>/increased/<kde>/networks and takes the cell
    # type from the run name up to '_seed_nodes'; the runs are named
    # <cell type>_no_ST_seed_nodes_...__<condition>__<mode>, so the links drop the '_no_ST'
    for run in networks/*; do
        name=\$(basename \$run)
        stem=\${name%__*}
        cond=\${stem##*__}
        mkdir -p net/\$cond/${mode}
        ln -s \$(readlink -f \$run) net/\$cond/${mode}/\${name/_no_ST_seed_nodes/_seed_nodes}
    done

    # local GMT files keep gseapy off the network: get_library reads a path only when it ends in .gmt
    mkdir -p gmt
    ln -s \$(readlink -f ${reactome_gmt}) gmt/reactome.gmt
    ln -s \$(readlink -f ${gobp_gmt}) gmt/gobp.gmt
    ln -s \$(readlink -f ${bioplanet_gmt}) gmt/bioplanet.gmt

    11_enrichment_diff_vs_reference.py \\
        --net_dir net \\
        --out_dir enrichment_diff \\
        --uniprot_map ${uniprot_map} \\
        --gene_universe_file ${gene_universe} \\
        --baseline ${reference} \\
        --diseases ${diseases} \\
        --scope ${mode} \\
        --reactome_lib gmt/reactome.gmt \\
        --gobp_lib gmt/gobp.gmt \\
        --bioplanet_lib gmt/bioplanet.gmt \\
        --libs Reactome GO_BP BioPlanet \\
        ${args}
    """

    stub:
    """
    mkdir -p enrichment_diff/${mode}
    touch enrichment_diff/decision_summary__${reference}_vs_diseases_fisher.csv
    """
}
