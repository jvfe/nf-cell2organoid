process CELL2ORGANOID_NETWORKENRICH {
    tag "${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(mode), val(conditions), path(networks, stageAs: 'networks/*')   // conditions in the order of the figures
    path detection, stageAs: 'detection/*'                                    // detection_<condition>.tsv.gz of every condition
    path uniprot_map
    path reactome_gmt
    path reactome_relation
    path ppi                                                                  // the support folder's <semsim>_raw.txt
    val reference

    output:
    // the mode folder rather than network_enrichment/ as a whole: one task per mode, and a published
    // folder of the second mode would replace the first's
    tuple val(mode), path("network_enrichment/${mode}")                                                                   , emit: results
    tuple val(mode), path("network_enrichment/${mode}/all_cell_types_network_pathway_rows.tsv")                           , emit: rows, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                            , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('matplotlib'), eval("python3 -c 'import matplotlib; print(matplotlib.__version__)'"), topic: versions, emit: versions_matplotlib

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    # step 10 walks <root>/<condition>/<mode>/<run>/ and takes the cell type from the run name
    # (<cell type>_seed_nodes__<condition>__<mode>) up to '_seed_nodes'
    for run in networks/*; do
        name=\$(basename \$run)
        stem=\${name%__*}
        cond=\${stem##*__}
        mkdir -p net/\$cond/${mode}
        ln -s \$(readlink -f \$run) net/\$cond/${mode}/\$name
    done

    export MPLBACKEND=Agg
    10_network_enrichment.py \\
        --net-root net \\
        --mode ${mode} \\
        --conditions ${conditions.join(' ')} \\
        --reference ${reference} \\
        --gmt ${reactome_gmt} \\
        --relation ${reactome_relation} \\
        --uniprot-map ${uniprot_map} \\
        --ppi ${ppi} \\
        --detection-dir detection \\
        --outdir network_enrichment/${mode} \\
        ${args}
    """

    stub:
    """
    mkdir -p network_enrichment/${mode}
    touch network_enrichment/${mode}/all_cell_types_network_pathway_rows.tsv
    """
}
