process CELL2ORGANOID_SPATIALNETWORK {
    tag "${mode}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(mode), path(networks, stageAs: 'networks/*'), val(edge_conditions), path(edge_dirs, stageAs: 'edges??/*')
    tuple val(slide_rows), path(visium, stageAs: 'slides/*')
    path lr_db

    output:
    tuple val(mode), path("spatial_network/${mode}")                                         , emit: results
    tuple val(mode), path("spatial_network/${mode}/interaction_support.csv")                 , emit: interactions
    tuple val(mode), path("spatial_network/${mode}/module_localisation.csv")                 , emit: localisation
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                   , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('anndata'), eval("python3 -c 'import anndata; print(anndata.__version__)'"), topic: versions, emit: versions_anndata

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // script 06 result folder per condition, in the order of the condition list
    def edge_list  = edge_dirs instanceof List ? edge_dirs : [edge_dirs]
    def link_edges = [edge_conditions, edge_list].transpose().collect { cond, dir -> "ln -s \$(readlink -f ${dir}) edges/${cond}" }.join('\n    ')
    def slide_csv  = (['condition,slide_id,visium_h5ad'] + slide_rows.collect { row -> "${row[0]},${row[1]},slides/${row[2]}" }).join('\\n')
    """
    # the phuEGO run folders are named <cell type>_..._seed_nodes_...__<condition>__<mode>
    for run in networks/*; do
        name=\$(basename \$run)
        stem=\${name%__*}
        cond=\${stem##*__}
        mkdir -p net/\$cond/${mode}
        ln -s \$(readlink -f \$run) net/\$cond/${mode}/\$name
    done
    mkdir -p edges
    ${link_edges}
    printf '${slide_csv}\\n' > slides.csv

    export MPLBACKEND=Agg PYTHONHASHSEED=0 OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus}
    map_networks_to_space.py \\
        --networks-root net \\
        --edges-root edges \\
        --slides slides.csv \\
        --lr-db ${lr_db} \\
        --mode ${mode} \\
        --out-dir spatial_network/${mode} \\
        ${args}
    """

    stub:
    """
    mkdir -p spatial_network/${mode}
    touch spatial_network/${mode}/interaction_support.csv spatial_network/${mode}/module_localisation.csv
    """
}
