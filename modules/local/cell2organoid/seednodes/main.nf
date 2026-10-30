process CELL2ORGANOID_SEEDNODES {
    tag "${meta.id}:${mode}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(meta), val(mode), path(h5ad), path(deg_dir, stageAs: 'degs'), path(rec_dir, stageAs: 'rec'), path(tf_dir, stageAs: 'tf')
    path lr_db
    path uniprot_map
    path reactome_gmt
    val  reactome_lib

    output:
    tuple val(meta), val(mode), path("seeds/${meta.id}/${mode}")                                               , emit: seed_dir
    tuple val(meta), val(mode), path("seeds/${meta.id}/${mode}/*_seed_nodes_phuego_activity_cci__*.csv")       , emit: seeds
    tuple val(meta), val(mode), path("pathways/*")                                                             , emit: pathways, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('gseapy'), eval("python3 -c 'import gseapy; print(gseapy.__version__)'"), topic: versions, emit: versions_gseapy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}__${mode}"
    """
    # script 04 looks the Reactome library up in the gseapy cache of the home directory;
    # a task-local home holding the staged GMT keeps the task off the network
    mkdir -p .cache/gseapy
    ln -s \$(readlink -f ${reactome_gmt}) .cache/gseapy/Enrichr.${reactome_lib}.gmt
    export HOME=\$PWD
    # fixed hash seed, as in the other Python modules: the gene lists of the Reactome enrichment
    # tables are joined from sets, whose order otherwise changes from run to run
    export PYTHONHASHSEED=0

    04_bp_seed_nodes_rc_activity_top20.py \\
        --adata ${h5ad} \\
        --deg-dir degs \\
        --rec-dir rec \\
        --tf-dir tf \\
        --pth-dir pathways \\
        --out-dir seeds/${meta.id}/${mode} \\
        --uniprot-map ${uniprot_map} \\
        --lr-db ${lr_db} \\
        --prefix ${meta.id} \\
        --run-tag ${prefix} \\
        --reactome-lib ${reactome_lib} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}__${mode}"
    """
    mkdir -p seeds/${meta.id}/${mode} pathways/${prefix}
    touch seeds/${meta.id}/${mode}/stub_no_ST_seed_nodes_phuego_activity_cci__${prefix}.csv
    touch seeds/${meta.id}/${mode}/stub_no_ST_seed_nodes_phuego_activity_cci__${prefix}.txt
    touch seeds/${meta.id}/${mode}/background_universe_stats__${prefix}.csv
    touch pathways/${prefix}/stub.csv
    """
}
