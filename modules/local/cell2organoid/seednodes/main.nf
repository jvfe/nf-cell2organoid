process CELL2ORGANOID_SEEDNODES {
    tag "${meta.id}:${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(meta), val(mode), path(deg_dir, stageAs: 'degs'), path(rec_dir, stageAs: 'rec'), path(tf_dir, stageAs: 'tf')
    path lr_db
    path uniprot_map
    path support_dir    // phuEGO support folder, or [] when the run stops at the seeds

    output:
    tuple val(meta), val(mode), path("seeds/${meta.id}/${mode}")                                               , emit: seed_dir
    tuple val(meta), val(mode), path("seeds/${meta.id}/${mode}/*_seed_nodes_phuego_activity_cci__*.csv")       , emit: seeds
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pandas'), eval("python3 -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}__${mode}"
    // with the support folder every layer is counted over the proteins phuEGO can use
    def support = support_dir ? "--support-dir ${support_dir}" : ''
    """
    07b_seed_nodes_simple.py \\
        --deg-dir degs \\
        --rec-dir rec \\
        --tf-dir tf \\
        --out-dir seeds/${meta.id}/${mode} \\
        --uniprot-map ${uniprot_map} \\
        --lr-db ${lr_db} \\
        --prefix ${meta.id} \\
        --run-tag ${prefix} \\
        ${support} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}__${mode}"
    """
    mkdir -p seeds/${meta.id}/${mode}
    touch seeds/${meta.id}/${mode}/stub_no_ST_seed_nodes_phuego_activity_cci__${prefix}.csv
    touch seeds/${meta.id}/${mode}/stub_no_ST_seed_nodes_phuego_activity_cci__${prefix}.txt
    touch seeds/${meta.id}/${mode}/seed_summary__${prefix}.tsv
    """
}
