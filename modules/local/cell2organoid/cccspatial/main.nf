process CELL2ORGANOID_CCCSPATIAL {
    tag "${meta.id}:${mode}"
    label 'process_high'
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(meta), val(mode), path(h5ad), path(prior_ct), path(support_lr)
    path lr_db

    output:
    tuple val(meta), val(mode), path("${meta.id}_CCC_no_spatial")                                              , emit: ccc_dir
    tuple val(meta), val(mode), path("${meta.id}_CCC_no_spatial/CCI_highconf_*.csv")                           , emit: highconf, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('scanpy'), eval("python3 -c 'import scanpy; print(scanpy.__version__)'"), topic: versions, emit: versions_scanpy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    """
    # single-threaded maths and a fixed hash seed, as in the authors' SLURM driver of script 00
    export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0
    export JOBLIB_TEMP_FOLDER=\${TMPDIR:-\$PWD}
    [ "${h5ad}" = "${meta.id}.h5ad" ] || ln -s ${h5ad} ${meta.id}.h5ad

    check_lognorm.py \\
        --adata ${meta.id}.h5ad \\
        ${args2}

    00_ccc_heart_3.py \\
        --input ${meta.id}.h5ad \\
        --lr-db ${lr_db} \\
        --out-dir . \\
        --jobs ${task.cpus} \\
        --abundance-mode ${mode} \\
        --spatial-prior-ct ${prior_ct} \\
        --spatial-support-lr ${support_lr} \\
        ${args}
    """

    stub:
    """
    mkdir -p ${meta.id}_CCC_no_spatial
    touch ${meta.id}_CCC_no_spatial/original_scores_no_spatial.csv
    touch ${meta.id}_CCC_no_spatial/CCI_highconf_permNorm_q_0.01__rankpct_0.0.csv
    """
}
