process CELL2ORGANOID_TFACTIVITY {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/70/708123b2b485058a3ba11afeacdcdbad415a5c2b3654dd65359c5c546285e81e/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_decoupler-py_h5py_pruned:e92ec96c02b83407'}"

    input:
    tuple val(meta), path(h5ad)
    path collectri

    output:
    tuple val(meta), path("${meta.id}")                                                                                 , emit: tf_dir
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                          , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('decoupler'), eval("python3 -c 'import decoupler; print(decoupler.__version__)'"), topic: versions, emit: versions_decoupler

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    # single-threaded maths: threaded BLAS sums in a varying order and changes the last digits
    export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

    02_tf_activity.py \\
        --adata ${h5ad} \\
        --tf-dir ${meta.id} \\
        --collectri-csv ${collectri} \\
        ${args}
    """

    stub:
    """
    mkdir -p ${meta.id}
    touch ${meta.id}/TF_activity_by_celltype.csv
    touch ${meta.id}/stub_TF_activity_top20.csv
    """
}
