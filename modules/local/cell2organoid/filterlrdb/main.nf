process CELL2ORGANOID_FILTERLRDB {
    tag "${lr_db.baseName}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c0/c0c9da603bca0004b1fe265329bb090caceb32e818bd6956d79a6f7fb3e1ca6a/data'
        : 'community.wave.seqera.io/library/numpy_pandas_python:9d2cbb12a2cbabfa'}"

    input:
    path lr_db
    path excluded_receptors

    output:
    path "*.filtered.csv"                                                                                      , emit: lr_db
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pandas'), eval("python3 -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${lr_db.baseName}"
    """
    filter_lr_db.py \\
        ${lr_db} \\
        ${excluded_receptors} \\
        ${prefix}.filtered.csv
    """

    stub:
    def prefix = task.ext.prefix ?: "${lr_db.baseName}"
    """
    touch ${prefix}.filtered.csv
    """
}
