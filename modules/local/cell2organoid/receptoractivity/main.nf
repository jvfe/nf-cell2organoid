process CELL2ORGANOID_RECEPTORACTIVITY {
    tag "${meta.id}:${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c0/c0c9da603bca0004b1fe265329bb090caceb32e818bd6956d79a6f7fb3e1ca6a/data'
        : 'community.wave.seqera.io/library/numpy_pandas_python:9d2cbb12a2cbabfa'}"

    input:
    tuple val(meta), val(mode), path(cci)

    output:
    tuple val(meta), val(mode), path("${meta.id}/${mode}")                                                     , emit: rec_dir
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pandas'), eval("python3 -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    01.01_receptors_activity.py \\
        --cci ${cci} \\
        --out_base . \\
        --condition ${meta.id} \\
        --mode ${mode} \\
        --abundance_mode ${mode} \\
        ${args}
    """

    stub:
    """
    mkdir -p ${meta.id}/${mode}
    touch ${meta.id}/${mode}/${meta.id}__stub__receptor_activity_from_CCI__TOP30.csv
    touch ${meta.id}/${mode}/${meta.id}__stub__receptor_activity_from_CCI__FULL.csv
    """
}
