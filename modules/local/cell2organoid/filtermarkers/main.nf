process CELL2ORGANOID_FILTERMARKERS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c0/c0c9da603bca0004b1fe265329bb090caceb32e818bd6956d79a6f7fb3e1ca6a/data'
        : 'community.wave.seqera.io/library/numpy_pandas_python:9d2cbb12a2cbabfa'}"

    input:
    tuple val(meta), path(deg_dir, stageAs: 'degs_in')

    output:
    tuple val(meta), path("${meta.id}")                                                                        , emit: deg_dir
    tuple val(meta), path("${meta.id}/filter_summary.csv")                                                     , emit: summary
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pandas'), eval("python3 -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    filter_markers.py \\
        degs_in \\
        ${meta.id}
    """

    stub:
    """
    mkdir -p ${meta.id}
    touch ${meta.id}/stub_DEGs.csv
    touch ${meta.id}/filter_summary.csv
    """
}
