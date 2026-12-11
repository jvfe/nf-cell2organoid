process CELL2ORGANOID_DETECTION {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(meta), path(h5ad)

    output:
    tuple val(meta), path("detection_${meta.id}.tsv.gz")                                                              , emit: table
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                         , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('anndata'), eval("python3 -c 'import anndata; print(anndata.__version__)'")      , topic: versions, emit: versions_anndata

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    detection_by_celltype.py \\
        --adata ${h5ad} \\
        --out detection_${meta.id}.tsv.gz \\
        ${args}
    """

    stub:
    """
    echo "" | gzip > detection_${meta.id}.tsv.gz
    """
}
