process CELL2ORGANOID_CHECKSPATIAL {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(meta), path(sc_h5ad), val(slide_ids), path(visium_h5ads)

    output:
    tuple val(meta), path("${meta.id}_spatial_check.csv")                                                        , emit: report
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                   , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('anndata'), eval("python3 -c 'import anndata; print(anndata.__version__)'"), topic: versions, emit: versions_anndata

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def slides_str = [slide_ids].flatten().join(' ')
    """
    export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

    check_spatial.py \\
        --condition ${meta.id} \\
        --sc-h5ad ${sc_h5ad} \\
        --visium-h5ads ${visium_h5ads} \\
        --slide-ids ${slides_str} \\
        --out ${meta.id}_spatial_check.csv \\
        ${args}
    """

    stub:
    """
    touch ${meta.id}_spatial_check.csv
    """
}
