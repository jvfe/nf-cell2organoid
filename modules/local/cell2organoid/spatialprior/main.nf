process CELL2ORGANOID_SPATIALPRIOR {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(meta), path(sc_h5ad), val(slide_ids), path(visium_h5ads)
    path lr_db

    output:
    tuple val(meta), path("${meta.id}_spatial_prior_ct.csv")          , emit: prior_ct
    tuple val(meta), path("${meta.id}_spatial_support_lr.csv")        , emit: support_lr
    tuple val(meta), path("${meta.id}_spatial_per_slide_summary.csv") , emit: summary
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('anndata'), eval("python3 -c 'import anndata; print(anndata.__version__)'"), topic: versions, emit: versions_anndata

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def slides_str = slide_ids instanceof List ? slide_ids.join(' ') : slide_ids.toString()
    """
    export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0

    compute_spatial_prior.py \\
        --visium-h5ads ${visium_h5ads} \\
        --slide-ids ${slides_str} \\
        --condition ${meta.id} \\
        --sc-h5ad ${sc_h5ad} \\
        --lr-db ${lr_db} \\
        --out-dir . \\
        ${args}
    """

    stub:
    """
    touch ${meta.id}_spatial_prior_ct.csv
    touch ${meta.id}_spatial_support_lr.csv
    touch ${meta.id}_spatial_per_slide_summary.csv
    """
}
