process CELL2ORGANOID_SPATIALCCC {
    tag "${meta.id}:${mode}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/62/62397ba94b65a9e47eb324d653374ffc37c1c809b719799cbff40bc6ef1243c2/data'
        : 'community.wave.seqera.io/library/gseapy_anndata_h5py_joblib_pruned:43437fb905cf1804'}"

    input:
    tuple val(meta), val(mode), path(ccc_dir, stageAs: 'ccc_in'), path(prior_ct), path(support_lr)

    output:
    tuple val(meta), val(mode), path("${meta.id}_CCC_no_spatial")                                    , emit: ccc_dir
    tuple val(meta), val(mode), path("${meta.id}_CCC_no_spatial/CCI_highconf_*.csv")                 , emit: highconf, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")       , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pandas'), eval("python3 -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    apply_spatial_ccc.py \\
        --ccc-dir ccc_in \\
        --out-dir ${meta.id}_CCC_no_spatial \\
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
