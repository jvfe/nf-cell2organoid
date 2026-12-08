process CELL2ORGANOID_PHUEGO {
    tag "${meta.id}:${mode}:${seed_csv.baseName.split('_seed_nodes')[0]}"
    label 'process_single'
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/20/203a9759dfdcaf80765df964bd5f5c77f81aec56085928f99d835d2231e12265/data'
        : 'community.wave.seqera.io/library/click_leidenalg_numpy_pandas_pruned:e2bf5fa62175cbf1'}"

    input:
    tuple val(meta), val(mode), path(seed_csv)
    path support_dir

    output:
    // laid out as <condition>/<mode>/<seed file stem>/, the tree scripts 06 and 09 walk
    tuple val(meta), val(mode), path("phuego/${meta.id}/${mode}/${seed_csv.baseName}"), emit: network, optional: true
    tuple val(meta), val(mode), path("prep/${seed_csv.baseName}")                    , emit: prep
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                      , topic: versions, emit: versions_python
    // the vendored package's own --version still prints 2.0.0, so the version is stated here
    tuple val("${task.process}"), val('phuego2'), val('2.0.1')                                                    , topic: versions, emit: versions_phuego2

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def experiment = seed_csv.baseName
    """
    # the SLURM driver pinned every thread pool and the hash seed so the seeded NMF is reproducible
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
        VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONHASHSEED=0

    05_prepare_phuego_input.sh ${seed_csv} ${support_dir} prep/${experiment}

    # phuEGO moves files around inside its result folder, so the preparation files stay outside it
    if [[ ! -f prep/${experiment}/skipped.txt ]]; then
        phuego2 main \\
            -i prep/${experiment}/${experiment}__resnikbma_supported.txt \\
            -sf prep/${experiment}/support_shadow \\
            -rf phuego/${meta.id}/${mode}/${experiment} \\
            -ld custom \\
            -ldpath prep/${experiment}/layer_definition_supported.txt \\
            ${args}
    fi

    # the shadow folder only links into the support data; it is not an output
    rm -rf prep/${experiment}/support_shadow
    """

    stub:
    def experiment = seed_csv.baseName
    """
    mkdir -p prep/${experiment} phuego/${meta.id}/${mode}/${experiment}/increased/KDE_0.7/networks
    touch prep/${experiment}/layer_definition_supported.txt
    touch phuego/${meta.id}/${mode}/${experiment}/rwr_scores.txt
    touch phuego/${meta.id}/${mode}/${experiment}/increased/KDE_0.7/networks/module_net_nodes_attribute.csv
    touch phuego/${meta.id}/${mode}/${experiment}/increased/KDE_0.7/networks/module_net_edgelist.csv
    """
}
