process PHUEGO {
    tag "${meta.run ?: meta.id}"
    label 'process_single'
    label 'process_long'

    // phuEGO 2.0.0 is vendored in resources/usr/bin until it is on PyPI; the environment and the
    // containers are those of the phuego2 module (same dependencies)
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/de/dec2c9507fe75df4fc11e61598d6804ba2bbbe2d9a047b5ae3573faf759a211b/data'
        : 'community.wave.seqera.io/library/click_leidenalg_numpy_pandas_pruned:c2c81514edc4bc94'}"

    input:
    // meta.run: the results' path under phuego/ (default meta.id); layers: [] when not given
    tuple val(meta), path(seeds), path(layers)
    path support_dir

    output:
    tuple val(meta), path("phuego/${meta.run ?: meta.id}"), emit: network, optional: true
    tuple val(meta), path("prep/${meta.run ?: meta.id}")  , emit: prep
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('phuego'), eval("phuego --version | sed 's/.*version //'"), topic: versions, emit: versions_phuego

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def semsim   = task.ext.semsim ?: 'resnikbma'
    def division = task.ext.layer_division ?: 'sc'
    def run      = meta.run ?: meta.id
    def layer_in = layers ? "--layers ${layers}" : ''
    """
    # pinned thread pools and hash seed, as for the phuego2 module, so the seeded steps repeat
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \\
        VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONHASHSEED=0

    prepare_seed_list.py --seeds ${seeds} ${layer_in} --support ${support_dir} --semsim ${semsim} --out prep/${run}

    # a layer file (given, or written from a step 07b seed CSV) replaces the preset's division
    if [[ -f prep/${run}/layers.txt ]]; then
        layer_args="-ld custom -ldpath prep/${run}/layers.txt"
    else
        layer_args="-ld ${division}"
    fi

    # phuEGO moves files around inside its result folder, so the preparation files stay outside it
    if [[ ! -f prep/${run}/skipped.txt ]]; then
        phuego main \\
            -i prep/${run}/seeds.txt \\
            -sf prep/${run}/support_shadow/ \\
            -rf phuego/${run} \\
            -ss ${semsim} \\
            \${layer_args} \\
            ${args}
    fi

    # the shadow folder only links into the support data; it is not an output
    rm -rf prep/${run}/support_shadow
    """

    stub:
    def run = meta.run ?: meta.id
    """
    mkdir -p prep/${run} phuego/${run}/increased/KDE_optimal/networks
    touch prep/${run}/seeds.txt prep/${run}/dropped.txt prep/${run}/seed_summary.tsv
    touch phuego/${run}/rwr_scores.txt phuego/${run}/optimization_results.txt
    touch phuego/${run}/increased/KDE_optimal/networks/module_net_nodes_attribute.csv
    touch phuego/${run}/increased/KDE_optimal/networks/module_net_edgelist.csv
    """
}
