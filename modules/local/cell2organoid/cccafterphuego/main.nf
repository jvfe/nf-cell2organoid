process CELL2ORGANOID_CCCAFTERPHUEGO {
    tag "${meta.id}:${mode}${target ? ":" + target : ""}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f6e622f68ce521e1fc5a8d13db0e026ebc401ce632c5a53b9af8d6528584894a/data'
        : 'community.wave.seqera.io/library/gseapy_matplotlib_networkx_numpy_pruned:770b618478058bc4'}"

    input:
    tuple val(meta), val(mode), path(cci), path(networks, stageAs: 'networks/*'), val(target)
    path lr_db

    output:
    tuple val(meta), val(mode), val(target), path("ccc/${mode}/${meta.id}_CCC_no_spatial/custom_layers_top20_receptors"), emit: results
    tuple val(meta), val(mode), val(target), path("ccc/${mode}/${meta.id}_CCC_no_spatial/custom_layers_top20_receptors/allLR/*__edges.csv"), emit: edges, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'")                 , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pandas'), eval("python3 -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    // empty: script 06 picks the cardiomyocyte-like label
    def target_arg = target ? "--target-override ${target}" : ''
    def complex_rule = task.ext.complex_rule ?: 'exact'
    """
    # script 06 walks <root>/<condition>/<scope>/<run>/increased/<kde>/networks and writes next to the
    # CCI file, so both trees are rebuilt here as real folders (pathlib does not descend directory links)
    mkdir -p ccc/${mode}/${meta.id}_CCC_no_spatial phuego/${meta.id}/${mode}
    ln -s \$(readlink -f ${cci}) ccc/${mode}/${meta.id}_CCC_no_spatial/${cci.name}
    for run in networks/*; do
        cp -rs \$(readlink -f \$run) phuego/${meta.id}/${mode}/
    done

    export MPLBACKEND=Agg
    # multi-subunit ligands and receptors: exact, all or any (read from the environment by the script)
    export COMPLEX_RULE=${complex_rule}
    06_CCC_after_phuego.py \\
        --results-dir ccc \\
        --phuego-root phuego \\
        --lr-db ${lr_db} \\
        --modes ${mode} \\
        --keep-file ${cci.name} \\
        --conditions ${meta.id} \\
        --out-subdir custom_layers_top20_receptors \\
        ${target_arg} \\
        ${args}

    # the script catches every error into ERROR.txt and still exits 0
    if [[ -f ccc/${mode}/${meta.id}_CCC_no_spatial/custom_layers_top20_receptors/ERROR.txt ]]; then
        cat ccc/${mode}/${meta.id}_CCC_no_spatial/custom_layers_top20_receptors/ERROR.txt >&2
        exit 1
    fi
    """

    stub:
    """
    mkdir -p ccc/${mode}/${meta.id}_CCC_no_spatial/custom_layers_top20_receptors/allLR ccc/${mode}/${meta.id}_CCC_no_spatial/custom_layers_top20_receptors/secretedLigand
    touch ccc/${mode}/${meta.id}_CCC_no_spatial/custom_layers_top20_receptors/allLR/stub_${mode}_CCI__edges.csv
    """
}
