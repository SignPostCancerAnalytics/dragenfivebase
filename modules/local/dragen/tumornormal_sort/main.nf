process DRAGEN_TUMORNORMAL_SORT {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(results), path(usage)

    output:
    tuple val(meta), path("${meta.tumor}/*")  , emit: tumor
    tuple val(meta), path("${meta.normal}/*") , emit: normal
    tuple val(meta), path("${meta.id}/*")     , emit: pair
    tuple val(meta), path("${meta.tumor}/${meta.tumor}.methyl_metrics.csv"), path("${meta.normal}/${meta.normal}.methyl_metrics.csv"), emit: methyl_metrics
    tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/Python //"'), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    // A pair without a usage file fails here, in an unmetered task, so the DRAGEN task
    // stays cached and other DRAGEN tasks finish
    """
    if [ -z "${usage}" ]; then
        echo "ERROR: ${meta.id}: DRAGEN wrote results but no usage file (Software_run_*_usage.txt). The pair was not sorted; its results are in the DRAGEN task's work directory." >&2
        exit 1
    fi

    sort_tumor_normal.py \\
        --prefix ${meta.id} \\
        --tumor ${meta.tumor} \\
        --normal ${meta.normal} \\
        ${results} ${usage}
    """

    stub:
    """
    mkdir -p ${meta.tumor} ${meta.normal} ${meta.id}
    touch ${meta.tumor}/${meta.tumor}.methyl_metrics.csv ${meta.normal}/${meta.normal}.methyl_metrics.csv ${meta.id}/${meta.id}.stub
    """
}
