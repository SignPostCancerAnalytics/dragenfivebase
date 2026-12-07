process DRAGEN_TUMORNORMAL_SORT {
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
    """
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
