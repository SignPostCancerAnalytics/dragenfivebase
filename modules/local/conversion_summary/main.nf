process CONVERSION_SUMMARY {
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'biocontainers/python:3.12'}"

    input:
    path methyl_metrics

    output:
    path 'conversion_efficiency.tsv'     , emit: table
    path 'conversion_efficiency_mqc.tsv' , emit: multiqc
    tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/Python //"'), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    conversion_summary.py ${task.ext.args ?: ''} \\
        --output conversion_efficiency.tsv \\
        --multiqc-output conversion_efficiency_mqc.tsv \\
        ${methyl_metrics}
    """

    stub:
    """
    touch conversion_efficiency.tsv conversion_efficiency_mqc.tsv
    """
}
