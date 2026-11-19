process FASTQ_UMI_LAYOUT {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), env('layout'), emit: layout
    tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/Python //"'), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    layout=\$(fastq_umi_layout.py ${task.ext.args ?: ''} ${reads})
    """

    stub:
    """
    layout=inline
    """
}
