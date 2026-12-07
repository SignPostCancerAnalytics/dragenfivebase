include { previewRequested; licenceAttempts; openFiles; licenceRetryWait; trimArgs; fastqListLines } from '../functions'

process DRAGEN_FIVEBASE_TUMORNORMAL {
    tag "${meta.id}"
    label 'dragen'

    input:
    tuple val(meta), path(tumor_reads, stageAs: 'tumor/*'), path(normal_reads, stageAs: 'normal/*')
    path index
    path adapters
    val metering_preview

    output:
    tuple val(meta), path('dragen_run_*.log')          , emit: log
    tuple val(meta), path("${prefix}*")                , emit: results, optional: true
    tuple val(meta), path('Software_run_*_usage.txt')  , emit: usage  , optional: true
    tuple val("${task.process}"), val('dragen'), eval("dragen --version 2>&1 | sed -n 's/^dragen Version \\([0-9.]*\\).*/\\1/p'"), topic: versions, emit: versions_dragen

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // Both recipes are checked: neither may hold shell syntax or the preview flag
    def is_preview = previewRequested(meta, args, metering_preview)
    previewRequested(meta, args2, metering_preview, 'ext.args2')
    def preview_args = is_preview ? '--metering-preview' : ''
    def open_files = openFiles(meta, task.ext.open_files)
    def licence_attempts = licenceAttempts(meta, task.ext.licence_attempts)
    def licence_retry_wait = licenceRetryWait(meta, task.ext.licence_retry_wait)
    def trim_args = trimArgs(meta, adapters)
    def tumor_files = tumor_reads instanceof List ? tumor_reads : [tumor_reads]
    def normal_files = normal_reads instanceof List ? normal_reads : [normal_reads]
    def tumor_list_args = fastqListLines(meta.tumor, tumor_files).collect { line -> "\"${line}\"" }.join(' ')
    def normal_list_args = fastqListLines(meta.normal, normal_files).collect { line -> "\"${line}\"" }.join(' ')
    def check_results = is_preview ? '' : """
    for result in ${prefix}.bam ${prefix}_tumor.bam ${prefix}.methyl_metrics.csv; do
        if [ ! -s "\$result" ]; then
            echo "ERROR: DRAGEN finished without writing a non-empty \$result" >&2
            exit 1
        fi
    done
    """
    """
    printf '%s\\n' ${tumor_list_args} > tumor_fastq_list.csv
    printf '%s\\n' ${normal_list_args} > normal_fastq_list.csv

    dragen_run.sh "${open_files}" "${licence_attempts}" "${licence_retry_wait}" \\
        ${preview_args} \\
        --ref-dir ${index} \\
        --output-directory . \\
        --output-file-prefix ${prefix} \\
        --num-threads ${task.cpus} \\
        --tumor-fastq-list tumor_fastq_list.csv \\
        --tumor-fastq-list-sample-id ${meta.tumor} \\
        --fastq-list normal_fastq_list.csv \\
        --fastq-list-sample-id ${meta.normal} \\
        ${trim_args} \\
        ${args} \\
        ${args2}
    ${check_results}
    """

    stub:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def is_preview = previewRequested(meta, args, metering_preview)
    previewRequested(meta, args2, metering_preview, 'ext.args2')
    def result_files = [
        "${prefix}.bam",
        "${prefix}_tumor.bam",
        "${prefix}.methyl_metrics.csv",
        "${prefix}.mapping_metrics.csv",
        'Software_run_stub_usage.txt',
    ]
    """
    touch dragen_run_stub.log ${is_preview ? '' : result_files.join(' ')}
    """
}
