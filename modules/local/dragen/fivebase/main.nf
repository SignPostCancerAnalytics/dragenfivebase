include { previewRequested; licenceAttempts; openFiles; licenceRetryWait; trimArgs; fastqListLines } from '../functions'

process DRAGEN_FIVEBASE {
    tag "${meta.id}"
    label 'dragen'

    input:
    tuple val(meta), path(reads)
    path index
    path adapters
    val metering_preview

    output:
    tuple val(meta), path('dragen_run_*.log')                                , emit: log
    tuple val(meta), path("${prefix}.bam"), path("${prefix}.bam.bai")        , emit: bam             , optional: true
    tuple val(meta), path("${prefix}.methyl_metrics.csv")                    , emit: methyl_metrics  , optional: true
    tuple val(meta), path("${prefix}.{*.csv,metrics.json,insert-stats.tab}") , emit: metrics         , optional: true
    tuple val(meta), path("${prefix}*CX_report.txt.gz")                      , emit: cytosine_reports, optional: true
    tuple val(meta), path("${prefix}*M-bias.txt")                            , emit: mbias           , optional: true
    tuple val(meta), path("${prefix}-replay.json")                           , emit: replay          , optional: true
    tuple val(meta), path('Software_run_*_usage.txt')                        , emit: usage           , optional: true
    tuple val("${task.process}"), val('dragen'), eval("dragen --version 2>&1 | sed -n 's/^dragen Version \\([0-9.]*\\).*/\\1/p'"), topic: versions, emit: versions_dragen

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def is_preview = previewRequested(meta, args, metering_preview)
    def preview_args = is_preview ? '--metering-preview' : ''
    def open_files = openFiles(meta, task.ext.open_files)
    def licence_attempts = licenceAttempts(meta, task.ext.licence_attempts)
    def licence_retry_wait = licenceRetryWait(meta, task.ext.licence_retry_wait)
    def trim_args = trimArgs(meta, adapters)
    def read_files = reads instanceof List ? reads : [reads]
    def fastq_list_args = fastqListLines(meta.id, read_files).collect { line -> "\"${line}\"" }.join(' ')
    def check_results = is_preview ? '' : """
    for result in ${prefix}.bam ${prefix}.methyl_metrics.csv; do
        if [ ! -s "\$result" ]; then
            echo "ERROR: DRAGEN finished without writing a non-empty \$result" >&2
            exit 1
        fi
    done
    """
    """
    printf '%s\\n' ${fastq_list_args} > fastq_list.csv

    dragen_run.sh "${open_files}" "${licence_attempts}" "${licence_retry_wait}" \\
        ${preview_args} \\
        --ref-dir ${index} \\
        --output-directory . \\
        --output-file-prefix ${prefix} \\
        --num-threads ${task.cpus} \\
        --fastq-list fastq_list.csv \\
        --fastq-list-sample-id ${meta.id} \\
        ${trim_args} \\
        ${args}
    ${check_results}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def is_preview = previewRequested(meta, args, metering_preview)
    def result_files = [
        "${prefix}.bam",
        "${prefix}.bam.bai",
        "${prefix}.methyl_metrics.csv",
        "${prefix}.mapping_metrics.csv",
        "${prefix}.M-bias.txt",
        "${prefix}-replay.json",
        'Software_run_stub_usage.txt',
    ]
    def gzip_report = is_preview ? '' : "echo \"\" | gzip > ${prefix}.CX_report.txt.gz"
    """
    touch dragen_run_stub.log ${is_preview ? '' : result_files.join(' ')}
    ${gzip_report}
    """
}
