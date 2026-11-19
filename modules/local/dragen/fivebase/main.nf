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
    def open_files = task.ext.open_files ?: 72000
    // A licence-server refusal before the run is licensed is retried inside the task;
    // Nextflow itself never retries a DRAGEN task
    def licence_attempts = task.ext.licence_attempts != null ? task.ext.licence_attempts : 3
    if (!((licence_attempts instanceof Integer || licence_attempts instanceof Long) && licence_attempts >= 1)) {
        error("${meta.id}: ext.licence_attempts must be an integer of 1 or more, got '${licence_attempts}'")
    }
    def licence_retry_wait = task.ext.licence_retry_wait != null ? task.ext.licence_retry_wait : 60
    def inline_umi_trim_bases = 8   // 7 UMI bases and 1 linker base
    def trim_args = ''
    if (meta.umi_layout == 'inline') {
        trim_args = "--read-trimmers fixed-len,adapter --trim-r1-5prime ${inline_umi_trim_bases} --trim-r2-5prime ${inline_umi_trim_bases} --trim-adapter-read1 ${adapters} --trim-adapter-read2 ${adapters}"
    } else if (meta.umi_layout != 'header') {
        error("${meta.id}: unknown umi_layout '${meta.umi_layout}'")
    }
    def read_files = reads instanceof List ? reads : [reads]
    if (read_files.size() % 2 != 0) {
        error("${meta.id}: expected R1/R2 pairs but got ${read_files.size()} read files")
    }
    def fastq_rows = (0..<(read_files.size().intdiv(2))).collect { lane_index ->
        def lane = lane_index + 1
        "${meta.id}.${lane},${meta.id},${meta.id},${lane},\$PWD/${read_files[2 * lane_index]},\$PWD/${read_files[2 * lane_index + 1]}"
    }
    def fastq_list_lines = ['RGID,RGSM,RGLB,Lane,Read1File,Read2File'] + fastq_rows
    def fastq_list_args = fastq_list_lines.collect { line -> "\"${line}\"" }.join(' ')
    def check_results = is_preview ? '' : """
    for result in ${prefix}.bam ${prefix}.methyl_metrics.csv; do
        if [ ! -s "\$result" ]; then
            echo "ERROR: DRAGEN finished without writing a non-empty \$result" >&2
            exit 1
        fi
    done
    """
    """
    if ! command -v dragen >/dev/null 2>&1; then
        echo "ERROR: no dragen executable on PATH (PATH=\$PATH). Set --dragen_home to the DRAGEN install directory." >&2
        exit 1
    fi

    current_open_files=\$(ulimit -n)
    case "\$current_open_files" in
        ''|*[!0-9]*) ;;
        *) if [ "\$current_open_files" -lt ${open_files} ]; then ulimit -n ${open_files}; fi ;;
    esac

    scratch=\$(mktemp -d "\${TMPDIR:-/tmp}/dragen-XXXXXXXX")
    trap 'rm -rf "\$scratch"' EXIT

    printf '%s\\n' ${fastq_list_args} > fastq_list.csv

    # Retry only a refusal that came before the run was licensed and left no usage
    # record. Any doubt (no output file, a success line, a usage file) means no retry.
    licence_refused_unmetered() {
        grep -q 'LM server returned HTTP error' "\$1" || return 1
        if grep -q 'License Authentication Success' "\$1"; then return 1; fi
        for usage in Software_run_*_usage.txt; do
            if [ -e "\$usage" ]; then return 1; fi
        done
        return 0
    }

    attempt=1
    while true; do
        # Read DRAGEN's own status: under -e a failed pipeline would end the script
        # first, and under pipefail the pipeline's status could be tee's
        set +e
        dragen \\
            ${preview_args} \\
            --ref-dir ${index} \\
            --output-directory . \\
            --output-file-prefix ${prefix} \\
            --intermediate-results-dir "\$scratch" \\
            --num-threads ${task.cpus} \\
            --fastq-list fastq_list.csv \\
            --fastq-list-sample-id ${meta.id} \\
            ${trim_args} \\
            ${args} \\
            2>&1 | tee "dragen_attempt_\${attempt}.out"
        status=\${PIPESTATUS[0]}
        set -e
        if [ "\$status" -eq 0 ]; then
            break
        fi
        if [ "\$attempt" -ge ${licence_attempts} ] || ! licence_refused_unmetered "dragen_attempt_\${attempt}.out"; then
            exit "\$status"
        fi
        echo "WARNING: the licence server refused DRAGEN on attempt \$attempt of ${licence_attempts} before the run was licensed, and nothing was metered; trying again in ${licence_retry_wait} s" >&2
        sleep ${licence_retry_wait}
        attempt=\$((attempt + 1))
    done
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

//
// The dry-run switch has one owner: the boolean input. A recipe in ext.args that names
// --metering-preview itself is refused, so replacing ext.args can never drop or fake it.
//
def previewRequested(meta, String args, metering_preview) {
    assertOptionsOnly(meta, args)
    if (!(metering_preview instanceof Boolean)) {
        error("${meta.id}: metering_preview must be true or false, got '${metering_preview}'")
    }
    if (args.contains('--metering-preview')) {
        error("${meta.id}: ext.args must not contain --metering-preview; the dry run is set by --dragen_metering_preview")
    }
    return metering_preview
}

//
// ext.args is a list of DRAGEN options, not shell: a newline, ';' or similar would end
// the dragen command early, or run something else, before the options that follow it
//
def assertOptionsOnly(meta, String args) {
    def shell_syntax = [
        'a newline'          : '\n',
        'a carriage return'  : '\r',
        "'#'"                : '#',
        "';'"                : ';',
        "'|'"                : '|',
        "'&'"                : '&',
        'a backtick'         : '`',
        "'\$('"              : '$(',
    ]
    def found = shell_syntax.find { _name, text -> args.contains(text) }
    if (found) {
        error("${meta.id}: ext.args must be DRAGEN options only, but it contains ${found.key}")
    }
}
