//
// The checks and option lists shared by the DRAGEN processes. The metered run itself,
// with its licence retry, is bin/dragen_run.sh.
//

//
// The dry-run switch has one owner: the boolean input. A recipe in ext.args that names
// --metering-preview itself is refused, so replacing ext.args can never drop or fake it.
// option names the setting that holds args, for the messages.
//
def previewRequested(Map meta, String args, metering_preview, String option = 'ext.args') {
    assertOptionsOnly(meta, args, option)
    if (!(metering_preview instanceof Boolean)) {
        error("${meta.id}: metering_preview must be true or false, got '${metering_preview}'")
    }
    if (args.contains('--metering-preview')) {
        error("${meta.id}: ${option} must not contain --metering-preview; the dry run is set by --dragen_metering_preview")
    }
    return metering_preview
}

//
// ext.args is a list of DRAGEN options, not shell: a newline, ';' or similar would end
// the dragen command early, or run something else, before the options that follow it
//
def assertOptionsOnly(Map meta, String args, String option = 'ext.args') {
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
        error("${meta.id}: ${option} must be DRAGEN options only, but it contains ${found.key}")
    }
}

//
// A licence-server refusal before the run is licensed is retried inside the task;
// Nextflow itself never retries a DRAGEN task
//
def licenceAttempts(Map meta, value) {
    def licence_attempts = value != null ? value : 3
    if (!((licence_attempts instanceof Integer || licence_attempts instanceof Long) && licence_attempts >= 1)) {
        error("${meta.id}: ext.licence_attempts must be an integer of 1 or more, got '${licence_attempts}'")
    }
    return licence_attempts
}

//
// The runner's other two numbers. Each must be a whole number: a blank one would drop out
// of the command line and shift the DRAGEN arguments after it, --metering-preview first.
//
def openFiles(Map meta, value) {
    if (value == null) {
        return 72000
    }
    if (!((value instanceof Integer || value instanceof Long) && value >= 1)) {
        error("${meta.id}: ext.open_files must be an integer of 1 or more, got '${value}'")
    }
    return value
}

def licenceRetryWait(Map meta, value) {
    if (value == null) {
        return 60
    }
    if (!((value instanceof Integer || value instanceof Long) && value >= 0)) {
        error("${meta.id}: ext.licence_retry_wait must be an integer of 0 or more, got '${value}'")
    }
    return value
}

def trimArgs(Map meta, adapters) {
    def inline_umi_trim_bases = 8   // 7 UMI bases and 1 linker base
    if (meta.umi_layout == 'inline') {
        return "--read-trimmers fixed-len,adapter --trim-r1-5prime ${inline_umi_trim_bases} --trim-r2-5prime ${inline_umi_trim_bases} --trim-adapter-read1 ${adapters} --trim-adapter-read2 ${adapters}"
    }
    if (meta.umi_layout != 'header') {
        error("${meta.id}: unknown umi_layout '${meta.umi_layout}'")
    }
    return ''
}

//
// The rows of a DRAGEN fastq list, one per lane. $PWD stays a shell variable, expanded
// in the task directory where the reads are staged.
//
def fastqListLines(String sample, List reads) {
    if (reads.size() % 2 != 0) {
        error("${sample}: expected R1/R2 pairs but got ${reads.size()} read files")
    }
    def fastq_rows = (0..<(reads.size().intdiv(2))).collect { lane_index ->
        def lane = lane_index + 1
        "${sample}.${lane},${sample},${sample},${lane},\$PWD/${reads[2 * lane_index]},\$PWD/${reads[2 * lane_index + 1]}"
    }
    return ['RGID,RGSM,RGLB,Lane,Read1File,Read2File'] + fastq_rows
}
