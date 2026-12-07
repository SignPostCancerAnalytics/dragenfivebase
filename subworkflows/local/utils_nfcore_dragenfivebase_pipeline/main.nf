//
// Subworkflow with functionality specific to the SignPostCancerAnalytics/dragenfivebase pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    dragen_index      //  string: DRAGEN reference directory holding a methyl_cg hash table
    noise_file        //  string: systematic-noise file for pair jobs, or null
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    // A dry run through the launcher; see docs/usage.md before a metered run
    command = "scripts/cayuga_launch.sh LAUNCH_DIR SAMPLESHEET OUTDIR --dragen_metering_preview"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Check the reference and the samplesheet before any task starts
    //
    assertFivebaseIndex(dragen_index)
    assertAbsoluteNoiseFile(noise_file)
    assertKnownColumns(input)
    def samplesheet_rows = samplesheetToList(input, "${projectDir}/assets/schema_input.json")
    assertUniqueFastqs(samplesheet_rows)
    assertNoReservedSampleName(samplesheet_rows)
    def pair_names = pairsOf(samplesheet_rows)
    def library_count = samplesheet_rows.collect { row -> row[0].id }.toUnique().size()
    describePairs(pair_names, library_count).each { line -> log.info(line) }

    //
    // One item per sample: rows sharing a sample are lanes, kept in samplesheet order
    //
    def ch_samplesheet = channel
        .fromList(samplesheet_rows)
        .map { meta, fastq_1, fastq_2 -> [ meta.id, meta, [ fastq_1, fastq_2 ] ] }
        .groupTuple()
        .map { id, _metas, fastq_pairs -> [ [ id: id ], fastq_pairs.flatten() ] }

    def ch_pairs = channel.fromList(pair_names.collect { tumor, normal -> [ tumor, normal ] })

    emit:
    samplesheet = ch_samplesheet
    pairs       = ch_pairs
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    monochrome_logs // boolean: Disable ANSI colour codes in log output

    main:

    //
    // Completion email and summary
    //
    workflow.onComplete {

        completionSummary(monochrome_logs)

    }

    // Captured here: script globals are no longer set when the handler runs
    def usage_doc = "${projectDir}/docs/usage.md"
    workflow.onError {
        log.error "Pipeline failed. Before you relaunch, read 'When a DRAGEN task fails' and 'After a licence refusal' in ${usage_doc}: a relaunch done another way can meter libraries again."
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Stop when any FASTQ appears more than once in the samplesheet, in any row or column.
// Real paths are compared, so a symlink to a listed file counts as that file.
//
def assertUniqueFastqs(List rows) {
    def fastq_paths = rows.collectMany { row -> row[1..-1].findAll { fastq -> fastq }.collect { fastq -> fastq.toRealPath().toString() } }
    def repeated = fastq_paths.countBy { fastq -> fastq }.findAll { _fastq, count -> count > 1 }.keySet()
    if (repeated) {
        error("Each FASTQ may be listed only once, but these appear more than once in the samplesheet: ${repeated.join(', ')}")
    }
}

//
// Stop on a sample named like the pooled row of the conversion table
//
def assertNoReservedSampleName(List rows) {
    if (rows.any { row -> row[0].id == 'pooled' }) {
        error("The sample name 'pooled' is reserved for the pooled row of the conversion table; rename that library in the samplesheet.")
    }
}

//
// Stop on a samplesheet column the pipeline does not read, and on a row with more fields
// than the header. nf-schema only warns about the first and drops a value beyond the last
// column without a word: a misspelt normal header, or a normal one field too far to the
// right, would run every pair as two single libraries.
//
def assertKnownColumns(String samplesheet) {
    def known = ['sample', 'fastq_1', 'fastq_2', 'normal', 'genome']
    def lines = file(samplesheet).readLines()
    def header_line = lines ? lines[0] : ''
    if (header_line.startsWith('\uFEFF')) {
        error('The samplesheet starts with a byte-order mark. Save it as plain CSV, not "CSV UTF-8".')
    }
    def names = header_line.split(',').collect { name -> name.trim() }
    def unknown = names.findAll { name -> !(name in known) }
    if (unknown) {
        error("The samplesheet has columns this pipeline does not read: ${unknown.join(', ')}. It reads sample, fastq_1, fastq_2, normal and genome.")
    }
    assertRowsWithinHeader(lines)
}

//
// Lines count from 1 with the header as line 1; blank lines are skipped, as the reader skips them
//
def assertRowsWithinHeader(List lines) {
    def header_fields = fieldCount(lines[0])
    def index = lines.findIndexOf { line -> !line.trim().isEmpty() && fieldCount(line) > header_fields }
    if (index >= 0) {
        error("Line ${index + 1} of the samplesheet has ${fieldCount(lines[index])} fields, but the header has ${header_fields}. A value beyond the last column would be ignored.")
    }
}

//
// The fields of one samplesheet line as nf-schema's reader splits them: a comma inside
// double quotes belongs to the value
//
def fieldCount(String line) {
    return line.replaceAll(/"[^"]*"/, '').count(',') + 1
}

//
// Read the tumor-normal pairs of the samplesheet, tumor name to normal name in samplesheet order,
// and stop on any pairing that would bill for the wrong thing. When several refusals apply,
// the first of this order is reported.
//
def pairsOf(List rows) {
    def rows_by_sample = rows.groupBy { row -> row[0].id }
    def samples = rows_by_sample.keySet()
    def normals_by_sample = rows_by_sample.collectEntries { sample, sample_rows ->
        [ sample, sample_rows.collect { row -> row[0].normal ?: '' }.toUnique() ]
    }

    normals_by_sample.each { sample, normals ->
        normals.findAll { normal -> normal && !(normal in samples) }.each { normal ->
            error("${sample}: its normal '${normal}' is not a sample in the samplesheet.")
        }
    }
    normals_by_sample.each { sample, normals ->
        if (normals.size() > 1) {
            error("${sample}: its rows disagree on normal.")
        }
    }

    def pairs = normals_by_sample.findAll { _sample, normals -> normals[0] }.collectEntries { sample, normals -> [ sample, normals[0] ] }
    pairs.each { tumor, normal ->
        if (tumor == normal) {
            error("${tumor}: a sample cannot be its own normal.")
        }
    }
    pairs.each { tumor, normal ->
        if (pairs.containsKey(normal)) {
            error("${normal}: it is the normal of ${tumor}, so it cannot name a normal of its own.")
        }
    }
    pairs.values().toUnique().each { normal ->
        def tumors = pairs.findAll { _tumor, other -> other == normal }.keySet()
        if (tumors.size() > 1) {
            error("${normal}: more than one tumor names it as normal (${tumors.join(', ')}); a normal can serve one tumor.")
        }
    }
    pairs.each { tumor, normal ->
        if ("${tumor}_vs_${normal}".toString() in samples) {
            error("${tumor}_vs_${normal}: this is also the name of the pair ${tumor} and ${normal}; rename the sample.")
        }
    }
    return pairs
}

//
// The start-up log lines: the counts, then each pair by name
//
def describePairs(Map pairs, int libraries) {
    def single_libraries = libraries - pairs.size() * 2
    return ["Tumor-normal pairs: ${pairs.size()}; single libraries: ${single_libraries}".toString()] +
        pairs.collect { tumor, normal -> "  ${tumor} (tumor) with ${normal} (normal)".toString() }
}

//
// Stop unless the DRAGEN reference holds the methylated-CpG hash table the 5-base recipe reads
//
def assertFivebaseIndex(String index) {
    def methyl_cg = "${index}/methyl_cg"
    if (!file(methyl_cg).isDirectory()) {
        error("The 5-base recipe needs a hash table built with --ht-methylated-cg, but ${methyl_cg} is not a directory.")
    }
}
//
// Stop on a relative noise-file path: DRAGEN runs in the task's work directory, where a
// relative path names nothing, and the variant caller may open the file only after alignment.
// The path goes into the pair's DRAGEN command line, so white space and the characters
// assertOptionsOnly refuses in ext.args are refused here too.
//
def assertAbsoluteNoiseFile(noise_file) {
    if (noise_file != null && !noise_file.toString().startsWith('/')) {
        error("--dragen_vc_systematic_noise must be an absolute path, but got '${noise_file}'. A relative path would not be found inside the DRAGEN task.")
    }
    if (noise_file != null && noise_file.toString() =~ /[\s#;|&`]|\$\(/) {
        error("--dragen_vc_systematic_noise must not contain spaces or shell characters, but got '${noise_file}'.")
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    def citation_text = [
            "Tools used in the workflow included:",
            "DRAGEN (Behera et al. 2025),",
            "MultiQC (Ewels et al. 2016),",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    def reference_text = [
            "<li>Behera, S., Catreux, S., Rossi, M., et al. (2025). Comprehensive genome analysis and variant detection at scale using DRAGEN. Nature Biotechnology, 43(7), 1177-1191. doi: 10.1038/s41587-024-02382-1</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
