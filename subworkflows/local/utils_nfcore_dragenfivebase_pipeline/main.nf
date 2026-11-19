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
    def samplesheet_rows = samplesheetToList(input, "${projectDir}/assets/schema_input.json")
    assertUniqueFastqs(samplesheet_rows)
    assertNoReservedSampleName(samplesheet_rows)

    //
    // One item per sample: rows sharing a sample are lanes, kept in samplesheet order
    //
    def ch_samplesheet = channel
        .fromList(samplesheet_rows)
        .map { meta, fastq_1, fastq_2 -> [ meta.id, meta, [ fastq_1, fastq_2 ] ] }
        .groupTuple()
        .map { _id, metas, fastq_pairs -> [ metas[0], fastq_pairs.flatten() ] }

    emit:
    samplesheet = ch_samplesheet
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
// Stop unless the DRAGEN reference holds the methylated-CpG hash table the 5-base recipe reads
//
def assertFivebaseIndex(String index) {
    def methyl_cg = "${index}/methyl_cg"
    if (!file(methyl_cg).isDirectory()) {
        error("The 5-base recipe needs a hash table built with --ht-methylated-cg, but ${methyl_cg} is not a directory.")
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
