/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQ_UMI_LAYOUT       } from '../modules/local/fastq_umi_layout/main'
include { DRAGEN_FIVEBASE             } from '../modules/local/dragen/fivebase/main'
include { DRAGEN_FIVEBASE_TUMORNORMAL } from '../modules/local/dragen/fivebase_tumornormal/main'
include { DRAGEN_TUMORNORMAL_SORT     } from '../modules/local/dragen/tumornormal_sort/main'
include { CONVERSION_SUMMARY     } from '../modules/local/conversion_summary/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_dragenfivebase_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DRAGENFIVEBASE {

    take:
    ch_samplesheet   // channel: [ meta, [ R1, R2, R1, R2, ... ] ], one item per sample
    ch_pairs         // channel: [ tumor, normal ], one item per tumor-normal pair
    dragen_index     //  string: DRAGEN reference directory with a methyl_cg hash table
    adapters         //  string: adapter FASTA trimmed from inline-UMI libraries
    metering_preview // boolean: run DRAGEN with --metering-preview and stop after it
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    def ch_multiqc_report = channel.empty()

    //
    // MODULE: find where each library carries its UMI, and record it in meta
    //
    FASTQ_UMI_LAYOUT(ch_samplesheet)
    def ch_reads = ch_samplesheet
        .join(FASTQ_UMI_LAYOUT.out.layout)
        .map { meta, reads, layout -> [ meta + [ umi_layout: layout ], reads ] }

    //
    // Every library's layout is known and every pair checked before any DRAGEN task
    // is formed, so a mixed pair stops the run before a library is metered
    //
    def ch_runs = ch_reads.toList().map { libraries -> [ libraries ] }
        .combine(ch_pairs.toList().map { pairs -> [ pairs ] })
        .map { libraries, pairs -> runsOf(libraries, pairs) }
    def ch_single_reads = ch_runs.flatMap { runs -> runs.single }
    def ch_pair_reads = ch_runs.flatMap { runs -> runs.pairs }

    // The header warning names each such library, and each such pair
    ch_reads.map { meta, _reads -> meta }
        .mix(ch_pair_reads.map { meta, _tumor_reads, _normal_reads -> meta })
        .filter { meta -> meta.umi_layout == 'header' }
        .subscribe { meta ->
            log.warn "${meta.id}: UMIs are in the read names. This path runs without UMI collapsing and has not been run on real data."
        }

    //
    // MODULE: DRAGEN 5-base alignment and methylation calling, one job per single library
    // and one per tumor-normal pair (metered unless a preview)
    //
    def index_dir = file(dragen_index, checkIfExists: true)
    def adapter_fasta = file(adapters, checkIfExists: true)
    DRAGEN_FIVEBASE(ch_single_reads, index_dir, adapter_fasta, metering_preview)
    DRAGEN_FIVEBASE_TUMORNORMAL(ch_pair_reads, index_dir, adapter_fasta, metering_preview)

    //
    // A metering preview stops here: nothing runs after DRAGEN
    //
    if (!metering_preview) {

        //
        // MODULE: sort each pair's files into the tumor's, the normal's and the pair's.
        // A pair with results but no usage file reaches the sort with none, and the sort
        // fails that task: a failed task lets running DRAGEN tasks finish, where a failed
        // join would kill them, and the billed pair stays cached.
        //
        DRAGEN_TUMORNORMAL_SORT(
            DRAGEN_FIVEBASE_TUMORNORMAL.out.results
                .join(DRAGEN_FIVEBASE_TUMORNORMAL.out.usage, remainder: true)
                .filter { _meta, results, _usage -> results != null }
                .map { meta, results, usage -> [ meta, results, usage == null ? [] : usage ] }
        )

        //
        // MODULE: conversion efficiency table over every library, single or paired
        //
        def ch_methyl_metrics = DRAGEN_FIVEBASE.out.methyl_metrics
            .map { _meta, methyl_metrics -> methyl_metrics }
            .mix(DRAGEN_TUMORNORMAL_SORT.out.methyl_metrics.flatMap { _meta, tumor_metrics, normal_metrics -> [ tumor_metrics, normal_metrics ] })
        CONVERSION_SUMMARY(ch_methyl_metrics.collect())
        def ch_pair_mapping_metrics = DRAGEN_TUMORNORMAL_SORT.out.pair
            .flatMap { _meta, pair_files -> [ pair_files ].flatten().findAll { pair_file -> pair_file.name.endsWith('.mapping_metrics.csv') } }
        ch_multiqc_files = ch_multiqc_files
            .mix(DRAGEN_FIVEBASE.out.metrics.map { _meta, metrics -> metrics })
            .mix(ch_pair_mapping_metrics)
            .mix(CONVERSION_SUMMARY.out.multiqc)

        //
        // Collate and save software versions
        //
        def topic_versions = channel.topic("versions")
            .distinct()
            .branch { entry ->
                versions_file: entry instanceof Path
                versions_tuple: true
            }

        def topic_versions_string = topic_versions.versions_tuple
            .map { process, tool, version ->
                [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
            }
            .groupTuple(by:0)
            .map { process, tool_versions ->
                tool_versions.unique().sort()
                "${process}:\n${tool_versions.join('\n')}"
            }

        def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
            .mix(topic_versions_string)
            .collectFile(
                // Not cached: a resume after a failed run would return the failed run's file
                cache: false,
                storeDir: "${outdir}/pipeline_info",
                name:  'dragenfivebase_software_'  + 'mqc_'  + 'versions.yml',
                sort: true,
                newLine: true
            )

        //
        // MODULE: MultiQC
        //
        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
        def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
        ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        def ch_multiqc_custom_methods_description = multiqc_methods_description
            ? file(multiqc_methods_description, checkIfExists: true)
            : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
        ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
        MULTIQC(
            ch_multiqc_files.flatten().collect().map { files ->
                [
                    [id: 'dragenfivebase'],
                    files,
                    multiqc_config
                        ? file(multiqc_config, checkIfExists: true)
                        : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                    multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                    [],
                    [],
                ]
            }
        )
        ch_multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()
    }

    emit:
    multiqc_report = ch_multiqc_report // channel: /path/to/multiqc_report.html
    versions       = ch_versions       // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Split the libraries, each [ meta, reads ] with its UMI layout in meta, into the DRAGEN jobs
// they make: a library in no pair alone, as it is, and each pair as one job. Every pair is
// checked before anything is returned. Each job holds only its own libraries, so its task
// inputs do not change when other rows are added to the samplesheet.
//
def runsOf(List libraries, List pairs) {
    def library_by_id = libraries.collectEntries { library -> [ library[0].id, library ] }
    def pair_runs = pairs.collect { pair ->
        def tumor = library_by_id[pair[0]]
        def normal = library_by_id[pair[1]]
        def tumor_layout = tumor[0].umi_layout
        def normal_layout = normal[0].umi_layout
        if (tumor_layout != normal_layout) {
            error("${pair[0]} and ${pair[1]}: a pair needs one UMI layout, but ${pair[0]} is ${tumor_layout} and ${pair[1]} is ${normal_layout}.")
        }
        def meta = [ id: "${pair[0]}_vs_${pair[1]}".toString(), tumor: pair[0], normal: pair[1], umi_layout: tumor_layout ]
        [ meta, tumor[1], normal[1] ]
    }
    def paired_ids = pairs.flatten()
    def single_runs = libraries.findAll { library -> !(library[0].id in paired_ids) }
    return [ single: single_runs, pairs: pair_runs ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
