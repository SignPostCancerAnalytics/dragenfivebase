/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQ_UMI_LAYOUT       } from '../modules/local/fastq_umi_layout/main'
include { DRAGEN_FIVEBASE        } from '../modules/local/dragen/fivebase/main'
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
    ch_reads
        .filter { meta, _reads -> meta.umi_layout == 'header' }
        .subscribe { meta, _reads ->
            log.warn "${meta.id}: UMIs are in the read names. This path runs without UMI collapsing and has not been run on real data."
        }

    //
    // MODULE: DRAGEN 5-base alignment and methylation calling (metered unless a preview)
    //
    DRAGEN_FIVEBASE(
        ch_reads,
        file(dragen_index, checkIfExists: true),
        file(adapters, checkIfExists: true),
        metering_preview
    )

    //
    // A metering preview stops here: nothing runs after DRAGEN
    //
    if (!metering_preview) {

        //
        // MODULE: conversion efficiency table over every library
        //
        CONVERSION_SUMMARY(
            DRAGEN_FIVEBASE.out.methyl_metrics.map { _meta, methyl_metrics -> methyl_metrics }.collect()
        )
        ch_multiqc_files = ch_multiqc_files
            .mix(DRAGEN_FIVEBASE.out.metrics.map { _meta, metrics -> metrics })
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
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
