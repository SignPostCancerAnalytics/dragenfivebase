# SignPostCancerAnalytics/dragenfivebase

## Introduction

**SignPostCancerAnalytics/dragenfivebase** runs Illumina DRAGEN 4.6.2 in software mode on 5-base sequencing libraries, through Slurm on the WCM cluster cayuga. It takes paired-end FASTQs and, for each library:

1. Reads the start of every FASTQ to find whether the UMIs are inline or in the read names, and stops if it cannot tell.
2. Runs DRAGEN once to align, sort, mark duplicates and call methylation against Illumina's hg38 v6 pangenome reference, trimming inline UMIs when present. A tumor and the normal the samplesheet names for it run as one DRAGEN job instead, which also calls somatic small variants, structural variants and copy number.
3. Computes the conversion efficiency and off-target conversion from the pUC19 and lambda spike-ins, with 95% intervals and flags. The table also has a row pooled over the whole run.
4. Collects the DRAGEN metrics and the conversion table in a [MultiQC](https://seqera.io/multiqc/) report.

DRAGEN is licensed per use: **every real run is metered and costs money**. Always run the free dry run first.

## Usage

Make a samplesheet with one row per lane; rows that share a `sample` are lanes of one library:

```csv
sample,fastq_1,fastq_2
LIB_A,/path/to/LIB_A_S1_L001_R1_001.fastq.gz,/path/to/LIB_A_S1_L001_R2_001.fastq.gz
```

Then, from a login shell on cayuga, start the dry run. It charges nothing: DRAGEN checks that it accepts the licence, the reference and the command line, says which product the run would be metered as, and stops without analysing:

```bash
scripts/cayuga_launch.sh /path/to/launch/preview /path/to/samplesheet.csv /path/to/results-preview \
    --dragen_metering_preview
```

When the dry run has finished cleanly, start the real, metered run:

```bash
scripts/cayuga_launch.sh /path/to/launch/run /path/to/samplesheet.csv /path/to/results \
    --dragen_metering_preview false
```

The [usage documentation](docs/usage.md) covers the samplesheet, the reference, the API key, what a run costs, and how to continue after a failure. The [output documentation](docs/output.md) describes every result and each column of the conversion table.

## Credits

SignPostCancerAnalytics/dragenfivebase was originally written by Ashley Doane.

## Citations

The tools the pipeline uses are listed in [`CITATIONS.md`](CITATIONS.md).

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
