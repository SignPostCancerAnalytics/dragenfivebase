# SignPostCancerAnalytics/dragenfivebase: Output

The result to read first is `conversion/conversion_efficiency.tsv`: one row per library and a pooled row, with the conversion rates of the spike-in controls, their 95% intervals and a flag for each. All paths below are relative to `--outdir`.

```
results/
  dragen/<sample>/               a single library: BAM, cytosine reports, M-bias, metrics, usage, log, replay
  dragen/<tumor>/                the tumor's alignments, cytosine reports, M-bias reports, methyl_metrics
  dragen/<normal>/               the same for the normal
  dragen/<tumor>_vs_<normal>/    calls, pair metrics, usage, log, replay
  conversion/conversion_efficiency.tsv
  multiqc/
  pipeline_info/
```

A single library is one in no tumor-normal pair. A pair runs as one DRAGEN job, and its files are then sorted into the tumor's directory, the normal's directory and the pair's directory.

A dry run (`--dragen_metering_preview`) stops after DRAGEN, so it writes no BAM, no conversion table and no MultiQC report, and sorts no pair. Each `dragen/<sample>/` of a single library and each `dragen/<tumor>_vs_<normal>/` of a pair then holds the DRAGEN log, `dragen_run_*.log`; a paired library has no directory of its own.

## `dragen/<sample>/`

One directory per single library, holding what DRAGEN wrote:

| File                                                                   | Content                                                                                                                                                                                                         |
| ---------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `<sample>.bam`, `<sample>.bam.bai`                                     | Sorted, duplicate-marked alignments and their index                                                                                                                                                             |
| `<sample>*CX_report.txt.gz`                                            | Cytosine reports                                                                                                                                                                                                |
| `<sample>*M-bias.txt`                                                  | M-bias reports, overlapping read pairs included                                                                                                                                                                 |
| `<sample>.methyl_metrics.csv`                                          | Methylation metrics; the conversion table is computed from these                                                                                                                                                |
| `<sample>.*.csv`, `<sample>.metrics.json`, `<sample>.insert-stats.tab` | Every other DRAGEN metrics file, such as mapping and time metrics                                                                                                                                               |
| `Software_run_*_usage.txt`                                             | The 5-Base usage this library was metered for                                                                                                                                                                   |
| `dragen_run_*.log`                                                     | The DRAGEN log; in a dry run, whether the licence, reference and arguments were accepted, and the product the run would be metered as. A library can have more than one when the task retried a licence refusal |
| `<sample>-replay.json`                                                 | DRAGEN's record of the options it ran with                                                                                                                                                                      |

## `dragen/<tumor>/` and `dragen/<normal>/`

One directory for each library of a pair, holding that library's files from the pair's DRAGEN job, named as a single library's are:

| File                               | Content                                                                                                                                       |
| ---------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------- |
| `<sample>.bam`, `<sample>.bam.bai` | Sorted, duplicate-marked alignments of this library and their index                                                                           |
| `<sample>*CX_report.txt.gz`        | Cytosine reports                                                                                                                              |
| `<sample>*M-bias.txt`              | M-bias reports                                                                                                                                |
| `<sample>.methyl_metrics.csv`      | This library's rows of the pair's methylation metrics, with the role taken out of the section names, so it reads like a single library's file |

DRAGEN names the tumor's files with `_tumor`; they are renamed to the tumor's name. Before anything is renamed, the pipeline checks that the pair's `TUMOR` rows name the tumor's read groups and its `NORMAL` rows the normal's, and stops if they do not.

A paired library has no usage file, no DRAGEN log and no replay file in its own directory. They are in the pair's directory, `dragen/<tumor>_vs_<normal>/`.

## `dragen/<tumor>_vs_<normal>/`

One directory per pair, holding everything DRAGEN wrote once for the pair, named as DRAGEN named it:

| File                                       | Content                                                                                                        |
| ------------------------------------------ | -------------------------------------------------------------------------------------------------------------- |
| `<tumor>_vs_<normal>.*vcf.gz` and indexes  | Small-variant, structural-variant and copy-number calls                                                        |
| `<tumor>_vs_<normal>.*.csv`, other metrics | The pair's metrics, such as mapping, variant-calling and coverage metrics, and the pair's `methyl_metrics.csv` |
| `Software_run_*_usage.txt`                 | The 5-Base usage the pair was metered for. It covers both libraries: the pair is metered once, as one job      |
| `dragen_run_*.log`                         | The DRAGEN log of the pair's job                                                                               |
| `<tumor>_vs_<normal>-replay.json`          | DRAGEN's record of the options it ran with                                                                     |

The pair's `*.mapping_metrics.csv` also goes into the MultiQC report.

## `conversion/conversion_efficiency.tsv`

A tab-separated table built from the `METHYL QC` rows of each `<sample>.methyl_metrics.csv`, one per library, whether the library ran alone or in a pair. Library rows are sorted by name, and the last row, named `pooled`, sums the counts over every library in the samplesheet. For a run of small libraries, such as a nano run, read the pooled row: one small library holds few spike-in reads, so its intervals are wide.

The table reports three rates, each in percent: the number of cytosines DRAGEN called methylated, divided by the methylated and unmethylated calls together.

| Rate             | Spike-in                                             | Contexts         | What it measures                                                                   |
| ---------------- | ---------------------------------------------------- | ---------------- | ---------------------------------------------------------------------------------- |
| `efficiency`     | pUC19, fully methylated (`puc19_methylated_control`) | CpG              | How often a methylated CpG is read as methylated                                   |
| `off_target_cpg` | lambda, unmethylated (`lambda_unmethylated_control`) | CpG              | How often an unmethylated CpG is read as methylated; the rate the flag is based on |
| `off_target_all` | lambda, unmethylated                                 | CpG, CHG and CHH | The same, over every context; reported beside `off_target_cpg`, with no flag       |

### Columns

`sample` comes first, then five columns for each rate, in the order `efficiency`, `off_target_cpg`, `off_target_all`. The two flagged rates have a sixth column. With `<rate>` standing for the rate's name:

| Column              | Content                                                      |
| ------------------- | ------------------------------------------------------------ |
| `sample`            | Library name, or `pooled`                                    |
| `<rate>`            | The rate, in percent, with three decimals                    |
| `<rate>_ci_low`     | Lower end of the Wilson 95% interval of the rate, in percent |
| `<rate>_ci_high`    | Upper end of the Wilson 95% interval, in percent             |
| `<rate>_methylated` | Cytosines called methylated: the numerator                   |
| `<rate>_total`      | Cytosines called methylated or unmethylated: the denominator |
| `<rate>_flag`       | Only for `efficiency` and `off_target_cpg`; see below        |

When a library has no observations for a rate, the rate and its interval are `NA`.

That gives 18 columns in all:

```
sample
efficiency  efficiency_ci_low  efficiency_ci_high  efficiency_methylated  efficiency_total  efficiency_flag
off_target_cpg  off_target_cpg_ci_low  off_target_cpg_ci_high  off_target_cpg_methylated  off_target_cpg_total  off_target_cpg_flag
off_target_all  off_target_all_ci_low  off_target_all_ci_high  off_target_all_methylated  off_target_all_total
```

### Flags

Each flag compares the rate's 95% interval with an expected range. The ranges are parameters: `efficiency` is compared with `--expected_efficiency_min` to `--expected_efficiency_max` (default 94.7 to 96.4), and `off_target_cpg` with `--expected_off_target_min` to `--expected_off_target_max` (default 0.4 to 0.9).

| Flag         | Meaning                                                                                                                                                  |
| ------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `low_n`      | Too few observations to judge: the denominator is below `--conversion_min_observations` (default 100), or zero. The rate is not compared with the range. |
| `below`      | The whole interval lies below the expected range: its upper end is under the range's minimum.                                                            |
| `above`      | The whole interval lies above the expected range: its lower end is over the range's maximum.                                                             |
| `consistent` | The interval overlaps the expected range. The rate may still lie outside the range; the data cannot tell it apart from an expected value.                |

## `multiqc/`

- `multiqc_report.html`: one report over every library, with the DRAGEN metrics, the conversion table as the section "5-base conversion", the software versions and the parameters of the run.
- `multiqc_data/`: the parsed numbers behind the report.
- `multiqc_plots/`: the report's plots as image files.

## `pipeline_info/`

- `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`, `execution_trace_<timestamp>.txt` and `pipeline_dag_<timestamp>.html`: Nextflow's reports of the run. The trace lists every task attempt; each DRAGEN task should appear once.
- `params_<timestamp>.json`: the parameters the run used.
- `dragenfivebase_software_mqc_versions.yml`: the version of each tool, DRAGEN included.
