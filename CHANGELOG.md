# SignPostCancerAnalytics/dragenfivebase: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [unreleased]

First version of SignPostCancerAnalytics/dragenfivebase, created with the [nf-core](https://nf-co.re/) template 4.2.2.

Accepted on cayuga on 2026-11-19 with the 35 libraries of the ecms7991 test pool. The libraries were metered for 823,078,954 bases of 5-Base usage in total. One library was refused once by the licence server with an HTTP 403 and completed on a resume without being billed twice.

The MultiQC report and `pipeline_info/dragenfivebase_software_mqc_versions.yml` of that accepted run list no tool versions, DRAGEN's included: a resume after a failed run reused the failed run's versions file, which held only the Nextflow and pipeline versions. The versions file is no longer cached, so later runs list every tool. The accepted report was not regenerated, because that would meter all 35 libraries again; each library's `dragen/<sample>/dragen_run_*.log` records the DRAGEN command line it ran with.

The code as fixed after review was verified on cayuga on 2026-11-19 with a dry run of the 35 libraries and one metered library, B1, which reproduced its accepted counts exactly. That library added 6,625,880 bases of 5-Base usage, for 829,704,834 bases in total.

The tumor-normal mode was run on cayuga on 2026-12-07 at commit `9d23fe5`: a dry run of the 35 test-pool libraries as six pairs and 23 single libraries, then a metered run of the six pairs and one single library. The seven DRAGEN jobs were metered for 255,526,126 bases, the sum of the phase 1 usage of the same 13 libraries, and each library's row of the conversion table equals its phase 1 row. Section 3.3 of `docs/superpowers/specs/2026-12-01-tumor-normal-mode-design.md` holds the record.

### `Added`

- `FASTQ_UMI_LAYOUT`: decides from the start of each FASTQ whether a library carries its UMIs inline or in the read names, and stops the run when it cannot tell. A FASTQ needs at least 2,000 reads; `--min-reads` in the step's `ext.args` lowers that for a run.
- `DRAGEN_FIVEBASE`: one DRAGEN 4.6.2 run per library, all lanes together, with the 5-base methylation recipe and inline-UMI trimming. Nextflow never retries a DRAGEN task; inside the task, a licence-server refusal that comes before the run is licensed and leaves no usage record is retried, up to three calls a minute apart. At most `--dragen_max_forks` run at once, and the API key travels only as a path.
- `--dragen_metering_preview`: a free dry run in which DRAGEN checks the licence, the reference and the arguments without analysing; the workflow stops after DRAGEN. Only an explicit `false` starts a metered run.
- `CONVERSION_SUMMARY`: `conversion_efficiency.tsv` with the pUC19 and lambda conversion rates, Wilson 95% intervals and flags, per library and pooled.
- Start-up checks: the reference must hold a `methyl_cg` hash table, and no FASTQ may appear twice in the samplesheet.
- Tumor-normal pairs: a samplesheet row may name its `normal`, and that tumor and its normal then run as one DRAGEN job (`DRAGEN_FIVEBASE_TUMORNORMAL`) with the somatic small-variant, structural-variant and copy-number callers, in place of two single-library jobs. `DRAGEN_TUMORNORMAL_SORT` sorts the pair's files into the tumor's, the normal's and the pair's directories, and each library keeps its own row in the conversion table. A pair whose libraries differ in UMI layout stops the run before any DRAGEN job starts. `--dragen_vc_systematic_noise` passes a systematic-noise file to the pair's small-variant caller.
- Checks before a billed run: the DRAGEN runner refuses to start unless its open-file limit, licence attempts and retry wait are whole numbers, so a blank setting can no longer drop `--metering-preview` and turn a dry run into a real one; a samplesheet row with more fields than the header stops the run at start-up; and a pair whose DRAGEN run left results but no usage file fails in the unmetered sorting task, so running DRAGEN tasks finish and the pair stays cached.
- The recipe of both DRAGEN processes passes `--umi-enable false`, so that UMIs are never collapsed. DRAGEN 4.6.2 accepted it beside `--methylation-conversion illumina` in a dry run.
- The `cayuga` profile and `scripts/cayuga_launch.sh`.
- The `cayuga` profile sends DRAGEN's temporary files to the node's `/scratch`, with `TMPDIR=/scratch` for the two DRAGEN steps only, and keeps DRAGEN jobs off the node `c0012`, whose `/scratch` is too small. A full-depth library had filled the 424 GB disk that holds `/tmp` on a node.
- A GitHub Actions workflow running the Python tests, `nf-core pipelines lint` and the nf-test stub tests.

### `Dependencies`

| Dependency | Version                            |
| ---------- | ---------------------------------- |
| DRAGEN     | 4.6.2                              |
| Nextflow   | 25.10.4 or later; runs use 26.04.1 |
| MultiQC    | 1.35                               |
