# dragenfivebase: tumor-normal mode (design, 2026-12-01)

Status: **approved by Ashley on 2026-12-03** ("pairs are correct. Approved."), with the
six pairs of 5.1 confirmed. It was built, and run on cayuga, on 2026-12-07; section 3.3
holds what that run measured, and the reading of it is Ashley's. It extends the phase 1
design, `docs/superpowers/specs/2026-11-19-dragen-5base-pipeline-design.md`, which stays
in force for everything this document does not change.

The spike this draws on is throwaway. Its script and the small metrics files of its last
run are in `spike/2026-12-01/`; the full outputs are on cayuga under
`/athena/elementolab/scratch/asd2007/sp/dragen-spike/runs/` (`tn0-preview-snv-sv-cnv`,
`tn1-snv`, `tn2-snv-sv`, `tn3-snv-sv-cnv`). It is board row `M6-13`.

Tags: **[RULED by Ashley]** is a decision Ashley made in conversation on 2026-12-01.
**[agent's call]** is a choice I made and can be overturned. **[measured]** was observed
on cayuga during the spike.

## 0. In one paragraph

The samplesheet gains one optional column, `normal`. A row that names a normal is a
tumor, and the two libraries run as one DRAGEN 5-base tumor-normal job in place of their
two single-sample jobs. That job writes the same methylation outputs for each library as
a single-sample run does, plus the somatic small-variant, structural-variant and
copy-number calls, and it meters each library once. Every other library runs exactly as
it does today.

## 1. Why

- **Now.** The NovaSeq X data lands on 7 December. Each of the six Study 1 patients has
  a tumor tissue library, a buffy coat library and a plasma library, and the somatic
  calls from tissue against buffy coat are an input other Study 1 work is waiting on.
- **The test pools are the rehearsal.** **[RULED by Ashley: "Coverage will be low on
  the miseq runs, but I suggest we test the tumor-normal DRAGEN pipeline using the study
  1 samples."]** At under 0.01x per library the calls mean nothing; the rehearsal is of
  the command, the outputs and the metering.
- **Spike first.** **[RULED by Ashley: A]** One pair was run by hand before any pipeline
  code, as in phase 1. Section 3 is what it showed.

## 2. Goals, non-goals, anti-goals

**Goals**

1. A samplesheet can declare tumor-normal pairs, and each pair runs as one DRAGEN job
   on Slurm.
2. A paired library's methylation outputs are published under the same names and in the
   same place as a single-sample library's, so nothing that reads them has to change.
3. `conversion_efficiency.tsv` still has one row per library, paired or not, and the
   pooled row.
4. The somatic outputs of each pair are published together, untouched.
5. The metering guardrails of phase 1 hold for the pair job exactly as for the
   single-sample job, including the free dry run.

**Non-goals**

- Plasma against buffy coat. **[RULED by Ashley: option 1, tissue only]** Plasma stays
  single-sample.
- UMI collapsing. **[RULED by Ashley: "we do not want to collapse UMIs, especially for
  cfDNA"]** This removes "UMI-aware collapsing" from the phase 2 list of the phase 1
  design.
- More than one tumor against the same normal (4.2).
- Annotation of the calls, and any filtering or interpretation of them (7.2).
- Sizing the job for whole-genome depth. That is still set when the first NovaSeq
  library is measured, as the phase 1 design says.
- Fetching the systematic-noise file (7.1).
- The durable guard against re-running a finished library, still a phase 2 item.

**Anti-goals (failure even if the pipeline runs)**

- A paired library metered twice: once in its pair and once on its own.
- A pair silently run as two single-sample libraries because the samplesheet named a
  normal that is not there.
- The tumor's files published under the normal's name, or the reverse.
- Any of the phase 1 anti-goals: the key in a command line or log, a crash that meters
  twice unasked, a result that cannot be traced to its DRAGEN version and arguments.

## 3. What the spike measured

One pair, patient PM2083: tumor `PM2083_Z1_Case_5-base` (tissue), normal
`PM2083_BUF1_Ctrl_5-base` (buffy coat). DRAGEN 4.6.2 in software mode, the hg38 v6
pangenome table of the `cayuga` profile, 32 CPUs and 256 GB on `scu-cpu`. One free
preview, then three billed runs. **[measured]** throughout.

### 3.1 The command

The phase 1 command, with the input and caller options changed:

```
--tumor-fastq-list tumor_fastq_list.csv  --tumor-fastq-list-sample-id <tumor>
--fastq-list normal_fastq_list.csv       --fastq-list-sample-id <normal>
--read-trimmers fixed-len,adapter --trim-r1-5prime 8 --trim-r2-5prime 8
--trim-adapter-read1 adapter_5base.fa --trim-adapter-read2 adapter_5base.fa
--enable-map-align true --enable-map-align-output true --enable-sort true
--enable-duplicate-marking true
--methylation-conversion illumina --methylation-generate-cytosine-report true
--mbias-report-include-overlaps true --methylation-baseq-threshold 30
--enable-variant-caller true
--enable-sv true
--enable-cnv true --cnv-use-somatic-vc-baf true
```

Each fastq list is in the form the pipeline already writes
(`RGID,RGSM,RGLB,Lane,Read1File,Read2File`, with `RGID` `<sample>.<lane>`).

### 3.2 Results

| Run | Callers | DRAGEN run time | Usage file | Calls |
|---|---|---|---|---|
| preview | all three | 30 s | none | "This run will be metered as a 5-Base product" |
| `tn1-snv` | small variants | 4 min 46 s | `5base: 31640842` | 24,227 records, 24 `PASS` (7.2) |
| `tn2-snv-sv` | + structural variants | 5 min 45 s | `5base: 31640842` | 0 structural variants |
| `tn3-snv-sv-cnv` | + copy number | 6 min 37 s | `5base: 31640842` | 0 segments, purity `NA` |

- **Metering.** 31,640,842 is the sum of the two phase 1 single-sample runs of these
  libraries (10,390,612 and 21,250,230). The callers add nothing. The spike metered
  94,922,526 bases in all.
- **Methylation outputs are written for both libraries.** With output prefix `P`, the
  normal's files carry `P` and the tumor's carry `P_tumor`:

  | Per library | Normal | Tumor |
  |---|---|---|
  | Alignments | `P.bam`, `.bam.bai`, `.bam.md5sum` | `P_tumor.bam`, ... |
  | Cytosine reports | `P.CX_report.txt.gz`, `P.control.CX_report.txt.gz` | `P_tumor.CX_report.txt.gz`, ... |
  | M-bias reports | `P.M-bias.txt`, `P.<control>.control.M-bias.txt` | `P_tumor.M-bias.txt`, ... |

- **One `P.methyl_metrics.csv` for the pair.** Its sections are the single-sample
  sections with a role in front: `TUMOR METHYL CALLING`, `NORMAL METHYL CALLING`,
  `TUMOR METHYL QC`, `NORMAL METHYL QC`, and the same four with `PER RG` after them.
  The `PER RG` rows name the read group, for example
  `TUMOR METHYL CALLING PER RG,PM2083_Z1_Case_5-base.1`.
- **The methylation numbers are those of phase 1.** With the role stripped, all 66 rows
  of each library's summary sections equal the rows of that library's phase 1
  single-sample `methyl_metrics.csv`. The `PER RG` rows were not compared. The file is
  byte-identical across the three billed runs.
- **Everything else is written once for the pair:** `P.hard-filtered.vcf.gz` and
  `P.hard-filtered.gvcf.gz` with their indexes, `P.sv.vcf.gz`, `P.cnv.vcf.gz` and the
  other CNV files, `P.mapping_metrics.csv` (sections prefixed `TUMOR` and `NORMAL`),
  `P.vc_metrics.csv`, `P.sv_metrics.csv`, `P.cnv_metrics.csv`, the coverage files (named
  `..._tumor.csv` and `..._normal.csv`), `P-replay.json`, one `Software_run_*_usage.txt`
  and the DRAGEN log.
- **The full listing** of `tn3-snv-sv-cnv` is `spike/2026-12-01/run3-snv-sv-cnv.files.txt`
  (type, size, name): 70 files and no subdirectory. The per-library files are exactly
  eight per library: `.bam`, `.bam.bai`, `.bam.md5sum`, `.CX_report.txt.gz`,
  `.control.CX_report.txt.gz`, `.M-bias.txt`,
  `.lambda_unmethylated_control.control.M-bias.txt` and
  `.puc19_methylated_control.control.M-bias.txt`, after `P` for the normal and after
  `P_tumor` for the tumor.
- **`P.tumor.` is not `P_tumor.`** The copy-number caller writes pair files such as
  `P.tumor.target.counts.gz` and `P.tumor.ballele.counts.gz`. They belong to the pair,
  so the tumor's files must be matched by the eight names, not by the word "tumor".
- **Trimming and duplicate marking apply to both libraries.** All 209,542 reads were
  trimmed; 54 tumor and 136 normal reads were marked duplicate.
- **No sign of a UMI stage.** The log shows `methylation-protocol: directional` and
  hash-based duplicate marking, and no UMI line outside its one long line of settings
  (checked again on 2026-12-07 in the log of `tn3-snv-sv-cnv`; that line lists UMI
  settings such as `umi-correction-scheme: lookup`).
  Neither the log nor the replay file records the value of `umi-enable` (4.4).

### 3.3 Acceptance run (2026-12-07)

The build was run on cayuga on 2026-12-07 at commit `9d23fe5`: DRAGEN 4.6.2 in software
mode, `-profile cayuga`, the pipeline's launcher, and `dragen_max_forks` 2.
**[measured]** throughout; the reading of it is Ashley's. Everything is under
`/athena/elementolab/scratch/asd2007/sp/datasets/testpools/ecms7991/processed/`:
`results-dragenfivebase-tn` (the billed run), `results-dragenfivebase-tn-preview` (the
dry run), and the launch directories in `dragenfivebase-tn/`.

| Gate (section 6) | What was measured |
|---|---|
| 1. Lint | `nf-core pipelines lint`: 194 passed, 53 ignored, 11 warnings, 0 failed; `.nf-core.yml` is unchanged from phase 1 |
| 2. Tests | 62 Python tests and 76 nf-test tests pass from a clean state at `9d23fe5` |
| 3. Dry run | the run ended in success; 35 libraries as six pairs and 23 single libraries: 29 previews, each with "This run will be metered as a 5-Base product" and "Dry run requested"; no usage file and no BAM; the start-up log lists the six pairs of 5.1 |
| 4. PM2083 usage | `5base: 31640842` |
| 5. Conversion table | 13 library rows and the pooled row; each library row is found verbatim in the accepted phase 1 table |
| 6. Per-library files | each of the 12 paired libraries has its BAM, index, two cytosine reports, three M-bias reports and `methyl_metrics.csv` under `dragen/<sample>/`, and its BAM header names it as the sample |
| 7. DRAGEN tasks | seven, one attempt each, none failed: the PM2083 pair in the first launch, taken from the cache in the second; then five pairs and `PM2083_cfP1-cfP2_cfDNA_5-base` |
| 8. Key | no file holds the key string in the launch directories (their work directories are inside them), the billed results directory, the three dry-run results directories, or the code copy |

- **Metering.** Seven usage files, 255,526,126 bases in all. That is the sum of the
  phase 1 usage files of the same 13 libraries. Per job: the PM2083 pair 31,640,842; PM2124 34,858,048; PM2401
  27,518,542; PM2439 35,061,898; PM3103 33,471,566; PM3585 29,479,428; the single
  library `PM2083_cfP1-cfP2_cfDNA_5-base` 63,495,802.
- **`--umi-enable false` in a real run.** All seven billed command lines carry the
  option, and none carries `--metering-preview`. These were the first real runs with
  the option (4.4). The 13 conversion rows are those of phase 1, which ran without it.
- **Order of the billed steps.** The PM2083 pair ran alone first. The samplesheet was
  then grown in place and relaunched; the launcher resumed its session and took the
  PM2083 pair from the cache.
- **Free checks made first.** A rehearsal on cayuga with the tests' stand-in DRAGEN and
  fixture reads (one pair, then the sheet grown and resumed), and a dry run of each
  exact samplesheet before it was billed.
- **Published BAMs against DRAGEN's files, PM2083 pair only.** The tumor's published
  BAM is byte-identical to DRAGEN's `<pair>_tumor.bam` and the normal's to
  `<pair>.bam`. Each of the two `.bam.md5sum` files holds the checksum only, and it
  matches the BAM beside it.
- **MultiQC.** The report was written. Its mapping-metrics data
  (`multiqc_data/dragen_map_metrics.txt`) holds each pair as two rows: the tumor
  under the pair's name, `<tumor>_vs_<normal>`, with no word "tumor", and the normal
  under `<tumor>_vs_<normal>_normal`. Checked on PM2083 against the pair's mapping
  metrics: 67,307 and 138,249 input reads. Nothing was changed for this (7.4).
  MultiQC's log holds 44 warnings: 30 about converting a colour; 13 that read "sum of
  unique/duplicate/unmapped reads not matching total, skipping mapping/duplicates
  percentages plot", one for each of the 13 rows, the single library's included; and
  one "All values are NaN or Inf for metric: Mean/med autosomal coverage". Whether
  the phase 1 report carried the same warnings was not checked.
- **Found by review before the acceptance run was billed.** A review of the whole
  branch found three faults on billed paths, each reproduced against the stand-in
  DRAGEN: a blank runner setting could shift `--metering-preview` off DRAGEN's command
  line, so that a requested dry run ran for real; a samplesheet row with more fields
  than its header lost its `normal` silently; and a pair with results but no usage file
  aborted the run in a way that kills DRAGEN tasks still running. All three were fixed
  and tested (commit `8755f7e`) before the dry run above.

## 4. The design

### 4.1 Approaches considered

**Which libraries pair.** **[RULED by Ashley: option 1]**

| | Approach | Why chosen or not |
|---|---|---|
| **1** | Tissue against buffy coat; plasma single-sample | Chosen. It is Illumina's tumor-normal recipe as written |
| 2 | Tissue and plasma, each against the buffy coat | No tumor-normal recipe exists for cfDNA, and the buffy coat would be processed, and probably metered, twice |

**How pairs are declared.** **[RULED by Ashley: A]**

| | Approach | Why chosen or not |
|---|---|---|
| **A** | A `normal` column on the tumor's row | Chosen. One file, the pairing is explicit, and plasma needs no special rule |
| B | `patient` and `status` columns, as in nf-core/sarek | Plasma would have to leave both blank to avoid being paired, which loses its patient label. The phase 1 design reserved these columns; that reservation is dropped |
| C | A separate pairs file | Two files to keep in step |

**How a pair runs.** **[agent's call, follows from 3.2]**

| | Approach | Why chosen or not |
|---|---|---|
| **X** | One tumor-normal job in place of the two single-sample jobs | Chosen. Same methylation numbers, each library metered once |
| Y | The two single-sample jobs, and a tumor-normal job as well | Meters each paired library twice |

### 4.2 Samplesheet

```
sample,fastq_1,fastq_2,normal
PM2083_Z1_Case_5-base,/.../Z1_R1.fastq.gz,/.../Z1_R2.fastq.gz,PM2083_BUF1_Ctrl_5-base
PM2083_BUF1_Ctrl_5-base,/.../BUF1_R1.fastq.gz,/.../BUF1_R2.fastq.gz,
PM2083_cfP1-cfP2_cfDNA_5-base,/.../cf_R1.fastq.gz,/.../cf_R2.fastq.gz,
```

`normal` is optional and may be absent from the file altogether, so the existing
test-pool samplesheet stays valid. Rows sharing a `sample` are still lanes.

The run stops at start-up, before any task, with a message naming the sample, when:
**[agent's call]**

- the samplesheet has a column other than `sample`, `fastq_1`, `fastq_2`, `normal` and
  `genome` (the empty column the existing sheet carries). Today an unknown column only
  draws a warning, so a misspelt `normal` header, or the `patient` and `status` columns
  the phase 1 design reserved, would run every pair as two single libraries. This
  replaces "other columns are ignored" in `docs/usage.md`;
- a `normal` names a sample that is not in the samplesheet;
- the lanes of one sample disagree on `normal`;
- a sample names itself;
- a sample that is named as a normal has a `normal` of its own;
- two tumors name the same normal. Each such pair would process, meter and publish that
  normal again, so it is refused until someone needs it.

At start-up the pipeline also logs how many pairs and how many single libraries it read,
and each pair by name, so a wrong pairing is visible before anything is metered.
**[agent's call]**

### 4.3 Steps

1. **`FASTQ_UMI_LAYOUT`** runs on every library, as now.
2. **Pairs are formed.** A tumor and its normal become one item; every library in no
   pair goes on alone. The two libraries of a pair must have the same UMI layout,
   because one set of trimming options serves both (3.2); a mixed pair stops the run
   with a message naming both. **[agent's call]**
3. **Single-sample libraries** run through `DRAGEN_FIVEBASE` unchanged.
4. **Each pair runs one DRAGEN job** with the command of 3.1. The tumor's and the
   normal's lanes go in two fastq lists. Trimming options are added for `inline` pairs
   and left out for `header` pairs, as for single libraries.
5. **The pair's outputs are sorted into three sets** (4.5) before they are published.
   The sorting is a task of its own, after the DRAGEN task and not metered, so a fault
   in a file name or in the split can be fixed and rerun without running DRAGEN again.
   **[agent's call]**
6. **`CONVERSION_SUMMARY` and `MULTIQC`** run as now. The conversion step receives one
   `methyl_metrics.csv` per library, from single-sample jobs and from pairs alike, and
   is not changed.

### 4.4 The recipe

- The 5-base arguments are written once and used by both jobs. Today they are the
  `ext.args` of `DRAGEN_FIVEBASE` in `conf/modules.config`.
- The pair job adds `--enable-variant-caller true`, `--enable-sv true`,
  `--enable-cnv true` and `--cnv-use-somatic-vc-baf true`. This is Illumina's 4.6
  "5 Base DNA Somatic Tumor-Normal Solid WGS" recipe without its optional lines.
  **[agent's call]**
- **Systematic noise.** A new parameter, `--dragen_vc_systematic_noise`, takes the path
  of a noise file and adds `--vc-systematic-noise <path>` to pair jobs. It is unset by
  default; when it is unset and the samplesheet has a pair, the pipeline logs once that
  Illumina recommends the file for tumor-normal runs. **[agent's call]**
- **`--umi-enable false` is pinned in the shared recipe** if a free preview shows that
  DRAGEN 4.6.2 accepts it beside `--methylation-conversion illumina`. **[agent's call]**
  - Why: Illumina's pages disagree on whether collapsing can switch itself on when UMIs
    are in the read name, and DRAGEN's records do not show the setting. When this was
    written, on 1 December, no run known to this design had used such FASTQs; one had,
    and what it shows is below. Ashley has ruled collapsing out, so the recipe should
    say so.
  - If the preview refuses the option, it is left out, the refusal is recorded in this
    document, and the build goes on.
  - Cost: none beyond the build itself, since no earlier cache survives it (section 5).
  - **Result, 2026-12-07: accepted. [measured]** A free dry run of the PM2083 pair with
    `--umi-enable false` added to the command of 3.1 succeeded (job
    `dragen-tn-preview-umi-off-20261207-151810-718238`, board row `M6-15`). Its log holds
    the option in the command line, "This run will be metered as a 5-Base product" and
    "Dry run requested: skipping run, no metering record emitted", and it wrote no usage
    file. A dry run stops before the analysis ("skipping run"), so this shows that the
    command line and the licence check take the option, not what it does to a run. The
    first real run with the option is the acceptance run of section 5.
  - **No sign of collapsing in the run on the test pools as demultiplexed again,
    checked 2026-12-07. [measured]** The run is the one whose results are in
    `/athena/cayuga_0014/scratch/asd2007/sp/datasets/testpools/ecms7991/processed/results-dragenfivebase-pool-demux`.
    Board row `M6-14` names that directory as the test pools "demultiplexed again so
    that the unique molecular identifiers (UMIs) are processed, and realigned with
    DRAGEN". Its samplesheet has 30 libraries and its DRAGEN logs are dated 30 November.
    - In all 30 DRAGEN logs: no command line holds an option starting `--umi`; the
      `read-trimmers` setting is empty (the soft trimmer `polyg` is on); outside the
      one long line that lists DRAGEN's settings, no line names collapsing or
      consensus, apart from the setting `enable-positional-collapsing: false`; and that
      line of settings holds none of `umi-enable`, `umi-library-type` and
      `umi-enable-methylation`.
    - No library directory holds a `umi_metrics` file, or any file with "umi" in its
      name.
    - Looked at in `B1` only: its first read is named
      `...:1102:16438:1916:TTTGTAT+ACCAAGT`, with two 7-base sequences at the end of the
      name; its line of settings holds about 300 of them, among them `umi-source:
      qname`; and duplicate marking is on (6 reads marked).
    - What this is not: a recorded value of `umi-enable`. It is the absence of a UMI
      option on the command line, of a line naming collapsing, and of a `umi_metrics`
      file. The line of settings in `B1` does list UMI settings (`umi-enable-trimming:
      true`, `umi-generate-bam-tags: true`); what they do when no UMI option is given
      was not looked into. Whether the 5-base UMI mode would write a `umi_metrics` file
      has not been observed here.

### 4.5 Outputs

```
results/
  dragen/<tumor>/                the tumor's alignments, cytosine reports, M-bias reports, methyl_metrics
  dragen/<normal>/               the same for the normal
  dragen/<tumor>_vs_<normal>/    calls, pair metrics, usage, log, replay
  conversion/conversion_efficiency.tsv
  multiqc/
  pipeline_info/
```

- **Per library.** Files are named as a single-sample run names them: `<sample>.bam`,
  `<sample>.bam.bai`, `<sample>*CX_report.txt.gz`, `<sample>*M-bias.txt`,
  `<sample>.methyl_metrics.csv`. For the tumor this means renaming DRAGEN's `_tumor`
  files. **[agent's call]**
- **`<sample>.methyl_metrics.csv`** holds that library's rows of the pair's file with
  the role removed from the section name, so it reads like a single-sample file.
- **The role is checked before anything is renamed.** The `TUMOR ... PER RG` rows must
  name the tumor's read groups and the `NORMAL ... PER RG` rows the normal's; if not,
  the task fails. This is the check against the third anti-goal. **[agent's call]**
- **Per pair.** Everything DRAGEN wrote once for the pair is published as DRAGEN named
  it, including the pair's own `methyl_metrics.csv`, the usage file, the DRAGEN log and
  the replay file. A paired library therefore has no usage file, log or replay file in
  its own directory; `docs/output.md` must say where they are.

### 4.6 Metering guardrails

Everything in sections 4.5 and 4.5a of the phase 1 design applies to the pair job:

- Nextflow never retries it; `errorStrategy` is `finish`; `maxForks` comes from
  `--dragen_max_forks`.
- A licence refusal before the run is licensed is retried inside the task, under the
  same three conditions.
- `--dragen_metering_preview` puts `--metering-preview` first on the pair's command
  line and stops the workflow after DRAGEN.
- `ext.args` that names `--metering-preview` or contains shell syntax is refused.

**The two jobs must share this logic, not hold a copy each.** **[agent's call]**

A pair is one cached task. If it fails, neither library has outputs, and a rerun meters
both.

### 4.7 Profiles and resources

The pair job carries the `dragen` label: 32 CPUs, 256 GB, 2 h. That held in the spike
with every caller on (3.2). No change to `conf/cayuga.config`.

## 5. Testing

1. **Unit tests** for whatever splits the pair's `methyl_metrics.csv`. The fixture is
   `spike/2026-12-01/run3-snv-sv-cnv/PM2083_TN.methyl_metrics.csv`, which holds counts
   only. It must give, for "Number of alignments with unique best hit":
   - tumor: 32,355 sample pairs, 6 lambda, 9 pUC19;
   - normal: 66,641 sample pairs, 16 lambda, 18 pUC19.

   A file whose `PER RG` rows name the wrong library must be refused.
2. **Samplesheet tests**: one per refusal in 4.2, a sheet with no `normal` column, and a
   sheet with a pair of two lanes each.
3. **Stub run** of the whole workflow with a mixed sheet (a pair and a single library),
   locally and in CI. The fake DRAGEN in `tests/fake_dragen/` learns to write a pair's
   files.
4. **Dry run** on cayuga over the 35 test-pool libraries as six pairs and 23 single
   libraries, with `--dragen_metering_preview`. It is free.
5. **Real run** on cayuga over a 13-library sheet: the six pairs of 5.1 and one single
   library, `PM2083_cfP1-cfP2_cfDNA_5-base`. The PM2083 pair runs first, on its own.

No cache from phase 1 is relied on: the DRAGEN module has changed since the accepted
run and changes again here, so every library in a real run is metered. The real run
therefore holds only what tests this change: the pairs, and one single library to show
the single-sample path still gives its phase 1 numbers. **[agent's call]** That is
about 0.26 Gb; the whole 35-library sheet would be 0.82 Gb (phase 1 metered 823,078,954
bases for it).

### 5.1 The six test-pool pairs

Read from the library names and **confirmed by Ashley on 2026-12-03** ("pairs are
correct"):

| Tumor | Normal |
|---|---|
| `PM2083_Z1_Case_5-base` | `PM2083_BUF1_Ctrl_5-base` |
| `PM2124_Z1_Case_5-base` | `PM2124_BUF1_Ctrl_5-base` |
| `PM2401_Z1_Case_5-base` | `PM2401_BUF1_Ctrl_5-base` |
| `PM2439_Z1_Case_5-base` | `PM2439_SBUF1_Ctrl_5-base` |
| `PM3103_Z1_Case_5-base` | `PM3103_BUF1_Ctrl_5-base` |
| `PM3585_Z1_Case_5-base` | `PM3585_SBUF1_Ctrl_5-base` |

The other 23 libraries (six PM plasma libraries, six other cfDNA libraries, 11 `B`
libraries) are single-sample. A wrong pairing would still pass every gate below except
by eye, which is why the pairs are listed here and logged at start-up (4.2).

## 6. Acceptance gates

1. `nf-core pipelines lint` passes with the phase 1 exceptions only.
2. Unit tests, samplesheet tests and the stub run pass.
3. The dry run exits clean: 29 previews, no usage file, and the start-up log lists the
   six pairs of 5.1.
4. The PM2083 pair's usage file reads `5base: 31640842`.
5. `conversion_efficiency.tsv` of the real run has 13 library rows and the pooled row,
   and each library row equals that library's row in the accepted phase 1 table
   (`.../ecms7991/processed/results-dragenfivebase/`). The pooled row is over a
   different set of libraries and is not compared.
6. Each of the 12 paired libraries has its five kinds of file under `dragen/<sample>/`,
   and the BAM header of each names that library as its sample.
7. The Nextflow trace of the real run shows seven DRAGEN tasks, one attempt each.
8. A search of the work and results directories for the key string finds nothing.

## 7. What stays open

1. **Which systematic-noise file.** Illumina says to use its standard WGS files for
   5-base; they come in fresh-frozen and FFPE versions (a 9.6 GB download). Which
   applies depends on how the Study 1 tissue was preserved. Needed before the NovaSeq
   run, not for the build.
2. **`PASS` is not "somatic" in the small-variant file.** In `tn1-snv`, 24 records pass
   every filter. All 24 have three or more alternate reads in the normal, in repeat
   pile-ups near centromeres, and none carries the `SOMATIC` flag the header defines.
   The file also lists variants seen only in the normal. Why records pass on the
   normal's reads is not understood. The pipeline publishes the file as DRAGEN wrote it;
   how to read it is for whoever uses the calls, and should be settled on real depth or
   with Illumina.
3. **The 5-Base rate per gigabase**, still open from the phase 1 design.
4. **How MultiQC names a pair's two libraries** (3.3). The tumor appears under the
   pair's name and the normal under the pair's name with `_normal`. Renaming them, or
   leaving the pairs' mapping metrics out of MultiQC, is a choice for whoever reads the
   report.
5. **The limit on DRAGEN jobs is per process.** `--dragen_max_forks` bounds the
   single-library jobs and the pair jobs separately, so a samplesheet with both can run
   up to twice that many at once. The acceptance run used 2. Whether one limit across
   both is wanted before the NovaSeq run is open.
6. **A failed publish stops the run and kills tasks still running.** This is Nextflow's
   default and was so in phase 1; the sorting task adds a publisher that runs while
   DRAGEN jobs are in flight. Switching it off would trade a loud failure for a silent
   one. Not changed.
7. **The cache follows file timestamps.** Nextflow keys a task on the path, size and
   modification time of `bin/dragen_run.sh` and `assets/adapter_5base.fa`, so copying
   the code again between launches meters every library again even when the files are
   identical (`docs/usage.md`). Setting `cache 'lenient'` on the DRAGEN jobs would take
   the timestamp out of the key. Not changed.

## 8. Left to the builder

- Whether the pair job is a second process or a mode of `DRAGEN_FIVEBASE`, and how the
  two share the retry and preview logic (4.6).
- The output prefix used inside the task, and where the renaming and the split of
  `methyl_metrics.csv` happen.
- The language and place of the splitter. The existing helpers are standard-library
  Python in `bin/`.
- How the noise file reaches the task (staged, or passed as a path like the key file).
- How MultiQC shows a pair's mapping metrics, whose sections are prefixed `TUMOR` and
  `NORMAL`.
- File names inside `dragen/<tumor>_vs_<normal>/`.
- The wording of the new sections of `docs/usage.md` and `docs/output.md`, and the
  `CHANGELOG.md` entry.

## 9. Calls the agent made

Collected from the tags above, each reversible before the build:

1. A pair runs as one tumor-normal job in place of its two single-sample jobs.
2. A normal may be named by one tumor only; the other refusals of 4.2.
3. Both libraries of a pair must share a UMI layout.
4. The callers are Illumina's recipe: small variants, structural variants, copy number.
5. The noise file is an optional parameter, with a logged reminder when it is unset.
6. `--umi-enable false` is pinned if a free preview accepts it.
7. A paired library's files are published under single-sample names; the pair's own
   files, with usage, log and replay, go in `dragen/<tumor>_vs_<normal>/`.
8. The role in the metrics file is checked against the read groups before renaming.
9. The two DRAGEN jobs share one copy of the metering logic.
10. A samplesheet column the pipeline does not read stops the run, and the pairs are
    logged at start-up.
11. Sorting a pair's outputs is its own task, separate from the metered one.
12. The real acceptance run is 13 libraries (about 0.26 Gb), not the whole sheet.

An independent builder check was run on this document on 2026-12-01. Its four questions
are answered in 3.2 (the file listing), 4.2 (unknown columns), 5 (what acceptance
meters) and 5.1 (the pairs, since confirmed by Ashley).
