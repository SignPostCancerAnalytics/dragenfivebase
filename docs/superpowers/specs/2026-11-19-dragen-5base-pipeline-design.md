# dragenfivebase: a DRAGEN 5-base Nextflow pipeline for cayuga (design, 2026-11-19)

Status: **built, accepted on cayuga and reviewed on 2026-11-19** (7.5, 4.5a). Approved by Ashley on 2026-11-19, with two rulings folded in below: the
base-quality threshold is 30 (4.3, 8.1) and the reference is Illumina's hg38 build (4.7,
8.2). An independent builder check was run before approval. The build plan is
`docs/superpowers/plans/2026-11-19-dragen-5base-pipeline.md`.

The spike this draws on is throwaway. Its scripts and small result files are kept in
`spike/2026-11-19/`; the full outputs are on cayuga under
`/athena/elementolab/scratch/asd2007/sp/dragen-spike/`.

Tags: **[RULED by Ashley]** is a decision Ashley made in conversation on 2026-11-19.
**[agent's call]** is a choice I made and can be overturned. **[measured]** was observed
on cayuga during the spike.

## 0. In one paragraph

A Nextflow pipeline, built from the current nf-core template, that runs Illumina DRAGEN
4.6.2 in software mode on cayuga through Slurm. Phase 1 takes a samplesheet of 5-base
FASTQs, runs DRAGEN's 5-base map/align and methylation recipe once per library, and
writes one table of per-library conversion rates from the lambda and pUC19 spike-ins,
each with a confidence interval. The structure leaves room for whole-genome depth and
tumor-normal somatic calling, which are phase 2 and not built now.

## 1. Why

- **Now.** Study 1 AV needs per-library conversion efficiency (report Section 10.1,
  README open item 4). The 35 MiSeq nano test-pool libraries (EC-MS-7991, runs 160 to
  162) are the first 5-base data in hand. **[RULED by Ashley: conversion efficiency
  first]**
- **Next.** DRAGEN is the planned caller for the 42-library NovaSeq X run (sequencing
  30 November, data 7 December). The test pools are the rehearsal.
- **No existing pipeline fits.** seqeralabs/nf-dragen is a proof of concept for AWS
  Batch FPGA instances, idle on master since March 2025, hardwired to
  `--lic-server user:password`, which software mode rejects. Illumina's ICA pipeline is
  not Slurm on cayuga.

## 2. Goals, non-goals, anti-goals

**Goals, phase 1 (build now)**

1. Samplesheet in, one DRAGEN 5-base run per library on Slurm, outputs published per
   library.
2. `conversion_efficiency.tsv`: one row per library, plus one pooled row, with the
   rates defined in 4.4, raw counts, a Wilson 95% interval on each, and a flag against
   the Section 10.1 ranges (94.7 to 96.4%, 0.4 to 0.9%).
3. A MultiQC report carrying DRAGEN's mapping metrics and the conversion table.
4. The 5-base hash table supplied prebuilt (4.7). Building one from a FASTA was in the
   first draft and is dropped: the approved reference is a pangenome table that only
   Illumina distributes. **[agent's call, follows from 8.2]**
5. A free dry-run mode that validates every DRAGEN command line without metering.
6. nf-core lint passing, with the exceptions in 4.8 recorded in `.nf-core.yml`.

**Phase 2, designed for and not built now** **[RULED by Ashley: these come "down the
line"]**

- 50x to 150x whole-genome libraries, with resources scaled to input size.
- Tumor-normal somatic calling from tumor and matched buffy coat.
- UMI-aware collapsing, once FASTQs arrive with UMIs in the read name.
- A durable guard against re-running a finished library (4.5).
- Germline calling, fragmentomics outputs, the Section 7.1a collapse metrics.

Phase 2 is needed when the NovaSeq data lands on 7 December. Phase 1 ships first, on
its own. **[agent's call]**

**Non-goals.** BCL conversion; RNA; containerising DRAGEN; cloud executors; the M9
scoring and fragfm analyses downstream.

**Anti-goals (failure even if the pipeline runs)**

- The API key appearing in a command line, a log, a work directory, or git.
- A crash that silently meters the same library twice.
- FASTQs with inline UMIs processed as if they were clean.
- A result that cannot be traced to its DRAGEN version and exact arguments.

## 3. Constraints

**DRAGEN and licensing**

- DRAGEN 4.6.2 software mode is installed at
  `/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64` and runs from that
  path. It is a licensed binary, so it cannot be a container. **[measured]**
- The key is read from `DRAGEN_API_KEY_FILE`. Authentication succeeded that way, and
  the key never reached a command line or log. **[measured]**
- **5-base usage is metered in bases, not per sample.** Each run writes
  `Software_run_*_usage.txt` (`5base: 63495802` for a 210k-pair library, equal to its
  input bases), and `metrics.json` records the same figure with units `bases`.
  **[measured]** Illumina's price list exempts 5-Base from its per-sample tiers and
  does not give the rate per gigabase.
- Building a hash table needs no licence and is not metered. **[measured]**
- `--metering-preview` validates licence, reference and arguments, then exits without
  metering. It also accepts options that `--help` does not list. **[measured]**
- DRAGEN 4.6.2 rejects a linear reference for this recipe unless
  `--validate-pangenome-reference false` is set. **[measured]**
- **The controls need nothing in the reference.** With
  `--methylation-conversion illumina`, DRAGEN loads lambda and pUC19 at run time from
  its own `resources/control_genomes/5b_genome_controls.fa`. The contigs are named
  `lambda_unmethylated_control` and `puc19_methylated_control`. **[measured]**

**Cayuga**

- Slurm partition `scu-cpu`: nodes with 112 or more cores and 512 GB or more, Rocky
  8.10, AVX2 and AVX-512, outbound HTTPS to `license.dragen.illumina.com`. **[measured
  on c0014, c0015, c0020, c0022]**
- DRAGEN needs at least 16 threads and 120 GB (256 GB recommended for 5-base) and 72,000
  open files. The soft limit is 1,024, the hard limit 131,072, so each task must raise
  it. **[measured]**
- DRAGEN ignores the Slurm allocation and sees the whole node (128 threads, 503 GB), so
  the thread count must be passed explicitly. **[measured]**
- Nextflow 26.04.1 is installed for the user. The prior methylseq run used
  `executor = 'slurm'`, `queue = 'scu-cpu'`, `queueSize = 300`,
  `submitRateLimit = '30/1min'`.

**The data**

- Test-pool FASTQs carry their UMIs inline: 151 bp reads, no UMI in the read name, the
  first 7 bases drawn from about 120 sequences in 94 to 97.5% of reads, plus one linker
  base. Adapters are untrimmed. **[measured]**
- Production FASTQs should arrive with UMIs in the read name if the core applies
  `OverrideCycles U7N1Y143;I10;I10;U7N1Y143`. The request to the core is drafted.

**Spike measurements [measured]**

| Step | Result |
|---|---|
| Hash table build, GRCh38 with `methyl_cg` | 10 min, 32 threads, 91 GB peak, 20 GB on disk |
| One library, 210k read pairs | 62 s wall, 56 GB peak; about 25 s is loading the hash table |
| Trimming | 100% of reads lose 8 bases at the 5' end; the adapter is trimmed from 12% of R1 |
| Mapping | 97.7% mapped, 93.6% properly paired, 0.02% duplicates |
| Sample CpG methylation | 70.7%, inside the 70 to 80% Section 10.3 expects |
| `methyl_metrics.csv` | Rows `METHYL QC,<control>,<metric>,<count>` give methylated and unmethylated counts per context for each control |

## 4. The design

### 4.1 Approach **[RULED by Ashley: A]**

| | Approach | Why chosen or not |
|---|---|---|
| **A** | New pipeline from the current nf-core template, local DRAGEN modules, a `cayuga` profile | Chosen. Lints, validates input, grows by adding modules |
| B | Fork seqeralabs/nf-dragen | Older template, AWS Batch plumbing, and both modules that matter would be rewritten |
| C | ICA through `icav2` | Not Slurm on cayuga, and it uploads patient FASTQs. Kept only as a possible cross-check |

### 4.2 Samplesheet

`sample,fastq_1,fastq_2`, the shape of the existing
`Study1AV/06-test-pool/samplesheet.csv`, whose empty `genome` column is tolerated.
Rows sharing a `sample` are lanes of one library. **[agent's call]** Columns `patient`
and `status` (0 normal, 1 tumor, as in nf-core/sarek) are reserved for tumor-normal and
are not read in phase 1.

### 4.3 Steps

1. **The hash table is an input.** `--dragen_index` points at a prebuilt table that
   holds a `methyl_cg` sub-table, and the run stops at start-up if it does not. Nothing
   about the controls goes into the table (section 3). The spike's build script stays
   in `spike/` as a record.
2. **`FASTQ_UMI_LAYOUT`** (local module, a short stdlib Python script). Samples the
   start of each FASTQ pair and classifies it:
   - `header`: the read name ends in a `UMI1+UMI2` field.
   - `inline`: no such field, and the 120 commonest leading 7-mers cover most reads.
   - anything else stops the run with a message naming the file.
   The layout is attached to the sample's `meta`. **[agent's call: this is the check
   against the third anti-goal]**
3. **`DRAGEN_FIVEBASE`** (local module). One DRAGEN start per library.
   - Input reaches DRAGEN as a generated `fastq_list.csv`, so one lane and many lanes
     take the same path. **[agent's call]**
   - The recipe lives in `conf/modules.config` as `ext.args`. The arguments proven in
     the spike are: `--enable-map-align true`, `--enable-map-align-output true`,
     `--enable-sort true`, `--enable-duplicate-marking true`,
     `--methylation-conversion illumina`, `--methylation-generate-cytosine-report true`,
     `--mbias-report-include-overlaps true`.
   - `--methylation-baseq-threshold` comes from the parameter
     `--methylation_baseq_threshold`, default 30. **[RULED by Ashley: 30]**
   - `--validate-pangenome-reference false` was needed for the spike's linear table and
     is not passed with the pangenome table (7.4).
   - `inline` libraries add `--read-trimmers fixed-len,adapter`, `--trim-r1-5prime 8`,
     `--trim-r2-5prime 8`, and `--trim-adapter-read1` and `--trim-adapter-read2`
     pointing at a FASTA holding `CTGTCTCTTATACACATCT`, shipped in `assets/`.
   - **`--Aligner.clip-pe-overhang` is never passed** (7.1).
   - `header` libraries run the same recipe without the trim arguments and without UMI
     collapsing. That path stays untested until re-demultiplexed FASTQs exist, and the
     pipeline says so in its log. **[agent's call]**
   - The script raises the open-file limit, passes `--num-threads ${task.cpus}`, and
     points `--intermediate-results-dir` at node-local `/tmp`, removed on exit.
   - Emits the BAM and index, both cytosine reports, the M-bias reports, every metrics
     file, the usage file, the DRAGEN log and replay file, and `versions.yml`.
4. **`CONVERSION_SUMMARY`** (local module, stdlib Python in the style of
   `pool_readcounts.py`). Parses the `METHYL QC` rows of each library's
   `methyl_metrics.csv` and computes the rates in 4.4. A second step concatenates the
   rows, adds the pooled row, and writes `conversion_efficiency.tsv` and a MultiQC
   table.
5. **`MULTIQC`** (nf-core module).

### 4.4 What the table reports **[agent's call]**

| Column | Definition |
|---|---|
| `efficiency` | pUC19, CpG context: methylated / (methylated + unmethylated) |
| `off_target_cpg` | lambda, CpG context, same ratio |
| `off_target_all` | lambda, CpG, CHG and CHH pooled |
| counts | numerator and denominator behind each rate |
| intervals | Wilson 95% on each rate |
| flags | per rate: `below` or `above` when the whole interval lies outside the Section 10.1 range, otherwise `consistent`; `low_n` when the denominator is under a parameter |

- The flag for off-target conversion uses `off_target_cpg`, because the LoD model's `F`
  is a per-CpG rate. `off_target_all` is reported beside it.
- The pooled row sums counts over every library in the samplesheet. It is the row to
  read for a nano run (7.3).
- The expected ranges and the `low_n` threshold are parameters.

### 4.5 Metering guardrails **[agent's call]**

- **No automatic retry for DRAGEN processes.** The nf-core default retries exit codes
  130 to 145, and a DRAGEN abort exits 134, so the default would meter a second run
  unasked. DRAGEN processes get `maxRetries = 0` and `errorStrategy = 'finish'`.
- **Bounded concurrency.** `maxForks` for DRAGEN processes comes from a parameter,
  default 4.
- **Dry run.** `--dragen_metering_preview` appends `--metering-preview` to every DRAGEN
  call and stops the workflow after that step.
- **Phase 1 relies on `-resume`** to avoid re-running finished libraries. Editing the
  recipe invalidates that cache and reruns everything, which costs about 1 Gb of usage
  for all 35 nano libraries. That is acceptable now and is not acceptable at
  whole-genome scale, so phase 2 adds a guard that refuses to start a library whose
  published results exist unless forced.

### 4.5a Amendments after the build and its review (2026-11-19)

- **A licence refusal is retried inside the task.** **[RULED by Ashley: "DRAGEN tasks
  not retrying seems not ideal, if a retry would fix a failed job"]** Nextflow still
  never retries a DRAGEN task. Inside the task script, DRAGEN is called again, up to
  three times a minute apart, only when all three hold: its output has the
  licence-server refusal line, it has no licence success line, and no usage file
  exists. Every other failure is still attempted once. Whether a run that crashes
  mid-analysis is billed is not known; until it is, retries go no wider.
- **The dry run stays opt-in.** **[RULED by Ashley]** The default of
  `dragen_metering_preview` is `false`. When a value is given, only an explicit false
  is a real run.
- **A dry-run request cannot be lost on the way.** A parameter name the schema does not
  know stops the run at start-up. The switch is read once, in `main.nf`, and reaches
  the module as an input; the module puts `--metering-preview` first on the command
  line and refuses an `ext.args` that names the flag or contains shell syntax.
- **The launcher resumes its own session.** `scripts/cayuga_launch.sh` passes
  `-resume <session id>` for the session it started for the same samplesheet and
  output directory, refuses to start over a live run, and keeps earlier output. A new
  launch directory, or a moved checkout, still has no cache; the durable guard remains
  phase 2.

### 4.6 The key and the binary **[agent's call]**

`--dragen_api_key_file` is a path, exported as `DRAGEN_API_KEY_FILE` for DRAGEN
processes only. It is passed as a value, never staged as a file. The DRAGEN `bin`
directory comes from `--dragen_home` and is prepended to `PATH` for those processes.
Both defaults are set in the `cayuga` profile, not in the pipeline defaults.

### 4.7 Profiles and resources

- `conf/cayuga.config`: Slurm, `scu-cpu`, the queue limits from `wcm.conf`, DRAGEN path
  and key path.
- DRAGEN processes carry the label `dragen`: 32 CPUs, 256 GB, 2 h for phase 1.
  **[agent's call]** Whole-genome sizing is a phase 2 item, set when the first NovaSeq
  library is measured.
- Reference: Illumina's hg38 v6 build **[RULED by Ashley]**, as the prebuilt pangenome
  hash table `hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1` (hash table
  version 12, for DRAGEN 4.5 and 4.6), unpacked on cayuga under
  `/athena/elementolab/scratch/asd2007/sp/reference/dragen/`.
  - Illumina publishes two v6 tables for hg38, pangenome and linear, on the same
    alt-masked hg38 coordinates. The pangenome one is used because DRAGEN asks for it
    for this recipe. **[agent's call]**
  - Primary-chromosome coordinates match the GRCh38 that methylseq used.
  - Whether the phase 2 somatic workflow wants the linear v6 table is a phase 2 check.
    The index path is a parameter, so that is a download, not a redesign.

### 4.8 nf-core lint exceptions

No container or conda environment for DRAGEN modules; no AWS test workflows; no
runnable `test` profile for DRAGEN itself, because it cannot run without a licence.

### 4.9 Outputs

```
results/
  dragen/<sample>/            BAM, cytosine reports, M-bias, metrics, usage, log, replay
  conversion/conversion_efficiency.tsv
  multiqc/
  pipeline_info/
```

## 5. Testing

1. **Unit tests** for the layout check and the conversion summary. The fixtures are the
   spike's `methyl_metrics.csv` files, which hold counts only, no sequence. They test
   the parser, so the reference they were made with does not matter. **[agent's call]**
   - `run2-no-overhang` must reproduce 1,187 / 1,239 for pUC19 CpG, 51 / 4,154 for
     lambda CpG and 233 / 15,885 for lambda pooled.
   - `run3-baseq30` must reproduce 1,138 / 1,186, 35 / 3,896 and 182 / 14,887.
2. **Stub run** of the whole workflow with nf-test, locally and in CI. No DRAGEN.
3. **Dry run** on cayuga over all 35 libraries with `--dragen_metering_preview`.
4. **One real library** on cayuga must reproduce the spike's counts for that library
   exactly, then the other 34.

## 6. Acceptance gates for phase 1

1. `nf-core pipelines lint` passes with only the 4.8 exceptions.
2. Unit tests and the stub run pass.
3. The dry run over 35 libraries exits clean on cayuga.
4. The pipeline's row for `PM2083_cfP1-cfP2_cfDNA_5-base` matches spike run 4, the
   direct DRAGEN run made with the approved reference and threshold (7.4).
5. `conversion_efficiency.tsv` has 35 library rows and the pooled row, each with counts
   and intervals.
6. A search of the work and results directories for the key string finds nothing.
7. The Nextflow trace of the acceptance run shows one attempt per DRAGEN task.

## 7. What the spike settled, and what it left

### 7.1 The crash was the overhang flag **[measured]**

Run 1 aborted while writing the human cytosine report with
`single_pass_cytosine_report.hpp line 64 -- cytosinePos >= readStartPos`. Run 2 changed
one thing, removing `--Aligner.clip-pe-overhang 2`, and finished normally. Illumina's
5-base recipe recommends that flag when reads carry UMIs and collapsing is off, so this
is worth reporting to Illumina. The replay file is
`runs/run1-overhang2-FAILED/dragen_replay_1795068075167_658183.json` on cayuga.

**Consequence.** On fragments shorter than the read, the mate's 8 UMI and linker bases
stay on the 3' end after adapter trimming. That is immaterial to the control rates. It
matters for methylation calls on cfDNA and is a phase 2 item, to be handled by UMI
collapsing or by `--methylation-reporting-exclude-read-bases`.

### 7.2 First conversion numbers, one library **[measured]**

`PM2083_cfP1-cfP2_cfDNA_5-base`, run 2 against run 3 (the same run with
`--methylation-baseq-threshold 30` as the only change):

| Rate | No quality threshold | Base quality 30 or more | Section 10.1 |
|---|---|---|---|
| pUC19 CpG (efficiency) | 1,187 / 1,239 = 95.8% | 1,138 / 1,186 = 96.0% | 94.7 to 96.4% |
| lambda CpG (off-target) | 51 / 4,154 = 1.23% | 35 / 3,896 = 0.90% | 0.4 to 0.9% |
| lambda, all contexts | 233 / 15,885 = 1.47% | 182 / 14,887 = 1.22% | 0.4 to 0.9% |

Sequencing error accounts for part of the apparent off-target rate, not all of it, and
the rate is lower at CpG than elsewhere. Which threshold the pipeline uses is 8.1.

### 7.3 Per-library precision on the nano runs

This 210k-pair library yields 1,239 pUC19 CpG observations, an interval about 2.3
points wide, against an expected range 1.7 points wide. The smallest test-pool library
has a tenth of the reads. Per-library flags on the nano runs will therefore mostly read
`consistent` with wide intervals; the pooled row is the informative one.

### 7.4 Run 4: the approved reference and threshold **[measured]**

After approval, the same library was run once more against Illumina's hg38 v6 pangenome
table with `--methylation-baseq-threshold 30` (job 3980184). A free metering preview
passed first, with no `--validate-pangenome-reference` override.

| | Run 3, linear iGenomes table | Run 4, Illumina hg38 v6 pangenome |
|---|---|---|
| pUC19 CpG | 1,138 / 1,186 | 1,138 / 1,186 |
| lambda CpG | 35 / 3,896 | 35 / 3,896 |
| lambda, all contexts | 182 / 14,887 | 182 / 14,887 |
| Sample CpG methylation | 70.85% | 70.84% |
| Mapped reads | 97.73% | 97.92% |
| Properly paired | 93.60% | 93.74% |
| Wall time, peak memory | 67 s, 56 GB | 174 s, 72 GB |

- The control counts do not move with the reference, so the conversion numbers in 7.2
  stand. Run 4 is the baseline for acceptance gate 4.
- The pangenome table is 38 GB on disk and takes longer to load, which is most of each
  nano library's run time. 32 CPUs, 256 GB and 2 h (4.7) still hold.
- Usage was again 63,495,802 bases. Five real runs have now been made on this library:
  one crashed, four completed.
- The table's SHA-256 as downloaded is
  `4f5d1dbc8c4c934d15ef3d415d545c832d7fd9f3a1fbb7d83e4b14f90becbd93`; the fetch script
  is `spike/2026-11-19/scripts/fetch_illumina_hg38.sbatch`.

### 7.5 Phase 1 acceptance on cayuga, 2026-11-19 **[measured]**

Run with the code at commit `70e6fd0`, before the review's fix wave.

- **Dry run:** 35 of 35 previews passed with no usage file. All 35 libraries carry
  inline UMIs.
- **Baseline:** the pipeline's row for `PM2083_cfP1-cfP2_cfDNA_5-base` equals spike run
  4 exactly (1,138 / 1,186; 35 / 3,896; 182 / 14,887).
- **Full sheet:** one library was refused once by the licence server (`HTTP error 403:
  Forbidden (API Key 'wcm-cayuga' must only have DRAGEN scopes.)`) after 16 others had
  finished. The run stopped, nothing was retried, and one resume completed the
  remaining 18 from cache. 35 usage files, one per library; 823,078,954 bases in all.
- **Pooled result, base quality 30 or more:** efficiency 17,408 / 18,151 = 95.91%
  (95.61 to 96.19), inside 94.7 to 96.4%. Off-target at CpG 646 / 57,060 = 1.13% (1.05
  to 1.22), above 0.4 to 0.9%. Off-target over all contexts 1.26% (1.22 to 1.31).
- **Per library:** efficiency 25 consistent, 5 above, 2 below, 3 `low_n`; off-target at
  CpG 23 consistent, 11 above, 1 `low_n`.
- **The off-target rate is flat along the read** (1.05 to 1.46% in eight position bins),
  equal in read 1 and read 2 (1.27% and 1.28%), and present in every context, so it does
  not look like a trimming artefact.
- The accepted MultiQC report lists no tool versions (a caching defect, since fixed);
  each library's DRAGEN log carries the command line.
- The table and report are in `results/phase1/` (not tracked) and on cayuga under
  `.../ecms7991/processed/results-dragenfivebase/`.

## 8. Ashley's rulings, and what stays open

1. **Base-quality threshold for methylation calls: 30.** **[RULED by Ashley]** DRAGEN's
   default is none. A threshold of 30 moved lambda CpG from 1.23% to 0.90% (7.2). It is
   a parameter with default 30.
2. **Reference: Illumina's hg38 build.** **[RULED by Ashley]** Details in 4.7.
3. **The 5-Base rate per gigabase.** Still open, and not needed for phase 1. The NovaSeq
   run is about 15,100 Gb (50.04B read pairs at 2 x 151), so the rate sets the cost of
   phase 2.

Settled since the first draft: the remote is `SignPostCancerAnalytics/dragenfivebase`,
private, created 2026-11-19 as `dragen-nf` and renamed the same day so that the
repository and the pipeline share a name **[RULED by Ashley]**; further metered spike runs were authorised by Ashley
("do more billed runs as needed").

## 9. Left to the builder

- The pipeline name: `dragenfivebase`, organisation `SignPostCancerAnalytics`. nf-core
  names are lowercase letters only, so the repository took the pipeline's name.
- nf-core template version and which optional template features to keep.
- The threshold that separates `inline` from "anything else" in 4.3 step 2.
- File names inside `results/dragen/<sample>/`.
- How the dry-run mode short-circuits the steps after DRAGEN.
- How the MultiQC table is wired (custom content or a module config).

## 10. Calls the agent made

Collected from the tags above, each reversible before the build:

1. Phase 1 ships alone; whole-genome sizing, the re-run guard, collapsing and
   tumor-normal are phase 2.
2. Lanes are rows sharing a `sample`; DRAGEN always reads a generated fastq list.
3. A UMI-layout check gates every library; `header` runs the plain recipe uncollapsed.
4. The table's three rates, its interval-based flags, and the pooled row (4.4).
5. DRAGEN processes never retry, and run at most 4 at a time by default.
6. A free dry-run mode exists as a pipeline parameter.
7. The key is passed by path through the environment, set in the `cayuga` profile.
8. Phase-1 resources: 32 CPUs, 256 GB, 2 h per DRAGEN task.
9. Of Illumina's two hg38 v6 tables, the pangenome one is used, and the pipeline no
   longer builds a table from a FASTA.
10. The spike's `methyl_metrics.csv` files are the unit-test fixtures.
