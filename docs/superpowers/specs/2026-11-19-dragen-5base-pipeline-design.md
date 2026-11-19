# dragen-nf: a DRAGEN 5-base Nextflow pipeline for cayuga (design, 2026-11-19)

Status: **draft, awaiting Ashley's approval.** Nothing is built until it is approved.
The spike it draws on is throwaway and lives on cayuga under
`/athena/elementolab/scratch/asd2007/sp/dragen-spike/`.

Tags used below: **[RULED by Ashley]** is a decision Ashley made in conversation on
2026-11-19. **[agent's call]** is a choice I made and can be overturned.
**[measured]** was observed on cayuga during the spike.

## 0. In one paragraph

A Nextflow pipeline, built from the current nf-core template, that runs Illumina DRAGEN
4.6.2 in software mode on cayuga through Slurm. Phase 1 takes a samplesheet of 5-base
FASTQs, runs DRAGEN's 5-base map/align and methylation recipe once per library, and
writes one table of per-library conversion rates from the lambda and pUC19 spike-ins,
each with a confidence interval. The structure leaves room for whole-genome depth and
tumor-normal somatic calling, which are not built in phase 1.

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
2. `conversion_efficiency.tsv`: one row per library with pUC19 CpG conversion
   (efficiency) and lambda conversion (off-target), raw counts, a Wilson 95% interval
   on each, and a flag against the Section 10.1 ranges (94.7 to 96.4%, 0.4 to 0.9%).
3. A MultiQC report carrying DRAGEN's mapping metrics and the conversion table.
4. The 5-base hash table built once from a FASTA, or supplied prebuilt.
5. A free dry-run mode that validates every DRAGEN command line without billing.
6. nf-core lint passing, with the exceptions in 4.7 recorded in `.nf-core.yml`.

**Designed for, not built in phase 1** **[RULED by Ashley: these come later]**

- 50x to 150x whole-genome libraries, with resources scaled to input size.
- Tumor-normal somatic calling from tumor and matched buffy coat.
- UMI-aware collapsing, once FASTQs arrive with UMIs in the read name.
- Germline calling, fragmentomics outputs, the Section 7.1a collapse metrics.

**Non-goals.** BCL conversion; RNA; containerising DRAGEN; cloud executors; the M9
scoring and fragfm analyses downstream.

**Anti-goals (failure even if the pipeline runs)**

- The API key appearing in a command line, a log, a work directory, or git.
- A crash that silently bills twice. Every real DRAGEN start is metered.
- FASTQs with inline UMIs processed as if they were clean.
- A result that cannot be traced to its DRAGEN version and exact arguments.

## 3. Constraints

**DRAGEN and licensing**

- DRAGEN 4.6.2 software mode is installed at
  `/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64` and runs from that
  path. It is a licensed binary, so it cannot be a container. **[measured]**
- The key is read from `DRAGEN_API_KEY_FILE`. Authentication succeeded that way, and
  the key never reached a command line or log. **[measured]**
- Runs are metered per sample in BioInsight Credits (about $1 each). Illumina's price
  list gives no 5-Base price; `--metering-preview` reports only "metered as a 5-Base
  product". The price per library is unknown.
- Building a hash table needs no licence and draws no credits. **[measured]**
- DRAGEN 4.6.2 rejects a linear reference for this recipe unless
  `--validate-pangenome-reference false` is set. **[measured]**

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
- The login node throttles bursts of short SSH connections. This affects driving the
  cluster remotely, not the pipeline.

**The data**

- Test-pool FASTQs carry their UMIs inline: 151 bp reads, no UMI in the read name, the
  first 7 bases drawn from about 120 sequences in 94 to 97.5% of reads, plus one linker
  base. Adapters are untrimmed. **[measured]**
- Production FASTQs should arrive with UMIs in the read name if the core applies
  `OverrideCycles U7N1Y143;I10;I10;U7N1Y143`. That request is drafted, not yet sent.

**Spike measurements [measured]**

| Step | Result |
|---|---|
| Hash table build, GRCh38 with `methyl_cg` | 10 min, 32 threads, 91 GB peak, 20 GB on disk |
| One library, 210k read pairs | 47 s wall, 56 GB peak, of which about 25 s is loading the hash table |
| Control cytosine report | Written per control and context with methylated and unmethylated counts, which is what an interval needs |
| First estimate, `PM2083_cfP1-cfP2_cfDNA_5-base` | pUC19 CpG 1,187 / 1,239 = 95.8%; lambda 233 / 15,885 = 1.47% (provisional, see 7.1) |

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

1. **`DRAGEN_BUILDHASHTABLE`** (local module). Runs
   `--build-hash-table true --ht-methylated-cg true` on `--fasta`. Skipped when
   `--dragen_index` points at a built table. No key is passed to it.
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
   - The recipe lives in `conf/modules.config` as `ext.args`: map/align, sort,
     duplicate marking, `--methylation-conversion illumina`, the cytosine report,
     `--validate-pangenome-reference false`.
   - For `inline` libraries the config adds the 8-base 5' trim and adapter trim. The
     exact arguments are not final (7.1).
   - The script raises the open-file limit, passes `--num-threads ${task.cpus}`, and
     points `--intermediate-results-dir` at node-local `/tmp`, removed on exit.
   - Emits the BAM and index, both cytosine reports, the M-bias reports, every metrics
     file, the DRAGEN log and replay file, and `versions.yml`.
4. **`CONVERSION_SUMMARY`** (local module, stdlib Python in the style of
   `pool_readcounts.py`). Reads each library's control cytosine report, sums counts by
   control and context, and computes the rates and Wilson intervals. A second step
   concatenates the rows into `conversion_efficiency.tsv` and a MultiQC table.
5. **`MULTIQC`** (nf-core module).

### 4.4 Billing guardrails **[agent's call]**

- **No automatic retry for DRAGEN processes.** The nf-core default retries exit codes
  130 to 145, and a DRAGEN abort exits 134, so the default would bill a second run
  unasked. DRAGEN processes get `maxRetries = 0` and `errorStrategy = 'finish'`.
- **Bounded concurrency.** `maxForks` for DRAGEN processes comes from a parameter,
  default 4.
- **Dry run.** `--dragen_metering_preview` appends `--metering-preview` to every DRAGEN
  call and stops the workflow after that step. It validates licence, reference and
  arguments for free.
- `-resume` reuses finished DRAGEN tasks, so a relaunch does not bill them again.

### 4.5 The key and the binary **[agent's call]**

`--dragen_api_key_file` is a path, exported as `DRAGEN_API_KEY_FILE` for DRAGEN
processes only. It is passed as a value, never staged as a file. The DRAGEN `bin`
directory comes from `--dragen_home` and is prepended to `PATH` for those processes.
Both defaults are set in the `cayuga` profile, not in the pipeline defaults.

### 4.6 Profiles and resources

- `conf/cayuga.config`: Slurm, `scu-cpu`, the queue limits from `wcm.conf`, DRAGEN path
  and key path.
- DRAGEN processes carry the label `dragen`: 32 CPUs, 256 GB, 2 h for phase 1.
  **[agent's call]** Whole-genome sizing is set when the first NovaSeq library is
  measured.
- Reference: the linear iGenomes NCBI GRCh38 FASTA that methylseq used, so the two
  pipelines share coordinates. DRAGEN adds its decoys and alt mask at build time.
  **[agent's call, see 8.3]**

### 4.7 nf-core lint exceptions

No container or conda environment for DRAGEN modules; no AWS test workflows; no
runnable `test` profile for DRAGEN itself, because it cannot run without a licence.

### 4.8 Outputs

```
results/
  dragen/<sample>/            BAM, cytosine reports, M-bias, metrics, log, replay
  conversion/conversion_efficiency.tsv
  multiqc/
  pipeline_info/
```

## 5. Testing

1. **Unit tests** for the layout check and the conversion summary. One fixture is the
   spike's control cytosine report, which must reproduce 1,187 / 1,239 and
   233 / 15,885. It holds spike-in counts only, no human sequence. **[agent's call]**
2. **Stub run** of the whole workflow with nf-test, locally and in CI. No DRAGEN.
3. **Dry run** on cayuga over all 35 libraries with `--dragen_metering_preview`. Free.
4. **One billed library**, then the other 34 on Ashley's word.

## 6. Acceptance gates for phase 1

1. `nf-core pipelines lint` passes with only the 4.7 exceptions.
2. Unit tests and the stub run pass.
3. The dry run over 35 libraries exits clean on cayuga.
4. `conversion_efficiency.tsv` has 35 rows, each with counts and intervals.
5. A search of the work and results directories for the key string finds nothing.
6. No DRAGEN task was started more than once for any library.

## 7. Open technical risk

### 7.1 The spike's billed run crashed, cause unproven

The one real run aborted after mapping with
`single_pass_cytosine_report.hpp line 64 -- cytosinePos >= readStartPos`, while writing
the human cytosine report. The control reports had already been written.

- **Leading hypothesis.** `--Aligner.clip-pe-overhang 2` hard-clips the 3' end of
  reads that run past their mate. On a reverse-strand read that moves the start
  position to the right, after methylation positions were computed. The assertion fails
  in exactly that direction. DRAGEN also warned that the flag "overrides value computed
  by host software".
- **Against it.** Illumina's own 5-base recipe recommends that flag when reads carry
  UMIs and collapsing is off. The 4.6.2 release notes list no matching known issue.
- **Other differences from the recipe:** DRAGEN-side fixed-length and adapter trimming;
  `--mbias-report-include-overlaps true`; the linear reference.
- **Test.** One run with only the overhang flag removed. It is billed.
- **Plan B.** Normalise inline-UMI FASTQs before DRAGEN (move the UMI to the read name,
  trim adapters), so DRAGEN receives what Illumina documents and runs the plain recipe.

The first task of the build plan resolves this before the module's default arguments
are fixed.

### 7.2 Not yet seen

`*.methyl_metrics.csv` was never written, so its format is unknown. The design does not
depend on it: the conversion table is computed from the control cytosine report.

## 8. Open for Ashley (answers change what gets built)

1. **One more billed run** to test 7.1. Asked 2026-11-19, not yet answered.
2. **Price.** What the failed run cost, from the Usage Explorer (run UUID
   `e589e78a-8b42-4392-be77-665e7f9490b8`). It decides whether 35 nano libraries are
   worth running individually.
3. **Reference.** Linear GRCh38 from iGenomes, as in 4.6, or Illumina's own hg38 build.
   The choice fixes coordinates for every downstream comparison.
4. **Remote.** Sibling repos live under `SignPostCancerAnalytics`. Proposed:
   `SignPostCancerAnalytics/dragen-nf`, private.

## 9. Left to the builder

- The pipeline name. nf-core names are lowercase letters only; `dragenfivebase` under a
  `signpost` prefix is a suggestion.
- nf-core template version and which optional template features to keep.
- The threshold that separates `inline` from "anything else" in 4.3 step 2.
- File names inside `results/dragen/<sample>/`.
- How the dry-run mode short-circuits the steps after DRAGEN.

## 10. Calls the agent made

Collected from the tags above, each reversible before the build:

1. Lanes are rows sharing a `sample`; DRAGEN always reads a generated fastq list.
2. A UMI-layout check gates every library.
3. DRAGEN processes never retry, and run at most 4 at a time by default.
4. A free dry-run mode exists as a pipeline parameter.
5. The key is passed by path through the environment, set in the `cayuga` profile.
6. Phase-1 resources: 32 CPUs, 256 GB, 2 h per DRAGEN task.
7. The reference is the linear iGenomes GRCh38 FASTA.
8. The spike's control report is committed as a test fixture.
