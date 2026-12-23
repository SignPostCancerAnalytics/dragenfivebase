# SignPostCancerAnalytics/dragenfivebase: Usage

Every real run of this pipeline is metered by Illumina and costs money. Always start with a dry run, which is free, and read its result before you start a real run. Both are started with `scripts/cayuga_launch.sh` on the WCM cluster cayuga.

## Quick start on cayuga

From a login shell on cayuga, in a checkout of this repository:

```bash
# 1. Dry run: free. DRAGEN checks the licence, reference and arguments, and the pipeline stops there.
scripts/cayuga_launch.sh /path/to/launch/preview /path/to/samplesheet.csv /path/to/results-preview \
    --dragen_metering_preview

# 2. Real run: metered. Start it only after the dry run finished cleanly.
scripts/cayuga_launch.sh /path/to/launch/run /path/to/samplesheet.csv /path/to/results \
    --dragen_metering_preview false
```

The launcher starts Nextflow in the background and returns. Follow a run with `tail -f /path/to/launch/run/nextflow.out`.

## Dry run and real run

`--dragen_metering_preview` switches the run between the two modes:

| How you start it                                                          | What happens                                                                                                                                                                                                                                                                                                       |
| ------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `--dragen_metering_preview` (or with any value other than `false`)        | Dry run. Every DRAGEN call gets `--metering-preview`: DRAGEN checks the licence, the reference and the arguments, names the product the run would be metered as, and stops without analysing or charging. It gives no number of bases. The workflow stops after DRAGEN: no conversion table and no MultiQC report. |
| `--dragen_metering_preview false`, or the flag left out (default `false`) | Real run. DRAGEN aligns and calls methylation for every library, and each library is metered.                                                                                                                                                                                                                      |

Only an explicit `false` (in any case, so `FALSE` too) starts a real run. Any other value that the schema accepts, such as `true` or `TRUE`, gives a free dry run; a value it rejects, such as `1`, stops the run at start-up. A misspelt parameter name is not a dry run either: `--dragen_metering_prevew`, or `--dragen-metering-preview` written with DRAGEN's hyphens, stops the run at start-up, before any task starts, as does any parameter the pipeline does not know. Leaving the flag out starts a real run, because the default is `false`. Write `--dragen_metering_preview false` when you mean a real run, so the command says so.

The pipeline adds `--metering-preview` to the DRAGEN command itself, as DRAGEN's first argument; it is not part of the DRAGEN recipe in `ext.args`. Both DRAGEN processes, `DRAGEN_FIVEBASE` for single libraries and `DRAGEN_FIVEBASE_TUMORNORMAL` for pairs, read the same `ext.args`, `ext.licence_attempts`, `ext.licence_retry_wait` and `ext.open_files`. The recipe is set under the selector `DRAGEN_FIVEBASE|DRAGEN_FIVEBASE_TUMORNORMAL` in `conf/modules.config`; set yours under the same selector, because a config that overrides one process alone gives pairs and single libraries different recipes. A config that sets `ext.args` replaces the whole recipe, including `--methylation-baseq-threshold`, so start from the recipe in `conf/modules.config` and add to it, on one line. The recipe may hold only DRAGEN options: one that contains a newline, a carriage return, `#`, `;`, `|`, `&`, a backtick or `$(`, or `--metering-preview` itself, is refused before DRAGEN starts. So such a config cannot turn a dry run into a real run.

After a dry run, check that it exited cleanly and that DRAGEN accepted every library and every pair. The DRAGEN log of each single library, `dragen/<sample>/dragen_run_*.log`, and of each tumor-normal pair, `dragen/<tumor>_vs_<normal>/dragen_run_*.log`, should hold `This run will be metered as a 5-Base product.` and `Dry run requested: skipping run, no metering record emitted.` These commands list every log, of single libraries and pairs alike, that lacks either line, so both must print nothing:

```bash
grep -L 'This run will be metered as a 5-Base product' OUTDIR/dragen/*/dragen_run_*.log
grep -L 'Dry run requested' OUTDIR/dragen/*/dragen_run_*.log
```

Also check that there is one `dragen/<sample>/` directory for each single library and one `dragen/<tumor>_vs_<normal>/` directory for each pair in the samplesheet; a dry run writes no directory for a library of a pair. Only then start the real run. The size of the real run's charge comes from its input bases, as the next section explains.

### What a real run costs

Illumina meters 5-Base usage in bases. In the first measured run, a library of 210,000 read pairs was metered at 63,495,802 bases, which equals its input bases, so expect a library to be metered for its input bases. The 35 libraries of the test pool were metered for 823,078,954 bases in total. Illumina's price list does not give the rate per gigabase, so this document cannot turn usage into a price.

Each finished single library writes its metered usage to `dragen/<sample>/Software_run_*_usage.txt`, and each finished pair writes one usage file, covering both of its libraries, to `dragen/<tumor>_vs_<normal>/Software_run_*_usage.txt`.

### When a DRAGEN task fails

Nextflow never retries a failed DRAGEN task. The DRAGEN tasks have `maxRetries = 0` and `errorStrategy = 'finish'`: after a failure no new tasks start, the running ones finish, and the run ends as failed. The one repeat happens inside the task, for a licence refusal that comes before the run is licensed; the next section describes it. Every other DRAGEN failure is never retried, because a run that fails after DRAGEN licensed it, such as a crash part-way through the analysis, may already have been billed, and a repeat would be billed again. Whether such a run is billed is not known yet.

To continue, run the same launcher command again, with the same `LAUNCH_DIR`. The launcher looks in `LAUNCH_DIR/.nextflow/history` for the session it started there for the same repository, samplesheet and outdir, and resumes that session with `-resume <session-id>`. Libraries that already finished are taken from that session's cache and are not metered again; only the failed library and the ones that never started run again. Paths are compared as absolute physical paths, so `out/`, `./out` and a relative path given from another directory all name the same outdir. If the launch directory has history but no such session, the launcher stops instead of starting over and lists the samplesheet and outdir of each session it did start there; pass those to continue. A new `LAUNCH_DIR` has no cache, so every library in it is metered again.

`LAUNCH_DIR` is for the launcher only. Nextflow's own `-resume` without a session ID resumes whatever ran last in the directory, so a `--help` or a dry run started there by hand would make it miss the cache; the launcher never uses it, and refuses a `-resume` among its extra arguments.

The cache is lost, and every library runs again and is metered again (823,078,954 bases for the 35-library test pool), when:

- the run starts in a new `LAUNCH_DIR`;
- the checkout is moved or cloned again, even with no change to its files;
- the DRAGEN recipe changes (the arguments in `conf/modules.config`, `--methylation_baseq_threshold` or the DRAGEN module), or the reference; for pairs, so does `--dragen_vc_systematic_noise`;
- the CPUs a DRAGEN task gets change, because DRAGEN's `--num-threads` is the task's CPU count;
- `bin/dragen_run.sh` or `assets/adapter_5base.fa` gets a new modification time. Nextflow identifies these files by path, size and modification time, so copying the code again with new timestamps makes every DRAGEN task run, and be metered, again, even when the files are byte-identical. Copy the code once per run directory.

Changing a library's FASTQs, their lane order or its sample name reruns that library. Naming a normal for a library, or removing one, reruns both libraries, as a pair or on their own.

Before you relaunch after a failure, look in the work directory of each failed DRAGEN task; `nextflow.out` and `.nextflow.log` give its path. A `Software_run_*_usage.txt` there means DRAGEN finished that library and it was metered.

At most four tasks of each DRAGEN process run at once. The limit applies to each process on its own, so a samplesheet with pairs and single libraries can run up to twice that many DRAGEN jobs at once. Change it with `--dragen_max_forks` on the command line or in a `-params-file`; a value set in a `-c` config file is ignored.

### After a licence refusal

A licence refusal looks like this: DRAGEN exits with status 134 within seconds of starting, and its output holds a line that starts `LM server returned HTTP error 403`. In the one refusal seen so far, during the acceptance run, that line said the key had the wrong scopes, yet tasks that started at the same moment with the same key were accepted, and a relaunch with nothing changed completed every library. It looked transient, so there was nothing to fix before the relaunch.

The DRAGEN task retries such a refusal itself. It calls DRAGEN up to three times in all, a minute apart, and calls it again only when all of these hold for the call that failed:

- its output has the refusal line, `LM server returned HTTP error`;
- its output does not have `License Authentication Success`, so the refusal came before the run was licensed;
- the work directory has no `Software_run_*_usage.txt`, so nothing was metered.

Any other failure ends the task at once with DRAGEN's own exit status. Each call's output is kept in the work directory as `dragen_attempt_1.out`, `dragen_attempt_2.out` and so on, a library can then have more than one `dragen_run_*.log`, and each retry writes a `WARNING: the licence server refused DRAGEN on attempt ...` line to the task's error output. A dry run retries the same way. The number of calls and the wait between them are `ext.licence_attempts` and `ext.licence_retry_wait` (in seconds) in a config file; both DRAGEN processes read them, so set them under the selector `DRAGEN_FIVEBASE|DRAGEN_FIVEBASE_TUMORNORMAL`. The same holds for `ext.open_files`, the open-file limit DRAGEN is given. Each must be a whole number, or the task is refused before DRAGEN starts.

If the last call is refused too, the task fails and the run stops as before. Then:

1. Wait until the failed run has fully ended. Other DRAGEN tasks keep running after a failure and are metered as they finish; `kill -0 $(cat LAUNCH_DIR/.nextflow.pid)` fails once Nextflow has exited.
2. Confirm that the refused task was not metered: its work directory has no `Software_run_*_usage.txt`. If in doubt, check Illumina's usage reporting.
3. Run the same launcher command again, with the same `LAUNCH_DIR`, as described above.
4. When the relaunch has finished, check that there is exactly one usage file per single library and per pair. A library of a pair has no DRAGEN log or usage file of its own, so the loop skips it. This prints nothing when every single library and every pair has exactly one:

   ```bash
   for run in OUTDIR/dragen/*/; do
       ls "$run"dragen_run_*.log >/dev/null 2>&1 || continue
       count=$(ls "$run"Software_run_*_usage.txt 2>/dev/null | wc -l)
       [ "$count" -eq 1 ] || echo "$run: $count usage files"
   done
   ```

A dry run cannot tell you whether the licence works again if you start it in a launch directory that already ran the same dry run: its DRAGEN tasks are taken from the cache, so DRAGEN is never called, and the run still reports success. To re-check the licence with a dry run, use a new `LAUNCH_DIR` and a new `OUTDIR`.

## The launcher

```bash
scripts/cayuga_launch.sh LAUNCH_DIR SAMPLESHEET OUTDIR [nextflow args...]
```

- `LAUNCH_DIR` is created if needed. Nextflow runs there and keeps its `work/` directory, its cache and its logs there. `nextflow.out` holds Nextflow's own output, and `.nextflow.log` holds its full log. The output of earlier launches is kept as `nextflow.out.1`, `nextflow.out.2` and so on, oldest first.
- `SAMPLESHEET` and `OUTDIR` become `--input` and `--outdir`. Relative paths are taken from the directory you start the launcher in, and all three paths are resolved with `realpath`, so every symlink in them is followed, the file `SAMPLESHEET` itself included; `OUTDIR` is created if needed. `SAMPLESHEET` must be an existing file, and none of the three may start with `-`, so a forgotten `OUTDIR` stops the launcher instead of turning `--dragen_metering_preview` into the output directory.
- Any further arguments go to `nextflow run` unchanged, except `-resume`, which the launcher sets itself.
- It runs `nextflow -bg run <repository> -profile cayuga`, with `-resume <session-id>` on a relaunch as described above. The repository is the checkout that holds the script, also resolved with `realpath`, so `/athena/elementolab/...` and `/athena/cayuga_0014/...` name the same checkout. Launches made before this change recorded the checkout as it was typed, so a relaunch in one of those launch directories finds no matching session and is refused, whichever path you type; start new work in a new `LAUNCH_DIR`.
- It refuses to start while `LAUNCH_DIR/.nextflow.pid` names a running process. That check sees only processes on the machine it runs on, so launch again from the login node you launched from.
- It waits 15 seconds after the start and reports an error, pointing at `nextflow.out`, if Nextflow has already exited.

Start it from a login shell. A login shell on cayuga has already run `module load java/jdk22`, which is where Java comes from; the launcher stops with a message if `java` is not on `PATH`. The launcher uses the Nextflow at `~/.local/bin/nextflow` and sets `NXF_VER=26.04.1`, because the shell's own `NXF_VER=25.10.2` is older than this pipeline accepts.

To stop a run, `kill $(cat LAUNCH_DIR/.nextflow.pid)`. Nextflow then cancels its Slurm jobs.

## The cayuga profile

`-profile cayuga` (in `conf/cayuga.config`) sends tasks to Slurm on the `scu-cpu` partition, with at most 300 queued jobs and 30 submissions a minute, and runs the Python and MultiQC steps in Singularity. It also sets the three DRAGEN paths:

| Parameter               | Value on cayuga                                                                                                 |
| ----------------------- | --------------------------------------------------------------------------------------------------------------- |
| `--dragen_home`         | `/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64`                                              |
| `--dragen_api_key_file` | the path of `illumina-api-key-dragen.txt` in that directory                                                     |
| `--dragen_index`        | `/athena/elementolab/scratch/asd2007/sp/reference/dragen/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1` |

DRAGEN itself runs on the node from `--dragen_home`, not in a container. Each DRAGEN task asks for 32 CPUs, 256 GB and 2 hours.

DRAGEN's temporary files go to the node's `/scratch`. The profile sets `TMPDIR=/scratch` for the two DRAGEN steps, single libraries and tumor-normal pairs, and DRAGEN's `--intermediate-results-dir` is a folder made there and removed when the task ends. A full-depth library filled the 424 GB system disk that holds `/tmp` on `c0008`. The other steps keep their own `TMPDIR`, because they run in containers that may not see `/scratch`.

DRAGEN jobs are also kept off the node `c0012`, with `--exclude=c0012` in their Slurm options, because its `/scratch` is only 863 GB. The nodes as read on 2026-12-23:

| Nodes              | `/scratch`                                                   |
| ------------------ | ------------------------------------------------------------ |
| `c0002` to `c0011` | a separate drive of 3 to 6 TB; `/tmp`, where read, is 424 GB |
| `c0012`            | a directory on the same disk as `/tmp`, 863 GB               |
| `c0013` to `c0023` | a directory on the same disk as `/tmp`, 1.7 TB               |
| `c0001`            | not read                                                     |

A config of your own, given with `-c`, can undo both:

- If it sets `clusterOptions` for a DRAGEN step, your value replaces the profile's and the job may land on `c0012`. Put `--exclude=c0012` in your value as well.
- If it sets `beforeScript` for a DRAGEN step, your script replaces the profile's, which also puts DRAGEN on `PATH` and sets the path of the key file. Repeat the three lines of `conf/cayuga.config` in it.

## The API key

The pipeline only ever handles the path of the key file. `--dragen_api_key_file` names that file, and the DRAGEN tasks receive the path as the environment variable `DRAGEN_API_KEY_FILE`, which DRAGEN reads. The pipeline never reads the key, never copies it into a work directory and never passes it to DRAGEN as an argument.

Never put the key on a command line: not on the launcher's, not in `ext.args`, and not through DRAGEN's own licence options. A command line is saved in the Nextflow log, in the task scripts under `work/` and in the MultiQC report. On cayuga the profile already sets the path. To use another key file, give its path with `--dragen_api_key_file /path/to/key-file`, and keep the file readable only by you.

## Samplesheet

The samplesheet is a CSV file with a header row. Three columns are required and `normal` is optional:

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,normal
PM2083_Z1_Case_5-base,/.../Z1_R1.fastq.gz,/.../Z1_R2.fastq.gz,PM2083_BUF1_Ctrl_5-base
PM2083_BUF1_Ctrl_5-base,/.../BUF1_R1.fastq.gz,/.../BUF1_R2.fastq.gz,
PM2083_cfP1-cfP2_cfDNA_5-base,/.../cf_R1.fastq.gz,/.../cf_R2.fastq.gz,
```

| Column    | Description                                                                                                                                                                                        |
| --------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`  | Library name. It becomes a file prefix, so it may hold only letters, digits, `.`, `_` and `-`, and may not start with `.` or `-`. `pooled` is reserved for the pooled row of the conversion table. |
| `fastq_1` | Path to the gzipped read 1 FASTQ (`.fastq.gz` or `.fq.gz`), with no spaces. The file must exist.                                                                                                   |
| `fastq_2` | Path to the gzipped read 2 FASTQ, with the same rules. Both reads are required; single-end data is not accepted.                                                                                   |
| `normal`  | Optional. The `sample` name of the normal for this library, which then becomes a tumor. Leave it empty for a library that is not part of a pair. The column may be left out of the file altogether. It follows the same naming rules as `sample`. |

Rows that share a `sample` are lanes of one library. They go to one DRAGEN run, as lanes 1, 2 and so on in samplesheet order, and give one set of results. Libraries with more than one lane have been run only against the test stand-in for DRAGEN, not on a real DRAGEN; every library of the acceptance run had one lane. Each FASTQ may appear only once in the whole samplesheet, because a file listed under two libraries would be metered twice; the run stops at start-up if one repeats, and a symlink to a listed file counts as that file.

The example above names one pair: `PM2083_Z1_Case_5-base` is the tumor and `PM2083_BUF1_Ctrl_5-base` is its normal. The third library is in no pair and runs on its own. The pair runs as one DRAGEN job, as the next section describes.

A header is compared after spaces around a name and a trailing carriage return are removed, so a file saved from a spreadsheet with Windows line endings is read as it is. The columns the pipeline reads are `sample`, `fastq_1`, `fastq_2`, `normal` and `genome`; `genome` may be empty and is not used. A column the pipeline does not read stops the run, so a misspelt `normal` header, or a `patient` or `status` column, cannot make a pair run as two single libraries without anyone noticing.

The run also stops at start-up, before any task, with a message that names the sample, when:

- the samplesheet has a column the pipeline does not read: `The samplesheet has columns this pipeline does not read: <names>. It reads sample, fastq_1, fastq_2, normal and genome.`
- a `normal` names a sample that is not in the samplesheet;
- the lanes of one sample disagree on `normal`;
- a sample names itself as its normal;
- a sample that is named as a normal has a `normal` of its own;
- two tumors name the same normal, because that normal would be processed, metered and published twice;
- a sample is named like a pair. A pair is called `<tumor>_vs_<normal>`, and no sample may have that name.

When more than one of these applies, the first in this list is reported.

Before any task starts, the pipeline logs how many pairs and how many single libraries it read, then each pair by name, so a wrong pairing is visible before anything is metered:

```
Tumor-normal pairs: 1; single libraries: 1
  PM2083_Z1_Case_5-base (tumor) with PM2083_BUF1_Ctrl_5-base (normal)
```

Check these lines before a metered run. Single libraries are the libraries that are in no pair.

## Tumor-normal pairs

A tumor and its normal run as one DRAGEN job, in place of the two jobs they would get on their own. Neither library of a pair runs on its own as well, so each is metered once, in the pair's job.

- The job gets the 5-base recipe of a single library, with the tumor's lanes in one fastq list and the normal's in another. On top of it the pair adds DRAGEN's somatic callers: `--enable-variant-caller true`, `--enable-sv true`, `--enable-cnv true` and `--cnv-use-somatic-vc-baf true`. This is Illumina's 4.6 "5 Base DNA Somatic Tumor-Normal Solid WGS" recipe without its optional lines. The callers are the `ext.args2` of `DRAGEN_FIVEBASE_TUMORNORMAL` in `conf/modules.config`.
- After the job, a separate step that is not metered sorts its files into `dragen/<tumor>/`, `dragen/<normal>/` and `dragen/<tumor>_vs_<normal>/`; see [output](output.md). Each library still gets its own `methyl_metrics.csv` and its own row in the conversion table.
- The two libraries of a pair must have the same UMI layout, because one set of trimming options serves both. A pair whose libraries differ stops the run before any DRAGEN job starts, single libraries included: `<tumor> and <normal>: a pair needs one UMI layout, but <tumor> is inline and <normal> is header.` A `header` pair gets the `header` warning under the pair's name as well as under each library's.
- `--dragen_vc_systematic_noise` takes the path of a systematic-noise file for the small-variant caller and adds `--vc-systematic-noise <path>` to every pair's job. The path must be absolute, because DRAGEN runs in the task's work directory, where a relative path names nothing; a relative path stops the run at start-up, before any task. Only the path is part of a pair's cache key, not the file's content: a pair is not rerun when the file changes under the same path. Illumina recommends a noise file for tumor-normal runs. It is unset by default; when it is unset and the samplesheet has a pair, the pipeline logs once: `No --dragen_vc_systematic_noise file was given. Illumina recommends one for tumor-normal runs.`
- A pair that fails is one task. When the run is relaunched, the pair's job runs again in full, and both of its libraries are metered again; a finished pair is taken from the cache like a finished single library.

## Reference

`--dragen_index` points at a prebuilt DRAGEN hash table. It must hold the methylated-CpG table as a `methyl_cg/` directory at its top level, and the run stops at start-up if it does not.

The pipeline uses Illumina's hg38 v6 pangenome table, hash table version 12, for DRAGEN 4.5 and 4.6. On cayuga it is already unpacked and the profile points at it. To install it elsewhere:

```bash
curl -O https://webdata.illumina.com/downloads/software/dragen/resource-files/4.5/hash-tables/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1.tar.gz
echo "4f5d1dbc8c4c934d15ef3d415d545c832d7fd9f3a1fbb7d83e4b14f90becbd93  hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1.tar.gz" | sha256sum -c -
tar -xzf hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1.tar.gz
```

Then pass the unpacked directory that holds `methyl_cg/` as `--dragen_index`. The unpacked table takes about 38 GB.

## UMI layouts

Before DRAGEN runs, the pipeline reads the first 20,000 reads of every FASTQ of a library and decides where the library carries its UMIs. The layout decides how DRAGEN is called.

- **`inline`**: no read name carries a UMI, and at least 80% of the sampled reads start with one of the 120 commonest 7-base sequences. Each read opens with a 7-base UMI and one linker base. DRAGEN trims 8 bases from the 5' end of read 1 and read 2, and trims the adapter `CTGTCTCTTATACACATCT` (in `assets/adapter_5base.fa`) from both reads.
- **`header`**: every sampled read name carries a `UMI1+UMI2` field as its eighth colon-separated field. DRAGEN runs the same recipe without the trimming. **This path has not been run on real data**, and the pipeline logs a warning for every `header` library.

Neither layout collapses UMIs. The recipe passes `--umi-enable false` to DRAGEN for both layouts, so that the command line says so.

The run stops with a message naming the file when:

- a FASTQ cannot be read as a gzipped FASTQ, for example because it is truncated or not gzipped;
- a FASTQ has fewer than 2,000 reads;
- some read names carry a UMI and others do not;
- every read name carries a UMI but at least 80% of reads also start with a common 7-base sequence, which looks like a UMI copied into the read name without being trimmed from the read;
- no read name carries a UMI and fewer than 80% of reads start with a common 7-base sequence;
- the files of one library disagree on the layout.

To run a library that is known to be smaller than 2,000 reads, lower the floor for that run with `--min-reads` on the layout step, in a config file given to the launcher with `-c`:

```groovy
process { withName: 'FASTQ_UMI_LAYOUT' { ext.args = '--min-reads 1000' } }
```

The value must be 1 or more. Runs that do not set it keep the floor of 2,000. Adding it on a relaunch runs the layout step again for every library, which costs nothing; DRAGEN tasks that already finished still come from the cache.

## Parameters

The full list, with defaults, is in `nextflow_schema.json`; `--help` prints it. The ones you are most likely to change:

| Parameter                                                | Default    | Meaning                                                                                                                                                                                                                    |
| -------------------------------------------------------- | ---------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--dragen_metering_preview`                              | `false`    | Dry run unless it is `false`; see above.                                                                                                                                                                                   |
| `--dragen_max_forks`                                     | 4          | Most tasks of each DRAGEN process running at once, so up to twice that many DRAGEN jobs when the samplesheet has pairs and single libraries. Set it on the command line or in a `-params-file`, not in a `-c` config file. |
| `--methylation_baseq_threshold`                          | 30         | Lowest base quality a cytosine call needs to count in the methylation reports.                                                                                                                                             |
| `--dragen_vc_systematic_noise`                           | unset      | Systematic-noise file for tumor-normal pairs; Illumina recommends one. It must be an absolute path.                                                                                                                        |
| `--expected_efficiency_min`, `--expected_efficiency_max` | 94.7, 96.4 | Expected range, in percent, of the conversion efficiency; see [output](output.md).                                                                                                                                         |
| `--expected_off_target_min`, `--expected_off_target_max` | 0.4, 0.9   | Expected range, in percent, of the off-target conversion.                                                                                                                                                                  |
| `--conversion_min_observations`                          | 100        | Fewest cytosine observations a spike-in needs before its rate is compared with the expected range.                                                                                                                         |
