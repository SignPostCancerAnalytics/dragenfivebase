# dragenfivebase Tumor-Normal Mode Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A samplesheet row can name a `normal`; that tumor and its normal run as one DRAGEN 5-base tumor-normal job in place of two single-sample jobs, and every library is still published and tabulated on its own.

**Architecture:** A second DRAGEN process, `DRAGEN_FIVEBASE_TUMORNORMAL`, runs the pair. It shares one shell runner (`bin/dragen_run.sh`) and one set of Groovy helpers with `DRAGEN_FIVEBASE`, so the metering guardrails exist once. A separate unmetered process, `DRAGEN_TUMORNORMAL_SORT`, sorts a pair's files into the tumor's, the normal's and the pair's own, and splits the pair's `methyl_metrics.csv` into two single-sample files, so `CONVERSION_SUMMARY` is not changed.

**Tech Stack:** Nextflow 26.04 (floor 25.10.4), nf-core/tools 4.2.2, nf-schema 2.7.3, nf-test 0.9.5, Python 3.12 stdlib, pytest, MultiQC, DRAGEN 4.6.2 software mode, Slurm.

**Spec:** `docs/superpowers/specs/2026-12-01-tumor-normal-mode-design.md` (approved 2026-12-03). It extends `docs/superpowers/specs/2026-11-19-dragen-5base-pipeline-design.md`. Read both before any task.

## Global Constraints

- **The API key is never read, printed, copied, staged or put on a command line.** Only its path travels, as `DRAGEN_API_KEY_FILE`. Never pass `--api-key-file` or `--lic-server`.
- **Never pass `--Aligner.clip-pe-overhang`.** It crashes the cytosine report in 4.6.2.
- **UMIs are never collapsed** (Ashley, 2026-12-01). Never pass `--umi-enable true`.
- **DRAGEN processes never retry:** `maxRetries = 0`, `errorStrategy = 'finish'`, `maxForks` from `--dragen_max_forks`. Both DRAGEN processes carry the label `dragen`, which sets these in `conf/base.config`. The one repeat is the licence retry inside the task.
- **Metering.** Only the steps marked METERED in Task 9 start a real DRAGEN analysis; together about 0.26 Gb. Everything else is free, including `--metering-preview`.
- **The two DRAGEN processes share one copy of the metering logic** (spec 4.6). No task may paste the retry loop or the `ext.args` checks into a second file.
- DRAGEN modules declare no `conda` and no `container`.
- **Command-line parameters arrive as strings** on Nextflow 26.04.1. Give booleans to a cayuga run through `-params-file`.
- **cayuga needs the WCM network or the Cisco VPN**, and its login node refuses bursts of short SSH connections. Reuse one multiplexed connection, and wait on long jobs with one background poll.
- **The job board.** Row `M6-15` records this build. Export `SIGNPOST_EC2_SESSION=dragen-tn-build`. A job submitted with `signpost-ec2 run --provider cayuga` carries `--plan M6-15`. Runs started by `scripts/cayuga_launch.sh` are not signpost jobs: write what they did to the row with `signpost-ec2 board set M6-15 --progress "..."` as it happens. Readings and verdicts are Ashley's; never write one.
- Python: stdlib only, runs on 3.12, frozen dataclasses, no mutation of inputs, functions under 50 lines, type annotations on every signature.
- Tools: `uvx pytest tests/python -q` for Python tests; `conda run -n dragenfivebase-dev <command>` for `nf-test`, `nextflow` and `nf-core`.
- Git: work in this worktree on branch `DoaneAS/params`. Do not touch the main checkout, where `dev` holds another session's uncommitted work on `CHANGELOG.md`, `docs/usage.md` and `bin/fastq_umi_layout.py`. Commit messages are `<type>: <description>` with no attribution lines. No em-dashes in prose, in any file.
- The pipeline reads nothing from `spike/`. Fixtures are copied into `tests/fixtures/`.
- Observed names of a pair's files (prefix `P`): the normal's eight files start `P.` and the tumor's start `P_tumor.`; `P.tumor.<...>` files belong to the pair. The full listing is `spike/2026-12-01/run3-snv-sv-cnv.files.txt`.

## Review Focus

Inputs the spec implies and a person will meet. Each has a test in the task that owns the code.

1. **A sample name that is the start of another, or holds a dot** (`lib1` beside `lib10`, or `lib.1`). The role check must match whole read-group names, or one library's rows are taken for another's. Test in Task 2.
2. **A samplesheet saved from a spreadsheet**, with Windows line endings or a space after a header. `normal` must still be read as `normal`, not refused as an unknown column. Test in Task 5.
3. **A tumor and a normal whose FASTQs share a file name** in different directories. The two fastq lists must name different files. Test in Task 3.
4. **A sample named like a pair's directory** (`a_vs_b` beside the pair `a`, `b`). Their published files would collide, so the run stops at start-up. Test in Task 5.
5. **A dry run with a pair.** It must publish the pair's DRAGEN log, start no sorting task and write no usage file. Test in Task 6.

## Baseline for Tasks 2 and 9

The pair fixture is spike run `tn3-snv-sv-cnv` (PM2083). Split by role, it must give the rows the accepted phase 1 table holds for the two libraries:

| Library | Role | `efficiency` (pUC19 CpG) | `off_target_cpg` (lambda CpG) | `off_target_all` (lambda) | Alignments with unique best hit |
|---|---|---|---|---|---|
| `PM2083_Z1_Case_5-base` | tumor | 154 / 154 | 0 / 88 | 4 / 363 | 32,355 |
| `PM2083_BUF1_Ctrl_5-base` | normal | 281 / 301 | 6 / 256 | 15 / 1,084 | 66,641 |

The pair's usage file reads `5base: 31640842`.

## File Structure

```
bin/dragen_run.sh                               NEW  the shared metered runner: open-file limit, scratch, licence retry
modules/local/dragen/functions.nf               NEW  Groovy helpers both DRAGEN processes include
modules/local/dragen/fivebase/main.nf           uses the runner and the helpers; behaviour unchanged
modules/local/dragen/fivebase_tumornormal/      NEW  DRAGEN_FIVEBASE_TUMORNORMAL and its tests
bin/sort_tumor_normal.py                        NEW  rename map and split of a pair's methyl_metrics
modules/local/dragen/tumornormal_sort/          NEW  DRAGEN_TUMORNORMAL_SORT and its tests
assets/schema_input.json                        + normal
subworkflows/local/utils_nfcore_dragenfivebase_pipeline/main.nf   + column check, pairing checks, pairs channel
main.nf, workflows/dragenfivebase.nf            pairs flow through; pair and single branches
conf/modules.config                             one recipe for both processes; callers; publish rules
nextflow.config, nextflow_schema.json           + dragen_vc_systematic_noise
tests/nextflow.config                           test settings for both DRAGEN processes
tests/fake_dragen/bin/dragen                    + pair mode
tests/fixtures/tumor_normal/                    NEW  pair.methyl_metrics.csv, files.txt
tests/python/test_sort_tumor_normal.py          NEW
tests/default.nf.test (+ .snap)                 + pair runs and start-up refusals
docs/usage.md, docs/output.md, README.md, CHANGELOG.md
```

---

### Task 1: Two free checks on cayuga

Decides one recipe line (spec 4.4) and settles whether collapsing ever switched itself on. No pipeline code. Needs the VPN; if cayuga is unreachable, go on to Task 2 and come back before Task 8.

**Files:**
- Modify: `docs/superpowers/specs/2026-12-01-tumor-normal-mode-design.md` (section 4.4: record both results)

**Interfaces:**
- Consumes: `spike/2026-12-01/scripts/spike_run_tn.sbatch`, which already passes `--umi-enable <value>` when the environment variable `UMI_ENABLE` is set.
- Produces: one fact for Task 8, written in the spec: `--umi-enable false` is **accepted** or **refused** by DRAGEN 4.6.2 beside `--methylation-conversion illumina`.

- [ ] **Step 1: Submit the preview (free).**

```bash
export SIGNPOST_EC2_SESSION=dragen-tn-build
signpost-ec2 run --provider cayuga --script spike/2026-12-01/scripts/spike_run_tn.sbatch \
  --name dragen-tn-preview-umi-off --label preview-umi-enable-false --plan M6-15 \
  --env MODE=preview --env LABEL=tn4-preview-umi-enable-false --env CALLERS=snv-sv-cnv --env UMI_ENABLE=false
```

Expected: `Detached and verified (ALIVE)` and `Attached to board row M6-15`.

- [ ] **Step 2: Read the result.** `signpost-ec2 job logs <id> --provider cayuga --tail 60`.

Accepted means the log holds `--umi-enable false` in its command line, `This run will be metered as a 5-Base product` and `Dry run requested: skipping run, no metering record emitted`, and the job is `SUCCEEDED`. Anything else is refused; copy DRAGEN's error line.

- [ ] **Step 3: Look for collapsing on the read-name-UMI run of 2 December (read only).** Over the multiplexed SSH connection:

```bash
R=/athena/cayuga_0014/scratch/asd2007/sp/datasets/testpools/ecms7991/processed/results-dragenfivebase-pool-demux
ls "$R"/dragen/*/ | grep -c umi_metrics
grep -l -i -E "\bumi\b" "$R"/dragen/B1/dragen_run_*.log | head -1
```

Expected if collapsing never ran: `0`, and no log line with the word. Record what is found, whichever it is.

- [ ] **Step 4: Record both results** in spec 4.4 (one dated line each) and on the board: `signpost-ec2 board set M6-15 --progress "<what the preview and the listing showed>"`.

- [ ] **Step 5: Commit**

```bash
git add docs/superpowers/specs/2026-12-01-tumor-normal-mode-design.md
git commit -m "docs: record the preview of --umi-enable false and the check for collapsing"
```

---

### Task 2: Sort a pair's files (`bin/sort_tumor_normal.py`)

**Files:**
- Create: `bin/sort_tumor_normal.py` (executable)
- Create: `tests/fixtures/tumor_normal/pair.methyl_metrics.csv` (copy of `spike/2026-12-01/run3-snv-sv-cnv/PM2083_TN.methyl_metrics.csv`)
- Create: `tests/fixtures/tumor_normal/files.txt` (the third column of `spike/2026-12-01/run3-snv-sv-cnv.files.txt`, one file name per line)
- Test: `tests/python/test_sort_tumor_normal.py`

**Interfaces:**
- Produces, for Task 4:

```python
class SortError(ValueError): ...

@dataclass(frozen=True)
class Placement:
    source: str      # file name as DRAGEN wrote it
    directory: str   # the tumor's name, the normal's name, or the pair's prefix
    name: str        # file name to publish under

def split_methyl_metrics(lines: Sequence[str], tumor: str, normal: str) -> dict[str, list[str]]: ...
def place(names: Sequence[str], prefix: str, tumor: str, normal: str) -> list[Placement]: ...
def main(argv: Sequence[str] | None = None) -> int: ...
```

  Command line: `sort_tumor_normal.py --prefix P --tumor T --normal N [--outdir DIR] FILE...`. It makes `DIR/T/`, `DIR/N/` and `DIR/P/`, puts a relative symlink to each FILE where `place` says, and writes `T/T.methyl_metrics.csv` and `N/N.methyl_metrics.csv`. Exit 1 with `sort_tumor_normal: <message>` on `SortError` or `OSError`.

- Rules the tests below pin:
  - A library file is `P` (normal) or `P_tumor` (tumor) followed by exactly one of: `.bam`, `.bam.bai`, `.bam.md5sum`, `.CX_report.txt.gz`, `.control.CX_report.txt.gz`, `.M-bias.txt`, `.<control>.control.M-bias.txt` where `<control>` is letters, digits and underscores. It is renamed to the library's name plus that suffix. Every other file is the pair's and keeps its name.
  - `split_methyl_metrics` keeps a line when its section starts with `TUMOR ` or `NORMAL ` and removes that word and the space, changing nothing else in the line. A line with neither is left out of both results.
  - Role check: every `TUMOR METHYL CALLING PER RG` row must have a second field that is the tumor's name, a dot and digits, in full; likewise for the normal. A role with no such row, or a row naming something else, is a `SortError` that names the role, the expected library and what was found.

- [ ] **Step 1: Copy the two fixtures.**

```bash
mkdir -p tests/fixtures/tumor_normal
cp spike/2026-12-01/run3-snv-sv-cnv/PM2083_TN.methyl_metrics.csv tests/fixtures/tumor_normal/pair.methyl_metrics.csv
cut -f3 spike/2026-12-01/run3-snv-sv-cnv.files.txt > tests/fixtures/tumor_normal/files.txt
```

- [ ] **Step 2: Write the failing tests**

```python
from pathlib import Path

import pytest
import conversion_summary as summary
import sort_tumor_normal as sorting
from sort_tumor_normal import Placement, SortError

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "tumor_normal"
TUMOR, NORMAL, PREFIX = "PM2083_Z1_Case_5-base", "PM2083_BUF1_Ctrl_5-base", "PM2083_TN"


def pair_lines() -> list[str]:
    return (FIXTURES / "pair.methyl_metrics.csv").read_text().splitlines()


def file_names() -> list[str]:
    return (FIXTURES / "files.txt").read_text().split()


def test_split_gives_each_library_single_sample_rows():
    split = sorting.split_methyl_metrics(pair_lines(), TUMOR, NORMAL)
    assert "METHYL CALLING,,Number of alignments with unique best hit,32355,94.16" in split[TUMOR]
    assert "METHYL CALLING,,Number of alignments with unique best hit,66641,94.85" in split[NORMAL]
    assert "METHYL QC,puc19_methylated_control,Number of alignments with unique best hit,9,90.00" in split[TUMOR]
    assert "METHYL CALLING PER RG,PM2083_BUF1_Ctrl_5-base.1,Total Pairs,70261,100.00" in split[NORMAL]
    sections = {line.split(",")[0] for lines in split.values() for line in lines}
    assert sections == {"METHYL CALLING", "METHYL QC", "METHYL CALLING PER RG", "METHYL QC PER RG"}
    assert len(split[TUMOR]) == len(split[NORMAL]) == 132


@pytest.mark.parametrize("library, efficiency, off_target_cpg, off_target_all", [
    (TUMOR, (154, 154), (0, 88), (4, 363)),
    (NORMAL, (281, 301), (6, 256), (15, 1084)),
])
def test_split_file_gives_the_phase_1_counts(tmp_path, library, efficiency, off_target_cpg, off_target_all):
    split = sorting.split_methyl_metrics(pair_lines(), TUMOR, NORMAL)
    path = tmp_path / f"{library}.methyl_metrics.csv"
    path.write_text("\n".join(split[library]) + "\n")
    counts = summary.parse_methyl_metrics(path)
    assert (counts.efficiency.methylated, counts.efficiency.total) == efficiency
    assert (counts.off_target_cpg.methylated, counts.off_target_cpg.total) == off_target_cpg
    assert (counts.off_target_all.methylated, counts.off_target_all.total) == off_target_all


def test_swapped_roles_are_refused():
    with pytest.raises(SortError, match=r"TUMOR.*PM2083_BUF1_Ctrl_5-base.*PM2083_Z1_Case_5-base"):
        sorting.split_methyl_metrics(pair_lines(), NORMAL, TUMOR)


@pytest.mark.parametrize("tumor, read_group, accepted", [
    ("lib1", "lib1.1", True),
    ("lib1", "lib10.1", False),
    ("lib.1", "lib.1.2", True),
    ("lib.1", "libx1.2", False),
])
def test_role_check_matches_whole_read_group_names(tumor, read_group, accepted):
    lines = [
        f"TUMOR METHYL CALLING PER RG,{read_group},Total Pairs,10,100.00",
        "NORMAL METHYL CALLING PER RG,norm.1,Total Pairs,10,100.00",
    ]
    if accepted:
        assert sorting.split_methyl_metrics(lines, tumor, "norm")[tumor]
    else:
        with pytest.raises(SortError):
            sorting.split_methyl_metrics(lines, tumor, "norm")


def test_a_role_without_read_group_rows_is_refused():
    with pytest.raises(SortError, match="NORMAL"):
        sorting.split_methyl_metrics(["TUMOR METHYL CALLING PER RG,t.1,Total Pairs,1,100.00"], "t", "n")


def test_place_takes_eight_files_per_library_and_leaves_the_rest_to_the_pair():
    placed = {p.source: p for p in sorting.place(file_names(), PREFIX, TUMOR, NORMAL)}
    assert len(placed) == len(file_names()) == 70
    assert sum(p.directory == TUMOR for p in placed.values()) == 8
    assert sum(p.directory == NORMAL for p in placed.values()) == 8
    assert placed["PM2083_TN_tumor.bam"] == Placement("PM2083_TN_tumor.bam", TUMOR, f"{TUMOR}.bam")
    assert placed["PM2083_TN.bam.bai"] == Placement("PM2083_TN.bam.bai", NORMAL, f"{NORMAL}.bam.bai")
    assert placed["PM2083_TN_tumor.puc19_methylated_control.control.M-bias.txt"].name == (
        f"{TUMOR}.puc19_methylated_control.control.M-bias.txt"
    )
    for pair_file in ("PM2083_TN.tumor.target.counts.gz", "PM2083_TN.methyl_metrics.csv",
                      "PM2083_TN.hard-filtered.vcf.gz", "PM2083_TN-replay.json", "tumor_fastq_list.csv"):
        assert placed[pair_file] == Placement(pair_file, PREFIX, pair_file)


@pytest.mark.parametrize("missing", ["PM2083_TN_tumor.bam", "PM2083_TN.CX_report.txt.gz", "PM2083_TN_tumor.M-bias.txt"])
def test_a_missing_library_file_is_refused(missing):
    names = [name for name in file_names() if name != missing]
    with pytest.raises(SortError, match=missing.split(".", 1)[1].replace(".", r"\.")):
        sorting.place(names, PREFIX, TUMOR, NORMAL)


def test_main_links_the_files_and_writes_both_metrics(tmp_path):
    inputs = tmp_path / "in"
    inputs.mkdir()
    for name in file_names():
        (inputs / name).write_text((FIXTURES / "pair.methyl_metrics.csv").read_text()
                                   if name == "PM2083_TN.methyl_metrics.csv" else name)
    out = tmp_path / "out"
    code = sorting.main(["--prefix", PREFIX, "--tumor", TUMOR, "--normal", NORMAL, "--outdir", str(out),
                         *[str(inputs / name) for name in file_names()]])
    assert code == 0
    assert (out / TUMOR / f"{TUMOR}.bam").read_text() == "PM2083_TN_tumor.bam"
    assert (out / TUMOR / f"{TUMOR}.bam").is_symlink()
    assert (out / NORMAL / f"{NORMAL}.methyl_metrics.csv").read_text().startswith("METHYL CALLING,,Total Pairs,70261")
    assert (out / PREFIX / "PM2083_TN.methyl_metrics.csv").exists()
    assert not (out / TUMOR / "PM2083_TN.tumor.target.counts.gz").exists()


def test_main_reports_a_wrong_role_and_exits_1(tmp_path, capsys):
    metrics = tmp_path / "PM2083_TN.methyl_metrics.csv"
    metrics.write_text((FIXTURES / "pair.methyl_metrics.csv").read_text())
    code = sorting.main(["--prefix", PREFIX, "--tumor", NORMAL, "--normal", TUMOR, "--outdir", str(tmp_path / "out"),
                         str(metrics)])
    assert code == 1
    assert "sort_tumor_normal:" in capsys.readouterr().err
```

- [ ] **Step 3: Run the tests to see them fail**

Run: `uvx pytest tests/python/test_sort_tumor_normal.py -q`
Expected: collection error, `No module named 'sort_tumor_normal'`.

- [ ] **Step 4: Write `bin/sort_tumor_normal.py`** to the interface above, in the style of `bin/conversion_summary.py` (module docstring, named constants, `build_parser`, `main` returning an exit code). `place` raises a `SortError` naming the library and the missing suffix when a library lacks its `.bam`, `.bam.bai`, `.CX_report.txt.gz` or `.M-bias.txt`. `main` runs `split_methyl_metrics` before it creates anything, so a wrong role leaves no output. `chmod +x` the file.

- [ ] **Step 5: Run the tests to see them pass**

Run: `uvx pytest tests/python -q`
Expected: all pass (42 existing and the new ones).

- [ ] **Step 6: Commit**

```bash
git add bin/sort_tumor_normal.py tests/fixtures/tumor_normal tests/python/test_sort_tumor_normal.py
git commit -m "feat: sort a tumor-normal run's files and split its methylation metrics"
```

---

### Task 3: One copy of the metering logic, and the pair job

**Files:**
- Create: `bin/dragen_run.sh` (executable)
- Create: `modules/local/dragen/functions.nf`
- Modify: `modules/local/dragen/fivebase/main.nf` (script block and the two helper functions at its end)
- Create: `modules/local/dragen/fivebase_tumornormal/main.nf`
- Create: `modules/local/dragen/fivebase_tumornormal/tests/main.nf.test`
- Modify: `tests/fake_dragen/bin/dragen`
- Modify: `tests/nextflow.config`, `conf/modules.config`

**Interfaces:**
- Produces `bin/dragen_run.sh OPEN_FILES LICENCE_ATTEMPTS LICENCE_RETRY_WAIT DRAGEN_ARG...`: everything the script block of `DRAGEN_FIVEBASE` does today from the `command -v dragen` check to the end of the attempt loop, moved unchanged. It adds `--intermediate-results-dir "$scratch"` after the given arguments, writes `dragen_attempt_<n>.out`, and exits with DRAGEN's status.
- Produces in `modules/local/dragen/functions.nf`, included by both modules with `include { ... } from '../functions'`:

```groovy
def previewRequested(Map meta, String args, metering_preview)   // moved unchanged; returns the Boolean
def assertOptionsOnly(Map meta, String args)                    // moved unchanged
def licenceAttempts(Map meta, value)                            // null -> 3; else the checked integer; same error text as today
def trimArgs(Map meta, adapters)                                // inline -> the five trim options; header -> ''; else the same error as today
def fastqListLines(String sample, List reads)                   // header line, then one row per lane, as the module writes them today
```

- Produces `DRAGEN_FIVEBASE_TUMORNORMAL`:

```groovy
input:
tuple val(meta), path(tumor_reads, stageAs: 'tumor/*'), path(normal_reads, stageAs: 'normal/*')
path index
path adapters
val metering_preview

output:
tuple val(meta), path('dragen_run_*.log')          , emit: log
tuple val(meta), path("${prefix}*")                , emit: results, optional: true
tuple val(meta), path('Software_run_*_usage.txt')  , emit: usage  , optional: true
// and the versions topic line of DRAGEN_FIVEBASE
```

  `meta` is `[id: '<tumor>_vs_<normal>', tumor: '<tumor>', normal: '<normal>', umi_layout: 'inline'|'header']`. `prefix` is `task.ext.prefix ?: meta.id`. Label `dragen`. The command is `dragen_run.sh <open_files> <attempts> <wait>`, then `--metering-preview` first when asked, `--ref-dir`, `--output-directory .`, `--output-file-prefix`, `--num-threads`, `--tumor-fastq-list tumor_fastq_list.csv --tumor-fastq-list-sample-id ${meta.tumor}`, `--fastq-list normal_fastq_list.csv --fastq-list-sample-id ${meta.normal}`, the trim options, `ext.args`, `ext.args2`. Both `ext.args` and `ext.args2` pass through `previewRequested`. A real run then fails unless `${prefix}.bam`, `${prefix}_tumor.bam` and `${prefix}.methyl_metrics.csv` are non-empty, with the message the single-sample module uses.
- Produces in `conf/modules.config`: the recipe list moves under `withName: 'DRAGEN_FIVEBASE|DRAGEN_FIVEBASE_TUMORNORMAL'` as `ext.args`, unchanged; `withName: 'DRAGEN_FIVEBASE'` keeps only its `publishDir`; and

```groovy
withName: 'DRAGEN_FIVEBASE_TUMORNORMAL' {
    ext.args2  = { [
        '--enable-variant-caller true',
        '--enable-sv true',
        '--enable-cnv true',
        '--cnv-use-somatic-vc-baf true',
    ].join(' ') }
    publishDir = [ path: { "${params.outdir}/dragen/${meta.id}" }, mode: params.publish_dir_mode, pattern: 'dragen_run_*.log' ]
}
```

- Produces in `tests/nextflow.config`: the selector becomes `'DRAGEN_FIVEBASE|DRAGEN_FIVEBASE_TUMORNORMAL'`.
- Fake DRAGEN, pair mode: when `--tumor-fastq-list` is among the arguments it also records that list in its log, and a real run writes, for the prefix `P`: every name in `tests/fixtures/tumor_normal/files.txt` with `PM2083_TN` replaced by `P` (placeholder content), except `P.methyl_metrics.csv`, which is `tests/fixtures/tumor_normal/pair.methyl_metrics.csv` with `PM2083_Z1_Case_5-base` replaced by the value of `--tumor-fastq-list-sample-id` and `PM2083_BUF1_Ctrl_5-base` by the value of `--fastq-list-sample-id`; and `Software_run_fake_usage.txt`. The licence prefixes (`REFUSED_ONCE` and the rest) act as today.

- [ ] **Step 1: Run the existing DRAGEN module tests, to have a green baseline**

Run: `conda run -n dragenfivebase-dev nf-test test modules/local/dragen/fivebase/tests/main.nf.test`
Expected: all pass.

- [ ] **Step 2: Move the shared logic** into `bin/dragen_run.sh` and `modules/local/dragen/functions.nf`, and make `DRAGEN_FIVEBASE` use them. No test is edited in this step.

- [ ] **Step 3: Run the same tests, and the pipeline tests**

Run: `conda run -n dragenfivebase-dev nf-test test modules/local/dragen/fivebase/tests/main.nf.test tests/default.nf.test`
Expected: all pass, with no snapshot change. A changed snapshot means behaviour changed: fix the code, not the snapshot.

- [ ] **Step 4: Commit the refactor**

```bash
git add bin/dragen_run.sh modules/local/dragen/functions.nf modules/local/dragen/fivebase/main.nf conf/modules.config tests/nextflow.config
git commit -m "refactor: move the metered DRAGEN run and its checks into shared files"
```

- [ ] **Step 5: Write the failing tests** in `modules/local/dragen/fivebase_tumornormal/tests/main.nf.test`, with the helper closures of the single-sample test file. Every test sets `params { dragen_home = "$projectDir/tests/fake_dragen" }` and gives `input[1]` the fixture index, `input[2]` the adapter FASTA.

| Test | Input | Asserts |
|---|---|---|
| `an inline pair is trimmed and both lists are written` | `[id:'t1_vs_n1', tumor:'t1', normal:'n1', umi_layout:'inline']`, tumor = the inline fixture pair, normal = the random fixture pair, preview `false` | success; the log holds `--tumor-fastq-list tumor_fastq_list.csv`, `--tumor-fastq-list-sample-id t1`, `--fastq-list normal_fastq_list.csv`, `--fastq-list-sample-id n1`, `--read-trimmers fixed-len,adapter`, `--methylation-conversion illumina`, `--methylation-baseq-threshold 30`, `--enable-variant-caller true`, `--enable-sv true`, `--enable-cnv true`, `--cnv-use-somatic-vc-baf true`, a row starting `t1.1,t1,t1,1,` and a row starting `n1.1,n1,n1,1,`; it holds none of `clip-pe-overhang`, `api-key`, `lic-server`, `--metering-preview`, `--umi-enable true`; `results` holds `t1_vs_n1.bam`, `t1_vs_n1_tumor.bam`, `t1_vs_n1.methyl_metrics.csv` and `t1_vs_n1.tumor.target.counts.gz`; one usage file |
| `a header pair is not trimmed` | same with `umi_layout:'header'`, both from header fixtures | success; the log has no `--read-trimmers` |
| `two tumor lanes make two tumor rows` | tumor with four read files, normal with two | the log holds rows starting `t1.1,` and `t1.2,` and one row starting `n1.1,` |
| `FASTQs with the same file name are kept apart` | tumor and normal reads that are copies of one fixture pair under two temporary directories, same file names | success; the tumor row's paths hold `/tumor/` and the normal row's hold `/normal/` |
| `a dry run keeps only the log` | preview `true` | success; `--metering-preview` is the first argument in the log; `results` and `usage` are empty |
| `a licence refusal is retried and the next attempt succeeds` | `task.ext.prefix` `REFUSED_ONCE` (use a config like the single-sample suite's) | success; two invocations; one usage file |
| `a crash is not retried` | prefix `CRASH` | failure; one invocation; the trace shows one attempt |
| `a real run that leaves no tumor alignments fails` | prefix `EMPTY` | failure; the error names the missing file |
| `ext.args2 that names the preview flag is refused` | a config whose `ext.args2` holds `--metering-preview` | failure; `must not contain --metering-preview`; no invocation |

- [ ] **Step 6: Run them to see them fail**

Run: `conda run -n dragenfivebase-dev nf-test test modules/local/dragen/fivebase_tumornormal/tests/main.nf.test`
Expected: FAIL, the script `../main.nf` does not exist.

- [ ] **Step 7: Write the pair module, the fake DRAGEN's pair mode and the `conf/modules.config` block** to the interfaces above. The stub block touches the log and, unless a preview, `${prefix}.bam`, `${prefix}_tumor.bam`, `${prefix}.methyl_metrics.csv`, `${prefix}.mapping_metrics.csv` and a usage file.

- [ ] **Step 8: Run both DRAGEN suites**

Run: `conda run -n dragenfivebase-dev nf-test test modules/local/dragen`
Expected: all pass.

- [ ] **Step 9: Commit**

```bash
git add modules/local/dragen/fivebase_tumornormal tests/fake_dragen/bin/dragen conf/modules.config
git commit -m "feat: run a tumor and its normal as one DRAGEN 5-base job"
```

---

### Task 4: The sorting task (`DRAGEN_TUMORNORMAL_SORT`)

**Files:**
- Create: `modules/local/dragen/tumornormal_sort/main.nf`
- Create: `modules/local/dragen/tumornormal_sort/tests/main.nf.test`
- Modify: `conf/modules.config`

**Interfaces:**
- Consumes: `sort_tumor_normal.py` (Task 2); the `results` and `usage` outputs of `DRAGEN_FIVEBASE_TUMORNORMAL` (Task 3).
- Produces:

```groovy
process DRAGEN_TUMORNORMAL_SORT {
    label 'process_single'
    // conda and container: the two lines of CONVERSION_SUMMARY

    input:
    tuple val(meta), path(results), path(usage)

    output:
    tuple val(meta), path("${meta.tumor}/*")  , emit: tumor
    tuple val(meta), path("${meta.normal}/*") , emit: normal
    tuple val(meta), path("${meta.id}/*")     , emit: pair
    tuple val(meta), path("${meta.tumor}/${meta.tumor}.methyl_metrics.csv"), path("${meta.normal}/${meta.normal}.methyl_metrics.csv"), emit: methyl_metrics
    // and the python versions topic line of CONVERSION_SUMMARY
}
```

  The script is `sort_tumor_normal.py --prefix ${meta.id} --tumor ${meta.tumor} --normal ${meta.normal} ${results} ${usage}`. The stub makes the three directories and touches the two per-library `methyl_metrics.csv` and one file in the pair's directory.
- Produces in `conf/modules.config`:

```groovy
withName: 'DRAGEN_TUMORNORMAL_SORT' {
    publishDir = [ path: { "${params.outdir}/dragen" }, mode: params.publish_dir_mode ]
}
```

  so a file `t1/t1.bam` in the task is published as `dragen/t1/t1.bam`.

- [ ] **Step 1: Write the failing tests.** Both build their input from `tests/fixtures/tumor_normal/`: a temporary directory holding every name of `files.txt` with `PM2083_TN` replaced by `t1_vs_n1`, the metrics file being `pair.methyl_metrics.csv` with the two library names replaced by `t1` and `n1`, plus `Software_run_fake_usage.txt`. `outdir` is `"$outputDir"`.

| Test | `meta` | Asserts |
|---|---|---|
| `a pair is sorted into three sets` | `[id:'t1_vs_n1', tumor:'t1', normal:'n1']` | success; `tumor` and `normal` hold eight files each plus the split metrics, nine in all; `tumor` holds `t1.bam` and `t1.puc19_methylated_control.control.M-bias.txt`; `pair` holds `t1_vs_n1.hard-filtered.vcf.gz`, `t1_vs_n1.tumor.target.counts.gz`, `t1_vs_n1.methyl_metrics.csv` and `Software_run_fake_usage.txt`; the first line of `n1.methyl_metrics.csv` is `METHYL CALLING,,Total Pairs,70261,100.00`; the published files `dragen/t1/t1.bam`, `dragen/n1/n1.methyl_metrics.csv` and `dragen/t1_vs_n1/t1_vs_n1.hard-filtered.vcf.gz` exist under `outdir` and are regular files with the fixture's content |
| `roles that do not match the read groups fail the task` | `[id:'t1_vs_n1', tumor:'n1', normal:'t1']` | failure; the error holds `sort_tumor_normal:` and `TUMOR`; nothing is published under `outdir/dragen` |

- [ ] **Step 2: Run them to see them fail**

Run: `conda run -n dragenfivebase-dev nf-test test modules/local/dragen/tumornormal_sort/tests/main.nf.test`
Expected: FAIL, the script `../main.nf` does not exist.

- [ ] **Step 3: Write the module and the config block.**

- [ ] **Step 4: Run them to see them pass**

Run: `conda run -n dragenfivebase-dev nf-test test modules/local/dragen/tumornormal_sort/tests/main.nf.test`
Expected: PASS. If a published file is a dangling link or the directory level is lost, the publish rule is wrong; fix it there, not in the script.

- [ ] **Step 5: Commit**

```bash
git add modules/local/dragen/tumornormal_sort conf/modules.config
git commit -m "feat: publish a pair's files per library and per pair"
```

---

### Task 5: The `normal` column and the start-up checks

**Files:**
- Modify: `assets/schema_input.json`
- Modify: `subworkflows/local/utils_nfcore_dragenfivebase_pipeline/main.nf`
- Modify: `tests/default.nf.test`
- Modify: `docs/usage.md` (section "Samplesheet")

**Interfaces:**
- Produces in `assets/schema_input.json`: property `normal`, type string, the pattern of `sample`, `"meta": ["normal"]`, an `errorMessage` in the style of `sample`'s. Not required.
- Produces in the subworkflow file, in its FUNCTIONS section:

```groovy
def assertKnownColumns(String samplesheet)   // reads the first line of the CSV
def pairsOf(List rows)                       // -> Map<String,String>, tumor name to normal name, in samplesheet order
def describePairs(Map pairs, int libraries)  // -> List<String>, the start-up log lines
```

- `PIPELINE_INITIALISATION` calls `assertKnownColumns(input)` before `samplesheetToList`, calls `pairsOf` after the existing checks, logs each line of `describePairs` with `log.info`, and gains the output `pairs`: `channel.fromList(pairs.collect { tumor, normal -> [ tumor, normal ] })`. Its `samplesheet` output is unchanged in shape: one item per library, `meta` holding `id` only.
- Messages the tests pin (each is an `error(...)`):

| Case | Message |
|---|---|
| unknown column | `The samplesheet has columns this pipeline does not read: <names>. It reads sample, fastq_1, fastq_2, normal and genome.` |
| normal not in the sheet | `<tumor>: its normal '<normal>' is not a sample in the samplesheet.` |
| lanes disagree | `<sample>: its rows disagree on normal.` |
| names itself | `<sample>: a sample cannot be its own normal.` |
| a normal with a normal | `<normal>: it is the normal of <tumor>, so it cannot name a normal of its own.` |
| two tumors, one normal | `<normal>: more than one tumor names it as normal (<tumors>); a normal can serve one tumor.` |
| a sample named like a pair | `<sample>: this is also the name of the pair <tumor> and <normal>; rename the sample.` |

- Log lines: `Tumor-normal pairs: <n>; single libraries: <m>`, then one line per pair, `  <tumor> (tumor) with <normal> (normal)`. `<m>` counts libraries in no pair.
- A header is compared after removing surrounding spaces and a trailing carriage return.

- [ ] **Step 1: Write the failing tests** in `tests/default.nf.test`. Extend `writeSamplesheet` with an optional header argument, default `'sample,fastq_1,fastq_2,genome'`, so existing tests are untouched. All use `options "-stub"`; in a stub run `FASTQ_UMI_LAYOUT` reports `inline` for every library, whatever the FASTQ holds. With `i`, `h`, `r` for the inline, header and random fixture pairs:

| Test | Rows (`sample, reads, normal`) | Asserts |
|---|---|---|
| `a column the pipeline does not read` | header `sample,fastq_1,fastq_2,patient,status`, one library | failed; no task; the unknown-column message naming `patient, status` |
| `a misspelt normal header` | header `sample,fastq_1,fastq_2,Normal` | failed; no task; the message names `Normal` |
| `a spreadsheet's line endings and spaces are accepted` | header `sample,fastq_1,fastq_2, normal ` and every line ending `\r\n`; rows `t1,i,n1` and `n1,r,` | success; stdout holds `Tumor-normal pairs: 1; single libraries: 0` |
| `a normal that is not in the samplesheet` | `t1,i,nX` | failed; no task; `t1: its normal 'nX' is not a sample` |
| `lanes that disagree on normal` | `t1,i,n1`; `t1,h,`; `n1,r,` | failed; no task; `t1: its rows disagree on normal` |
| `a sample that names itself` | `t1,i,t1` | failed; `a sample cannot be its own normal` |
| `a normal with a normal of its own` | `t1,i,n1`; `n1,h,n2`; `n2,r,` | failed; `it cannot name a normal of its own` |
| `two tumors with one normal` | `t1,i,n1`; `t2,h,n1`; `n1,r,` | failed; `more than one tumor names it as normal (t1, t2)` |
| `a sample named like a pair` | `t1,i,n1`; `n1,h,`; `t1_vs_n1,r,` | failed; `this is also the name of the pair t1 and n1` |
| `pairs are listed at start-up` | `t1,i,n1`; `n1,r,`; `lib_b,h,` | stdout holds `Tumor-normal pairs: 1; single libraries: 1` and `t1 (tumor) with n1 (normal)` |

  Until Task 6 the workflow still runs every library on its own, so the two tests that succeed here show the start-up lines only; Task 6 tests what a pair then runs.

- [ ] **Step 2: Run them to see them fail**

Run: `conda run -n dragenfivebase-dev nf-test test tests/default.nf.test`
Expected: the new tests fail; the existing ones pass.

- [ ] **Step 3: Add the schema property and the three functions, and wire them into `PIPELINE_INITIALISATION`.**

- [ ] **Step 4: Run them to see them pass**

Run: `conda run -n dragenfivebase-dev nf-test test tests/default.nf.test`
Expected: all pass, with the `two libraries` snapshot unchanged.

- [ ] **Step 5: Rewrite the "Samplesheet" section of `docs/usage.md`**: the `normal` column with the three-row example of spec 4.2, the seven refusals, the start-up lines, and "a column the pipeline does not read stops the run" in place of "other columns are ignored".

- [ ] **Step 6: Commit**

```bash
git add assets/schema_input.json subworkflows/local/utils_nfcore_dragenfivebase_pipeline/main.nf tests/default.nf.test docs/usage.md
git commit -m "feat: declare tumor-normal pairs in the samplesheet and check them at start-up"
```

---

### Task 6: Wire the workflow

**Files:**
- Modify: `main.nf`, `workflows/dragenfivebase.nf`
- Modify: `nextflow.config`, `nextflow_schema.json`, `conf/modules.config`
- Modify: `tests/default.nf.test`, `tests/default.nf.test.snap`
- Modify: `docs/output.md`, `docs/usage.md`, `README.md`, `CHANGELOG.md`

**Interfaces:**
- Consumes: `PIPELINE_INITIALISATION.out.pairs` (Task 5), `DRAGEN_FIVEBASE_TUMORNORMAL` (Task 3), `DRAGEN_TUMORNORMAL_SORT` (Task 4).
- `DRAGENFIVEBASE` takes one more input after `ch_samplesheet`: `ch_pairs`, a channel of `[ tumor, normal ]`. `main.nf` passes it through `SIGNPOSTCANCERANALYTICS_DRAGENFIVEBASE`.
- New parameter `dragen_vc_systematic_noise`, default `null`; in `nextflow_schema.json` under `dragen_options`: string, `format: file-path`, `exists: true`, description "Systematic-noise file for the small-variant caller in tumor-normal runs; Illumina recommends one." When set, `ext.args2` of `DRAGEN_FIVEBASE_TUMORNORMAL` gains `--vc-systematic-noise <path>`.
- In the workflow, after the UMI layout is attached:
  - a library in no pair goes to `DRAGEN_FIVEBASE` with the `meta` it has today (`id`, `umi_layout`);
  - each pair becomes `[ [id: "${tumor}_vs_${normal}", tumor: tumor, normal: normal, umi_layout: layout], tumor_reads, normal_reads ]`;
  - a pair whose libraries differ in layout is `error("${tumor} and ${normal}: a pair needs one UMI layout, but ${tumor} is ${a} and ${normal} is ${b}.")`;
  - when there is a pair and `params.dragen_vc_systematic_noise` is unset, one `log.warn "No --dragen_vc_systematic_noise file was given. Illumina recommends one for tumor-normal runs."`;
  - the existing warning for `header` libraries also fires once per pair with that layout.
- When not a preview: `DRAGEN_TUMORNORMAL_SORT` takes `results` joined with `usage` by `meta`; `CONVERSION_SUMMARY` receives the single libraries' `methyl_metrics` and both files of every pair, collected together; MultiQC also receives each pair's `*.mapping_metrics.csv` from the `pair` output.
- A preview stops after the two DRAGEN processes, as today.

- [ ] **Step 1: Write the failing tests** in `tests/default.nf.test`, with `options "-stub"` unless the row says otherwise:

| Test | Sheet | Asserts |
|---|---|---|
| `a pair with two lanes each` | tumor `t1` on the inline pair and a copy of it, normal `n1` on the header pair and a copy of it (copies written under `$launchDir/input/lane2/`, so the four files differ) | success; one task ending `:DRAGEN_FIVEBASE_TUMORNORMAL` and none ending `:DRAGEN_FIVEBASE`; stdout holds `Tumor-normal pairs: 1; single libraries: 0` |
| `a pair and a single library` | `t1,i,n1`; `n1,r,`; `lib_b,h,` | success; one succeeded task whose name ends `:DRAGEN_FIVEBASE_TUMORNORMAL`, one ending `:DRAGEN_FIVEBASE`, one `:DRAGEN_TUMORNORMAL_SORT`; published: `dragen/t1/t1.methyl_metrics.csv`, `dragen/n1/n1.methyl_metrics.csv`, `dragen/t1_vs_n1/dragen_run_stub.log`, `dragen/lib_b/lib_b.methyl_metrics.csv`, `conversion/conversion_efficiency.tsv`, `multiqc/multiqc_report.html`; not published: `dragen/t1/dragen_run_stub.log`; stdout holds the systematic-noise warning; a snapshot of stable paths and contents, as the `two libraries` test takes |
| `a dry run with a pair` | same sheet, `dragen_metering_preview = true` | success; no task named `:DRAGEN_TUMORNORMAL_SORT`, `:CONVERSION_SUMMARY` or `:MULTIQC`; `dragen/t1_vs_n1/dragen_run_stub.log` and `dragen/lib_b/dragen_run_stub.log` published; no `Software_run_*_usage.txt` and no `conversion` directory under `outdir` |
| `a pair with two UMI layouts` | `t1,i,n1`; `n1,h,`; **no `-stub`**, so the layout check reads the FASTQs | failed; no task whose name holds `DRAGEN`; `a pair needs one UMI layout, but t1 is inline and n1 is header` |
| `a noise file silences the reminder` | the first sheet, `dragen_vc_systematic_noise` set to `"$projectDir/assets/adapter_5base.fa"` | success; stdout does not hold `No --dragen_vc_systematic_noise` |

- [ ] **Step 2: Run them to see them fail**

Run: `conda run -n dragenfivebase-dev nf-test test tests/default.nf.test`
Expected: the five new tests fail; `two libraries` passes with its snapshot unchanged.

- [ ] **Step 3: Wire the workflow, the parameter and the `ext.args2` line.**

- [ ] **Step 4: Run every test**

Run: `uvx pytest tests/python -q && conda run -n dragenfivebase-dev nf-test test`
Expected: all pass. The `two libraries` snapshot is unchanged; the new test writes its own. Read the new snapshot before committing it: it must list the files above and no file of one library under another's directory.

- [ ] **Step 5: Add one test to the pair module suite for the noise option.** In `modules/local/dragen/fivebase_tumornormal/tests/main.nf.test`: `the noise file reaches the command line`, with `params.dragen_vc_systematic_noise = "$projectDir/assets/adapter_5base.fa"`, asserting the log holds `--vc-systematic-noise ` followed by that path. Run that suite; expected PASS.

- [ ] **Step 6: Update the documents.**
  - `docs/output.md`: the tree of spec 4.5; a section for `dragen/<tumor>_vs_<normal>/`; a note that a paired library has no usage file, log or replay file in its own directory and where they are; that the pair's usage file covers both libraries.
  - `docs/usage.md`: a section "Tumor-normal pairs" (what a pair runs, the callers, `--dragen_vc_systematic_noise`, that a failed pair meters both libraries again on a rerun); the parameter table; the dry-run check commands, which now also list `dragen/<tumor>_vs_<normal>/`.
  - `README.md`: one sentence in the step list. `CHANGELOG.md`: an "Added" entry.

- [ ] **Step 7: Lint**

Run: `conda run -n dragenfivebase-dev nf-core pipelines lint`
Expected: no failed test. If the lint warns about `modules/local/dragen/functions.nf` not being a module directory, move it to `modules/local/dragen/functions/main.nf`, change the two `include` lines to `'../functions/main'`, and rerun the DRAGEN suites and the lint.

- [ ] **Step 8: Commit**

```bash
git add main.nf workflows/dragenfivebase.nf nextflow.config nextflow_schema.json conf/modules.config tests modules/local/dragen docs README.md CHANGELOG.md
git commit -m "feat: run tumor-normal pairs beside single libraries"
```

---

### Task 7: Review of the branch before anything is metered

**Files:** none of its own.

- [ ] **Step 1: Run everything once more from a clean state.**

Run: `rm -rf .nf-test && uvx pytest tests/python -q && conda run -n dragenfivebase-dev nf-test test && conda run -n dragenfivebase-dev nf-core pipelines lint`
Expected: all pass, no lint failure.

- [ ] **Step 2: Read the diff against `main` for the guardrails.** `git diff main...HEAD -- bin/dragen_run.sh modules/local/dragen conf`. Confirm by reading: the retry loop and the two `ext.args` checks exist in one file each; both DRAGEN processes carry `label 'dragen'`; `--metering-preview` is the first DRAGEN argument in both; no file holds `--umi-enable true` or `clip-pe-overhang` as an option passed to DRAGEN.

- [ ] **Step 3: Request a code review** with superpowers:requesting-code-review, and fix what it finds that is critical or high before Task 9.

---

### Task 8: Pin `--umi-enable false`

Only if Task 1 recorded **accepted**. If it recorded **refused**, skip this task; spec 4.4 already says so.

**Files:**
- Modify: `conf/modules.config`
- Modify: `modules/local/dragen/fivebase/tests/main.nf.test`, `modules/local/dragen/fivebase_tumornormal/tests/main.nf.test`
- Modify: `docs/usage.md`, `CHANGELOG.md`

- [ ] **Step 1: Write the failing assertions.** In the first test of each DRAGEN suite, add `'--umi-enable false'` to the list of strings the log must hold.

- [ ] **Step 2: Run to see them fail**

Run: `conda run -n dragenfivebase-dev nf-test test modules/local/dragen`
Expected: those two tests fail on the new string.

- [ ] **Step 3: Add `'--umi-enable false',`** to the shared recipe list in `conf/modules.config`, after `'--enable-duplicate-marking true',`.

- [ ] **Step 4: Run every nf-test**

Run: `conda run -n dragenfivebase-dev nf-test test`
Expected: all pass. The pipeline snapshots hold no command line, so they do not change.

- [ ] **Step 5: Say it in the documents.** `docs/usage.md`, section "UMI layouts": neither layout collapses UMIs, and the recipe passes `--umi-enable false`. `CHANGELOG.md`: one line.

- [ ] **Step 6: Commit**

```bash
git add conf/modules.config modules/local/dragen docs/usage.md CHANGELOG.md
git commit -m "feat: pass --umi-enable false so UMIs are never collapsed"
```

---

### Task 9: Acceptance on cayuga

Needs the VPN. Ashley has approved this spend in the spec (section 5): about 0.26 Gb.

**Files:**
- Modify: `CHANGELOG.md`, `docs/superpowers/specs/2026-12-01-tumor-normal-mode-design.md` (a section 3.3, "Acceptance")

**Interfaces:**
- Consumes: `scripts/cayuga_launch.sh`, `-profile cayuga`, the baseline table at the top of this plan, the six pairs of spec 5.1.

Paths on cayuga. Code: `/athena/elementolab/scratch/asd2007/sp/dragenfivebase-tn`, a new directory; the phase 1 copy at `.../sp/dragenfivebase` is not touched. `BASE=/athena/elementolab/scratch/asd2007/sp/datasets/testpools/ecms7991/processed`. Phase 1 sheet: `$BASE/samplesheet.csv`. Phase 1 table: `$BASE/results-dragenfivebase/conversion/conversion_efficiency.tsv`. This task's directory: `TN=$BASE/dragenfivebase-tn`, holding `sheet35.csv`, `sheet13.csv` and the launch directories `preview/` and `run/`. Results: `$BASE/results-dragenfivebase-tn-preview` and `$BASE/results-dragenfivebase-tn`.

- [ ] **Step 1: Copy the code.** `rsync -a --delete --exclude .git --exclude .nf-test --exclude work --exclude results --exclude spike ./ cayuga:/athena/elementolab/scratch/asd2007/sp/dragenfivebase-tn/`

- [ ] **Step 2: Write the two sheets on cayuga.** `sheet35.csv` is `$BASE/samplesheet.csv` with its `genome` column replaced by `normal`, filled for the six tumors of spec 5.1 and empty elsewhere. `sheet13.csv` starts as the header and the two PM2083 pair rows only.

Check: `awk -F, 'NR>1 && $4!=""' $TN/sheet35.csv | cut -d, -f1,4` prints exactly the six pairs of spec 5.1.

- [ ] **Step 3: Dry run over all 35 libraries (free; gate 3).** Write `$TN/preview.json` holding `{"dragen_metering_preview": true}` and launch from a login shell:

```bash
cd /athena/elementolab/scratch/asd2007/sp/dragenfivebase-tn
scripts/cayuga_launch.sh $TN/preview $TN/sheet35.csv $BASE/results-dragenfivebase-tn-preview -params-file $TN/preview.json
```

Expected: `nextflow.out` ends in success and holds `Tumor-normal pairs: 6; single libraries: 23` and the six pair lines; 29 directories under `results-dragenfivebase-tn-preview/dragen/`, each with a `dragen_run_*.log` that holds `This run will be metered as a 5-Base product` and `Dry run requested`; no `Software_run_*_usage.txt`, no BAM and no `conversion` directory anywhere under the preview directories. If a DRAGEN task fails, stop and use superpowers:systematic-debugging; do not go on to a metered step.

- [ ] **Step 4: METERED, the PM2083 pair (gate 4).**

```bash
scripts/cayuga_launch.sh $TN/run $TN/sheet13.csv $BASE/results-dragenfivebase-tn
```

Expected: success; `cat $BASE/results-dragenfivebase-tn/dragen/PM2083_Z1_Case_5-base_vs_PM2083_BUF1_Ctrl_5-base/Software_run_*_usage.txt` prints `5base: 31640842`; the two library rows of `conversion_efficiency.tsv` carry the counts of the baseline table. A difference is a finding to investigate, not to explain away. Stop here if either check fails.

- [ ] **Step 5: METERED, the other five pairs and one single library (gate 5).** Add to `$TN/sheet13.csv`, in place, the ten rows of the other five pairs and the row of `PM2083_cfP1-cfP2_cfDNA_5-base`. Launch the same command again; the launcher resumes its session and the PM2083 pair comes from the cache.

Expected: success; `conversion_efficiency.tsv` has 15 lines; and this prints nothing:

```bash
NEW=$BASE/results-dragenfivebase-tn/conversion/conversion_efficiency.tsv
OLD=$BASE/results-dragenfivebase/conversion/conversion_efficiency.tsv
grep -v -e '^sample' -e '^pooled' "$NEW" | while IFS= read -r row; do grep -qxF "$row" "$OLD" || echo "DIFFERS: ${row%%$'\t'*}"; done
```

- [ ] **Step 6: Each paired library's files are its own (gate 6).** For each of the 12 paired libraries `L`, under `dragen/L/`: `L.bam`, `L.bam.bai`, at least one `L*CX_report.txt.gz`, at least one `L*M-bias.txt`, and `L.methyl_metrics.csv` exist; and `gzip -dc dragen/L/L.bam 2>/dev/null | head -c 200000 | strings | grep -m1 '^@RG'` holds `SM:L`.

- [ ] **Step 7: Seven DRAGEN tasks, one attempt each (gate 7).** In `results-dragenfivebase-tn/pipeline_info/execution_trace_*.txt` across the two metered launches: six rows naming `DRAGEN_FIVEBASE_TUMORNORMAL` and one naming `DRAGEN_FIVEBASE (` are `COMPLETED`, the PM2083 pair is `CACHED` in the second launch, and none is `FAILED`. Sum the seven usage files and record the total.

- [ ] **Step 8: The key is nowhere it should not be (gate 8).** With `KEY_FILE` set to the key's path: `grep -rlF -f "$KEY_FILE" "$TN" "$BASE/results-dragenfivebase-tn" "$BASE/results-dragenfivebase-tn-preview"`. Expected: no output, exit status 1.

- [ ] **Step 9: Look at what MultiQC made of the pairs.** Open the report's DRAGEN mapping section. If MultiQC failed on a pair's mapping metrics, or shows a pair under a name that hides which library is which, record it; the fix is to leave pair mapping metrics out of MultiQC's input in `workflows/dragenfivebase.nf`, as its own commit, with the stub tests rerun.

- [ ] **Step 10: Record and report.** Copy `conversion_efficiency.tsv` and `multiqc_report.html` to `results/tn-acceptance/` in the local worktree (ignored by git). Write section 3.3 of the spec (date, commit, the eight gates and their results, total usage) and a `CHANGELOG.md` line; commit `docs: record the tumor-normal acceptance run`. Write the same to the board with `signpost-ec2 board set M6-15 --progress "..."` and `--rule-output` for the gate results, then `signpost-ec2 board lint` and `signpost-ec2 board render`. Report to Ashley: the gates, the usage total, anything from Step 9, and the three open items of spec section 7. The reading is his.
