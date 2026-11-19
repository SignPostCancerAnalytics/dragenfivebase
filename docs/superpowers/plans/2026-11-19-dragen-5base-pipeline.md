# dragenfivebase Phase 1 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A Nextflow pipeline that takes a samplesheet of 5-base FASTQs, runs DRAGEN 4.6.2 once per library on cayuga through Slurm, and writes `conversion_efficiency.tsv` and a MultiQC report.

**Architecture:** The nf-core 4.2.2 template with three local modules (`FASTQ_UMI_LAYOUT`, `DRAGEN_FIVEBASE`, `CONVERSION_SUMMARY`) and nf-core `MULTIQC`. DRAGEN runs as a host binary with no container; a `dragen` process label carries its resources, its no-retry rule and its environment. The two Python steps are stdlib scripts in `bin/`, unit-tested with pytest. Module tests run the real script blocks against a fake `dragen` executable, so no licence is needed before Task 7.

**Tech Stack:** Nextflow 26.04 (template floor 25.10.4), nf-core/tools 4.2.2, nf-schema 2.7.3, nf-test 0.9.5, Python 3.12 stdlib, pytest, MultiQC 1.35, DRAGEN 4.6.2 software mode, Slurm.

**Spec:** `docs/superpowers/specs/2026-11-19-dragen-5base-pipeline-design.md`. Read it before any task.

## Global Constraints

- **The API key is never read, printed, copied, staged or put on a command line.** Only its path travels, as the environment variable `DRAGEN_API_KEY_FILE`. Never pass `--api-key-file`, `--lic-server` or `DRAGEN_API_KEY_VALUE`.
- **Never pass `--Aligner.clip-pe-overhang`.** It crashes the cytosine report in 4.6.2 (spec 7.1).
- **DRAGEN processes never retry:** `maxRetries = 0`, `errorStrategy = 'finish'`, `maxForks` from `--dragen_max_forks`, default 4. Amended after the build by Ashley's ruling (spec 4.5a): a licence refusal before the analysis starts is retried inside the task script, and nothing else is.
- **Metering.** Only the steps marked METERED in Task 7 start a real DRAGEN analysis. Together they use about 1 Gb of 5-Base usage. Everything else is free, including `--metering-preview`.
- DRAGEN modules declare no `conda` and no `container`. DRAGEN is at `/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64` on cayuga.
- `--methylation-baseq-threshold` defaults to 30.
- Reference on cayuga: `/athena/elementolab/scratch/asd2007/sp/reference/dragen/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1` (38 GB, already unpacked, `methyl_cg/` at its top level).
- Nextflow on cayuga: the user's shell pins `NXF_VER=25.10.2`, below the template floor. Runs of this pipeline set `NXF_VER=26.04.1` themselves. Do not edit `.bashrc`.
- **Command-line parameters arrive as strings** on Nextflow 26.04.1 (measured: `--flag false` is the truthy string `"false"`, `--n 2` is `"2"`). Values from config, profiles and `-params-file` keep their types. After the review's fix wave the switch is read once, in `main.nf`, and passed to the module as an input (spec 4.5a). Before that, the rule was: the dry-run switch is always read as `params.dragen_metering_preview.toString().toLowerCase() != 'false'`: only an explicit false starts a metered run, and any other value (`true`, `"TRUE"`, `"1"`, a typo) is a free preview. Integers used by Nextflow itself are cast.
- cayuga's login node refuses bursts of short SSH connections. Reuse one multiplexed connection, and wait on long jobs with one background poll.
- Python: stdlib only, must run on 3.12, frozen dataclasses, no mutation of inputs, functions under 50 lines, named constants for thresholds.
- Git: work on branch `dev`. Commit messages are `<type>: <description>` with no attribution lines. No em-dashes in prose, in any file.
- The pipeline reads nothing from `spike/`. Fixtures it needs are copied into `tests/fixtures/`. The template ignores any directory named `data`, which is why they are not in `tests/data/`.
- No licence file is added; that is a business decision nobody has made.
- Pipeline name `dragenfivebase`, organisation `SignPostCancerAnalytics`, repository `https://github.com/SignPostCancerAnalytics/dragenfivebase`. Ashley ruled on 2026-11-19 that the repository name matches the pipeline name, and the repository was renamed from `dragen-nf` that day. The local checkout folder is still called `dragen-nf`; leave it.

## Review Focus

Inputs the spec implies and a person will meet. Each has a test in the task that owns the code.

1. **A FASTQ too small to classify.** Top-120 coverage is meaningless on a few hundred reads, so the layout check must stop and name the file, not guess. Test in Task 2.
2. **Lanes or mates of one library that disagree on UMI layout.** The run stops and names both files. Test in Task 2.
3. **A library with no reads on a control.** Its rate is `NA` with flag `low_n`; no division by zero, and the pooled row still appears. Test in Task 3.
4. **A hash table without `methyl_cg/`.** The run stops at start-up, before any task and so before any metering. Test in Task 5.
5. **The same FASTQ listed twice in the samplesheet.** It would be metered twice and double its counts, so the run stops and names the file. Test in Task 5.

## Baseline for Task 7

Spike run 4 is the direct DRAGEN run with the approved reference and threshold (spec 7.4). The pipeline's row for `PM2083_cfP1-cfP2_cfDNA_5-base` must equal it:

| Rate | Methylated | Total |
|---|---|---|
| `efficiency` (pUC19 CpG) | 1,138 | 1,186 |
| `off_target_cpg` (lambda CpG) | 35 | 3,896 |
| `off_target_all` (lambda, all contexts) | 182 | 14,887 |

## File Structure

```
dev-environment.yml                         pinned dev tools (conda)
main.nf, nextflow.config, nextflow_schema.json   template, extended
conf/base.config                            template + the `dragen` label
conf/modules.config                         the DRAGEN recipe, publish paths
conf/cayuga.config                          Slurm, Singularity, DRAGEN and reference paths
conf/test.config                            fake DRAGEN and a stub index for nf-test
assets/schema_input.json                    sample, fastq_1, fastq_2 (both reads required)
assets/adapter_5base.fa                     the adapter CTGTCTCTTATACACATCT
bin/fastq_umi_layout.py                     classify a library as `header` or `inline`
bin/conversion_summary.py                   methyl_metrics.csv files -> the table
modules/local/fastq_umi_layout/             main.nf, tests/main.nf.test
modules/local/dragen/fivebase/              main.nf, tests/main.nf.test
modules/local/conversion_summary/           main.nf, tests/main.nf.test
workflows/dragenfivebase.nf                 wiring
subworkflows/local/utils_nfcore_dragenfivebase_pipeline/main.nf   input checks
scripts/cayuga_launch.sh                    start a run on cayuga in the background
tests/default.nf.test                       whole-workflow stub tests
tests/fake_dragen/bin/dragen                stand-in for DRAGEN in tests
tests/fixtures/{fastq,methyl_metrics,index}/    fixtures
tests/python/                               pytest files, conftest.py, fastq_factory.py
.github/workflows/ci.yml                    pytest, lint, nf-test
docs/usage.md, docs/output.md, README.md, CHANGELOG.md
```

---

### Task 1: Dev environment and template scaffold

**Files:**
- Create: `dev-environment.yml`, and the template tree listed above
- Leave untouched: `docs/superpowers/`, `spike/`

**Interfaces:**
- Produces: a repo in which `nextflow config -profile test .` parses; the workflow is named `DRAGENFIVEBASE` in `workflows/dragenfivebase.nf`; the conda env `dragenfivebase-dev`.

- [ ] **Step 1: Branch.** `git switch -c dev`

- [ ] **Step 2: Write `dev-environment.yml` and create the env**

```yaml
name: dragenfivebase-dev
channels: [conda-forge, bioconda]
dependencies:
  - nextflow=26.04
  - nf-core=4.2.2
  - nf-test=0.9.5
  - multiqc
  - pytest
```

`multiqc` is there because the MULTIQC module probes its version even in a stub run.

Run: `mamba env create -f dev-environment.yml && conda activate dragenfivebase-dev && nextflow -version && nf-core --version && nf-test version`
Expected: Nextflow 26.04.x, nf-core 4.2.2, nf-test 0.9.5. Every later command runs inside this env (`conda run -n dragenfivebase-dev <command>` from a non-interactive shell).

- [ ] **Step 3: Generate the template outside the repo and copy it in**

`nf-core pipelines create` runs `git init` and commits in its output directory, so it must not point at this repo. Write this to `$TMP/template.yml` (`TMP=$(mktemp -d)`), with `outdir` set to the absolute path `$TMP/pipeline`:

```yaml
org: SignPostCancerAnalytics
name: dragenfivebase
description: DRAGEN 5-base analysis in software mode on Slurm
author: Ashley Doane
version: 0.1.0dev
is_nfcore: false
skip_features: [github, ci, igenomes, fastqc, gitpod, codespaces, email, adaptivecard,
                slackreport, seqera_platform, rocrate, github_badges, vscode,
                nf_core_configs, license]
```

Run: `mkdir "$TMP/pipeline" && nf-core pipelines create --template-yaml "$TMP/template.yml" --force && rsync -a --exclude .git "$TMP/pipeline/" .`

- [ ] **Step 4: Fill in the manifest.** In `nextflow.config`, give the one `contributors` entry `name: 'Ashley Doane'`, `contribution: ['author']`, every other field empty. Check that `manifest.homePage` is `https://github.com/SignPostCancerAnalytics/dragenfivebase`, which the template writes because the repository and the pipeline share a name.

- [ ] **Step 5: Verify**

Run: `nextflow config -profile test . > /dev/null && ls workflows/dragenfivebase.nf modules/nf-core/multiqc/main.nf nf-test.config && ! ls LICENSE .github 2>/dev/null`
Expected: exit 0, the three paths listed.

- [ ] **Step 6: Commit.** `git add -A && git commit -m "chore: add the nf-core 4.2.2 template as dragenfivebase"`

---

### Task 2: UMI layout check

**Files:**
- Create: `bin/fastq_umi_layout.py`, `modules/local/fastq_umi_layout/main.nf`, `modules/local/fastq_umi_layout/tests/main.nf.test`
- Create: `tests/python/conftest.py`, `tests/python/fastq_factory.py`, `tests/python/test_fastq_umi_layout.py`, `tests/fixtures/fastq/{inline,header,random}_R{1,2}.fastq.gz`

**Interfaces:**
- Produces, Python: `classify_fastq(path: Path, sample_reads: int = 20000, min_inline_fraction: float = 0.8) -> str`, `classify_library(paths: Sequence[Path], ...) -> str`, `LayoutError(ValueError)`, `main(argv: Sequence[str]) -> int`.
- Produces, CLI: `fastq_umi_layout.py [--sample-reads N] [--min-inline-fraction F] FASTQ [FASTQ ...]` prints `header` or `inline`, exit 0; on `LayoutError` prints `ERROR: <message>` to stderr, exit 1.
- Produces, Nextflow: `FASTQ_UMI_LAYOUT( tuple val(meta), path(reads) )` emits `layout: tuple val(meta), env('layout')`.
- Produces, test helper: `write_fastq(path: Path, kind: str, reads: int, seed: int) -> Path`, `kind` in `inline | header | random`.

The rules (constants `UMI_LENGTH = 7`, `KNOWN_UMI_COUNT = 120`, `MIN_SAMPLE_READS = 2000`):

- Read the first `sample_reads` records of the gzipped FASTQ. Fewer than `MIN_SAMPLE_READS` records is a `LayoutError` that names the file and gives the count.
- `header`: in every sampled record, the first whitespace-delimited token of the name has an eighth colon-separated field matching `^[ACGTN]+\+[ACGTN]+$`. Some but not all is a `LayoutError`.
- `inline`: no record has that field, and the 120 commonest leading 7-mers cover at least `min_inline_fraction` of sampled reads. The test pools measured 94 to 97.5%; reads without inline UMIs measured 5 to 7%.
- Anything else is a `LayoutError` naming the file and the fraction found.
- `classify_library` classifies every file and raises `LayoutError` naming each file with its layout unless all agree.

- [ ] **Step 1: Write `tests/python/conftest.py`** so tests can import from `bin/` and from `tests/python/`: insert both directories into `sys.path`.

- [ ] **Step 2: Write `tests/python/fastq_factory.py`**

`write_fastq` writes 50-base reads with a seeded `random.Random`, through `gzip.GzipFile(mtime=0)` so bytes are reproducible. `inline`: name `@M:1:FC:1:1101:{i}:{i} 1:N:0:ACGT`, sequence = one of 120 fixed 7-mers, then `T`, then random bases. `header`: name `@M:1:FC:1:1101:{i}:{i}:AAGGATG+GCGAATG 1:N:0:ACGT`, random sequence. `random`: the `inline` name with a random sequence. Run as a script with one argument, a directory, it writes the six fixture files at 2,500 reads each.

- [ ] **Step 3: Write the failing tests** in `tests/python/test_fastq_umi_layout.py`

```python
import pytest
import fastq_umi_layout as layout
from fastq_factory import write_fastq


def make(tmp_path, name, kind, reads=3000, seed=1):
    return write_fastq(tmp_path / name, kind=kind, reads=reads, seed=seed)


def test_inline_umis_are_detected(tmp_path):
    assert layout.classify_fastq(make(tmp_path, "a_R1.fastq.gz", "inline")) == "inline"


def test_umi_in_the_read_name_is_header(tmp_path):
    assert layout.classify_fastq(make(tmp_path, "a_R1.fastq.gz", "header")) == "header"


def test_reads_with_no_umi_anywhere_stop_with_the_file_named(tmp_path):
    with pytest.raises(layout.LayoutError, match="odd_R1.fastq.gz"):
        layout.classify_fastq(make(tmp_path, "odd_R1.fastq.gz", "random"))


def test_too_few_reads_stop_with_the_file_and_count_named(tmp_path):
    with pytest.raises(layout.LayoutError, match=r"tiny_R1\.fastq\.gz.*1999"):
        layout.classify_fastq(make(tmp_path, "tiny_R1.fastq.gz", "inline", reads=1999))


def test_files_that_disagree_stop_the_library(tmp_path):
    files = [make(tmp_path, "L1_R1.fastq.gz", "inline"), make(tmp_path, "L2_R1.fastq.gz", "header")]
    with pytest.raises(layout.LayoutError, match=r"L1_R1\.fastq\.gz.*L2_R1\.fastq\.gz"):
        layout.classify_library(files)


def test_main_prints_the_layout(tmp_path, capsys):
    files = [make(tmp_path, "a_R1.fastq.gz", "inline"), make(tmp_path, "a_R2.fastq.gz", "inline", seed=2)]
    assert layout.main([str(f) for f in files]) == 0
    assert capsys.readouterr().out.strip() == "inline"


def test_main_reports_the_error_and_returns_1(tmp_path, capsys):
    assert layout.main([str(make(tmp_path, "odd_R1.fastq.gz", "random"))]) == 1
    assert "odd_R1.fastq.gz" in capsys.readouterr().err
```

- [ ] **Step 4: Run them.** `pytest tests/python/test_fastq_umi_layout.py -q`. Expected: FAIL, `No module named 'fastq_umi_layout'`.

- [ ] **Step 5: Implement `bin/fastq_umi_layout.py`** to the interface and rules above. Shebang `#!/usr/bin/env python3`, mode 755.

- [ ] **Step 6: Run them.** Same command. Expected: 7 passed.

- [ ] **Step 7: Write the fixtures.** `python tests/python/fastq_factory.py tests/fixtures/fastq`. Expected: six files, each under 200 KB.

- [ ] **Step 8: Write the failing module test** `modules/local/fastq_umi_layout/tests/main.nf.test`: a `nextflow_process` for `FASTQ_UMI_LAYOUT` with three tests. Inputs are `[ [id: 'lib1'], [ file("$projectDir/tests/fixtures/fastq/<kind>_R1.fastq.gz"), file(".../<kind>_R2.fastq.gz") ] ]`.

| Test | Asserts |
|---|---|
| inline pair | `process.success`, `process.out.layout[0][1] == 'inline'` |
| header pair | `process.success`, `process.out.layout[0][1] == 'header'` |
| random pair | `process.failed`, `process.errorReport.contains('random_R1.fastq.gz')` |

Run: `nf-test test modules/local/fastq_umi_layout/tests/main.nf.test`. Expected: FAIL, the module does not exist.

- [ ] **Step 9: Write `modules/local/fastq_umi_layout/main.nf`**

`tag "${meta.id}"`, `label 'process_single'`, `conda "conda-forge::python=3.12"`, container `https://depot.galaxyproject.org/singularity/python:3.12` under Singularity or Apptainer and `biocontainers/python:3.12` otherwise (the form `modules/nf-core/multiqc/main.nf` uses). Script: `layout=$(fastq_umi_layout.py ${task.ext.args ?: ''} ${reads})`. Stub: `layout=inline`. Versions go to the `versions` topic as `tuple val("${task.process}"), val('python'), eval('python3 --version | sed "s/Python //"')`.

- [ ] **Step 10: Run the module test.** Expected: 3 passed.

- [ ] **Step 11: Commit.** `git add bin modules/local/fastq_umi_layout tests && git commit -m "feat: detect inline UMIs before DRAGEN runs"`

---

### Task 3: Conversion table

**Files:**
- Create: `bin/conversion_summary.py`, `modules/local/conversion_summary/main.nf`, `modules/local/conversion_summary/tests/main.nf.test`, `tests/python/test_conversion_summary.py`
- Create: `tests/fixtures/methyl_metrics/lib_no_threshold.methyl_metrics.csv` (copy of `spike/2026-11-19/run2-no-overhang/*.methyl_metrics.csv`) and `lib_baseq30.methyl_metrics.csv` (copy of the `run3-baseq30` one)

**Interfaces:**
- Produces, Python: frozen dataclasses `Counts(methylated: int, total: int)`, `Range(low: float, high: float)`, `LibraryCounts(sample: str, efficiency: Counts, off_target_cpg: Counts, off_target_all: Counts)`; `parse_methyl_metrics(path: Path) -> LibraryCounts`; `wilson_interval(counts: Counts) -> tuple[float, float] | None`; `flag(counts: Counts, expected: Range, min_observations: int) -> str`; `table_rows(libraries: Sequence[LibraryCounts], efficiency_range: Range, off_target_range: Range, min_observations: int) -> list[dict[str, str]]`; `COLUMNS: tuple[str, ...]`; `MetricsError(ValueError)`; `main(argv) -> int`.
- Produces, CLI: `conversion_summary.py --efficiency-range LOW HIGH --off-target-range LOW HIGH --min-observations N --output TSV --multiqc-output TSV FILE [FILE ...]`.
- Produces, Nextflow: `CONVERSION_SUMMARY( path(methyl_metrics) )` emits `table: path('conversion_efficiency.tsv')` and `multiqc: path('conversion_efficiency_mqc.tsv')`.

The rules:

- The sample name is the file name without `.methyl_metrics.csv`.
- Only rows whose first field is exactly `METHYL QC` are read. Second field is the control (`puc19_methylated_control`, `lambda_unmethylated_control`); third is the metric (`Methylated C's in CpG context`, `Unmethylated C's in CHG context`, and so on); fourth is the count.
- `efficiency` = pUC19 CpG. `off_target_cpg` = lambda CpG. `off_target_all` = lambda CpG + CHG + CHH. The `unknown` context is left out. `total` = methylated + unmethylated.
- A file with no `METHYL QC` row is a `MetricsError` naming the file. A control with no rows counts as zero.
- Two files giving the same sample name is a `MetricsError` naming the sample.
- Rates and interval bounds are percentages with three decimals; undefined values print `NA`.
- `wilson_interval` uses `Z_95 = 1.959963984540054` and returns `None` when `total` is 0.
- `flag`: `low_n` when `total < min_observations`; else `below` when the interval's upper bound is under `expected.low`; else `above` when its lower bound is over `expected.high`; else `consistent`.
- Rows are sorted by sample, then one row named `pooled` that sums counts over all libraries.
- `COLUMNS`, in order: `sample`, then for each of `efficiency`, `off_target_cpg`, `off_target_all`: `<rate>`, `<rate>_ci_low`, `<rate>_ci_high`, `<rate>_methylated`, `<rate>_total`, and `<rate>_flag` for the first two only (spec 4.4).
- The MultiQC copy is the same table under these header lines: `# id: "conversion_efficiency"`, `# section_name: "5-base conversion"`, `# description: "Conversion rates from the pUC19 and lambda spike-ins, in percent, with Wilson 95% intervals."`, `# plot_type: "table"`.

- [ ] **Step 1: Copy the two fixtures** into `tests/fixtures/methyl_metrics/` under the names above.

- [ ] **Step 2: Write the failing tests** in `tests/python/test_conversion_summary.py`

```python
from pathlib import Path

import pytest
import conversion_summary as summary
from conversion_summary import Counts, Range

FIXTURES = Path(__file__).parents[1] / "fixtures" / "methyl_metrics"
EFFICIENCY = Range(94.7, 96.4)
OFF_TARGET = Range(0.4, 0.9)
LAMBDA_ONLY = (
    "METHYL QC,lambda_unmethylated_control,Methylated C's in CpG context,5,0.50\n"
    "METHYL QC,lambda_unmethylated_control,Unmethylated C's in CpG context,995,99.50\n"
)


def test_counts_without_a_quality_threshold():
    counts = summary.parse_methyl_metrics(FIXTURES / "lib_no_threshold.methyl_metrics.csv")
    assert counts.sample == "lib_no_threshold"
    assert counts.efficiency == Counts(1187, 1239)
    assert counts.off_target_cpg == Counts(51, 4154)
    assert counts.off_target_all == Counts(233, 15885)


def test_counts_at_base_quality_30():
    counts = summary.parse_methyl_metrics(FIXTURES / "lib_baseq30.methyl_metrics.csv")
    assert (counts.efficiency, counts.off_target_cpg, counts.off_target_all) == (
        Counts(1138, 1186), Counts(35, 3896), Counts(182, 14887))


def test_wilson_interval_is_in_percent():
    assert summary.wilson_interval(Counts(1187, 1239)) == pytest.approx((94.538, 96.785), abs=0.001)
    assert summary.wilson_interval(Counts(0, 50)) == pytest.approx((0.0, 7.135), abs=0.001)
    assert summary.wilson_interval(Counts(0, 0)) is None


@pytest.mark.parametrize("counts, expected, result", [
    (Counts(1187, 1239), EFFICIENCY, "consistent"),
    (Counts(900, 1000), EFFICIENCY, "below"),
    (Counts(51, 4154), OFF_TARGET, "above"),
    (Counts(35, 3896), OFF_TARGET, "consistent"),
    (Counts(48, 50), EFFICIENCY, "low_n"),
    (Counts(0, 0), EFFICIENCY, "low_n"),
])
def test_flag(counts, expected, result):
    assert summary.flag(counts, expected, min_observations=100) == result


def test_pooled_row_sums_counts_and_comes_last():
    libraries = [summary.parse_methyl_metrics(path) for path in sorted(FIXTURES.glob("*.csv"))]
    rows = summary.table_rows(libraries, EFFICIENCY, OFF_TARGET, 100)
    assert [row["sample"] for row in rows] == ["lib_baseq30", "lib_no_threshold", "pooled"]
    assert (rows[-1]["efficiency_methylated"], rows[-1]["efficiency_total"]) == ("2325", "2425")
    assert rows[1]["efficiency"] == "95.803"


def test_library_with_no_reads_on_a_control_reports_NA(tmp_path):
    path = tmp_path / "empty_puc19.methyl_metrics.csv"
    path.write_text(LAMBDA_ONLY)
    rows = summary.table_rows([summary.parse_methyl_metrics(path)], EFFICIENCY, OFF_TARGET, 100)
    assert (rows[0]["efficiency"], rows[0]["efficiency_ci_low"], rows[0]["efficiency_flag"]) == ("NA", "NA", "low_n")
    assert rows[0]["off_target_cpg"] == "0.500"
    assert rows[-1]["sample"] == "pooled"


def test_file_without_methyl_qc_rows_is_an_error(tmp_path):
    path = tmp_path / "wrong.methyl_metrics.csv"
    path.write_text("METHYL CALLING,,Total Pairs,10,100.00\n")
    with pytest.raises(summary.MetricsError, match="wrong.methyl_metrics.csv"):
        summary.parse_methyl_metrics(path)


def test_two_files_for_one_sample_are_an_error(tmp_path, capsys):
    first, second = tmp_path / "a" / "dup_lib.methyl_metrics.csv", tmp_path / "b" / "dup_lib.methyl_metrics.csv"
    for path in (first, second):
        path.parent.mkdir()
        path.write_text(LAMBDA_ONLY)
    args = ["--efficiency-range", "94.7", "96.4", "--off-target-range", "0.4", "0.9",
            "--min-observations", "100", "--output", str(tmp_path / "t.tsv"),
            "--multiqc-output", str(tmp_path / "m.tsv"), str(first), str(second)]
    assert summary.main(args) == 1
    assert "dup_lib" in capsys.readouterr().err


def test_main_writes_the_table_and_the_multiqc_copy(tmp_path):
    table, multiqc = tmp_path / "conversion_efficiency.tsv", tmp_path / "conversion_efficiency_mqc.tsv"
    args = ["--efficiency-range", "94.7", "96.4", "--off-target-range", "0.4", "0.9",
            "--min-observations", "100", "--output", str(table), "--multiqc-output", str(multiqc),
            *[str(path) for path in sorted(FIXTURES.glob("*.csv"))]]
    assert summary.main(args) == 0
    lines = table.read_text().splitlines()
    assert lines[0].split("\t") == list(summary.COLUMNS)
    assert len(lines) == 4
    assert multiqc.read_text().startswith('# id: "conversion_efficiency"\n')
```

- [ ] **Step 3: Run them.** `pytest tests/python/test_conversion_summary.py -q`. Expected: FAIL, `No module named 'conversion_summary'`.

- [ ] **Step 4: Implement `bin/conversion_summary.py`** to the interface and rules above. Shebang, mode 755.

- [ ] **Step 5: Run them.** Expected: 14 passed (the parametrised test counts six).

- [ ] **Step 6: Write the failing module test** `modules/local/conversion_summary/tests/main.nf.test`: input is the list of both fixture files; `ext.args` comes from `conf/modules.config` (Step 7). Asserts `process.success` and `snapshot(process.out.table, process.out.multiqc).match()`. Run it. Expected: FAIL, no module.

- [ ] **Step 7: Write the module and its config**

`modules/local/conversion_summary/main.nf`: `label 'process_single'`, the same `conda` and container lines as Task 2, script `conversion_summary.py ${task.ext.args} --output conversion_efficiency.tsv --multiqc-output conversion_efficiency_mqc.tsv ${methyl_metrics}`, a stub that touches both outputs, python version to the `versions` topic.

Add to `nextflow.config` params, and to `nextflow_schema.json` in a new group `conversion_options` (all `number` except the last, an `integer` with minimum 1): `expected_efficiency_min = 94.7`, `expected_efficiency_max = 96.4`, `expected_off_target_min = 0.4`, `expected_off_target_max = 0.9`, `conversion_min_observations = 100`.

Add to `conf/modules.config`:

```groovy
withName: 'CONVERSION_SUMMARY' {
    ext.args   = { "--efficiency-range ${params.expected_efficiency_min} ${params.expected_efficiency_max} --off-target-range ${params.expected_off_target_min} ${params.expected_off_target_max} --min-observations ${params.conversion_min_observations}" }
    publishDir = [ path: { "${params.outdir}/conversion" }, mode: params.publish_dir_mode, pattern: 'conversion_efficiency.tsv' ]
}
```

- [ ] **Step 8: Run the module test**, inspect the new snapshot: three data rows, `pooled` last, `lib_no_threshold` efficiency `95.803`. Expected: 1 passed.

- [ ] **Step 9: Commit.** `git commit -m "feat: add the conversion efficiency table"` after `git add` of the files above.

---

### Task 4: The DRAGEN module

**Files:**
- Create: `modules/local/dragen/fivebase/main.nf`, `modules/local/dragen/fivebase/tests/main.nf.test`, `tests/fake_dragen/bin/dragen`, `tests/fixtures/index/methyl_cg/hash_table.cfg` (one comment line), `assets/adapter_5base.fa`
- Modify: `conf/base.config`, `conf/modules.config`, `nextflow.config`, `nextflow_schema.json`, `tests/nextflow.config`

**Interfaces:**
- Consumes: `meta.umi_layout` is `'inline'` or `'header'` (Task 2); fixtures in `tests/fixtures/fastq/` and `tests/fixtures/methyl_metrics/lib_baseq30.methyl_metrics.csv`.
- Produces: `DRAGEN_FIVEBASE( tuple val(meta), path(reads) ; path(index) ; path(adapters) )`. `reads` is `[R1, R2]` per lane, lanes in order. Emits, each as `tuple val(meta), path(...)`:

| Emit | Pattern | In a metering preview |
|---|---|---|
| `log` | `dragen_run_*.log` | present |
| `bam` | `${prefix}.bam`, `${prefix}.bam.bai` | absent |
| `methyl_metrics` | `${prefix}.methyl_metrics.csv` | absent |
| `metrics` | `${prefix}.{*.csv,metrics.json,insert-stats.tab}` | absent |
| `cytosine_reports` | `${prefix}*CX_report.txt.gz` | absent |
| `mbias` | `${prefix}*M-bias.txt` | absent |
| `replay` | `${prefix}-replay.json` | absent |
| `usage` | `Software_run_*_usage.txt` | absent |

- Produces, params: `dragen_index` (directory, required), `dragen_home` (directory, optional), `dragen_api_key_file` (file, optional), `dragen_metering_preview` (boolean, `false`), `dragen_max_forks` (integer, 4), `methylation_baseq_threshold` (integer, 30).

Decisions the tests do not fix:

- The module never reads `params`. It is a preview when its arguments contain `--metering-preview`.
- A preview writes only the log, so every output except `log` is `optional: true`. To keep a real run honest, the script ends, when it is not a preview, by checking that `${prefix}.bam` and `${prefix}.methyl_metrics.csv` exist and are not empty, and fails naming the missing file.
- The script writes `fastq_list.csv` with header `RGID,RGSM,RGLB,Lane,Read1File,Read2File` and one row per lane: `${meta.id}.${lane}`, `${meta.id}`, `${meta.id}`, `${lane}`, then the two files as `$PWD/<name>`; `lane` counts from 1.
- The command is `dragen --ref-dir ${index} --output-directory . --output-file-prefix ${prefix} --intermediate-results-dir "$scratch" --num-threads ${task.cpus} --fastq-list fastq_list.csv --fastq-list-sample-id ${meta.id} ${trim_args} ${args}`.
- `scratch` is `mktemp -d "${TMPDIR:-/tmp}/dragen-XXXXXXXX"`, removed by an `EXIT` trap.
- For `inline`, `trim_args` is `--read-trimmers fixed-len,adapter --trim-r1-5prime 8 --trim-r2-5prime 8 --trim-adapter-read1 ${adapters} --trim-adapter-read2 ${adapters}`; the 8 is a named value (7 UMI bases and 1 linker). For `header` it is empty. Any other layout calls `error("${meta.id}: unknown umi_layout '${meta.umi_layout}'")` before the script, and so does an odd number of read files.
- Before DRAGEN: if `ulimit -n` is a number below `task.ext.open_files ?: 72000`, raise it with `ulimit -n`, and let a failure stop the task. `unlimited` is high enough.
- Version: `eval("dragen --version 2>&1 | sed -n 's/^dragen Version \\([0-9.]*\\).*/\\1/p'")` to the `versions` topic.
- The stub touches `dragen_run_stub.log`, and unless it is a preview, one file for each other emit. The `.gz` files are written as valid gzip (`echo "" | gzip > file`), because nf-test cannot hash an empty one.

- [ ] **Step 1: Write `assets/adapter_5base.fa`**: `>illumina_5base_adapter` then `CTGTCTCTTATACACATCT`.

- [ ] **Step 2: Write `tests/fake_dragen/bin/dragen`** (bash, mode 755)

With `--version` it prints `dragen Version 4.6.2 (software mode)`. Otherwise it reads `--output-directory` and `--output-file-prefix`, then writes `dragen_run_fake.log` in the output directory holding its full argument list on one line, then the contents of the `--fastq-list` file. Then:

- arguments include `--metering-preview`: exit 0 with nothing else written;
- prefix is `CRASH`: exit 134;
- prefix is `EMPTY`: exit 0 with nothing else written;
- otherwise create `<prefix>.bam`, `.bam.bai`, `.CX_report.txt.gz`, `.control.CX_report.txt.gz`, `.M-bias.txt`, `.mapping_metrics.csv`, `.trimmer_metrics.csv`, `.time_metrics.csv`, `.metrics.json`, `-replay.json`, `Software_run_fake_usage.txt`, and `<prefix>.methyl_metrics.csv` as a copy of `tests/fixtures/methyl_metrics/lib_baseq30.methyl_metrics.csv`, found relative to the script's own location.

- [ ] **Step 3: Write the failing tests** in `modules/local/dragen/fivebase/tests/main.nf.test`

Every test sets `params { dragen_home = "$projectDir/tests/fake_dragen" }` and passes `file("$projectDir/tests/fixtures/index")` and `file("$projectDir/assets/adapter_5base.fa")`. `log` below is `path(process.out.log[0][1]).text`.

| Test | Input | Asserts |
|---|---|---|
| inline library is trimmed | `[id:'lib1', umi_layout:'inline']`, the inline pair | success; `log` contains `--read-trimmers fixed-len,adapter`, `--trim-r1-5prime 8`, `--trim-r2-5prime 8`, `--trim-adapter-read1 adapter_5base.fa`, `--methylation-conversion illumina`, `--methylation-baseq-threshold 30`, `--fastq-list-sample-id lib1`; `log` contains none of `clip-pe-overhang`, `api-key`, `lic-server`, `validate-pangenome`, `--metering-preview`; `process.out.methyl_metrics.size() == 1` |
| header library is not trimmed | `umi_layout:'header'`, the header pair | success; `log` contains neither `--read-trimmers` nor `--trim-` |
| two lanes make two rows | inline pair then header pair as four files | success; `log` contains `lib1.1,lib1,lib1,1,` and `lib1.2,lib1,lib1,2,` |
| a crash is not retried | `id:'CRASH'` | `process.failed`; `process.trace.tasks().size() == 1` |
| a real run that leaves no results fails | `id:'EMPTY'` | `process.failed`; `process.errorReport` contains the check's own message naming `EMPTY.bam` (a string the script text does not contain, since Nextflow echoes the script in the report) |
| metering preview keeps only the log | `params.dragen_metering_preview = true` | success; `log` contains `--metering-preview`; `process.out.methyl_metrics.size() == 0`; `process.out.bam.size() == 0` |
| the string "false" is not a preview | `params.dragen_metering_preview = 'false'` | success; `log` does not contain `--metering-preview`; `process.out.methyl_metrics.size() == 1` |
| any other string is a preview | `params.dragen_metering_preview = 'TRUE'` | success; `log` contains `--metering-preview`; `process.out.methyl_metrics.size() == 0` |
| unknown layout stops before DRAGEN | `umi_layout:'other'` | `process.failed`; `process.errorReport.contains("unknown umi_layout 'other'")` |

Add to `tests/nextflow.config`: `process { withName: 'DRAGEN_FIVEBASE' { ext.open_files = 256 } }`, because neither macOS nor CI runners can raise the limit to 72,000.

Run: `nf-test test modules/local/dragen/fivebase/tests/main.nf.test`. Expected: FAIL, no module.

- [ ] **Step 4: Add the params** above to `nextflow.config` and to `nextflow_schema.json` in a new group `dragen_options`. Schema types: `dragen_index` and `dragen_home` are `string` with `format: directory-path`, `exists: true`; `dragen_api_key_file` is `string`, `format: file-path`, `exists: true`; `dragen_max_forks` integer minimum 1; `methylation_baseq_threshold` integer minimum 0. `dragen_index` joins the group's `required`.

- [ ] **Step 5: Add the `dragen` label to `conf/base.config`**

```groovy
withLabel: dragen {
    cpus          = 32
    memory        = 256.GB
    time          = 2.h
    errorStrategy = 'finish'   // a DRAGEN abort exits 134, which the default would retry and meter again
    maxRetries    = 0
    maxForks      = params.dragen_max_forks as Integer
    beforeScript  = {
        [
            params.dragen_home ? "export PATH=\"${params.dragen_home}/bin:\$PATH\"" : null,
            params.dragen_api_key_file ? "export DRAGEN_API_KEY_FILE=\"${params.dragen_api_key_file}\"" : null,
        ].findAll().join('\n')
    }
}
```

`beforeScript` is a closure so that paths set by a profile are seen. `maxForks` cannot be a closure, so it takes the default or a command-line value.

- [ ] **Step 6: Add the recipe to `conf/modules.config`**

```groovy
withName: 'DRAGEN_FIVEBASE' {
    ext.args   = { [
        '--enable-map-align true',
        '--enable-map-align-output true',
        '--enable-sort true',
        '--enable-duplicate-marking true',
        '--methylation-conversion illumina',
        '--methylation-generate-cytosine-report true',
        '--mbias-report-include-overlaps true',
        "--methylation-baseq-threshold ${params.methylation_baseq_threshold}",
        params.dragen_metering_preview.toString().toLowerCase() != 'false' ? '--metering-preview' : '',
    ].join(' ').trim() }
    publishDir = [ path: { "${params.outdir}/dragen/${meta.id}" }, mode: params.publish_dir_mode ]
}
```

- [ ] **Step 7: Write `modules/local/dragen/fivebase/main.nf`** to the interface and decisions above, with `tag "${meta.id}"`, `label 'dragen'`, and no `conda` or `container`.

- [ ] **Step 8: Run the tests.** Expected: 9 passed.

- [ ] **Step 9: Commit.** `git commit -m "feat: add the DRAGEN 5-base module with no-retry and dry-run guards"` after `git add` of the files above.

---

### Task 5: Wire the workflow

**Files:**
- Modify: `workflows/dragenfivebase.nf`, `main.nf`, `subworkflows/local/utils_nfcore_dragenfivebase_pipeline/main.nf`, `assets/schema_input.json`, `assets/samplesheet.csv`, `assets/multiqc_config.yml`, `conf/test.config`, `tests/default.nf.test`, `tests/.nftignore`

**Interfaces:**
- Consumes: the three modules and their emits (Tasks 2 to 4).
- Produces: `PIPELINE_INITIALISATION.out.samplesheet` as `[ [id: sample], [R1, R2, R1, R2, ...] ]`, one item per sample, lanes in samplesheet order. The published tree of spec 4.9.

- [ ] **Step 1: Write the failing pipeline tests** in `tests/default.nf.test`, all with `options "-stub"`

nf-test launches Nextflow from `.nf-test/tests/<hash>/`, so samplesheet paths must be absolute. Give the file a helper `writeSamplesheet(String directory, List<List<String>> rows) -> String` that writes `sample,fastq_1,fastq_2,genome` rows (last column empty, as in the real sheet) to `<directory>/samplesheet.csv` and returns the path; tests call it with `"$launchDir/input"` and paths under `"$projectDir/tests/fixtures/fastq"`.

| Test | Samplesheet and params | Asserts |
|---|---|---|
| two libraries | `lib_a`: inline pair; `lib_b`: two rows, header pair then random pair (every path distinct, or the duplicate check below would stop the run) | `workflow.success`; 2 `DRAGEN_FIVEBASE` tasks in `workflow.trace.succeeded()`; snapshot of the stable paths, as the template test does, which must include `dragen/lib_a/lib_a.methyl_metrics.csv`, `dragen/lib_b/dragen_run_stub.log`, `conversion/conversion_efficiency.tsv`, `multiqc/multiqc_report.html` and must not include `conversion/conversion_efficiency_mqc.tsv` |
| hash table without methyl_cg | `dragen_index = "$projectDir/tests/fixtures/fastq"` | `workflow.failed`; `workflow.trace.tasks().size() == 0`; stdout, stderr and `errorReport` together mention `methyl_cg` |
| the same FASTQ listed twice | `lib_a` and `lib_c` both listing the inline pair | `workflow.failed`; `workflow.trace.tasks().size() == 0`; the same combined output names `inline_R1.fastq.gz` |
| a row without fastq_2 | one row, R1 only | `workflow.failed`; `workflow.trace.tasks().size() == 0` |
| metering preview | the two-library sheet, `dragen_metering_preview = true` | `workflow.success`; `dragen/lib_a/dragen_run_stub.log` exists; neither `conversion/` nor `multiqc/` exists under the outdir |

Run: `nf-test test tests/default.nf.test`. Expected: FAIL.

- [ ] **Step 2: Set up `conf/test.config`.** Keep the template's `resourceLimits`. Replace its `input` line with `dragen_home = "${projectDir}/tests/fake_dragen"` and `dragen_index = "${projectDir}/tests/fixtures/index"`. It sets no `input`: DRAGEN cannot run without a licence, so there is no runnable test dataset (spec 4.8).

- [ ] **Step 3: Tighten `assets/schema_input.json`.** `fastq_2` joins `required`. `sample` takes the pattern `^[A-Za-z0-9._-]+$`, because it becomes a file prefix. No `genome` property: nf-schema warns about the unknown column and carries on. Rewrite `assets/samplesheet.csv` as a two-row example in the same shape.

- [ ] **Step 4: Rework the input checks** in the local subworkflow

- Drop the single-end branch; every item is `[meta, [R1, R2, ...]]`.
- `assertUniqueFastqs(List rows)`: called on the list `samplesheetToList` returns, before the channel is made. It calls `error()` naming every FASTQ path that appears more than once anywhere in the sheet.
- `assertFivebaseIndex(String index)`: `error()` unless `<index>/methyl_cg` is a directory. The message says the 5-base recipe needs a hash table built with `--ht-methylated-cg` and names the path.
- `PIPELINE_INITIALISATION` gains the input `dragen_index` and calls both checks; `main.nf` passes `params.dragen_index`.

- [ ] **Step 5: Wire `workflows/dragenfivebase.nf`**

The workflow takes three more inputs from `main.nf`: `dragen_index`, the adapter file `"${projectDir}/assets/adapter_5base.fa"`, and `metering_preview`, which `main.nf` computes as `params.dragen_metering_preview.toString().toLowerCase() != 'false'`.

1. `FASTQ_UMI_LAYOUT(ch_samplesheet)`, then join its `layout` back onto the reads and add `umi_layout` to `meta`. For a `header` library, `log.warn` once per library that the read-name UMI path runs without UMI collapsing and has not been run on real data.
2. `DRAGEN_FIVEBASE(reads, file(dragen_index), adapters)`.
3. Unless `metering_preview`: `CONVERSION_SUMMARY` on all `methyl_metrics` files collected into one list; then mix `DRAGEN_FIVEBASE.out.metrics` files and `CONVERSION_SUMMARY.out.multiqc` into `ch_multiqc_files`, and run the template's version collation and `MULTIQC` block.
4. With `metering_preview`, nothing runs after `DRAGEN_FIVEBASE` and `multiqc_report` is an empty channel.

- [ ] **Step 6: Run the pipeline tests**, inspect the new snapshot against the first row of the table in Step 1. Expected: 5 passed.

- [ ] **Step 7: Run everything.** `pytest tests/python -q && nf-test test`. Expected: all pass.

- [ ] **Step 8: Check the bare command-line flag,** which nf-test cannot, because it passes typed values. Write a two-library sheet with absolute paths to `/tmp`, then run `nextflow run . -profile test -stub --input <sheet> --outdir <dir> --dragen_metering_preview`.

Expected: the run succeeds as a preview (`<dir>/dragen/lib_a/dragen_run_stub.log` exists, no `<dir>/conversion`). If schema validation rejects the flag because it arrives as a string, do not loosen the schema: note for Task 6 that `docs/usage.md` must give the `-params-file` form only.

- [ ] **Step 9: Commit.** `git commit -m "feat: wire the 5-base workflow from samplesheet to conversion table"` after `git add -A`.

---

### Task 6: cayuga profile, launcher, docs, CI and lint

**Files:**
- Create: `conf/cayuga.config`, `scripts/cayuga_launch.sh`, `.github/workflows/ci.yml`
- Modify: `nextflow.config` (profile entry), `.nf-core.yml`, `README.md`, `docs/usage.md`, `docs/output.md`, `CHANGELOG.md`, `CITATIONS.md`

**Interfaces:**
- Produces: `-profile cayuga`; `scripts/cayuga_launch.sh LAUNCH_DIR SAMPLESHEET OUTDIR [nextflow args...]`.

- [ ] **Step 1: Write `conf/cayuga.config`** and add `cayuga { includeConfig 'conf/cayuga.config' }` to the profiles in `nextflow.config`

```groovy
params {
    dragen_home         = '/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64'
    dragen_api_key_file = '/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64/illumina-api-key-dragen.txt'
    dragen_index        = '/athena/elementolab/scratch/asd2007/sp/reference/dragen/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1'
}
singularity {
    enabled    = true
    autoMounts = true
    cacheDir   = '/athena/elementolab/scratch/asd2007/.singularity/singularity_images_nextflow'
}
executor {
    queueSize       = 300
    submitRateLimit = '30/1min'
}
process {
    executor = 'slurm'
    queue    = 'scu-cpu'
}
```

Run: `nextflow config -profile cayuga . | grep -c "scu-cpu"`. Expected: 1 or more.

- [ ] **Step 2: Write `scripts/cayuga_launch.sh`** (bash, mode 755). It must be run from a login shell so that `module load java/jdk22` has happened. It exports `NXF_VER=26.04.1`, puts `$HOME/.local/bin` first on `PATH`, makes and enters `LAUNCH_DIR`, and starts `nextflow -bg run <repo root> -profile cayuga --input SAMPLESHEET --outdir OUTDIR -resume "$@"` with output to `nextflow.out`. The repo root is found from the script's own location. It fails with a usage line when given fewer than three arguments.

- [ ] **Step 3: Write `.github/workflows/ci.yml`**, on pushes and pull requests to `dev` and `main`, three jobs on `ubuntu-latest`:

- `pytest`: `actions/checkout@v7`, `actions/setup-python@v7` with Python 3.12, `pip install pytest`, `pytest tests/python -q`.
- `lint`: checkout, setup-python, `nf-core/setup-nextflow@v3` with version `26.04.1`, `pip install nf-core==4.2.2`, `nf-core pipelines lint`.
- `nf-test`: checkout, setup-python, `pip install multiqc`, `nf-core/setup-nextflow@v3`, `nf-core/setup-nf-test@v2` with version `0.9.5`, `nf-test test`.

- [ ] **Step 4: Write the docs**

- `docs/usage.md`: the samplesheet (rows sharing a `sample` are lanes); the reference, with its download URL `https://webdata.illumina.com/downloads/software/dragen/resource-files/4.5/hash-tables/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1.tar.gz` and SHA-256 `4f5d1dbc8c4c934d15ef3d415d545c832d7fd9f3a1fbb7d83e4b14f90becbd93`; how the key is passed and that it must never go on a command line; the dry run first, then the real run, both through `scripts/cayuga_launch.sh`; what a metered run costs in usage; that a failed DRAGEN task is not retried and how to rerun with `-resume`; the `inline` and `header` layouts and that `header` is untested on real data.
- `docs/output.md`: the tree of spec 4.9, every column of `conversion_efficiency.tsv`, and the meaning of each flag.
- `README.md`: what the pipeline does, the two commands, a link to both docs. `CHANGELOG.md`: a 0.1.0dev entry. `CITATIONS.md`: DRAGEN and MultiQC.

- [ ] **Step 5: Lint to zero failures.** `nf-core pipelines lint` and `prek run --all-files`

Resolve every `TODO nf-core` comment in files this plan touches. Fix real failures. Record in `.nf-core.yml` only the exceptions of spec 4.8: no container or conda on `DRAGEN_FIVEBASE`, no nf-core CI or AWS test workflows, no runnable input in the `test` profile, and the hand-written `ci.yml`. Any other exception needs a reason written beside it.

Expected: `nf-core pipelines lint` reports 0 failed; `prek` passes.

- [ ] **Step 6: Run everything again.** `pytest tests/python -q && nf-test test`. Expected: all pass.

- [ ] **Step 7: Commit and push.** `git add -A && git commit -m "feat: add the cayuga profile, launcher, docs and CI" && git push -u origin dev`. Expected: the three CI jobs pass on GitHub.

---

### Task 7: Acceptance on cayuga

**Files:**
- Modify: `CHANGELOG.md` (the acceptance date and the usage figure)

**Interfaces:**
- Consumes: `scripts/cayuga_launch.sh`, `-profile cayuga`, the baseline table at the top of this plan.

Paths on cayuga: code in `/athena/elementolab/scratch/asd2007/sp/dragenfivebase`; `BASE=/athena/elementolab/scratch/asd2007/sp/datasets/testpools/ecms7991/processed`; the 35-library sheet is `$BASE/samplesheet.csv`; launch directories `$BASE/dragenfivebase/{preview,run}`; results in `$BASE/results-dragenfivebase-preview` and `$BASE/results-dragenfivebase`. Each run is started through `ssh cayuga 'bash -l -s'` and waited on with one background poll for `.nextflow.pid` to disappear.

- [ ] **Step 1: Copy the code.** `rsync -a --delete --exclude .git --exclude .nf-test --exclude work --exclude results ./ cayuga:/athena/elementolab/scratch/asd2007/sp/dragenfivebase/` over the multiplexed connection.

- [ ] **Step 2: Dry run over all 35 libraries (free, gate 3).** Write `$BASE/dragenfivebase/preview.json` holding `{"dragen_metering_preview": true}` and launch with `-params-file` pointing at it, into the preview directories. A params file keeps the value a boolean.

Expected: `nextflow.out` ends in success; 35 files match `results-dragenfivebase-preview/dragen/*/dragen_run_*.log`; `find` under the preview launch and results directories finds no `Software_run_*_usage.txt`, no `conversion` directory and no BAM. If any DRAGEN task fails here, stop and use superpowers:systematic-debugging; do not go on to a metered step.

- [ ] **Step 3: METERED, one library (gate 4).** Make `$BASE/dragenfivebase/one_library.csv` from the sheet's header and its `PM2083_cfP1-cfP2_cfDNA_5-base` row, and launch it into the `run` directories.

Expected: success, and the library's row of `conversion_efficiency.tsv` carries exactly the six counts of the baseline table. A difference is a finding to investigate, not to explain away.

- [ ] **Step 4: METERED, the other 34 (gate 5).** Launch the full sheet into the same `run` directories; `-resume` reuses the finished library.

Expected: success; `conversion_efficiency.tsv` has 37 lines (header, 35 libraries, `pooled`); the MultiQC report has the 5-base conversion table and a DRAGEN mapping section with 35 samples.

- [ ] **Step 5: The key is nowhere it should not be (gate 6).** On cayuga, with `KEY_FILE` set to the key's path: `grep -rlF -f "$KEY_FILE" "$BASE/dragenfivebase" "$BASE/results-dragenfivebase" "$BASE/results-dragenfivebase-preview"`. The pattern comes from the file, so the key never reaches a command line or this session.

Expected: no output, exit status 1.

- [ ] **Step 6: One attempt per DRAGEN task (gate 7).** In `results-dragenfivebase/pipeline_info/execution_trace_*.txt`, across the two metered launches, count rows whose name contains `DRAGEN_FIVEBASE`.

Expected: 35 with status `COMPLETED` in total (the second launch shows the first library as `CACHED`), none `FAILED`. Also sum the `Software_run_*_usage.txt` files and record the total.

- [ ] **Step 7: Bring the results back and report.** Copy `conversion_efficiency.tsv` and `multiqc_report.html` to `results/phase1/` in the local repo (ignored by git). Add the acceptance date and total usage to `CHANGELOG.md`, commit `docs: record the phase 1 acceptance run`, push `dev`. Report the pooled row and any flagged library to Ashley, then use superpowers:finishing-a-development-branch.
