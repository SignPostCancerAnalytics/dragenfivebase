"""Drive bin/dragen_run.sh against the fake DRAGEN, so no real DRAGEN is ever run."""

import os
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
RUNNER = REPO / "bin" / "dragen_run.sh"
FAKE_DRAGEN_BIN = REPO / "tests" / "fake_dragen" / "bin"


def run_runner(args: list[str], work: Path) -> subprocess.CompletedProcess[str]:
    env = {**os.environ, "PATH": f"{FAKE_DRAGEN_BIN}{os.pathsep}{os.environ['PATH']}", "TMPDIR": str(work)}
    return subprocess.run(["bash", str(RUNNER), *args], cwd=work, env=env, capture_output=True, text=True)


def dragen_args(work: Path) -> list[str]:
    fastq_list = work / "fastq_list.csv"
    fastq_list.write_text("RGID,RGSM,RGLB,Lane,Read1File,Read2File\n")
    return ["--metering-preview", "--ref-dir", "x", "--output-directory", str(work),
            "--output-file-prefix", "p", "--fastq-list", str(fastq_list)]


@pytest.mark.parametrize("numbers, got", [
    (["256", "3", ""], "'256' '3' ''"),
    (["256", "3"], "'256' '3' '--metering-preview'"),
], ids=["empty third", "shifted"])
def test_a_missing_number_is_refused_before_dragen(tmp_path: Path, numbers: list[str], got: str) -> None:
    result = run_runner([*numbers, *dragen_args(tmp_path)], tmp_path)
    assert result.returncode == 2
    assert "needs three whole numbers" in result.stderr
    assert result.stderr == (
        "ERROR: dragen_run.sh needs three whole numbers (open files, licence attempts, licence retry wait)"
        f" before the DRAGEN arguments, but got {got}. DRAGEN was not run.\n"
    )
    assert not (tmp_path / ".fake_dragen_invocations").exists()


def test_one_argument_is_refused_before_dragen(tmp_path: Path) -> None:
    result = run_runner(["256"], tmp_path)
    assert result.returncode == 2
    assert not (tmp_path / ".fake_dragen_invocations").exists()


def test_a_good_call_keeps_the_preview_flag_first(tmp_path: Path) -> None:
    result = run_runner(["256", "1", "0", *dragen_args(tmp_path)], tmp_path)
    assert result.returncode == 0
    assert len((tmp_path / ".fake_dragen_invocations").read_text().splitlines()) == 1
    assert (tmp_path / "dragen_run_fake.log").read_text().split()[0] == "--metering-preview"
