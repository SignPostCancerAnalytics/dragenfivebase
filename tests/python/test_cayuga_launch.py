"""Exercise scripts/cayuga_launch.sh with a stand-in nextflow, so nothing is launched."""

import os
import subprocess
from pathlib import Path

import pytest

LAUNCHER = Path(__file__).resolve().parents[2] / "scripts" / "cayuga_launch.sh"
SESSION = "11111111-2222-3333-4444-555555555555"
HISTORY_TIME = "2026-11-19 12:00:00"

# Plays `nextflow -bg`: records its arguments, writes the pid file and a history line
STANDIN_NEXTFLOW = """#!/usr/bin/env bash
printf '%s\\n' "$*" >> "$STANDIN_CALLS"
session="session-$RANDOM$RANDOM"
previous=""
for arg in "$@"; do
    if [ "$previous" = "-resume" ]; then session=$arg; fi
    previous=$arg
done
mkdir -p .nextflow
printf '%s\\t-\\tstandin_run\\t-\\trevision\\t%s\\tnextflow %s\\n' "$STANDIN_TIME" "$session" "$*" >> .nextflow/history
echo "$STANDIN_PID" > .nextflow.pid
echo "stand-in output of: $*"
"""


def write_executable(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    path.chmod(0o755)
    return path


@pytest.fixture
def live_process():
    sleeper = subprocess.Popen(["sleep", "300"])
    yield sleeper.pid
    sleeper.kill()
    sleeper.wait()


@pytest.fixture
def dead_pid() -> int:
    finished = subprocess.Popen(["true"])
    finished.wait()
    return finished.pid


@pytest.fixture
def env(tmp_path, live_process):
    home = tmp_path / "home"
    write_executable(home / ".local" / "bin" / "nextflow", STANDIN_NEXTFLOW)
    # The launcher waits before it checks that Nextflow is still running; skip the wait
    write_executable(home / ".local" / "bin" / "sleep", "#!/bin/sh\nexit 0\n")
    write_executable(tmp_path / "bin" / "java", "#!/bin/sh\nexit 0\n")
    return {
        **os.environ,
        "HOME": str(home),
        "PATH": f"{tmp_path / 'bin'}:{os.environ['PATH']}",
        "STANDIN_CALLS": str(tmp_path / "calls.txt"),
        "STANDIN_PID": str(live_process),
        "STANDIN_TIME": HISTORY_TIME,
    }


@pytest.fixture
def sheet(tmp_path) -> Path:
    path = tmp_path / "sheet.csv"
    path.write_text("sample,fastq_1,fastq_2\n")
    return path


def launch(tmp_path, env, *args, launcher: Path = LAUNCHER) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["bash", str(launcher), *map(str, args)], cwd=tmp_path, env=env, capture_output=True, text=True
    )


def calls(tmp_path) -> list[str]:
    path = tmp_path / "calls.txt"
    return path.read_text().splitlines() if path.exists() else []


def history_line(session: str, command: str) -> str:
    return f"{HISTORY_TIME}\t1m\tsome_run\tOK\trevision\t{session}\t{command}\n"


def test_a_flag_in_place_of_outdir_is_refused(tmp_path, env, sheet):
    result = launch(tmp_path, env, tmp_path / "L", sheet, "--dragen_metering_preview")
    assert result.returncode == 1
    assert "'--dragen_metering_preview' looks like an option" in result.stderr
    assert "Usage:" in result.stderr
    assert calls(tmp_path) == []


def test_a_samplesheet_that_is_not_a_file_is_refused(tmp_path, env):
    result = launch(tmp_path, env, tmp_path / "L", tmp_path / "missing.csv", tmp_path / "out")
    assert result.returncode == 1
    assert "missing.csv' is not a file" in result.stderr
    assert calls(tmp_path) == []


def test_a_resume_option_of_its_own_is_refused(tmp_path, env, sheet):
    result = launch(tmp_path, env, tmp_path / "L", sheet, tmp_path / "out", "-resume")
    assert result.returncode == 1
    assert "chooses the session to resume itself" in result.stderr
    assert calls(tmp_path) == []


def test_a_first_launch_starts_a_new_session(tmp_path, env, sheet):
    result = launch(tmp_path, env, tmp_path / "L", sheet, tmp_path / "out", "--dragen_metering_preview")
    assert result.returncode == 0, result.stderr
    assert calls(tmp_path) == [
        f"-bg run {LAUNCHER.parents[1]} -profile cayuga --input {sheet} --outdir {tmp_path / 'out'} "
        "--dragen_metering_preview"
    ]
    assert "Started dragenfivebase" in result.stdout


def test_a_relaunch_resumes_the_launchers_own_session(tmp_path, env, sheet):
    launch_dir, outdir = tmp_path / "L", tmp_path / "out"
    own = f"nextflow -bg run {LAUNCHER.parents[1]} -profile cayuga --input {sheet} --outdir {outdir}"
    (launch_dir / ".nextflow").mkdir(parents=True)
    (launch_dir / ".nextflow" / "history").write_text(
        history_line(SESSION, f"{own} --dragen_metering_preview false")
        + history_line("aaaaaaaa-0000-0000-0000-000000000000", f"nextflow run {LAUNCHER.parents[1]} --help")
        + history_line("bbbbbbbb-0000-0000-0000-000000000000", f"{own}-other --dragen_metering_preview false")
        + history_line("cccccccc-0000-0000-0000-000000000000", f"nextflow run x --input {sheet} --outdir {outdir}")
    )
    result = launch(tmp_path, env, launch_dir, sheet, outdir, "--dragen_metering_preview", "false")
    assert result.returncode == 0, result.stderr
    assert calls(tmp_path)[-1].endswith(f"--outdir {outdir} -resume {SESSION} --dragen_metering_preview false")


def test_a_history_without_a_launcher_session_is_refused(tmp_path, env, sheet):
    launch_dir = tmp_path / "L"
    (launch_dir / ".nextflow").mkdir(parents=True)
    (launch_dir / ".nextflow" / "history").write_text(
        history_line(SESSION, f"nextflow run {LAUNCHER.parents[1]} -profile cayuga --input {sheet}")
    )
    result = launch(tmp_path, env, launch_dir, sheet, tmp_path / "out")
    assert result.returncode == 1
    assert "no session started by this launcher" in result.stderr
    assert calls(tmp_path) == []


def test_a_live_run_is_left_alone(tmp_path, env, sheet, live_process):
    launch_dir = tmp_path / "L"
    launch_dir.mkdir()
    (launch_dir / ".nextflow.pid").write_text(f"{live_process}\n")
    (launch_dir / "nextflow.out").write_text("output of the live run\n")
    result = launch(tmp_path, env, launch_dir, sheet, tmp_path / "out")
    assert result.returncode == 1
    assert f"(pid {live_process}) is still running" in result.stderr
    assert (launch_dir / ".nextflow.pid").read_text() == f"{live_process}\n"
    assert (launch_dir / "nextflow.out").read_text() == "output of the live run\n"
    assert calls(tmp_path) == []


def test_the_output_of_earlier_launches_is_kept(tmp_path, env, sheet, dead_pid):
    launch_dir, outdir = tmp_path / "L", tmp_path / "out"
    for extra in ("--first", "--second", "--third"):
        assert launch(tmp_path, env, launch_dir, sheet, outdir, extra).returncode == 0
        # the run has ended before the next launch
        (launch_dir / ".nextflow.pid").write_text(f"{dead_pid}\n")
    assert "--first" in (launch_dir / "nextflow.out.1").read_text()
    assert "--second" in (launch_dir / "nextflow.out.2").read_text()
    assert "--third" in (launch_dir / "nextflow.out").read_text()


def test_a_run_that_has_already_exited_is_reported(tmp_path, env, sheet, dead_pid):
    result = launch(tmp_path, {**env, "STANDIN_PID": str(dead_pid)}, tmp_path / "L", sheet, tmp_path / "out")
    assert result.returncode == 1
    assert f"Read {tmp_path / 'L' / 'nextflow.out'}" in result.stderr
    assert "Started" not in result.stdout


def resumed_session(tmp_path) -> str:
    """The session ID the launcher passed with -resume on its last call, or ''."""
    words = calls(tmp_path)[-1].split()
    return words[words.index("-resume") + 1] if "-resume" in words else ""


def first_session(launch_dir: Path) -> str:
    return (launch_dir / ".nextflow" / "history").read_text().splitlines()[0].split("\t")[5]


def relaunch_after_end(tmp_path, env, dead_pid, first_args, again_args, cwd=None):
    """Launch, let the run end, launch again; return the first session and the resumed one."""
    assert launch(tmp_path, env, *first_args).returncode == 0
    launch_dir = Path(first_args[0]) if Path(first_args[0]).is_absolute() else tmp_path / first_args[0]
    (launch_dir / ".nextflow.pid").write_text(f"{dead_pid}\n")
    result = launch(cwd or tmp_path, env, *again_args)
    assert result.returncode == 0, result.stderr
    return first_session(launch_dir), resumed_session(tmp_path)


def test_a_trailing_slash_on_outdir_is_the_same_run(tmp_path, env, sheet, dead_pid):
    first, resumed = relaunch_after_end(
        tmp_path, env, dead_pid, ("L", sheet, "out"), ("L/", sheet, "out/")
    )
    assert resumed == first


def test_a_dot_slash_samplesheet_is_the_same_run(tmp_path, env, sheet, dead_pid):
    first, resumed = relaunch_after_end(
        tmp_path, env, dead_pid, ("L", "sheet.csv", "out"), ("./L", "./sheet.csv", "./out")
    )
    assert resumed == first


def test_relative_paths_from_another_directory_are_the_same_run(tmp_path, env, sheet, dead_pid):
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    first, resumed = relaunch_after_end(
        tmp_path, env, dead_pid, ("L", "sheet.csv", "out"), ("../L", "../sheet.csv", "../out"), cwd=elsewhere
    )
    assert resumed == first


def test_a_checkout_reached_through_a_symlink_is_the_same_run(tmp_path, env, sheet, dead_pid):
    alias = tmp_path / "alias"
    alias.symlink_to(LAUNCHER.parents[1], target_is_directory=True)
    assert launch(tmp_path, env, "L", sheet, "out").returncode == 0
    (tmp_path / "L" / ".nextflow.pid").write_text(f"{dead_pid}\n")
    result = launch(tmp_path, env, "L", sheet, "out", launcher=alias / "scripts" / "cayuga_launch.sh")
    assert result.returncode == 0, result.stderr
    assert calls(tmp_path)[-1].startswith(f"-bg run {LAUNCHER.parents[1]} -profile cayuga")
    assert resumed_session(tmp_path) == first_session(tmp_path / "L")


def test_a_samplesheet_reached_through_a_symlink_is_the_same_run(tmp_path, env, sheet, dead_pid):
    linked = tmp_path / "linked.csv"
    linked.symlink_to(sheet)
    first, resumed = relaunch_after_end(tmp_path, env, dead_pid, ("L", sheet, "out"), ("L", linked, "out"))
    assert resumed == first


def test_the_refusal_lists_the_launcher_sessions_and_the_cost_of_a_new_directory(tmp_path, env, sheet, dead_pid):
    assert launch(tmp_path, env, "L", sheet, "out").returncode == 0
    (tmp_path / "L" / ".nextflow.pid").write_text(f"{dead_pid}\n")
    other = tmp_path / "other.csv"
    other.write_text("sample,fastq_1,fastq_2\n")
    result = launch(tmp_path, env, "L", other, "out")
    assert result.returncode == 1
    assert f"samplesheet {sheet}, outdir {tmp_path / 'out'}" in result.stderr
    assert "a new LAUNCH_DIR has no cache: every library is metered again" in result.stderr
    assert len(calls(tmp_path)) == 1
