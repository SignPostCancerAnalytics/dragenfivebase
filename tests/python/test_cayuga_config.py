"""Keep the DRAGEN label of conf/cayuga.config in step with conf/base.config.

A beforeScript set in a profile replaces the one of conf/base.config, which puts DRAGEN
on PATH and sets the key file's path. The cayuga profile therefore repeats those lines
before its own TMPDIR line, and these tests fail when the two lists drift apart.
"""

import re
from pathlib import Path

CONF = Path(__file__).resolve().parents[2] / "conf"
DRAGEN_LABEL = "withLabel: dragen {"
BRACE_DEPTH = {"{": 1, "}": -1}


def read(name: str) -> str:
    return (CONF / name).read_text()


def dragen_block(config: str) -> str:
    """The text between the braces of a config's `withLabel: dragen` block."""
    start = config.index(DRAGEN_LABEL) + len(DRAGEN_LABEL)
    depth = 1
    for offset, char in enumerate(config[start:]):
        depth += BRACE_DEPTH.get(char, 0)
        if depth == 0:
            return config[start : start + offset]
    raise ValueError("unbalanced braces after the dragen label")


def before_script_entries(block: str) -> list[str]:
    """The entries of the list that a block's beforeScript closure joins into shell lines."""
    entries = re.search(r"beforeScript\s*=\s*\{\s*\[(.*?)\]\.findAll\(\)", block, re.DOTALL)
    assert entries, "the dragen block has no beforeScript list"
    return [line.strip() for line in entries.group(1).splitlines() if line.strip()]


def test_cayuga_repeats_the_base_lines_and_adds_tmpdir():
    base = before_script_entries(dragen_block(read("base.config")))
    cayuga = before_script_entries(dragen_block(read("cayuga.config")))
    assert base
    assert cayuga == base + ["'export TMPDIR=/scratch',"]


def test_cayuga_still_sets_path_and_the_key_file_path():
    cayuga = before_script_entries(dragen_block(read("cayuga.config")))
    assert sum("export PATH=" in entry and "params.dragen_home" in entry for entry in cayuga) == 1
    assert sum("export DRAGEN_API_KEY_FILE=" in entry and "params.dragen_api_key_file" in entry for entry in cayuga) == 1


def test_cayuga_keeps_dragen_jobs_off_c0012():
    assert re.search(r"clusterOptions\s*=\s*'--exclude=c0012'\s*\n", dragen_block(read("cayuga.config")))


def test_only_the_dragen_label_sets_tmpdir():
    config = read("cayuga.config")
    outside = config.replace(dragen_block(config), "")
    assert "export TMPDIR" in config
    assert "export TMPDIR" not in outside
    assert not re.search(r"^\s*env\s*\{", config, re.MULTILINE)
