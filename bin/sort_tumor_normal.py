#!/usr/bin/env python3
"""Sort the files of one DRAGEN tumor-normal run into tumor, normal and pair folders.

DRAGEN writes one set of files for the pair. Per-library files (alignments,
methylation reports) are linked under the library's own name; every other file
belongs to the pair. The pair's methyl_metrics.csv is split into one
single-sample file per library, after checking that its TUMOR and NORMAL rows
name the read groups of the libraries given on the command line.
"""

import argparse
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

TUMOR_ROLE = "TUMOR"
NORMAL_ROLE = "NORMAL"
ROLE_SEPARATOR = " "
READ_GROUP_SECTION = "METHYL CALLING PER RG"
FIELD_SEPARATOR = ","
READ_GROUP_FIELD = 1
TUMOR_FILE_INFIX = "_tumor"
METRICS_SUFFIX = ".methyl_metrics.csv"
CONTROL_NAME = r"[A-Za-z0-9_]+"
LIBRARY_SUFFIX = (
    r"\.(?:bam|bam\.bai|bam\.md5sum|CX_report\.txt\.gz|control\.CX_report\.txt\.gz|M-bias\.txt"
    rf"|{CONTROL_NAME}\.control\.M-bias\.txt)"
)
REQUIRED_SUFFIXES = (".bam", ".bam.bai", ".CX_report.txt.gz", ".M-bias.txt")


class SortError(ValueError):
    """The files or the metrics of a tumor-normal run cannot be sorted."""


@dataclass(frozen=True)
class Placement:
    source: str  # file name as DRAGEN wrote it
    directory: str  # the tumor's name, the normal's name, or the pair's prefix
    name: str  # file name to publish under


def _check_role(lines: Sequence[str], role: str, library: str) -> None:
    """Require at least one read-group row for the role, every one naming the library."""
    read_group = re.compile(rf"{re.escape(library)}\.\d+")
    marker = f"{role}{ROLE_SEPARATOR}{READ_GROUP_SECTION}{FIELD_SEPARATOR}"
    found = [
        line[len(marker):].split(FIELD_SEPARATOR)[READ_GROUP_FIELD - 1]
        for line in lines
        if line.startswith(marker)
    ]
    if not found:
        raise SortError(f"{role}: no {READ_GROUP_SECTION} row for the expected library {library}")
    wrong = sorted({name for name in found if not read_group.fullmatch(name)})
    if wrong:
        raise SortError(f"{role}: expected library {library}, found read group {', '.join(wrong)}")


def split_methyl_metrics(lines: Sequence[str], tumor: str, normal: str) -> dict[str, list[str]]:
    """Map each library name to its single-sample rows of the pair's methyl_metrics."""
    _check_role(lines, TUMOR_ROLE, tumor)
    _check_role(lines, NORMAL_ROLE, normal)
    split: dict[str, list[str]] = {tumor: [], normal: []}
    for line in lines:
        for role, library in ((TUMOR_ROLE, tumor), (NORMAL_ROLE, normal)):
            prefix = role + ROLE_SEPARATOR
            if line.startswith(prefix):
                split[library].append(line[len(prefix):])
    return split


def _library_files(prefix: str) -> re.Pattern[str]:
    return re.compile(rf"{re.escape(prefix)}(?P<tumor>{TUMOR_FILE_INFIX})?(?P<suffix>{LIBRARY_SUFFIX})")


def place(names: Sequence[str], prefix: str, tumor: str, normal: str) -> list[Placement]:
    """Decide the folder and published name of each file; library files take the library's name."""
    pattern = _library_files(prefix)
    placements = []
    for name in names:
        match = pattern.fullmatch(name)
        if match is None:
            placements.append(Placement(name, prefix, name))
            continue
        library = tumor if match["tumor"] else normal
        placements.append(Placement(name, library, library + match["suffix"]))
    published = {(p.directory, p.name) for p in placements}
    for library in (tumor, normal):
        for suffix in REQUIRED_SUFFIXES:
            if (library, library + suffix) not in published:
                raise SortError(f"library {library} has no {suffix} file")
    return placements


def _link(source: Path, destination: Path) -> None:
    target = os.path.relpath(os.path.abspath(source), os.path.abspath(destination.parent))
    destination.symlink_to(target)


def _metrics_source(files: Sequence[Path], prefix: str) -> Path:
    wanted = prefix + METRICS_SUFFIX
    for path in files:
        if path.name == wanted:
            return path
    raise SortError(f"no {wanted} among the input files")


def sort_files(files: Sequence[Path], prefix: str, tumor: str, normal: str, outdir: Path) -> None:
    metrics = split_methyl_metrics(_metrics_source(files, prefix).read_text().splitlines(), tumor, normal)
    by_name = {path.name: path for path in files}
    placements = place(list(by_name), prefix, tumor, normal)
    for directory in (tumor, normal, prefix):
        (outdir / directory).mkdir(parents=True, exist_ok=True)
    for placement in placements:
        _link(by_name[placement.source], outdir / placement.directory / placement.name)
    for library, rows in metrics.items():
        (outdir / library / f"{library}{METRICS_SUFFIX}").write_text("\n".join(rows) + "\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", required=True, help="output prefix of the DRAGEN run")
    parser.add_argument("--tumor", required=True, help="name of the tumor library")
    parser.add_argument("--normal", required=True, help="name of the normal library")
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument("files", nargs="+", type=Path)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        sort_files(args.files, args.prefix, args.tumor, args.normal, args.outdir)
    except (SortError, OSError) as error:
        print(f"sort_tumor_normal: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
