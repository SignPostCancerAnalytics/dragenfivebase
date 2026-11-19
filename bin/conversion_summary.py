#!/usr/bin/env python3
"""Tabulate bisulfite-style conversion rates from DRAGEN methyl_metrics files.

Reads the METHYL QC rows of each `<sample>.methyl_metrics.csv` and writes one
table of rates with Wilson 95% intervals and flags, plus a MultiQC copy.
"""

import argparse
import csv
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

Z_95 = 1.959963984540054
PERCENT = 100.0
SUFFIX = ".methyl_metrics.csv"
QC_SECTION = "METHYL QC"
PUC19 = "puc19_methylated_control"
LAMBDA = "lambda_unmethylated_control"
CPG = ("CpG",)
ALL_CONTEXTS = ("CpG", "CHG", "CHH")
POOLED = "pooled"
NOT_AVAILABLE = "NA"
RATE_NAMES = ("efficiency", "off_target_cpg", "off_target_all")
FLAGGED_RATES = ("efficiency", "off_target_cpg")
MULTIQC_HEADER = (
    '# id: "conversion_efficiency"\n'
    '# section_name: "5-base conversion"\n'
    '# description: "Conversion rates from the pUC19 and lambda spike-ins, in percent, '
    'with Wilson 95% intervals."\n'
    '# plot_type: "table"\n'
)


class MetricsError(ValueError):
    """A methyl_metrics file or the set of files cannot be tabulated."""


@dataclass(frozen=True)
class Counts:
    methylated: int
    total: int


@dataclass(frozen=True)
class Range:
    low: float
    high: float


@dataclass(frozen=True)
class LibraryCounts:
    sample: str
    efficiency: Counts
    off_target_cpg: Counts
    off_target_all: Counts


def _columns() -> tuple[str, ...]:
    columns = ["sample"]
    for rate in RATE_NAMES:
        columns += [rate, f"{rate}_ci_low", f"{rate}_ci_high", f"{rate}_methylated", f"{rate}_total"]
        if rate in FLAGGED_RATES:
            columns.append(f"{rate}_flag")
    return tuple(columns)


COLUMNS = _columns()


def read_qc_counts(path: Path) -> dict[tuple[str, str], int]:
    """Map (control, metric) to its count for every METHYL QC row of the file."""
    counts: dict[tuple[str, str], int] = {}
    with path.open(newline="") as handle:
        for row in csv.reader(handle):
            if len(row) < 4 or row[0] != QC_SECTION or not row[2].endswith(" context"):
                continue
            if not row[2].startswith(("Methylated", "Unmethylated")):
                continue
            try:
                counts[(row[1], row[2])] = int(row[3])
            except ValueError:
                raise MetricsError(f"{path.name}: non-integer count in row {row}") from None
    return counts


def _context_counts(qc: dict[tuple[str, str], int], control: str, contexts: Sequence[str]) -> Counts:
    methylated = sum(qc.get((control, f"Methylated C's in {ctx} context"), 0) for ctx in contexts)
    unmethylated = sum(qc.get((control, f"Unmethylated C's in {ctx} context"), 0) for ctx in contexts)
    return Counts(methylated, methylated + unmethylated)


def parse_methyl_metrics(path: Path) -> LibraryCounts:
    path = Path(path)
    qc = read_qc_counts(path)
    if not qc:
        raise MetricsError(f"{path.name}: no '{QC_SECTION}' methylation count rows found")
    return LibraryCounts(
        sample=path.name.removesuffix(SUFFIX),
        efficiency=_context_counts(qc, PUC19, CPG),
        off_target_cpg=_context_counts(qc, LAMBDA, CPG),
        off_target_all=_context_counts(qc, LAMBDA, ALL_CONTEXTS),
    )


def wilson_interval(counts: Counts) -> tuple[float, float] | None:
    """Wilson 95% interval for methylated/total, in percent; None when total is 0."""
    if counts.total == 0:
        return None
    n, z2 = counts.total, Z_95**2
    p = counts.methylated / n
    centre = (p + z2 / (2 * n)) / (1 + z2 / n)
    half = Z_95 * math.sqrt(p * (1 - p) / n + z2 / (4 * n**2)) / (1 + z2 / n)
    return max(0.0, centre - half) * PERCENT, min(1.0, centre + half) * PERCENT


def flag(counts: Counts, expected: Range, min_observations: int) -> str:
    interval = wilson_interval(counts)
    if interval is None or counts.total < min_observations:
        return "low_n"
    if interval[1] < expected.low:
        return "below"
    if interval[0] > expected.high:
        return "above"
    return "consistent"


def _fmt(value: float | None) -> str:
    return NOT_AVAILABLE if value is None else f"{value:.3f}"


def _rate_cells(rate: str, counts: Counts, expected: Range | None, min_observations: int) -> dict[str, str]:
    interval = wilson_interval(counts)
    cells = {
        rate: _fmt(counts.methylated / counts.total * PERCENT if counts.total else None),
        f"{rate}_ci_low": _fmt(interval[0] if interval else None),
        f"{rate}_ci_high": _fmt(interval[1] if interval else None),
        f"{rate}_methylated": str(counts.methylated),
        f"{rate}_total": str(counts.total),
    }
    if expected is not None:
        cells[f"{rate}_flag"] = flag(counts, expected, min_observations)
    return cells


def _row(library: LibraryCounts, efficiency_range: Range, off_target_range: Range, min_observations: int) -> dict[str, str]:
    expected = {"efficiency": efficiency_range, "off_target_cpg": off_target_range}
    row = {"sample": library.sample}
    for rate in RATE_NAMES:
        row.update(_rate_cells(rate, getattr(library, rate), expected.get(rate), min_observations))
    return row


def _pool(libraries: Sequence[LibraryCounts]) -> LibraryCounts:
    def total(rate: str) -> Counts:
        return Counts(
            sum(getattr(lib, rate).methylated for lib in libraries),
            sum(getattr(lib, rate).total for lib in libraries),
        )

    return LibraryCounts(POOLED, *(total(rate) for rate in RATE_NAMES))


def table_rows(
    libraries: Sequence[LibraryCounts], efficiency_range: Range, off_target_range: Range, min_observations: int
) -> list[dict[str, str]]:
    ordered = sorted(libraries, key=lambda lib: lib.sample)
    return [
        _row(lib, efficiency_range, off_target_range, min_observations)
        for lib in (*ordered, _pool(ordered))
    ]


def render_tsv(rows: Sequence[dict[str, str]]) -> str:
    lines = ["\t".join(COLUMNS)]
    lines += ["\t".join(row[column] for column in COLUMNS) for row in rows]
    return "\n".join(lines) + "\n"


def parse_libraries(paths: Sequence[Path]) -> list[LibraryCounts]:
    libraries = [parse_methyl_metrics(path) for path in paths]
    names = [lib.sample for lib in libraries]
    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        raise MetricsError(f"more than one file for sample {', '.join(duplicates)}")
    return libraries


def parse_range(option: str, values: Sequence[float]) -> Range:
    low, high = values
    if not low < high:
        raise MetricsError(f"{option}: low {low} is not below high {high}")
    return Range(low, high)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--efficiency-range", nargs=2, type=float, required=True, metavar=("LOW", "HIGH"))
    parser.add_argument("--off-target-range", nargs=2, type=float, required=True, metavar=("LOW", "HIGH"))
    parser.add_argument("--min-observations", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--multiqc-output", type=Path, required=True)
    parser.add_argument("files", nargs="+", type=Path)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        efficiency_range = parse_range("--efficiency-range", args.efficiency_range)
        off_target_range = parse_range("--off-target-range", args.off_target_range)
        libraries = parse_libraries(args.files)
    except (MetricsError, OSError) as error:
        print(f"conversion_summary: {error}", file=sys.stderr)
        return 1
    rows = table_rows(libraries, efficiency_range, off_target_range, args.min_observations)
    table = render_tsv(rows)
    args.output.write_text(table)
    args.multiqc_output.write_text(MULTIQC_HEADER + table)
    return 0


if __name__ == "__main__":
    sys.exit(main())
