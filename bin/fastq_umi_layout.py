#!/usr/bin/env python3
"""Classify a FASTQ library as carrying its UMI in the read name or inline.

Prints "header" when the UMI is in the read name, or "inline" when a 7-base UMI
opens every read. Anything else, including a UMI in the read name that still opens
the reads, or files that disagree, stops with an error.
"""

import argparse
import gzip
import itertools
import re
import sys
import zlib
from collections import Counter
from pathlib import Path
from typing import Iterator, Sequence

UMI_LENGTH = 7
KNOWN_UMI_COUNT = 120
MIN_SAMPLE_READS = 2000
DEFAULT_SAMPLE_READS = 20000
DEFAULT_MIN_INLINE_FRACTION = 0.8
HEADER_UMI_FIELD_INDEX = 7
HEADER_UMI_PATTERN = re.compile(r"^[ACGTN]+\+[ACGTN]+$")
LINES_PER_RECORD = 4


class LayoutError(ValueError):
    """The UMI layout of a FASTQ file or library cannot be decided."""


def sample_records(path: Path, limit: int) -> list[tuple[str, str]]:
    """Read the first `limit` records, reporting a file that cannot be read as a LayoutError."""
    try:
        return list(read_records(path, limit))
    except (OSError, EOFError, zlib.error, UnicodeDecodeError) as error:
        raise LayoutError(f"{path.name}: cannot be read as a gzipped FASTQ: {error}") from None


def read_records(path: Path, limit: int) -> Iterator[tuple[str, str]]:
    """Yield (name, sequence) for the first `limit` records of a gzipped FASTQ."""
    with gzip.open(path, "rt") as handle:
        lines = itertools.islice(handle, limit * LINES_PER_RECORD)
        for chunk in itertools.batched(lines, LINES_PER_RECORD):
            if len(chunk) == LINES_PER_RECORD:
                yield chunk[0].rstrip("\n"), chunk[1].rstrip("\n")


def has_header_umi(name: str) -> bool:
    fields = name.split(None, 1)[0].split(":") if name.split() else []
    return len(fields) > HEADER_UMI_FIELD_INDEX and bool(
        HEADER_UMI_PATTERN.match(fields[HEADER_UMI_FIELD_INDEX])
    )


def known_umi_fraction(sequences: Sequence[str]) -> float:
    counts = Counter(seq[:UMI_LENGTH] for seq in sequences)
    covered = sum(count for _, count in counts.most_common(KNOWN_UMI_COUNT))
    return covered / len(sequences)


def classify_fastq(
    path: Path,
    sample_reads: int = DEFAULT_SAMPLE_READS,
    min_inline_fraction: float = DEFAULT_MIN_INLINE_FRACTION,
    min_reads: int = MIN_SAMPLE_READS,
) -> str:
    records = sample_records(path, sample_reads)
    if len(records) < min_reads:
        raise LayoutError(
            f"{path.name}: only {len(records)} reads, need at least {min_reads}"
        )
    header_hits = sum(has_header_umi(name) for name, _ in records)
    if header_hits and header_hits != len(records):
        raise LayoutError(
            f"{path.name}: {header_hits} of {len(records)} read names carry a UMI, expected all or none"
        )
    fraction = known_umi_fraction([seq for _, seq in records])
    if header_hits:
        if fraction >= min_inline_fraction:
            raise LayoutError(
                f"{path.name}: every read name carries a UMI, but {fraction:.1%} of reads also start with "
                f"one of {KNOWN_UMI_COUNT} common {UMI_LENGTH}-mers (inline needs {min_inline_fraction:.1%}), "
                "so the UMI looks untrimmed"
            )
        return "header"
    if fraction >= min_inline_fraction:
        return "inline"
    raise LayoutError(
        f"{path.name}: no UMI in the read names and only {fraction:.1%} of reads start "
        f"with one of {KNOWN_UMI_COUNT} common {UMI_LENGTH}-mers (need {min_inline_fraction:.1%})"
    )


def classify_library(paths: Sequence[Path], **kwargs) -> str:
    layouts = [(path, classify_fastq(path, **kwargs)) for path in paths]
    if len({found for _, found in layouts}) > 1:
        listing = ", ".join(f"{path.name} is {found}" for path, found in layouts)
        raise LayoutError(f"files in one library disagree on UMI layout: {listing}")
    return layouts[0][1]


def positive_int(text: str) -> int:
    """An argparse type: a floor of 0 would let an empty FASTQ through to the fraction."""
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not an integer") from None
    if value < 1:
        raise argparse.ArgumentTypeError(f"{value} is not 1 or more")
    return value


def parse_args(argv: Sequence[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample-reads", type=int, default=DEFAULT_SAMPLE_READS)
    parser.add_argument("--min-inline-fraction", type=float, default=DEFAULT_MIN_INLINE_FRACTION)
    parser.add_argument("--min-reads", type=positive_int, default=MIN_SAMPLE_READS)
    parser.add_argument("fastq", nargs="+", type=Path)
    return parser.parse_args(argv)


def main(argv: Sequence[str]) -> int:
    args = parse_args(argv)
    try:
        result = classify_library(
            args.fastq,
            sample_reads=args.sample_reads,
            min_inline_fraction=args.min_inline_fraction,
            min_reads=args.min_reads,
        )
    except LayoutError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    print(result)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
