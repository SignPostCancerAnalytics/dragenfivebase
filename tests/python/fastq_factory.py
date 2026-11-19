"""Write small reproducible FASTQ files for the UMI layout tests and fixtures."""

import gzip
import random
import sys
from pathlib import Path

READ_LENGTH = 50
UMI_LENGTH = 7
KNOWN_UMI_COUNT = 120
FIXTURE_READS = 2500
BASES = "ACGT"
FIXTURE_KINDS = ("inline", "header", "random")
# UMI in the read name and still inline, as after a demultiplex that copied it without trimming
KINDS = (*FIXTURE_KINDS, "header_inline")
INLINE_NAME = "@M:1:FC:1:1101:{i}:{i} 1:N:0:ACGT"
HEADER_NAME = "@M:1:FC:1:1101:{i}:{i}:AAGGATG+GCGAATG 1:N:0:ACGT"


def random_bases(rng: random.Random, length: int) -> str:
    return "".join(rng.choice(BASES) for _ in range(length))


def known_umis() -> list[str]:
    rng = random.Random(0)
    umis: list[str] = []
    while len(umis) < KNOWN_UMI_COUNT:
        umi = random_bases(rng, UMI_LENGTH)
        if umi not in umis:
            umis.append(umi)
    return umis


def make_record(kind: str, index: int, rng: random.Random, umis: list[str]) -> str:
    if kind in ("inline", "header_inline"):
        sequence = rng.choice(umis) + "T" + random_bases(rng, READ_LENGTH - UMI_LENGTH - 1)
        name = HEADER_NAME if kind == "header_inline" else INLINE_NAME
    elif kind == "header":
        sequence = random_bases(rng, READ_LENGTH)
        name = HEADER_NAME
    else:
        sequence = random_bases(rng, READ_LENGTH)
        name = INLINE_NAME
    return f"{name.format(i=index)}\n{sequence}\n+\n{'I' * READ_LENGTH}\n"


def write_fastq(path: Path, kind: str, reads: int, seed: int) -> Path:
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}, got {kind!r}")
    rng = random.Random(seed)
    umis = known_umis()
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as handle:
        for index in range(1, reads + 1):
            handle.write(make_record(kind, index, rng, umis).encode())
    return path


def write_fixtures(directory: Path) -> list[Path]:
    directory.mkdir(parents=True, exist_ok=True)
    return [
        write_fastq(directory / f"{kind}_R{mate}.fastq.gz", kind, FIXTURE_READS, seed=mate)
        for kind in FIXTURE_KINDS
        for mate in (1, 2)
    ]


if __name__ == "__main__":
    for written in write_fixtures(Path(sys.argv[1])):
        print(written)
