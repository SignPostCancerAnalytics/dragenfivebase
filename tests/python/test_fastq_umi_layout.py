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


def test_umi_in_the_read_name_that_is_still_inline_stops(tmp_path):
    with pytest.raises(layout.LayoutError, match=r"both_R1\.fastq\.gz.*100\.0%"):
        layout.classify_fastq(make(tmp_path, "both_R1.fastq.gz", "header_inline"))


def test_some_read_names_with_a_umi_stop_the_file(tmp_path):
    header, inline = make(tmp_path, "h.fastq.gz", "header"), make(tmp_path, "i.fastq.gz", "inline")
    mixed = tmp_path / "mixed_R1.fastq.gz"
    # gzip members concatenate into one valid file: 3000 header reads, then 3000 inline reads
    mixed.write_bytes(header.read_bytes() + inline.read_bytes())
    with pytest.raises(layout.LayoutError, match=r"mixed_R1\.fastq\.gz: 3000 of 6000 read names carry a UMI"):
        layout.classify_fastq(mixed)


def test_main_passes_the_sampling_options_through(tmp_path, capsys):
    path = make(tmp_path, "a_R1.fastq.gz", "inline", reads=2500)
    # 2500 reads are enough by default; asking to sample only 1000 stops on the minimum
    assert layout.main(["--sample-reads", "1000", str(path)]) == 1
    assert "only 1000 reads" in capsys.readouterr().err
    # a threshold above the 100% that inline reads reach rejects them
    assert layout.main(["--min-inline-fraction", "1.01", str(path)]) == 1
    assert "need 101.0%" in capsys.readouterr().err


def test_main_min_reads_lowers_the_floor_for_a_small_library(tmp_path, capsys):
    path = make(tmp_path, "small_R1.fastq.gz", "header", reads=1500)
    # 1500 reads are below the default floor of 2000
    assert layout.main([str(path)]) == 1
    assert "only 1500 reads, need at least 2000" in capsys.readouterr().err
    assert layout.main(["--min-reads", "1000", str(path)]) == 0
    assert capsys.readouterr().out.strip() == "header"


def test_main_min_reads_still_stops_a_library_below_the_new_floor(tmp_path, capsys):
    path = make(tmp_path, "small_R1.fastq.gz", "header", reads=1500)
    assert layout.main(["--min-reads", "1501", str(path)]) == 1
    assert "only 1500 reads, need at least 1501" in capsys.readouterr().err


@pytest.mark.parametrize("value", ["0", "-5"])
def test_main_refuses_a_min_reads_that_is_not_a_positive_integer(tmp_path, capsys, value):
    path = make(tmp_path, "small_R1.fastq.gz", "header", reads=1500)
    with pytest.raises(SystemExit) as stopped:
        layout.main(["--min-reads", value, str(path)])
    assert stopped.value.code == 2
    assert "--min-reads" in capsys.readouterr().err


@pytest.mark.parametrize(
    "name, content",
    [
        ("plain_R1.fastq.gz", b"@read1\nACGT\n+\nIIII\n"),
        ("cut_R1.fastq.gz", None),
    ],
)
def test_unreadable_input_is_reported_with_the_file_named(tmp_path, capsys, name, content):
    path = tmp_path / name
    if content is None:
        whole = make(tmp_path, "whole.fastq.gz", "inline").read_bytes()
        content = whole[: len(whole) // 2]
    path.write_bytes(content)
    assert layout.main([str(path)]) == 1
    assert capsys.readouterr().err.startswith(f"ERROR: {name}: ")


def test_a_missing_file_is_reported_with_the_file_named(tmp_path, capsys):
    assert layout.main([str(tmp_path / "gone_R1.fastq.gz")]) == 1
    assert capsys.readouterr().err.startswith("ERROR: gone_R1.fastq.gz: ")
