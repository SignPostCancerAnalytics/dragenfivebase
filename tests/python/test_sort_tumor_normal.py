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


def test_main_without_the_pair_metrics_creates_nothing(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    inputs = tmp_path / "in"
    inputs.mkdir()
    names = [name for name in file_names() if name != f"{PREFIX}.methyl_metrics.csv"]
    for name in names:
        (inputs / name).write_text(name)
    out = tmp_path / "out"
    code = sorting.main(["--prefix", PREFIX, "--tumor", TUMOR, "--normal", NORMAL, "--outdir", str(out),
                         *[str(inputs / name) for name in names]])
    assert code == 1
    assert "sort_tumor_normal:" in capsys.readouterr().err
    assert not out.exists() or not any(out.iterdir())
