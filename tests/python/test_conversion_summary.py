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


@pytest.mark.parametrize("low, high", [("96.4", "94.7"), ("95.0", "95.0")])
def test_a_range_whose_low_is_not_below_its_high_is_an_error(tmp_path, capsys, low, high):
    table = tmp_path / "t.tsv"
    args = ["--efficiency-range", low, high, "--off-target-range", "0.4", "0.9",
            "--min-observations", "100", "--output", str(table), "--multiqc-output", str(tmp_path / "m.tsv"),
            *[str(path) for path in sorted(FIXTURES.glob("*.csv"))]]
    assert summary.main(args) == 1
    assert f"--efficiency-range: low {float(low)} is not below high {float(high)}" in capsys.readouterr().err
    assert not table.exists()
