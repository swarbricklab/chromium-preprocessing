"""Tests of the medians over a capture's called cells (workflow/scripts/qc_capture_cells.py).

Hand-built captures of three and four called cells check the median (the middle value, and the mean
of the two middle values) and that uncalled barcodes are left out. A capture with no called cell
writes 0 cells and empty medians under no_coverage. A cell with no row in the mismatch table, or an
empty intronic share, is left out of that median and of its count. With the BAM pass off, without
BAMs, with the read classes off, or with a pass that says unavailable_in_source_run, the BAM-pass
medians are empty with that status and the tables are not read. The written file passes the table
check and qc_read.read_table() types it from the dictionary. Run with pytest, or as a script:
`python .tests/unit/test_qc_capture_cells.py`. Needs pandas.
"""

import math
import os
import sys
import tempfile

import pandas as pd

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_capture_cells  # noqa: E402
import qc_read  # noqa: E402

TABLE = "captures.preprocessing.cells.tsv"
DROPLET_HEADER = ("capture_id", "barcode", "is_cellranger_cell") + qc_capture_cells.DROPLET_COLUMNS


def _droplet_rows(capture, cells, uncalled=()):
    """Rows (barcode, is_cell, n_umi, n_genes, n_reads, n_off_mito, share_mito) as text."""
    rows = []
    for barcode, umi, genes, reads, off, share in cells:
        rows.append([capture, barcode, "true", umi, genes, reads, off, share])
    for barcode, umi, genes, reads, off, share in uncalled:
        rows.append([capture, barcode, "false", umi, genes, reads, off, share])
    return rows


def _write(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(v) for v in row) + "\n")
    return path


def _three_cells(capture="capA"):
    cells = [
        ("AAAC-1", "100", "50", "150", "90", "0.1"),
        ("AAAG-1", "300", "120", "400", "240", "0.2"),
        ("AAAT-1", "200", "80", "260", "190", "0.05"),
    ]
    uncalled = [("CCCC-1", "5000", "2000", "9000", "4000", "0.9")]
    return _droplet_rows(capture, cells, uncalled)


def _four_cells(capture="capB"):
    cells = [
        ("AAAC-1", "100", "50", "150", "90", "0.1"),
        ("AAAG-1", "301", "120", "400", "240", "0.2"),
        ("AAAT-1", "200", "81", "260", "190", "0.05"),
        ("AACA-1", "150", "60", "201", "140", ""),
    ]
    return _droplet_rows(capture, cells)


def _run(tmp, capture, droplet_rows, **kwargs):
    droplets = _write(os.path.join(tmp, "droplets.preprocessing.tsv"), DROPLET_HEADER, droplet_rows)
    folder = os.path.join(tmp, capture)
    os.makedirs(folder, exist_ok=True)
    out = os.path.join(folder, TABLE)
    frame = qc_capture_cells.main(capture, droplets, out, **kwargs)
    assert check_qc_tables.check_files([out], same_as=False) == 0
    return frame.iloc[0].to_dict(), out


def _bam_tables(tmp, capture, status="assessed", mismatches=(), read_classes=None):
    bam_pass = _write(
        os.path.join(tmp, "captures.preprocessing.bam_pass.tsv"),
        ("capture_id", "bam_pass_status"),
        [(capture, status)],
    )
    paths = {"bam_pass": bam_pass}
    paths["mismatches"] = _write(
        os.path.join(tmp, "droplets.preprocessing.mismatches.tsv"),
        ("capture_id", "barcode", "share_bam_reads_unmapped"),
        [(capture, b, v) for b, v in mismatches],
    )
    if read_classes is not None:
        paths["read_classes"] = _write(
            os.path.join(tmp, "droplets.preprocessing.read_classes.tsv"),
            ("capture_id", "barcode", "share_bam_reads_intronic_off_mitochondrial"),
            [(capture, b, v) for b, v in read_classes],
        )
    return paths


def test_median_of_an_odd_number_of_cells_leaves_out_uncalled_barcodes():
    with tempfile.TemporaryDirectory() as tmp:
        row, _ = _run(tmp, "capA", _three_cells())
    assert row["cells_summary_status"] == "assessed"
    assert row["n_cellranger_cells_summarised"] == 3
    assert row["median_n_umi_of_cells"] == 200.0
    assert row["median_n_genes_of_cells"] == 80.0
    assert row["median_n_reads_of_cells"] == 260.0
    assert row["median_n_molecules_off_mitochondrial_of_cells"] == 190.0
    assert row["median_share_umi_mitochondrial_of_cells"] == 0.1
    # The BAM pass is not read: not_assessed, empty counts and medians.
    for group in ("mismatches", "read_classes"):
        assert row["cells_{}_status".format(group)] == "not_assessed"
    assert row["n_cellranger_cells_with_share_bam_reads_unmapped"] is None
    assert row["median_share_bam_reads_unmapped_of_cells"] is None


def test_median_of_an_even_number_is_the_mean_of_the_middle_two():
    with tempfile.TemporaryDirectory() as tmp:
        row, out = _run(tmp, "capB", _four_cells())
        with open(out, encoding="utf-8") as handle:
            line = handle.read().split("\n")[1].split("\t")
    # UMIs 100, 150, 200, 301: (150 + 200) / 2. Genes 50, 60, 81, 120: (60 + 81) / 2.
    assert row["median_n_umi_of_cells"] == 175.0
    assert row["median_n_genes_of_cells"] == 70.5
    assert row["median_n_reads_of_cells"] == (201 + 260) / 2
    # The cell with no mitochondrial share is left out: 0.05, 0.1, 0.2.
    assert row["median_share_umi_mitochondrial_of_cells"] == 0.1
    assert row["n_cellranger_cells_summarised"] == 4
    assert line[3:5] == ["175", "70.5"], line


def test_capture_with_no_called_cell_is_no_coverage_with_empty_medians():
    rows = _droplet_rows("capC", [], [("CCCC-1", "50", "20", "60", "40", "0.1")])
    with tempfile.TemporaryDirectory() as tmp:
        bam = _bam_tables(tmp, "capC", mismatches=[("CCCC-1", "0.2")], read_classes=[("CCCC-1", "0.3")])
        row, _ = _run(tmp, "capC", rows, **bam)
    assert row["cells_summary_status"] == "no_coverage"
    assert row["n_cellranger_cells_summarised"] == 0
    for column in qc_capture_cells.DROPLET_COLUMNS:
        assert row[qc_capture_cells.median_column(column)] is None
    for group in ("mismatches", "read_classes"):
        assert row["cells_{}_status".format(group)] == "no_coverage"
    assert row["median_share_bam_reads_unmapped_of_cells"] is None
    assert row["n_cellranger_cells_with_share_bam_reads_intronic_off_mitochondrial"] is None


def test_cell_without_a_bam_pass_value_is_left_out():
    with tempfile.TemporaryDirectory() as tmp:
        # AAAT-1 has no row in the mismatch table (under the read floor) and an empty intronic
        # share; the uncalled barcode's values never count.
        bam = _bam_tables(
            tmp,
            "capA",
            mismatches=[("AAAC-1", "0.1"), ("AAAG-1", "0.3"), ("CCCC-1", "0.9")],
            read_classes=[("AAAC-1", "0.2"), ("AAAG-1", "0.4"), ("AAAT-1", ""), ("CCCC-1", "1")],
        )
        row, _ = _run(tmp, "capA", _three_cells(), **bam)
    assert row["cells_mismatches_status"] == "assessed"
    assert row["n_cellranger_cells_with_share_bam_reads_unmapped"] == 2
    assert math.isclose(row["median_share_bam_reads_unmapped_of_cells"], 0.2)
    assert row["cells_read_classes_status"] == "assessed"
    assert row["n_cellranger_cells_with_share_bam_reads_intronic_off_mitochondrial"] == 2
    assert math.isclose(row["median_share_bam_reads_intronic_off_mitochondrial_of_cells"], 0.3)


def test_called_cells_without_any_bam_pass_row_are_no_coverage():
    with tempfile.TemporaryDirectory() as tmp:
        bam = _bam_tables(tmp, "capA", mismatches=[("CCCC-1", "0.9")], read_classes=[])
        row, _ = _run(tmp, "capA", _three_cells(), **bam)
    assert row["cells_mismatches_status"] == "no_coverage"
    assert row["cells_read_classes_status"] == "no_coverage"
    assert row["n_cellranger_cells_with_share_bam_reads_unmapped"] is None


def test_bam_pass_off_without_bams_or_read_classes_off_write_a_status():
    missing = "/nonexistent/table.tsv"
    with tempfile.TemporaryDirectory() as tmp:
        # No BAM kept: the rule gives no BAM-pass input.
        row, _ = _run(tmp, "capA", _three_cells(), bam_status="bam_not_produced")
        assert row["cells_mismatches_status"] == "bam_not_produced"
        assert row["cells_read_classes_status"] == "bam_not_produced"
        # Read classes off: the mismatch median is assessed, the intronic one is not.
        bam = _bam_tables(tmp, "capA", mismatches=[("AAAC-1", "0.1")])
        row, _ = _run(tmp, "capA", _three_cells(), **bam)
        assert row["cells_mismatches_status"] == "assessed"
        assert row["median_share_bam_reads_unmapped_of_cells"] == 0.1
        assert row["cells_read_classes_status"] == "not_assessed"
        assert row["median_share_bam_reads_intronic_off_mitochondrial_of_cells"] is None
        # A pass that read no Gene Expression read group: its word, and neither table is read.
        bam = _bam_tables(tmp, "capA", status="unavailable_in_source_run")
        bam["mismatches"] = missing
        bam["read_classes"] = missing
        row, _ = _run(tmp, "capA", _three_cells(), **bam)
        assert row["cells_mismatches_status"] == "unavailable_in_source_run"
        assert row["cells_read_classes_status"] == "unavailable_in_source_run"
        assert row["n_cellranger_cells_with_share_bam_reads_unmapped"] is None


def test_rows_of_another_capture_stop_the_rule():
    with tempfile.TemporaryDirectory() as tmp:
        try:
            _run(tmp, "capA", _three_cells(capture="capZ"))
        except ValueError as err:
            assert "capZ" in str(err), str(err)
        else:
            raise AssertionError("expected a failure on rows of another capture")
        assert not os.path.exists(os.path.join(tmp, "capA", TABLE))


def test_read_table_types_the_written_row():
    with tempfile.TemporaryDirectory() as tmp:
        bam = _bam_tables(tmp, "0012", mismatches=[("AAAC-1", "0.1")], read_classes=[("AAAC-1", "0.5")])
        _, out = _run(tmp, "0012", _three_cells(capture="0012"), **bam)
        frame = qc_read.read_table(out)
    assert frame["capture_id"].iloc[0] == "0012"
    assert str(frame["n_cellranger_cells_summarised"].dtype) == "Int64"
    assert str(frame["n_cellranger_cells_with_share_bam_reads_unmapped"].dtype) == "Int64"
    assert frame["median_n_umi_of_cells"].dtype == "float64"
    assert frame["median_n_umi_of_cells"].iloc[0] == 200.0
    assert pd.api.types.is_string_dtype(frame["cells_summary_status"].dtype)


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
