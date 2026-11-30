"""Tests of the cohort copies (workflow/scripts/qc_cohort_copy.py).

Two captures' parts of the UMI-bin table and of the read-group table are written with the writer
and stacked: the copy holds every part's rows in key order, line for line as the parts wrote them,
and passes the table check. A capture whose read-group part has a header only (its run kept no BAM)
or has no part at all adds no row. A part with another header, a key written twice and a part of
another table each stop the copy. Run with pytest, or as a script:
`python .tests/unit/test_qc_cohort_copy.py`. Needs pandas.
"""

import os
import sys
import tempfile

import pandas as pd

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_cohort_copy  # noqa: E402
from qc_io import TableError, write_table  # noqa: E402

UMI_BINS = "umi_bins.preprocessing"
READ_GROUPS = "read_groups.preprocessing"


def _umi_bins(capture, scale):
    return pd.DataFrame(
        {
            "capture_id": capture,
            "umi_bin_lower": [0, 1, 10, 100],
            "umi_bin_upper": pd.array([0, 9, 99, None], dtype="Int64"),
            "n_barcodes_in_bin": [5 * scale, 40 * scale, 7, 2],
            "n_umi_in_bin": [0, 90 * scale, 120, 3000],
            "n_cellranger_cells_in_bin": [0, 0, 0, 2],
            "is_below_floor": [True, True, False, False],
        }
    )


def _read_groups(capture, groups):
    rows = []
    for group, flowcell, share in groups:
        rows.append(
            {
                "capture_id": capture,
                "read_group_id": group,
                "flowcell_id": flowcell,
                "lane": "1",
                "library_id": "0",
                "library_type": "Gene Expression",
                "is_in_assigned_bam": True,
                "is_in_unassigned_bam": False,
                "read_group_header_status": "assessed",
                "n_read_group_records_sampled": 1000,
                "instrument_id": "A00111",
                "share_read_group_names_on_lane": share,
                "read_group_records_status": "assessed",
            }
        )
    columns = [c.column for c in check_qc_tables.read_dictionary()[READ_GROUPS]]
    return pd.DataFrame(rows, columns=columns)


def _part(tmp, capture, table, frame):
    path = os.path.join(tmp, "summary", "qc", capture, f"{table}.tsv")
    write_table(frame, path, table)
    return path


def _lines(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read().splitlines()


def test_two_captures_stack_in_key_order():
    with tempfile.TemporaryDirectory() as tmp:
        # Written in reverse order: the copy still puts capA first.
        parts = [
            _part(tmp, "capB", UMI_BINS, _umi_bins("capB", 2)),
            _part(tmp, "capA", UMI_BINS, _umi_bins("capA", 1)),
        ]
        out = os.path.join(tmp, "summary", f"{UMI_BINS}.tsv")
        assert qc_cohort_copy.stack(parts, out) == 8
        assert check_qc_tables.check_files([out]) == 0
        lines = _lines(out)
        a, b = _lines(parts[1]), _lines(parts[0])
        # The header once, then each part's lines unchanged, capA's before capB's.
        assert lines == a + b[1:], lines
        # The empty upper edge of the last bin stays empty.
        assert lines[4].split("\t")[2] == ""
        # A second copy writes the same bytes.
        first = open(out, "rb").read()
        qc_cohort_copy.stack(parts[::-1], out)
        assert open(out, "rb").read() == first


def test_a_capture_without_rows_adds_none():
    with tempfile.TemporaryDirectory() as tmp:
        with_bam = _part(
            tmp,
            "capA",
            READ_GROUPS,
            _read_groups("capA", [("capA:0:1:FC2:1", "FC2", 1.0), ("capA:0:1:FC1:1", "FC1", 0.5)]),
        )
        # capB's run kept no BAM: its part is a header only.
        no_bam = _part(tmp, "capB", READ_GROUPS, _read_groups("capB", []))
        out = os.path.join(tmp, "summary", f"{READ_GROUPS}.tsv")
        assert qc_cohort_copy.stack([with_bam, no_bam], out) == 2
        assert check_qc_tables.check_files([out]) == 0
        assert _lines(out) == _lines(with_bam)
        # capC has no part at all (a setting skipped the table for it): the same copy.
        assert qc_cohort_copy.stack([with_bam], out) == 2
        assert _lines(out) == _lines(with_bam)
        # No capture has a row: the copy is a header only.
        assert qc_cohort_copy.stack([no_bam], out) == 0
        assert _lines(out) == _lines(no_bam)


def test_bad_parts_stop_the_copy():
    with tempfile.TemporaryDirectory() as tmp:
        good = _part(tmp, "capA", UMI_BINS, _umi_bins("capA", 1))
        out = os.path.join(tmp, "summary", f"{UMI_BINS}.tsv")
        # Another header.
        odd = os.path.join(tmp, "summary", "qc", "capB", f"{UMI_BINS}.tsv")
        os.makedirs(os.path.dirname(odd))
        with open(odd, "w", encoding="utf-8") as handle:
            handle.write("capture_id\tumi_bin_lower\n" "capB\t0\n")
        # The same capture twice: every key written twice.
        twice = os.path.join(tmp, "summary", "qc", "capA_again", f"{UMI_BINS}.tsv")
        os.makedirs(os.path.dirname(twice))
        with open(good, "rb") as src, open(twice, "wb") as dst:
            dst.write(src.read())
        # A part of another table.
        other = _part(tmp, "capC", READ_GROUPS, _read_groups("capC", []))
        for parts, words in (
            ([good, odd], "is not the dictionary's"),
            ([good, twice], "written twice"),
            ([good, other], "are not files of table"),
        ):
            try:
                qc_cohort_copy.stack(parts, out)
            except TableError as err:
                assert words in str(err), (words, str(err))
            else:
                raise AssertionError(f"expected a failure with {words!r}")
            assert not os.path.exists(out)


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
