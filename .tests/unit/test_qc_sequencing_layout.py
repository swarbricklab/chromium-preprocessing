"""Tests of the sequencing-layout tables (workflow/scripts/qc_sequencing_layout.py and
qc_lane_mates.py).

The parsing tests feed header text and read names. The BAM tests write a small coordinate-sorted
BAM with its index through pysam: three read groups on two flow cells (two Gene Expression lanes and
an Antibody Capture lane), mapped records on chr1, chrM and an rDNA contig, a secondary record, a
read whose name gives another lane than its read group, and unmapped records without a position.
Run with pytest, or as a script: `python .tests/unit/test_qc_sequencing_layout.py`. Needs pysam,
numpy and pandas.
"""

import os
import sys
import tempfile

import pandas as pd
import pysam

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_lane_mates  # noqa: E402
import qc_sequencing_layout as layout  # noqa: E402

GEX_A = "capA:0:1:FCAAAAAXX:1"
GEX_B = "capA:0:1:FCBBBBBXX:2"
ADT = "capA:1:1:FCBBBBBXX:1"
LIBRARY_INFO = (
    'library_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1,"target_set_name":null}',
    'library_info:{"library_id":1,"library_type":"Antibody Capture","gem_group":1,"target_set_name":null}',
)
HEADER_TEXT = (
    "@HD\tVN:1.4\tSO:coordinate\n"
    "@SQ\tSN:chr1\tLN:10000\n"
    f"@RG\tID:{GEX_A}\tSM:capA\tLB:0.1\tPU:{GEX_A}\tPL:ILLUMINA\n"
    f"@RG\tID:{ADT}\tSM:capA\tLB:1.1\tPU:{ADT}\tPL:ILLUMINA\n"
    "@CO\t10x_bam_to_fastq:R1(CR:CY,UR:UY)\n"
    f"@CO\t{LIBRARY_INFO[0]}\n"
    f"@CO\t{LIBRARY_INFO[1]}\n"
)


def test_parse_read_group_id():
    assert layout.parse_read_group_id(GEX_A) == ("0", "FCAAAAAXX", "1")
    # A colon in the sample name is kept with the sample: the ID is split from the right.
    assert layout.parse_read_group_id("cap:x:2:1:FC9:4") == ("2", "FC9", "4")
    assert layout.parse_read_group_id("capA:0:1:FCAAAAAXX") is None
    assert layout.parse_read_group_id("capA:0:1::") is None
    assert layout.parse_read_group_id("lane1") is None


def test_parse_header():
    groups, types = layout.parse_header(HEADER_TEXT)
    assert groups == [GEX_A, ADT]
    assert types == {"0": "Gene Expression", "1": "Antibody Capture"}
    assert layout.parse_header("@HD\tVN:1.4\n@RG\tID:x\n") == (["x"], {})


def test_parse_read_name():
    assert layout.parse_read_name("A00111:279:FCAAAAAXX:1:2317:2790:31093") == (
        "A00111",
        "FCAAAAAXX",
        "1",
    )
    assert layout.parse_read_name("SRR123.1") is None
    assert layout.parse_read_name("A00111:279:FCAAAAAXX:1:2317:2790") is None


# --- a small BAM -----------------------------------------------------------------------------


def _record(bam, name, group, contig, start, cigar, length, flag=0):
    record = pysam.AlignedSegment(bam.header)
    record.query_name = name
    record.flag = flag
    record.query_sequence = "A" * length
    record.query_qualities = pysam.qualitystring_to_array("F" * length)
    if contig is not None:
        record.reference_name = contig
        record.reference_start = start
        record.mapping_quality = 255
        record.cigarstring = cigar
    record.set_tag("RG", group)
    return record


def _write_bam(path, groups, records, comments=LIBRARY_INFO):
    """A coordinate-sorted BAM with the given read groups, records (in order), @CO lines and an
    index."""
    header = {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 10000},
            {"SN": "chrM", "LN": 16569},
            {"SN": "GL000220.1", "LN": 5000},
        ],
        "RG": [{"ID": g, "SM": "capA", "PL": "ILLUMINA"} for g in groups],
        "CO": ["10x_bam_to_fastq:R1(CR:CY,UR:UY)", *comments],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for spec in records:
            bam.write(_record(bam, *spec))
    pysam.index(path, path + ".bai")


# name, read group, contig, start, cigar, length, flag
RECORDS = [
    ("A00111:1:FCAAAAAXX:1:1101:1:1", GEX_A, "chr1", 100, "88M2S", 90),
    ("A00111:1:FCAAAAAXX:1:1101:1:2", GEX_A, "chr1", 120, "90M", 90),
    # named for lane 2 but filed under lane 1, as when one FASTQ file holds two lanes
    ("A00111:1:FCAAAAAXX:2:1101:1:3", GEX_A, "chr1", 130, "80M10S", 90),
    ("A00222:7:FCBBBBBXX:2:1101:1:4", GEX_B, "chr1", 140, "91M", 91),
    ("A00222:7:FCBBBBBXX:2:1101:1:4", GEX_B, "chr1", 900, "91M", 91, 256),  # secondary
    ("A00111:1:FCAAAAAXX:1:1101:1:5", GEX_A, "chrM", 10, "90M", 90),
    ("A00111:1:FCAAAAAXX:1:1101:1:6", GEX_A, "GL000220.1", 10, "90M", 90),
    ("A00111:1:FCAAAAAXX:1:1101:1:7", GEX_A, None, 0, None, 90, 4),  # unaligned transcript read
    ("A00222:7:FCBBBBBXX:1:1101:1:8", ADT, None, 0, None, 90, 4),  # antibody read
]


def _read_table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def test_count_capture_end_to_end():
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, [GEX_A, GEX_B, ADT], RECORDS)
        rg_path = os.path.join(tmp, "qc", "capA", "read_groups.preprocessing.tsv")
        cap_path = os.path.join(tmp, "qc", "capA", "captures.preprocessing.sequencing.tsv")
        layout.main([bam], rg_path, cap_path, "capA")
        assert check_qc_tables.check_files([rg_path, cap_path]) == 0

        rg = _read_table(rg_path).set_index("read_group_id")
        assert list(rg.index) == sorted([GEX_A, GEX_B, ADT])
        assert rg.loc[GEX_A, ["flowcell_id", "lane", "library_type"]].tolist() == [
            "FCAAAAAXX", "1", "Gene Expression"]
        assert rg.loc[ADT, ["flowcell_id", "lane", "library_id", "library_type"]].tolist() == [
            "FCBBBBBXX", "1", "1", "Antibody Capture"]
        assert set(rg["is_in_assigned_bam"]) == {"true"} and set(rg["is_in_unassigned_bam"]) == {"false"}
        assert set(rg["read_group_header_status"]) == {"assessed"}
        # Six records of GEX_A were read; the name of one of them gives another lane.
        assert rg.loc[GEX_A, "n_read_group_records_sampled"] == "6"
        assert rg.loc[GEX_A, "share_read_group_names_on_lane"] == "0.833333"
        assert rg.loc[GEX_A, "instrument_id"] == "A00111"
        assert rg.loc[GEX_B, ["n_read_group_records_sampled", "instrument_id"]].tolist() == ["2", "A00222"]
        assert rg.loc[ADT, "read_group_records_status"] == "assessed"

        row = _read_table(cap_path).iloc[0]
        assert row["n_bams"] == "1" and row["n_read_groups"] == "3"
        assert row["n_flowcells"] == "2" and row["n_flowcell_lanes"] == "3"
        assert row["is_gene_expression_only"] == "false"
        assert row["n_bam_records_sampled"] == "9"
        # Primary Gene Expression records: 7 (the secondary and the antibody read are left out).
        assert row["n_bam_records_gene_expression"] == "7"
        assert row["read_name_layout"] == "illumina" and row["instrument_ids"] == "A00111,A00222"
        assert row["read_length_mode"] == "90"
        assert (row["read_length_min"], row["read_length_max"]) == ("90", "91")
        # Aligned bases of the six mapped primary records: 88 + 90 + 80 + 91 + 90 + 90.
        assert row["mean_aligned_length"] == "88.1667"
        # One of the nine named records gives another lane than its read group's.
        assert row["share_names_on_read_group_lane"] == "0.888889"
        assert row["sample_index_read_raw"] == ""
        assert row["sample_index_status"] == "unavailable_in_source_run"
        # The index counts records: 7 mapped (the secondary included) and 2 unmapped.
        assert (row["n_bai_records"], row["n_bai_unmapped"]) == ("9", "2")
        assert row["share_bai_unmapped"] == "0.222222"
        assert (row["n_bai_mito"], row["n_bai_rdna"]) == ("1", "1")
        assert row["share_bai_mito"] == "0.111111"
        assert {row[c] for c in ("bam_header_status", "bam_records_status", "bai_status",
                                 "bai_mito_status", "bai_rdna_status")} == {"assessed"}

        # Two leading records only: the sample says so, the index does not change.
        layout.main([bam], rg_path, cap_path, "capA", head_records=2)
        row = _read_table(cap_path).iloc[0]
        assert row["n_bam_records_sampled"] == "2" and row["n_bai_records"] == "9"
        assert row["instrument_ids"] == "A00111" and row["read_length_max"] == "90"
        rg = _read_table(rg_path).set_index("read_group_id")
        assert rg.loc[GEX_B, ["n_read_group_records_sampled", "instrument_id",
                              "read_group_records_status"]].tolist() == ["0", "", "no_coverage"]

        # Contigs absent from the header leave their share empty with not_assessed.
        layout.main([bam], rg_path, cap_path, "capA", mitochondrial_contigs=["MT"], rdna_contigs=["rDNA"])
        row = _read_table(cap_path).iloc[0]
        assert (row["n_bai_mito"], row["share_bai_mito"], row["bai_mito_status"]) == ("", "", "not_assessed")
        assert (row["n_bai_rdna"], row["bai_rdna_status"]) == ("", "not_assessed")
        assert check_qc_tables.check_files([rg_path, cap_path]) == 0


def test_multi_capture_sums_both_bams():
    with tempfile.TemporaryDirectory() as tmp:
        assigned = os.path.join(tmp, "assigned_alignments.bam")
        unassigned = os.path.join(tmp, "unassigned_alignments.bam")
        _write_bam(assigned, [GEX_A, ADT], [r for r in RECORDS if r[1] != GEX_B])
        _write_bam(unassigned, [GEX_A, ADT], [RECORDS[1], RECORDS[-1]])
        rg_path = os.path.join(tmp, "read_groups.preprocessing.tsv")
        cap_path = os.path.join(tmp, "captures.preprocessing.sequencing.tsv")
        layout.main([unassigned, assigned], rg_path, cap_path, "capA")
        assert check_qc_tables.check_files([rg_path, cap_path]) == 0
        rg = _read_table(rg_path)
        assert len(rg) == 2 and set(rg["is_in_unassigned_bam"]) == {"true"}
        row = _read_table(cap_path).iloc[0]
        assert row["n_bams"] == "2" and row["n_read_groups"] == "2"
        assert row["n_bam_records_sampled"] == "9"  # 7 + 2
        assert (row["n_bai_records"], row["n_bai_unmapped"]) == ("9", "3")  # 7 + 2, 2 + 1


def test_no_bam():
    with tempfile.TemporaryDirectory() as tmp:
        rg_path = os.path.join(tmp, "read_groups.preprocessing.tsv")
        cap_path = os.path.join(tmp, "captures.preprocessing.sequencing.tsv")
        layout.main([], rg_path, cap_path, "capA")
        assert check_qc_tables.check_files([rg_path, cap_path]) == 0
        assert open(rg_path).read().count("\n") == 1  # the header line only
        row = _read_table(cap_path).iloc[0]
        assert row["n_bams"] == "0" and row["n_read_groups"] == ""
        statuses = ("bam_header_status", "bam_records_status", "sample_index_status", "bai_status",
                    "bai_mito_status", "bai_rdna_status")
        assert {row[c] for c in statuses} == {"bam_not_produced"}


def test_header_without_library_types():
    """No library_info line: flow cell, lane and library still come from the IDs; the library type,
    and so every record column, is unavailable. An ID not in Cell Ranger's form leaves its flow
    cell, lane and library empty."""
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, [GEX_A, GEX_B, ADT], RECORDS, comments=())
        rg_path = os.path.join(tmp, "read_groups.preprocessing.tsv")
        cap_path = os.path.join(tmp, "captures.preprocessing.sequencing.tsv")
        layout.main([bam], rg_path, cap_path, "capA")
        assert check_qc_tables.check_files([rg_path, cap_path]) == 0
        rg = _read_table(rg_path).set_index("read_group_id")
        assert rg.loc[GEX_A, ["flowcell_id", "lane", "library_id", "library_type"]].tolist() == [
            "FCAAAAAXX", "1", "0", ""]
        assert set(rg["read_group_header_status"]) == {"unavailable_in_source_run"}
        row = _read_table(cap_path).iloc[0]
        assert row["bam_header_status"] == "unavailable_in_source_run"
        assert (row["n_flowcells"], row["is_gene_expression_only"]) == ("", "")
        assert row["bam_records_status"] == "unavailable_in_source_run"
        assert row["n_bam_records_sampled"] == "9"
        assert {row[c] for c in ("n_bam_records_gene_expression", "read_name_layout",
                                 "instrument_ids", "read_length_mode", "mean_aligned_length")} == {""}
        assert row["bai_status"] == "assessed" and row["n_bai_records"] == "9"

        odd = "lane1"
        _write_bam(bam, [odd], [("A00111:1:FCAAAAAXX:1:1101:1:1", odd, "chr1", 100, "90M", 90)])
        layout.main([bam], rg_path, cap_path, "capA")
        assert check_qc_tables.check_files([rg_path, cap_path]) == 0
        rg = _read_table(rg_path).iloc[0]
        assert rg[["flowcell_id", "lane", "library_id", "library_type"]].tolist() == ["", "", "", ""]
        assert rg["read_group_header_status"] == "unavailable_in_source_run"
        assert rg["read_group_records_status"] == "assessed"
        assert rg["share_read_group_names_on_lane"] == ""
        row = _read_table(cap_path).iloc[0]
        assert row["bam_records_status"] == "unavailable_in_source_run"


def test_empty_bam():
    """A BAM whose index counts no record: counts of 0, empty shares, no_coverage."""
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, [GEX_A], [])
        rg_path = os.path.join(tmp, "read_groups.preprocessing.tsv")
        cap_path = os.path.join(tmp, "captures.preprocessing.sequencing.tsv")
        layout.main([bam], rg_path, cap_path, "capA")
        assert check_qc_tables.check_files([rg_path, cap_path]) == 0
        rg = _read_table(rg_path).iloc[0]
        assert rg["read_group_header_status"] == "assessed"
        assert (rg["n_read_group_records_sampled"], rg["read_group_records_status"]) == ("0", "no_coverage")
        row = _read_table(cap_path).iloc[0]
        assert row["bam_header_status"] == "assessed" and row["n_flowcells"] == "1"
        assert (row["n_bam_records_sampled"], row["n_bam_records_gene_expression"]) == ("0", "0")
        assert row["bam_records_status"] == "no_coverage"
        assert row["sample_index_status"] == "no_coverage"
        assert (row["n_bai_records"], row["n_bai_unmapped"], row["share_bai_unmapped"]) == ("0", "0", "")
        assert (row["n_bai_mito"], row["share_bai_mito"], row["n_bai_rdna"], row["share_bai_rdna"]) == (
            "0", "", "0", "")
        assert {row[c] for c in ("bai_status", "bai_mito_status", "bai_rdna_status")} == {"no_coverage"}


def _rg_table(path, capture, groups):
    """A read-group table with the columns lane_mates reads; groups are (id, type, status)."""
    rows = []
    for group, library_type, status in groups:
        parsed = layout.parse_read_group_id(group)
        rows.append(
            {
                "capture_id": capture,
                "read_group_id": group,
                "flowcell_id": parsed[1] if parsed else None,
                "lane": parsed[2] if parsed else None,
                "library_id": parsed[0] if parsed else None,
                "library_type": library_type,
                "is_in_assigned_bam": True,
                "is_in_unassigned_bam": False,
                "read_group_header_status": status,
                "n_read_group_records_sampled": 1,
                "instrument_id": "A00111",
                "share_read_group_names_on_lane": 1.0,
                "read_group_records_status": "assessed",
            }
        )
    columns = [c.column for c in layout.read_dictionary()[layout.READ_GROUPS]]
    frame = pd.DataFrame(rows, columns=columns, dtype=object)
    layout.write_table(frame, path, layout.READ_GROUPS)


def test_lane_mates():
    with tempfile.TemporaryDirectory() as tmp:
        paths = []
        captures = {
            # capA: Gene Expression on FC1 lanes 1 and 2, antibody on FC1 lane 3
            "capA": [("capA:0:1:FC1:1", "Gene Expression", "assessed"),
                     ("capA:0:1:FC1:2", "Gene Expression", "assessed"),
                     ("capA:1:1:FC1:3", "Antibody Capture", "assessed")],
            # capB: Gene Expression on FC1 lane 1 only; its antibody library on FC1 lane 3
            "capB": [("capB:0:1:FC1:1", "Gene Expression", "assessed"),
                     ("capB:1:1:FC1:3", "Antibody Capture", "assessed")],
            # capC: Gene Expression on FC1 lane 3 (shares the lane with two antibody libraries),
            # and a read group the header does not describe, which gets no row
            "capC": [("capC:0:1:FC1:3", "Gene Expression", "assessed"),
                     ("odd", None, "unavailable_in_source_run")],
            "capD": [],  # no BAM
        }
        for capture, groups in captures.items():
            path = os.path.join(tmp, capture, "read_groups.preprocessing.tsv")
            _rg_table(path, capture, groups)
            paths.append(path)
        out = os.path.join(tmp, "lane_mates.preprocessing.tsv")
        qc_lane_mates.main(paths, out)
        assert check_qc_tables.check_files([out]) == 0
        table = _read_table(out)
        got = {tuple(r[:4]): tuple(int(x) for x in r[4:]) for r in table.itertuples(index=False)}
        assert got == {
            ("capA", "FC1", "1", "Gene Expression"): (1, 1, 1),
            ("capA", "FC1", "2", "Gene Expression"): (1, 0, 0),
            ("capA", "FC1", "3", "Antibody Capture"): (1, 1, 2),
            ("capB", "FC1", "1", "Gene Expression"): (1, 1, 1),
            ("capB", "FC1", "3", "Antibody Capture"): (1, 1, 2),
            ("capC", "FC1", "3", "Gene Expression"): (1, 0, 2),
        }, got

        # Lane groups as a later step reads them: captures per flow-cell lane and library type.
        lanes = table.groupby(["flowcell_id", "lane", "library_type"])["capture_id"].apply(sorted)
        assert lanes[("FC1", "1", "Gene Expression")] == ["capA", "capB"]

        # No capture with a read group: a table with its header only.
        qc_lane_mates.main(paths[-1:], out)
        assert open(out).read().count("\n") == 1


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
