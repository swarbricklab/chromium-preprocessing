"""Tests of the FASTQ-set tables (workflow/scripts/qc_fastq_set.py).

Writes small FASTQ folders in a temporary directory: gzip, block gzip and plain-text files under
.fastq.gz names, an lz4 header, a file of another sample, a group without R1, a group with R3, a
subfolder, a file whose reads give another lane than its name, and metrics summaries in the count
and the multi layout. Needs no data. Run with pytest, or as a script:
`python .tests/unit/test_qc_fastq_set.py`. Needs pandas.
"""

import csv
import gzip
import os
import random
import struct
import sys
import tempfile
import zlib

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_fastq_set as fq  # noqa: E402

CAPTURE = "capA"


def records(n, lane=1, flowcell="FCAAAAAXX", length=28, read=1, start=0, comment=True, rng=None):
    """n FASTQ records in Illumina's name layout, with or without Illumina's comment field. With a
    random generator the bases and qualities are random, so the records do not compress away."""
    out = []
    for i in range(start, start + n):
        name = f"@A00001:42:{flowcell}:{lane}:1101:{1000 + i}:{2000 + i}"
        if comment:
            name += f" {read}:N:0:ACGTACGT"
        if rng is None:
            sequence, quality = "A" * length, "F" * length
        else:
            sequence = "".join(rng.choice("ACGT") for _ in range(length))
            quality = "".join(rng.choice("F:,#") for _ in range(length))
        out.append(f"{name}\n{sequence}\n+\n{quality}\n")
    return "".join(out).encode()


def bgzf(data):
    """data as BGZF blocks of at most 60,000 bytes each, then the empty end-of-file block."""

    def block(payload):
        deflated = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = deflated.compress(payload) + deflated.flush()
        size = len(body) + 25
        header = b"\x1f\x8b\x08\x04" + b"\x00" * 4 + b"\x00\xff" + struct.pack("<HBBHH", 6, 66, 67, 2, size)
        return header + body + struct.pack("<II", zlib.crc32(payload), len(payload))

    return b"".join(block(data[i:i + 60000]) for i in range(0, len(data), 60000)) + block(b"")


def write(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as handle:
        handle.write(data)


def gz(data):
    return gzip.compress(data, mtime=0)


def make_set(root):
    """Two folders of one capture, and a third named in the sheet that is not there."""
    run1 = os.path.join(root, "run1")
    run2 = os.path.join(root, "run2")
    # run1: lane 1 gzip, lane 2 plain text under .gz names (I1 holds reads of lane 3).
    write(f"{run1}/{CAPTURE}_S1_L001_R1_001.fastq.gz", gz(records(50, lane=1)))
    write(f"{run1}/{CAPTURE}_S1_L001_R2_001.fastq.gz", gz(records(50, lane=1, length=90, read=2)))
    write(f"{run1}/{CAPTURE}_S1_L001_I1_001.fastq.gz", gz(records(50, lane=1, length=8)))
    write(f"{run1}/{CAPTURE}_S1_L002_R1_001.fastq.gz", records(40, lane=2))
    write(f"{run1}/{CAPTURE}_S1_L002_R2_001.fastq.gz", records(40, lane=2, length=90, read=2))
    write(f"{run1}/{CAPTURE}_S1_L002_I1_001.fastq.gz", records(40, lane=3, length=8))
    # Not taken: another sample, a group without R1, a .fq name.
    write(f"{run1}/capB_S2_L001_R1_001.fastq.gz", gz(records(5)))
    write(f"{run1}/{CAPTURE}_S1_L003_R2_001.fastq.gz", gz(records(5, lane=3)))
    write(f"{run1}/{CAPTURE}_R1.fq.gz", gz(records(5)))
    # run2: a subfolder with a bgzf R1 and R2, an lz4 I1 header, and a no-lane group with R3.
    sub = os.path.join(run2, "project")
    write(f"{sub}/{CAPTURE}_S3_L004_R1_001.fastq.gz", bgzf(records(30, lane=4, flowcell="FCBBBBBXX")))
    write(f"{sub}/{CAPTURE}_S3_L004_R2_001.fastq.gz", bgzf(records(30, lane=4, flowcell="FCBBBBBXX", read=2)))
    write(f"{sub}/{CAPTURE}_S3_L004_I1_001.fastq.lz4", b"\x04\x22\x4d\x18" + b"\x00" * 20)
    write(f"{run2}/{CAPTURE}_S9_R1_001.fastq", records(10, lane=5, comment=False))
    write(f"{run2}/{CAPTURE}_S9_R2_001.fastq", b"\x00\x01binary")
    write(f"{run2}/{CAPTURE}_S9_R3_001.fastq", records(10, lane=5, read=3, comment=False))
    write(f"{run2}/{CAPTURE}_S9_I2_001.fastq", records(10, lane=5))  # not taken beside R3
    return [["Gene Expression", run1], ["Gene Expression", run2],
            ["Antibody Capture", os.path.join(root, "gone")]]


def write_metrics_count(path, reads):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Estimated Number of Cells", "Number of Reads", "Valid Barcodes"])
        writer.writerow(["1,131", f"{reads:,}", "97.4%"])


def write_metrics_multi(path, reads_by_fastq_id):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Category", "Library Type", "Grouped By", "Group Name", "Metric Name", "Metric Value"])
        writer.writerow(["Library", "Antibody Capture", "Fastq ID", "capA", "Number of reads", "1,483,440"])
        for fastq_id, reads in reads_by_fastq_id.items():
            writer.writerow(["Library", "Gene Expression", "Fastq ID", fastq_id, "Number of reads", f"{reads:,}"])
            writer.writerow(["Library", "Gene Expression", "Physical library ID", "GEX_1", "Number of reads", f"{reads:,}"])


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(root, dirs, full_count, metrics, sample_records_n=20):
    files = os.path.join(root, "out", "fastq_files.preprocessing.tsv")
    capture = os.path.join(root, "out", "captures.preprocessing.fastq.tsv")
    fq.main(dirs, metrics, files, capture, CAPTURE, sample_records_n=sample_records_n, full_count=full_count)
    assert check_qc_tables.check_files([files, capture]) == 0
    return read_tsv(files), read_tsv(capture)[0]


def test_formats_selection_and_estimates():
    with tempfile.TemporaryDirectory() as root:
        dirs = make_set(root)
        metrics = os.path.join(root, "metrics.csv")
        write_metrics_count(metrics, 130)
        rows, cap = run(root, dirs, False, metrics)
        by = {os.path.basename(r["fastq_file"]): r for r in rows}
        # Taken: 3 + 3 in run1, R1 R2 I1 in the subfolder, R1 R3 R2 (as index1) in the no-lane group.
        assert len(rows) == 12, sorted(by)
        assert "capB_S2_L001_R1_001.fastq.gz" not in by and f"{CAPTURE}_S9_I2_001.fastq" not in by
        assert by[f"{CAPTURE}_S1_L001_R1_001.fastq.gz"]["file_format"] == "gzip"
        assert by[f"{CAPTURE}_S3_L004_R1_001.fastq.gz"]["file_format"] == "bgzf"
        assert by[f"{CAPTURE}_S3_L004_R1_001.fastq.gz"]["fastq_file"] == f"project/{CAPTURE}_S3_L004_R1_001.fastq.gz"
        assert by[f"{CAPTURE}_S3_L004_R1_001.fastq.gz"]["sampled_flowcell_ids"] == "FCBBBBBXX"
        assert by[f"{CAPTURE}_S3_L004_I1_001.fastq.lz4"]["file_format"] == "lz4"
        assert by[f"{CAPTURE}_S3_L004_I1_001.fastq.lz4"]["sampled_records_status"] == "not_assessed"
        plain = by[f"{CAPTURE}_S1_L002_R1_001.fastq.gz"]
        assert plain["file_format"] == "plain" and plain["is_format_as_named"] == "false"
        assert plain["records_source"] == "size_estimate" and plain["n_records"] == "40"
        assert plain["n_sampled_records"] == "20" and plain["sampled_read_length_max"] == "28"
        assert plain["sampled_name_comment"] == "illumina"
        assert by[f"{CAPTURE}_S9_R1_001.fastq"]["sampled_name_comment"] == "none"
        assert by[f"{CAPTURE}_S1_L002_I1_001.fastq.gz"]["is_sampled_lane_as_named"] == "false"
        assert by[f"{CAPTURE}_S1_L001_R1_001.fastq.gz"]["records_source"] == "not_assessed"
        assert by[f"{CAPTURE}_S1_L001_R1_001.fastq.gz"]["n_records"] == ""
        # R3 group: R1 and R3 are the reads, R2 the first index (here a binary file Cell Ranger refuses).
        assert by[f"{CAPTURE}_S9_R3_001.fastq"]["read_role"] == "read2"
        assert by[f"{CAPTURE}_S9_R2_001.fastq"]["read_role"] == "index1"
        assert by[f"{CAPTURE}_S9_R2_001.fastq"]["file_format"] == "other"
        assert by[f"{CAPTURE}_S9_R1_001.fastq"]["file_name_lane"] == ""
        assert by[f"{CAPTURE}_S9_R1_001.fastq"]["is_sampled_lane_as_named"] == ""
        assert cap["fastq_set_status"] == "fastqs_partly_found"
        assert (cap["n_fastq_dirs"], cap["n_fastq_dirs_found"]) == ("3", "2")
        assert cap["n_fastq_files_gzip"] == "3" and cap["n_fastq_files_bgzf"] == "2"
        assert cap["n_fastq_files_plain"] == "5" and cap["n_fastq_files_lz4"] == "1"
        assert cap["n_fastq_files_other"] == "1"
        # Not as named: three plain files under .gz names; the .fastq names are plain as named,
        # and the binary file named .fastq is other.
        assert cap["n_fastq_files_format_not_as_named"] == "4"
        # Not taken: capB, the group without R1, the .fq name, I2 beside R3.
        assert cap["n_fastq_files_not_selected"] == "4"
        assert cap["n_fastq_files_lane_not_as_named"] == "1"
        assert cap["n_fastq_files_name_comment_not_illumina"] == "2"
        assert cap["fastq_sampled_flowcell_lanes"] == "FCAAAAAXX:1,FCAAAAAXX:2,FCAAAAAXX:3,FCAAAAAXX:5,FCBBBBBXX:4"
        assert cap["n_reads_gex_cellranger"] == "130" and cap["reads_gex_cellranger_status"] == "assessed"
        # The set is partly found, so no read count is given from the files.
        assert cap["n_reads_gex_fastq"] == "" and cap["reads_gex_fastq_source"] == "not_assessed"


def test_full_count_and_ratio():
    with tempfile.TemporaryDirectory() as root:
        dirs = make_set(root)[:2]
        metrics = os.path.join(root, "metrics.csv")
        write_metrics_count(metrics, 130)
        rows, cap = run(root, dirs, True, metrics)
        by = {os.path.basename(r["fastq_file"]): r for r in rows}
        assert by[f"{CAPTURE}_S1_L001_R1_001.fastq.gz"]["n_records"] == "50"
        assert by[f"{CAPTURE}_S3_L004_R2_001.fastq.gz"]["n_records"] == "30"
        assert by[f"{CAPTURE}_S1_L001_R1_001.fastq.gz"]["records_source"] == "full_count"
        assert by[f"{CAPTURE}_S3_L004_I1_001.fastq.lz4"]["records_source"] == "not_assessed"
        assert cap["fastq_set_status"] == "assessed"
        # read1 files: 50 + 40 + 30 + 10 = 130, as Cell Ranger counted.
        assert cap["n_reads_gex_fastq"] == "130" and cap["reads_gex_fastq_source"] == "full_count"
        assert cap["reads_gex_fastq_per_cellranger"] == "1"


def test_plain_only_set_gives_an_estimate():
    with tempfile.TemporaryDirectory() as root:
        folder = os.path.join(root, "plain")
        write(f"{folder}/{CAPTURE}_S1_L001_R1_001.fastq.gz", records(64, lane=1))
        write(f"{folder}/{CAPTURE}_S1_L001_R2_001.fastq.gz", records(64, lane=1, length=90, read=2))
        metrics = os.path.join(root, "metrics.csv")
        write_metrics_multi(metrics, {"capA (2)": 100, "capA (4)": 28})
        rows, cap = run(root, [["Gene Expression", folder]], False, metrics)
        assert cap["n_reads_gex_cellranger"] == "128"
        assert cap["n_reads_gex_fastq"] == "64" and cap["reads_gex_fastq_source"] == "size_estimate"
        assert cap["reads_gex_fastq_per_cellranger"] == "0.5"


def test_sample_spread_over_large_files():
    """A lane change half way through a file is seen only by a sample spread over the file."""
    with tempfile.TemporaryDirectory() as root:
        folder = os.path.join(root, "big")
        half = 12000
        r1 = records(half, lane=1) + records(half, lane=2, start=half)
        write(f"{folder}/{CAPTURE}_S1_L001_R1_001.fastq.gz", r1)
        r2 = records(2 * half, lane=1, length=150, read=2, rng=random.Random(1))
        write(f"{folder}/{CAPTURE}_S1_L001_R2_001.fastq.gz", bgzf(r2))
        # Larger than 20 reading windows of 50 records (100 KiB each), so the sample is spread.
        assert os.path.getsize(f"{folder}/{CAPTURE}_S1_L001_R2_001.fastq.gz") > 20 * 50 * 2048
        metrics = os.path.join(root, "metrics.csv")
        write_metrics_count(metrics, 2 * half)
        rows, cap = run(root, [["Gene Expression", folder]], False, metrics, sample_records_n=1000)
        by = {r["read_role"]: r for r in rows}
        r1row, r2row = by["read1"], by["read2"]
        assert r1row["records_sampled_from"] == "spread" and r1row["sampled_lanes"] == "1,2"
        assert r1row["is_sampled_lane_as_named"] == "false"
        assert r2row["file_format"] == "bgzf" and r2row["records_sampled_from"] == "spread"
        assert r2row["sampled_lanes"] == "1" and int(r2row["n_sampled_records"]) == 1000
        # Names grow by a digit part way through, so the size estimate is close, not exact.
        assert abs(int(r1row["n_records"]) / (2 * half) - 1) < 0.01
        assert cap["reads_gex_fastq_source"] == "size_estimate"
        assert abs(float(cap["reads_gex_fastq_per_cellranger"]) - 1) < 0.01
        assert cap["n_fastq_files_lane_not_as_named"] == "1"


def test_nothing_there():
    with tempfile.TemporaryDirectory() as root:
        metrics = os.path.join(root, "metrics.csv")
        with open(metrics, "w") as handle:
            handle.write("a,b\n1,2\n")
        rows, cap = run(root, [["Gene Expression", os.path.join(root, "archived")]], False, metrics)
        assert rows == []
        assert cap["fastq_set_status"] == "fastqs_not_found" and cap["n_fastq_files"] == "0"
        assert cap["reads_gex_cellranger_status"] == "unavailable_in_source_run"
        assert cap["n_reads_gex_cellranger"] == "" and cap["n_fastq_sampled_flowcell_lanes"] == "0"


def test_dangling_links_are_rows_not_a_crash():
    # The names are in the folder and the bytes are not: every file is unreadable, the folder does
    # not count as found, and with one readable folder beside it the set is partly found.
    with tempfile.TemporaryDirectory() as root:
        metrics = os.path.join(root, "metrics.csv")
        write_metrics_count(metrics, 100)
        gone = os.path.join(root, "gone")
        os.makedirs(gone)
        for read in ("R1", "R2"):
            os.symlink(os.path.join(root, "no_such_target"), os.path.join(gone, f"{CAPTURE}_S1_L001_{read}_001.fastq.gz"))
        rows, cap = run(root, [["Gene Expression", gone]], True, metrics)
        assert [r["file_format"] for r in rows] == ["unreadable", "unreadable"]
        assert all(r["n_file_bytes"] == "" and r["is_format_as_named"] == "" and r["n_records"] == "" for r in rows)
        assert cap["fastq_set_status"] == "fastqs_not_found" and cap["n_fastq_dirs_found"] == "0"
        assert cap["n_fastq_files"] == "2" and cap["n_fastq_files_other"] == "2"
        assert cap["n_fastq_files_format_not_as_named"] == "0" and cap["n_reads_gex_fastq"] == ""
        there = os.path.join(root, "there")
        os.makedirs(there)
        for read, length in (("R1", 28), ("R2", 91)):
            write(os.path.join(there, f"{CAPTURE}_S1_L001_{read}_001.fastq.gz"), gz(records(30, length=length)))
        os.symlink(os.path.join(root, "no_such_target"), os.path.join(there, f"{CAPTURE}_S1_L002_R1_001.fastq.gz"))
        os.symlink(os.path.join(root, "no_such_target"), os.path.join(there, f"{CAPTURE}_S1_L002_R2_001.fastq.gz"))
        rows, cap = run(root, [["Gene Expression", there]], True, metrics)
        assert sorted(r["file_format"] for r in rows) == ["gzip", "gzip", "unreadable", "unreadable"]
        assert cap["fastq_set_status"] == "fastqs_partly_found" and cap["n_fastq_dirs_found"] == "1"
        assert cap["n_reads_gex_fastq"] == "" and cap["reads_gex_fastq_source"] == "not_assessed"


def test_names_and_formats():
    assert fq.parse_fastq_name("s_1_S1_L001_R1_001.fastq.gz") == ("s_1", 1, 1, "R1", 1)
    assert fq.parse_fastq_name("s-1_S12_I2_002.fastq") == ("s-1", 12, None, "I2", 2)
    assert fq.parse_fastq_name("s_S1_L001_R4_001.fastq.gz") is None
    assert fq.file_format(b"\x1f\x8b\x08\x00" + b"\x00" * 14, 100) == "gzip"
    assert fq.file_format(b"@A", 2) == "empty"
    assert fq.is_format_as_named("bgzf", "gzip") and not fq.is_format_as_named("plain", "gzip")
    assert fq.parse_read_name("@ST-K00126:608:HWNLJBBXX:6:1101:8826:1279 1:N:0:N") == (
        "ST-K00126", "608", "HWNLJBBXX", "6")
    assert fq.parse_read_name("@SRR123.1 1 length=28") is None


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for test in tests:
        test()
        print(f"ok {test.__name__}")
    print(f"{len(tests)} tests passed")
