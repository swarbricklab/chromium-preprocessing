"""Tests of the run-split accumulator of the BAM pass (workflow/scripts/qc_bam_run_split.py).

Made-up records (no BAM) on three read groups: two Gene Expression flow cells and an antibody
library on a third. The tests check the counts per flow cell and per barcode, a merge of chunk results
in every order, the status of a capture on one flow cell, and that such a capture's records need no
read group decoded. The last test runs the whole pass with both accumulators on a small BAM (pysam).
Run with pytest, or as a script: `python .tests/unit/test_qc_bam_run_split.py`. Needs numpy, pandas
and, for the last test, pysam.
"""

import itertools
import os
import sys
import tempfile

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "workflow", "scripts")))
sys.path.insert(0, HERE)

import check_qc_tables  # noqa: E402
import qc_bam_pass as bp  # noqa: E402
import qc_bam_run_split as rs  # noqa: E402
from qc_io import read_dictionary  # noqa: E402
from test_qc_bam_pass import M, Record, _write_bam  # noqa: E402

GEX1 = "capA:0:1:FC1:1"
GEX2 = "capA:0:1:FC3:2"
ADT = "capA:1:1:FC2:1"
LIBRARY_INFO = (
    '@CO\tlibrary_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}\n'
    '@CO\tlibrary_info:{"library_id":1,"library_type":"Antibody Capture","gem_group":1}\n'
)


def header_text(groups):
    return (
        "@HD\tVN:1.4\tSO:coordinate\n@SQ\tSN:chr1\tLN:10000\n"
        + "".join(f"@RG\tID:{g}\tSM:capA\n" for g in groups)
        + LIBRARY_INFO
    )


def layout(groups=(GEX1, GEX2, ADT), chr1=6, unplaced=2):
    return bp.layout_from_headers(
        [("assigned", "x/assigned_alignments.bam", header_text(groups), [("chr1", chr1)], unplaced)]
    )


def mapped(barcode, group, xf):
    tags = dict(HI=1, NH=1, nM=0, RG=group, xf=xf)
    if barcode:
        tags["CB"] = barcode
    return Record(0, 91, [(M, 91)], **tags)


# Barcode A: two confidently mapped reads on FC1 and one on FC3; barcode B: one on FC3 and one on
# FC1 that is mapped but not confidently (xf 0). A read without a barcode, an unmapped read and an
# antibody read complete the capture.
RECORDS = {
    "chr1": [
        mapped("A", GEX1, 1), mapped("A", GEX1, 25), mapped("A", GEX2, 1),
        mapped("B", GEX2, 1), mapped("B", GEX1, 0), mapped(None, GEX1, 1),
    ],
    "*": [
        Record(4, CB="A", HI=0, NH=0, RG=GEX2),
        Record(4, CB="C", HI=0, NH=0, RG=ADT),
    ],
}


def run(lay, records=RECORDS, order=None, min_reads=1):
    acc = rs.Accumulator({}, {}, lay)
    chunks = {c.contig: c for c in bp.plan_chunks(lay)}
    results = {k: bp.read_records(records[k], chunks[k], lay, [acc]) for k in chunks}
    reads = bp.MergedCounts(1)
    merged = acc.empty()
    for k in order or list(results):
        (core, barcode_reads), states = results[k]
        reads.add(barcode_reads)
        merged = acc.merge(merged, states[0])
    series = pd.Series(reads.array()[:, 0], index=pd.Index(reads.keys(), dtype=object))
    floor = pd.Index(sorted(series.index[series >= min_reads]), dtype=object)
    return acc, merged, bp.Context("capA", "assessed", lay, min_reads, series, floor)


def write(acc, merged, context, folder):
    paths = {rs.FLOWCELLS: os.path.join(folder, "flowcells.preprocessing.run_split.tsv"),
             rs.DROPLETS: os.path.join(folder, "droplets.preprocessing.run_split.tsv.gz")}
    acc.write(merged, context, paths, read_dictionary())
    assert check_qc_tables.check_files(list(paths.values())) == 0
    return [pd.read_csv(paths[t], sep="\t", dtype=str, keep_default_na=False) for t in (rs.FLOWCELLS, rs.DROPLETS)], paths


def test_two_flowcells():
    acc, merged, context = run(layout())
    with tempfile.TemporaryDirectory() as tmp:
        (flowcells, droplets), _ = write(acc, merged, context, tmp)
    rows = {(r.flowcell_id, r.library_type): r for r in flowcells.itertuples(index=False)}
    assert set(rows) == {("FC1", "Gene Expression"), ("FC3", "Gene Expression"), ("FC2", "Antibody Capture")}
    fc1, fc3, adt = rows[("FC1", "Gene Expression")], rows[("FC3", "Gene Expression")], rows[("FC2", "Antibody Capture")]
    # FC1: four records (A, A, B, no barcode); three with a barcode; four mapped; three confidently
    # mapped, two of them with a barcode.
    assert (fc1.n_flowcell_records, fc1.n_flowcell_reads, fc1.n_flowcell_reads_with_barcode,
            fc1.n_flowcell_reads_mapped, fc1.n_flowcell_reads_confidently_mapped,
            fc1.n_flowcell_reads_confidently_mapped_with_barcode) == ("4", "4", "3", "4", "3", "2")
    # FC3: A and B mapped and confident, and A's unmapped read.
    assert (fc3.n_flowcell_records, fc3.n_flowcell_reads_with_barcode, fc3.n_flowcell_reads_mapped,
            fc3.n_flowcell_reads_confidently_mapped_with_barcode) == ("3", "3", "2", "2")
    assert fc1.share_capture_reads_confidently_mapped_from_flowcell == "0.5"
    assert fc1.run_split_status == "assessed" and adt.run_split_status == "not_assessed"
    assert (adt.n_flowcell_records, adt.n_flowcell_reads, adt.n_flowcell_reads_with_barcode,
            adt.n_flowcell_reads_confidently_mapped) == ("1", "1", "", "")
    got = {(r.barcode, r.flowcell_id): (r.n_bam_reads_confidently_mapped_on_flowcell,
                                        r.n_bam_reads_confidently_mapped,
                                        r.share_bam_reads_confidently_mapped_from_flowcell)
           for r in droplets.itertuples(index=False)}
    assert got == {
        ("A", "FC1"): ("2", "3", "0.666667"), ("A", "FC3"): ("1", "3", "0.333333"),
        ("B", "FC1"): ("0", "1", "0"), ("B", "FC3"): ("1", "1", "1"),
    }, got


def test_merge_in_any_order_gives_the_same_bytes():
    contents = set()
    with tempfile.TemporaryDirectory() as tmp:
        for k, order in enumerate(itertools.permutations(["chr1", "*"])):
            acc, merged, context = run(layout(), order=list(order))
            _, paths = write(acc, merged, context, os.path.join(tmp, str(k)))
            contents.add(tuple(open(p, "rb").read() for p in paths.values()))
    assert len(contents) == 1


def test_one_flowcell():
    lanes = ("capA:0:1:FC1:1", "capA:0:1:FC1:2")
    # No record carries an RG tag: with one flow cell and Gene Expression only, none is decoded.
    records = {"chr1": [Record(0, 91, [(M, 91)], CB="A", HI=1, NH=1, nM=0, xf=1)] * 3,
               "*": [Record(4, CB="A", HI=0, NH=0)]}
    acc, merged, context = run(layout(lanes, chr1=3, unplaced=1), records=records)
    with tempfile.TemporaryDirectory() as tmp:
        (flowcells, droplets), _ = write(acc, merged, context, tmp)
    assert len(droplets) == 0
    row = flowcells.iloc[0]
    assert len(flowcells) == 1 and row.flowcell_id == "FC1" and row.run_split_status == "precondition_not_met"
    assert (row.n_flowcell_records, row.n_flowcell_reads_mapped, row.n_flowcell_reads_confidently_mapped,
            row.share_capture_reads_confidently_mapped_from_flowcell) == ("4", "3", "", "")


def test_whole_pass_with_both_accumulators():
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the whole-pass test is skipped")
        return
    header = {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 10000}, {"SN": "chr19", "LN": 10000}],
        "RG": [{"ID": g, "SM": "capA"} for g in (GEX1, GEX2, ADT)],
        "CO": [line.split("\t", 1)[1] for line in LIBRARY_INFO.strip().split("\n")],
    }
    records = [
        ("r1", "chr1", 100, 0, [(M, 91)], dict(NH=1, HI=1, nM=0, xf=25, CB="AAAC-1", RG=GEX1)),
        ("r2", "chr19", 200, 0, [(M, 91)], dict(NH=1, HI=1, nM=2, xf=1, CB="AAAC-1", RG=GEX2)),
        ("r3", "chr1", 300, 0, [(M, 91)], dict(NH=1, HI=1, nM=0, xf=0, CB="AAAC-1", RG=GEX2)),
        ("r4", None, 0, 4, None, dict(NH=0, HI=0, xf=0, CB="AAAC-1", RG=ADT)),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, records, header)
        names = ["captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.mismatches.tsv.gz",
                 "flowcells.preprocessing.run_split.tsv", "droplets.preprocessing.run_split.tsv.gz"]
        specs = [{"name": "mismatches", "settings": {}}, {"name": "run_split", "settings": {}}]
        contents = []
        for processes in (1, 2):
            outputs = [os.path.join(tmp, str(processes), n) for n in names]
            bp.main([bam], outputs, "capA", specs, min_reads=1, processes=processes)
            assert check_qc_tables.check_files(outputs) == 0
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0] == contents[1]
        split = pd.read_csv(outputs[3], sep="\t", dtype=str, keep_default_na=False)
        assert list(zip(split.flowcell_id, split.n_bam_reads_confidently_mapped_on_flowcell)) == [("FC1", "1"), ("FC3", "1")]
        flowcells = pd.read_csv(outputs[2], sep="\t", dtype=str, keep_default_na=False)
        assert list(flowcells.n_flowcell_records) == ["1", "1", "2"]  # FC1, FC2 (antibody), FC3


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
