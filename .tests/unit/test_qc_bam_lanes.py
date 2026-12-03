"""Tests of the lanes accumulator of the BAM pass (workflow/scripts/qc_bam_lanes.py).

Made-up records (no BAM) whose read names give the lanes, on a read group that names one flow cell and
lane: the lane of a name, the counts per lane and library type, the reads whose read group names
another lane, each barcode's leading lane with ties to the lowest lane, a merge of chunk results in
every order, the statuses of a capture on one lane, without a lane in any name and without a BAM, and
the worked example of a barcode whose 40 reads sit on one of eight even lanes. The last test writes a
small BAM whose read names and read groups disagree and runs the whole pass.
Run with pytest, or as a script: `python .tests/unit/test_qc_bam_lanes.py`. Needs numpy, pandas and,
for the last test, pysam.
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
import qc_bam_lanes as la  # noqa: E402
import qc_bam_pass as bp  # noqa: E402
from qc_io import read_dictionary  # noqa: E402
from test_qc_bam_pass import M, _write_bam  # noqa: E402
from test_qc_bam_read_classes import ADT, GEX, HEADER, Read  # noqa: E402

DICTIONARY = read_dictionary()


def name(flowcell, lane, i=1):
    return f"A00152:42:{flowcell}:{lane}:1101:{1000 + i}:{2000 + i}"


def read(barcode, flowcell, lane, xf=1, group=GEX, flag=0, i=1, start=100):
    tags = dict(RG=group, xf=xf, HI=1, NH=1)
    if barcode:
        tags["CB"] = barcode
    return Read(flag, start, name=name(flowcell, lane, i) if flowcell else f"read{i}", **tags)


def layout(chr1, unplaced=0):
    return bp.layout_from_headers(
        [("assigned", "x/assigned_alignments.bam", HEADER, [("chr1", chr1), ("chrM", 0)], unplaced)]
    )


# The read group says FC1 lane 1 for every Gene Expression read. By their names: barcode A has three
# confidently mapped reads on FC1 lane 2 and one on FC1 lane 1; B one on FC1 lane 1 and one on FC2
# lane 1 (a tie: the lowest lane leads); C one read on lane 2 that is not confidently mapped (xf 0); a
# read without a barcode on lane 1; a read whose name gives no lane; an unmapped read of A on lane 2;
# an antibody read and a secondary record on lane 1.
def records():
    return {
        "chr1": [
            read("A", "FC1", 2, i=1), read("A", "FC1", 2, i=2), read("A", "FC1", 2, i=3), read("A", "FC1", 1, i=4),
            read("B", "FC1", 1, i=5), read("B", "FC2", 1, i=6), read("C", "FC1", 2, xf=0, i=7),
            read(None, "FC1", 1, i=8), read("A", None, None, i=9), read("A", "FC1", 1, group=ADT, i=10),
            read("A", "FC1", 1, flag=256, i=11),
        ],
        "*": [read("A", "FC1", 2, flag=4, xf=0, i=12)],
    }


def run(lay, recs=None, order=None, min_reads=1, status="assessed"):
    recs = recs or records()
    acc = la.Accumulator({}, {}, lay)
    chunks = {c.contig: c for c in bp.plan_chunks(lay)}
    results = {k: bp.read_records(recs[k], chunks[k], lay, [acc]) for k in chunks if k in recs}
    reads = bp.MergedCounts(1)
    merged = acc.empty()
    for k in order or list(results):
        (core, barcode_reads), states = results[k]
        reads.add(barcode_reads)
        merged = acc.merge(merged, states[0])
    series = pd.Series(reads.array()[:, 0], index=pd.Index(reads.keys(), dtype=object))
    floor = pd.Index(sorted(series.index[series >= min_reads]), dtype=object)
    return acc, merged, bp.Context("capA", status, lay, min_reads, series, floor)


def write(acc, merged, context, folder):
    paths = {t: os.path.join(folder, t + (".tsv.gz" if t.startswith("droplets") else ".tsv")) for t in acc.tables}
    acc.write(merged, context, paths, DICTIONARY)
    assert check_qc_tables.check_files(list(paths.values())) == 0
    return {t: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False) for t, p in paths.items()}


def test_lane_of_a_read_name():
    assert la.name_lane("A00152:42:HXXXDSXX:3:1101:1000:2000") == ("HXXXDSXX", "3")
    assert la.name_lane("LH00196:7:22F52JLT3:8:1101:10:20") == ("22F52JLT3", "8")
    assert la.name_lane("HXXXDSXX:3:1101:1000:2000") is None  # five fields
    assert la.name_lane("A:1:FC:X:1101:1:2") is None  # a lane that is not a number
    assert la.name_lane("SRR123.1") is None
    assert sorted([("FC2", "1"), ("FC1", "10"), ("FC1", "2")], key=la.lane_order) == [("FC1", "2"), ("FC1", "10"), ("FC2", "1")]


def test_counts_per_lane_and_barcode():
    lay = layout(11, 1)
    acc, merged, ctx = run(lay)
    with tempfile.TemporaryDirectory() as tmp:
        tables = write(acc, merged, ctx, tmp)
    lanes = tables[la.LANES].set_index(["flowcell_id", "lane", "library_type"])
    gex = "Gene Expression"
    assert lanes.loc[("FC1", "2", gex), "n_lane_reads"] == "5"  # A three and its unmapped read, C one
    assert lanes.loc[("FC1", "2", gex), "n_lane_reads_confidently_mapped_with_barcode"] == "3"
    assert lanes.loc[("FC1", "1", gex), "n_lane_reads"] == "3"  # A, B, the read without a barcode
    assert lanes.loc[("FC1", "1", gex), "n_lane_reads_with_barcode"] == "2"
    assert lanes.loc[("FC1", "1", gex), "n_lane_reads_confidently_mapped"] == "3"
    assert lanes.loc[("FC1", "1", gex), "n_lane_reads_read_group_differs"] == "0"
    assert lanes.loc[("FC1", "2", gex), "n_lane_reads_read_group_differs"] == "5"
    assert lanes.loc[("FC2", "1", gex), "n_lane_reads_read_group_differs"] == "1"
    shares = lanes.share_capture_reads_confidently_mapped_from_lane
    assert [shares.loc[("FC1", "1", gex)], shares.loc[("FC1", "2", gex)], shares.loc[("FC2", "1", gex)]] == ["0.333333", "0.5", "0.166667"]
    antibody = lanes.loc[("FC1", "1", "Antibody Capture")]
    assert antibody.n_lane_reads == "1" and antibody.n_lane_reads_with_barcode == "" and antibody.lane_counts_status == "not_assessed"
    capture = tables[la.CAPTURES].iloc[0]
    assert capture.lane_split_status == "assessed"
    assert (capture.n_lane_split_gene_expression_lanes, capture.n_lane_split_gene_expression_flowcells) == ("3", "2")
    assert capture.n_lane_split_reads_without_lane == "1"
    assert capture.n_lane_split_reads_read_group_differs == "6"
    droplets = tables[la.DROPLETS].set_index("barcode")
    a, b, c = droplets.loc["A"], droplets.loc["B"], droplets.loc["C"]
    assert (a.n_lane_split_reads_confidently_mapped, a.n_lane_split_lanes_with_reads) == ("4", "2")
    assert (a.lane_split_leading_flowcell_id, a.lane_split_leading_lane, a.n_lane_split_reads_on_leading_lane) == ("FC1", "2", "3")
    assert (b.lane_split_leading_flowcell_id, b.lane_split_leading_lane, b.n_lane_split_reads_on_leading_lane) == ("FC1", "1", "1")
    assert (c.n_lane_split_reads_confidently_mapped, c.lane_split_leading_status, c.lane_split_leading_lane) == ("0", "no_coverage", "")


def test_merge_in_any_order_gives_the_same_tables():
    lay = layout(11, 1)
    contents = set()
    for order in itertools.permutations(["chr1", "*"]):
        acc, merged, ctx = run(lay, order=list(order))
        with tempfile.TemporaryDirectory() as tmp:
            tables = write(acc, merged, ctx, tmp)
            contents.add(tuple(df.to_csv(sep="\t", index=False) for df in tables.values()))
    assert len(contents) == 1


def test_one_lane_no_lane_and_no_bam():
    lay = layout(2)
    acc, merged, ctx = run(lay, {"chr1": [read("A", "FC1", 1, i=1), read("A", "FC1", 1, i=2)]})
    with tempfile.TemporaryDirectory() as tmp:
        tables = write(acc, merged, ctx, tmp)
    assert tables[la.CAPTURES].lane_split_status.tolist() == ["precondition_not_met"]
    assert len(tables[la.DROPLETS]) == 0 and len(tables[la.LANES]) == 1
    acc, merged, ctx = run(lay, {"chr1": [read("A", None, None, i=1), read("A", None, None, i=2)]})
    with tempfile.TemporaryDirectory() as tmp:
        tables = write(acc, merged, ctx, tmp)
    capture = tables[la.CAPTURES].iloc[0]
    assert (capture.lane_split_status, capture.n_lane_split_reads_without_lane) == ("not_assessed", "2")
    assert len(tables[la.LANES]) == 0
    empty = bp.Layout([], {})
    acc = la.Accumulator({}, {}, empty)
    ctx = bp.Context("capA", "bam_not_produced", empty, 1, pd.Series([], dtype="int64"), pd.Index([], dtype=object))
    with tempfile.TemporaryDirectory() as tmp:
        tables = write(acc, acc.empty(), ctx, tmp)
    capture = tables[la.CAPTURES].iloc[0]
    assert capture.lane_split_status == "bam_not_produced" and capture.n_lane_split_gene_expression_lanes == ""


def test_worked_example_forty_reads_on_one_of_eight_even_lanes():
    # Eight lanes of FC1 with 40 confidently mapped reads each: barcode X holds lane 3's, and each other
    # lane's belong to a barcode of its own.
    recs = []
    for lane in range(1, 9):
        barcode = "X" if lane == 3 else f"Y{lane}"
        recs += [read(barcode, "FC1", lane, i=lane * 100 + k) for k in range(40)]
    lay = layout(len(recs))
    acc, merged, ctx = run(lay, {"chr1": recs})
    with tempfile.TemporaryDirectory() as tmp:
        tables = write(acc, merged, ctx, tmp)
    x = tables[la.DROPLETS].set_index("barcode").loc["X"]
    assert (x.n_lane_split_reads_confidently_mapped, x.n_lane_split_lanes_with_reads) == ("40", "1")
    assert (x.lane_split_leading_lane, x.n_lane_split_reads_on_leading_lane) == ("3", "40")
    lanes = tables[la.LANES].set_index("lane")
    assert lanes.loc["3", "share_capture_reads_confidently_mapped_from_lane"] == "0.125"


def test_whole_pass_on_a_bam_whose_names_and_read_groups_disagree():
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the whole-pass test is skipped")
        return
    header = {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 100000}],
        "RG": [{"ID": GEX, "SM": "capA"}],
        "CO": ['library_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}'],
    }
    tags = dict(NH=1, HI=1, nM=0, xf=25, CB="AAAC-1", RG=GEX)
    # The read group names FC1 lane 1; the names put three reads on FC9 lane 2 and one on FC9 lane 4.
    records = [
        (name("FC9", 2, 1), "chr1", 100, 0, [(M, 91)], dict(tags)),
        (name("FC9", 2, 2), "chr1", 200, 0, [(M, 91)], dict(tags)),
        (name("FC9", 4, 3), "chr1", 300, 0, [(M, 91)], dict(tags)),
        (name("FC9", 2, 4), "chr1", 400, 0, [(M, 91)], dict(tags, CB="CCCG-1")),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, records, header)
        names = ["captures.preprocessing.bam_pass.tsv", "lanes.preprocessing.tsv",
                 "captures.preprocessing.lanes.tsv", "droplets.preprocessing.lanes.tsv.gz"]
        contents = []
        for processes in (1, 2):
            outputs = [os.path.join(tmp, str(processes), n) for n in names]
            bp.main([bam], outputs, "capA", [{"name": "lanes", "settings": {}}], min_reads=1, processes=processes)
            assert check_qc_tables.check_files(outputs) == 0
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0] == contents[1]
        lanes = pd.read_csv(outputs[1], sep="\t", dtype=str, keep_default_na=False)
        assert list(zip(lanes.flowcell_id, lanes.lane, lanes.n_lane_reads)) == [("FC9", "2", "3"), ("FC9", "4", "1")]
        assert list(lanes.n_lane_reads_read_group_differs) == ["3", "1"]
        capture = pd.read_csv(outputs[2], sep="\t", dtype=str, keep_default_na=False).iloc[0]
        assert (capture.lane_split_status, capture.n_lane_split_reads_read_group_differs) == ("assessed", "4")
        droplets = pd.read_csv(outputs[3], sep="\t", dtype=str, keep_default_na=False).set_index("barcode")
        assert droplets.loc["AAAC-1", "lane_split_leading_lane"] == "2"
        assert droplets.loc["AAAC-1", "n_lane_split_reads_on_leading_lane"] == "2"
        assert droplets.loc["AAAC-1", "n_lane_split_lanes_with_reads"] == "2"


if __name__ == "__main__":
    tests = [(name_, f) for name_, f in sorted(globals().items()) if name_.startswith("test_")]
    for name_, test in tests:
        test()
        print(f"ok   {name_}")
    print(f"{len(tests)} tests passed")
