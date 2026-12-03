"""Tests of the BAM pass (workflow/scripts/qc_bam_pass.py) and its mismatch accumulator
(workflow/scripts/qc_bam_mismatches.py).

The first tests feed made-up records (objects with a flag, tags, a CIGAR and an aligned length) to the
engine, so they need no BAM: what one record decodes to, the counts of a chunk, a merge of chunk
results in every order, a chunk that reads another number of records than its index, and the process
runner when a process raises or is killed. The last tests write two small coordinate-sorted BAMs
through pysam and run the whole pass with one and with three processes.
Run with pytest, or as a script: `python .tests/unit/test_qc_bam_pass.py`. Needs numpy, pandas and,
for the last tests, pysam.
"""

import gzip
import io
import itertools
import multiprocessing
import os
import signal
import sys
import tempfile
import time

import pandas as pd

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_bam_mismatches as mismatches  # noqa: E402
import qc_bam_pass as bp  # noqa: E402
from qc_io import read_dictionary  # noqa: E402

GEX = "capA:0:1:FC1:1"
ADT = "capA:1:1:FC2:1"
HEADER_TEXT = (
    "@HD\tVN:1.4\tSO:coordinate\n"
    "@SQ\tSN:chr1\tLN:10000\n"
    "@SQ\tSN:chr19\tLN:10000\n"
    f"@RG\tID:{GEX}\tSM:capA\n"
    f"@RG\tID:{ADT}\tSM:capA\n"
    '@CO\tlibrary_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}\n'
    '@CO\tlibrary_info:{"library_id":1,"library_type":"Antibody Capture","gem_group":1}\n'
)
M, S = 0, 4  # CIGAR operations: match, soft clip


class Record:
    """A stand-in for a pysam record: the attributes ReadView reads."""

    def __init__(self, flag=0, aligned=0, cigar=None, **tags):
        self.flag = flag
        self.query_alignment_length = aligned
        self.cigartuples = cigar
        self.tags = tags

    def get_tag(self, name):
        return self.tags[name]

    def has_tag(self, name):
        return name in self.tags

    def get_tags(self):
        return list(self.tags.items())


def layout():
    contigs = [("chr1", 5), ("chr19", 2)]
    return bp.layout_from_headers([("assigned", "x/assigned_alignments.bam", HEADER_TEXT, contigs, 3)])


# Ten records over three chunks. Barcode A: reads 1, 2, 6, 8 (record 3 is a secondary alignment of
# read 2, as a BAM that writes them flags it; Cell Ranger 9.0.1 writes none); barcode B: reads 5 and
# 7; record 9 is an antibody read; records 4 and 10 have no barcode.
CHUNK_RECORDS = {
    "chr1": [
        Record(0, 91, [(M, 91)], CB="A", HI=1, NH=1, nM=1, RG=GEX),
        Record(0, 89, [(S, 2), (M, 89)], CB="A", HI=1, NH=2, nM=2, RG=GEX),
        Record(256, 91, [(M, 91)], CB="A", HI=2, NH=2, nM=0, RG=GEX),
        Record(0, 91, [(M, 91)], HI=1, NH=1, nM=0, RG=GEX),
        # Reverse strand: the read's 5' end is the CIGAR's right end, where the oligo was trimmed.
        Record(16, 61, [(M, 61), (S, 30)], CB="B", HI=1, NH=1, nM=0, RG=GEX, ts=30),
    ],
    "chr19": [
        Record(0, 80, [(M, 80), (S, 11)], CB="A", HI=1, NH=1, nM=3, RG=GEX, pa=10),
        Record(0, 91, [(M, 91)], CB="B", HI=1, NH=1, nM=0, RG=GEX),
    ],
    "*": [
        Record(4, CB="A", HI=0, NH=0, RG=GEX),
        Record(4, CB="C", HI=0, NH=0, RG=ADT),
        Record(4, HI=0, NH=0, RG=GEX),
    ],
}


def chunks(lay):
    return {c.contig: c for c in bp.plan_chunks(lay)}


def accumulator(lay, contigs=("chr19",)):
    return mismatches.Accumulator({"contigs": list(contigs)}, {}, lay)


def chunk_results(lay, acc):
    out = {}
    for contig, chunk in chunks(lay).items():
        out[contig] = bp.read_records(CHUNK_RECORDS[contig], chunk, lay, [acc])
    return out


def test_layout_and_chunks():
    lay = layout()
    assert lay.gene_expression_groups == {GEX}
    assert not lay.all_gene_expression
    assert lay.gene_expression_flowcells == ["FC1"]
    planned = bp.plan_chunks(lay)
    assert [(c.contig, c.index_records, c.rank) for c in planned] == [
        ("chr1", 5, 0), ("chr19", 2, 1), ("*", 3, 2)
    ]
    # A contig the index counts no record on is not a chunk. The unplaced chunk is always planned,
    # so unplaced reads that an index does not count stop the pass at the count check.
    empty = bp.layout_from_headers([("assigned", "a.bam", HEADER_TEXT, [("chr1", 4), ("chr19", 0)], 0)])
    planned = bp.plan_chunks(empty)
    assert [(c.contig, c.index_records) for c in planned] == [("chr1", 4), ("*", 0)]
    try:
        bp.read_records(CHUNK_RECORDS["*"], planned[1], empty, [])
    except bp.ChunkCountMismatch:
        pass
    else:
        raise AssertionError("unplaced reads the index does not count must stop the pass")


def test_read_view():
    lay = layout()
    chunk = chunks(lay)["chr1"]
    second = bp.ReadView(CHUNK_RECORDS["chr1"][2], chunk, lay)
    assert second.is_read is False and second.hit_index == 2 and second.barcode == "A"
    # A read STAR aligned to several places, written once with the hit index of the alignment kept.
    kept = bp.ReadView(Record(0, 91, [(M, 91)], CB="A", HI=2, NH=3, RG=GEX), chunk, lay)
    assert kept.is_read is True
    assert second.is_gene_expression and second.flowcell == "FC1" and second.library_type == "Gene Expression"
    reverse = bp.ReadView(CHUNK_RECORDS["chr1"][4], chunk, lay)
    assert reverse.soft_clips == (30, 0) and reverse.trimmed_bases == (30, 0)
    forward = bp.ReadView(CHUNK_RECORDS["chr19"][0], chunk, lay)
    assert forward.soft_clips == (0, 11) and forward.trimmed_bases == (0, 10)
    unmapped = bp.ReadView(CHUNK_RECORDS["*"][1], chunk, lay)
    assert unmapped.is_unmapped and unmapped.is_read and not unmapped.is_gene_expression
    assert second.extra_flags == 0 and bp.ReadView(Record(0, xf=25), chunk, lay).extra_flags == 25
    no_barcode = bp.ReadView(CHUNK_RECORDS["chr1"][3], chunk, lay)
    assert no_barcode.barcode is None and no_barcode.tag("XX", "none") == "none"
    # A value is decoded once: a changed tag after the first read is not seen.
    record = Record(0, 91, [(M, 91)], CB="Z", HI=1, RG=GEX)
    view = bp.ReadView(record, chunk, lay)
    assert view.barcode == "Z"
    record.tags["CB"] = "Y"
    assert view.barcode == "Z"


def test_core_and_mismatch_counts():
    lay = layout()
    acc = accumulator(lay)
    results = chunk_results(lay, acc)
    total = {k: sum(r[0][0][k] for r in results.values()) for k in bp.CORE_COUNTS}
    assert total == {
        "records": 10, "reads": 9, "records_gene_expression": 9, "reads_gene_expression": 8,
        "reads_gene_expression_without_barcode": 2,
        # No barcode list given (Layout.barcode_list None): nothing is counted outside one.
        "reads_gene_expression_barcode_not_in_list": 0,
    }, total
    merged = acc.empty()
    for r in results.values():
        merged = acc.merge(merged, r[1][0])
    counts = dict(zip(merged.keys(), (tuple(int(x) for x in row) for row in merged.array())))
    #                (unmapped, records, nM, aligned, clipped, trimmed, screen: records, nM, aligned, clipped)
    assert counts["A"] == (1, 3, 6, 260, 13, 10, 1, 3, 80, 11), counts
    assert counts["B"] == (0, 2, 0, 152, 30, 30, 1, 0, 91, 0), counts
    assert "C" not in counts  # an antibody read is not counted


def _write_tables(lay, acc, results, order, folder, min_reads=2, processes_label=""):
    dictionary = read_dictionary()
    reads = bp.MergedCounts(1)
    merged = acc.empty()
    for contig in order:
        (core, barcode_reads), states = results[contig]
        reads.add(barcode_reads)
        merged = acc.merge(merged, states[0])
    series = pd.Series(reads.array()[:, 0], index=pd.Index(reads.keys(), dtype=object))
    floor = pd.Index(sorted(series.index[series >= min_reads]), dtype=object)
    context = bp.Context("capA", "assessed", lay, min_reads, series, floor)
    path = os.path.join(folder, f"run{processes_label}", "droplets.preprocessing.mismatches.tsv.gz")
    acc.write(merged, context, {mismatches.TABLE: path}, dictionary)
    return path


def test_merge_in_any_order_gives_the_same_bytes():
    lay = layout()
    acc = accumulator(lay)
    results = chunk_results(lay, acc)
    with tempfile.TemporaryDirectory() as tmp:
        contents = set()
        for k, order in enumerate(itertools.permutations(results)):
            path = _write_tables(lay, acc, results, order, tmp, processes_label=str(k))
            assert check_qc_tables.check_files([path]) == 0
            with open(path, "rb") as handle:
                contents.add(handle.read())
        assert len(contents) == 1
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    assert list(table["barcode"]) == ["A", "B"]
    a = table.iloc[0]
    assert a["n_bam_reads_gene_expression"] == "4" and a["n_bam_reads_unmapped"] == "1"
    assert a["share_bam_reads_unmapped"] == "0.25"
    assert a["mismatches_per_100_bases"] == "2.30769"
    assert a["mismatches_per_100_bases_screen"] == "3.75"
    assert a["n_soft_clipped_bases_trimmed"] == "10" and a["mismatch_screen_status"] == "assessed"


def test_floor_and_screen_status():
    lay = layout()
    with tempfile.TemporaryDirectory() as tmp:
        acc = accumulator(lay)
        results = chunk_results(lay, acc)
        path = _write_tables(lay, acc, results, list(results), tmp, min_reads=3)
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        assert list(table["barcode"]) == ["A"]
        # A screen contig absent from the header: the screen columns are empty, not zero.
        acc = accumulator(lay, contigs=("chr22",))
        results = chunk_results(lay, acc)
        path = _write_tables(lay, acc, results, list(results), tmp, min_reads=2, processes_label="x")
        assert check_qc_tables.check_files([path]) == 0
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        assert set(table["mismatch_screen_status"]) == {"not_assessed"}
        assert set(table["n_mismatches_screen"]) == {""} and set(table["n_mismatches"]) == {"6", "0"}
        # A barcode with no aligned base on the screen contig: no_coverage and an empty rate.
        lay2 = layout()
        acc = accumulator(lay2)
        results = chunk_results(lay2, acc)
        results["chr19"] = bp.read_records(
            [CHUNK_RECORDS["chr19"][0], Record(0, 91, [(M, 91)], CB="A", HI=1, NH=1, nM=0, RG=GEX)],
            chunks(lay2)["chr19"], lay2, [acc],
        )
        path = _write_tables(lay2, acc, results, list(results), tmp, min_reads=1, processes_label="y")
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).set_index("barcode")
        assert table.loc["B", "mismatch_screen_status"] == "no_coverage"
        assert table.loc["B", "mismatches_per_100_bases_screen"] == ""
        assert table.loc["B", "n_bam_reads_mapped_screen"] == "0"


def test_chunk_that_disagrees_with_its_index_stops():
    lay = layout()
    chunk = chunks(lay)["chr19"]._replace(index_records=3)
    try:
        bp.read_records(CHUNK_RECORDS["chr19"], chunk, lay, [accumulator(lay)])
    except bp.ChunkCountMismatch as err:
        assert "read 2 records, the BAM index counts 3" in str(err)
    else:
        raise AssertionError("a chunk that disagrees with its index was accepted")


def _work(item):
    if item == "die":
        os.kill(os.getpid(), signal.SIGKILL)
    if item == "raise":
        raise ValueError("this chunk cannot be read")
    if item == "sleep":
        time.sleep(60)
    return item * 2


def test_run_chunks_returns_every_result():
    seen = {}
    bp.run_chunks([1, 2, 3, 4, 5], _work, 2, lambda i, r: seen.__setitem__(i, r), order=[4, 3, 2, 1, 0])
    assert seen == {0: 2, 1: 4, 2: 6, 3: 8, 4: 10}
    assert not multiprocessing.active_children()


def test_a_killed_process_ends_the_run_at_once():
    for failing, words in (("die", "exit code -9"), ("raise", "this chunk cannot be read")):
        started = time.monotonic()
        try:
            bp.run_chunks(["sleep", failing, 3], _work, 2, lambda i, r: None)
        except bp.WorkerFailed as err:
            assert words in str(err), err
        else:
            raise AssertionError(f"a chunk that {failing}s did not end the run")
        # The sleeping process was killed, not waited for.
        assert time.monotonic() - started < 20
        assert not multiprocessing.active_children()


def test_output_paths_match_the_accumulators():
    lay = layout()
    acc = accumulator(lay)
    dictionary = read_dictionary()
    good = ["a/captures.preprocessing.bam_pass.tsv", "a/droplets.preprocessing.mismatches.tsv.gz"]
    assert set(bp.output_paths(good, [acc], dictionary)) == {bp.CAPTURE, mismatches.TABLE}
    for outputs in (good[:1], good + ["a/droplets.preprocessing.tsv.gz"]):
        try:
            bp.output_paths(outputs, [acc], dictionary)
        except ValueError as err:
            assert "do not match" in str(err)
        else:
            raise AssertionError(f"outputs {outputs} were accepted")


def test_no_bam():
    with tempfile.TemporaryDirectory() as tmp:
        outputs = [os.path.join(tmp, f) for f in ("captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.mismatches.tsv.gz")]
        bp.main([], outputs, "capA", [{"name": "mismatches", "settings": {}}])
        assert check_qc_tables.check_files(outputs) == 0
        row = pd.read_csv(outputs[0], sep="\t", dtype=str, keep_default_na=False).iloc[0]
        assert row["bam_pass_status"] == "bam_not_produced" and row["n_bam_pass_bams"] == "0"
        assert row["n_bam_pass_records"] == ""
        assert pd.read_csv(outputs[1], sep="\t").empty


# --- the whole pass on small BAMs (pysam) -------------------------------------------------------


def _write_bam(path, records, header):
    import pysam

    unsorted = path + ".unsorted.bam"
    with pysam.AlignmentFile(unsorted, "wb", header=header) as out:
        for name, contig, pos, flag, cigar, tags in records:
            r = pysam.AlignedSegment(out.header)
            r.query_name = name
            r.flag = flag
            length = sum(n for op, n in cigar) if cigar else 91
            r.query_sequence = "A" * length
            r.query_qualities = pysam.qualitystring_to_array("F" * length)
            if contig is None:
                r.reference_id = -1
                r.reference_start = -1
            else:
                r.reference_id = out.header.get_tid(contig)
                r.reference_start = pos
                r.cigartuples = cigar
                r.mapping_quality = 255
            r.set_tags(list(tags.items()))
            out.write(r)
    pysam.sort("-o", path, unsorted)
    pysam.index(path)
    os.remove(unsorted)


def _header():
    return {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 10000}, {"SN": "chr19", "LN": 10000}, {"SN": "chrM", "LN": 16569}],
        "RG": [{"ID": GEX, "SM": "capA"}, {"ID": "capA:0:1:FC9:2", "SM": "capA"}, {"ID": ADT, "SM": "capA"}],
        "CO": [
            'library_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}',
            'library_info:{"library_id":1,"library_type":"Antibody Capture","gem_group":1}',
        ],
    }


def _records(prefix):
    g = dict(RG=GEX)
    return [
        (prefix + "r1", "chr1", 100, 0, [(M, 91)], dict(NH=1, HI=1, nM=1, CB="AAAC-1", **g)),
        (prefix + "r2", "chr1", 200, 0, [(S, 2), (M, 89)], dict(NH=2, HI=1, nM=2, CB="AAAC-1", **g)),
        (prefix + "r2", "chr19", 300, 256, [(M, 91)], dict(NH=2, HI=2, nM=0, CB="AAAC-1", **g)),
        (prefix + "r3", "chr19", 400, 16, [(M, 61), (S, 30)], dict(NH=1, HI=1, nM=4, CB="AAAC-1", ts=30, **g)),
        (prefix + "r4", "chr1", 500, 0, [(M, 91)], dict(NH=3, HI=2, nM=0, RG="capA:0:1:FC9:2", CB="CCCC-1")),
        (prefix + "r5", "chr1", 600, 0, [(M, 91)], dict(NH=1, HI=1, nM=0, **g)),
        (prefix + "r6", "chrM", 700, 0, [(M, 91)], dict(NH=1, HI=1, nM=0, CB="CCCC-1", **g)),
        (prefix + "r7", None, 0, 4, None, dict(NH=0, HI=0, CB="AAAC-1", **g)),
        (prefix + "r8", None, 0, 4, None, dict(NH=0, HI=0, CB="AAAC-1", RG=ADT)),
        (prefix + "r9", None, 0, 4, None, dict(NH=0, HI=0, **g)),
    ]


def test_whole_pass_on_small_bams():
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the whole-pass test is skipped")
        return
    with tempfile.TemporaryDirectory() as tmp:
        assigned = os.path.join(tmp, "assigned_alignments.bam")
        unassigned = os.path.join(tmp, "unassigned_alignments.bam")
        _write_bam(assigned, _records("a"), _header())
        _write_bam(unassigned, _records("u")[:1] + _records("u")[6:8], _header())
        specs = [{"name": "mismatches", "settings": {"contigs": ["chr19"]}}]
        contents = []
        for processes in (1, 3):
            folder = os.path.join(tmp, f"p{processes}")
            outputs = [os.path.join(folder, f) for f in ("captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.mismatches.tsv.gz")]
            bp.main([assigned, unassigned], outputs, "capA", specs, min_reads=2, processes=processes)
            assert check_qc_tables.check_files(outputs) == 0
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0] == contents[1]
        row = pd.read_csv(outputs[0], sep="\t", dtype=str, keep_default_na=False).iloc[0]
        # Assigned: 10 records, 9 reads (r2 has a secondary record; r4, written once with HI 2, is a
        # read), 4 chunks (chr1, chr19, chrM, unplaced);
        # unassigned: 3 records and reads, 3 chunks. r8 is the one antibody record.
        expected = {
            "bam_pass_status": "assessed", "n_bam_pass_bams": "2", "n_bam_pass_chunks": "7",
            "n_bam_pass_records": "13", "n_bam_pass_records_unplaced": "4",
            "n_bam_pass_records_unassigned_bam": "3", "n_bam_pass_records_gene_expression": "12",
            "n_bam_pass_reads": "12", "n_bam_pass_reads_unplaced": "4",
            "n_bam_pass_reads_unassigned_bam": "3", "n_bam_pass_reads_gene_expression": "11",
            "n_bam_pass_reads_gene_expression_without_barcode": "2",
            "n_bam_pass_barcodes_gene_expression": "2", "n_bam_pass_barcodes_at_or_above_floor": "2",
            "n_bam_pass_reads_in_barcodes_at_or_above_floor": "9",
        }
        assert {k: row[k] for k in expected} == expected, dict(row)
        table = pd.read_csv(outputs[1], sep="\t", dtype=str, keep_default_na=False).set_index("barcode")
        a = table.loc["AAAC-1"]
        # AAAC-1: reads r1, r2, r3, r7 in the assigned BAM and r1, r7 in the unassigned one.
        assert a["n_bam_reads_gene_expression"] == "6" and a["n_bam_reads_unmapped"] == "2"
        assert (a["n_bam_reads_mapped"], a["n_mismatches"], a["n_aligned_bases"]) == ("4", "8", "332")
        assert (a["n_soft_clipped_bases"], a["n_soft_clipped_bases_trimmed"]) == ("32", "30")
        assert (a["n_bam_reads_mapped_screen"], a["n_mismatches_screen"], a["n_aligned_bases_screen"]) == ("1", "4", "61")
        c = table.loc["CCCC-1"]
        assert c["n_bam_reads_gene_expression"] == "3" and c["mismatch_screen_status"] == "no_coverage"


def test_barcode_list_check():
    """The early check of a BAM's CB tags against the raw matrix's barcode list: more than 1 per
    cent of the first records with a CB outside the list stops; 0.5 per cent passes; records past
    the first ones are not looked at, and a record without a CB is skipped."""
    listed = frozenset(f"B{i}-1" for i in range(1000))
    inside = [f"B{i}-1" for i in range(1000)]
    assert bp.check_barcode_list("x.bam", inside[:995] + ["Z1-1"] * 5, listed) == (1000, 5)
    assert bp.check_barcode_list("x.bam", [None] + inside, listed, limit=10) == (10, 0)
    assert bp.check_barcode_list("x.bam", inside[:10] + ["Z1-1"] * 50, listed, limit=10) == (10, 0)
    for barcodes in (inside[:980] + ["Z1-1"] * 20, ["Z1-1"] * 30):
        try:
            bp.check_barcode_list("x.bam", barcodes, listed)
        except bp.BarcodeListMismatch as err:
            assert "most likely another capture's" in str(err)
        else:
            raise AssertionError("a BAM with other barcodes passed the check")


def test_barcode_list_check_on_small_bams():
    """A BAM against its own capture's list passes and writes the same tables as with no list, apart
    from the capture row's count of reads outside the list (0 with the list, empty without); a
    disjoint list stops the pass before any table is written; the pass counts the Gene Expression
    reads whose CB is not in the list."""
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the barcode-list test is skipped")
        return
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, _records("a"), _header())
        specs = [{"name": "mismatches", "settings": {"contigs": ["chr19"]}}]
        own, other = os.path.join(tmp, "own.tsv.gz"), os.path.join(tmp, "other.tsv.gz")
        for path, barcodes in ((own, ["AAAC-1", "CCCC-1", "GGGG-1"]), (other, ["TTTT-1"])):
            with gzip.open(path, "wt") as handle:
                handle.write("".join(b + "\n" for b in barcodes))
        contents = []
        for label, listed in (("none", None), ("own", own)):
            folder = os.path.join(tmp, label)
            outputs = [os.path.join(folder, f) for f in ("captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.mismatches.tsv.gz")]
            bp.main([bam], outputs, "capA", specs, min_reads=2, raw_barcodes=listed)
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0][1] == contents[1][1]
        rows = [pd.read_csv(io.BytesIO(c[0]), sep="\t", dtype=str, keep_default_na=False) for c in contents]
        column = "n_bam_pass_reads_gene_expression_barcode_not_in_list"
        assert rows[0].drop(columns=column).equals(rows[1].drop(columns=column))
        assert (rows[0][column].iloc[0], rows[1][column].iloc[0]) == ("", "0")
        folder = os.path.join(tmp, "other")
        outputs = [os.path.join(folder, f) for f in ("captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.mismatches.tsv.gz")]
        try:
            bp.main([bam], outputs, "capA", specs, min_reads=2, raw_barcodes=other)
        except bp.BarcodeListMismatch as err:
            assert "8 of the first 8 records with a CB tag" in str(err), err
        else:
            raise AssertionError("a disjoint barcode list passed")
        assert not any(os.path.exists(p) for p in outputs)
        # The count inside the engine: r4 and r6 (CCCC-1) are the Gene Expression reads outside.
        lay = bp.read_layout([bam])
        lay.barcode_list = frozenset({"AAAC-1"})
        chunk_counts, _, _ = bp.run_pass(lay, [], 1, log=lambda *a: None)
        assert sum(c["reads_gene_expression_barcode_not_in_list"] for _, c in chunk_counts) == 2


def test_tag_dict_view_reads_as_read_view():
    lay = layout()
    records = [r for chunk in CHUNK_RECORDS.values() for r in chunk]
    records.append(Record(0, 91, [(M, 91)], CB="A", RG=GEX, xf=3, GX="G1", UB="ACGT", ts=13, pa=5, nM=2, HI=1, NH=1))
    fields = ("hit_index", "n_hits", "barcode", "read_group", "is_gene_expression", "library_type", "flowcell",
              "mismatches", "extra_flags", "gene", "umi", "tso_bases", "trimmed_bases", "soft_clips", "is_read")
    for record in records:
        one, every = bp.ReadView(record, None, lay), bp.TagDictView(record, None, lay)
        assert [getattr(one, f) for f in fields] == [getattr(every, f) for f in fields]
        assert one.tag("ts", 0) == every.tag("ts", 0) and one.tags == every.tags == record.tags
    assert bp.view_class_for([mismatches.Accumulator({}, {}, lay)]) is bp.ReadView

    class AllTags:
        reads_all_tags = True

    assert bp.view_class_for([mismatches.Accumulator({}, {}, lay), AllTags()]) is bp.TagDictView


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
