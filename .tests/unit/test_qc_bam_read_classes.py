"""Tests of the read-class accumulator of the BAM pass (workflow/scripts/qc_bam_read_classes.py) and its
dictionary (workflow/schemas/qc_read_classes.tsv).

The first tests read the module's own dictionary (a version, a column-dictionary row per class) and
dictionaries with an error. Then made-up records (no BAM): the counts per barcode and per capture,
classes made of other classes, the intronic share, interval classes with and without their setting,
copies made on the flow cell with and without theirs, compaction, and a merge of chunk results in
every order. The last test runs the whole pass with every accumulator on a small BAM (pysam).
Run with pytest, or as a script: `python .tests/unit/test_qc_bam_read_classes.py`. Needs numpy,
pandas and, for the last test, pysam.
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
import qc_bam_read_classes as rc  # noqa: E402
from qc_io import read_dictionary  # noqa: E402
from test_qc_bam_pass import M, Record, _write_bam  # noqa: E402

GEX = "capA:0:1:FC1:1"
ADT = "capA:1:1:FC2:1"
HEADER = (
    "@HD\tVN:1.4\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chrM\tLN:16569\n"
    f"@RG\tID:{GEX}\tSM:capA\n@RG\tID:{ADT}\tSM:capA\n"
    '@CO\tlibrary_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}\n'
    '@CO\tlibrary_info:{"library_id":1,"library_type":"Antibody Capture","gem_group":1}\n'
)


class Read(Record):
    """A made-up record with the attributes the read-class accumulator reads."""

    def __init__(self, flag=0, start=0, length=91, mapq=255, name="A1:1:FC1:1:1101:1000:1000", **tags):
        super().__init__(flag, length, [(M, length)] if not flag & 4 else None, **tags)
        self.mapping_quality = mapq if not flag & 4 else 0
        self.reference_start = start if not flag & 4 else -1
        self.reference_end = start + length if not flag & 4 else None
        self.query_name = name

    def get_tags(self):
        return list(self.tags.items())


def gex(barcode="AAAC-1", raw="AAAC", flag=0, start=100, **tags):
    base = dict(CB=barcode, CR=raw, UB="ACGT", UR="ACGT", RG=GEX, xf=0, RE="E", GX="G1")
    base.update(tags)
    return Read(flag, start, **{k: v for k, v in base.items() if v is not None})


def layout(chr1, chrm, unplaced):
    return bp.layout_from_headers(
        [("assigned", "x/assigned_alignments.bam", HEADER, [("chr1", chr1), ("chrM", chrm)], unplaced)]
    )


# Barcode AAAC-1, chr1: a counted exonic read marked duplicate; an intronic read with a corrected UMI;
# an intergenic antisense read; a read on two genes with a corrected barcode (read as AAAG); a
# promoted read with oligo and poly-A trimmed; a secondary record and an antibody read (both left
# out). chrM: an exonic read and an intergenic one. Unplaced: an unmapped read of the barcode and
# a Gene Expression read without a barcode. Barcode CCCG-1: one intronic read on chr1.
def records():
    return {
        "chr1": [
            gex(flag=1024, xf=8 | 1),
            gex(RE="N", UB="ACGA", start=110),
            gex(RE="I", GX=None, AN="G2", start=120),
            gex(GX="G1;G3", raw="AAAG", start=130),
            gex(mm=1, ts=12, pa=8, start=140),
            gex(flag=256, start=150),
            Read(0, 160, CB="AAAC-1", RG=ADT, xf=0),
            gex(barcode="CCCG-1", raw="CCCG", RE="N", start=170),
        ],
        "chrM": [gex(start=1000), gex(RE="I", GX=None, start=2000)],
        "*": [gex(flag=4, RE=None, GX=None), gex(barcode=None, raw="TTTT", flag=4, RE=None, GX=None)],
    }


def accumulator(lay, **settings):
    return rc.Accumulator(settings, {}, lay)


def run(acc, lay, recs=None, order=None, min_reads=1):
    recs = recs or records()
    chunks = {c.contig: c for c in bp.plan_chunks(lay)}
    results = {k: bp.read_records(recs[k], chunks[k], lay, [acc]) for k in chunks}
    reads = bp.MergedCounts(1)
    merged = acc.empty()
    for k in order or list(results):
        (core, barcode_reads), states = results[k]
        reads.add(barcode_reads)
        merged = acc.merge(merged, states[0])
    series = pd.Series(reads.array()[:, 0], index=pd.Index(reads.keys(), dtype=object))
    floor = pd.Index(sorted(series.index[series >= min_reads]), dtype=object)
    return merged, bp.Context("capA", "assessed", lay, min_reads, series, floor)


def write(acc, merged, context, folder):
    paths = {rc.DROPLETS: os.path.join(folder, "droplets.preprocessing.read_classes.tsv.gz"),
             rc.CAPTURES: os.path.join(folder, "read_classes.preprocessing.tsv")}
    os.makedirs(folder, exist_ok=True)
    acc.write(merged, context, paths, read_dictionary())
    assert check_qc_tables.check_files(list(paths.values())) == 0
    tables = [pd.read_csv(paths[t], sep="\t", dtype=str, keep_default_na=False) for t in (rc.DROPLETS, rc.CAPTURES)]
    return tables, paths


def test_module_dictionary():
    version, classes = rc.read_class_dictionary()
    assert version == "2"
    names = [c.name for c in classes]
    shared = ["low_support", "counted_by_cellranger", "promoted_multimapped", "duplicate", "tso_trimmed",
              "polya_trimmed", "umi_corrected", "no_ub", "no_gene", "multi_gene", "region_exon",
              "region_intron", "region_intergenic"]
    assert all(n in names for n in shared)
    columns = {c.column for c in read_dictionary()[rc.DROPLETS]}
    assert {rc.COLUMN_PREFIX + n for n in names} <= columns
    assert len(columns) == 2 + 1 + len(names) + 4  # key, classified, classes, two intronic shares, two statuses


def test_dictionary_errors():
    head = "# qc_read_classes version 2\nname\tkind\ttag\targument\texpression\tcellranger_version\tdefinition\n"
    cases = {
        "unknown kind": "a\tregex\tRE\tE\t\t9.0.1\tx\n",
        "used once": "a\tflag_bits\t\t4\t\t9.0.1\tx\na\tflag_bits\t\t4\t\t9.0.1\tx\n",
        "not a class above it": "a\tall_of\t\tb&!a\t\t9.0.1\tx\n",
        "two-letter tag": "a\ttag_present\tABC\t\t\t9.0.1\tx\n",
    }
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "classes.tsv")
        for message, body in cases.items():
            open(path, "w").write(head + body)
            try:
                rc.read_class_dictionary(path)
            except rc.DictionaryError as err:
                assert message in str(err), (message, err)
            else:
                raise AssertionError(f"no error for {message}")
        open(path, "w").write(head.split("\n", 1)[1] + "a\tflag_bits\t\t4\t\t9.0.1\tx\n")
        try:
            rc.read_class_dictionary(path)
        except rc.DictionaryError as err:
            assert "version" in str(err)
        else:
            raise AssertionError("no error for a missing version")
        open(path, "w").write(head + "a\tflag_bits\t\t4\t\t9.0.1\tx\n")
        try:
            rc.Accumulator({"dictionary": path, "dictionary_version": "1"}, {}, bp.Layout([], {}))
        except rc.DictionaryError as err:
            assert "version 2" in str(err)
        else:
            raise AssertionError("no error for a version the rule does not expect")


def test_counts_per_barcode_and_capture():
    lay = layout(8, 2, 2)
    acc = accumulator(lay)
    merged, context = run(acc, lay)
    with tempfile.TemporaryDirectory() as tmp:
        (droplets, classes), _ = write(acc, merged, context, tmp)
    a = droplets.set_index("barcode").loc["AAAC-1"]
    c = lambda name: a[rc.COLUMN_PREFIX + name]  # noqa: E731
    # Five chr1 reads, two chrM reads and one unmapped read: 8 Gene Expression reads.
    assert a.n_bam_reads_classified == "8"
    assert (c("duplicate"), c("counted_by_cellranger"), c("confidently_mapped")) == ("1", "1", "1")
    assert (c("region_exon"), c("region_intron"), c("region_intergenic")) == ("4", "1", "2")
    assert (c("umi_corrected"), c("barcode_corrected"), c("antisense"), c("multi_gene")) == ("1", "1", "1", "1")
    assert (c("promoted_multimapped"), c("tso_trimmed"), c("polya_trimmed")) == ("1", "1", "1")
    assert (c("unmapped"), c("mapq_255"), c("no_gene"), c("no_ub")) == ("1", "7", "3", "0")
    assert (c("mitochondrial"), c("mitochondrial_intergenic"), c("intergenic_off_mitochondrial")) == ("2", "1", "1")
    assert a.share_bam_reads_intronic == "0.2"
    assert (c("mitochondrial_rrna"), a.read_class_intervals_status) == ("", "not_assessed")
    assert (c("putative_optical_duplicate"), a.read_class_putative_optical_duplicate_status) == ("", "not_assessed")
    b = droplets.set_index("barcode").loc["CCCG-1"]
    assert (b.n_bam_reads_classified, b.share_bam_reads_intronic) == ("1", "1")
    rows = classes.set_index("read_class")
    assert list(classes.read_class) == sorted(classes.read_class)
    # The capture: 10 Gene Expression reads, one of them without a barcode (unmapped, so no gene).
    assert set(rows.n_capture_reads_classified[rows.read_class_status == "assessed"]) == {"10"}
    assert (rows.loc["unmapped", "n_capture_reads_in_class"], rows.loc["unmapped", "n_capture_reads_in_class_without_barcode"]) == ("2", "1")
    assert (rows.loc["no_gene", "n_capture_reads_in_class"], rows.loc["no_gene", "share_capture_reads_in_class"]) == ("4", "0.4")
    assert rows.loc["mitochondrial_rrna", "read_class_status"] == "not_assessed"
    assert rows.loc["mitochondrial_rrna", "n_capture_reads_in_class"] == ""


def test_intervals():
    lay = layout(8, 2, 2)
    acc = accumulator(lay, intervals={"mitochondrial_rrna": ["chrM:1950-2100"]})
    merged, context = run(acc, lay)
    with tempfile.TemporaryDirectory() as tmp:
        (droplets, classes), _ = write(acc, merged, context, tmp)
    a = droplets.set_index("barcode").loc["AAAC-1"]
    assert (a.n_bam_reads_class_mitochondrial_rrna, a.read_class_intervals_status) == ("1", "assessed")
    assert classes.set_index("read_class").loc["mitochondrial_rrna", "read_class_status"] == "assessed"
    # An interval on a contig the BAM header lacks stops the pass: it would count nothing and
    # still read as assessed.
    try:
        accumulator(lay, intervals={"mitochondrial_rrna": ["MT:1950-2100"]})
    except ValueError as error:
        assert "MT" in str(error)
    else:
        raise AssertionError("an interval on an unknown contig must stop the pass")
    rows = [rc.ReadClass("rrna", "overlaps_intervals", "", "rrna", "", "9.0.1", ""),
            rc.ReadClass("chrm", "contig_in", "", "chrM", "", "9.0.1", ""),
            rc.ReadClass("chrm_not_rrna", "all_of", "", "chrm&!rrna", "", "9.0.1", "")]
    assert rc.Plan(rows).assessed == {"rrna": False, "chrm": True, "chrm_not_rrna": False}
    assert rc.Plan(rows, {"rrna": ["chrM:1-10"]}).assessed["chrm_not_rrna"] is True
    # A contig_in class may name a set of contigs from the settings as `@<set>`.
    named = [rc.ReadClass("mito", "contig_in", "", "@mitochondrial_contigs", "", "9.0.1", "")]
    assert rc.Plan(named).contig_bits[0][0] == frozenset(("chrM", "MT"))
    assert rc.Plan(named, contig_sets={"mitochondrial_contigs": ["chrMT"]}).contig_bits[0][0] == frozenset(("chrMT",))
    try:
        rc.Plan(named, contig_sets={})
    except rc.DictionaryError as error:
        assert "no contig set" in str(error)
    else:
        raise AssertionError("an unknown contig set was accepted")
    for bad in ("chrM", "chrM:0-5", "chrM:9-5"):
        try:
            rc.parse_interval(bad)
        except ValueError:
            pass
        else:
            raise AssertionError(bad)


def test_putative_optical_duplicates():
    # One fragment (start 100, end 191, forward, AAAC-1, UMI ACGT) read four times: three on tile
    # 1101 at (1000, 1000), (1000, 3000) and (5000, 5000), one on tile 1102. Single linkage within
    # 2,500 joins the first two: one copy. A second fragment (end 192) and a read of another UMI
    # are not copies.
    def name(tile, x, y):
        return f"A1:1:FC1:1:{tile}:{x}:{y}"

    recs = {
        "chr1": [
            gex(start=100, name=name(1101, 1000, 1000)),
            gex(start=100, name=name(1101, 1000, 3000)),
            gex(start=100, name=name(1101, 5000, 5000)),
            gex(start=100, name=name(1102, 1000, 1000)),
            Read(0, 100, length=92, name=name(1101, 1000, 1001), CB="AAAC-1", UB="ACGT", RG=GEX),
            gex(start=100, UB="TTTT", name=name(1101, 1001, 1000)),
            gex(start=200, name="noname"),
        ],
        "chrM": [],
        "*": [],
    }
    lay = layout(7, 0, 0)
    for on, expected, status in ((True, "1", "assessed"), (False, "", "not_assessed")):
        acc = accumulator(lay, putative_optical_duplicates=on)
        merged, context = run(acc, lay, recs)
        with tempfile.TemporaryDirectory() as tmp:
            (droplets, classes), _ = write(acc, merged, context, tmp)
        a = droplets.set_index("barcode").loc["AAAC-1"]
        assert (a.n_bam_reads_class_putative_optical_duplicate, a.read_class_putative_optical_duplicate_status) == (expected, status)
        assert list(merged[2]) == ([1, 7] if on else [0, 0])  # the read named "noname", of seven examined
    # No read name gives a place on a tile: the class is not assessed, not zero.
    unnamed = {"chr1": [gex(start=100, name="a"), gex(start=100, name="b")], "chrM": [], "*": []}
    lay2 = layout(2, 0, 0)
    acc = accumulator(lay2, putative_optical_duplicates=True)
    merged, context = run(acc, lay2, unnamed)
    with tempfile.TemporaryDirectory() as tmp:
        (droplets, classes), _ = write(acc, merged, context, tmp)
    a = droplets.set_index("barcode").loc["AAAC-1"]
    assert (a.n_bam_reads_class_putative_optical_duplicate, a.read_class_putative_optical_duplicate_status) == ("", "not_assessed")
    row = classes.set_index("read_class").loc["putative_optical_duplicate"]
    assert row.read_class_status == "not_assessed" and row.n_capture_reads_in_class == ""
    assert rc._clusters([(0, 0), (2500, 0), (5000, 0), (9000, 0)], 2500) == 2


def test_compaction_and_merge_order_give_the_same_bytes():
    lay = layout(8, 2, 2)
    contents = set()
    limit = rc.COMPACT_AT
    try:
        with tempfile.TemporaryDirectory() as tmp:
            for k, (compact, order) in enumerate(itertools.product((limit, 2), itertools.permutations(["chr1", "chrM", "*"]))):
                rc.COMPACT_AT = compact
                acc = accumulator(lay)
                merged, context = run(acc, lay, order=list(order))
                _, paths = write(acc, merged, context, os.path.join(tmp, str(k)))
                contents.add(tuple(open(p, "rb").read() for p in paths.values()))
    finally:
        rc.COMPACT_AT = limit
    assert len(contents) == 1


def test_whole_pass_with_every_accumulator():
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the whole-pass test is skipped")
        return
    from test_qc_bam_short_cdna import accumulator as short_cdna_inputs

    header = {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 100000}, {"SN": "chr19", "LN": 10000}, {"SN": "chrM", "LN": 16569}],
        "RG": [{"ID": GEX, "SM": "capA"}, {"ID": ADT, "SM": "capA"}],
        "CO": ['library_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}',
               'library_info:{"library_id":1,"library_type":"Antibody Capture","gem_group":1}'],
    }
    tags = dict(NH=1, HI=1, nM=0, xf=25, CB="AAAC-1", CR="AAAC", UB="ACGT", UR="ACGT", RG=GEX, RE="E")
    records = [
        ("r1", "chr1", 1500, 0, [(M, 91)], dict(tags, GX="G1", ts=13)),
        ("r2", "chr1", 2000, 0, [(M, 91)], dict(tags, GX="G1", RE="N", CR="AAAG")),
        ("r3", "chrM", 100, 0, [(M, 91)], dict(tags, RE="I", xf=0)),
        ("r4", None, 0, 4, None, dict(NH=0, HI=0, CR="TTTT", UR="ACGT", RG=GEX)),
        ("r5", None, 0, 4, None, dict(NH=0, HI=0, CB="AAAC-1", RG=ADT)),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, records, header)
        made = short_cdna_inputs(bp.Layout([], {}), folder=os.path.join(tmp, "ref"), cells=("AAAC-1",))
        named = {"short_cdna__" + k: v for k, v in made.inputs.items()}
        names = ["captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.mismatches.tsv.gz",
                 "flowcells.preprocessing.run_split.tsv", "droplets.preprocessing.run_split.tsv.gz",
                 "droplets.preprocessing.short_cdna.tsv.gz", "captures.preprocessing.short_cdna.tsv",
                 "droplets.preprocessing.read_classes.tsv.gz", "read_classes.preprocessing.tsv"]
        specs = [{"name": n, "settings": {}} for n in ("mismatches", "run_split", "short_cdna", "read_classes")]
        contents = []
        for processes in (1, 2):
            outputs = [os.path.join(tmp, str(processes), n) for n in names]
            bp.main([bam], outputs, "capA", specs, min_reads=1, processes=processes, named_inputs=named)
            assert check_qc_tables.check_files(outputs) == 0
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0] == contents[1]
        capture = pd.read_csv(outputs[0], sep="\t", dtype=str, keep_default_na=False).iloc[0]
        classes = pd.read_csv(outputs[7], sep="\t", dtype=str, keep_default_na=False).set_index("read_class")
        assert classes.loc["unmapped", "n_capture_reads_classified"] == capture.n_bam_pass_reads_gene_expression == "4"
        assert classes.loc["barcode_corrected", "n_capture_reads_in_class"] == "1"
        assert classes.loc["mitochondrial_intergenic", "n_capture_reads_in_class"] == "1"
        droplets = pd.read_csv(outputs[6], sep="\t", dtype=str, keep_default_na=False)
        assert list(droplets.share_bam_reads_intronic) == ["0.5"]
        short = pd.read_csv(outputs[4], sep="\t", dtype=str, keep_default_na=False)
        assert list(short.n_bam_reads_on_gene_tso_at_start) == ["1"]


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
