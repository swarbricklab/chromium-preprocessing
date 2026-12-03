"""Tests of the short-cDNA accumulator of the BAM pass (workflow/scripts/qc_bam_short_cdna.py).

A made-up GTF of four genes (a short gene on each strand, a long gene and a ribosomal-protein gene)
and made-up records (no BAM). The tests check the annotation read from the GTF, which reads count and
where an oligo read's junction falls, the two tables with deep and shallow cells, a merge of chunk
results in every order, a 5' capture (no record examined, a status and no value) and the deep-cell
floor. The last test runs the whole pass with every accumulator on a small BAM (pysam).
Run with pytest, or as a script: `python .tests/unit/test_qc_bam_short_cdna.py`. Needs numpy, pandas
and, for the last test, pysam.
"""

import gzip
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
import qc_bam_short_cdna as sc  # noqa: E402
from qc_io import read_dictionary  # noqa: E402
from test_qc_bam_pass import HEADER_TEXT, M, S, Record, _write_bam  # noqa: E402

# Genes: G1 on + (two transcripts, starting at 1000 and 1500), G2 on - (one transcript, its 5' end at
# 5000), G3 long on +, G4 a ribosomal-protein gene on +.
GTF = "\n".join(
    "\t".join(fields)
    for fields in [
        ("#!genome-build GRCh38",),
        ("chr1", "x", "gene", "1000", "3000", ".", "+", ".", 'gene_id "G1"; gene_name "SHORT1";'),
        ("chr1", "x", "transcript", "1000", "3000", ".", "+", ".", 'gene_id "G1"; transcript_id "T1";'),
        ("chr1", "x", "exon", "1000", "1200", ".", "+", ".", 'gene_id "G1"; transcript_id "T1";'),
        ("chr1", "x", "transcript", "1500", "3000", ".", "+", ".", 'gene_id "G1"; transcript_id "T2";'),
        ("chr1", "x", "gene", "4000", "5000", ".", "-", ".", 'gene_id "G2"; gene_name "SHORT2";'),
        ("chr1", "x", "transcript", "4000", "5000", ".", "-", ".", 'gene_id "G2"; transcript_id "T3";'),
        ("chr1", "x", "gene", "10000", "40000", ".", "+", ".", 'gene_id "G3"; gene_name "LONG1";'),
        ("chr1", "x", "transcript", "10000", "40000", ".", "+", ".", 'gene_id "G3"; transcript_id "T4";'),
        ("chr1", "x", "gene", "50000", "51000", ".", "+", ".", 'gene_id "G4"; gene_name "RPL7";'),
        ("chr1", "x", "transcript", "50000", "51000", ".", "+", ".", 'gene_id "G4"; transcript_id "T5";'),
    ]
) + "\n"


class Read(Record):
    """A made-up record with a position and a MAPQ, as the short-cDNA accumulator reads them."""

    def __init__(self, flag=0, start=0, length=91, mapq=255, **tags):
        super().__init__(flag, length, [(M, length)], **tags)
        self.mapping_quality = mapq
        self.reference_start = start
        self.reference_end = start + length


def read(barcode, gene, start, flag=0, ts=None, **extra):
    tags = dict(CB=barcode, GX=gene, UB="AAAA", xf=0, RG="capA:0:1:FC1:1", HI=1, NH=1, nM=0)
    if ts is not None:
        tags["ts"] = ts
    tags.update(extra)
    tags = {k: v for k, v in tags.items() if v is not None}
    return Read(flag, start, **tags)


def layout(chr1=13, unplaced=1):
    return bp.layout_from_headers(
        [("assigned", "x/assigned_alignments.bam", HEADER_TEXT, [("chr1", chr1), ("chr19", 0)], unplaced)]
    )


# Barcode A: on G1, an oligo read at T2's start (junction 1501, 1 base from 1500), an internal one
# (junction 2001) and a read without oligo; on G2 (reverse) an oligo read whose junction (its
# reference end, 4995) lies 5 bases from the 5' end at 5000; on G3 an oligo read; on G4 an oligo
# read at its start. Then reads that do not count: MAPQ 3, low-support, no UB, on the wrong strand,
# on two genes, and a secondary record. Barcode B: one read on G3 without oligo.
RECORDS = {
    "chr1": [
        read("A", "G1", 1500, ts=13),
        read("A", "G1", 2000, ts=13),
        read("A", "G1", 2100),
        read("A", "G2", 4995 - 91, flag=16, ts=20),
        read("A", "G3", 20000, ts=5),
        read("A", "G4", 49999, ts=13),
        Read(0, 1500, 91, 3, CB="A", GX="G1", UB="AAAA", xf=0, ts=13, RG="capA:0:1:FC1:1"),
        read("A", "G1", 1500, ts=13, xf=2),
        read("A", "G1", 1500, ts=13, UB=None),
        read("A", "G1", 1500, flag=16, ts=13),
        read("A", "G1;G3", 1500, ts=13),
        read("A", "G1", 1500, flag=256, ts=13),
        read("B", "G3", 30000),
    ],
    "*": [Record(4, CB="A", HI=0, NH=0, RG="capA:0:1:FC1:1")],
}


def accumulator(lay, chemistry="SC3Pv3-polyA", folder=None, cells=("A", "B")):
    folder = folder or tempfile.mkdtemp()
    os.makedirs(os.path.join(folder, "genes"), exist_ok=True)
    with gzip.open(os.path.join(folder, "genes", "genes.gtf.gz"), "wt") as handle:
        handle.write(GTF)
    captures = os.path.join(folder, "captures.preprocessing.tsv")
    with open(captures, "w") as handle:
        handle.write(f"capture_id\tchemistry_name\ncapA\t{chemistry}\n")
    cell_file = os.path.join(folder, "barcodes.tsv.gz")
    with gzip.open(cell_file, "wt") as handle:
        handle.write("".join(c + "\n" for c in cells))
    settings = {"long_gene_bases": 20000, "start_window": 10, "deep_cell_quantile": 0.5,
                "ribosomal_protein_pattern": r"^RP[LS](\d+[ALXY]*\d*|P\d|A)$"}
    inputs = {"reference": folder, "captures": captures, "cell_barcodes": cell_file}
    return sc.Accumulator(settings, inputs, lay)


def run(acc, lay, records=RECORDS, order=None, min_reads=1):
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
    return merged, bp.Context("capA", "assessed", lay, min_reads, series, floor)


def write(acc, merged, context, folder):
    paths = {sc.DROPLETS: os.path.join(folder, "droplets.preprocessing.short_cdna.tsv.gz"),
             sc.CAPTURES: os.path.join(folder, "captures.preprocessing.short_cdna.tsv")}
    os.makedirs(folder, exist_ok=True)
    acc.write(merged, context, paths, read_dictionary())
    assert check_qc_tables.check_files(list(paths.values())) == 0
    tables = [pd.read_csv(paths[t], sep="\t", dtype=str, keep_default_na=False) for t in (sc.DROPLETS, sc.CAPTURES)]
    return tables, paths


def test_annotation():
    genes = sc.read_annotation(GTF.splitlines(True), 20000, r"^RP[LS]\d+$")
    assert genes["G1"] == (False, 0, (1000, 1500))
    assert genes["G2"] == (True, 0, (5000,))
    assert genes["G3"] == (False, sc.LONG, (10000,))
    assert genes["G4"] == (False, sc.RIBOSOMAL_PROTEIN, (50000,))


def test_counts_and_tables():
    lay = layout()
    acc = accumulator(lay)
    merged, context = run(acc, lay)
    with tempfile.TemporaryDirectory() as tmp:
        (droplets, captures), _ = write(acc, merged, context, tmp)
    a = droplets.set_index("barcode").loc["A"]
    # Counted: G1 x3, G2, G3, G4. Oligo reads: five. At a start: G1 at 1500, G2 at 5000, G4.
    assert (a.n_bam_reads_on_gene, a.n_bam_reads_on_gene_tso, a.n_bam_reads_on_gene_tso_at_start) == ("6", "5", "3")
    assert (a.n_bam_reads_on_long_gene, a.n_bam_reads_on_long_gene_tso) == ("1", "1")
    assert (a.n_bam_reads_on_ribosomal_protein_gene, a.n_bam_reads_on_ribosomal_protein_gene_tso_at_start) == ("1", "1")
    assert (a.share_bam_reads_on_gene_tso, a.share_bam_reads_on_gene_tso_at_start,
            a.share_bam_reads_on_gene_tso_internal, a.share_bam_reads_on_long_gene_tso) == ("0.833333", "0.5", "0.333333", "1")
    assert a.short_cdna_status == "assessed"
    b = droplets.set_index("barcode").loc["B"]
    assert (b.n_bam_reads_on_gene, b.share_bam_reads_on_long_gene_tso, b.share_bam_reads_on_gene_tso) == ("1", "0", "0")
    row = captures.iloc[0]
    # A has 12 Gene Expression reads (11 on chr1, its secondary record aside, and one unmapped) and B
    # one: the lower median of (1, 12) is 1, so both are deep.
    assert row.short_cdna_capture_status == "assessed"
    assert (row.n_short_cdna_deep_cells, row.n_short_cdna_shallow_cells, row.n_bam_reads_deep_cell_floor) == ("2", "0", "1")
    assert (row.n_short_cdna_ribosomal_protein_genes, row.n_short_cdna_long_genes) == ("1", "1")
    assert row.n_deep_cells_bam_reads_on_gene == "7" and row.share_deep_cells_bam_reads_on_long_gene_tso == "0.5"
    assert row.share_deep_cells_ribosomal_protein_tso_at_start == "1"
    assert row.share_shallow_cells_bam_reads_on_long_gene_tso == ""


def test_deep_and_shallow_cells():
    lay = layout()
    acc = accumulator(lay)
    # With the lower method the 0.9 quantile of (1, 12) is 1, and the 1.0 quantile is 12.
    assert sc.deep_cell_floor([1, 12], 0.9) == 1 and sc.deep_cell_floor([1, 12], 1.0) == 12
    assert sc.deep_cell_floor([], 0.5) is None
    acc.quantile = 1.0
    merged, context = run(acc, lay)
    with tempfile.TemporaryDirectory() as tmp:
        (_, captures), _ = write(acc, merged, context, tmp)
    row = captures.iloc[0]
    assert (row.n_short_cdna_deep_cells, row.n_short_cdna_shallow_cells, row.n_bam_reads_deep_cell_floor) == ("1", "1", "12")
    assert (row.n_shallow_cells_bam_reads_on_long_gene, row.share_shallow_cells_bam_reads_on_long_gene_tso) == ("1", "0")


def test_no_cell_called():
    """Cell Ranger called no cell: the per-barcode table is as with cells, and the capture row
    counts no deep or shallow cell, with the floor and the pooled shares empty."""
    lay = layout()
    acc = accumulator(lay, cells=())
    merged, context = run(acc, lay)
    with tempfile.TemporaryDirectory() as tmp:
        (droplets, captures), _ = write(acc, merged, context, tmp)
    assert sorted(droplets["barcode"]) == ["A", "B"]
    row = captures.iloc[0]
    assert row.short_cdna_capture_status == "assessed"
    assert (row.n_short_cdna_deep_cells, row.n_short_cdna_shallow_cells, row.n_bam_reads_deep_cell_floor) == ("0", "0", "")
    assert row.n_deep_cells_bam_reads_on_gene == "0" and row.share_deep_cells_bam_reads_on_gene_tso == ""


def test_merge_in_any_order_gives_the_same_bytes():
    lay = layout()
    contents = set()
    with tempfile.TemporaryDirectory() as tmp:
        for k, order in enumerate(itertools.permutations(["chr1", "*"])):
            acc = accumulator(lay, folder=os.path.join(tmp, "ref"))
            merged, context = run(acc, lay, order=list(order))
            _, paths = write(acc, merged, context, os.path.join(tmp, str(k)))
            contents.add(tuple(open(p, "rb").read() for p in paths.values()))
    assert len(contents) == 1


class Untouchable(Record):
    def get_tag(self, name):
        raise AssertionError("a 5' capture's records must not be examined")

    has_tag = get_tag


def test_five_prime_capture():
    lay = layout(chr1=2, unplaced=0)
    acc = accumulator(lay, chemistry="SC5P-R2")
    assert acc.genes == {}  # the GTF is not read
    records = {"chr1": [Untouchable(0, 91, [(M, 91)]), Untouchable(0, 91, [(S, 2), (M, 89)])], "*": []}
    state = acc.start_chunk(bp.plan_chunks(lay)[0])
    for record in records["chr1"]:
        state.add(bp.ReadView(record, None, lay))
    merged = acc.merge(acc.empty(), state.result())
    context = bp.Context("capA", "assessed", lay, 1, pd.Series({"A": 2}), pd.Index(["A"], dtype=object))
    with tempfile.TemporaryDirectory() as tmp:
        (droplets, captures), _ = write(acc, merged, context, tmp)
    assert len(droplets) == 0
    row = captures.iloc[0]
    assert row.short_cdna_capture_status == "precondition_not_met"
    assert set(row.drop(["capture_id", "short_cdna_capture_status"])) == {""}


def test_whole_pass_with_every_accumulator():
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the whole-pass test is skipped")
        return
    header = {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 100000}, {"SN": "chr19", "LN": 10000}],
        "RG": [{"ID": "capA:0:1:FC1:1", "SM": "capA"}],
        "CO": ['library_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}'],
    }
    tags = dict(NH=1, HI=1, nM=0, xf=25, CB="AAAC-1", UB="ACGT", RG="capA:0:1:FC1:1")
    records = [
        ("r1", "chr1", 1500, 0, [(S, 13), (M, 78)], dict(tags, GX="G1", ts=13)),
        ("r2", "chr1", 2000, 0, [(M, 91)], dict(tags, GX="G1")),
        ("r3", "chr1", 4904, 16, [(M, 91)], dict(tags, GX="G2", ts=20)),
        ("r4", "chr19", 200, 0, [(M, 91)], dict(tags, xf=0)),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, records, header)
        acc_inputs = accumulator(bp.Layout([], {}), folder=os.path.join(tmp, "ref"), cells=("AAAC-1",))
        named = {"short_cdna__" + k: v for k, v in acc_inputs.inputs.items()}
        names = ["captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.mismatches.tsv.gz",
                 "flowcells.preprocessing.run_split.tsv", "droplets.preprocessing.run_split.tsv.gz",
                 "droplets.preprocessing.short_cdna.tsv.gz", "captures.preprocessing.short_cdna.tsv"]
        specs = [{"name": "mismatches", "settings": {}}, {"name": "run_split", "settings": {}},
                 {"name": "short_cdna", "settings": {}}]
        contents = []
        for processes in (1, 2):
            outputs = [os.path.join(tmp, str(processes), n) for n in names]
            bp.main([bam], outputs, "capA", specs, min_reads=1, processes=processes, named_inputs=named)
            assert check_qc_tables.check_files(outputs) == 0
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0] == contents[1]
        droplets = pd.read_csv(outputs[4], sep="\t", dtype=str, keep_default_na=False)
        # r1 starts at 1501 (T2's start 1500, 1 base off); r3 ends at 4995 (G2's 5' end 5000).
        assert list(droplets[["n_bam_reads_on_gene", "n_bam_reads_on_gene_tso", "n_bam_reads_on_gene_tso_at_start"]].iloc[0]) == ["3", "2", "2"]


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
