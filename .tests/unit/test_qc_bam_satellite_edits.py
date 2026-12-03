"""Tests of the satellite-edit accumulator of the BAM pass (workflow/scripts/qc_bam_satellite_edits.py).

Made-up barcodes and records (no BAM): the edits of a barcode and the lookup built from them, the
class of a read from its UMI marker, the choice of decoys, the three tables from records that cover
each case (a called cell's read, marked and unmarked edits in an uncalled barcode, dropped reads, a
decoy hit and a decoy's own read, a secondary record, an antibody read, a read without a raw
barcode, an exact read whose own barcode is a cell's barcode edited), a merge of chunk results in
every order, a capture of another chemistry (no record examined) and a run without a BAM. The last test runs the whole
pass on a small BAM (pysam) with one and two processes. Run with pytest, or as a script: `python .tests/unit/test_qc_bam_satellite_edits.py`. Needs numpy,
pandas and, for the last test, pysam.
"""

import gzip
import hashlib
import itertools
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "workflow", "scripts")))
sys.path.insert(0, HERE)

import check_qc_tables  # noqa: E402
import qc_bam_pass as bp  # noqa: E402
import qc_bam_satellite_edits as se  # noqa: E402
from qc_io import read_dictionary  # noqa: E402
from test_qc_bam_pass import ADT, GEX, HEADER_TEXT, M, Record, _write_bam  # noqa: E402

C1 = "AAACCCAAGAAACACT"   # called cells
C2 = "TTTGGGCCATGTGTGA"
D1 = "GCATGCATCGATCGTA"   # the pool of decoys: two barcodes, so both are decoys
D2 = "CGTACGTAGCTAGCAT"
B1 = "ACGTTGCAACGTTGCA"   # an uncalled barcode, a droplet candidate
U1 = "GGGGAAAACCCCTTTT"   # another droplet candidate


def deleted(barcode, k, base):
    """The barcode with its base k deleted and `base` (the UMI's first base) at the end."""
    return barcode[:k] + barcode[k + 1:] + base


def inserted(barcode, k, base):
    """The barcode with `base` inserted before base k; its last base moves into the UMI."""
    return barcode[:k] + base + barcode[k:15]


def gex(cb, cr, ur="ACGTACGTACGT", xf=0, flag=0, rg=GEX):
    tags = dict(CB=None if cb is None else cb + "-1", CR=cr, UR=ur, xf=xf, RG=rg)
    return Record(flag, 91, [(M, 91)], **{k: v for k, v in tags.items() if v is not None})


R_DEL = deleted(C1, 3, "G")
R_EXACT = deleted(C1, 7, "A")
RECORDS = {
    "chr1": [
        gex(C1, C1),                                   # a called cell's read: not examined
        gex(B1, R_DEL, ur="ACGTACGTACGT", xf=8),       # C1 deleted, UMI ends in T, a molecule
        gex(B1, R_DEL, ur="ACGTACGTACGA"),             # C1 deleted, no marker
        gex(B1, inserted(C1, 5, "T"), ur="TCGTACGTACGA"),  # C1 inserted, UMI starts with C1's last base
        gex(B1, deleted(D1, 2, "C"), xf=8),            # a decoy deleted, marked: the null
        gex(D2, deleted(D1, 4, "A")),                  # a decoy's own read: left out of the null
        gex(B1, "TTTTTTTTTTTTTTTT"),                   # no edit of any source
        gex(B1, R_DEL, flag=256),                      # a secondary record: not a read
        gex(B1, R_DEL, rg=ADT),                        # another library's read
        gex(B1, None),                                 # no raw barcode
        gex(R_EXACT, R_EXACT, xf=8),                   # an exact read: a bead whose own barcode is C1 edited
    ],
    "*": [
        gex(None, deleted(C2, 0, "A"), ur="CCGTACGTACGT"),   # dropped: C2 deleted, marked
        gex(None, inserted(C2, 8, "C"), ur="AAAAACCCCCGG"),  # dropped: C2 inserted, C2 ends in A
    ],
}


def layout(chr1=len(RECORDS["chr1"]), unplaced=len(RECORDS["*"])):
    return bp.layout_from_headers(
        [("assigned", "x/assigned_alignments.bam", HEADER_TEXT, [("chr1", chr1), ("chr19", 0)], unplaced)]
    )


def inputs(folder, chemistry="SC3Pv3-polyA", cells=(C1, C2)):
    os.makedirs(folder, exist_ok=True)
    paths = {k: os.path.join(folder, n) for k, n in (
        ("captures", "captures.preprocessing.tsv"), ("cell_barcodes", "barcodes.tsv.gz"),
        ("raw_barcodes", "raw_barcodes.tsv.gz"), ("droplets", "droplets.preprocessing.tsv.gz"))}
    with open(paths["captures"], "w") as handle:
        handle.write(f"capture_id\tchemistry_name\ncapA\t{chemistry}\n")
    with gzip.open(paths["cell_barcodes"], "wt") as handle:
        handle.write("".join(f"{c}-1\n" for c in cells))
    with gzip.open(paths["raw_barcodes"], "wt") as handle:
        handle.write("".join(f"{c}-1\n" for c in (C1, C2, D1, D2, B1, U1)))
    with gzip.open(paths["droplets"], "wt") as handle:
        handle.write("capture_id\tbarcode\n" + "".join(f"capA\t{c}-1\n" for c in sorted((C1, C2, B1, U1))))
    return paths


def run(acc, lay, order=None):
    chunks = {c.contig: c for c in bp.plan_chunks(lay)}
    results = {k: bp.read_records(RECORDS[k], chunks[k], lay, [acc]) for k in chunks}
    reads = bp.MergedCounts(1)
    merged = acc.empty()
    for k in order or list(results):
        (_, barcode_reads), states = results[k]
        reads.add(barcode_reads)
        merged = acc.merge(merged, states[0])
    series = pd.Series(reads.array()[:, 0], index=pd.Index(reads.keys(), dtype=object))
    return merged, bp.Context("capA", "assessed", lay, 1, series, pd.Index(sorted(series.index), dtype=object))


def write(acc, merged, context, folder):
    paths = {t: os.path.join(folder, t + (".tsv" if t == se.CAPTURES else ".tsv.gz")) for t in se.Accumulator.tables}
    os.makedirs(folder, exist_ok=True)
    acc.write(merged, context, paths, read_dictionary())
    assert check_qc_tables.check_files(list(paths.values())) == 0
    tables = {t: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False) for t, p in paths.items()}
    return tables, paths


def test_edits_and_lookup():
    codes = se.pack([C1])
    variants, src, kind = se.edit_variants(codes)
    found = set(zip(se.unpack(variants), kind.tolist()))
    assert (R_DEL, se.DELETION) in found and (inserted(C1, 5, "T"), se.INSERTION) in found
    assert se.unpack(se.pack([C1, D1])) == [C1, D1]
    # Deleting C1's base 14 (C) and reading T after it gives ...ACTT against ...ACT: one substitution
    # from C1 (a read Cell Ranger corrects to C1), so it is left out of the lookup.
    near = deleted(C1, 14, "T")
    assert (near, se.DELETION) in found and sum(a != b for a, b in zip(near, C1)) == 1
    entries = se.variant_entries(codes)
    kept = set(se.unpack(entries[0]))
    assert near not in kept and all(sum(a != b for a, b in zip(v, C1)) >= 2 for v in kept)
    lookup = se.build_lookup([[C1, C2], [D1, D2]])
    hit = lookup[R_DEL]
    assert isinstance(hit, int) and (hit >> 3) == 0 and ((hit >> 2) & 1) == se.DELETION
    assert (hit & 3) == 3  # C1 ends in T
    assert (lookup[deleted(D1, 2, "C")] >> 3) == 2  # D1 is reference 2: after the two cells


def test_classify():
    lookup = se.build_lookup([[C1, C2], [D1, D2]])
    cell, decoy = se.classify(lookup[R_DEL], "ACGTACGTACGT", 2)
    assert cell == [se.DELETED, 0, 1] and decoy is None
    assert se.classify(lookup[R_DEL], "ACGTACGTACGA", 2)[0][0] == se.DELETED_UNMARKED
    assert se.classify(lookup[R_DEL], None, 2)[0][0] == se.DELETED_UNMARKED
    ins = lookup[inserted(C1, 5, "T")]
    assert se.classify(ins, "TCGTACGTACGT", 2)[0][0] == se.INSERTED
    assert se.classify(ins, "ACGTACGTACGT", 2)[0][0] == se.INSERTED_UNMARKED
    # Two cells give one raw barcode: a deletion of cell 0 and an insertion of cell 1 (marked), and
    # a deletion of cell 3 (a decoy). The marked insertion wins; two cells at one class are ambiguous.
    hits = (0 << 3 | se.DELETION << 2 | 0, 1 << 3 | se.INSERTION << 2 | 2, 3 << 3 | se.DELETION << 2 | 1)
    cell, decoy = se.classify(hits, "GAAAAAAAAAAT", 3)
    assert cell == [se.INSERTED, 1, 1] and decoy == [se.DELETED, 3, 1]
    hits = (0 << 3 | se.DELETION << 2, 1 << 3 | se.DELETION << 2)
    assert se.classify(hits, "AAAAAAAAAAAT", 2)[0] == [se.DELETED, 0, 2]


def test_decoys():
    pool = [f"{b}-1" for b in (D1, D2, B1, U1, C1)]
    by_digest = sorted(pool, key=lambda b: hashlib.sha256(f"7:{b}".encode()).hexdigest())
    assert se.decoy_barcodes(pool, 2, 7) == sorted(by_digest[:2])
    assert se.decoy_barcodes(pool, 9, 7) == sorted(pool)


def test_no_cell_called():
    """Cell Ranger called no cell: no cell barcode to edit, so the capture row says
    precondition_not_met with its values empty, and the per-pair and per-cell tables are written
    with no row; all three are checked."""
    lay = layout()
    with tempfile.TemporaryDirectory() as tmp:
        acc = se.Accumulator({"decoy_seed": 1}, inputs(os.path.join(tmp, "in"), cells=()), lay)
        merged, context = run(acc, lay)
        tables, _ = write(acc, merged, context, os.path.join(tmp, "out"))
    assert tables[se.PAIRS].empty and tables[se.CELLS].empty
    row = tables[se.CAPTURES].iloc[0]
    assert row.satellite_edits_status == "precondition_not_met"
    assert (row.n_satellite_edit_cells, row.n_bam_reads_uncalled_examined) == ("", "")


def test_counts_and_tables():
    lay = layout()
    with tempfile.TemporaryDirectory() as tmp:
        acc = se.Accumulator({"decoy_seed": 1}, inputs(os.path.join(tmp, "in")), lay)
        assert acc.decoys == sorted([f"{D1}-1", f"{D2}-1"]) and acc.pool_size == 2
        merged, context = run(acc, lay)
        tables, _ = write(acc, merged, context, os.path.join(tmp, "out"))
    pairs = tables[se.PAIRS].set_index("source_barcode")
    assert list(tables[se.PAIRS].barcode) == [f"{B1}-1"] * 2  # the exact read gives no pair
    c1 = pairs.loc[f"{C1}-1"]
    assert (c1.is_source_decoy, c1.n_bam_reads_base_deleted, c1.n_bam_reads_base_inserted) == ("false", "1", "1")
    assert (c1.n_bam_molecules_base_deleted, c1.n_bam_molecules_base_inserted) == ("1", "0")
    d1 = pairs.loc[f"{D1}-1"]
    assert (d1.is_source_decoy, d1.n_bam_reads_base_deleted, d1.n_bam_molecules_base_deleted) == ("true", "1", "1")
    cells = tables[se.CELLS].set_index("barcode")
    a = cells.loc[f"{C1}-1"]
    assert (a.n_bam_reads_of_cell, a.n_bam_reads_dropped_as_base_deleted, a.share_bam_reads_dropped_as_base_edited) == ("1", "0", "0")
    assert (a.n_bam_molecules_in_edit_satellites, a.n_edit_satellite_barcodes) == ("1", "1")
    b = cells.loc[f"{C2}-1"]
    assert (b.n_bam_reads_of_cell, b.n_bam_reads_dropped_as_base_deleted, b.n_bam_reads_dropped_as_base_inserted) == ("0", "1", "1")
    assert b.share_bam_reads_dropped_as_base_edited == "1" and b.n_edit_satellite_barcodes == "0"
    row = tables[se.CAPTURES].iloc[0]
    expected = {
        "satellite_edits_status": "assessed", "n_satellite_edit_cells": "2", "n_satellite_edit_decoys": "2",
        "n_satellite_edit_decoy_pool": "2", "n_bam_reads_called_cells": "1",
        "n_bam_reads_uncalled_examined": "7", "n_bam_reads_uncalled_exact": "1", "n_bam_reads_dropped_examined": "2",
        "n_bam_reads_exact_base_deleted": "1", "n_bam_reads_exact_base_inserted": "0",
        "n_bam_reads_examined_without_raw_barcode": "1", "n_bam_reads_base_edit_ambiguous": "0",
        "n_bam_reads_uncalled_base_deleted": "1", "n_bam_reads_uncalled_base_deleted_unmarked": "1",
        "n_bam_reads_uncalled_base_inserted": "1", "n_bam_reads_uncalled_base_inserted_unmarked": "0",
        "n_bam_reads_uncalled_base_deleted_decoy": "1", "n_bam_reads_uncalled_base_inserted_decoy": "0",
        "n_bam_reads_dropped_base_deleted": "1", "n_bam_reads_dropped_base_inserted": "1",
        "n_bam_reads_dropped_base_deleted_decoy": "0",
        "n_bam_molecules_uncalled_base_deleted": "1", "n_bam_molecules_uncalled_base_inserted": "0",
        "n_bam_molecules_uncalled_base_deleted_decoy": "1",
    }
    assert {k: row[k] for k in expected} == expected


def test_merge_in_any_order_gives_the_same_bytes():
    lay = layout()
    contents = set()
    with tempfile.TemporaryDirectory() as tmp:
        paths_in = inputs(os.path.join(tmp, "in"))
        for k, order in enumerate(itertools.permutations(["chr1", "*"])):
            acc = se.Accumulator({}, paths_in, lay)
            merged, context = run(acc, lay, order=list(order))
            _, paths = write(acc, merged, context, os.path.join(tmp, str(k)))
            contents.add(tuple(open(p, "rb").read() for p in paths.values()))
    assert len(contents) == 1


class Untouchable(Record):
    def get_tag(self, name):
        raise AssertionError("a record of a capture that is not assessed must not be examined")

    has_tag = get_tag
    get_tags = get_tag


def _not_assessed(acc, lay, status="assessed"):
    state = acc.start_chunk(None)
    for record in (Untouchable(0, 91, [(M, 91)]), Untouchable(0, 91, [(M, 91)])):
        state.add(bp.ReadView(record, None, lay))
    merged = acc.merge(acc.empty(), state.result())
    context = bp.Context("capA", status, lay, 1, pd.Series({"A": 2}), pd.Index(["A"], dtype=object))
    with tempfile.TemporaryDirectory() as tmp:
        tables, _ = write(acc, merged, context, tmp)
    assert len(tables[se.PAIRS]) == 0 and len(tables[se.CELLS]) == 0
    row = tables[se.CAPTURES].iloc[0]
    assert set(row.drop(["capture_id", "satellite_edits_status"])) == {""}
    return row.satellite_edits_status


def test_other_chemistries_and_widths():
    lay = layout(chr1=2, unplaced=0)
    with tempfile.TemporaryDirectory() as tmp:
        assert se.Accumulator({}, inputs(tmp, chemistry="SC5P-R2"), lay).lookup  # 5' is assessed
        acc = se.Accumulator({}, inputs(tmp, chemistry="SFRP"), lay)
        assert acc.lookup == {}
        assert _not_assessed(acc, lay) == "precondition_not_met"
        acc = se.Accumulator({}, inputs(tmp, cells=("AAACCCAAGAAACA",)), lay)
        assert _not_assessed(acc, lay) == "precondition_not_met"


def test_without_a_bam():
    lay = bp.Layout([], {})
    acc = se.Accumulator({}, {}, lay)  # no input is declared, and none is read
    assert _not_assessed(acc, lay, status="bam_not_produced") == "bam_not_produced"


def test_whole_pass_with_one_and_two_processes():
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the whole-pass test is skipped")
        return
    header = {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 100000}, {"SN": "chr19", "LN": 10000}],
        "RG": [{"ID": GEX, "SM": "capA"}],
        "CO": ['library_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}'],
    }
    base = dict(NH=1, HI=1, nM=0, RG=GEX, UB="ACGTACGTACGT")
    records = [
        ("r1", "chr1", 100, 0, [(M, 91)], dict(base, CB=f"{C1}-1", CR=C1, UR="ACGTACGTACGT", xf=25)),
        ("r2", "chr1", 200, 0, [(M, 91)], dict(base, CB=f"{B1}-1", CR=R_DEL, UR="ACGTACGTACGT", xf=25)),
        ("r3", "chr19", 300, 0, [(M, 91)], dict(base, CB=f"{B1}-1", CR=inserted(C1, 5, "T"), UR="TCGTACGTACGA", xf=0)),
        ("r4", None, 0, 4, None, dict(base, CR=deleted(C2, 0, "A"), UR="CCGTACGTACGT", xf=0)),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, records, header)
        named = {"satellite_edits__" + k: v for k, v in inputs(os.path.join(tmp, "in")).items()}
        names = ["captures.preprocessing.bam_pass.tsv", se.PAIRS + ".tsv.gz", se.CELLS + ".tsv.gz", se.CAPTURES + ".tsv"]
        specs = [{"name": "satellite_edits", "settings": {"decoy_seed": 1}}]
        contents = []
        for processes in (1, 2):
            outputs = [os.path.join(tmp, str(processes), n) for n in names]
            bp.main([bam], outputs, "capA", specs, min_reads=1, processes=processes, named_inputs=named)
            assert check_qc_tables.check_files(outputs) == 0
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0] == contents[1]
        row = pd.read_csv(outputs[3], sep="\t", dtype=str, keep_default_na=False).iloc[0]
        assert (row.n_bam_reads_uncalled_base_deleted, row.n_bam_reads_uncalled_base_inserted,
                row.n_bam_reads_dropped_base_deleted, row.n_bam_molecules_uncalled_base_deleted) == ("1", "1", "1", "1")


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
