"""Tests of the satellite tables (workflow/scripts/qc_satellites.py).

Each test writes a small molecule file with h5py and a list of called cells. Barcodes are built so
that each relation occurs once: two substitutions, the same second block, the same first block and
an unrelated barcode, with a reversed-UMI match for the null, a palindromic UMI, a tie between two
sources and an antibody molecule that must not count. Needs no data. Run with pytest, or as a
script: `python .tests/unit/test_qc_satellites.py`. Needs h5py, numpy and pandas.
"""

import csv
import json
import os
import sys
import tempfile

import h5py
import numpy as np

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_satellites as sat  # noqa: E402

GENES = [("ENSG0", "Gene Expression"), ("ENSG1", "Gene Expression"), ("ENSG2", "Gene Expression"),
         ("ENSG3", "Gene Expression"), ("ADT0", "Antibody Capture")]
UMI_LENGTH = 12
V3 = "3M-february-2018_TRU"
V2 = "737K-august-2016"
V4 = "3M-3pgex-may-2023_TRU"

C1 = "AAAAAAACCCCCCCCC"   # called cells
C2 = "GGGGGGGTTTTTTTTT"
C3 = "AAAAAAACCCCCGGGG"
U1 = "AAAAATTCCCCCCCCC"   # C1 with two substitutions
U2 = "CCCCCCCTTTTTTTTT"   # C2's second block
U3 = "AAAAAAAGGGGGGGGG"   # C1's first block
U4 = "AAAAAAACCCCCCCAA"   # C1 with two substitutions; only a reversed UMI matches
U5 = "AAAAAAACCCCCCCCA"   # C1's first block, one molecule: under the floor
U6 = "TTTTTTTTTGGGGGGG"   # unrelated to every cell
U7 = "AAAAAAACCCCCCCGG"   # two substitutions from C1 and from C3: a tie


def umi(text, length=UMI_LENGTH):
    """A four-base UMI padded with the same number of As on each side to `length` bases (so a
    palindrome stays one and a reversal stays a reversal), 2-bit encoded, first base highest."""
    pad = "A" * ((length - len(text)) // 2)
    value = 0
    for base in pad + text + pad:
        value = value * 4 + "ACGT".index(base)
    return value


MOLECULES = {
    C1: [(0, "ACGT", 5), (1, "TTGA", 3), (0, "TTGA", 2), (2, "CCCC", 4), (2, "GATC", 6), (4, "AAAA", 9)],
    C2: [(3, "CAGT", 7), (1, "GGTA", 2)],
    C3: [(3, "GGGG", 3)],
    U1: [(0, "ACGT", 1), (1, "TTGA", 2), (2, "AAAA", 1)],
    U2: [(3, "CAGT", 1), (0, "CCCA", 1)],
    U3: [(2, "GATC", 1), (0, "ACGT", 1), (1, "GGTA", 1)],
    U4: [(0, "AGTT", 1), (2, "ACCA", 1)],
    U5: [(2, "CCCC", 1)],
    U6: [(3, "CAGT", 2), (1, "TGCA", 1)],
    U7: [(2, "CCCC", 2), (3, "GGGG", 1), (4, "AAAA", 1)],
}
CELLS = [C1, C2, C3]


def write_h5(path, molecules, whitelist=V3, gem_groups=None, umi_length=UMI_LENGTH):
    barcodes = sorted(molecules)
    rows = sorted(
        (b, g, umi(u, umi_length), r) for b, bc in enumerate(barcodes) for g, u, r in molecules[bc]
    )
    arr = np.array(rows, dtype=np.int64).reshape(-1, 4)
    groups = np.ones(len(arr), dtype=np.uint16) if gem_groups is None else np.array(gem_groups)
    metrics = {
        "chemistry_umi": [{"length": umi_length}],
        "chemistry_defs": {"Gene Expression": {"barcode": [{"whitelist": {"name": whitelist}}]}},
    }
    with h5py.File(path, "w") as h:
        h.create_dataset("barcodes", data=np.array(barcodes, dtype="S16"))
        h.create_dataset("barcode_idx", data=arr[:, 0].astype(np.uint64))
        h.create_dataset("feature_idx", data=arr[:, 1].astype(np.uint32))
        h.create_dataset("umi", data=arr[:, 2].astype(np.uint32))
        h.create_dataset("count", data=arr[:, 3].astype(np.uint32))
        h.create_dataset("gem_group", data=groups.astype(np.uint16))
        h.create_dataset("features/id", data=np.array([g for g, _ in GENES], dtype="S15"))
        h.create_dataset("features/feature_type", data=np.array([t for _, t in GENES], dtype="S20"))
        h.create_dataset("metrics_json", data=json.dumps(metrics))


EDIT_PAIR_COLUMNS = ("capture_id", "barcode", "source_barcode", "is_source_decoy", "n_bam_reads_base_deleted",
                     "n_bam_reads_base_inserted", "n_bam_molecules_base_deleted", "n_bam_molecules_base_inserted")
DECOY = "GTGTGTGTGTGTGTGT"
# The BAM routes: (barcode, source, is decoy, molecules deleted, molecules inserted). U6 traces to C2
# by deletion only; U1 gains an inserted molecule of C3 beside its two of C1; U2 gains two deleted
# molecules of C2 beside its second-block one, more than its two molecules (the sum is capped); U4
# has a decoy hit (the null); U5, under the floor, has one of C1; a barcode outside the molecule file
# has reads and no molecule.
EDIT_PAIRS = [
    (U6, C2, False, 2, 0), (U1, C3, False, 0, 1), (U2, C2, False, 2, 0), (U4, DECOY, True, 1, 0),
    (U5, C1, False, 1, 0), ("CCCCCCCCCCCCCCCC", C1, False, 0, 0),
]


def write_edits(tmp, status="assessed", pairs=EDIT_PAIRS):
    paths = (os.path.join(tmp, "droplet_pairs.preprocessing.satellite_edits.tsv.gz"),
             os.path.join(tmp, "captures.preprocessing.satellite_edits.tsv"))
    import gzip

    with gzip.open(paths[0], "wt") as handle:
        handle.write("\t".join(EDIT_PAIR_COLUMNS) + "\n")
        for b, s, decoy, d, i in pairs:
            handle.write(f"capA\t{b}-1\t{s}-1\t{'true' if decoy else 'false'}\t{d + 1}\t{i}\t{d}\t{i}\n")
    with open(paths[1], "w") as handle:
        handle.write(f"capture_id\tsatellite_edits_status\ncapA\t{status}\n")
    return paths


def run(tmp, whitelist=V3, umi_floor=2, chunk=1 << 24, gem_groups=None, umi_length=UMI_LENGTH, edits=None,
        cells_called=CELLS):
    h5 = os.path.join(tmp, "molecule_info.h5")
    cells = os.path.join(tmp, "barcodes.tsv")
    write_h5(h5, MOLECULES, whitelist, gem_groups, umi_length)
    with open(cells, "w") as handle:
        handle.write("".join(f"{c}-1\n" for c in cells_called))
    droplets = os.path.join(tmp, "droplets.preprocessing.satellites.tsv.gz")
    bins = os.path.join(tmp, "umi_bins.preprocessing.satellites.tsv")
    edit_pairs, edit_capture = edits or (None, None)
    sat.main(h5, cells, droplets, bins, "capA", umi_floor, chunk_molecules=chunk, edit_pairs=edit_pairs,
             edit_capture=edit_capture)
    assert check_qc_tables.check_files([droplets, bins]) == 0
    import gzip

    with gzip.open(droplets, "rt") as handle:
        rows = {r["barcode"]: r for r in csv.DictReader(handle, delimiter="\t")}
    with open(bins) as handle:
        bin_rows = {int(r["umi_bin_lower"]): r for r in csv.DictReader(handle, delimiter="\t")}
    return rows, bin_rows


def test_relations():
    codes = sat.pack_barcodes(np.array([C1, U1, U3, C2, U2, "TTTTTTTTTTTTTTTT"], dtype="S16"))
    a = codes[[0, 0, 3, 0]]
    b = codes[[1, 2, 4, 5]]
    assert list(sat.differences(a, b)) == [2, 9, 7, 16]
    assert list(sat.relation(a, b, 16, True)) == [0, 2, 1, sat.OTHER]
    assert list(sat.relation(a, b, 16, False)) == [0, sat.OTHER, sat.OTHER, sat.OTHER]
    assert sat.has_blocks(V3, 16) and sat.has_blocks(V2, 16) and not sat.has_blocks(V4, 16)


def test_block_whitelist():
    for chunk in (1 << 24, 3):  # one chunk, and chunks that split barcodes
        with tempfile.TemporaryDirectory() as tmp:
            rows, bins = run(tmp, chunk=chunk)
            # Uncalled candidates at the floor of 2: U1, U2, U3, U4, U6, U7 (U5 has one UMI).
            assert sorted(rows) == sorted(f"{u}-1" for u in (U1, U2, U3, U4, U6, U7))
            r = rows[f"{U1}-1"]
            assert (r["n_molecules_searched"], r["n_molecules_shared_two_substitutions"]) == ("3", "2")
            assert (r["n_molecules_traced"], r["source_barcode"], r["satellite_route"]) == ("2", f"{C1}-1", "two_substitutions")
            assert (r["n_reads_shared_in_satellite"], r["n_reads_shared_in_source"]) == ("3", "8")
            assert r["share_molecules_traced"] == "0.666667"
            r = rows[f"{U2}-1"]
            assert (r["n_molecules_shared_second_block"], r["source_barcode"], r["satellite_route"]) == ("1", f"{C2}-1", "second_block")
            r = rows[f"{U3}-1"]
            # Two molecules of C1 (first block, reported only); one of C2, unrelated, is other.
            assert (r["n_molecules_shared_first_block"], r["n_molecules_shared_other_barcode"]) == ("2", "1")
            assert (r["n_molecules_traced"], r["satellite_route"], r["n_molecules_traced_to_source"]) == ("0", "none", "")
            r = rows[f"{U4}-1"]
            # AGTT reversed is TTGA, which C1 holds for ENSG0; ACCA is a palindrome, out of the null.
            assert (r["n_molecules_traced"], r["n_molecules_traced_null"], r["satellite_route"]) == ("0", "1", "none")
            assert r["source_barcode"] == "" and r["n_molecules_traced_to_source"] == ""
            r = rows[f"{U6}-1"]
            assert (r["n_molecules_shared_other_barcode"], r["n_molecules_traced"]) == ("1", "0")
            r = rows[f"{U7}-1"]
            # One molecule each from C1 and C3; the antibody molecule is not searched.
            assert (r["n_molecules_searched"], r["n_satellite_sources"]) == ("2", "2")
            assert (r["source_barcode"], r["n_molecules_traced_to_source"]) == (f"{C1}-1", "1")
            # Bins: U5 (1 UMI, first block of C1) is below the floor; U1, U3 (3 UMIs) and U2, U4,
            # U6, U7 (2) in 2-4.
            one, two = bins[1], bins[2]
            assert (one["n_uncalled_barcodes_in_bin"], one["n_molecules_traced_in_bin"]) == ("1", "0")
            assert one["n_molecules_first_block_in_bin"] == "1"
            assert one["is_satellite_bin_below_floor"] == "true" and two["is_satellite_bin_below_floor"] == "false"
            assert (two["n_uncalled_barcodes_in_bin"], two["n_uncalled_molecules_in_bin"]) == ("6", "14")
            assert two["n_molecules_traced_in_bin"] == "5"
            assert (two["n_barcodes_route_two_substitutions_in_bin"], two["n_barcodes_route_second_block_in_bin"],
                    two["n_barcodes_untraced_in_bin"]) == ("2", "1", "3")
            # Four palindromic UMIs (AAAA, ACCA, CCCC, GGGG, padded) are left out of the null.
            assert two["n_molecules_null_searched_in_bin"] == "10" and two["n_molecules_traced_null_in_bin"] == "1"
            assert two["n_barcodes_half_traced_in_bin"] == "3"
            assert two["satellite_umi_length"] == "12" and two["bin_block_relations_status"] == "second_block_counted"
            assert (two["n_molecules_two_substitutions_null_in_bin"], two["n_molecules_second_block_null_in_bin"]) == ("1", "0")
            assert rows[f"{U1}-1"]["block_relations_status"] == "second_block_counted"
            assert bins[20]["n_uncalled_barcodes_in_bin"] == "0" and bins[20]["share_molecules_untraced_in_bin"] == ""
            # Without the BAM pass's tables the edit routes are not assessed and their columns empty.
            assert (r["edit_routes_status"], r["n_molecules_base_deleted"], r["n_molecules_base_inserted_null"]) == ("not_assessed", "", "")
            assert (two["bin_edit_routes_status"], two["n_molecules_base_deleted_in_bin"]) == ("not_assessed", "")


def test_no_cell_called():
    """Cell Ranger called no cell: every barcode at the floor is an uncalled candidate, none traces
    to a cell, and both tables are written and checked."""
    with tempfile.TemporaryDirectory() as tmp:
        rows, bins = run(tmp, cells_called=())
        assert len(rows) > 6 and {r["satellite_route"] for r in rows.values()} == {"none"}
        assert {r["n_molecules_traced"] for r in rows.values()} == {"0"}
        assert sum(int(b["n_molecules_traced_in_bin"]) for b in bins.values()) == 0


def test_edit_routes():
    with tempfile.TemporaryDirectory() as tmp:
        rows, bins = run(tmp, edits=write_edits(tmp))
    r = rows[f"{U6}-1"]
    assert (r["n_molecules_traced"], r["share_molecules_traced"], r["source_barcode"], r["satellite_route"]) == ("2", "1", f"{C2}-1", "base_deleted")
    assert (r["n_molecules_base_deleted"], r["n_molecules_traced_to_source"], r["n_reads_shared_in_satellite"]) == ("2", "2", "0")
    assert r["edit_routes_status"] == "assessed" and r["n_molecules_shared_other_barcode"] == "1"
    r = rows[f"{U1}-1"]  # two molecules of C1 by two substitutions, one of C3 inserted
    assert (r["n_molecules_traced"], r["n_satellite_sources"], r["source_barcode"], r["satellite_route"]) == ("3", "2", f"{C1}-1", "two_substitutions")
    assert (r["n_molecules_base_inserted"], r["n_reads_shared_in_satellite"]) == ("1", "3")
    r = rows[f"{U2}-1"]  # one second-block molecule and two deleted, capped at its two molecules
    assert (r["n_molecules_traced"], r["satellite_route"], r["n_molecules_traced_to_source"]) == ("2", "base_deleted", "2")
    r = rows[f"{U4}-1"]  # the reversed-UMI null and the decoy null, capped at two molecules
    assert (r["n_molecules_traced_null"], r["n_molecules_base_deleted_null"], r["n_molecules_traced"]) == ("2", "1", "0")
    one, two = bins[1], bins[2]
    assert (one["n_molecules_base_deleted_in_bin"], one["n_molecules_traced_in_bin"], one["n_barcodes_route_base_deleted_in_bin"]) == ("1", "1", "1")
    assert (two["n_molecules_traced_in_bin"], two["n_molecules_traced_null_in_bin"]) == ("9", "2")
    assert (two["n_barcodes_route_two_substitutions_in_bin"], two["n_barcodes_route_second_block_in_bin"],
            two["n_barcodes_route_base_deleted_in_bin"], two["n_barcodes_route_base_inserted_in_bin"]) == ("2", "0", "2", "0")
    assert (two["n_molecules_base_deleted_in_bin"], two["n_molecules_base_inserted_in_bin"], two["n_molecules_base_deleted_null_in_bin"]) == ("4", "1", "1")
    assert (two["n_barcodes_untraced_in_bin"], two["n_barcodes_half_traced_in_bin"], two["n_barcodes_half_traced_null_in_bin"]) == ("2", "4", "1")
    assert two["bin_edit_routes_status"] == "assessed"


def test_edit_routes_not_assessed_by_the_pass():
    with tempfile.TemporaryDirectory() as tmp:
        rows, bins = run(tmp, edits=write_edits(tmp, status="precondition_not_met"))
    r = rows[f"{U6}-1"]
    assert (r["edit_routes_status"], r["n_molecules_base_deleted"], r["satellite_route"]) == ("precondition_not_met", "", "none")
    assert bins[2]["n_molecules_traced_in_bin"] == "5"


def test_edit_source_must_be_a_cell():
    with tempfile.TemporaryDirectory() as tmp:
        try:
            run(tmp, edits=write_edits(tmp, pairs=[(U6, U1, False, 1, 0)]))
        except ValueError as err:
            assert "not a Cell Ranger cell" in str(err)
        else:
            raise AssertionError("a source that is not a cell was accepted")


def test_other_whitelist():
    with tempfile.TemporaryDirectory() as tmp:
        rows, bins = run(tmp, whitelist=V4)
        r = rows[f"{U2}-1"]
        assert r["block_relations_status"] == "not_assessed"
        assert r["n_molecules_shared_second_block"] == "" and r["n_molecules_shared_other_barcode"] == "1"
        assert r["satellite_route"] == "none"
        assert rows[f"{U1}-1"]["satellite_route"] == "two_substitutions"
        assert bins[2]["n_barcodes_route_second_block_in_bin"] == ""
        assert bins[2]["bin_block_relations_status"] == "not_assessed"


def test_short_umis_report_blocks():
    """With 10-base UMIs the block relations are reported and trace nothing."""
    with tempfile.TemporaryDirectory() as tmp:
        rows, bins = run(tmp, umi_length=10)
        r = rows[f"{U2}-1"]
        assert r["block_relations_status"] == "reported"
        assert (r["n_molecules_shared_second_block"], r["n_molecules_traced"], r["satellite_route"]) == ("1", "0", "none")
        r = rows[f"{U3}-1"]
        assert (r["n_molecules_shared_first_block"], r["n_molecules_traced"]) == ("2", "0")
        assert rows[f"{U1}-1"]["satellite_route"] == "two_substitutions"
        two = bins[2]
        assert (two["n_molecules_second_block_in_bin"], two["n_barcodes_route_second_block_in_bin"]) == ("1", "0")
        assert two["n_molecules_traced_in_bin"] == "4" and two["bin_block_relations_status"] == "reported"


def test_two_gem_groups_stop():
    with tempfile.TemporaryDirectory() as tmp:
        n = sum(len(v) for v in MOLECULES.values())
        try:
            run(tmp, gem_groups=[1] * (n - 1) + [2])
        except ValueError as err:
            assert "GEM group" in str(err)
        else:
            raise AssertionError("two GEM groups were accepted")


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for test in tests:
        test()
        print(f"ok {test.__name__}")
    print(f"{len(tests)} tests passed")
