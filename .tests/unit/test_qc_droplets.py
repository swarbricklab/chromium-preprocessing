"""Tests of the droplet table (workflow/scripts/qc_droplets.py) on a small synthetic capture.

Each test writes its own molecule file and raw matrix, so no fixture data is needed. Run with pytest,
or as a script: `python .tests/unit/test_qc_droplets.py`. Needs numpy, pandas, scipy and h5py.

The synthetic capture, with a UMI floor of 3:

  barcode  Gene Expression molecules (gene: reads, umi_type)   other   list            row?
  AAAA-1   G0: 1, 1;  G0: 4, 0;  G2: 2, 1                       2 AB    cell, predemux  at the floor
  ACGT-1   none (the raw matrix lists it with no count)         -       cell, predemux  through the lists
  CCCC-1   G1: 3, 1;  G1: 1, 1                                  -       -               below the floor: no
  GGGG-1   G2: 1, 0 (one molecule)                              -       cell            a cell under the floor
  TTTT-1   G0: 2, 1                                             -       -               below the floor: no
  TTTT-2   G0: 1, 1;  G1: 2, 1;  G1: 5, 0;  G2: 1, 0 (GEM 2)    1 AB    cell, predemux  above the floor

AB is an antibody feature: its molecules must not count anywhere.
"""

import gzip
import json
import os
import sys
import tempfile

import h5py
import numpy as np
import pandas as pd

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_droplets  # noqa: E402
import qc_io  # noqa: E402

FEATURES = ["Gene Expression", "Gene Expression", "Antibody Capture", "Gene Expression"]
G0, G1, AB, G2 = 0, 1, 2, 3
SEQUENCES = ["AAAA", "ACGT", "CCCC", "GGGG", "TTTT"]
# One tuple per molecule: (sequence index, GEM group, feature, reads, umi_type). Not in barcode order.
MOLECULES = [
    (4, 2, G1, 5, 0),
    (0, 1, G0, 1, 1),
    (0, 1, G0, 4, 0),
    (0, 1, G2, 2, 1),
    (0, 1, AB, 5, 1),
    (0, 1, AB, 5, 1),
    (2, 1, G1, 3, 1),
    (2, 1, G1, 1, 1),
    (3, 1, G2, 1, 0),
    (4, 1, G0, 2, 1),
    (4, 2, G0, 1, 1),
    (4, 2, G1, 2, 1),
    (4, 2, G2, 1, 0),
    (4, 2, AB, 9, 1),
]
RAW_BARCODES = ["AAAA-1", "ACGT-1", "CCCC-1", "GGGG-1", "TTTT-1", "TTTT-2"]
CELLS = ["AAAA-1", "ACGT-1", "GGGG-1", "TTTT-2"]
PREDEMUX = ["TTTT-2", "AAAA-1", "ACGT-1"]
FLOOR = 3
# Gene shares and sex markers need settings whose sets match these feature names; their values are
# tested in test_qc_gene_shares.py.
SETTINGS = {
    "gene_sets": {"mitochondrial": "^N0$", "ribosomal-protein": "^N1$", "haemoglobin": "^N3$", "malat1": "^N0$"},
    "top_genes": 2,
    "sex_markers": {"x_marker": "N0", "chry_markers": ["N1", "N3"]},
}
# The columns this file tests; later groups append theirs after them.
CORE_COLUMNS = 13


def write_molecule_info(path, molecules=MOLECULES, sequences=SEQUENCES, umi_type=True, introns=None):
    """A molecule file; introns, when given, is written as the metrics' include_introns."""
    columns = list(zip(*molecules))
    with h5py.File(path, "w") as handle:
        if introns is not None:
            handle["metrics_json"] = json.dumps({"analysis_parameters": {"include_introns": introns}})
        handle["barcodes"] = np.array(sequences, dtype="S")
        handle["barcode_idx"] = np.array(columns[0], dtype=np.uint64)
        handle["gem_group"] = np.array(columns[1], dtype=np.uint16)
        handle["feature_idx"] = np.array(columns[2], dtype=np.uint32)
        handle["count"] = np.array(columns[3], dtype=np.uint32)
        if umi_type:
            handle["umi_type"] = np.array(columns[4], dtype=np.uint32)
        handle.create_group("features")["feature_type"] = np.array(FEATURES, dtype="S")


def matrix_from_molecules(molecules=MOLECULES, raw_barcodes=RAW_BARCODES):
    """Dense features-by-barcodes UMI counts, as Cell Ranger builds the raw matrix."""
    dense = np.zeros((len(FEATURES), len(raw_barcodes)), dtype=np.int32)
    for seq, group, feature, _, _ in molecules:
        dense[feature, raw_barcodes.index(f"{SEQUENCES[seq]}-{group}")] += 1
    return dense


def write_matrix(path, dense, raw_barcodes=RAW_BARCODES):
    dense = np.asarray(dense, dtype=np.int32)
    data, indices, indptr = [], [], [0]
    for j in range(dense.shape[1]):
        rows = np.nonzero(dense[:, j])[0]
        indices.extend(rows)
        data.extend(dense[rows, j])
        indptr.append(len(indices))
    with h5py.File(path, "w") as handle:
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(raw_barcodes, dtype="S")
        group["data"] = np.array(data, dtype=np.int32)
        group["indices"] = np.array(indices, dtype=np.int64)
        group["indptr"] = np.array(indptr, dtype=np.int64)
        group["shape"] = np.array(dense.shape, dtype=np.int32)
        features = group.create_group("features")
        features["id"] = np.array([f"F{i}" for i in range(len(FEATURES))], dtype="S")
        features["name"] = np.array([f"N{i}" for i in range(len(FEATURES))], dtype="S")
        features["feature_type"] = np.array(FEATURES, dtype="S")


def write_list(path, barcodes):
    with gzip.open(path, "wt") as handle:
        handle.write("".join(f"{b}\n" for b in barcodes))
    return path


class Inputs:
    """The synthetic capture's files in a temporary folder."""

    def __init__(self, tmp, molecules=MOLECULES, raw_barcodes=RAW_BARCODES, dense=None, umi_type=True):
        self.mol = os.path.join(tmp, "molecule_info.h5")
        self.raw = os.path.join(tmp, "raw_feature_bc_matrix.h5")
        write_molecule_info(self.mol, molecules, umi_type=umi_type)
        if dense is None:
            dense = matrix_from_molecules(molecules, raw_barcodes)
        write_matrix(self.raw, dense, raw_barcodes)
        self.cells = write_list(os.path.join(tmp, "cells.tsv.gz"), CELLS)
        self.predemux = write_list(os.path.join(tmp, "predemux.tsv.gz"), PREDEMUX)

    def capture(self, predemux=True, floor=FLOOR):
        return qc_droplets.load_capture(
            "cap", self.mol, self.raw, self.cells, self.predemux if predemux else None, floor, SETTINGS
        )


def _expect_error(function, words):
    try:
        function()
    except ValueError as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected an error with {words!r}")


def _rows(table):
    return table.set_index("barcode")


def test_rows_are_the_union_of_floor_cells_and_predemux():
    with tempfile.TemporaryDirectory() as tmp:
        capture = Inputs(tmp).capture()
        table = qc_droplets.build_table(capture)
        assert list(table.columns) == [c.column for c in qc_io.read_dictionary()["droplets.preprocessing"]]
        # The floor keeps AAAA-1 (3 UMIs, at the floor) and TTTT-2; the lists add GGGG-1 and ACGT-1.
        # CCCC-1 (2 UMIs) and TTTT-1 (1 UMI) are below the floor and on no list.
        assert sorted(table["barcode"]) == ["AAAA-1", "ACGT-1", "GGGG-1", "TTTT-2"]
        assert (table["capture_id"] == "cap").all()


def test_values_count_gene_expression_only():
    with tempfile.TemporaryDirectory() as tmp:
        t = _rows(qc_droplets.build_table(Inputs(tmp).capture()))
        # AAAA-1: three Gene Expression molecules (two antibody molecules left out) in two genes.
        assert t.loc["AAAA-1", ["n_umi", "n_genes", "n_reads"]].tolist() == [3, 2, 7]
        assert np.isclose(t.loc["AAAA-1", "reads_per_umi"], 7 / 3)
        assert np.isclose(t.loc["AAAA-1", "share_molecules_one_read"], 1 / 3)
        assert np.isclose(t.loc["AAAA-1", "share_molecules_non_transcriptomic"], 1 / 3)
        # TTTT-2, GEM group 2: its own four molecules, not TTTT-1's, and not the antibody's 9 reads.
        assert t.loc["TTTT-2", ["n_umi", "n_genes", "n_reads"]].tolist() == [4, 3, 9]
        assert np.isclose(t.loc["TTTT-2", "share_molecules_one_read"], 2 / 4)
        assert np.isclose(t.loc["TTTT-2", "share_molecules_non_transcriptomic"], 2 / 4)
        # GGGG-1: one molecule with one read, umi_type 0.
        assert t.loc["GGGG-1", ["n_umi", "n_genes", "n_reads"]].tolist() == [1, 1, 1]
        assert t.loc["GGGG-1", "reads_per_umi"] == 1.0
        assert t.loc["GGGG-1", "share_molecules_one_read"] == 1.0
        assert t.loc["GGGG-1", "share_molecules_non_transcriptomic"] == 1.0


def test_a_listed_barcode_without_molecules_keeps_its_row_with_empty_shares():
    with tempfile.TemporaryDirectory() as tmp:
        t = _rows(qc_droplets.build_table(Inputs(tmp).capture()))
        assert t.loc["ACGT-1", ["n_umi", "n_genes", "n_reads"]].tolist() == [0, 0, 0]
        for column in ("reads_per_umi", "share_molecules_one_read", "share_molecules_non_transcriptomic"):
            assert np.isnan(t.loc["ACGT-1", column]), column


def test_umi_rank_ties_share_the_best_rank_whatever_the_order():
    with tempfile.TemporaryDirectory() as tmp:
        capture = Inputs(tmp).capture()
        rank = dict(zip(capture.barcodes, qc_droplets.umi_rank(capture.gex_umis)))
        # UMIs: TTTT-2 4, AAAA-1 3, CCCC-1 2, GGGG-1 1, TTTT-1 1, ACGT-1 0.
        assert rank == {"TTTT-2": 1, "AAAA-1": 2, "CCCC-1": 3, "GGGG-1": 4, "TTTT-1": 4, "ACGT-1": 6}
        t = _rows(qc_droplets.build_table(capture))
        assert t["umi_rank"].to_dict() == {"AAAA-1": 2, "ACGT-1": 6, "GGGG-1": 4, "TTTT-2": 1}
    # The raw matrix's barcodes in another order give each barcode the same rank.
    with tempfile.TemporaryDirectory() as tmp:
        reordered = RAW_BARCODES[::-1]
        capture = Inputs(tmp, raw_barcodes=reordered).capture()
        assert dict(zip(capture.barcodes, qc_droplets.umi_rank(capture.gex_umis))) == rank


def test_memberships_and_the_predemux_status():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Inputs(tmp)
        t = _rows(qc_droplets.build_table(inputs.capture()))
        assert t["is_cellranger_cell"].to_dict() == {"AAAA-1": True, "ACGT-1": True, "GGGG-1": True, "TTTT-2": True}
        assert t["is_predemux_kept"].to_dict() == {"AAAA-1": True, "ACGT-1": True, "GGGG-1": False, "TTTT-2": True}
        assert set(t["predemux_status"]) == {"assessed"}
        # At the floor counts as at or above it; the cell under the floor does not.
        assert t["is_at_or_above_umi_floor"].to_dict() == {"AAAA-1": True, "ACGT-1": False, "GGGG-1": False, "TTTT-2": True}

        # Predemux off: the column is empty, the status says why, and the rows are floor and cells.
        t = _rows(qc_droplets.build_table(inputs.capture(predemux=False)))
        assert sorted(t.index) == ["AAAA-1", "ACGT-1", "GGGG-1", "TTTT-2"]
        assert t["is_predemux_kept"].isna().all()
        assert set(t["predemux_status"]) == {"predemux_not_run"}

        # A floor of 1 adds CCCC-1 and TTTT-1.
        t = _rows(qc_droplets.build_table(inputs.capture(floor=1)))
        assert sorted(t.index) == ["AAAA-1", "ACGT-1", "CCCC-1", "GGGG-1", "TTTT-1", "TTTT-2"]


def test_disagreements_stop_the_rule():
    with tempfile.TemporaryDirectory() as tmp:
        dense = matrix_from_molecules()
        dense[G0, RAW_BARCODES.index("AAAA-1")] += 1
        inputs = Inputs(tmp, dense=dense)
        _expect_error(inputs.capture, "UMIs disagree between the raw matrix and the molecule file for 1 barcodes")
    with tempfile.TemporaryDirectory() as tmp:
        # An extra antibody UMI in the matrix does not count, so it is no disagreement.
        dense = matrix_from_molecules()
        dense[AB, RAW_BARCODES.index("CCCC-1")] += 1
        Inputs(tmp, dense=dense).capture()
    with tempfile.TemporaryDirectory() as tmp:
        # A raw matrix that writes GEM group 2 as -1 does not hold the molecule barcode TTTT-2.
        raw = ["AAAA-1", "ACGT-1", "CCCC-1", "GGGG-1", "TTTT-1"]
        dense = matrix_from_molecules(MOLECULES, RAW_BARCODES)[:, :5]
        inputs = Inputs(tmp, raw_barcodes=raw, dense=dense)
        _expect_error(inputs.capture, "are not barcodes of the raw matrix, such as TTTT-2")
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Inputs(tmp)
        write_list(inputs.cells, CELLS + ["GGGG-2"])
        _expect_error(inputs.capture, "1 of 5 Cell Ranger cells are not barcodes of the raw matrix")
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Inputs(tmp, umi_type=False)
        _expect_error(inputs.capture, "no umi_type dataset")
    with tempfile.TemporaryDirectory() as tmp:
        raw = RAW_BARCODES + ["AAAA-1"]
        dense = np.concatenate([matrix_from_molecules(), np.zeros((len(FEATURES), 1), dtype=np.int32)], axis=1)
        _expect_error(Inputs(tmp, raw_barcodes=raw, dense=dense).capture, "lists a barcode twice")


def test_end_to_end_writes_a_checked_deterministic_table():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Inputs(tmp)
        out = os.path.join(tmp, "qc", "cap", "droplets.preprocessing.tsv.gz")
        qc_droplets.main(inputs.mol, inputs.raw, inputs.cells, inputs.predemux, out, "cap", FLOOR, SETTINGS)
        assert check_qc_tables.check_files([out]) == 0
        first = open(out, "rb").read()
        qc_droplets.main(inputs.mol, inputs.raw, inputs.cells, inputs.predemux, out, "cap", FLOOR, SETTINGS)
        assert open(out, "rb").read() == first
        lines = gzip.decompress(first).decode("utf-8").splitlines()
        assert lines[0].split("\t")[:3] == ["capture_id", "barcode", "n_umi"]
        lines = ["\t".join(line.split("\t")[:CORE_COLUMNS]) for line in lines]
        assert lines[1:] == [
            "cap\tAAAA-1\t3\t2\t7\t2.33333\t0.333333\t0.333333\t2\ttrue\ttrue\tassessed\ttrue",
            "cap\tACGT-1\t0\t0\t0\t\t\t\t6\ttrue\ttrue\tassessed\tfalse",
            "cap\tGGGG-1\t1\t1\t1\t1\t1\t1\t4\ttrue\tfalse\tassessed\tfalse",
            "cap\tTTTT-2\t4\t3\t9\t2.25\t0.5\t0.5\t1\ttrue\ttrue\tassessed\ttrue",
        ]
        qc_droplets.main(inputs.mol, inputs.raw, inputs.cells, None, out, "cap", FLOOR, SETTINGS)
        assert check_qc_tables.check_files([out]) == 0
        lines = gzip.decompress(open(out, "rb").read()).decode("utf-8").splitlines()
        lines = ["\t".join(line.split("\t")[:CORE_COLUMNS]) for line in lines]
        assert lines[3] == "cap\tGGGG-1\t1\t1\t1\t1\t1\t1\t4\ttrue\t\tpredemux_not_run\tfalse"


def test_a_run_without_introns_leaves_the_non_transcriptomic_share_empty():
    """include_introns false in the molecule file's metrics: every counted molecule is
    transcriptomic by construction, so the share is empty, not 0; true or unrecorded, it is counted."""
    for introns, expected in ((None, 1 / 3), (True, 1 / 3), (False, None)):
        with tempfile.TemporaryDirectory() as tmp:
            inputs = Inputs(tmp)
            write_molecule_info(inputs.mol, introns=introns)
            assert qc_droplets.counts_introns(inputs.mol) is introns
            t = _rows(qc_droplets.build_table(inputs.capture()))
            share = t.loc["AAAA-1", "share_molecules_non_transcriptomic"]
            assert np.isnan(share) if expected is None else np.isclose(share, expected), (introns, share)
            assert np.isclose(t.loc["AAAA-1", "share_molecules_one_read"], 1 / 3)
            if introns is False:
                # umi_type is not needed then.
                write_molecule_info(inputs.mol, introns=False, umi_type=False)
                assert t["share_molecules_non_transcriptomic"].isna().all()
                inputs.capture()


def test_no_cell_called():
    """Cell Ranger called no cell (an empty list): the rows are the barcodes at the floor and the
    predemux list, no row is a cell, and the table is written and checked."""
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Inputs(tmp)
        write_list(inputs.cells, [])
        write_list(inputs.predemux, [])
        table = qc_droplets.build_table(inputs.capture())
        t = _rows(table)
        assert sorted(t.index) == ["AAAA-1", "TTTT-2"]
        assert not t["is_cellranger_cell"].any() and not t["is_predemux_kept"].any()
        assert set(t["predemux_status"]) == {"assessed"}
        out = os.path.join(tmp, "droplets.preprocessing.tsv.gz")
        qc_io.write_table(table, out, "droplets.preprocessing")
        assert check_qc_tables.check_files([out]) == 0


def test_molecule_pass_in_several_steps_gives_the_same_sums():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = Inputs(tmp)
        whole = qc_droplets.molecule_pass(inputs.mol)
        step = qc_droplets.CHUNK
        try:
            qc_droplets.CHUNK = 4
            stepped = qc_droplets.molecule_pass(inputs.mol)
        finally:
            qc_droplets.CHUNK = step
        assert list(whole[0]) == list(stepped[0])
        for a, b in zip(whole[1], stepped[1]):
            assert (a is None and b is None) or (a == b).all()


def test_optional_input():
    assert qc_droplets._optional([]) is None
    assert qc_droplets._optional(["a/barcodes.tsv.gz"]) == "a/barcodes.tsv.gz"
    assert qc_droplets._optional("a/barcodes.tsv.gz") == "a/barcodes.tsv.gz"


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
