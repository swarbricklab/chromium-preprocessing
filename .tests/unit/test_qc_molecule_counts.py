"""Tests of the molecule counts of the droplet table, the molecule counts per UMI bin
(umi_bins.preprocessing.molecules), the sex markers' capture row (captures.preprocessing.sex_markers)
and the barcode-list paths of the capture table. No data is needed: the synthetic capture of
test_qc_droplets.py is reused, with the mitochondrial gene set N0 (feature G0) and a UMI floor of 3.

  barcode  Gene Expression molecules (gene: reads, umi_type)   cell   UMIs  bin
  AAAA-1   G0: 1, 1;  G0: 4, 0;  G2: 2, 1                       yes    3     3 to 4
  ACGT-1   none                                                 yes    0     0
  CCCC-1   G1: 3, 1;  G1: 1, 1                                  no     2     2
  GGGG-1   G2: 1, 0                                             yes    1     1
  TTTT-1   G0: 2, 1                                             no     1     1
  TTTT-2   G0: 1, 1;  G1: 2, 1;  G1: 5, 0;  G2: 1, 0 (GEM 2)    yes    4     3 to 4

Run: python .tests/unit/test_qc_molecule_counts.py (needs numpy, pandas, scipy and h5py).
"""

import gzip
import os
import sys
import tempfile

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "workflow", "scripts")))

import check_qc_tables  # noqa: E402
import qc_captures  # noqa: E402
import qc_droplets  # noqa: E402
import test_qc_droplets as base  # noqa: E402

SETTINGS = base.SETTINGS  # mitochondrial gene set ^N0$ (feature G0); sex markers N0, then N1 and N3


def _droplets(capture):
    return qc_droplets.build_table(capture).set_index("barcode")


def _bins(capture):
    return qc_droplets.build_molecule_bin_table(capture).set_index("umi_bin_lower")


def _expect_error(function, words):
    try:
        function()
    except ValueError as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected an error with {words!r}")


def test_droplet_counts_and_the_shares_they_give():
    with tempfile.TemporaryDirectory() as tmp:
        t = _droplets(base.Inputs(tmp).capture())
        columns = [
            "n_molecules_one_read",
            "n_molecules_non_transcriptomic",
            "n_molecules_off_mitochondrial",
            "n_molecules_non_transcriptomic_off_mitochondrial",
        ]
        # AAAA-1: two G0 molecules (one with one read, one umi_type 0) and one G2 molecule.
        assert t.loc["AAAA-1", columns].tolist() == [1, 1, 1, 0]
        assert t.loc["AAAA-1", "share_molecules_non_transcriptomic_off_mitochondrial"] == 0
        # TTTT-2: G0 (one read) is on the set; G1 (5 reads, umi_type 0) and G2 (one read, umi_type 0) are off it.
        assert t.loc["TTTT-2", columns].tolist() == [2, 2, 3, 2]
        assert np.isclose(t.loc["TTTT-2", "share_molecules_non_transcriptomic_off_mitochondrial"], 2 / 3)
        assert t.loc["GGGG-1", columns].tolist() == [1, 1, 1, 1]
        # A listed barcode with no molecule: counts 0, shares empty.
        assert t.loc["ACGT-1", columns].tolist() == [0, 0, 0, 0]
        assert np.isnan(t.loc["ACGT-1", "share_molecules_non_transcriptomic_off_mitochondrial"])
        # The existing shares are the new counts over n_umi; the denominator is n_umi less the set.
        filled = t["n_umi"] > 0
        f = t[filled]
        assert np.allclose(f["share_molecules_one_read"], f["n_molecules_one_read"] / f["n_umi"])
        assert np.allclose(f["share_molecules_non_transcriptomic"], f["n_molecules_non_transcriptomic"] / f["n_umi"])
        assert (t["n_molecules_off_mitochondrial"] == t["n_umi"] - t["n_umi_mitochondrial"]).all()
        assert t.loc[~filled, "share_molecules_one_read"].isna().all()


def test_a_run_without_introns_leaves_the_non_transcriptomic_counts_empty():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = base.Inputs(tmp)
        base.write_molecule_info(inputs.mol, introns=False, umi_type=False)
        capture = inputs.capture()
        t = _droplets(capture)
        for column in (
            "n_molecules_non_transcriptomic",
            "n_molecules_non_transcriptomic_off_mitochondrial",
            "share_molecules_non_transcriptomic_off_mitochondrial",
        ):
            assert t[column].isna().all(), column
        assert t.loc["TTTT-2", ["n_molecules_one_read", "n_molecules_off_mitochondrial"]].tolist() == [2, 3]
        b = _bins(capture)
        assert b["n_molecules_non_transcriptomic_in_bin"].isna().all()
        assert b["n_molecules_non_transcriptomic_of_cellranger_cells_in_bin"].isna().all()
        assert int(b["n_umi_mitochondrial_in_bin"].sum()) == 4
        out = os.path.join(tmp, "umi_bins.preprocessing.molecules.tsv")
        qc_droplets.write_table(qc_droplets.build_molecule_bin_table(capture), out, qc_droplets.MOLECULE_BIN_TABLE)
        assert check_qc_tables.check_files([out]) == 0


def test_disagreements_stop_the_rule():
    with tempfile.TemporaryDirectory() as tmp:
        # One of AAAA-1's G0 UMIs written on G2 in the matrix: its total agrees, its set count does not.
        dense = base.matrix_from_molecules()
        column = base.RAW_BARCODES.index("AAAA-1")
        dense[base.G0, column] -= 1
        dense[base.G2, column] += 1
        _expect_error(base.Inputs(tmp, dense=dense).capture,
                      "UMIs on the mitochondrial gene set disagree between the raw matrix and the molecule file for 1 barcodes")
    with tempfile.TemporaryDirectory() as tmp:
        # A molecule file whose Gene Expression features are not the raw matrix's, by id.
        inputs = base.Inputs(tmp)
        with h5py.File(inputs.mol, "a") as handle:
            handle["features"]["id"] = np.array(["F0", "F9", "F2", "F3"], dtype="S")
        _expect_error(inputs.capture, "are not the raw matrix's 3, in the same order")
    with tempfile.TemporaryDirectory() as tmp:
        inputs = base.Inputs(tmp)
        with h5py.File(inputs.mol, "a") as handle:
            handle["features"]["id"] = np.array(["F0", "F1", "F2", "F3"], dtype="S")
        inputs.capture()  # the same ids are accepted


def test_molecule_pass_with_the_set_in_several_steps_gives_the_same_sums():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = base.Inputs(tmp)
        mask = np.array([True, False, False, False])  # G0, AB, then G2 are off the set
        whole = qc_droplets.molecule_pass(inputs.mol, mask)
        step = qc_droplets.CHUNK
        try:
            qc_droplets.CHUNK = 3
            stepped = qc_droplets.molecule_pass(inputs.mol, mask)
        finally:
            qc_droplets.CHUNK = step
        assert whole[1].n_mitochondrial is not None
        for a, b in zip(whole[1], stepped[1]):
            assert (a == b).all()
        # The antibody feature is never counted, even when the mask marks it.
        marked = qc_droplets.molecule_pass(inputs.mol, np.array([True, False, True, False]))[1]
        assert (marked.n_mitochondrial == whole[1].n_mitochondrial).all()


def test_bins_count_every_barcode_and_the_cells_apart():
    with tempfile.TemporaryDirectory() as tmp:
        capture = base.Inputs(tmp).capture()
        b = _bins(capture)
        # Bins of the floor 3: 0, 1, 2, 3 to 4, 5 to 9, 10 to 19 and so on.
        assert list(b.index[:6]) == [0, 1, 2, 3, 5, 10]
        assert b.loc[1, ["n_reads_in_bin", "n_reads_of_cellranger_cells_in_bin"]].tolist() == [3, 1]
        assert b.loc[1, ["n_molecules_one_read_in_bin", "n_molecules_one_read_of_cellranger_cells_in_bin"]].tolist() == [1, 1]
        assert b.loc[1, ["n_umi_mitochondrial_in_bin", "n_umi_mitochondrial_of_cellranger_cells_in_bin"]].tolist() == [1, 0]
        assert b.loc[2, ["n_reads_in_bin", "n_reads_of_cellranger_cells_in_bin"]].tolist() == [4, 0]
        assert b.loc[3, ["n_reads_in_bin", "n_reads_of_cellranger_cells_in_bin"]].tolist() == [16, 16]
        assert b.loc[3, "n_molecules_non_transcriptomic_in_bin"] == 3
        assert (b.loc[5:].drop(columns="capture_id") == 0).all().all()
        # The bins add up to the capture's totals, counted here from the molecules themselves.
        gex = [m for m in base.MOLECULES if m[2] != base.AB]
        assert int(b["n_reads_in_bin"].sum()) == sum(m[3] for m in gex) == 23
        assert int(b["n_molecules_one_read_in_bin"].sum()) == sum(m[3] == 1 for m in gex)
        assert int(b["n_molecules_non_transcriptomic_in_bin"].sum()) == sum(m[4] == 0 for m in gex)
        assert int(b["n_umi_mitochondrial_in_bin"].sum()) == sum(m[2] == base.G0 for m in gex)
        # The cells' columns add up to the droplet table's sums over Cell Ranger's cells.
        t = _droplets(capture)
        cells = t[t["is_cellranger_cell"]]
        for droplet_column, bin_column in (
            ("n_reads", "n_reads_of_cellranger_cells_in_bin"),
            ("n_molecules_one_read", "n_molecules_one_read_of_cellranger_cells_in_bin"),
            ("n_molecules_non_transcriptomic", "n_molecules_non_transcriptomic_of_cellranger_cells_in_bin"),
            ("n_umi_mitochondrial", "n_umi_mitochondrial_of_cellranger_cells_in_bin"),
        ):
            assert int(cells[droplet_column].sum()) == int(b[bin_column].sum()), bin_column


def test_sex_marker_capture_row():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = base.Inputs(tmp)
        row = qc_droplets.build_sex_marker_capture_table(inputs.capture()).iloc[0]
        assert row["sex_marker_genes_in_reference"] == "N0,N1,N3"
        assert [row["n_sex_marker_genes_listed"], row["n_sex_marker_genes_in_reference"]] == [3, 3]
        # A chrY marker the reference lacks is listed and not found; the sex marker table has no row for it.
        settings = dict(SETTINGS, sex_markers={"x_marker": "N0", "chry_markers": ["NX", "N3"]})
        capture = qc_droplets.load_capture(
            "cap", inputs.mol, inputs.raw, inputs.cells, inputs.predemux, base.FLOOR, settings
        )
        row = qc_droplets.build_sex_marker_capture_table(capture).iloc[0]
        assert row["sex_marker_genes_in_reference"] == "N0,N3"
        assert [row["n_sex_marker_genes_listed"], row["n_sex_marker_genes_in_reference"]] == [3, 2]
        markers = qc_droplets.build_sex_marker_table(capture)
        assert set(markers["sex_marker_gene_name"]) <= {"N0", "N3"}


def test_end_to_end_writes_checked_deterministic_tables():
    with tempfile.TemporaryDirectory() as tmp:
        inputs = base.Inputs(tmp)
        folder = os.path.join(tmp, "qc", "cap")
        out = {
            "output": "droplets.preprocessing.tsv.gz",
            "sex_markers_output": "droplets.preprocessing.sex_markers.tsv.gz",
            "ambient_genes_output": "genes.preprocessing.ambient_rank_window.tsv.gz",
            "ambient_capture_output": "captures.preprocessing.ambient_rank_window.tsv",
            "molecule_bins_output": "umi_bins.preprocessing.molecules.tsv",
            "sex_marker_capture_output": "captures.preprocessing.sex_markers.tsv",
        }
        out = {k: os.path.join(folder, v) for k, v in out.items()}
        settings = dict(SETTINGS, ambient_rank_window={"first_rank": 2, "last_rank": 5})

        def run():
            qc_droplets.main(inputs.mol, inputs.raw, inputs.cells, inputs.predemux, capture_id="cap",
                             umi_floor=base.FLOOR, settings=settings, **out)
            return {k: open(p, "rb").read() for k, p in out.items()}

        first = run()
        assert check_qc_tables.check_files(list(out.values())) == 0
        assert run() == first
        lines = first["molecule_bins_output"].decode("utf-8").splitlines()
        assert lines[0].split("\t")[:2] == ["capture_id", "umi_bin_lower"]
        assert lines[4] == "cap\t3\t16\t16\t3\t3\t3\t3\t3\t3"
        assert first["sex_marker_capture_output"].decode("utf-8").splitlines()[1] == "cap\tN0,N1,N3\t3\t3"
        header = gzip.decompress(first["output"]).decode("utf-8").splitlines()[0].split("\t")
        assert "share_molecules_non_transcriptomic_off_mitochondrial" in header


def test_capture_table_paths_are_relative_to_the_results_folder():
    assert qc_captures.relative_path("/r/count/filtered/c/barcodes.tsv.gz", "/r") == "count/filtered/c/barcodes.tsv.gz"
    assert qc_captures.relative_path("res/predemux/c/barcodes.tsv.gz", "res/") == "predemux/c/barcodes.tsv.gz"
    assert not os.path.isabs(qc_captures.relative_path("/r/a/../b.tsv.gz", "/r"))
    import test_qc_captures as captures_base

    with tempfile.TemporaryDirectory() as tmp:
        for predemux in (np.array(["B0-1", "B4-1"]), None):
            row, _, _ = captures_base._row(predemux)
            # _row passes no list paths: the row then holds them empty, and a predemux-off row stays empty.
            assert row["filtered_barcodes_path"] is None and row["predemux_barcodes_path"] is None
        umis = np.array([30, 12, 9, 0, 3], dtype=np.int64)
        barcodes = np.array([f"B{i}-1" for i in range(5)])
        facts = {"version": "cellranger-9.0.1", "include_introns": True, "reference": {"genomes": ["GRCh38"]}}
        metrics = {
            "chemistry_defs": {
                "Gene Expression": {
                    "name": "SC3Pv3-polyA",
                    "description": "Single Cell 3' v3 (polyA)",
                    "barcode": [{"length": 16}],
                    "umi": [{"length": 12}],
                }
            },
            "gem_groups": {"1": {"force_cells": None, "recovered_cells": None}},
        }
        web = ({k: 0.01 for _, k in qc_captures.WEB_SUMMARY_VALUES}, "count")
        for predemux, expected in ((np.array(["B0-1"]), "predemux/capA/barcodes.tsv.gz"), (None, None)):
            row, _, _ = qc_captures.capture_row(
                "capA", "count", barcodes, umis, np.array(["B0-1", "B2-1"]), predemux, facts, metrics, web,
                "h5/captures/capA/raw_feature_bc_matrix.h5", 10,
                filtered_barcodes_path="count/filtered/capA/barcodes.tsv.gz",
                predemux_barcodes_path="predemux/capA/barcodes.tsv.gz",
            )
            assert row["filtered_barcodes_path"] == "count/filtered/capA/barcodes.tsv.gz"
            assert row["predemux_barcodes_path"] == expected
            path = os.path.join(tmp, "captures.preprocessing.tsv")
            qc_captures.write_table(qc_captures.build_table(row), path, qc_captures.TABLE)
            assert check_qc_tables.check_files([path]) == 0


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
