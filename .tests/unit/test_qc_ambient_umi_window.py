"""Tests of the ambient profile over a UMI window (workflow/scripts/qc_ambient_umi_window.py), its
droplet flag and tables, and of the setting params.qc.ambient.umi-window. No data is needed: the
synthetic files of test_qc_ambient.py are written with these barcodes (UMI floor 5):

  barcode  Gene Expression UMIs                       total  Cell Ranger cell
  ACGA-1   G1 9                                       9      no
  ACGC-1   MT-CO1 4, G2 6                             10     no
  ACGG-1   G2 50, G3 30, MT-ND1 20                    100    no
  CCCC-1   G4 101                                     101    no
  AAAA-1   G1 25, G5 25                               50     yes
  TTTT-1   G6 300, G1 200                             500    yes
  GTTA-1   G1 3                                       3      no (under the floor)

With the default window [10, 100], the window holds ACGC-1 and ACGG-1: 9 and 101 UMIs are outside
it, and AAAA-1 is a Cell Ranger cell inside its range, so it is left out.

Run: python .tests/unit/test_qc_ambient_umi_window.py (needs numpy, pandas, scipy and h5py).
"""

import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "workflow", "scripts")))

import check_qc_tables  # noqa: E402
import qc_ambient_umi_window as umi_window  # noqa: E402
import qc_droplets  # noqa: E402
import test_qc_ambient as base  # noqa: E402
import test_qc_settings  # noqa: E402

UMIS = {
    "ACGA-1": {"G1": 9},
    "ACGC-1": {"MT-CO1": 4, "G2": 6},
    "ACGG-1": {"G2": 50, "G3": 30, "MT-ND1": 20},
    "CCCC-1": {"G4": 101},
    "AAAA-1": {"G1": 25, "G5": 25},
    "TTTT-1": {"G6": 300, "G1": 200},
    "GTTA-1": {"G1": 3},
}
assert base.CELLS == ["AAAA-1", "TTTT-1"] and base.FLOOR == 5


def capture(tmp, window=None):
    mol, raw, cells = base.write_inputs(tmp, umis=UMIS)
    settings = base.settings() if window is None else base.settings(ambient_umi_window=window)
    return qc_droplets.load_capture("cap", mol, raw, cells, None, base.FLOOR, settings)


def _expect_error(function, words, error=ValueError):
    try:
        function()
    except error as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected an error with {words!r}")


def test_the_window_ends_are_included_and_cells_left_out():
    with tempfile.TemporaryDirectory() as tmp:
        c = capture(tmp)
        flag = qc_droplets.build_table(c).set_index("barcode")["is_in_ambient_umi_window"].to_dict()
        # 9 and 101 UMIs are outside, 10 and 100 inside; the cell of 50 UMIs is left out.
        assert flag == {
            "AAAA-1": False, "ACGA-1": False, "ACGC-1": True, "ACGG-1": True, "CCCC-1": False, "TTTT-1": False,
        }
        assert c.ambient_umi_window.n_cells_in_range == 1
        # The default is sc_pileup's [10, 100]; a window of [9, 101] takes both neighbours in.
        c = capture(tmp, window=[9, 101])
        assert sorted(np.asarray(c.barcodes)[c.ambient_umi_window.in_window]) == ["ACGA-1", "ACGC-1", "ACGG-1", "CCCC-1"]


def test_profile_tables():
    with tempfile.TemporaryDirectory() as tmp:
        c = capture(tmp)
        genes = qc_droplets.build_ambient_umi_window_gene_table(c).set_index("ambient_umi_window_gene_name")
        # Every Gene Expression gene is listed, zeros included; the antibody is not.
        assert sorted(genes.index) == ["G1", "G2", "G3", "G4", "G5", "G6", "MT-CO1", "MT-ND1"]
        assert genes["n_ambient_umi_window_umi_on_gene"].to_dict() == {
            "G1": 0, "G2": 56, "G3": 30, "G4": 0, "G5": 0, "G6": 0, "MT-CO1": 4, "MT-ND1": 20,
        }
        assert genes["ambient_umi_window_rank_of_gene"].dropna().to_dict() == {"G2": 1, "G3": 2, "MT-ND1": 3, "MT-CO1": 4}
        assert sorted(genes.index[genes["is_ambient_umi_window_commonest_gene"]]) == ["G2", "G3", "MT-ND1"]
        assert np.isclose(genes["share_ambient_umi_window_umi_on_gene"].sum(), 1)
        cells = genes["share_cells_umi_on_gene_beside_ambient_umi_window"]
        assert np.allclose(cells[["G1", "G5", "G6"]], [225 / 550, 25 / 550, 300 / 550]) and cells["G2"] == 0
        row = qc_droplets.build_ambient_umi_window_capture_table(c).iloc[0]
        assert row["ambient_umi_window_profile_status"] == "assessed"
        assert [row["ambient_umi_window_min_umi"], row["ambient_umi_window_max_umi"]] == [10, 100]
        assert [row["n_barcodes_in_ambient_umi_window"], row["n_umi_in_ambient_umi_window"]] == [2, 110]
        assert row["mean_umi_per_ambient_umi_window_barcode"] == 55
        assert row["n_cellranger_cells_in_ambient_umi_window_range"] == 1
        assert row["share_ambient_umi_window_umi_from_barcodes_above_100_umi"] == 0
        assert [row["n_ambient_umi_window_commonest_genes"], row["n_mitochondrial_ambient_umi_window_commonest_genes"]] == [3, 1]
        assert np.isclose(row["share_ambient_umi_window_umi_mitochondrial"], 24 / 110)
        assert np.isclose(row["share_ambient_umi_window_umi_commonest_genes"], 106 / 110)
        # A wider window takes CCCC-1 in, whose UMIs are above 100.
        row = qc_droplets.build_ambient_umi_window_capture_table(capture(tmp, window=[10, 200])).iloc[0]
        assert np.isclose(row["share_ambient_umi_window_umi_from_barcodes_above_100_umi"], 101 / 211)


def test_an_empty_window_has_no_coverage():
    with tempfile.TemporaryDirectory() as tmp:
        c = capture(tmp, window=[600, 700])
        assert len(qc_droplets.build_ambient_umi_window_gene_table(c)) == 0
        row = qc_droplets.build_ambient_umi_window_capture_table(c).iloc[0]
        assert row["ambient_umi_window_profile_status"] == "no_coverage"
        assert [row["n_barcodes_in_ambient_umi_window"], row["n_umi_in_ambient_umi_window"]] == [0, 0]
        for column in ("mean_umi_per_ambient_umi_window_barcode", "n_ambient_umi_window_commonest_genes",
                       "share_ambient_umi_window_umi_mitochondrial", "share_ambient_umi_window_umi_from_barcodes_above_100_umi"):
            assert row.isna()[column], column
        assert not qc_droplets.build_table(c)["is_in_ambient_umi_window"].any()


def test_a_window_is_refused_unless_it_starts_at_the_floor_or_above():
    assert umi_window.check_umi_window([10, 100], 10) == (10, 100)
    assert umi_window.check_umi_window((10, 10), 1) == (10, 10)
    _expect_error(lambda: umi_window.check_umi_window([9, 100], 10), "under the UMI floor of 10")
    _expect_error(lambda: umi_window.check_umi_window([100, 10], 1), "starts above its end")
    for wrong in ([10], [10, 100, 1000], [10.0, 100], [True, 100], "10,100"):
        _expect_error(lambda: umi_window.check_umi_window(wrong, 1), "two whole numbers")
    with tempfile.TemporaryDirectory() as tmp:
        _expect_error(lambda: capture(tmp, window=[4, 100]), "under the UMI floor of 5")
    # The workflow refuses the same windows when it reads the config, before any job.
    setting = test_qc_settings.smk_function("qc_ambient_umi_window_setting")
    names = setting.__globals__
    names["WorkflowError"] = ValueError
    names["QC_UMI_FLOOR"] = 10
    for window, words in (([5, 100], "under params.qc.umi-floor (10)"), ([100, 10], "starts above its end"),
                          ([10, 100.5], "two whole numbers")):
        names["QC_SETTINGS"] = {"ambient": {"umi-window": window}}
        _expect_error(setting, words)
    names["QC_SETTINGS"] = {"ambient": {"umi-window": [10, 100]}}
    assert setting() == [10, 100]
    assert test_qc_settings.smk_dict("QC_DEFAULTS")["ambient"]["umi-window"] == [10, 100]


def test_end_to_end_tables_are_checked_with_the_cells_share_compared():
    with tempfile.TemporaryDirectory() as tmp:
        mol, raw, cells = base.write_inputs(tmp, umis=UMIS)
        names = {
            "output": "droplets.preprocessing.tsv.gz",
            "ambient_genes_output": "genes.preprocessing.ambient_rank_window.tsv.gz",
            "ambient_capture_output": "captures.preprocessing.ambient_rank_window.tsv",
            "ambient_umi_window_genes_output": "genes.preprocessing.ambient_umi_window.tsv.gz",
            "ambient_umi_window_capture_output": "captures.preprocessing.ambient_umi_window.tsv",
        }
        out = {k: os.path.join(tmp, "qc", "cap", v) for k, v in names.items()}

        def run():
            qc_droplets.main(mol, raw, cells, None, capture_id="cap", umi_floor=base.FLOOR,
                             settings=base.settings(), **out)
            return {k: open(p, "rb").read() for k, p in out.items()}

        first = run()
        # The table check compares share_cells_umi_on_gene_beside_ambient_umi_window with its same_as
        # column of the rank window's gene table, gene by gene.
        assert check_qc_tables.check_files(list(out.values())) == 0
        assert run() == first
        pairs = [p for p in check_qc_tables.same_as_pairs(check_qc_tables.read_dictionary())
                 if p[1] == "share_cells_umi_on_gene_beside_ambient_umi_window"]
        assert pairs == [("genes.preprocessing.ambient_umi_window", "share_cells_umi_on_gene_beside_ambient_umi_window",
                          "genes.preprocessing.ambient_rank_window", "share_cells_umi_on_gene")]


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items())
             if name.startswith("test_") and callable(f) and f.__module__ == __name__]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
