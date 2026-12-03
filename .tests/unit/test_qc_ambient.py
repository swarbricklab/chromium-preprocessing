"""Tests of the ambient profile (workflow/scripts/qc_ambient.py) and of the ambient RNA columns and tables that
qc_droplets.py writes, on a small synthetic capture. No fixture data is needed. Run with pytest, or as
a script: `python .tests/unit/test_qc_ambient.py`. Needs numpy, pandas, scipy and h5py.

The synthetic capture (UMI floor 5; ambient RNA rank window set to ranks 3 to 6; 3 commonest genes). Gene
ids are chosen so that their order differs from the names' order. AB is an antibody feature.

  barcode  UMIs per gene                          UMIs  rank  window?  list
  AAAA-1   G1 10, G2 10, G6 10, MT-CO1 2           32     1   no       cell
  ACGA-1   G6 6                                     6     2   no       (tied at 6, first by name)
  ACGC-1   MT-CO1 3, G1 2, G2 1                     6     3   yes      (tied at 6)
  ACGG-1   MT-CO1 2, MT-ND1 1, G1 1, G3 2           6     4   yes      (tied at 6)
  CCCC-1   G2 2, G3 1, G4 1                         4     5   yes      under the floor, no row
  GTTA-1   G4 1, G5 1                               2     6   yes      (tied at 2, first by name)
  GTTC-1   G1 2                                     2     7   no       (tied at 2)
  GTTG-1   MT-ND1 1, G2 1                           2     8   no       (tied at 2)
  TTTA-1   none                                     0     9   no
  TTTT-1   AB 3 (no Gene Expression UMI)            0    10   no       cell

The window's profile: MT-CO1 5; G1, G2 and G3 3 each; G4 2; G5 and MT-ND1 1 each; 18 UMIs. With
ties broken by gene_id (G2 ENSG01, G3 ENSG02, G1 ENSG03), the ranks are MT-CO1, G2, G3, G1, G4, G5,
MT-ND1, and the 3 commonest genes are MT-CO1, G2 and G3. G6 and the other genes with no UMI in the
window have a row with 0 UMIs, a share of 0 and no rank.
"""

import gzip
import json
import os
import re
import sys
import tempfile

import h5py
import numpy as np
import pandas as pd
import scipy.sparse

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "workflow", "scripts"))

import check_qc_tables  # noqa: E402
import qc_droplets  # noqa: E402
import qc_ambient  # noqa: E402

GENE_EXPRESSION, ANTIBODY = "Gene Expression", "Antibody Capture"
GENES = {  # name: gene_id
    "MT-CO1": "ENSG09",
    "MT-ND1": "ENSG10",
    "G1": "ENSG03",
    "G2": "ENSG01",
    "G3": "ENSG02",
    "G4": "ENSG04",
    "G5": "ENSG05",
    "G6": "ENSG06",
    "AB": "AB01",
}
NAMES = list(GENES)
UMIS = {
    "AAAA-1": {"G1": 10, "G2": 10, "G6": 10, "MT-CO1": 2},
    "ACGA-1": {"G6": 6},
    "ACGC-1": {"MT-CO1": 3, "G1": 2, "G2": 1},
    "ACGG-1": {"MT-CO1": 2, "MT-ND1": 1, "G1": 1, "G3": 2},
    "CCCC-1": {"G2": 2, "G3": 1, "G4": 1},
    "GTTA-1": {"G4": 1, "G5": 1},
    "GTTC-1": {"G1": 2},
    "GTTG-1": {"MT-ND1": 1, "G2": 1},
    "TTTA-1": {},
    "TTTT-1": {"AB": 3},
}
CELLS = ["AAAA-1", "TTTT-1"]
FLOOR = 5
WINDOW = {"first_rank": 3, "last_rank": 6}
SETTINGS = {
    "gene_sets": {"mitochondrial": "^MT-", "ribosomal-protein": "^G4$", "haemoglobin": "^G5$", "malat1": "^G6$"},
    "top_genes": 50,
    "sex_markers": {"x_marker": "G1", "chry_markers": ["G2"]},
    "ambient_commonest_genes": 3,
    "ambient_rank_window": WINDOW,
}
CHEMISTRY_3P_V3 = "Single Cell 3' v3 (polyA)"


def settings(**changes):
    out = dict(SETTINGS)
    out.update(changes)
    return out


def write_inputs(tmp, barcodes=None, umis=UMIS, metrics=None):
    """The molecule file, raw matrix and cell list; barcodes sets the order of the raw matrix's
    barcodes and of the molecule file's barcode list. metrics: the molecule file's metrics_json."""
    barcodes = list(umis) if barcodes is None else list(barcodes)
    dense = np.zeros((len(NAMES), len(barcodes)), dtype=np.int32)
    for j, barcode in enumerate(barcodes):
        for name, n in umis[barcode].items():
            dense[NAMES.index(name), j] = n
    types = [ANTIBODY if name == "AB" else GENE_EXPRESSION for name in NAMES]
    csc = scipy.sparse.csc_matrix(dense)
    raw = os.path.join(tmp, "raw_feature_bc_matrix.h5")
    with h5py.File(raw, "w") as handle:
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(barcodes, dtype="S")
        group["data"] = csc.data.astype(np.int32)
        group["indices"] = csc.indices.astype(np.int64)
        group["indptr"] = csc.indptr.astype(np.int64)
        group["shape"] = np.array(dense.shape, dtype=np.int32)
        features = group.create_group("features")
        features["id"] = np.array([GENES[n] for n in NAMES], dtype="S")
        features["name"] = np.array(NAMES, dtype="S")
        features["feature_type"] = np.array(types, dtype="S")
    sequences = [b.split("-")[0] for b in barcodes]
    barcode_idx, feature_idx = [], []
    for j in range(len(barcodes)):
        for i in range(len(NAMES)):
            barcode_idx += [j] * int(dense[i, j])
            feature_idx += [i] * int(dense[i, j])
    mol = os.path.join(tmp, "molecule_info.h5")
    with h5py.File(mol, "w") as handle:
        handle["barcodes"] = np.array(sequences, dtype="S")
        handle["barcode_idx"] = np.array(barcode_idx, dtype=np.uint64)
        handle["gem_group"] = np.ones(len(barcode_idx), dtype=np.uint16)
        handle["feature_idx"] = np.array(feature_idx, dtype=np.uint32)
        handle["count"] = np.ones(len(barcode_idx), dtype=np.uint32)
        handle["umi_type"] = np.ones(len(barcode_idx), dtype=np.uint32)
        handle.create_group("features")["feature_type"] = np.array(types, dtype="S")
        if metrics is not None:
            handle["metrics_json"] = json.dumps(metrics)
    cells = os.path.join(tmp, "cells.tsv.gz")
    with gzip.open(cells, "wt") as handle:
        handle.write("".join(f"{b}\n" for b in CELLS))
    return mol, raw, cells


def capture(tmp, chosen=None, **kwargs):
    mol, raw, cells = write_inputs(tmp, **kwargs)
    return qc_droplets.load_capture("cap", mol, raw, cells, None, FLOOR, chosen or settings())


def ambient_columns(c):
    t = qc_droplets.build_table(c).set_index("barcode")
    return t[["n_umi", "n_umi_ambient_commonest_genes", "share_umi_ambient_commonest_genes", "is_in_ambient_rank_window",
              "ambient_commonest_genes_status"]]


def capture_row(c):
    return qc_droplets.build_ambient_capture_table(c).iloc[0]


def _expect_error(function, words):
    try:
        function()
    except ValueError as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected an error with {words!r}")


def full_sort_window(umis, barcodes, first_rank, last_rank):
    """The window by a full sort: UMIs descending, then barcode ascending, positions first-1 to last-1."""
    barcodes = np.asarray(barcodes)
    name_rank = np.empty(len(barcodes), dtype=np.int64)
    name_rank[np.argsort(barcodes, kind="stable")] = np.arange(len(barcodes))
    order = np.lexsort((name_rank, -np.asarray(umis, dtype=np.int64)))
    in_window = np.zeros(len(umis), dtype=bool)
    in_window[order[first_rank - 1 : last_rank]] = True
    return in_window


# --- the window ------------------------------------------------------------------------------


def test_chemistry_rank_window_follows_cell_ranger():
    # cell_calling.get_empty_drops_range of Cell Ranger 9.0.1, without probe barcodes.
    for description in (CHEMISTRY_3P_V3, "Single Cell 3' v2", "Single Cell 5' R2-only", "Single Cell 5' PE", ""):
        assert qc_ambient.chemistry_rank_window(description) == (45_001, 90_000), description
    for description in ("Single Cell 3' v3 HT (polyA)", "Single Cell 5' HT", "Single Cell 3' v4 (polyA)",
                        "Single Cell 3' v4 (CS1)", "Single Cell 5' R2-only v3", "Single Cell 5' PE v3"):
        assert qc_ambient.chemistry_rank_window(description) == (80_001, 160_000), description
    assert qc_ambient.chemistry_rank_window("Single Cell 3' v3 LT") == (4_501, 9_000)


def test_ties_at_both_bounds():
    umis = [32, 6, 6, 6, 4, 2, 2, 2, 0, 0]
    barcodes = ["AAAA-1", "ACGG-1", "ACGA-1", "ACGC-1", "CCCC-1", "GTTG-1", "GTTA-1", "GTTC-1", "TTTA-1", "TTTT-1"]
    w = qc_ambient.rank_window(umis, barcodes, 3, 6)
    assert sorted(np.asarray(barcodes)[w.in_window]) == ["ACGC-1", "ACGG-1", "CCCC-1", "GTTA-1"]
    assert (w.umi_at_first, w.n_tied_at_first, w.n_tied_at_first_in_window) == (6, 3, 2)
    assert (w.umi_at_last, w.n_tied_at_last, w.n_tied_at_last_in_window) == (2, 3, 1)
    assert w.n_with_umi == 4


def test_one_tie_spanning_both_bounds_and_barcodes_without_umi():
    umis = [5] + [1] * 8 + [0] * 3
    barcodes = [f"B{i:02d}-1" for i in range(12)][::-1]
    w = qc_ambient.rank_window(umis, barcodes, 3, 5)
    # The eight barcodes of 1 UMI hold ranks 2 to 9; ranks 3 to 5 are the 2nd to 4th of them by name.
    tied = sorted(np.asarray(barcodes)[1:9])
    assert sorted(np.asarray(barcodes)[w.in_window]) == tied[1:4]
    assert (w.umi_at_first, w.n_tied_at_first, w.n_tied_at_first_in_window) == (1, 8, 3)
    assert (w.umi_at_last, w.n_tied_at_last, w.n_tied_at_last_in_window) == (1, 8, 3)
    # A window that reaches the barcodes without a UMI holds them, and n_with_umi leaves them out.
    w = qc_ambient.rank_window(umis, barcodes, 8, 11)
    assert w.in_window.sum() == 4 and w.n_with_umi == 2
    assert (w.umi_at_first, w.umi_at_last, w.n_tied_at_last, w.n_tied_at_last_in_window) == (1, 0, 3, 2)


def test_window_smaller_than_the_matrix_and_beyond_it():
    umis, barcodes = [3, 2, 1], ["A-1", "C-1", "G-1"]
    w = qc_ambient.rank_window(umis, barcodes, 2, 10)  # the raw matrix ends inside the window
    assert w.in_window.tolist() == [False, True, True]
    assert (w.umi_at_first, w.umi_at_last) == (2, 1)
    w = qc_ambient.rank_window(umis, barcodes, 4, 10)  # it ends before the window starts
    assert not w.in_window.any() and w.n_with_umi == 0
    assert w.umi_at_first is None and w.n_tied_at_last is None


def test_tie_rule_against_a_full_sort_and_a_shuffled_order():
    rng = np.random.default_rng(7)
    for trial in range(60):
        n = int(rng.integers(1, 400))
        umis = rng.choice([0, 1, 1, 2, 3, 5, 8, 40], size=n)
        barcodes = np.array(["".join(rng.choice(list("ACGT"), 6)) + f"-{rng.integers(1, 3)}" for _ in range(n)])
        barcodes = np.unique(barcodes)
        umis = umis[: len(barcodes)]
        n = len(barcodes)
        first = int(rng.integers(1, n + 3))
        last = int(rng.integers(first, n + 5))
        expected = full_sort_window(umis, barcodes, first, last)
        got = qc_ambient.rank_window(umis, barcodes, first, last)
        assert (got.in_window == expected).all(), (trial, first, last)
        shuffle = rng.permutation(n)
        again = qc_ambient.rank_window(umis[shuffle], barcodes[shuffle], first, last)
        assert set(barcodes[shuffle][again.in_window]) == set(barcodes[got.in_window])
        assert again[3:] == got[3:]


# --- the profile, the columns and the tables -------------------------------------------------


def test_ambient_columns_of_the_droplet_table():
    with tempfile.TemporaryDirectory() as tmp:
        t = ambient_columns(capture(tmp))
    assert t.index.tolist() == ["AAAA-1", "ACGA-1", "ACGC-1", "ACGG-1", "TTTT-1"]
    assert (t["ambient_commonest_genes_status"] == "assessed").all()
    # Commonest genes MT-CO1, G2 and G3.
    assert t.loc["AAAA-1", "n_umi_ambient_commonest_genes"] == 12
    assert np.isclose(t.loc["AAAA-1", "share_umi_ambient_commonest_genes"], 12 / 32)
    assert t.loc["ACGC-1", "n_umi_ambient_commonest_genes"] == 4
    assert t.loc["ACGG-1", "n_umi_ambient_commonest_genes"] == 4
    assert t["is_in_ambient_rank_window"].tolist() == [False, False, True, True, False]


def test_a_barcode_without_the_commonest_genes_has_zero():
    with tempfile.TemporaryDirectory() as tmp:
        t = ambient_columns(capture(tmp))
    # ACGA-1 holds only G6, which has no UMI in the window: 0 UMIs and a share of 0 on the ambient RNA's genes.
    assert t.loc["ACGA-1", "n_umi"] == 6
    assert t.loc["ACGA-1", "n_umi_ambient_commonest_genes"] == 0
    assert t.loc["ACGA-1", "share_umi_ambient_commonest_genes"] == 0.0


def test_a_barcode_with_no_umi_has_zero_and_an_empty_share():
    with tempfile.TemporaryDirectory() as tmp:
        t = ambient_columns(capture(tmp))
    assert t.loc["TTTT-1", "n_umi"] == 0
    assert t.loc["TTTT-1", "n_umi_ambient_commonest_genes"] == 0
    assert np.isnan(t.loc["TTTT-1", "share_umi_ambient_commonest_genes"])


def test_gene_table_ranks_and_ties():
    with tempfile.TemporaryDirectory() as tmp:
        g = qc_droplets.build_ambient_gene_table(capture(tmp)).set_index("ambient_rank_window_gene_name")
    ranked = g[g["ambient_rank_window_rank_of_gene"].notna()]
    assert ranked.sort_values("ambient_rank_window_rank_of_gene").index.tolist() == ["MT-CO1", "G2", "G3", "G1", "G4", "G5", "MT-ND1"]
    assert ranked["n_ambient_rank_window_umi_on_gene"].to_dict() == {"MT-CO1": 5, "MT-ND1": 1, "G1": 3, "G2": 3, "G3": 3, "G4": 2, "G5": 1}
    # Every Gene Expression gene has a row, and no feature of another type: a gene with no UMI in
    # the window has 0 UMIs, a share of 0, no rank, and is not a commonest gene.
    assert set(g.index) == {name for name in NAMES if name != "AB"}
    unranked = g[g["ambient_rank_window_rank_of_gene"].isna()]
    assert "G6" in unranked.index and len(unranked) == len(g) - 7
    assert (unranked["n_ambient_rank_window_umi_on_gene"] == 0).all()
    assert (unranked["share_ambient_rank_window_umi_on_gene"] == 0).all()
    assert not unranked["is_ambient_rank_window_commonest_gene"].any()
    assert np.isclose(g["share_ambient_rank_window_umi_on_gene"].sum(), 1.0)
    assert np.isclose(g.loc["MT-CO1", "share_ambient_rank_window_umi_on_gene"], 5 / 18)
    # G1 ties G2 and G3 at 3 UMIs and is left out of the 3 commonest by its gene_id.
    assert set(g.index[g["is_ambient_rank_window_commonest_gene"]]) == {"MT-CO1", "G2", "G3"}
    # More commonest genes than the profile holds: every gene with a UMI in the window, and no other.
    with tempfile.TemporaryDirectory() as tmp:
        c = capture(tmp, settings(ambient_commonest_genes=50))
        every = qc_droplets.build_ambient_gene_table(c)
        assert (every["is_ambient_rank_window_commonest_gene"] == every["ambient_rank_window_rank_of_gene"].notna()).all()
        assert every["is_ambient_rank_window_commonest_gene"].sum() == 7
        assert capture_row(c)["n_ambient_rank_window_commonest_genes"] == 7


def test_capture_row():
    with tempfile.TemporaryDirectory() as tmp:
        row = capture_row(capture(tmp, metrics={"chemistry_description": CHEMISTRY_3P_V3}))
    assert row["ambient_rank_window_profile_status"] == "assessed"
    assert row["ambient_rank_window_chemistry_raw"] == CHEMISTRY_3P_V3
    assert row["ambient_rank_window_bounds_source"] == "config"
    assert (row["ambient_rank_window_first_rank"], row["ambient_rank_window_last_rank"]) == (3, 6)
    assert (row["n_barcodes_in_ambient_rank_window"], row["n_barcodes_with_umi_in_ambient_rank_window"]) == (4, 4)
    assert row["n_umi_in_ambient_rank_window"] == 18 and np.isclose(row["mean_umi_per_ambient_rank_window_barcode"], 4.5)
    assert (row["n_umi_at_ambient_rank_window_first_rank"], row["n_barcodes_tied_at_ambient_rank_window_first_rank"],
            row["n_tied_barcodes_in_ambient_rank_window_at_first_rank"]) == (6, 3, 2)
    assert (row["n_umi_at_ambient_rank_window_last_rank"], row["n_barcodes_tied_at_ambient_rank_window_last_rank"],
            row["n_tied_barcodes_in_ambient_rank_window_at_last_rank"]) == (2, 3, 1)
    assert (row["n_ambient_rank_window_commonest_genes"], row["n_mitochondrial_ambient_rank_window_commonest_genes"]) == (3, 1)
    assert np.isclose(row["share_ambient_rank_window_umi_mitochondrial"], 6 / 18)
    assert np.isclose(row["share_ambient_rank_window_umi_commonest_genes"], 11 / 18)


def test_a_window_beyond_the_raw_matrix_gives_an_empty_profile_with_a_status():
    # No window setting: the chemistry's ranks 45,001 to 90,000, beyond the 10 barcodes here.
    with tempfile.TemporaryDirectory() as tmp:
        c = capture(tmp, settings(ambient_rank_window=None), metrics={"chemistry_description": CHEMISTRY_3P_V3})
        t = ambient_columns(c)
        g = qc_droplets.build_ambient_gene_table(c)
        row = capture_row(c)
    assert (t["ambient_commonest_genes_status"] == "precondition_not_met").all()
    assert t["n_umi_ambient_commonest_genes"].isna().all() and t["share_umi_ambient_commonest_genes"].isna().all()
    assert not t["is_in_ambient_rank_window"].any()
    assert len(g) == 0
    assert row["ambient_rank_window_profile_status"] == "precondition_not_met"
    assert row["ambient_rank_window_bounds_source"] == "chemistry"
    assert (row["ambient_rank_window_first_rank"], row["ambient_rank_window_last_rank"]) == (45_001, 90_000)
    assert (row["n_barcodes_in_ambient_rank_window"], row["n_umi_in_ambient_rank_window"]) == (0, 0)
    for column in ("mean_umi_per_ambient_rank_window_barcode", "n_umi_at_ambient_rank_window_first_rank",
                   "n_barcodes_tied_at_ambient_rank_window_last_rank", "n_ambient_rank_window_commonest_genes",
                   "share_ambient_rank_window_umi_mitochondrial"):
        assert pd.isna(row[column]), column


def test_a_window_of_barcodes_without_umi_has_no_coverage():
    with tempfile.TemporaryDirectory() as tmp:
        c = capture(tmp, settings(ambient_rank_window={"first_rank": 9, "last_rank": 10}))
        row = capture_row(c)
        assert len(qc_droplets.build_ambient_gene_table(c)) == 0
    assert row["ambient_rank_window_profile_status"] == "no_coverage"
    assert (row["n_barcodes_in_ambient_rank_window"], row["n_barcodes_with_umi_in_ambient_rank_window"]) == (2, 0)
    assert (row["n_umi_at_ambient_rank_window_first_rank"], row["n_barcodes_tied_at_ambient_rank_window_first_rank"]) == (0, 2)
    assert pd.isna(row["share_ambient_rank_window_umi_commonest_genes"])


def test_read_chemistry():
    with tempfile.TemporaryDirectory() as tmp:
        mol, _, _ = write_inputs(tmp)
        assert qc_ambient.read_chemistry(mol) == ""
    with tempfile.TemporaryDirectory() as tmp:
        defs = {"Gene Expression": {"description": "Single Cell 5' R2-only"},
                "Antibody Capture": {"description": "Single Cell 3' v3 (polyA)"}}
        mol, _, _ = write_inputs(tmp, metrics={"chemistry_description": "other", "chemistry_defs": defs})
        # Several definitions: the Gene Expression one, as Cell Ranger's cell calling reads it.
        assert qc_ambient.read_chemistry(mol) == "Single Cell 5' R2-only"
    with tempfile.TemporaryDirectory() as tmp:
        mol, _, _ = write_inputs(tmp, metrics={"chemistry_defs": {"Gene Expression": {"description": "Single Cell 3' v3 LT"}}})
        assert qc_ambient.read_chemistry(mol) == "Single Cell 3' v3 LT"


def test_settings():
    checked = qc_droplets.check_settings({k: v for k, v in SETTINGS.items() if not k.startswith("ambient_")})
    assert checked["ambient_commonest_genes"] == qc_ambient.COMMONEST_GENES_DEFAULT == 20
    assert checked["ambient_rank_window"] is None
    _expect_error(lambda: qc_droplets.check_settings(settings(ambient_commonest_genes=0)), "at least 1")
    _expect_error(lambda: qc_ambient.check_rank_window({"first_rank": 0, "last_rank": 5}), "1 <= first rank")
    _expect_error(lambda: qc_ambient.check_rank_window({"first_rank": 6, "last_rank": 5}), "1 <= first rank")
    assert qc_ambient.check_rank_window({"first_rank": "2", "last_rank": 2}) == {"first_rank": 2, "last_rank": 2}


def test_module_default_of_the_commonest_genes():
    text = open(os.path.join(ROOT, "workflow", "rules", "qc.smk"), encoding="utf-8").read()
    assert int(re.search(r'^\s*"ambient_commonest_genes": (\d+),', text, re.M).group(1)) == qc_ambient.COMMONEST_GENES_DEFAULT


def _write_all(tmp, barcodes=None):
    mol, raw, cells = write_inputs(tmp, barcodes=barcodes, metrics={"chemistry_description": CHEMISTRY_3P_V3})
    out = {name: os.path.join(tmp, "qc", "cap", name) for name in (
        "droplets.preprocessing.tsv.gz", "droplets.preprocessing.sex_markers.tsv.gz",
        "genes.preprocessing.ambient_rank_window.tsv.gz", "captures.preprocessing.ambient_rank_window.tsv")}
    qc_droplets.main(mol, raw, cells, None, out["droplets.preprocessing.tsv.gz"], "cap", FLOOR, settings(),
                     out["droplets.preprocessing.sex_markers.tsv.gz"], out["genes.preprocessing.ambient_rank_window.tsv.gz"],
                     out["captures.preprocessing.ambient_rank_window.tsv"])
    return out


def _text(path):
    data = open(path, "rb").read()
    return (gzip.decompress(data) if path.endswith(".gz") else data).decode("utf-8").splitlines()


def test_end_to_end_tables_are_checked_deterministic_and_independent_of_barcode_order():
    with tempfile.TemporaryDirectory() as tmp:
        out = _write_all(tmp)
        assert check_qc_tables.check_files(list(out.values())) == 0
        first = {k: open(p, "rb").read() for k, p in out.items()}
        out = _write_all(tmp)
        assert {k: open(p, "rb").read() for k, p in out.items()} == first
        genes = _text(out["genes.preprocessing.ambient_rank_window.tsv.gz"])
        row = _text(out["captures.preprocessing.ambient_rank_window.tsv"])
        droplets = _text(out["droplets.preprocessing.tsv.gz"])
    # The last column is each gene's share of the UMIs pooled over the cells: AAAA-1's 32 (TTTT-1 has none).
    assert genes == [
        "capture_id\tgene_id\tambient_rank_window_gene_name\tn_ambient_rank_window_umi_on_gene\tshare_ambient_rank_window_umi_on_gene\tambient_rank_window_rank_of_gene\tis_ambient_rank_window_commonest_gene\tshare_cells_umi_on_gene",
        "cap\tENSG01\tG2\t3\t0.166667\t2\ttrue\t0.3125",
        "cap\tENSG02\tG3\t3\t0.166667\t3\ttrue\t0",
        "cap\tENSG03\tG1\t3\t0.166667\t4\tfalse\t0.3125",
        "cap\tENSG04\tG4\t2\t0.111111\t5\tfalse\t0",
        "cap\tENSG05\tG5\t1\t0.0555556\t6\tfalse\t0",
        "cap\tENSG06\tG6\t0\t0\t\tfalse\t0.3125",
        "cap\tENSG09\tMT-CO1\t5\t0.277778\t1\ttrue\t0.0625",
        "cap\tENSG10\tMT-ND1\t1\t0.0555556\t7\tfalse\t0",
    ]
    header, values = row[0].split("\t"), row[1].split("\t")
    assert dict(zip(header, values)) == {
        "capture_id": "cap", "ambient_rank_window_profile_status": "assessed", "ambient_rank_window_chemistry_raw": CHEMISTRY_3P_V3,
        "ambient_rank_window_bounds_source": "config", "ambient_rank_window_first_rank": "3", "ambient_rank_window_last_rank": "6",
        "n_barcodes_in_ambient_rank_window": "4", "n_barcodes_with_umi_in_ambient_rank_window": "4", "n_umi_in_ambient_rank_window": "18",
        "mean_umi_per_ambient_rank_window_barcode": "4.5", "n_umi_at_ambient_rank_window_first_rank": "6",
        "n_barcodes_tied_at_ambient_rank_window_first_rank": "3", "n_tied_barcodes_in_ambient_rank_window_at_first_rank": "2",
        "n_umi_at_ambient_rank_window_last_rank": "2", "n_barcodes_tied_at_ambient_rank_window_last_rank": "3",
        "n_tied_barcodes_in_ambient_rank_window_at_last_rank": "1", "n_ambient_rank_window_commonest_genes": "3",
        "n_mitochondrial_ambient_rank_window_commonest_genes": "1", "share_ambient_rank_window_umi_mitochondrial": "0.333333",
        "share_ambient_rank_window_umi_commonest_genes": "0.611111",
        # The window (ACGC-1, ACGG-1, CCCC-1, GTTA-1) has no barcode above 100 UMIs and two at or above the floor of 5.
        "share_ambient_rank_window_umi_from_barcodes_above_100_umi": "0",
        "n_barcodes_in_ambient_rank_window_at_or_above_umi_floor": "2",
    }
    header = droplets[0].split("\t")
    at = header.index("n_umi_ambient_commonest_genes")
    assert header[at:at + 4] == ["n_umi_ambient_commonest_genes", "share_umi_ambient_commonest_genes", "is_in_ambient_rank_window",
                                 "ambient_commonest_genes_status"]
    tail = {line.split("\t")[1]: line.split("\t")[at:at + 4] for line in droplets[1:]}
    assert tail == {
        "AAAA-1": ["12", "0.375", "false", "assessed"],
        "ACGA-1": ["0", "0", "false", "assessed"],
        "ACGC-1": ["4", "0.666667", "true", "assessed"],
        "ACGG-1": ["4", "0.666667", "true", "assessed"],
        "TTTT-1": ["0", "", "false", "assessed"],
    }
    # The raw matrix's barcodes in another order give the same bytes.
    rng = np.random.default_rng(3)
    for _ in range(5):
        shuffled = list(np.array(list(UMIS))[rng.permutation(len(UMIS))])
        with tempfile.TemporaryDirectory() as tmp:
            out = _write_all(tmp, barcodes=shuffled)
            assert {k: open(p, "rb").read() for k, p in out.items()} == first


def test_no_cell_called():
    """Cell Ranger called no cell: the ambient tables are written, checked and the same as with
    cells, since the rank window does not read the cell list; only the gene table's share of the
    cells' UMIs is empty."""
    with tempfile.TemporaryDirectory() as tmp:
        out = _write_all(tmp)
        with_cells = {k: open(p, "rb").read() for k, p in out.items()}
        with gzip.open(os.path.join(tmp, "cells.tsv.gz"), "wt") as handle:
            handle.write("")
        mol, raw = os.path.join(tmp, "molecule_info.h5"), os.path.join(tmp, "raw_feature_bc_matrix.h5")
        names = list(out)
        qc_droplets.main(mol, raw, os.path.join(tmp, "cells.tsv.gz"), None, out[names[0]], "cap", FLOOR,
                         settings(), out[names[1]], out[names[2]], out[names[3]])
        assert check_qc_tables.check_files(list(out.values())) == 0
        name = "captures.preprocessing.ambient_rank_window.tsv"
        assert open(out[name], "rb").read() == with_cells[name], name
        name = "genes.preprocessing.ambient_rank_window.tsv.gz"
        without = [line.split("\t") for line in _text(out[name])]
        before = [line.split("\t") for line in gzip.decompress(with_cells[name]).decode("utf-8").splitlines()]
        assert without[0][-1] == "share_cells_umi_on_gene"
        assert [r[:-1] for r in without] == [r[:-1] for r in before]
        assert all(r[-1] == "" for r in without[1:])


def test_ambient_columns_need_settings():
    with tempfile.TemporaryDirectory() as tmp:
        c = capture(tmp)
    _expect_error(lambda: qc_droplets.add_ambient_columns(c._replace(ambient=None)), "need settings")


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
