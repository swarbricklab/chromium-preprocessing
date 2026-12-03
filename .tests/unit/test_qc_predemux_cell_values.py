"""Tests of the predemux cell table (workflow/scripts/qc_predemux_cell_values.py).

Each test builds its own small inputs, so no fixture data is needed. Run with pytest, or as a
script: `python .tests/unit/test_qc_predemux_cell_values.py`. Needs numpy, pandas, scipy and h5py.

The thresholds below are the module's template values (300 genes, 500 UMIs) and a mitochondrial
threshold of 10 per cent, with cells below, on and above each one. The filter keeps a cell on a
threshold (>= for the minimums, <= for the maximum).
"""

import gzip
import os
import sys
import tempfile

import h5py
import numpy as np

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_predemux_cell_values as q  # noqa: E402

GEX = "Gene Expression"

# One row per cell: name, genes, UMIs, mitochondrial UMIs; then what the filter must do with it at
# min_genes 300, max_mito 10, min_umi 500: the three outcomes, the first failed step, kept.
CELLS = [
    # genes around 300 (UMIs and mito share pass)
    ("genes_299", 299, 1000, 50, ("failed", "passed", "passed"), "min_genes", False),
    ("genes_300", 300, 1000, 50, ("passed", "passed", "passed"), "none", True),
    ("genes_301", 301, 1000, 50, ("passed", "passed", "passed"), "none", True),
    # mitochondrial percentage around 10 (99, 100 and 101 of 1,000 UMIs; 100 / 1000 * 100 is 10.0)
    ("mito_9.9", 400, 1000, 99, ("passed", "passed", "passed"), "none", True),
    ("mito_10.0", 400, 1000, 100, ("passed", "passed", "passed"), "none", True),
    ("mito_10.1", 400, 1000, 101, ("passed", "failed", "passed"), "max_mito", False),
    # UMIs around 500
    ("umi_499", 400, 499, 0, ("passed", "passed", "failed"), "min_umi", False),
    ("umi_500", 400, 500, 0, ("passed", "passed", "passed"), "none", True),
    ("umi_501", 400, 501, 0, ("passed", "passed", "passed"), "none", True),
    # fails genes and UMIs: dropped at the gene step, and both single-test outcomes say failed
    ("genes_and_umi", 150, 200, 0, ("failed", "passed", "failed"), "min_genes", False),
    # fails all three: the first in the filter's order
    ("all_three", 10, 20, 15, ("failed", "failed", "failed"), "min_genes", False),
    # fails the mitochondrial share and UMIs: dropped at the mito step
    ("mito_and_umi", 300, 100, 50, ("passed", "failed", "failed"), "max_mito", False),
]


def _cells():
    names = [c[0] for c in CELLS]
    genes = np.array([c[1] for c in CELLS], dtype=np.int64)
    umi = np.array([c[2] for c in CELLS], dtype=np.int64)
    mito = np.array([c[3] for c in CELLS], dtype=np.int64)
    return names, genes, umi, mito


def _expect_error(function, error, words):
    try:
        function()
    except error as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected {error.__name__} with {words!r}")


def test_r_make_unique_matches_r():
    # Values printed by R 4.4.3: make.unique(c("A","A","B","A","A.1")) and make.unique(c("A.1","A","A","A")).
    assert q.r_make_unique(["A", "A", "B", "A", "A.1"]) == ["A", "A.2", "B", "A.3", "A.1"]
    assert q.r_make_unique(["A.1", "A", "A", "A"]) == ["A.1", "A", "A.2", "A.3"]
    assert q.r_make_unique(["MT-ND1", "MT-ND1"]) == ["MT-ND1", "MT-ND1.1"]


def test_seurat_feature_names():
    # Made unique over every feature (so the antibody CD4 does not rename the gene), then the Gene
    # Expression names with "_" and "|" replaced by "-".
    names = ["MT_A", "X|Y", "CD4", "CD4", "CD4"]
    types = [GEX, GEX, GEX, GEX, "Antibody Capture"]
    assert q.seurat_feature_names(names, types) == ["MT-A", "X-Y", "CD4", "CD4.1"]
    _expect_error(lambda: q.seurat_feature_names(["A_B", "A-B"], [GEX, GEX]), ValueError, "repeat")


def test_mito_features():
    names = ["MT-ND1", "MT-CO1", "XMT-1", "mt-nd1", "MT-ND1.1", "RPL3"]
    assert q.mito_features(names, "^MT-").tolist() == [True, True, False, False, True, False]
    assert q.mito_features(names, "^MT-|^mt-").tolist() == [True, True, False, True, True, False]
    assert q.mito_features(names, "MT-").tolist() == [True, True, True, False, True, False]
    _expect_error(lambda: q.mito_features(names, "^MT[[:punct:]]"), ValueError, "POSIX")


def test_mito_pattern_forms():
    # Accepted: forms that R's grepl and Python's re.search read the same way.
    for pattern in ("^MT-", "^MT-|^mt-", "^RP[SL]", "[^A-Z]", "[]a]", "^MT-.{2,3}$", "^MT\\.", "a\\|b", "a\\\\b"):
        q.check_mito_pattern(pattern)
    # Refused, each with the word its error names. In R's grepl (R 4.4.3) "^MT[\\-_]" does not
    # match "MT-ND1" (the backslash is a literal in the list) and Python's does; R reads "\\<" and
    # "\\>" as word boundaries and Python as literals; R reads "[[:digit:]]" as a class.
    refused = (
        ("^MT[\\-_]", "inside a bracket list"),
        ("^MT[\\d]", "inside a bracket list"),
        ("\\<MT", "escape"),
        ("MT\\>", "escape"),
        ("\\bMT", "escape"),
        ("\\dND", "escape"),
        ("MT\\-", "escape"),
        ("^MT-\\", "trailing backslash"),
        ("[[:digit:]]", "POSIX character class"),
        ("[[.-.]]", "collating element"),
        ("[[=a=]]", "equivalence class"),
        ("(?i)mt-", "group extension"),
    )
    for pattern, words in refused:
        _expect_error(lambda: q.check_mito_pattern(pattern), ValueError, words)
        _expect_error(lambda: q.mito_features(["MT-ND1"], pattern), ValueError, words)


def test_applied_follows_the_filter():
    assert not q.applied(q.STEP_MIN_GENES, -1)
    assert q.applied(q.STEP_MIN_GENES, 0)
    assert q.applied(q.STEP_MIN_UMI, 500)
    assert not q.applied(q.STEP_MAX_MITO, -1)
    assert q.applied(q.STEP_MAX_MITO, 0) and q.applied(q.STEP_MAX_MITO, 100)
    assert not q.applied(q.STEP_MAX_MITO, -0.5)  # pdmx_filter.R skips it (not -1, but below 0)
    _expect_error(lambda: q.applied(q.STEP_MAX_MITO, 101), ValueError, "between 0 and 100")
    _expect_error(lambda: q.applied(q.STEP_MIN_GENES, -2), ValueError, "at least 0")


def test_boundaries_and_first_failed_step():
    names, genes, umi, mito = _cells()
    table = q.predemux_cell_values("cap", names, genes, umi, mito, 300, 10, 500)
    assert list(table.columns) == list(q.COLUMNS)
    for (name, *_rest, outcomes, first, kept), (_, row) in zip(CELLS, table.iterrows()):
        got = (row["min_genes_outcome"], row["max_mito_outcome"], row["min_umi_outcome"])
        assert got == outcomes, (name, got)
        assert row["first_failed_step"] == first, (name, row["first_failed_step"])
        assert (row["first_failed_step"] == "none") == kept, name
    assert q.losses_per_step(table) == {"min_genes": 3, "max_mito": 2, "min_umi": 1}
    share = dict(zip(table["barcode"], table["share_umi_mito_pattern"]))
    assert share["mito_10.0"] == 0.1 and share["umi_500"] == 0


def test_a_disabled_criterion_is_not_applied():
    names, genes, umi, mito = _cells()
    table = q.predemux_cell_values("cap", names, genes, umi, mito, 300, -1, 500)
    assert set(table["max_mito_outcome"]) == {"not_applied"}
    assert "max_mito" not in set(table["first_failed_step"])
    first = dict(zip(table["barcode"], table["first_failed_step"]))
    assert first["mito_10.1"] == "none" and first["mito_and_umi"] == "min_umi"
    # All three off: every cell is kept.
    table = q.predemux_cell_values("cap", names, genes, umi, mito, -1, -1, -1)
    assert set(table["first_failed_step"]) == {"none"}
    for column in ("min_genes_outcome", "max_mito_outcome", "min_umi_outcome"):
        assert set(table[column]) == {"not_applied"}


def test_a_cell_without_umis():
    # 0 / 0: the share is missing (written empty) and the filter counts the percentage as 0.
    table = q.predemux_cell_values("cap", ["empty"], np.array([0]), np.array([0]), np.array([0]), -1, 5, -1)
    assert np.isnan(table["share_umi_mito_pattern"].iloc[0])
    assert table["max_mito_outcome"].iloc[0] == "passed"
    assert table["first_failed_step"].iloc[0] == "none"


def test_check_against_filter_list():
    names, genes, umi, mito = _cells()
    table = q.predemux_cell_values("cap", names, genes, umi, mito, 300, 10, 500)
    kept = [n for n, *_r, k in CELLS if k]
    q.check_against_filter_list(table, kept[::-1])  # order does not matter
    _expect_error(lambda: q.check_against_filter_list(table, kept[:-1]), q.PredemuxMismatch, "1 kept here are not listed")
    _expect_error(lambda: q.check_against_filter_list(table, kept + ["genes_299"]), q.PredemuxMismatch, "1 listed are not kept here")
    _expect_error(lambda: q.check_against_filter_list(table, kept + ["other-1"]), q.PredemuxMismatch, "1 listed are not Cell Ranger cells")
    _expect_error(lambda: q.check_against_filter_list(table, kept + kept[:1]), q.PredemuxMismatch, "repeats 1")


def _write_matrix_h5(path, barcodes, names, types, dense):
    """A 10x feature-barcode matrix (.h5) from a dense features-by-barcodes array."""
    dense = np.asarray(dense, dtype=np.int32)
    data, indices, indptr = [], [], [0]
    for j in range(dense.shape[1]):
        rows = np.nonzero(dense[:, j])[0]
        indices.extend(rows)
        data.extend(dense[rows, j])
        indptr.append(len(indices))
    with h5py.File(path, "w") as handle:
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(barcodes, dtype="S")
        group["data"] = np.array(data, dtype=np.int32)
        group["indices"] = np.array(indices, dtype=np.int64)
        group["indptr"] = np.array(indptr, dtype=np.int64)
        group["shape"] = np.array(dense.shape, dtype=np.int32)
        features = group.create_group("features")
        features["id"] = np.array([f"F{i}" for i in range(len(names))], dtype="S")
        features["name"] = np.array(names, dtype="S")
        features["feature_type"] = np.array(types, dtype="S")
        features["genome"] = np.array(["GRCh38"] * len(names), dtype="S")


# A multi-like matrix: four genes (two mitochondrial) and one antibody, five cells.
NAMES = ["MT-ND1", "ACTB", "MT-CO1", "CD4", "CD4_TotalSeqC"]
TYPES = [GEX, GEX, GEX, GEX, "Antibody Capture"]
BARCODES = ["AAAC-1", "CCCC-1", "GGGG-1", "TTTT-1", "ACGT-1"]
DENSE = [
    [1, 0, 5, 0, 0],    # MT-ND1
    [6, 2, 5, 1, 0],    # ACTB
    [3, 0, 0, 0, 0],    # MT-CO1
    [0, 1, 0, 2, 0],    # CD4
    [50, 50, 50, 50, 50],  # antibody: never counted
]
# genes 3, 2, 2, 2, 0; UMIs 10, 3, 10, 3, 0; mitochondrial UMIs 4, 0, 5, 0, 0.


def test_filter_values_reads_gene_expression_only():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "feature_bc_matrix.h5")
        _write_matrix_h5(path, BARCODES, NAMES, TYPES, DENSE)
        barcodes, genes, umi, mito, n_mito = q.filter_values(path, "^MT-")
        assert list(barcodes) == BARCODES
        assert genes.tolist() == [3, 2, 2, 2, 0]
        assert umi.tolist() == [10, 3, 10, 3, 0]
        assert mito.tolist() == [4, 0, 5, 0, 0]
        assert n_mito == 2


def test_end_to_end_writes_a_checked_deterministic_table():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "feature_bc_matrix.h5")
        _write_matrix_h5(path, BARCODES, NAMES, TYPES, DENSE)
        listed = os.path.join(tmp, "barcodes.tsv.gz")
        # min_genes 2, max_mito 45, min_umi 3: AAAC-1 passes (40 per cent), GGGG-1 fails the
        # mitochondrial test (50 per cent), ACGT-1 has no UMI and fails genes and UMIs; the filter
        # keeps AAAC-1, CCCC-1 and TTTT-1.
        with gzip.open(listed, "wt") as handle:
            handle.write("AAAC-1\nCCCC-1\nTTTT-1\n")
        out = os.path.join(tmp, "qc", "cap", "droplets.preprocessing.predemux.tsv.gz")
        q.main(path, listed, out, "cap", 2, 45, 3, "^MT-")
        assert check_qc_tables.check_files([out]) == 0
        first = open(out, "rb").read()
        q.main(path, listed, out, "cap", 2, 45, 3, "^MT-")
        assert open(out, "rb").read() == first
        text = gzip.decompress(first).decode("utf-8")
        assert text.splitlines()[0].split("\t") == list(q.COLUMNS)
        rows = {line.split("\t")[1]: line.split("\t") for line in text.splitlines()[1:]}
        assert list(rows) == sorted(BARCODES)  # key order
        assert rows["AAAC-1"][2:] == ["3", "10", "4", "0.4", "passed", "passed", "passed", "none"]
        assert rows["GGGG-1"][2:] == ["2", "10", "5", "0.5", "passed", "failed", "passed", "max_mito"]
        assert rows["ACGT-1"][2:] == ["0", "0", "0", "", "failed", "passed", "failed", "min_genes"]

        # A list made with other thresholds stops the script, and no table is written.
        os.remove(out)
        with gzip.open(listed, "wt") as handle:
            handle.write("AAAC-1\nCCCC-1\n")
        _expect_error(lambda: q.main(path, listed, out, "cap", 2, 45, 3, "^MT-"), q.PredemuxMismatch, "other predemux settings")
        _expect_error(lambda: q.main(path, listed, out, "cap", 2, 45, 3, "^MT-"), q.PredemuxMismatch, "Seurat version")
        assert not os.path.exists(out)


def test_no_cell_called():
    """Cell Ranger called no cell: the filtered matrix has no barcode and the predemux list is
    empty. The table is written with its header and no row."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "feature_bc_matrix.h5")
        _write_matrix_h5(path, [], NAMES, TYPES, np.zeros((len(NAMES), 0), dtype=np.int32))
        listed = os.path.join(tmp, "barcodes.tsv.gz")
        with gzip.open(listed, "wt") as handle:
            handle.write("")
        out = os.path.join(tmp, "qc", "cap", "droplets.preprocessing.predemux.tsv.gz")
        q.main(path, listed, out, "cap", 2, 45, 3, "^MT-")
        assert check_qc_tables.check_files([out]) == 0
        assert gzip.decompress(open(out, "rb").read()).decode("utf-8").splitlines() == ["\t".join(q.COLUMNS)]


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
