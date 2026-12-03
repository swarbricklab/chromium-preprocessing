"""Tests of the diagnostics helpers (workflow/scripts/qc_io.py) and the UMI-bin table.

Each test builds its own small inputs, so no fixture data is needed. Run with pytest, or as a
script: `python .tests/unit/test_qc_io.py`. Needs numpy, pandas, scipy and h5py.
"""

import csv
import gzip
import os
import re
import sys
import tempfile

import h5py
import numpy as np
import pandas as pd

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
QC_SMK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "rules", "qc.smk")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_io  # noqa: E402
import qc_umi_bins  # noqa: E402

DEMO_DICTIONARY = (
    "table\tcolumn\tkey_position\ttype\tunit\tnumerator\tdenominator\tblind_to\twritten_by\tdefinition\tvalues\n"
    "demo.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tbin_lower\t2\tint\tbin\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tn_barcodes\t\tint\tbin\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tshare_cells\t\tfloat\tbin\tcells\tbarcodes\t\tdemo\t\t\n"
    "demo.preprocessing\tis_cell\t\tbool\tbin\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tstatus\t\tcategory\tbin\t\t\t\tdemo\t\tassessed|not_assessed\n"
)


def _demo_dictionary(tmp):
    path = os.path.join(tmp, "qc_columns.tsv")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(DEMO_DICTIONARY)
    return qc_io.read_dictionary(path)


def _demo_frame():
    return pd.DataFrame(
        {
            "capture_id": ["cap_b", "cap_a", "cap_a"],
            "bin_lower": [2, 10, 2],
            "n_barcodes": pd.array([4, None, 7], dtype="Int64"),
            "share_cells": [0.123456789, float("nan"), -0.0],
            "is_cell": [True, False, None],
            "status": ["assessed", "not_assessed", "assessed"],
        }
    )


def _expect_error(function, words):
    try:
        function()
    except (qc_io.TableError, ValueError) as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected an error with {words!r}")


def test_write_table_sorts_formats_and_is_deterministic():
    with tempfile.TemporaryDirectory() as tmp:
        dictionary = _demo_dictionary(tmp)
        path = os.path.join(tmp, "demo.preprocessing.tsv")
        assert qc_io.write_table(_demo_frame(), path, "demo.preprocessing", dictionary) == 3
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        assert text == (
            "capture_id\tbin_lower\tn_barcodes\tshare_cells\tis_cell\tstatus\n"
            "cap_a\t2\t7\t0\t\tassessed\n"
            "cap_a\t10\t\t\tfalse\tnot_assessed\n"
            "cap_b\t2\t4\t0.123457\ttrue\tassessed\n"
        ), text
        assert check_qc_tables.check_file(path, dictionary) == []
        gz = path + ".gz"
        qc_io.write_table(_demo_frame(), gz, "demo.preprocessing", dictionary)
        first = open(gz, "rb").read()
        qc_io.write_table(_demo_frame().iloc[::-1], gz, "demo.preprocessing", dictionary)
        assert open(gz, "rb").read() == first
        assert first[3] & 0x08 == 0 and first[4:8] == b"\x00\x00\x00\x00"
        assert gzip.decompress(first).decode("utf-8") == text
        assert check_qc_tables.check_file(gz, dictionary) == []
        assert not [f for f in os.listdir(tmp) if ".tmp." in f]
        # A repeated index label (as after pd.concat) neither repeats nor drops a row.
        relabelled = _demo_frame().set_axis([0, 0, 1])
        assert qc_io.write_table(relabelled, path, "demo.preprocessing", dictionary) == 3
        assert open(path, encoding="utf-8").read() == text


def test_write_table_refuses_a_broken_table():
    with tempfile.TemporaryDirectory() as tmp:
        dictionary = _demo_dictionary(tmp)
        path = os.path.join(tmp, "demo.preprocessing.tsv")

        def write(df, target=path):
            return lambda: qc_io.write_table(df, target, "demo.preprocessing", dictionary)

        df = _demo_frame()
        _expect_error(write(df[list(df.columns[::-1])]), "the dictionary has")
        repeated = pd.concat([df, df.iloc[:1]])
        _expect_error(write(repeated), "written twice")
        empty_key = df.copy()
        empty_key.loc[0, "capture_id"] = None
        _expect_error(write(empty_key), "empty key part")
        na_text = df.copy()
        na_text.loc[0, "capture_id"] = "NA"
        _expect_error(write(na_text), "missing-value word")
        fraction = df.copy().astype({"n_barcodes": "float64"})
        fraction.loc[0, "n_barcodes"] = 1.5
        _expect_error(write(fraction), "(int) holds 1.5")
        word = df.copy()
        word.loc[0, "status"] = "skipped"
        _expect_error(write(word), "is not one of")
        negative = df.copy()
        negative.loc[0, "n_barcodes"] = -1
        _expect_error(write(negative), "negative count")
        share = df.copy()
        share.loc[0, "share_cells"] = 1.5
        _expect_error(write(share), "outside 0 to 1")
        _expect_error(write(df, os.path.join(tmp, "other.tsv")), "is named")
        assert not os.path.exists(path)


def _write_matrix_h5(path, barcodes, feature_types, dense):
    """A 10x feature-barcode matrix (.h5) from a dense features-by-barcodes array."""
    dense = np.asarray(dense, dtype=np.int32)
    data, indices, indptr = [], [], [0]
    for j in range(dense.shape[1]):
        rows = np.nonzero(dense[:, j])[0]
        indices.extend(rows)
        data.extend(dense[rows, j])
        indptr.append(len(indices))
    n = len(feature_types)
    with h5py.File(path, "w") as handle:
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(barcodes, dtype="S")
        group["data"] = np.array(data, dtype=np.int32)
        group["indices"] = np.array(indices, dtype=np.int64)
        group["indptr"] = np.array(indptr, dtype=np.int64)
        group["shape"] = np.array(dense.shape, dtype=np.int32)
        features = group.create_group("features")
        features["id"] = np.array([f"ENSG{i:011d}" if t == "Gene Expression" else f"AB{i}" for i, t in enumerate(feature_types)], dtype="S")
        features["name"] = np.array([f"G{i}" for i in range(n)], dtype="S")
        features["feature_type"] = np.array(feature_types, dtype="S")
        features["genome"] = np.array(["GRCh38"] * n, dtype="S")


def _write_molecule_info(path, sequences, barcode_idx, gem_group, feature_idx, feature_types):
    with h5py.File(path, "w") as handle:
        handle["barcodes"] = np.array(sequences, dtype="S")
        handle["barcode_idx"] = np.array(barcode_idx, dtype=np.uint64)
        handle["gem_group"] = np.array(gem_group, dtype=np.uint16)
        handle["feature_idx"] = np.array(feature_idx, dtype=np.uint32)
        handle["count"] = np.ones(len(barcode_idx), dtype=np.uint32)
        features = handle.create_group("features")
        features["feature_type"] = np.array(feature_types, dtype="S")


# Features: two genes, one antibody, one more gene (types interleaved on purpose).
FEATURE_TYPES = ["Gene Expression", "Gene Expression", "Antibody Capture", "Gene Expression"]
BARCODES = ["AAAA-1", "CCCC-1", "GGGG-1", "TTTT-1"]
DENSE = [
    [1, 0, 0, 5],
    [2, 0, 0, 0],
    [9, 3, 4, 0],
    [0, 0, 0, 1],
]


def test_read_gex_matrix_keeps_gene_expression_rows():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "raw_feature_bc_matrix.h5")
        _write_matrix_h5(path, BARCODES, FEATURE_TYPES, DENSE)
        matrix = qc_io.read_gex_matrix(path)
        assert list(matrix.barcodes) == BARCODES
        assert list(matrix.features.columns) == ["gene_id", "gene_name", "feature_type"]
        assert list(matrix.features["gene_name"]) == ["G0", "G1", "G3"]
        assert (matrix.features["feature_type"] == qc_io.GENE_EXPRESSION).all()
        expected = np.array(DENSE)[[0, 1, 3], :]
        assert (matrix.counts.toarray() == expected).all()
        umis = qc_io.gex_umis_per_barcode(matrix)
        assert umis.dtype == np.int64 and list(umis) == [3, 0, 0, 6]


def test_read_molecule_barcodes_appends_the_gem_group():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "molecule_info.h5")
        # Molecules out of barcode order, in two GEM groups; feature 2 is an antibody.
        _write_molecule_info(
            path,
            sequences=["AAAA", "CCCC", "GGGG"],
            barcode_idx=[2, 0, 0, 2, 1, 0],
            gem_group=[1, 1, 2, 1, 1, 1],
            feature_idx=[2, 0, 1, 3, 0, 3],
            feature_types=FEATURE_TYPES,
        )
        molecules = qc_io.read_molecule_barcodes(path)
        assert list(molecules.barcodes) == ["AAAA-1", "AAAA-2", "CCCC-1", "GGGG-1"]
        assert [molecules.barcodes[i] for i in molecules.molecule_barcode] == [
            "GGGG-1", "AAAA-1", "AAAA-2", "GGGG-1", "CCCC-1", "AAAA-1"
        ]
        assert list(molecules.is_gex) == [False, True, True, True, True, True]
        assert list(qc_io.gex_umis_per_barcode(molecules)) == [2, 1, 1, 1]

        # Sorted by barcode, one GEM group: the fast path gives the same answer.
        _write_molecule_info(
            path,
            sequences=["AAAA", "CCCC", "GGGG", "TTTT"],
            barcode_idx=[0, 0, 1, 3, 3],
            gem_group=[1, 1, 1, 1, 1],
            feature_idx=[0, 2, 1, 0, 3],
            feature_types=FEATURE_TYPES,
        )
        molecules = qc_io.read_molecule_barcodes(path)
        assert list(molecules.barcodes) == ["AAAA-1", "CCCC-1", "TTTT-1"]
        assert list(molecules.molecule_barcode) == [0, 0, 1, 2, 2]
        assert list(qc_io.gex_umis_per_barcode(molecules)) == [1, 1, 2]


def test_molecules_and_matrix_agree():
    """UMIs per barcode from the molecules equal those of the matrix built from them."""
    with tempfile.TemporaryDirectory() as tmp:
        rng = np.random.default_rng(7)
        n_mol = 500
        barcode_idx = np.sort(rng.integers(0, 4, n_mol))
        feature_idx = rng.integers(0, 4, n_mol)
        mol = os.path.join(tmp, "molecule_info.h5")
        _write_molecule_info(mol, ["AAAA", "CCCC", "GGGG", "TTTT"], barcode_idx, [1] * n_mol, feature_idx, FEATURE_TYPES)
        dense = np.zeros((4, 4), dtype=np.int32)
        np.add.at(dense, (feature_idx, barcode_idx), 1)
        mat = os.path.join(tmp, "raw_feature_bc_matrix.h5")
        _write_matrix_h5(mat, BARCODES, FEATURE_TYPES, dense)
        matrix = qc_io.read_gex_matrix(mat)
        molecules = qc_io.read_molecule_barcodes(mol)
        assert list(molecules.barcodes) == list(matrix.barcodes)
        assert (qc_io.gex_umis_per_barcode(molecules) == qc_io.gex_umis_per_barcode(matrix)).all()


def test_read_barcode_list():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "barcodes.tsv.gz")
        with gzip.open(path, "wt") as handle:
            handle.write("TTTT-1\nAAAA-1\n")
        assert list(qc_io.read_barcode_list(path)) == ["TTTT-1", "AAAA-1"]
        # Told by content, not name: gzip without the suffix, plain text with it.
        os.rename(path, os.path.join(tmp, "object"))
        assert list(qc_io.read_barcode_list(os.path.join(tmp, "object"))) == ["TTTT-1", "AAAA-1"]
        with open(path, "w") as handle:
            handle.write("CCCC-1\n")
        assert list(qc_io.read_barcode_list(path)) == ["CCCC-1"]


def test_prefix_types_in_the_dictionary():
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "qc_columns.tsv")
        for column, wrong in (("n_barcodes", "float"), ("share_cells", "int"), ("is_cell", "id")):
            lines = DEMO_DICTIONARY.splitlines(keepends=True)
            lines = [re.sub(rf"\t{column}\t\t\w+\t", f"\t{column}\t\t{wrong}\t", line) for line in lines]
            with open(path, "w", encoding="utf-8") as handle:
                handle.write("".join(lines))
            _expect_error(lambda: qc_io.read_dictionary(path), f"named {column.split('_')[0]}_* has type")


def test_one_meaning_per_name_across_tables():
    """A plain column belongs to one table; key names recur, and may be plain columns elsewhere."""
    second = "demo2.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\tdemo2\t\t\n"
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "qc_columns.tsv")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(DEMO_DICTIONARY + second + "demo2.preprocessing\tbin_lower\t\tint\tcapture\t\t\t\tdemo2\t\t\n")
        tables = qc_io.read_dictionary(path)
        assert [c.column for c in tables["demo2.preprocessing"]] == ["capture_id", "bin_lower"]
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(DEMO_DICTIONARY + second + "demo2.preprocessing\tshare_cells\t\tfloat\tcapture\t\t\t\tdemo2\t\t\n")
        _expect_error(lambda: qc_io.read_dictionary(path), "share_cells in demo.preprocessing, demo2.preprocessing")


def _qc_smk_dictionary_rows():
    """qc.smk's own qc_dictionary_rows(), taken from the rule file, with its globals."""
    with open(QC_SMK, encoding="utf-8") as handle:
        source = handle.read()
    match = re.search(r"^def qc_dictionary_rows\(table\):\n(?:(?:    .*)?\n)+", source, re.M)
    namespace = {"csv": csv}
    exec(match.group(0), namespace)
    return namespace


def test_rule_file_and_check_read_the_dictionary_alike():
    """A definition that starts with a double quote is plain text to both readers, and the version
    line is not a row to either."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "qc_columns.tsv")
        quoted = "# qc_columns version 7\n" + DEMO_DICTIONARY.replace(
            "demo.preprocessing\tbin_lower\t2\tint\tbin\t\t\t\tdemo\t\t",
            'demo.preprocessing\tbin_lower\t2\tint\tbin\t\t\t\tdemo\t"Lower" edge, in UMIs.\t',
        )
        assert quoted != DEMO_DICTIONARY
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(quoted)
        checked = qc_io.read_dictionary(path)["demo.preprocessing"]
        smk = _qc_smk_dictionary_rows()
        smk["QC_DICTIONARY"] = path
        rows = smk["qc_dictionary_rows"]("demo.preprocessing")
        assert [r["column"] for r in rows] == [c.column for c in checked]
        assert [r["definition"] for r in rows] == [c.definition for c in checked]
        assert checked[1].definition == '"Lower" edge, in UMIs.'


def test_dictionary_version_line():
    """The version line before the header: read by read_dictionary_version, not a row; the
    repository's dictionary has one, named for its file."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "qc_columns.tsv")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write("# qc_columns version 3\n# a note\n" + DEMO_DICTIONARY)
        assert check_qc_tables.read_dictionary_version(path) == ("qc_columns", "3")
        assert [c.column for c in qc_io.read_dictionary(path)["demo.preprocessing"]][:2] == [
            "capture_id",
            "bin_lower",
        ]
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(DEMO_DICTIONARY)
        _expect_error(lambda: check_qc_tables.read_dictionary_version(path), "no '# <name> version")
    name, version = check_qc_tables.read_dictionary_version()
    assert name == "qc_columns" and version


# Two tables on one key, the second's n_twin marked same_as the first's n_barcodes.
SAME_AS_DICTIONARY = "".join(
    line.rstrip("\n") + "\t\n" for line in DEMO_DICTIONARY.splitlines()
).replace("\tvalues\t\n", "\tvalues\tsame_as\n") + (
    "twin.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\ttwin\t\t\t\n"
    "twin.preprocessing\tbin_lower\t2\tint\tbin\t\t\t\ttwin\t\t\t\n"
    "twin.preprocessing\tn_twin\t\tint\tbin\t\t\t\ttwin\t\t\tdemo.preprocessing.n_barcodes\n"
)


def test_same_as_pairs_compared_on_the_tables():
    """A same_as pair is compared on the keys both tables hold, where both values are filled; one
    unequal value fails the check, and tables in another folder are not paired."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "qc_columns.tsv")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(SAME_AS_DICTIONARY)
        dictionary = qc_io.read_dictionary(path)
        assert check_qc_tables.same_as_pairs(dictionary) == [
            ("twin.preprocessing", "n_twin", "demo.preprocessing", "n_barcodes")
        ]
        folder = os.path.join(tmp, "qc", "cap")
        demo = os.path.join(folder, "demo.preprocessing.tsv")
        qc_io.write_table(_demo_frame(), demo, "demo.preprocessing", dictionary)
        twin = os.path.join(folder, "twin.preprocessing.tsv")

        def write_twin(values):
            frame = pd.DataFrame(
                {
                    "capture_id": ["cap_a", "cap_a", "cap_b", "cap_c"],
                    "bin_lower": [2, 10, 2, 2],
                    "n_twin": pd.array(values, dtype="Int64"),
                }
            )
            qc_io.write_table(frame, twin, "twin.preprocessing", dictionary)

        # cap_a 10 is empty in demo, cap_c has no demo row: two rows compared.
        write_twin([7, 3, 4, 9])
        [(label, compared, problems)] = check_qc_tables.check_same_as([demo, twin], dictionary)
        assert compared == 2 and problems == [] and "n_twin = demo.preprocessing.n_barcodes" in label
        assert check_qc_tables.check_files([demo, twin], path) == 0
        write_twin([7, 3, 5, 9])
        [(_, compared, problems)] = check_qc_tables.check_same_as([demo, twin], dictionary)
        assert compared == 2 and problems == ["key ('cap_b', '2'): '5' against '4'"], problems
        assert check_qc_tables.check_files([demo, twin], path) == 1
        assert check_qc_tables.check_files([demo, twin], path, same_as=False) == 0
        elsewhere = os.path.join(tmp, "qc", "other", "twin.preprocessing.tsv")
        os.makedirs(os.path.dirname(elsewhere))
        os.replace(twin, elsewhere)
        assert check_qc_tables.check_same_as([demo, elsewhere], dictionary) == []


def test_status_column_marks():
    """A value column whose status_column is marked is empty wherever that status is not assessed:
    the writer refuses a table that fills it, and an empty value there is written."""
    marked = "".join(line.rstrip("\n") + "\t\n" for line in DEMO_DICTIONARY.splitlines()).replace(
        "\tvalues\t\n", "\tvalues\tstatus_column\n"
    ).replace("demo.preprocessing\tn_barcodes\t\tint\tbin\t\t\t\tdemo\t\t\t\n",
              "demo.preprocessing\tn_barcodes\t\tint\tbin\t\t\t\tdemo\t\t\tstatus\n")
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "qc_columns.tsv")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(marked)
        dictionary = qc_io.read_dictionary(path)
        assert dictionary["demo.preprocessing"][2].status_column == "status"
        out = os.path.join(tmp, "demo.preprocessing.tsv")
        # In the demo frame the not_assessed row has no n_barcodes: written.
        assert qc_io.write_table(_demo_frame(), out, "demo.preprocessing", dictionary) == 3
        filled = _demo_frame()
        filled.loc[1, "n_barcodes"] = 5
        _expect_error(lambda: qc_io.write_table(filled, out, "demo.preprocessing", dictionary),
                      "filled while status is 'not_assessed'")


def test_umi_bins_with_no_cell():
    """Cell Ranger called no cell: every bin is written, with no cell in any."""
    barcodes = np.array([f"B{i}-1" for i in range(4)])
    table = qc_umi_bins.umi_bins("cap", barcodes, np.array([0, 3, 12, 40]), np.array([], dtype=str), 10)
    assert table["n_cellranger_cells_in_bin"].sum() == 0 and table["n_barcodes_in_bin"].sum() == 4
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "umi_bins.preprocessing.tsv")
        qc_io.write_table(table, out, "umi_bins.preprocessing")
        assert check_qc_tables.check_files([out]) == 0


def test_status_words():
    assert len(set(qc_io.STATUS_WORDS)) == len(qc_io.STATUS_WORDS) == 10
    assert all(w == w.lower() and " " not in w for w in qc_io.STATUS_WORDS)


def test_umi_bins_table():
    barcodes = np.array([f"B{i}-1" for i in range(9)])
    umis = np.array([0, 1, 3, 9, 10, 12, 19, 20, 250000])
    cells = np.array(["B5-1", "B8-1"])
    table = qc_umi_bins.umi_bins("cap", barcodes, umis, cells, umi_floor=10)
    assert list(table.columns) == [c.column for c in qc_io.read_dictionary()["umi_bins.preprocessing"]]
    lower = list(table["umi_bin_lower"])
    assert lower[:6] == [0, 1, 2, 5, 10, 20] and lower[-1] == 100000
    by_lower = table.set_index("umi_bin_lower")
    assert list(by_lower.loc[[0, 1, 2, 5, 10, 20], "n_barcodes_in_bin"]) == [1, 1, 1, 1, 3, 1]
    assert by_lower.loc[10, "n_umi_in_bin"] == 41 and by_lower.loc[10, "n_cellranger_cells_in_bin"] == 1
    assert by_lower.loc[100000, "n_barcodes_in_bin"] == 1 and pd.isna(by_lower.loc[100000, "umi_bin_upper"])
    assert by_lower.loc[5, "umi_bin_upper"] == 9 and by_lower.loc[0, "umi_bin_upper"] == 0
    assert list(table.loc[table["is_below_floor"], "umi_bin_lower"]) == [0, 1, 2, 5]
    assert table["n_barcodes_in_bin"].sum() == 9 and table["n_cellranger_cells_in_bin"].sum() == 2

    # A floor that is not a base edge becomes one.
    table = qc_umi_bins.umi_bins("cap", barcodes, umis, cells, umi_floor=15)
    by_lower = table.set_index("umi_bin_lower")
    assert list(by_lower.loc[[10, 15], "n_barcodes_in_bin"]) == [2, 1]
    assert by_lower.loc[10, "is_below_floor"] and not by_lower.loc[15, "is_below_floor"]

    # A cell that the raw matrix does not list stops the rule.
    _expect_error(
        lambda: qc_umi_bins.umi_bins("cap", barcodes, umis, np.array(["X-1"]), umi_floor=10),
        "not barcodes of the raw matrix",
    )


def test_umi_bins_end_to_end():
    with tempfile.TemporaryDirectory() as tmp:
        mat = os.path.join(tmp, "raw_feature_bc_matrix.h5")
        _write_matrix_h5(mat, BARCODES, FEATURE_TYPES, DENSE)
        cells = os.path.join(tmp, "barcodes.tsv.gz")
        with gzip.open(cells, "wt") as handle:
            handle.write("TTTT-1\n")
        out = os.path.join(tmp, "qc", "cap", "umi_bins.preprocessing.tsv")
        qc_umi_bins.main(mat, cells, out, "cap", 10)
        assert check_qc_tables.check_files([out]) == 0
        with open(out) as handle:
            rows = [line.rstrip("\n").split("\t") for line in handle][1:]
        assert rows[0] == ["cap", "0", "0", "2", "0", "0", "true"]
        assert rows[3] == ["cap", "5", "9", "1", "6", "1", "true"]


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
