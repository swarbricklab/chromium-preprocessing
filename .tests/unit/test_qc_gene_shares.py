"""Tests of the droplet table's gene shares and sex markers (workflow/scripts/qc_droplets.py), and of
the sex marker table, on a small synthetic capture. No fixture data is needed. Run with pytest, or as
a script: `python .tests/unit/test_qc_gene_shares.py`. Needs numpy, pandas, scipy and h5py.

The synthetic capture (UMI floor 5). Features are Gene Expression unless marked AB (antibody):

  barcode  UMIs per gene                                                    list   row?
  AAAA-1   MT-CO1 3, MT-ND1 1, RPL3 2, RPS4Y1 1, RPS6KA1 2, HBB 1, HBEGF 4,   cell   yes (21 UMIs)
           MALAT1 5, DDX3Y 2; and 7 on the antibody feature MT-AB
  CCCC-1   none                                                             cell   yes, no UMI
  GGGG-1   XIST 20; G01 to G45 10 each; G46 to G55 5 each; G56 to G60 1     -      yes (525 UMIs)
  TTTT-1   G01 1                                                            -      no (under the floor)

RPS6KA1 (a kinase) and HBEGF look like set members and are not. RPS4Y1 is a ribosomal-protein gene
and a chrY marker. UTY is a configured chrY marker that the features lack. GGGG-1 has 61 genes, and
its 47th to 56th most abundant genes are tied at 5 UMIs, across the 50th.
"""

import ast
import gzip
import logging
import os
import re
import sys
import tempfile

import h5py
import numpy as np
import scipy.sparse

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "workflow", "scripts"))

import check_qc_tables  # noqa: E402
import qc_droplets  # noqa: E402

GENE_EXPRESSION, ANTIBODY = "Gene Expression", "Antibody Capture"
NAMES = ["MT-CO1", "MT-ND1", "RPL3", "RPS4Y1", "RPS6KA1", "HBB", "HBEGF", "MALAT1", "XIST", "DDX3Y", "MT-AB"]
NAMES += [f"G{i:02d}" for i in range(1, 61)]
TYPES = [ANTIBODY if name == "MT-AB" else GENE_EXPRESSION for name in NAMES]
IDS = [f"ENSG{i:05d}" for i in range(len(NAMES))]
G = {name: i for i, name in enumerate(NAMES)}

UMIS = {
    "AAAA-1": {"MT-CO1": 3, "MT-ND1": 1, "RPL3": 2, "RPS4Y1": 1, "RPS6KA1": 2, "HBB": 1, "HBEGF": 4,
               "MALAT1": 5, "DDX3Y": 2, "MT-AB": 7},
    "CCCC-1": {},
    "GGGG-1": dict(
        [("XIST", 20)]
        + [(f"G{i:02d}", 10) for i in range(1, 46)]
        + [(f"G{i:02d}", 5) for i in range(46, 56)]
        + [(f"G{i:02d}", 1) for i in range(56, 61)]
    ),
    "TTTT-1": {"G01": 1},
}
BARCODES = list(UMIS)
CELLS = ["AAAA-1", "CCCC-1"]
FLOOR = 5

# The module's defaults (workflow/rules/qc.smk), with the chrY list given one absent marker (UTY).
DEFAULTS = {
    "gene_sets": {
        "mitochondrial": "^MT-",
        "ribosomal-protein": r"^RP[LS](\d+[ALXY]*\d*|P\d|A)$",
        "haemoglobin": r"^HB[ABDEGMQZ]\d*$",
        "malat1": "^MALAT1$",
    },
    "top_genes": 50,
    "sex_markers": {"x_marker": "XIST", "chry_markers": ["RPS4Y1", "DDX3Y", "UTY"]},
}


def settings(**changes):
    out = {k: (dict(v) if isinstance(v, dict) else v) for k, v in DEFAULTS.items()}
    for key, value in changes.items():
        if key in out["gene_sets"]:
            out["gene_sets"][key] = value
        else:
            out[key] = value
    return out


def write_inputs(tmp, names=NAMES, umis=UMIS, ids=None, extra=()):
    """The molecule file, raw matrix and cell list of the synthetic capture; returns their paths.
    umis are keyed by gene name (the first feature of that name); extra adds (feature position,
    barcode, UMIs); ids default to each name's id in NAMES."""
    dense = np.zeros((len(names), len(BARCODES)), dtype=np.int32)
    for j, barcode in enumerate(BARCODES):
        for name, n in umis[barcode].items():
            dense[names.index(name), j] = n
    for position, barcode, n in extra:
        dense[position, BARCODES.index(barcode)] = n
    types = [ANTIBODY if name == "MT-AB" else GENE_EXPRESSION for name in names]
    ids = ids or [IDS[NAMES.index(name)] for name in names]
    csc = scipy.sparse.csc_matrix(dense)
    raw = os.path.join(tmp, "raw_feature_bc_matrix.h5")
    with h5py.File(raw, "w") as handle:
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(BARCODES, dtype="S")
        group["data"] = csc.data.astype(np.int32)
        group["indices"] = csc.indices.astype(np.int64)
        group["indptr"] = csc.indptr.astype(np.int64)
        group["shape"] = np.array(dense.shape, dtype=np.int32)
        features = group.create_group("features")
        features["id"] = np.array(ids, dtype="S")
        features["name"] = np.array(names, dtype="S")
        features["feature_type"] = np.array(types, dtype="S")
    # One molecule per UMI, one read each, all transcriptomic; sequences without the "-1".
    sequences = [b.split("-")[0] for b in BARCODES]
    barcode_idx, feature_idx = [], []
    for j in range(len(BARCODES)):
        for i in range(len(names)):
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
    cells = os.path.join(tmp, "cells.tsv.gz")
    with gzip.open(cells, "wt") as handle:
        handle.write("".join(f"{b}\n" for b in CELLS))
    return mol, raw, cells


def capture(tmp, chosen=None, names=NAMES):
    mol, raw, cells = write_inputs(tmp, names=names)
    return qc_droplets.load_capture("cap", mol, raw, cells, None, FLOOR, chosen or settings())


def table(tmp, chosen=None, names=NAMES):
    return qc_droplets.build_table(capture(tmp, chosen, names)).set_index("barcode")


def _expect_error(function, words):
    try:
        function()
    except ValueError as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected an error with {words!r}")


class _Records(logging.Handler):
    def __init__(self):
        super().__init__()
        self.messages = []

    def emit(self, record):
        self.messages.append(record.getMessage())


def test_rows_and_new_columns():
    with tempfile.TemporaryDirectory() as tmp:
        t = table(tmp)
        assert sorted(t.index) == ["AAAA-1", "CCCC-1", "GGGG-1"]
        for column in ("n_umi_mitochondrial", "share_umi_top_genes", "n_chry_markers_detected"):
            assert column in t.columns


def test_gene_set_counts_and_shares():
    with tempfile.TemporaryDirectory() as tmp:
        t = table(tmp)
        a = t.loc["AAAA-1"]
        # 21 Gene Expression UMIs: the antibody feature MT-AB is left out of every set and total.
        assert a["n_umi"] == 21
        assert a["n_umi_mitochondrial"] == 4 and np.isclose(a["share_umi_mitochondrial"], 4 / 21)
        # RPL3 and RPS4Y1; the kinase RPS6KA1 is not a ribosomal-protein gene.
        assert a["n_umi_ribosomal_protein"] == 3 and np.isclose(a["share_umi_ribosomal_protein"], 3 / 21)
        # HBB; HBEGF is not a haemoglobin gene.
        assert a["n_umi_haemoglobin"] == 1 and np.isclose(a["share_umi_haemoglobin"], 1 / 21)
        assert a["n_umi_malat1"] == 5 and np.isclose(a["share_umi_malat1"], 5 / 21)
        g = t.loc["GGGG-1"]
        for word in ("mitochondrial", "ribosomal_protein", "haemoglobin", "malat1"):
            assert g[f"n_umi_{word}"] == 0 and g[f"share_umi_{word}"] == 0.0


def test_a_barcode_with_no_umi_has_zero_counts_and_empty_shares():
    with tempfile.TemporaryDirectory() as tmp:
        c = table(tmp).loc["CCCC-1"]
        assert c["n_umi"] == 0
        for word in ("mitochondrial", "ribosomal_protein", "haemoglobin", "malat1"):
            assert c[f"n_umi_{word}"] == 0
            assert np.isnan(c[f"share_umi_{word}"])
        assert np.isnan(c["share_umi_top_genes"])
        assert c[["n_umi_x_marker", "n_umi_chry_markers", "n_chry_markers_detected"]].tolist() == [0, 0, 0]


def test_a_gene_matched_by_two_sets_counts_in_both():
    with tempfile.TemporaryDirectory() as tmp:
        a = table(tmp, settings(malat1="^MALAT1$|^HBB$")).loc["AAAA-1"]
        assert a["n_umi_haemoglobin"] == 1
        assert a["n_umi_malat1"] == 6
        # Shares need not sum to 1 or less over the sets.
        assert a["n_umi_mitochondrial"] + a["n_umi_ribosomal_protein"] + a["n_umi_haemoglobin"] + a["n_umi_malat1"] == 14


def test_top_genes_share():
    with tempfile.TemporaryDirectory() as tmp:
        t = table(tmp)
        # AAAA-1 has 9 genes, fewer than 50: all its UMIs.
        assert t.loc["AAAA-1", "share_umi_top_genes"] == 1.0
        # GGGG-1: XIST 20, then 45 genes of 10, then 4 of the 10 genes tied at 5 = 490 of 525.
        assert np.isclose(t.loc["GGGG-1", "share_umi_top_genes"], 490 / 525)
    with tempfile.TemporaryDirectory() as tmp:
        # Two genes: MALAT1 5 and HBEGF 4 of AAAA-1's 21.
        assert np.isclose(table(tmp, settings(top_genes=2)).loc["AAAA-1", "share_umi_top_genes"], 9 / 21)
    with tempfile.TemporaryDirectory() as tmp:
        # The features in reverse order (so the tied genes in another order) give the same value.
        t = table(tmp, names=NAMES[::-1])
        assert np.isclose(t.loc["GGGG-1", "share_umi_top_genes"], 490 / 525)


def test_umis_in_top_genes_against_a_full_sort():
    rng = np.random.default_rng(1)
    dense = rng.integers(0, 4, size=(80, 40)) * (rng.random((80, 40)) < 0.6)
    counts = scipy.sparse.csc_matrix(dense)
    columns = np.arange(40)
    totals = dense.sum(axis=0)
    for n_top in (1, 5, 50, 79, 80, 200):
        expected = np.sort(dense, axis=0)[::-1][:n_top].sum(axis=0)
        got = qc_droplets.umis_in_top_genes(counts, columns, n_top, totals)
        assert (got == expected).all(), n_top


def test_sex_marker_columns_and_an_absent_marker():
    records = _Records()
    logging.getLogger().addHandler(records)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            t = table(tmp)
    finally:
        logging.getLogger().removeHandler(records)
    a, g = t.loc["AAAA-1"], t.loc["GGGG-1"]
    # chrY: RPS4Y1 1 and DDX3Y 2; UTY is absent from the features and adds nothing.
    assert a[["n_umi_x_marker", "n_umi_chry_markers", "n_chry_markers_detected"]].tolist() == [0, 3, 2]
    assert g[["n_umi_x_marker", "n_umi_chry_markers", "n_chry_markers_detected"]].tolist() == [20, 0, 0]
    assert any("absent from the reference" in m and "UTY" in m for m in records.messages)


def _logged(function):
    """function's result and the messages it logged at INFO or above."""
    records = _Records()
    root = logging.getLogger()
    level = root.level
    root.addHandler(records)
    root.setLevel(logging.INFO)
    try:
        result = function()
    finally:
        root.removeHandler(records)
        root.setLevel(level)
    return result, records.messages


def test_each_warning_is_logged_once_per_capture():
    with tempfile.TemporaryDirectory() as tmp:
        mol, raw, cells = write_inputs(tmp)
        out = os.path.join(tmp, "droplets.preprocessing.tsv.gz")
        markers = os.path.join(tmp, "droplets.preprocessing.sex_markers.tsv.gz")
        _, messages = _logged(lambda: qc_droplets.main(mol, raw, cells, None, out, "cap", FLOOR, settings(), markers))
        assert sum("absent from the reference" in m for m in messages) == 1
        assert sum(m.startswith("gene set mitochondrial") for m in messages) == 1


def test_a_repeated_marker_name_counts_its_first_feature_only():
    # G60 renamed DDX3Y: a second feature with the marker's name, holding 5 UMIs in AAAA-1.
    second = NAMES.index("G60")
    names = list(NAMES)
    names[second] = "DDX3Y"
    umis = {b: {g: n for g, n in u.items() if g != "G60"} for b, u in UMIS.items()}
    with tempfile.TemporaryDirectory() as tmp:
        mol, raw, cells = write_inputs(tmp, names=names, umis=umis, ids=list(IDS), extra=[(second, "AAAA-1", 5)])
        c, messages = _logged(lambda: qc_droplets.load_capture("cap", mol, raw, cells, None, FLOOR, settings()))
        t = qc_droplets.build_table(c).set_index("barcode")
        m = qc_droplets.build_sex_marker_table(c)
    a = t.loc["AAAA-1"]
    # The 5 UMIs of the second DDX3Y feature count in n_umi (26) but not as a marker: RPS4Y1 1, DDX3Y 2.
    assert a["n_umi"] == 26
    assert a[["n_umi_chry_markers", "n_chry_markers_detected"]].tolist() == [3, 2]
    assert sorted(m["gene_id"]) == ["ENSG00003", "ENSG00008", "ENSG00009"]
    assert IDS[second] not in set(m["gene_id"])
    assert sum("more than one feature" in x and "DDX3Y (2 features)" in x for x in messages) == 1


def test_end_to_end_writes_two_checked_deterministic_tables():
    with tempfile.TemporaryDirectory() as tmp:
        mol, raw, cells = write_inputs(tmp)
        out = os.path.join(tmp, "qc", "cap", "droplets.preprocessing.tsv.gz")
        markers = os.path.join(tmp, "qc", "cap", "droplets.preprocessing.sex_markers.tsv.gz")
        qc_droplets.main(mol, raw, cells, None, out, "cap", FLOOR, settings(), markers)
        assert check_qc_tables.check_files([out, markers]) == 0
        first = (open(out, "rb").read(), open(markers, "rb").read())
        qc_droplets.main(mol, raw, cells, None, out, "cap", FLOOR, settings(), markers)
        assert (open(out, "rb").read(), open(markers, "rb").read()) == first
        lines = gzip.decompress(first[1]).decode("utf-8").splitlines()
        assert lines == [
            "capture_id\tbarcode\tgene_id\tsex_marker_gene_name\tsex_marker_set\tn_umi_on_sex_marker",
            "cap\tAAAA-1\tENSG00003\tRPS4Y1\tchry_marker\t1",
            "cap\tAAAA-1\tENSG00009\tDDX3Y\tchry_marker\t2",
            "cap\tGGGG-1\tENSG00008\tXIST\tx_marker\t20",
        ]
        header, *rows = gzip.decompress(first[0]).decode("utf-8").splitlines()
        header = header.split("\t")
        # The 12 gene-share and sex-marker columns; later groups append theirs after them.
        start = header.index("n_umi_mitochondrial")
        new = header[start : start + 12]
        assert new == [
            "n_umi_mitochondrial", "share_umi_mitochondrial", "n_umi_ribosomal_protein",
            "share_umi_ribosomal_protein", "n_umi_haemoglobin", "share_umi_haemoglobin", "n_umi_malat1",
            "share_umi_malat1", "share_umi_top_genes", "n_umi_x_marker", "n_umi_chry_markers",
            "n_chry_markers_detected",
        ]
        values = {row.split("\t")[1]: row.split("\t")[start : start + len(new)] for row in rows}
        assert values["AAAA-1"] == ["4", "0.190476", "3", "0.142857", "1", "0.047619", "5", "0.238095", "1", "0", "3", "2"]
        assert values["CCCC-1"] == ["0", "", "0", "", "0", "", "0", "", "", "0", "0", "0"]
        assert values["GGGG-1"] == ["0", "0", "0", "0", "0", "0", "0", "0", "0.933333", "20", "0", "0"]


def test_no_cell_called():
    """Cell Ranger called no cell: the droplet table and the sex marker table are written and
    checked, with the same marker rows (they do not depend on the cell list)."""
    with tempfile.TemporaryDirectory() as tmp:
        mol, raw, cells = write_inputs(tmp)
        with gzip.open(cells, "wt") as handle:
            handle.write("")
        out = os.path.join(tmp, "qc", "cap", "droplets.preprocessing.tsv.gz")
        markers = os.path.join(tmp, "qc", "cap", "droplets.preprocessing.sex_markers.tsv.gz")
        qc_droplets.main(mol, raw, cells, None, out, "cap", FLOOR, settings(), markers)
        assert check_qc_tables.check_files([out, markers]) == 0
        lines = gzip.decompress(open(markers, "rb").read()).decode("utf-8").splitlines()
        assert [line.split("\t")[1] for line in lines[1:]] == ["AAAA-1", "AAAA-1", "GGGG-1"]


def test_a_set_or_marker_the_reference_lacks_stops_the_rule_before_the_molecule_pass():
    def load(tmp, chosen):
        # A molecule file that does not exist: the stop must come from the feature list first.
        _, raw, cells = write_inputs(tmp)
        missing = os.path.join(tmp, "no_molecule_info.h5")
        return lambda: qc_droplets.load_capture("cap", missing, raw, cells, None, FLOOR, chosen)

    with tempfile.TemporaryDirectory() as tmp:
        _expect_error(load(tmp, settings(haemoglobin="^Hb[ab]-")), "the gene set haemoglobin ('^Hb[ab]-') matches no")
    with tempfile.TemporaryDirectory() as tmp:
        _expect_error(load(tmp, settings(sex_markers={"x_marker": "Xist", "chry_markers": ["DDX3Y"]})), "no x_marker gene (Xist)")
    with tempfile.TemporaryDirectory() as tmp:
        _expect_error(
            load(tmp, settings(sex_markers={"x_marker": "XIST", "chry_markers": ["UTY", "KDM5D"]})),
            "no chry_marker gene (UTY, KDM5D)",
        )
    with tempfile.TemporaryDirectory() as tmp:
        # Without settings the capture loads, and the new columns cannot be built.
        mol, raw, cells = write_inputs(tmp)
        c = qc_droplets.load_capture("cap", mol, raw, cells, None, FLOOR)
        _expect_error(lambda: qc_droplets.build_table(c), "need settings")
        _expect_error(lambda: qc_droplets.build_sex_marker_table(c), "need settings")


def test_check_settings():
    _expect_error(lambda: qc_droplets.check_settings(settings(gene_sets={"mitochondrial": "^MT-"})), "differ from")
    _expect_error(lambda: qc_droplets.check_settings(settings(malat1="(")), "is not a regular expression")
    _expect_error(lambda: qc_droplets.check_settings(settings(top_genes=0)), "at least 1")
    _expect_error(
        lambda: qc_droplets.check_settings(settings(sex_markers={"x_marker": "XIST", "chry_markers": ["XIST"]})),
        "also listed as a chrY marker",
    )
    checked = qc_droplets.check_settings(
        settings(sex_markers={"x_marker": " XIST ", "chry_markers": ["DDX3Y", " DDX3Y", "", "UTY"]})
    )
    assert checked["sex_markers"] == {"x_marker": "XIST", "chry_markers": ["DDX3Y", "UTY"]}
    # The chrY markers may be comma-separated text, as the sex typing's setting writes them.
    checked = qc_droplets.check_settings(settings(sex_markers={"x_marker": "XIST", "chry_markers": "DDX3Y, UTY,"}))
    assert checked["sex_markers"]["chry_markers"] == ["DDX3Y", "UTY"]
    for bad in ({"x_marker": ["XIST"], "chry_markers": ["DDX3Y"]}, {"x_marker": "XIST", "chry_markers": [1, "UTY"]},
                {"x_marker": "XIST", "chry_markers": {"a": "UTY"}}):
        _expect_error(lambda: qc_droplets.check_settings(settings(sex_markers=bad)), "comma-separated text")


def test_matching_is_python_re_search_on_the_name():
    names = np.array(["MT-CO1", "XMT-1", "mt-Co1", "MALAT1", "MALAT1-AS"])
    # Unanchored, a pattern matches anywhere in the name; anchored, only at the start or the end.
    assert qc_droplets.gene_set_features(names, "MT-").tolist() == [True, True, False, False, False]
    assert qc_droplets.gene_set_features(names, "^MT-").tolist() == [True, False, False, False, False]
    # Case matters.
    assert qc_droplets.gene_set_features(names, "^mt-").tolist() == [False, False, True, False, False]
    assert qc_droplets.gene_set_features(names, "^MALAT1$").tolist() == [False, False, False, True, False]
    # A construct R's default (extended) regular expressions lack, read by Python as written.
    assert qc_droplets.gene_set_features(names, r"^MALAT1(?!-)").tolist() == [False, False, False, True, False]


# Every name of GRCh38-2020-A's features.tsv.gz that starts with RP[LS] or HB, or is a chrM gene.
REFERENCE_RP = (
    "RPL10 RPL10A RPL10L RPL11 RPL12 RPL13 RPL13A RPL14 RPL15 RPL17 RPL18 RPL18A RPL19 RPL21 RPL22 "
    "RPL22L1 RPL23 RPL23A RPL24 RPL26 RPL26L1 RPL27 RPL27A RPL28 RPL29 RPL3 RPL30 RPL31 RPL32 RPL34 "
    "RPL34-AS1 RPL35 RPL35A RPL36 RPL36A RPL36AL RPL37 RPL37A RPL38 RPL39 RPL39L RPL3L RPL4 RPL41 RPL5 "
    "RPL6 RPL7 RPL7A RPL7L1 RPL8 RPL9 RPLP0 RPLP1 RPLP2 RPS10 RPS10-NUDT3 RPS11 RPS12 RPS13 RPS14 RPS15 "
    "RPS15A RPS16 RPS17 RPS18 RPS19 RPS19BP1 RPS2 RPS20 RPS21 RPS23 RPS24 RPS25 RPS26 RPS27 RPS27A "
    "RPS27L RPS28 RPS29 RPS3 RPS3A RPS4X RPS4Y1 RPS4Y2 RPS5 RPS6 RPS6KA1 RPS6KA2 RPS6KA2-AS1 "
    "RPS6KA2-IT1 RPS6KA3 RPS6KA4 RPS6KA5 RPS6KA6 RPS6KB1 RPS6KB2 RPS6KB2-AS1 RPS6KC1 RPS6KL1 RPS7 RPS8 "
    "RPS9 RPSA"
).split()
NOT_RIBOSOMAL_PROTEIN = (
    "RPL34-AS1 RPS10-NUDT3 RPS19BP1 RPS6KA1 RPS6KA2 RPS6KA2-AS1 RPS6KA2-IT1 RPS6KA3 RPS6KA4 RPS6KA5 "
    "RPS6KA6 RPS6KB1 RPS6KB2 RPS6KB2-AS1 RPS6KC1 RPS6KL1"
).split()
REFERENCE_HB = "HBA1 HBA2 HBB HBD HBE1 HBEGF HBG1 HBG2 HBM HBP1 HBQ1 HBS1L HBZ".split()
NOT_HAEMOGLOBIN = ["HBEGF", "HBP1", "HBS1L"]
REFERENCE_MT = (
    "MT-ATP6 MT-ATP8 MT-CO1 MT-CO2 MT-CO3 MT-CYB MT-ND1 MT-ND2 MT-ND3 MT-ND4 MT-ND4L MT-ND5 MT-ND6"
).split()


def module_defaults():
    """The default gene sets and the top-genes constant as workflow/rules/qc.smk writes them."""
    text = open(os.path.join(ROOT, "workflow", "rules", "qc.smk"), encoding="utf-8").read()

    def literal(name):
        return ast.literal_eval(re.search(r"^{} = (\{{.*?^\}})".format(name), text, flags=re.S | re.M).group(1))

    return literal("QC_DEFAULTS")["reference"]["gene-sets"], literal("QC_CONSTANTS")["top_genes"]


def test_the_module_defaults_on_the_reference_names():
    gene_sets, top = module_defaults()
    assert gene_sets == DEFAULTS["gene_sets"] and top == DEFAULTS["top_genes"]
    names = np.array(REFERENCE_RP + REFERENCE_HB + REFERENCE_MT + ["MALAT1", "MRPL1", "MRPS2", "XIST"])

    def matched(key):
        return set(names[qc_droplets.gene_set_features(names, gene_sets[key])])

    assert matched("ribosomal-protein") == set(REFERENCE_RP) - set(NOT_RIBOSOMAL_PROTEIN)
    assert len(matched("ribosomal-protein")) == 87
    assert matched("haemoglobin") == set(REFERENCE_HB) - set(NOT_HAEMOGLOBIN)
    assert len(matched("haemoglobin")) == 10
    assert matched("mitochondrial") == set(REFERENCE_MT)
    assert matched("malat1") == {"MALAT1"}


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
