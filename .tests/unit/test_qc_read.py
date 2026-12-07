"""Tests of the diagnostics table loader (workflow/scripts/qc_read.py).

Each test writes its own small tables with the module's writer, so no fixture data is needed. Run
with pytest, or as a script: `python .tests/unit/test_qc_read.py`. Needs numpy and pandas.
"""

import gzip
import json
import os
import sys
import tempfile
import warnings

import pandas as pd

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_io  # noqa: E402
import qc_read  # noqa: E402

DEMO_DICTIONARY = (
    "# qc_columns version 7\n"
    "table\tcolumn\tkey_position\ttype\tunit\tnumerator\tdenominator\tblind_to\twritten_by\tdefinition\tvalues\n"
    "demo.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tgene_id\t2\tid\tgene\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tgene_name_raw\t\tid\tgene\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tn_umi\t\tint\tgene\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tshare_umi\t\tfloat\tgene\tn_umi\ttotal\t\tdemo\t\t\n"
    "demo.preprocessing\tis_marker\t\tbool\tgene\t\t\t\tdemo\t\t\n"
    "demo.preprocessing\tumi_status\t\tcategory\tgene\t\t\t\tdemo\t\tassessed|not_assessed\n"
)

# Ids of bare digits; gene names spelled NA, nan and None (the writer allows such words in a `_raw`
# column only); a missing int, float and bool; an int beyond 32 bits.
DEMO_ROWS = pd.DataFrame(
    {
        "capture_id": ["0012", "0012", "0012", "0012"],
        "gene_id": ["007", "ENSG1", "ENSG2", "ENSG3"],
        "gene_name_raw": ["NA", "nan", "None", "1"],
        "n_umi": [3, 0, None, 12345678901],
        "share_umi": [0.25, 0.0, None, 1.0],
        "is_marker": [True, False, None, True],
        "umi_status": ["assessed", "assessed", "not_assessed", "assessed"],
    }
)


def _demo_dictionary(tmp, text=DEMO_DICTIONARY):
    path = os.path.join(tmp, "qc_columns.tsv")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return qc_read.read_dictionary(path)


def _decompressed(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as handle:
        return handle.read()


def _write_text(path, text):
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


def _raises(call, words):
    try:
        call()
    except (qc_read.TableReadError, ValueError) as err:
        assert words in str(err), (words, str(err))
    else:
        raise AssertionError(f"no error with {words!r}")


def test_round_trip_keeps_types_and_bytes():
    with tempfile.TemporaryDirectory() as tmp:
        dictionary = _demo_dictionary(tmp)
        assert dictionary.version == "7"
        path = os.path.join(tmp, "demo.preprocessing.tsv.gz")
        qc_io.write_table(DEMO_ROWS.copy(), path, "demo.preprocessing", dictionary)
        frame = qc_read.read_table(path, dictionary)
        assert frame.attrs == {"table": "demo.preprocessing", "dictionary_version": "7"}
        assert str(frame["capture_id"].dtype) == "string"
        assert frame["capture_id"].tolist() == ["0012"] * 4
        assert frame["gene_id"].tolist() == ["007", "ENSG1", "ENSG2", "ENSG3"]
        assert frame["gene_name_raw"].tolist() == ["NA", "nan", "None", "1"]
        assert str(frame["n_umi"].dtype) == "Int64"
        assert str(frame["is_marker"].dtype) == "boolean"
        assert str(frame["share_umi"].dtype) == "float64"
        by_gene = frame.set_index("gene_id")
        assert by_gene.loc["007", "n_umi"] == 3
        assert by_gene.loc["ENSG3", "n_umi"] == 12345678901
        assert by_gene.loc["ENSG2", "n_umi"] is pd.NA
        assert pd.isna(by_gene.loc["ENSG2", "share_umi"])
        assert by_gene.loc["ENSG2", "is_marker"] is pd.NA
        assert not by_gene.loc["ENSG1", "is_marker"]
        # Writing what was read gives the same bytes: no 1.0 for 1, no NA for a missing value.
        again = os.path.join(tmp, "again", "demo.preprocessing.tsv.gz")
        qc_io.write_table(frame, again, "demo.preprocessing", dictionary)
        assert _decompressed(again) == _decompressed(path)
        assert b"1.0\t" not in _decompressed(path)
        # The same file read by path to the dictionary.
        assert qc_read.read_table(path, dictionary.path).equals(frame)


def test_bad_values_and_repeated_keys_raise():
    header = "capture_id\tgene_id\tgene_name_raw\tn_umi\tshare_umi\tis_marker\tumi_status\n"
    cases = (
        ("cap\tg1\tA\t1.0\t0.5\ttrue\tassessed\n", "do not parse as int"),
        ("cap\tg1\tA\t01\t0.5\ttrue\tassessed\n", "do not parse as int"),
        ("cap\tg1\tA\t1\t0.5\t1\tassessed\n", "do not parse as bool"),
        ("cap\tg1\tA\t1\tnan\ttrue\tassessed\n", "do not parse as float"),
        ("cap\tg1\tA\t1\t0.5\ttrue\tassessed\ncap\tg1\tA\t2\t0.5\ttrue\tassessed\n", "share a key"),
    )
    with tempfile.TemporaryDirectory() as tmp:
        dictionary = _demo_dictionary(tmp)
        path = os.path.join(tmp, "demo.preprocessing.tsv")
        for body, words in cases:
            _write_text(path, header + body)
            _raises(lambda: qc_read.read_table(path, dictionary), words)
        _write_text(path, header.replace("n_umi\tshare_umi", "share_umi\tn_umi"))
        _raises(lambda: qc_read.read_table(path, dictionary), "header")


def test_dictionary_without_version_line_is_refused():
    with tempfile.TemporaryDirectory() as tmp:
        try:
            _demo_dictionary(tmp, DEMO_DICTIONARY.split("\n", 1)[1])
        except check_qc_tables.DictionaryError as err:
            assert "version" in str(err)
        else:
            raise AssertionError("a dictionary without a version line was read")


# --- a capture folder -------------------------------------------------------------------------

CAP = "0042"
CELLS = ["AAAA-1", "CCCC-1", "GGGG-1"]  # GGGG-1 has no UMI


def _typed(rows, columns):
    names = [c.column for c in columns]
    frame = pd.DataFrame([{n: row.get(n) for n in names} for row in rows], columns=names)
    for c in columns:
        frame[c.column] = frame[c.column].astype(qc_read.DTYPES[c.type] if c.type != "id" else object)
    return frame


def _write(folder, table, rows, dictionary):
    gz = table.startswith("droplet")
    path = os.path.join(folder, table + (".tsv.gz" if gz else ".tsv"))
    qc_io.write_table(_typed(rows, dictionary[table]), path, table, dictionary)


def _dummy(column, barcode):
    """A valid value of a column for a generic row: assessed for a status, 1, 0.5, true, "x"."""
    if column.column == "capture_id":
        return CAP
    if column.column == "barcode":
        return barcode
    if column.type == "category":
        return "assessed" if "assessed" in column.values else column.values[0]
    return {"int": 1, "float": 0.5, "bool": True, "id": "x"}[column.type]


def _capture_folder(tmp, statuses=None, leave_out=()):
    """A capture folder with a row of every table on the droplet key for AAAA-1, rows for the
    sex markers and the run split, and a row of every capture table; a run record from QC_TABLES.
    statuses: {table: capture status word} to set; leave_out: tables the run did not build."""
    dictionary = qc_read.read_dictionary()
    rules = qc_read.rules_registry()
    statuses = dict(statuses or {})
    core = []
    for i, barcode in enumerate(CELLS):
        row = {c.column: _dummy(c, barcode) for c in dictionary[qc_read.CORE_TABLE]}
        row.update(n_umi=[40, 12, 0][i], is_cellranger_cell=i != 1)
        for c in dictionary[qc_read.CORE_TABLE]:
            if c.column.startswith("share_") and i == 2:
                row[c.column] = None  # empty when n_umi is 0
        core.append(row)
    _write(tmp, qc_read.CORE_TABLE, core, dictionary)
    written = {qc_read.CORE_TABLE}
    for name, columns, pivot in qc_read._siblings(dictionary):
        if name in leave_out:
            continue
        if name == "droplets.preprocessing.sex_markers":
            rows = [
                dict(capture_id=CAP, barcode="AAAA-1", gene_id="ENSG1", sex_marker_gene_name="XIST",
                     sex_marker_set="x_marker", n_umi_on_sex_marker=5),
                dict(capture_id=CAP, barcode="AAAA-1", gene_id="ENSG2", sex_marker_gene_name="RPS4Y1",
                     sex_marker_set="chry_marker", n_umi_on_sex_marker=2),
                dict(capture_id=CAP, barcode="CCCC-1", gene_id="ENSG2", sex_marker_gene_name="RPS4Y1",
                     sex_marker_set="chry_marker", n_umi_on_sex_marker=1),
            ]
        elif pivot is not None:
            rows = []
            for level in ("FC2", "FC1"):
                for barcode in ("AAAA-1", "TTTT-1"):  # TTTT-1: in the table's domain, not a droplet candidate
                    row = {c.column: _dummy(c, barcode) for c in columns}
                    row[pivot] = level
                    rows.append(row)
        else:
            rows = [{c.column: _dummy(c, "AAAA-1") for c in columns}]
            if name in ("droplets.preprocessing.mismatches", "droplets.preprocessing.read_classes"):
                rows.append({c.column: _dummy(c, "TTTT-1") for c in columns})
            if name == "droplets.preprocessing.index_hopping":
                rows[0].update(n_molecules_assessed=40, n_molecules_shared=4, leading_candidate_capture_id="0043",
                               leading_candidate_status="unique", share_molecules_mate_more_reads=0.05)
        _write(tmp, name, rows, dictionary)
        written.add(name)
    # One row of every capture table, so each capture status a table names is readable.
    for name, columns in dictionary.items():
        if name.split(".")[0] == "captures" and name in rules:
            row = {c.column: _dummy(c, None) for c in columns}
            for c in columns:
                if c.status_column:
                    row[c.column] = None  # empty, so any status word is allowed
            for table, word in statuses.items():
                reference = rules[table]["capture_status"]
                if reference and reference.rsplit(".", 1)[0] == name:
                    row[reference.rsplit(".", 1)[1]] = word
            _write(tmp, name, [row], dictionary)
            written.add(name)
    tables = {}
    words = {rules[table]["capture_status"]: word for table, word in statuses.items()}
    for name in written:
        entry = rules[name]
        word = words.get(entry["capture_status"], "assessed") if entry["capture_status"] else "assessed"
        tables[entry["file"]] = dict(domain=entry["domain"], absent_row_means=entry["absent_row_means"],
                                     capture_status=word, n_rows=0, sha256="")
    record = dict(capture_id=CAP, run_id="r1", tables=tables,
                  dictionaries={"qc_columns.tsv": {"version": dictionary.version}},
                  parameters={"sex_markers": {"x_marker": "XIST", "chry_markers": ["RPS4Y1", "UTY", "ZFY"]}})
    with open(os.path.join(tmp, "run.json"), "w", encoding="utf-8") as handle:
        json.dump(record, handle)
    return dictionary


def test_load_droplets_over_every_sibling_kind():
    with tempfile.TemporaryDirectory() as tmp:
        folder = os.path.join(tmp, CAP)
        os.makedirs(folder)
        dictionary = _capture_folder(folder, leave_out=("droplets.preprocessing.predemux",))
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            frame = qc_read.load_droplets(folder)
        # One row per droplet candidate, in the droplet table's order; ids stay text.
        assert frame["barcode"].tolist() == CELLS
        assert frame["capture_id"].tolist() == [CAP] * 3
        assert frame.attrs["capture_id"] == CAP and frame.attrs["run_id"] == "r1"
        # Every value column of every sibling is there, built or not, wide or pivoted.
        for name, columns, pivot in qc_read._siblings(dictionary):
            topic = name[len(qc_read.CORE_TABLE) + 1:]
            assert qc_read.HAS_ROW + topic in frame and qc_read.CAPTURE_STATUS + topic in frame, topic
            if pivot is None:
                for c in columns:
                    assert c.column in frame, (name, c.column)
        f = frame.set_index("barcode")
        # A sibling the run did not build: its columns and flags are missing.
        assert f["first_failed_step"].isna().all()
        assert f["has_row__predemux"].isna().all() and f["capture_status__predemux"].isna().all()
        # outside_domain: a candidate with no row stays missing.
        assert f["has_row__mismatches"].tolist() == [True, False, False]
        assert f.loc["AAAA-1", "n_bam_reads_unmapped"] == 1
        assert f.loc[["CCCC-1", "GGGG-1"], "n_bam_reads_unmapped"].isna().all()
        assert f["capture_status__mismatches"].tolist() == ["assessed"] * 3
        # see_columns, filled column by column: n_molecules_assessed is the droplet's n_umi (its
        # same_as), the counts 0, the share 0 or empty with no molecule, the status no_candidate.
        assert f.loc["CCCC-1", "n_molecules_assessed"] == 12
        assert f.loc["CCCC-1", "n_molecules_shared"] == 0
        assert f.loc["CCCC-1", "share_molecules_mate_more_reads"] == 0.0
        assert pd.isna(f.loc["GGGG-1", "share_molecules_mate_more_reads"])
        assert f.loc["CCCC-1", "leading_candidate_status"] == "no_candidate"
        assert pd.isna(f.loc["CCCC-1", "leading_candidate_capture_id"])
        assert pd.isna(f.loc["CCCC-1", "n_molecules_leading_candidate"])
        assert f.loc["AAAA-1", "leading_candidate_capture_id"] == "0043"
        # zero, pivoted by gene name: a configured marker with no row is 0, also UTY and ZFY,
        # which no barcode holds (no ambient gene table here, so the reference is not known).
        assert f["n_umi_on_sex_marker__XIST"].tolist() == [5, 0, 0]
        assert f["n_umi_on_sex_marker__RPS4Y1"].tolist() == [2, 1, 0]
        assert f["n_umi_on_sex_marker__UTY"].tolist() == [0, 0, 0]
        assert str(f["n_umi_on_sex_marker__XIST"].dtype) == "Int64"
        assert [c for c in frame.columns if c.startswith("n_umi_on_sex_marker__")] == [
            "n_umi_on_sex_marker__" + m for m in ("XIST", "RPS4Y1", "UTY", "ZFY")]
        assert f["has_row__sex_markers"].tolist() == [True, True, False]
        # outside_domain, pivoted by flow cell, levels in C order; the per-barcode column once.
        split = [c for c in frame.columns if c.startswith("n_bam_reads_confidently_mapped_on_flowcell__")]
        assert split == ["n_bam_reads_confidently_mapped_on_flowcell__FC1", "n_bam_reads_confidently_mapped_on_flowcell__FC2"]
        assert f.loc["AAAA-1", split[0]] == 1 and pd.isna(f.loc["CCCC-1", split[0]])
        assert f.loc["AAAA-1", "n_bam_reads_confidently_mapped"] == 1
        # No sibling row outside the droplet table is kept by default.
        assert "TTTT-1" not in f.index and qc_read.HAS_ROW_DROPLETS not in frame
        # keep_outside_rows keeps them after the candidates, unfilled.
        wide = qc_read.load_droplets(folder, keep_outside_rows=True).set_index("barcode")
        assert wide.index.tolist() == CELLS + ["TTTT-1"]
        assert wide[qc_read.HAS_ROW_DROPLETS].tolist() == [True, True, True, False]
        assert pd.isna(wide.loc["TTTT-1", "n_umi"]) and wide.loc["TTTT-1", "n_bam_reads_unmapped"] == 1
        assert wide.loc["TTTT-1", "capture_id"] == CAP
        assert pd.isna(wide.loc["TTTT-1", "n_umi_on_sex_marker__XIST"])
        assert pd.isna(wide.loc["TTTT-1", "n_molecules_shared"])
        assert wide.loc["CCCC-1", "n_molecules_shared"] == 0


def test_absent_rows_stay_missing_unless_assessed():
    with tempfile.TemporaryDirectory() as tmp:
        _capture_folder(tmp, statuses={"droplets.preprocessing.index_hopping": "not_assessed",
                                       "droplets.preprocessing.mismatches": "bam_not_produced"})
        f = qc_read.load_droplets(tmp).set_index("barcode")
        assert pd.isna(f.loc["CCCC-1", "n_molecules_shared"])
        assert pd.isna(f.loc["CCCC-1", "leading_candidate_status"])
        assert f["capture_status__index_hopping"].tolist() == ["not_assessed"] * 3
        status = qc_read.value_status(f.reset_index(), "n_molecules_shared")
        assert status.tolist() == ["not_assessed"] * 3
        assert qc_read.value_status(f.reset_index(), "n_bam_reads_unmapped").tolist() == ["bam_not_produced"] * 3
        # The sex markers have no capture status of their own: still filled.
        assert f["n_umi_on_sex_marker__XIST"].tolist() == [5, 0, 0]


def test_marker_the_reference_lacks_is_missing_not_zero():
    with tempfile.TemporaryDirectory() as tmp:
        dictionary = _capture_folder(tmp)
        table = "genes.preprocessing.ambient_rank_window"
        names = [c.column for c in dictionary[table]]
        gene_name = [n for n in names if n.endswith("gene_name")][0]
        rows = []
        for i, name in enumerate(("XIST", "RPS4Y1", "UTY")):  # ZFY is not a gene of this reference
            row = {c.column: _dummy(c, None) for c in dictionary[table]}
            row.update({"gene_id": f"ENSG{i + 1}", gene_name: name})
            for c in dictionary[table]:
                if c.type == "int" and c.key_position is None:
                    row[c.column] = i + 1
            rows.append(row)
        _write(tmp, table, rows, dictionary)
        with open(os.path.join(tmp, "run.json"), encoding="utf-8") as handle:
            record = json.load(handle)
        record["tables"][table + ".tsv.gz"] = dict(domain="genes", absent_row_means="outside_domain",
                                                   capture_status="assessed", n_rows=3, sha256="")
        with open(os.path.join(tmp, "run.json"), "w", encoding="utf-8") as handle:
            json.dump(record, handle)
        f = qc_read.load_droplets(tmp).set_index("barcode")
        assert f["n_umi_on_sex_marker__UTY"].tolist() == [0, 0, 0]
        assert f["n_umi_on_sex_marker__ZFY"].isna().all()


def test_value_status_words():
    with tempfile.TemporaryDirectory() as tmp:
        _capture_folder(tmp, leave_out=("droplets.preprocessing.predemux",))
        frame = qc_read.load_droplets(tmp)
        assert qc_read.value_status(frame, "first_failed_step").tolist() == ["not_built"] * 3
        assert qc_read.value_status(frame, "n_bam_reads_unmapped").tolist() == ["assessed", "no_row", "no_row"]
        # A status column of the row (status_column in the dictionary) gives the word.
        assert qc_read.value_status(frame, "mismatches_per_100_bases_screen").tolist() == ["assessed", "no_row", "no_row"]
        # A filled row is assessed; a value its definition leaves empty on a filled row is no_row.
        assert qc_read.value_status(frame, "n_molecules_shared").tolist() == ["assessed"] * 3
        assert qc_read.value_status(frame, "leading_candidate_capture_id").tolist() == ["assessed", "no_row", "no_row"]
        # A pivoted column takes its value column's status; a core value empty by definition is empty.
        assert qc_read.value_status(frame, "n_umi_on_sex_marker__UTY").tolist() == ["assessed"] * 3
        assert qc_read.value_status(frame, "share_umi_mitochondrial").tolist() == ["assessed", "assessed", "empty"]
        # A row status of assessed allows a value without promising one: empty stays empty, and
        # another word gives the reason.
        changed = frame.copy()
        changed.loc[0, "mismatches_per_100_bases_screen"] = float("nan")
        assert qc_read.value_status(changed, "mismatches_per_100_bases_screen").tolist()[0] == "empty"
        changed.loc[0, "mismatch_screen_status"] = "no_coverage"
        assert qc_read.value_status(changed, "mismatches_per_100_bases_screen").tolist()[0] == "no_coverage"
        _raises(lambda: qc_read.value_status(frame, "barcode"), "not a value column")


def test_version_and_folder_faults_raise():
    with tempfile.TemporaryDirectory() as tmp:
        _capture_folder(tmp)
        path = os.path.join(tmp, "run.json")
        with open(path, encoding="utf-8") as handle:
            record = json.load(handle)
        record["dictionaries"]["qc_columns.tsv"]["version"] = "999"
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(record, handle)
        _raises(lambda: qc_read.load_droplets(tmp), "version 999")
        record["dictionaries"]["qc_columns.tsv"]["version"] = qc_read.read_dictionary().version
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(record, handle)
        os.remove(os.path.join(tmp, "droplets.preprocessing.mismatches.tsv.gz"))
        _raises(lambda: qc_read.load_droplets(tmp), "lists droplets.preprocessing.mismatches")


def test_registry_without_a_run_record_comes_from_qc_tables():
    with tempfile.TemporaryDirectory() as tmp:
        _capture_folder(tmp, statuses={"droplets.preprocessing.index_hopping": "not_assessed"})
        with_record = qc_read.table_registry(tmp)
        os.remove(os.path.join(tmp, "run.json"))
        without = qc_read.table_registry(tmp)
        assert set(with_record) == set(without)
        for name, spec in without.items():
            assert spec[:3] == with_record[name][:3], name
            assert spec.capture_status == with_record[name].capture_status, name
        f = qc_read.load_droplets(tmp).set_index("barcode")
        assert pd.isna(f.loc["CCCC-1", "n_molecules_shared"])


def test_qc_tables_and_fill_plans_agree():
    dictionary = qc_read.read_dictionary()
    rules = qc_read.rules_registry()
    assert qc_read.CORE_TABLE in rules
    for name, entry in rules.items():
        assert name in dictionary, name
        assert entry["absent_row_means"] in ("zero", "outside_domain", "not_applicable", "see_columns"), name
        assert entry["domain"], name
    siblings = [name for name, _, _ in qc_read._siblings(dictionary)]
    assert siblings and set(siblings) <= set(rules)
    for name in siblings:
        if rules[name]["absent_row_means"] != "see_columns":
            continue
        plan = qc_read.SEE_COLUMNS_FILLS.get(name)
        assert plan is not None, f"{name}: see_columns with no fill plan"
        columns = {c.column: c for c in dictionary[name] if c.key_position is None}
        assert set(plan) == set(columns), name
        for column, how in plan.items():
            if how[0] == "word":
                assert how[1] in columns[column].values, (name, column)
            if how[0] == "same_as":
                assert columns[column].same_as.startswith(qc_read.CORE_TABLE + "."), (name, column)
            if how[0] == "zero_where":
                assert how[1] in columns, (name, column)
    for name in qc_read.SEE_COLUMNS_FILLS:
        assert rules[name]["absent_row_means"] == "see_columns", name


def test_join_counts_and_default_columns():
    dictionary = qc_read.read_dictionary()
    owners = qc_read._owners(dictionary)
    droplet_tables = {qc_read.CORE_TABLE} | {name for name, _, _ in qc_read._siblings(dictionary)}
    assert 25 <= len(qc_read.DEFAULT_CELL_COLUMNS) <= 35
    for column, reason in qc_read.DEFAULT_CELL_COLUMNS.items():
        assert column in owners and owners[column][0] in droplet_tables, column
        assert reason and "\n" not in reason, column
    with tempfile.TemporaryDirectory() as tmp:
        _capture_folder(tmp)
        frame = qc_read.load_droplets(tmp)
        table, missing = qc_read.join_counts(["GGGG-1", "AAAA-1", "TTTT-1"], frame)
        assert table.index.tolist() == ["GGGG-1", "AAAA-1", "TTTT-1"]
        assert list(table.columns) == list(qc_read.DEFAULT_CELL_COLUMNS)
        assert table["n_umi"].tolist()[:2] == [0, 40]
        assert pd.isna(table.loc["TTTT-1", "n_umi"])
        assert missing["barcode"].tolist() == ["TTTT-1"]
        # Several captures: barcodes given with their capture.
        other = frame.copy()
        other["capture_id"] = "0099"
        both = pd.concat([frame, other], ignore_index=True)
        _raises(lambda: qc_read.join_counts(["AAAA-1"], both), "give capture_id")
        cells = pd.DataFrame({"capture_id": ["0099", CAP], "barcode": ["CCCC-1", "CCCC-1"]}, index=["a", "b"])
        table, missing = qc_read.join_counts(cells, both, columns=["n_umi"])
        assert table["n_umi"].tolist() == [12, 12] and table.index.tolist() == ["a", "b"] and missing.empty
        # A key written twice raises.
        _raises(lambda: qc_read.join_counts(["AAAA-1"], pd.concat([frame, frame]), capture_id=CAP), "twice")


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
