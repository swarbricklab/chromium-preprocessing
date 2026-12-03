"""Read the diagnostics (qc) tables back into pandas, typed from the column dictionary.

No rule runs this file: it is for a consumer that reads the tables. The tables are written by
qc_io.write_table() and described column by column in workflow/schemas/qc_columns.tsv. This module
reads them back without guessing: every value is typed from its column's dictionary row, so a
capture id or a gene id of bare digits stays text, a gene spelled NA stays a gene, and an integer
never comes back as 1.0. It needs pandas (and numpy, which pandas brings), and check_qc_tables.py
beside it, which needs the standard library only.

Use it from a checkout of the module, by path:

    import sys
    sys.path.insert(0, "<module checkout>/workflow/scripts")
    import qc_read

API
---
read_dictionary(path=None) -> Dictionary
    The column dictionary ({table: [Column, ...]}) with its path and the version of its version
    line. None reads the module's own.
read_table(path, dictionary=None) -> DataFrame
    One table, typed from the dictionary rows its file name names: id and category columns as
    pandas strings, int as nullable Int64, bool as nullable boolean, float as float64; the empty
    string is missing (pd.NA, or NaN in a float column). Raises TableReadError when the header
    differs from the dictionary, a value does not parse as its type, or a key is written twice.
read_text(path), cast_table(text, table, dictionary)
    The file with every value as written (str), and the typing of such a frame, which returns its
    problems instead of raising.
table_registry(capture_dir=None, rules=None) -> {table: TableSpec}
    What each table's absent rows mean and the capture's status for it: from the capture's run
    record (run.json) when there is one, else from QC_TABLES in workflow/rules/qc.smk.
load_droplets(capture_dir, dictionary=None, keep_outside_rows=False) -> DataFrame
    One row per droplet candidate of the capture's droplet table (droplets.preprocessing), with
    every table on the droplet key (capture_id, barcode) joined in: the long ones pivoted wide, an
    absent row filled by what its absence means (the table's absent_row_means), and the capture's
    status for each table as a column. keep_outside_rows also keeps the rows of a table's own
    domain that are not droplet candidates.
value_status(frame, column, dictionary=None) -> Series
    Why each row's value of a column of the loaded frame is what it is: assessed, a capture's or a
    row's status word, or a word of this module (STATUS_WORDS).
join_counts(barcodes, droplets, columns=None, capture_id=None) -> (DataFrame, DataFrame)
    Attach per-barcode columns to a list of barcodes (an object's cells). Returns the columns,
    indexed as the barcodes were given, and the barcodes with no row in the droplet frame.
DEFAULT_CELL_COLUMNS
    About 30 columns for a Seurat or AnnData object's cell table, each with a one-line reason.

A share_ column is a proportion from 0 to 1, where Seurat's PercentageFeatureSet() and scanpy's
pct_counts_* give 0 to 100: multiply by 100 to compare. An empty value is missing for the reason
value_status() gives; read it with its status, never as 0.

Command line
------------
    python qc_read.py TABLE [TABLE ...]      # read each table and print its shape
    python qc_read.py --droplets CAPTURE_DIR # load the joined droplet frame and print its shape
"""

import argparse
import ast
import collections
import csv
import gzip
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd

try:
    import check_qc_tables
except ImportError:  # imported by file location rather than from the scripts folder
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import check_qc_tables

__all__ = [
    "TableReadError",
    "Dictionary",
    "TableSpec",
    "DEFAULT_CELL_COLUMNS",
    "SEE_COLUMNS_FILLS",
    "STATUS_WORDS",
    "read_dictionary",
    "read_text",
    "cast_table",
    "read_table",
    "rules_registry",
    "table_registry",
    "load_droplets",
    "value_status",
    "join_counts",
]

MODULE_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RULES = os.path.join(MODULE_ROOT, "workflow", "rules", "qc.smk")
RUN_RECORD = "run.json"
DICTIONARY_FILE = os.path.basename(check_qc_tables.DICTIONARY)

CORE_TABLE = "droplets.preprocessing"
DROPLET_UNIT = "droplets"
DROPLET_KEY = ("capture_id", "barcode")
ASSESSED = check_qc_tables.STATUS_ASSESSED
# Columns the loader makes contain this separator, which no dictionary name holds: a pivoted value
# (<column>__<level>), has_row__<topic> and capture_status__<topic>.
SEPARATOR = "__"
HAS_ROW = "has_row" + SEPARATOR
CAPTURE_STATUS = "capture_status" + SEPARATOR
# With keep_outside_rows: true for a droplet candidate, false for a row kept from another domain.
HAS_ROW_DROPLETS = HAS_ROW + DROPLET_UNIT

# Words of value_status() that are this module's, not a table's.
STATUS_WORDS = {
    "not_built": "the run built no such table (its setting is off, or the folder predates it)",
    "no_row": "the table has no row for the barcode, and the loader filled no value for it",
    "empty": "the table's row leaves the value empty; the column's definition says when",
}

INT_PATTERN = r"-?(0|[1-9][0-9]*)"
TEXT_DTYPE = pd.StringDtype("python")
DTYPES = {"id": TEXT_DTYPE, "category": TEXT_DTYPE, "int": "Int64", "bool": "boolean", "float": "float64"}


class TableReadError(ValueError):
    """A table file does not read as its column dictionary describes it."""


# --- the dictionary ---------------------------------------------------------------------------


class Dictionary(dict):
    """{table: [Column, ...]} of a column dictionary, with its path and its version line's
    version."""

    def __init__(self, tables, path, version):
        super().__init__(tables)
        self.path = path
        self.version = version


def read_dictionary(path=None):
    """The column dictionary at path (the module's own when None), checked as check_qc_tables reads
    it, with the version of its line `# qc_columns version <v>`."""
    path = check_qc_tables.DICTIONARY if path is None else str(path)
    tables = check_qc_tables.read_dictionary(path)
    _, version = check_qc_tables.read_dictionary_version(path)
    return Dictionary(tables, path, version)


def _dictionary(dictionary):
    """A Dictionary from None (the module's own), a path, or a dict already read."""
    if dictionary is None or isinstance(dictionary, (str, os.PathLike)):
        return read_dictionary(dictionary)
    if isinstance(dictionary, Dictionary):
        return dictionary
    return Dictionary(dictionary, None, None)


def _owners(dictionary):
    """{column: (table, Column)} of every column that is not a key column."""
    return {c.column: (t, c) for t, columns in dictionary.items() for c in columns if c.key_position is None}


# --- one table --------------------------------------------------------------------------------


def _open_text(path):
    with open(path, "rb") as raw:
        gzipped = raw.read(2) == b"\x1f\x8b"
    if gzipped:
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


def read_text(path):
    """Every value of a table file as written: a DataFrame of str, no value converted, the empty
    string kept as the empty string."""
    with _open_text(path) as handle:
        return pd.read_csv(
            handle,
            sep="\t",
            dtype=str,
            keep_default_na=False,
            na_filter=False,
            quoting=csv.QUOTE_NONE,
            lineterminator="\n",
            engine="c",
        )


def _cast_column(values, column):
    """(typed Series, number of values that do not parse) for one column of str values."""
    empty = values == ""
    kind = column.type
    if kind in ("id", "category"):
        return values.astype(TEXT_DTYPE).mask(empty, pd.NA), 0
    if kind == "int":
        typed = pd.Series(pd.NA, index=values.index, dtype="Int64")
        given = values[~empty]
        try:  # the fast path: every value is an integer written as the writer writes one
            numbers = given.astype("int64")
            if (numbers.astype(str) == given).all():
                typed[~empty] = numbers.to_numpy()
                return typed, 0
        except (ValueError, OverflowError):
            pass
        ok = values.str.fullmatch(INT_PATTERN)
        good = ~empty & ok
        if good.any():
            typed[good] = values[good].astype("int64").to_numpy()
        return typed, int((~empty & ~ok).sum())
    if kind == "float":
        typed = pd.to_numeric(values.mask(empty), errors="coerce").astype("float64")
        bad = ~empty & (typed.isna() | ~np.isfinite(typed.fillna(0.0)))
        return typed.mask(bad), int(bad.sum())
    if kind == "bool":
        typed = values.map({"true": True, "false": False}).astype("boolean")
        return typed, int((~empty & typed.isna()).sum())
    raise TableReadError(f"column {column.column}: unknown type {kind}")


def cast_table(text, table, dictionary):
    """Type a frame of str values (read_text) from the dictionary rows of `table`.

    Returns (typed DataFrame, problems). A problem names the header when it differs from the
    dictionary, each column with values that do not parse as its type (counted), and a key written
    twice. The typed frame has the dictionary's columns in its order, or is None when the header
    differs."""
    if table not in dictionary:
        raise TableReadError(f"table {table} is not in the column dictionary")
    columns = dictionary[table]
    names = [c.column for c in columns]
    if list(text.columns) != names:
        return None, [f"{table}: header {list(text.columns)} is not the dictionary's {names}"]
    problems = []
    typed = {}
    for column in columns:
        series, n_bad = _cast_column(text[column.column], column)
        if n_bad:
            example = text[column.column][series.isna() & (text[column.column] != "")].iloc[0]
            problems.append(
                f"{table}.{column.column}: {n_bad} values do not parse as {column.type} "
                f"(first: {example!r})"
            )
        typed[column.column] = series
    frame = pd.DataFrame(typed, index=text.index)
    keys = [c.column for c in check_qc_tables.key_columns(columns)]
    repeated = frame.duplicated(subset=keys, keep=False)
    if repeated.any():
        first = frame.loc[repeated, keys].iloc[0].tolist()
        problems.append(f"{table}: {int(repeated.sum())} rows share a key (first: {first})")
    return frame, problems


def read_table(path, dictionary=None):
    """One diagnostics table, typed from its dictionary rows (found from the file name).

    dictionary: a Dictionary, a path, or None for the module's own. id and category: pandas string
    dtype; int: Int64; bool: boolean; float: float64. The empty string is missing. The frame's
    attrs hold the table's name and the dictionary's version. Raises TableReadError on a header
    unlike the dictionary's, a value that does not parse as its column's type, or a key written
    twice."""
    dictionary = _dictionary(dictionary)
    table = check_qc_tables.table_name(str(path))
    frame, problems = cast_table(read_text(path), table, dictionary)
    if problems:
        raise TableReadError(f"{path}:\n  " + "\n  ".join(problems))
    frame.attrs = {"table": table, "dictionary_version": dictionary.version}
    return frame


# --- what each table's absent rows mean -------------------------------------------------------

# What a run record or QC_TABLES says about a table. capture_status: the capture's status word for
# the table (assessed when the table has no capture status), or None when it is not known.
TableSpec = collections.namedtuple("TableSpec", ("name", "domain", "absent_row_means", "capture_status"))


def _literal(node):
    return node.value if isinstance(node, ast.Constant) else None


def rules_registry(rules=None):
    """{table name: {file, rule, domain, absent_row_means, capture_status, per_capture}} of the
    QcTable lines of QC_TABLES in workflow/rules/qc.smk (the module's own when rules is None),
    read without running Snakemake. capture_status is "<table>.<column>" or None. A setting given as
    a name (enabled=QC_PREDEMUX) is not read; cohort copies, which qc.smk adds later, are not
    listed."""
    rules = RULES if rules is None else str(rules)
    with open(rules, encoding="utf-8") as handle:
        lines = handle.read().split("\n")
    try:
        start = lines.index("QC_TABLES = [")
        end = lines.index("]", start)
    except ValueError:
        raise TableReadError(f"{rules}: no list 'QC_TABLES = [' ... ']' at the start of a line")
    tree = ast.parse("\n".join(lines[start: end + 1]))
    registry = {}
    for call in tree.body[0].value.elts:
        values = {k.arg: _literal(k.value) for k in call.keywords}
        file = _literal(call.args[0])
        name = check_qc_tables.table_name(file)
        registry[name] = {
            "file": file,
            "rule": values.get("rule"),
            "domain": values.get("domain"),
            "absent_row_means": values.get("absent_row_means"),
            "capture_status": values.get("capture_status"),
            "per_capture": values.get("per_capture", True) is not False,
        }
    return registry


def _read_record(capture_dir):
    path = os.path.join(capture_dir, RUN_RECORD)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def _table_path(capture_dir, table):
    for suffix in check_qc_tables.TABLE_SUFFIXES:
        path = os.path.join(capture_dir, table + suffix)
        if os.path.exists(path):
            return path
    return None


def _status_word(capture_dir, reference):
    """The one word of the column `<table>.<column>` names, read from that table in the folder, or
    None when the table is absent or holds not one word."""
    if not reference:
        return ASSESSED
    table, column = reference.rsplit(".", 1)
    path = _table_path(capture_dir, table)
    if path is None:
        return None
    words = set(read_text(path)[column])
    return words.pop() if len(words) == 1 else None


def table_registry(capture_dir=None, rules=None, record=None):
    """{table name: TableSpec} of the per-capture tables a capture's run built.

    From the capture's run record (run.json in capture_dir, or record), which lists every table the
    run built with its domain, absent_row_means and the capture's status for it. Without a record,
    from QC_TABLES (rules_registry) for the tables in the folder, with each capture status read
    from the capture table it names."""
    record = _read_record(capture_dir) if record is None and capture_dir else record
    specs = {}
    if record is not None:
        for file, entry in record.get("tables", {}).items():
            name = check_qc_tables.table_name(file)
            specs[name] = TableSpec(
                name, entry.get("domain"), entry.get("absent_row_means"), entry.get("capture_status")
            )
        return specs
    for name, entry in rules_registry(rules).items():
        if not entry["per_capture"] or capture_dir is None or _table_path(capture_dir, name) is None:
            continue
        specs[name] = TableSpec(
            name, entry["domain"], entry["absent_row_means"], _status_word(capture_dir, entry["capture_status"])
        )
    return specs


# --- the droplet frame ------------------------------------------------------------------------

# How a droplet candidate with no row in a table whose absent_row_means is see_columns is filled,
# column by column, from the definitions of its columns (each says what such a candidate has):
#   ("same_as",)            the value of the droplet-table column the dictionary's same_as names
#   ("zero",)               0
#   ("zero_where", column)  0 where that column (of this table, once filled) is above 0, else empty
#   ("word", word)          that category word
#   ("empty",)              missing
# A test checks that every column of every see_columns table in QC_TABLES has an entry here.
SEE_COLUMNS_FILLS = {
    "droplets.preprocessing.index_hopping": {
        "n_molecules_assessed": ("same_as",),
        "n_molecules_shared": ("zero",),
        "n_molecules_mate_more_reads": ("zero",),
        "n_molecules_mate_equal_reads": ("zero",),
        "n_molecules_mate_fewer_reads": ("zero",),
        "n_molecules_mate_fewer_reads_under_min_frac": ("zero",),
        "n_molecules_swapped_drops_removed": ("zero",),
        "share_molecules_mate_more_reads": ("zero_where", "n_molecules_assessed"),
        "n_candidate_sources": ("zero",),
        "leading_candidate_capture_id": ("empty",),
        "n_molecules_leading_candidate": ("empty",),
        "leading_candidate_status": ("word", "no_candidate"),
    },
}


def _zero_pivot_levels(table, record):
    """Levels of a long table whose absent rows are zero and whose levels are settings, not data:
    names a column must exist for even when no barcode has a row. The sex markers are the only such
    table: the run record's x_marker, then its chrY markers."""
    if table != "droplets.preprocessing.sex_markers" or record is None:
        return []
    markers = record.get("parameters", {}).get("sex_markers", {})
    names = [markers["x_marker"]] if markers.get("x_marker") else []
    return names + [m for m in markers.get("chry_markers", []) if m not in names]


def _reference_gene_names(capture_dir, specs, dictionary):
    """Gene names of the capture's Gene Expression features, from the ambient gene table, which
    has a row for every such gene when its capture status is assessed; None otherwise."""
    table = "genes.preprocessing.ambient_rank_window"
    spec = specs.get(table)
    if spec is None or spec.capture_status != ASSESSED or table not in dictionary:
        return None
    names = [c.column for c in dictionary[table] if c.column.endswith("gene_name")]
    path = _table_path(capture_dir, table)
    if not names or path is None:
        return None
    return set(read_text(path)[names[0]])


def _siblings(dictionary):
    """Tables of the droplet unit on the droplet key, other than the droplet table, in dictionary
    order: (name, columns, pivot column or None)."""
    found = []
    for name, columns in dictionary.items():
        if name == CORE_TABLE or name.split(".")[0] != DROPLET_UNIT:
            continue
        keys = [c.column for c in check_qc_tables.key_columns(columns)]
        if tuple(keys[:2]) != DROPLET_KEY or len(keys) > 3:
            continue
        found.append((name, columns, keys[2] if len(keys) == 3 else None))
    return found


def _missing(dtype, index):
    return pd.Series(np.nan if dtype == "float64" else pd.NA, index=index, dtype=dtype)


def _long_layout(columns, pivot):
    """(once, labels, values) of a long table: columns with one value per barcode (unit droplet),
    id or category columns that describe the level (the first id one names it), and the values
    pivoted to one column per level."""
    once, labels, values = [], [], []
    for c in columns:
        if c.key_position is not None:
            continue
        if c.unit == "droplet":
            once.append(c)
        elif c.type in ("id", "category"):
            labels.append(c)
        else:
            values.append(c)
    return once, labels, values


def _fill(joined, rows, columns, means, table, core):
    """Fill rows (a boolean array) of joined, the droplet candidates with no row in table, by what
    their absence means. Returns the columns filled."""
    if not rows.any():
        return []
    filled = []
    if means == "zero":
        for c in columns:
            if c.type == "int" and c.column in joined:
                joined.loc[rows, c.column] = 0
                filled.append(c)
    elif means == "see_columns":
        plan = SEE_COLUMNS_FILLS.get(table)
        if plan is None:
            warnings.warn(f"{table}: absent_row_means is see_columns and the loader has no fill for it")
            return []
        by_name = {c.column: c for c in columns}
        for name, how in plan.items():
            c = by_name[name]
            if how[0] == "same_as":
                target_table, target = c.same_as.rsplit(".", 1)
                if target_table != CORE_TABLE:
                    raise TableReadError(f"{table}.{name}: same_as {c.same_as} is not a droplet-table column")
                joined.loc[rows, name] = core[target].to_numpy()[rows]
            elif how[0] == "zero":
                joined.loc[rows, name] = 0
            elif how[0] == "zero_where":
                positive = (joined[how[1]] > 0).fillna(False).to_numpy(dtype=bool)
                joined.loc[rows & positive, name] = 0.0
            elif how[0] == "word":
                joined.loc[rows, name] = how[1]
            elif how[0] != "empty":
                raise TableReadError(f"{table}.{name}: unknown fill {how!r}")
            if how[0] != "empty":
                filled.append(c)
    for c in filled:
        if c.status_column and c.status_column in joined:
            joined.loc[rows, c.status_column] = ASSESSED
    return filled


def _check_capture(frame, capture_id, table):
    ids = set(frame["capture_id"].dropna())
    if ids - {capture_id}:
        raise TableReadError(f"{table}: rows of captures {sorted(ids - {capture_id})} in the folder of {capture_id}")


def load_droplets(capture_dir, dictionary=None, keep_outside_rows=False):
    """One row per (capture_id, barcode) of a capture's droplet table, with its siblings joined.

    capture_dir: the capture's folder of tables (summary/qc/<capture>/, or <outs.qc>/<capture>/).
    dictionary: a Dictionary or a path; by default the copy of the column dictionary beside the
    cohort run record (the folder above), else the module's own. The run record's version of it
    must equal the dictionary's.

    The siblings are the dictionary's tables of the droplet unit (droplets.preprocessing.<topic>)
    on the key (capture_id, barcode). What each means for an absent row, and the capture's status
    for each, come from the capture's run record (else from QC_TABLES; table_registry()):
      - Every value column of a sibling is a column of the frame; a long sibling (a third key
        column) is pivoted to <value>__<level>: the sex markers by gene name, the run split by flow
        cell. A column with one value per barcode (unit droplet) is taken once.
      - A droplet candidate with no row in a sibling is filled while the capture's status for the
        sibling is assessed: zero gives 0 in each count; see_columns fills each column as
        SEE_COLUMNS_FILLS says; outside_domain and not_applicable leave it missing. The sex markers
        get a column for every marker of the run record; a marker the reference lacks (known from
        the ambient gene table when that is assessed) is missing, not 0.
      - has_row__<topic> is true where the sibling has the barcode's row, false where it lacks it,
        and missing where the run built no such table; capture_status__<topic> is the capture's
        status word for the sibling, missing where the run built none. A sibling the run did not
        build has all its columns, missing, so frames of several captures or runs stack.
    keep_outside_rows: also keep the rows of each sibling's own domain whose barcode is not a
    droplet candidate (most rows of the BAM pass's tables are barcodes with enough reads and fewer
    UMIs than the floor), after the droplet candidates, in barcode order, with has_row__droplets
    false and the droplet table's columns missing; no absent row of theirs is filled.
    """
    record = _read_record(capture_dir)
    if dictionary is None:
        copy = os.path.join(os.path.dirname(os.path.abspath(capture_dir)), DICTIONARY_FILE)
        dictionary = copy if os.path.exists(copy) else None
    dictionary = _dictionary(dictionary)
    if record is not None and dictionary.version is not None:
        written = record.get("dictionaries", {}).get(DICTIONARY_FILE, {}).get("version")
        if written is not None and str(written) != str(dictionary.version):
            raise TableReadError(
                f"{capture_dir}: tables written under {DICTIONARY_FILE} version {written}, "
                f"read with version {dictionary.version} ({dictionary.path})"
            )
    specs = table_registry(capture_dir, record=record)
    core_path = _table_path(capture_dir, CORE_TABLE)
    if core_path is None:
        raise TableReadError(f"{capture_dir}: no {CORE_TABLE} table")
    core = read_table(core_path, dictionary)
    capture_ids = set(core["capture_id"].dropna())
    if record is not None and record.get("capture_id"):
        capture_ids.add(record["capture_id"])
    if not capture_ids:  # a droplet table with no row and no run record: the folder's name
        capture_ids.add(os.path.basename(os.path.abspath(capture_dir)))
    if len(capture_ids) != 1:
        raise TableReadError(f"{capture_dir}: capture ids {sorted(map(str, capture_ids))}")
    capture_id = capture_ids.pop()

    siblings = []
    for name, columns, pivot in _siblings(dictionary):
        spec = specs.get(name)
        path = _table_path(capture_dir, name)
        if spec is not None and path is None:
            raise TableReadError(f"{capture_dir}: the run record lists {name} and the folder lacks it")
        if spec is None and path is not None:
            warnings.warn(f"{capture_dir}: {name} is not listed by the run record and is left out")
        frame = read_table(path, dictionary) if spec is not None else None
        if frame is not None:
            _check_capture(frame, capture_id, name)
        siblings.append((name, columns, pivot, spec, frame))

    barcodes = pd.Index(core["barcode"].to_numpy(dtype=object), name="barcode")
    is_candidate = np.ones(len(barcodes), dtype=bool)
    if keep_outside_rows:
        outside = set()
        for _, _, _, _, frame in siblings:
            if frame is not None:
                outside.update(frame["barcode"].dropna())
        outside = sorted(outside.difference(barcodes))
        barcodes = barcodes.append(pd.Index(outside, dtype=object, name="barcode"))
        is_candidate = np.concatenate([is_candidate, np.zeros(len(outside), dtype=bool)])
    core = core.set_index(core["barcode"].to_numpy(dtype=object)).reindex(barcodes)
    core["capture_id"] = pd.Series(capture_id, index=barcodes, dtype=TEXT_DTYPE)
    core["barcode"] = pd.Series(barcodes, index=barcodes, dtype=TEXT_DTYPE)
    core.index = barcodes
    parts = [core]
    if keep_outside_rows:
        parts.append(pd.DataFrame({HAS_ROW_DROPLETS: pd.array(is_candidate, dtype="boolean")}, index=barcodes))

    reference_names = None
    for name, columns, pivot, spec, frame in siblings:
        topic = name[len(CORE_TABLE) + 1:]
        assessed = spec is not None and spec.capture_status == ASSESSED
        if frame is None:
            has_row = _missing("boolean", barcodes)
        else:
            has_row = pd.Series(barcodes.isin(frame["barcode"]), index=barcodes, dtype="boolean")
        absent = is_candidate & ~has_row.fillna(True).to_numpy(dtype=bool) & assessed
        if pivot is None:
            values = [c for c in columns if c.key_position is None]
            if frame is None:
                joined = pd.DataFrame({c.column: _missing(DTYPES[c.type], barcodes) for c in values}, index=barcodes)
            else:
                joined = frame.set_index(frame["barcode"].to_numpy(dtype=object))[[c.column for c in values]].reindex(barcodes)
                _fill(joined, absent, values, spec.absent_row_means, name, core)
        else:
            once, labels, values = _long_layout(columns, pivot)
            joined = pd.DataFrame(index=barcodes)
            indexed = None if frame is None else frame.set_index(frame["barcode"].to_numpy(dtype=object))
            for c in once:
                if indexed is None:
                    joined[c.column] = _missing(DTYPES[c.type], barcodes)
                else:
                    joined[c.column] = indexed[~indexed.index.duplicated()][c.column].reindex(barcodes)
            label = labels[0].column if labels and labels[0].type == "id" else pivot
            levels = {}
            if frame is not None:
                pairs = pd.DataFrame({"level": frame[pivot].to_numpy(), "text": frame[label].to_numpy()})
                for level, text in pairs.drop_duplicates().itertuples(index=False):
                    levels.setdefault(text, level)
            configured = _zero_pivot_levels(name, record)
            if configured and reference_names is None:
                reference_names = _reference_gene_names(capture_dir, specs, dictionary)
            for text in configured:
                levels.setdefault(text, None)
            for text in sorted(levels, key=lambda t: (t not in configured, configured.index(t) if t in configured else 0, t)):
                level = levels[text]
                part = None if indexed is None or level is None else indexed[indexed[pivot] == level]
                in_reference = reference_names is None or text in reference_names or level is not None
                for c in values:
                    label_name = f"{c.column}{SEPARATOR}{text}"
                    if part is None:
                        joined[label_name] = _missing(DTYPES[c.type], barcodes)
                    else:
                        joined[label_name] = part[c.column].reindex(barcodes)
                    if spec is not None and spec.absent_row_means == "zero" and c.type == "int" and in_reference:
                        rows = is_candidate & joined[label_name].isna().to_numpy(dtype=bool) & assessed
                        joined.loc[rows, label_name] = 0
            if spec is not None and spec.absent_row_means == "zero":
                _fill(joined, absent, once, "zero", name, core)
        joined[HAS_ROW + topic] = has_row
        word = spec.capture_status if spec is not None else None
        joined[CAPTURE_STATUS + topic] = pd.Series(pd.NA if word is None else word, index=barcodes, dtype=TEXT_DTYPE)
        parts.append(joined)
    frame = pd.concat(parts, axis=1).reset_index(drop=True)
    frame.attrs = {
        "capture_id": capture_id,
        "dictionary_version": dictionary.version,
        "run_id": None if record is None else record.get("run_id"),
    }
    return frame


def value_status(frame, column, dictionary=None):
    """Why each row's value of a column of a load_droplets() frame is what it is, as text:

      not_built         the run built no table of this column (capture_status__<topic> missing)
      <word>            the capture's status for the table, when it is not assessed
      <word>            the row's status column, where the dictionary names one (status_column)
                        and its word is not assessed
      assessed          the value is present
      no_row            the table has no row for the barcode and the loader filled none
      empty             the row leaves the value empty: the column's definition says when
    The first that applies, in this order, gives the word. A pivoted column (<value>__<level>) takes
    its value column's status. Raises ValueError for a column that is not a value column of the
    dictionary."""
    dictionary = _dictionary(dictionary)
    owners = _owners(dictionary)
    base = column.split(SEPARATOR)[0]
    if base not in owners:
        raise ValueError(f"{column} is not a value column of the dictionary")
    table, entry = owners[base]
    status = pd.Series("empty", index=frame.index, dtype=object)
    status[frame[column].notna().to_numpy(dtype=bool)] = ASSESSED
    if table == CORE_TABLE:
        has_row = frame[HAS_ROW_DROPLETS] if HAS_ROW_DROPLETS in frame else None
    else:
        topic = table[len(CORE_TABLE) + 1:]
        has_row = frame[HAS_ROW + topic]
    if has_row is not None:
        status[(has_row == False).fillna(False).to_numpy(dtype=bool) & frame[column].isna().to_numpy(dtype=bool)] = "no_row"  # noqa: E712
    if entry.status_column and entry.status_column in frame:
        # A word other than assessed says why the value is empty; assessed allows a value without
        # promising one, so an empty value under it stays empty.
        words = frame[entry.status_column]
        given = (words.notna() & (words != ASSESSED)).fillna(False).to_numpy(dtype=bool)
        status[given] = words[given].astype(object)
    if table != CORE_TABLE:
        capture = frame[CAPTURE_STATUS + topic]
        other = (capture.notna() & (capture != ASSESSED)).fillna(False).to_numpy(dtype=bool)
        status[other] = capture[other].astype(object)
        status[capture.isna().to_numpy(dtype=bool)] = "not_built"
    return status.astype(TEXT_DTYPE)


# --- an object's cells ------------------------------------------------------------------------

# Columns for an object's cell table, from the droplet table and its siblings: why each.
DEFAULT_CELL_COLUMNS = {
    "n_umi": "Gene Expression UMIs from the molecule file, equal to the raw matrix's (Seurat's nCount_RNA)",
    "n_genes": "Gene Expression genes with a UMI (Seurat's nFeature_RNA)",
    "n_reads": "reads counted to the cell's molecules: its sequencing depth",
    "reads_per_umi": "reads per molecule: how saturated the cell is",
    "share_molecules_one_read": "molecules seen in one read: a shallow cell, or a cell of degraded or copied RNA",
    "share_molecules_non_transcriptomic": "molecules with no read on an annotated transcript (with introns counted)",
    "umi_rank": "where the barcode sits on the capture's rank curve",
    "is_cellranger_cell": "Cell Ranger's call",
    "is_predemux_kept": "the predemux filter's call (empty with predemux off)",
    "share_umi_mitochondrial": "mitochondrial share, 0 to 1 (Seurat's percent.mt is 100 times it)",
    "share_umi_ribosomal_protein": "ribosomal-protein mRNA share",
    "share_umi_haemoglobin": "haemoglobin share: red cells, or their RNA in the ambient pool",
    "share_umi_malat1": "MALAT1 share, a transcript kept in the nucleus",
    "share_umi_top_genes": "share in the cell's 50 most abundant genes: low complexity",
    "n_umi_x_marker": "UMIs on the X-inactivation marker (XIST by default), to check sex against the donor",
    "n_umi_chry_markers": "UMIs on the chrY markers, for the same check",
    "n_chry_markers_detected": "chrY markers with a UMI, steadier than their sum",
    "share_umi_ambient_commonest_genes": "share on the ambient profile's 20 commonest genes, to set beside the profile's own share",
    "first_failed_step": "the predemux test that removed a Cell Ranger cell, or none",
    "cell_calling_step": "the step of Cell Ranger's cell calling that called the cell (with cell-calling on)",
    "second_step_pvalue_adj": "how close a second-step call was to the FDR cut",
    "share_molecules_mate_more_reads": "share of molecules a lane mate holds with more reads: a phantom cell made by index hopping",
    "leading_candidate_capture_id": "the lane mate a phantom cell's molecules most likely came from",
    "share_bam_reads_unmapped": "unmapped reads: another species, adapter or low quality",
    "mismatches_per_100_bases_screen": "mismatch rate on the screen contig (chr19 by default): a species screen",
    "share_bam_reads_on_gene_tso": "reads that start with the template-switch oligo: short cDNA",
    "share_bam_reads_on_long_gene_tso": "the same on long genes, which the cell's gene mix does not drive",
    "share_bam_reads_intronic": "intronic over intronic plus exonic reads (DropletQC's nuclear fraction)",
    "share_bam_reads_dropped_as_base_edited": "the cell's reads lost to bead oligos with a base deleted or inserted",
    "n_edit_satellite_barcodes": "uncalled barcodes made from this cell's edited bead oligos",
}


def join_counts(barcodes, droplets, columns=None, capture_id=None):
    """Attach per-barcode columns of a load_droplets() frame to a list of barcodes.

    barcodes: barcode strings (an object's cell names), or a DataFrame with capture_id and barcode
    columns when the object holds several captures. capture_id: the capture of plain barcodes;
    needed only when the frame holds several. columns: default the keys of DEFAULT_CELL_COLUMNS
    that the frame has. Returns (table, missing): table is indexed as the barcodes were given, with
    one row per barcode (missing values where the droplet frame has no row); missing lists the
    barcodes with no row. Raises ValueError when the frame has a key twice.
    """
    if isinstance(barcodes, pd.DataFrame):
        wanted = barcodes[list(DROPLET_KEY)].astype(str).reset_index(drop=True)
        given_index = barcodes.index
    else:
        values = [str(b) for b in barcodes]
        if capture_id is None:
            ids = droplets["capture_id"].dropna().unique()
            if len(ids) != 1:
                raise ValueError("the droplet frame holds several captures: give capture_id")
            capture_id = ids[0]
        wanted = pd.DataFrame({"capture_id": str(capture_id), "barcode": values})
        given_index = pd.Index(values, name="barcode")
    if columns is None:
        columns = [c for c in DEFAULT_CELL_COLUMNS if c in droplets.columns]
    keyed = droplets.set_index(list(DROPLET_KEY))
    if not keyed.index.is_unique:
        raise ValueError("the droplet frame has a key written twice")
    key = pd.MultiIndex.from_frame(wanted)
    table = keyed[list(columns)].reindex(key)
    found = key.isin(keyed.index)
    table.index = given_index
    missing = wanted[~found].reset_index(drop=True)
    return table, missing


# --- command line -----------------------------------------------------------------------------


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("tables", nargs="*", help="table files (.tsv or .tsv.gz)")
    parser.add_argument("--droplets", help="a capture's folder of tables")
    parser.add_argument("--dictionary", default=None, help="the column dictionary (default: the module's)")
    args = parser.parse_args(argv)
    dictionary = read_dictionary(args.dictionary)
    failed = 0
    for path in args.tables:
        try:
            frame = read_table(path, dictionary)
        except TableReadError as err:
            failed += 1
            print(f"FAIL {err}")
            continue
        print(f"ok   {path}: {len(frame)} rows, {frame.shape[1]} columns")
    if args.droplets:
        frame = load_droplets(args.droplets, None if args.dictionary is None else dictionary)
        print(f"ok   {args.droplets}: {len(frame)} droplets, {frame.shape[1]} columns")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
