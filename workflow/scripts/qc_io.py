"""Shared helpers for the diagnostics (qc) tables: the one table writer and the 10x readers.

Every diagnostics table is written by write_table(), which checks it against the column dictionary
(workflow/schemas/qc_columns.tsv) with the same row checks as check_qc_tables.py, then writes it so
that two runs on the same inputs give the same bytes.

API
---
Status words, for the one status column of a group of columns that share a source:
    STATUS_ASSESSED (the values are present), and why they are empty: STATUS_UNAVAILABLE_IN_SOURCE_RUN,
    STATUS_NOT_ASSESSED, STATUS_NO_COVERAGE, STATUS_MASKED, STATUS_PREDEMUX_NOT_RUN,
    STATUS_BAM_NOT_PRODUCED, STATUS_PRECONDITION_NOT_MET, STATUS_NO_ELIGIBLE_MATE,
    STATUS_UNSUPPORTED_MODE. STATUS_WORDS lists them in that order.
GENE_EXPRESSION
    The 10x feature type of genes ("Gene Expression").
FLOAT_FORMAT
    The one format of a float value (".6g").
read_dictionary(path=DICTIONARY) -> {table: [Column, ...]}
    The column dictionary, checked.
write_table(df, path, table, dictionary=None) -> int
    Sort a pandas DataFrame by the table's key, check it, write it as .tsv or deterministic .tsv.gz
    through a temporary file, and return the number of rows written. Raises TableError, and writes
    nothing, when the table breaks a rule.
read_barcode_list(path) -> numpy str array
    A barcodes.tsv list, gzipped or not (Cell Ranger's cells, the predemux list), in file order.
read_gex_matrix(path) -> GexMatrix(counts, barcodes, features)
    The Gene Expression rows of a 10x feature-barcode matrix (.h5): counts as a scipy CSC matrix
    (features by barcodes), barcodes as in the file, features as a DataFrame with gene_id,
    gene_name and feature_type.
read_molecule_barcodes(path) -> MoleculeBarcodes(barcodes, molecule_barcode, is_gex)
    The barcode of every molecule of a molecule_info.h5 with its actual GEM group appended
    ("AAACCCAAGAAACACT-1"), as an array of distinct barcodes, the index of each molecule's barcode
    in it, and whether each molecule's feature is Gene Expression.
gex_umis_per_barcode(source) -> numpy int64 array
    UMIs per barcode over Gene Expression features, aligned to source.barcodes, for a GexMatrix or
    a MoleculeBarcodes.

Format of a table: tab-separated UTF-8 with `\\n` line ends; key columns first and rows in key order
(an int key part as a number, any other in C locale order); the empty string for a missing value,
never NA, nan or None; `true`/`false`; integers without a decimal point; floats in FLOAT_FORMAT.
A column named `n_*` is a non-negative int, `share_*` a float from 0 to 1 and `is_*` a bool.
A `.gz` table has gzip mtime 0 and no file name in its header.
"""

import collections
import gzip
import math
import os

import numpy as np
import pandas as pd

from check_qc_tables import DICTIONARY, check_rows, key_columns, read_dictionary

STATUS_ASSESSED = "assessed"
STATUS_UNAVAILABLE_IN_SOURCE_RUN = "unavailable_in_source_run"
STATUS_NOT_ASSESSED = "not_assessed"
STATUS_NO_COVERAGE = "no_coverage"
STATUS_MASKED = "masked"
STATUS_PREDEMUX_NOT_RUN = "predemux_not_run"
STATUS_BAM_NOT_PRODUCED = "bam_not_produced"
STATUS_PRECONDITION_NOT_MET = "precondition_not_met"
STATUS_NO_ELIGIBLE_MATE = "no_eligible_mate"
STATUS_UNSUPPORTED_MODE = "unsupported_mode"
STATUS_WORDS = (
    STATUS_ASSESSED,
    STATUS_UNAVAILABLE_IN_SOURCE_RUN,
    STATUS_NOT_ASSESSED,
    STATUS_NO_COVERAGE,
    STATUS_MASKED,
    STATUS_PREDEMUX_NOT_RUN,
    STATUS_BAM_NOT_PRODUCED,
    STATUS_PRECONDITION_NOT_MET,
    STATUS_NO_ELIGIBLE_MATE,
    STATUS_UNSUPPORTED_MODE,
)

GENE_EXPRESSION = "Gene Expression"
FLOAT_FORMAT = ".6g"
GZIP_LEVEL = 6

GexMatrix = collections.namedtuple("GexMatrix", "counts barcodes features")
MoleculeBarcodes = collections.namedtuple("MoleculeBarcodes", "barcodes molecule_barcode is_gex")

__all__ = [name for name in dir() if name.startswith("STATUS_")] + [
    "GENE_EXPRESSION",
    "FLOAT_FORMAT",
    "DICTIONARY",
    "TableError",
    "GexMatrix",
    "MoleculeBarcodes",
    "read_dictionary",
    "write_table",
    "read_barcode_list",
    "read_gex_matrix",
    "read_molecule_barcodes",
    "gex_umis_per_barcode",
]


class TableError(ValueError):
    """A table does not meet the column dictionary."""


# --- writer ----------------------------------------------------------------------------------


def _is_missing(value):
    if value is None or value is pd.NA:
        return True
    try:
        return bool(isinstance(value, float) and math.isnan(value)) or bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def _format_text(value, column):
    if _is_missing(value):
        return ""
    if isinstance(value, (bool, np.bool_)) or isinstance(value, (float, np.floating)):
        raise TableError(f"column {column.column} ({column.type}) holds {value!r}; ids are text")
    text = str(value)
    if any(ch in text for ch in "\t\n\r"):
        raise TableError(f"column {column.column} holds a tab or a line break: {text!r}")
    return text


def _format_int(value, column):
    if _is_missing(value):
        return ""
    if isinstance(value, (bool, np.bool_)):
        raise TableError(f"column {column.column} (int) holds the boolean {value!r}")
    if isinstance(value, (float, np.floating)):
        if not float(value).is_integer():
            raise TableError(f"column {column.column} (int) holds {value!r}")
    return str(int(value))


def _format_float(value, column):
    if _is_missing(value):
        return ""
    number = float(value)
    if not math.isfinite(number):
        raise TableError(f"column {column.column} (float) holds {value!r}; write a missing value as empty")
    text = format(number, FLOAT_FORMAT)
    return "0" if text == "-0" else text


def _format_bool(value, column):
    if _is_missing(value):
        return ""
    if isinstance(value, (bool, np.bool_)):
        return "true" if value else "false"
    raise TableError(f"column {column.column} (bool) holds {value!r}; use True or False")


_FORMATTERS = {
    "id": _format_text,
    "category": _format_text,
    "int": _format_int,
    "float": _format_float,
    "bool": _format_bool,
}


def _format_column(series, column):
    formatter = _FORMATTERS[column.type]
    if column.type == "int" and pd.api.types.is_integer_dtype(series.dtype) and not series.hasnans:
        return series.astype("int64").astype(str).tolist()
    return [formatter(value, column) for value in series.tolist()]


def _sorted_by_key(df, keys):
    """Rows in key order: an int key part as a number, any other as text in code point order,
    which equals C locale byte order for UTF-8."""
    order = pd.DataFrame(index=df.index)
    for column in keys:
        values = df[column.column]
        if column.type == "int":
            if values.isna().any():
                raise TableError(f"key column {column.column} has an empty value")
            order[column.column] = values.astype("int64")
        else:
            order[column.column] = values.map(lambda v: "" if _is_missing(v) else str(v))
    order = order.sort_values([c.column for c in keys], kind="mergesort")
    return df.iloc[order.index.to_numpy()]


def _encode(header, rows):
    return ("\t".join(header) + "\n" + "".join("\t".join(row) + "\n" for row in rows)).encode(
        "utf-8"
    )


def _write_atomic(path, data):
    """Write bytes to a temporary file beside path, then rename it over path."""
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    tmp = os.path.join(directory, f".{os.path.basename(path)}.tmp.{os.getpid()}")
    try:
        with open(tmp, "xb") as raw:
            if path.endswith(".gz"):
                with gzip.GzipFile(
                    filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=GZIP_LEVEL
                ) as handle:
                    handle.write(data)
            else:
                raw.write(data)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def write_table(df, path, table, dictionary=None):
    """Sort df by the key of `table`, check it against the column dictionary and write it to path.

    df must hold exactly the dictionary's columns of the table, in the dictionary's order. Missing
    values (None, NaN, pd.NA) are written as the empty string. path ends in .tsv or .tsv.gz, and its
    base name names the table. Returns the number of rows written. Raises TableError, and writes
    nothing, when the table breaks a rule.
    """
    dictionary = read_dictionary() if dictionary is None else dictionary
    if table not in dictionary:
        raise TableError(f"table {table} is not in the column dictionary")
    base = os.path.basename(path)
    if base not in (f"{table}.tsv", f"{table}.tsv.gz"):
        raise TableError(f"{path}: the file of table {table} is named {table}.tsv or {table}.tsv.gz")
    columns = dictionary[table]
    names = [c.column for c in columns]
    if list(df.columns) != names:
        raise TableError(
            f"table {table}: columns are {list(df.columns)}; the dictionary has {names}"
        )
    df = _sorted_by_key(df.reset_index(drop=True), key_columns(columns))
    formatted = [_format_column(df[c.column], c) for c in columns]
    rows = [list(row) for row in zip(*formatted)] if len(df) else []
    problems = check_rows(table, names, rows, dictionary)
    if problems:
        raise TableError(f"table {table} not written:\n  " + "\n  ".join(problems))
    _write_atomic(path, _encode(names, rows))
    return len(rows)


# --- readers ---------------------------------------------------------------------------------


def _decode(values):
    return np.char.decode(np.asarray(values), "utf-8")


def read_barcode_list(path):
    """Barcodes of a barcodes.tsv list, gzipped or not (told by its first bytes, not its name),
    one per line, in file order."""
    with open(path, "rb") as raw:
        gzipped = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    with opener(path, "rt", encoding="utf-8") as handle:
        barcodes = [line.rstrip("\n").split("\t")[0] for line in handle if line.strip()]
    return np.array(barcodes, dtype=str)


def read_gex_matrix(path):
    """The Gene Expression rows of a 10x feature-barcode matrix in HDF5 format.

    Returns GexMatrix(counts, barcodes, features). counts is a scipy CSC matrix of UMIs, Gene
    Expression features by barcodes; barcodes lists every barcode of the file in file order, including
    any with no Gene Expression UMI (in a multi capture, a barcode seen only by the antibody library);
    features has columns gene_id, gene_name and feature_type, in file order.
    """
    import h5py
    import scipy.sparse

    with h5py.File(path, "r") as handle:
        group = handle["matrix"]
        n_features, n_barcodes = (int(x) for x in group["shape"][:])
        feature_type = _decode(group["features/feature_type"][:])
        gene_id = _decode(group["features/id"][:])
        gene_name = _decode(group["features/name"][:])
        barcodes = _decode(group["barcodes"][:])
        data = group["data"][:]
        indices = group["indices"][:]
        indptr = group["indptr"][:]
    keep = feature_type == GENE_EXPRESSION
    if not keep.any():
        raise ValueError(f"{path}: no {GENE_EXPRESSION} feature")
    if not keep.all():
        new_row = np.cumsum(keep) - 1
        kept_entry = keep[indices]
        kept_before = np.concatenate(([0], np.cumsum(kept_entry, dtype=np.int64)))
        indptr = kept_before[indptr]
        indices = new_row[indices[kept_entry]]
        data = data[kept_entry]
    counts = scipy.sparse.csc_matrix(
        (data, indices, indptr), shape=(int(keep.sum()), n_barcodes)
    )
    features = pd.DataFrame(
        {"gene_id": gene_id[keep], "gene_name": gene_name[keep], "feature_type": feature_type[keep]}
    )
    if len(barcodes) != n_barcodes or len(feature_type) != n_features:
        raise ValueError(f"{path}: shape {n_features} by {n_barcodes} does not match the lists")
    return GexMatrix(counts, barcodes, features)


def read_molecule_barcodes(path):
    """The barcode of every molecule in a 10x molecule_info.h5, with its actual GEM group appended.

    Returns MoleculeBarcodes(barcodes, molecule_barcode, is_gex): the distinct barcodes that hold a
    molecule, as "<sequence>-<GEM group>" strings matching the matrix barcodes and the BAM CB tag;
    for each molecule, the index of its barcode in that array; and for each molecule, whether its
    feature is Gene Expression.
    """
    import h5py

    # Memory: the per-molecule arrays are as long as the file has molecules (hundreds of millions
    # in a deep capture), so each is read only when it is needed and no full-length copy is made
    # where one can be avoided. With one GEM group, the usual case, the stored barcode index is the
    # key as it is.
    with h5py.File(path, "r") as handle:
        gem_group = handle["gem_group"][:]
        if gem_group.size and gem_group.min() == gem_group.max():
            groups = gem_group[:1].copy()
            del gem_group
            key = handle["barcode_idx"][:]
        else:
            groups = np.unique(gem_group)
            key = handle["barcode_idx"][:].astype(np.int64)
            key *= len(groups)
            key += np.searchsorted(groups, gem_group)
            del gem_group
        sequences = handle["barcodes"][:]
        feature_type = _decode(handle["features/feature_type"][:])
        if key.size and np.all(key[1:] >= key[:-1]):
            first = np.empty(key.size, dtype=bool)
            first[:1] = True
            np.not_equal(key[1:], key[:-1], out=first[1:])
            distinct = key[first]
            molecule_barcode = np.cumsum(first, dtype=np.int64)
            del first
            molecule_barcode -= 1
        else:
            distinct, molecule_barcode = np.unique(key, return_inverse=True)
        del key
        is_gex = (feature_type == GENE_EXPRESSION)[handle["feature_idx"][:]]
    if len(groups) == 1:
        sequence = _decode(sequences[distinct])
        group = np.full(len(distinct), str(int(groups[0])))
    else:
        sequence = _decode(sequences[distinct // len(groups)])
        group = groups[distinct % len(groups)].astype(str)
    barcodes = np.char.add(np.char.add(sequence, "-"), group)
    return MoleculeBarcodes(barcodes, molecule_barcode, is_gex)


def gex_umis_per_barcode(source):
    """UMIs per barcode over Gene Expression features, aligned to source.barcodes.

    source is a GexMatrix (UMIs summed over its Gene Expression rows) or a MoleculeBarcodes (Gene
    Expression molecules counted per barcode; each molecule is one UMI of one feature).
    """
    if isinstance(source, GexMatrix):
        if not (source.features["feature_type"] == GENE_EXPRESSION).all():
            raise ValueError("the matrix holds features other than Gene Expression")
        return np.asarray(source.counts.sum(axis=0), dtype=np.int64).ravel()
    if isinstance(source, MoleculeBarcodes):
        return np.bincount(
            source.molecule_barcode[source.is_gex], minlength=len(source.barcodes)
        ).astype(np.int64)
    raise TypeError(f"expected a GexMatrix or a MoleculeBarcodes, got {type(source).__name__}")
