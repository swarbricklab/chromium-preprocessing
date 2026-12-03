"""Write the cohort copy of a small per-capture table: every capture's rows in one file.

The copy has the file name and the columns of its parts (<results>/summary/qc/<capture>/<file>) and
is written to <results>/summary/<file> (with outs.qc set, <root>/<capture>/<file> and <root>/<file>),
so the column dictionary has one entry for both and the table check reads both the same way. Each part is read as text, its header checked against the
dictionary, and its values turned back into their types; write_table() then sorts every row by the
table's key (capture_id first) and writes the copy. A value is written in the format it was read in,
so a copy's line equals the part's line it came from.

A part with a header and no row (a capture where the run's settings left the table empty, such as
the read groups with no BAM kept) adds no row. A capture with no part adds no row either.
"""

import gzip
import logging
import os

import pandas as pd

from check_qc_tables import table_name
from qc_io import TableError, read_dictionary, write_table

BOOLEANS = {"true": True, "false": False}


def _typed(value, column):
    """A value read as text, as the writer takes it: None for the empty string, else int, float,
    bool or text by the column's type."""
    if value == "":
        return None
    if column.type == "int":
        return int(value)
    if column.type == "float":
        return float(value)
    if column.type == "bool":
        if value not in BOOLEANS:
            raise TableError(f"column {column.column} holds {value!r}, not true or false")
        return BOOLEANS[value]
    return value


def read_part(path, columns):
    """The rows of one part as lists of typed values, after checking its header."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        lines = handle.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if not lines:
        raise TableError(f"{path}: no header")
    names = [c.column for c in columns]
    header = lines[0].split("\t")
    if header != names:
        raise TableError(f"{path}: header {header} is not the dictionary's {names}")
    rows = []
    for number, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != len(columns):
            raise TableError(f"{path}:{number}: {len(fields)} fields, header has {len(columns)}")
        rows.append([_typed(v, c) for v, c in zip(fields, columns)])
    return rows


def stack(parts, output, dictionary=None):
    """Write the cohort copy of the parts' table to output and return its number of rows.

    parts: the per-capture files of one table (the same file name in each capture's folder);
    output: the copy, with the same file name. Raises TableError, and writes nothing, when a part's
    header differs from the dictionary or the rows break a rule (a key written twice among them).
    """
    table = table_name(output)
    names = {os.path.basename(str(p)) for p in parts}
    if names - {os.path.basename(output)}:
        raise TableError(f"parts {sorted(names)} are not files of table {table}")
    dictionary = read_dictionary() if dictionary is None else dictionary
    if table not in dictionary:
        raise TableError(f"table {table} is not in the column dictionary")
    columns = dictionary[table]
    rows = []
    for path in parts:
        rows.extend(read_part(str(path), columns))
    frame = pd.DataFrame(rows, columns=[c.column for c in columns], dtype=object)
    return write_table(frame, output, table, dictionary=dictionary)


def main(parts, output):
    n_rows = stack(parts, output)
    logging.info("%d parts, %d rows written to %s", len(parts), n_rows, output)
    return n_rows


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(parts=[str(p) for p in snakemake.input.parts], output=snakemake.output.table)
