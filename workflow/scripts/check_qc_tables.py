"""Check diagnostics tables against the column dictionary. Standard library only.

A table is named by its file: `umi_bins.preprocessing.tsv` is the table `umi_bins.preprocessing`
of `workflow/schemas/qc_columns.tsv`. For every table given, the check asserts:

  - the header holds the dictionary's columns, in the dictionary's order, key columns first;
  - no key is written twice and no key part is empty;
  - no value is a missing-value word (`NA`, `nan`, `None` and the like), outside a column that keeps a
    tool's own word (its name ends in `_raw`);
  - every value parses as its column's type, and a category value is one of the listed values;
  - an `n_` count is not negative and a `share_` proportion lies from 0 to 1;
  - the rows are in key order: an `int` key part sorts as a number, any other as text in C locale
    (byte) order;
  - lines end in `\\n`, and a `.gz` file has a gzip header with mtime 0 and no file name.

The dictionary itself is checked when it is read: known types, unique columns, key positions 1 to k on
the first k columns of each table, `capture_id` as the first key column, and the type a name's prefix
requires (`n_` int, `share_` float, `is_` bool). A name has one meaning across tables, so two tables
can be joined on their keys without a clash: a column that is not a key column belongs to one table
only, while a key column's name (`capture_id`, `barcode`) may recur as a key of any table, and a plain
column may take a name that is a key elsewhere, since it then identifies that unit.

The dictionary's first line names its version, `# qc_columns version <v>` (read_dictionary_version);
lines starting with `#` before the header are not rows. A column's `same_as` names a column that holds
the same quantity by definition or construction: `<table>.<column>`, or a column of the same table. It
has the same type, and the other table has the same key columns. When tables are checked, every marked
pair whose two tables are among them, in one folder, is compared on the rows of a key that both hold,
wherever both values are filled: they must be equal as written. A column's `status_column` names the
status column of the same table that says why the value is empty (a category with the word
`assessed`): on every row where that status is not `assessed`, the value must be empty.

Usage:
  python check_qc_tables.py [--dictionary qc_columns.tsv] [--no-same-as] TABLE [TABLE ...]
  python check_qc_tables.py --self-test     # negative controls; needs no data

The writer in qc_io.py runs the same row checks before it writes a table.
"""

import argparse
import collections
import csv
import gzip
import math
import os
import re
import sys
import tempfile

DICTIONARY = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "schemas", "qc_columns.tsv"
)

DICTIONARY_COLUMNS = (
    "table",
    "column",
    "key_position",
    "type",
    "unit",
    "numerator",
    "denominator",
    "blind_to",
    "written_by",
)
# A repository may add these after the nine above: one sentence of free text, the allowed words of a
# category separated by `|`, the column that holds the same quantity, and the status column that says
# why a value is empty (see the module docstring).
OPTIONAL_DICTIONARY_COLUMNS = ("definition", "values", "same_as", "status_column")
# The status word under which a value column with a status_column may be filled.
STATUS_ASSESSED = "assessed"
# The version line of a dictionary: `# <name> version <version>`, before its header.
VERSION_LINE = re.compile(r"^#\s*(\S+) version (\S+)\s*$")
TYPES = ("id", "int", "float", "bool", "category")
KEY_TYPES = ("id", "int", "category")
# Strings a writer must never use for a missing value. A missing value is the empty string.
MISSING_WORDS = frozenset(("NA", "NaN", "nan", "None", "<NA>", "NULL", "null"))
TABLE_SUFFIXES = (".tsv.gz", ".tsv")
# A column whose name starts with one of these prefixes has this type.
PREFIX_TYPES = (("n_", "int"), ("share_", "float"), ("is_", "bool"))

Column = collections.namedtuple(
    "Column", DICTIONARY_COLUMNS + OPTIONAL_DICTIONARY_COLUMNS
)


class DictionaryError(ValueError):
    """The column dictionary breaks one of its own rules."""


def table_name(path):
    """The dictionary name of a table file: its base name without .tsv or .tsv.gz."""
    base = os.path.basename(path)
    for suffix in TABLE_SUFFIXES:
        if base.endswith(suffix):
            return base[: -len(suffix)]
    raise ValueError(f"{path}: a table file name ends in .tsv or .tsv.gz")


def _leading_comments(handle):
    """Read the lines that start with `#` at the top of an open text file. Returns (those lines,
    the first other line or "")."""
    comments = []
    for line in handle:
        if not line.startswith("#"):
            return comments, line
        comments.append(line)
    return comments, ""


def read_dictionary_version(path=DICTIONARY):
    """(name, version) of a dictionary's version line, `# <name> version <version>`, the first line
    of its leading `#` lines that has that form. Raises DictionaryError when there is none."""
    with open(path, encoding="utf-8", newline="") as handle:
        comments, _ = _leading_comments(handle)
    for line in comments:
        match = VERSION_LINE.match(line.rstrip("\r\n"))
        if match:
            return match.group(1), match.group(2)
    raise DictionaryError(f"{path}: no '# <name> version <version>' line before the header")


def _same_as_target(table, value):
    """(table, column) a same_as value names: `<table>.<column>`, or a column of `table`."""
    if "." in value:
        return tuple(value.rsplit(".", 1))
    return table, value


def read_dictionary(path=DICTIONARY):
    """Read and check the column dictionary. Returns {table: [Column, ...]} in file order. Lines that
    start with `#` before the header (the version line) are not rows."""
    with open(path, encoding="utf-8", newline="") as handle:
        comments, first = _leading_comments(handle)
        lines = [first] if first else []
        lines.extend(handle)
    reader = csv.reader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader, [])
    expected = list(DICTIONARY_COLUMNS)
    extra = header[len(expected):]
    if header[: len(expected)] != expected or any(
        c not in OPTIONAL_DICTIONARY_COLUMNS for c in extra
    ):
        raise DictionaryError(
            f"{path}: header is {header}; expected {expected} then any of "
            f"{list(OPTIONAL_DICTIONARY_COLUMNS)}"
        )
    tables = collections.OrderedDict()
    seen = set()
    for line_no, fields in enumerate(reader, start=2 + len(comments)):
        if len(fields) != len(header):
            raise DictionaryError(
                f"{path}:{line_no}: {len(fields)} fields, header has {len(header)}"
            )
        row = dict(zip(header, fields))
        for name in OPTIONAL_DICTIONARY_COLUMNS:
            row.setdefault(name, "")
        where = f"{path}:{line_no} ({row['table']}.{row['column']})"
        if not row["table"] or not row["column"]:
            raise DictionaryError(f"{where}: table and column are required")
        if (row["table"], row["column"]) in seen:
            raise DictionaryError(f"{where}: column listed twice")
        seen.add((row["table"], row["column"]))
        if row["type"] not in TYPES:
            raise DictionaryError(f"{where}: type {row['type']!r} is not one of {TYPES}")
        for prefix, required in PREFIX_TYPES:
            if row["column"].startswith(prefix) and row["type"] != required:
                raise DictionaryError(f"{where}: a column named {prefix}* has type {required}")
        key_position = row["key_position"]
        if key_position:
            if not key_position.isdigit() or int(key_position) < 1:
                raise DictionaryError(f"{where}: key_position must be empty or 1, 2, ...")
            if row["type"] not in KEY_TYPES:
                raise DictionaryError(f"{where}: a key column has type id, int or category")
            key_position = int(key_position)
        else:
            key_position = None
        values = tuple(v for v in row["values"].split("|") if v) if row["values"] else ()
        if values and row["type"] != "category":
            raise DictionaryError(f"{where}: values are listed for a category column only")
        row["key_position"] = key_position
        row["values"] = values
        tables.setdefault(row["table"], []).append(Column(**row))
    for name, columns in tables.items():
        positions = [c.key_position for c in columns if c.key_position is not None]
        n_key = len(positions)
        if n_key == 0:
            raise DictionaryError(f"{path}: table {name} declares no key column")
        if positions != list(range(1, n_key + 1)) or any(
            c.key_position is None for c in columns[:n_key]
        ):
            raise DictionaryError(
                f"{path}: table {name}: the key columns must be the first {n_key} columns, "
                f"with key positions 1 to {n_key} in order"
            )
        if columns[0].column != "capture_id":
            raise DictionaryError(f"{path}: table {name}: column 1 must be capture_id")
    owners = collections.defaultdict(list)
    for name, columns in tables.items():
        for column in columns:
            if column.key_position is None:
                owners[column.column].append(name)
    shared = {column: names for column, names in owners.items() if len(names) > 1}
    if shared:
        detail = "; ".join(f"{c} in {', '.join(n)}" for c, n in sorted(shared.items()))
        raise DictionaryError(
            f"{path}: a column that is not a key column belongs to one table only; "
            f"found in several: {detail}"
        )
    _check_same_as_marks(path, tables)
    return tables


def _check_same_as_marks(path, tables):
    """Each same_as names another column of the dictionary, of the same type, in a table with the
    same key columns. Each status_column names another column of the same table, a category with the
    word assessed."""
    by_name = {(t, c.column): c for t, columns in tables.items() for c in columns}
    for name, columns in tables.items():
        for column in columns:
            if column.status_column:
                where = f"{path} ({name}.{column.column}): status_column {column.status_column!r}"
                status = by_name.get((name, column.status_column))
                if status is None or status.column == column.column:
                    raise DictionaryError(f"{where} names no other column of the table")
                if status.type != "category" or STATUS_ASSESSED not in status.values:
                    raise DictionaryError(f"{where} is not a category with the word {STATUS_ASSESSED}")
            if not column.same_as:
                continue
            where = f"{path} ({name}.{column.column}): same_as {column.same_as!r}"
            target_table, target_column = _same_as_target(name, column.same_as)
            target = by_name.get((target_table, target_column))
            if target is None:
                raise DictionaryError(f"{where} names no column of the dictionary")
            if (target_table, target_column) == (name, column.column):
                raise DictionaryError(f"{where} names the column itself")
            if target.type != column.type:
                raise DictionaryError(f"{where} has type {target.type}, this column {column.type}")
            keys = [c.column for c in key_columns(columns)]
            if [c.column for c in key_columns(tables[target_table])] != keys:
                raise DictionaryError(f"{where} is in a table keyed otherwise than by {keys}")


def same_as_pairs(dictionary):
    """[(table, column, other table, other column)] of every same_as mark, in dictionary order."""
    pairs = []
    for name, columns in dictionary.items():
        for column in columns:
            if column.same_as:
                pairs.append((name, column.column) + _same_as_target(name, column.same_as))
    return pairs


def key_columns(columns):
    """The key columns of a table, in key order."""
    return [c for c in columns if c.key_position is not None]


def _value_problem(value, column):
    """A description of what is wrong with one value, or None."""
    if value == "":
        return "empty key part" if column.key_position is not None else None
    if value in MISSING_WORDS and not column.column.endswith("_raw"):
        return f"missing-value word {value!r} (write the empty string)"
    if column.type == "int":
        digits = value[1:] if value.startswith("-") else value
        if not digits.isdigit() or (len(digits) > 1 and digits.startswith("0")):
            return f"{value!r} is not an integer"
        if column.column.startswith("n_") and value.startswith("-"):
            return f"{value!r} is a negative count"
    elif column.type == "float":
        try:
            number = float(value)
        except ValueError:
            return f"{value!r} is not a number"
        if not math.isfinite(number):
            return f"{value!r} is not finite"
        if column.column.startswith("share_") and not 0 <= number <= 1:
            return f"{value!r} is a share outside 0 to 1"
    elif column.type == "bool":
        if value not in ("true", "false"):
            return f"{value!r} is not true or false"
    elif column.type == "category":
        if column.values and value not in column.values:
            return f"{value!r} is not one of {'|'.join(column.values)}"
    return None


def _sort_key(fields, key_index, key_types):
    return tuple(
        (int(fields[i]) if t == "int" else fields[i].encode("utf-8"))
        for i, t in zip(key_index, key_types)
    )


def check_rows(table, header, rows, dictionary, max_problems=20):
    """Check one table's header and rows (lists of strings). Returns a list of problems."""
    if table not in dictionary:
        return [f"table {table} is not in the column dictionary"]
    columns = dictionary[table]
    expected = [c.column for c in columns]
    if list(header) != expected:
        missing = [c for c in expected if c not in header]
        extra = [c for c in header if c not in expected]
        detail = []
        if missing:
            detail.append(f"missing {missing}")
        if extra:
            detail.append(f"not in the dictionary {extra}")
        if not missing and not extra:
            detail.append("columns out of order")
        return [f"header {list(header)} does not match the dictionary {expected}: " + "; ".join(detail)]
    keys = key_columns(columns)
    key_index = [expected.index(c.column) for c in keys]
    key_types = [c.type for c in keys]
    # (value index, status index) of each column with a status_column.
    governed = [
        (i, expected.index(c.status_column)) for i, c in enumerate(columns) if c.status_column
    ]
    problems = []
    seen = set()
    previous = None
    for row_no, fields in enumerate(rows, start=2):
        if len(problems) >= max_problems:
            problems.append("further problems not listed")
            break
        if len(fields) != len(columns):
            problems.append(f"line {row_no}: {len(fields)} fields, header has {len(columns)}")
            continue
        bad = False
        for value, column in zip(fields, columns):
            problem = _value_problem(value, column)
            if problem:
                problems.append(f"line {row_no}, column {column.column}: {problem}")
                bad = True
        for i, j in governed:
            if fields[j] != STATUS_ASSESSED and fields[i] != "":
                problems.append(
                    f"line {row_no}, column {expected[i]}: filled while {expected[j]} is {fields[j]!r}"
                )
                bad = True
        if bad:
            continue
        key = tuple(fields[i] for i in key_index)
        if key in seen:
            problems.append(f"line {row_no}: key {key} is written twice")
            continue
        seen.add(key)
        order = _sort_key(fields, key_index, key_types)
        if previous is not None and order < previous:
            problems.append(
                f"line {row_no}: key {key} is out of order (int key parts sort as numbers, "
                "others in C locale order)"
            )
        previous = order
    return problems


def _gzip_header_problems(path):
    with open(path, "rb") as handle:
        head = handle.read(10)
    if len(head) < 10 or head[:2] != b"\x1f\x8b":
        return ["not a gzip file"]
    problems = []
    if head[3] & 0x08:
        problems.append("gzip header holds a file name (write with filename='')")
    if head[4:8] != b"\x00\x00\x00\x00":
        problems.append("gzip header mtime is not 0")
    return problems


def check_file(path, dictionary):
    """Check one table file. Returns a list of problems."""
    try:
        table = table_name(path)
    except ValueError as err:
        return [str(err)]
    problems = []
    if path.endswith(".gz"):
        problems.extend(_gzip_header_problems(path))
        if problems:
            return problems
        opener = gzip.open
    else:
        opener = open
    with opener(path, "rb") as handle:
        data = handle.read()
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as err:
        return [f"not UTF-8: {err}"]
    if "\r" in text:
        problems.append("carriage return found (lines end in \\n only)")
    if not text.endswith("\n"):
        return problems + ["the file does not end with a newline"]
    lines = text[:-1].split("\n")
    rows = [line.split("\t") for line in lines]
    return problems + check_rows(table, rows[0], rows[1:], dictionary)


def _read_key_values(path, table, column, dictionary):
    """{key tuple: value} of one column of a table file, for the same_as comparison."""
    columns = dictionary[table]
    names = [c.column for c in columns]
    key_index = [names.index(c.column) for c in key_columns(columns)]
    index = names.index(column)
    opener = gzip.open if path.endswith(".gz") else open
    values = {}
    with opener(path, "rt", encoding="utf-8", newline="\n") as handle:
        if next(handle, "").rstrip("\n").split("\t") != names:
            raise ValueError(f"{path}: the header is not the dictionary's")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            values[tuple(fields[i] for i in key_index)] = fields[index]
    return values


def check_same_as(paths, dictionary, max_listed=5):
    """Compare every same_as pair whose two tables are among paths, in one folder, on the keys both
    hold, wherever both values are filled. Returns [(label, n_compared, problems)]."""
    by_folder = collections.defaultdict(dict)
    for path in paths:
        try:
            by_folder[os.path.dirname(os.path.abspath(path))][table_name(path)] = path
        except ValueError:
            continue
    results = []
    for folder in sorted(by_folder):
        files = by_folder[folder]
        for table, column, other_table, other_column in same_as_pairs(dictionary):
            if table not in files or other_table not in files:
                continue
            label = f"{folder}: {table}.{column} = {other_table}.{other_column}"
            try:
                mine = _read_key_values(files[table], table, column, dictionary)
                other = _read_key_values(files[other_table], other_table, other_column, dictionary)
            except (OSError, ValueError, IndexError) as err:
                results.append((label, 0, [f"not read: {err}"]))
                continue
            compared, problems = 0, []
            for key, value in mine.items():
                theirs = other.get(key, "")
                if value == "" or theirs == "":
                    continue
                compared += 1
                if value != theirs:
                    if len(problems) < max_listed:
                        problems.append(f"key {key}: {value!r} against {theirs!r}")
                    elif len(problems) == max_listed:
                        problems.append("further differences not listed")
            results.append((label, compared, problems))
    return results


def check_files(paths, dictionary_path=DICTIONARY, same_as=True):
    """Check every table, and every same_as pair among them (check_same_as); print problems. Returns
    the number of tables and same_as pairs that fail."""
    dictionary = read_dictionary(dictionary_path)
    failed = 0
    for path in paths:
        problems = check_file(path, dictionary)
        if problems:
            failed += 1
            print(f"FAIL {path}")
            for problem in problems:
                print(f"  {problem}")
        else:
            print(f"ok   {path}")
    if same_as:
        for label, compared, problems in check_same_as(paths, dictionary):
            if problems:
                failed += 1
                print(f"FAIL same_as {label}")
                for problem in problems:
                    print(f"  {problem}")
            else:
                print(f"ok   same_as {label}: {compared} rows compared")
    return failed


# --- self-test -------------------------------------------------------------------------------

_SELF_TEST_DICTIONARY = (
    "table\tcolumn\tkey_position\ttype\tunit\tnumerator\tdenominator\tblind_to\twritten_by\tdefinition\tvalues\n"
    "demo.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\tdemo\tThe capture.\t\n"
    "demo.preprocessing\tbin_lower\t2\tint\tbin\t\t\t\tdemo\tLower edge.\t\n"
    "demo.preprocessing\tn_barcodes\t\tint\tbin\t\t\t\tdemo\tBarcodes.\t\n"
    "demo.preprocessing\tshare_cells\t\tfloat\tbin\tcells\tbarcodes\t\tdemo\tShare.\t\n"
    "demo.preprocessing\tis_cell\t\tbool\tbin\t\t\t\tdemo\tFlag.\t\n"
    "demo.preprocessing\tstatus\t\tcategory\tbin\t\t\t\tdemo\tWhy a value is missing.\tassessed|not_assessed\n"
)

# A second table for the dictionary controls: keyed by capture_id alone.
_SECOND_TABLE = "demo2.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\tdemo2\t\t\n"

_GOOD = [
    ["capture_id", "bin_lower", "n_barcodes", "share_cells", "is_cell", "status"],
    ["cap_a", "2", "5", "0.5", "true", "assessed"],
    ["cap_a", "10", "3", "", "false", "not_assessed"],
    ["cap_b", "2", "0", "0", "false", "assessed"],
]

# Each negative control is (name, rows or header change, the words its failure must contain).
_NEGATIVE_CONTROLS = (
    ("repeated key", lambda r: r[:3] + [list(r[2])], "written twice"),
    ("empty key part", lambda r: r[:1] + [["", "2", "5", "0.5", "true", "assessed"]], "empty key part"),
    ("NA string", lambda r: r[:1] + [["cap_a", "2", "NA", "0.5", "true", "assessed"]], "missing-value word"),
    ("nan string", lambda r: r[:1] + [["cap_a", "2", "5", "nan", "true", "assessed"]], "missing-value word"),
    ("None string", lambda r: r[:1] + [["cap_a", "2", "5", "0.5", "true", "None"]], "missing-value word"),
    ("rows out of order", lambda r: [r[0], r[3], r[1], r[2]], "out of order"),
    ("integer key sorted as text", lambda r: [r[0], r[2], r[1], r[3]], "out of order"),
    (
        "key column not first",
        lambda r: [[row[1], row[0]] + row[2:] for row in r],
        "does not match the dictionary",
    ),
    ("column missing", lambda r: [row[:-1] for row in r], "missing ['status']"),
    ("not an integer", lambda r: r[:1] + [["cap_a", "2", "5.0", "0.5", "true", "assessed"]], "not an integer"),
    ("bool as 1", lambda r: r[:1] + [["cap_a", "2", "5", "0.5", "1", "assessed"]], "not true or false"),
    ("unknown status word", lambda r: r[:1] + [["cap_a", "2", "5", "0.5", "true", "skipped"]], "is not one of"),
    ("negative count (n_)", lambda r: r[:1] + [["cap_a", "2", "-1", "0.5", "true", "assessed"]], "negative count"),
    ("share above 1 (share_)", lambda r: r[:1] + [["cap_a", "2", "5", "1.5", "true", "assessed"]], "outside 0 to 1"),
)


def _with_same_as(target):
    """The self-test dictionary with a same_as column, and a column n_other marked same_as target."""
    lines = _SELF_TEST_DICTIONARY.splitlines(keepends=True)
    lines = [line.replace("\n", "\t\n") for line in lines]
    lines[0] = lines[0].replace("\t\n", "\tsame_as\n")
    lines.append(f"demo.preprocessing\tn_other\t\tint\tbin\t\t\t\tdemo\t\t\t{target}\n")
    return "".join(lines)


def _with_status_column(status):
    """The self-test dictionary with a status_column column, n_barcodes governed by status."""
    lines = [line.replace("\n", "\t\n") for line in _SELF_TEST_DICTIONARY.splitlines(keepends=True)]
    lines[0] = lines[0].replace("\t\n", "\tstatus_column\n")
    lines = [
        line.replace("\t\n", f"\t{status}\n") if line.startswith("demo.preprocessing\tn_barcodes\t") else line
        for line in lines
    ]
    return "".join(lines)


# same_as controls: (name, the rows of n_other after the good table's, the words of a failure).
_SAME_AS_CASES = (
    ("same_as: equal where both are filled", ["5", "", "0"], None),
    ("same_as: one row differs", ["5", "", "1"], "'1' against '0'"),
)


def _same_as_self_test():
    """Write the good table with a column n_other marked same_as n_barcodes, and compare."""
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        dictionary_path = os.path.join(tmp, "qc_columns.tsv")
        with open(dictionary_path, "w", encoding="utf-8") as handle:
            handle.write(_with_same_as("n_barcodes"))
        dictionary = read_dictionary(dictionary_path)
        for name, other, words in _SAME_AS_CASES:
            rows = [_GOOD[0] + ["n_other"]] + [row + [value] for row, value in zip(_GOOD[1:], other)]
            path = os.path.join(tmp, "demo.preprocessing.tsv")
            _write(path, rows)
            problems = check_file(path, dictionary)
            results = check_same_as([path], dictionary)
            compared = results[0][1] if results else 0
            problems += [p for _, _, found in results for p in found]
            if words is None:
                ok = not problems and compared == 2
                outcome = "passes" if ok else f"fails: {problems}, {compared} rows compared"
            else:
                ok = any(words in p for p in problems)
                outcome = f"fails as expected: {problems[0]}" if ok else f"did not fail as expected: {problems}"
            print(f"{'ok  ' if ok else 'FAIL'} {name}: {outcome}")
            if not ok:
                failures.append(name)
    return failures


# status_column controls: n_barcodes governed by status. (name, n_barcodes of the not_assessed row,
# the words of a failure).
_STATUS_COLUMN_CASES = (
    ("status_column: empty where the status is not assessed", "", None),
    ("status_column: filled where the status is not assessed", "3", "filled while status is 'not_assessed'"),
)


def _status_column_self_test():
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        dictionary_path = os.path.join(tmp, "qc_columns.tsv")
        with open(dictionary_path, "w", encoding="utf-8") as handle:
            handle.write(_with_status_column("status"))
        dictionary = read_dictionary(dictionary_path)
        for name, value, words in _STATUS_COLUMN_CASES:
            rows = [list(row) for row in _GOOD]
            rows[2][2] = value  # the not_assessed row
            path = os.path.join(tmp, "demo.preprocessing.tsv")
            _write(path, rows)
            problems = check_file(path, dictionary)
            ok = not problems if words is None else any(words in p for p in problems)
            print(f"{'ok  ' if ok else 'FAIL'} {name}: {problems[0] if problems else 'passes'}")
            if not ok:
                failures.append(name)
    return failures


def _write(path, rows, gz=False, mtime=0, filename=""):
    data = "".join("\t".join(row) + "\n" for row in rows).encode("utf-8")
    if gz:
        with open(path, "wb") as raw:
            with gzip.GzipFile(filename=filename, mode="wb", fileobj=raw, mtime=mtime) as handle:
                handle.write(data)
    else:
        with open(path, "wb") as handle:
            handle.write(data)


def self_test(repository_dictionary=DICTIONARY):
    """Run the negative controls. Returns 0 when every control behaves, 1 otherwise."""
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        dictionary_path = os.path.join(tmp, "qc_columns.tsv")
        with open(dictionary_path, "w", encoding="utf-8") as handle:
            handle.write(_SELF_TEST_DICTIONARY)
        dictionary = read_dictionary(dictionary_path)

        cases = [("good table, .tsv", _GOOD, False, 0, "", None)]
        cases.append(("good table, .tsv.gz", _GOOD, True, 0, "", None))
        for name, change, words in _NEGATIVE_CONTROLS:
            cases.append((name, change([list(row) for row in _GOOD]), False, 0, "", words))
        cases.append(("gzip with an mtime", _GOOD, True, 1700000000, "", "mtime is not 0"))
        cases.append(("gzip with a file name", _GOOD, True, 0, "demo.preprocessing.tsv", "file name"))

        for name, rows, gz, mtime, filename, words in cases:
            path = os.path.join(tmp, "demo.preprocessing.tsv" + (".gz" if gz else ""))
            _write(path, rows, gz=gz, mtime=mtime, filename=filename)
            problems = check_file(path, dictionary)
            if words is None:
                ok = not problems
                outcome = "passes" if ok else f"fails: {problems}"
            else:
                ok = any(words in p for p in problems)
                outcome = f"fails as expected: {problems[0]}" if ok else f"did not fail as expected: {problems}"
            print(f"{'ok  ' if ok else 'FAIL'} {name}: {outcome}")
            if not ok:
                failures.append(name)

        # Dictionary controls: a key column that is not first, and a table without capture_id.
        bad_dictionaries = (
            (
                "dictionary: key column not first",
                _SELF_TEST_DICTIONARY.replace(
                    "demo.preprocessing\tbin_lower\t2\tint", "demo.preprocessing\tbin_lower\t\tint"
                ).replace("demo.preprocessing\tn_barcodes\t\tint", "demo.preprocessing\tn_barcodes\t2\tint"),
                "must be the first",
            ),
            (
                "dictionary: unknown type",
                _SELF_TEST_DICTIONARY.replace("\tbool\t", "\tboolean\t"),
                "is not one of",
            ),
            (
                "dictionary: n_ column not int",
                _SELF_TEST_DICTIONARY.replace("n_barcodes\t\tint", "n_barcodes\t\tfloat"),
                "named n_* has type int",
            ),
            (
                "dictionary: share_ column not float",
                _SELF_TEST_DICTIONARY.replace("share_cells\t\tfloat", "share_cells\t\tint"),
                "named share_* has type float",
            ),
            (
                "dictionary: is_ column not bool",
                _SELF_TEST_DICTIONARY.replace("is_cell\t\tbool", "is_cell\t\tcategory"),
                "named is_* has type bool",
            ),
            (
                "dictionary: two tables share a plain column (n_barcodes)",
                _SELF_TEST_DICTIONARY + _SECOND_TABLE + "demo2.preprocessing\tn_barcodes\t\tint\tbin\t\t\t\tdemo2\t\t\n",
                "belongs to one table only",
            ),
            (
                "dictionary: two tables share key names, and a key name is a plain column elsewhere",
                _SELF_TEST_DICTIONARY + _SECOND_TABLE + "demo2.preprocessing\tbin_lower\t\tint\tcapture\t\t\t\tdemo2\t\t\n",
                None,
            ),
            (
                "dictionary: a version line and a same_as mark in the same table",
                "# qc_columns version 1\n" + _with_same_as("n_barcodes"),
                None,
            ),
            ("dictionary: same_as names no column", _with_same_as("n_cells"), "names no column"),
            ("dictionary: a status_column that is not a status", _with_status_column("is_cell"), "not a category"),
            ("dictionary: same_as names the column itself", _with_same_as("demo.preprocessing.n_other"), "the column itself"),
            ("dictionary: same_as of another type", _with_same_as("share_cells"), "has type float"),
            (
                "dictionary: same_as in a table keyed otherwise",
                _with_same_as("demo2.preprocessing.n_other2") + _SECOND_TABLE.replace("\t\t\n", "\t\t\t\n")
                + "demo2.preprocessing\tn_other2\t\tint\tcapture\t\t\t\tdemo2\t\t\t\n",
                "keyed otherwise",
            ),
        )
        for name, text, words in bad_dictionaries:
            with open(dictionary_path, "w", encoding="utf-8") as handle:
                handle.write(text)
            try:
                read_dictionary(dictionary_path)
            except DictionaryError as err:
                ok = words is not None and words in str(err)
                outcome = "fails as expected" if ok else "fails"
                print(f"{'ok  ' if ok else 'FAIL'} {name}: {outcome}: {err}")
            else:
                ok = words is None
                print(f"{'ok  ' if ok else 'FAIL'} {name}: {'passes' if ok else 'did not fail'}")
            if not ok:
                failures.append(name)

    failures.extend(_same_as_self_test())
    failures.extend(_status_column_self_test())

    if repository_dictionary and os.path.exists(repository_dictionary):
        try:
            tables = read_dictionary(repository_dictionary)
            name, version = read_dictionary_version(repository_dictionary)
            stem = os.path.basename(repository_dictionary).split(".")[0]
            if name != stem:
                raise DictionaryError(f"the version line names {name!r}, the file is {stem!r}")
            print(f"ok   repository dictionary: version {version}, {len(tables)} tables")
        except DictionaryError as err:
            print(f"FAIL repository dictionary: {err}")
            failures.append("repository dictionary")

    n_checks = len(cases) + len(bad_dictionaries) + len(_SAME_AS_CASES) + len(_STATUS_COLUMN_CASES) + 1
    print(f"self-test: {len(failures)} of {n_checks} checks failed")
    return 1 if failures else 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("tables", nargs="*", help="table files (.tsv or .tsv.gz)")
    parser.add_argument("--dictionary", default=DICTIONARY, help="the column dictionary")
    parser.add_argument("--self-test", action="store_true", help="run the negative controls")
    parser.add_argument(
        "--no-same-as", action="store_true", help="do not compare the same_as pairs among the tables"
    )
    args = parser.parse_args(argv)
    if args.self_test:
        return self_test(args.dictionary)
    if not args.tables:
        read_dictionary(args.dictionary)
        print(f"ok   {args.dictionary}")
        return 0
    return 1 if check_files(args.tables, args.dictionary, same_as=not args.no_same_as) else 0


if __name__ == "__main__":
    sys.exit(main())
