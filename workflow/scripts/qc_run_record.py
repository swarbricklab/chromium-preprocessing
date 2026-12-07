"""Write the run record (run.json) of one capture, or of the cohort, for the diagnostics tables.

A capture's record says what its tables were built from: the module and its commit, the Cell Ranger
version, chemistry and reference the kept files record, the parameters, an identity for every kept
input, and the row count, domain and content digest of every table. The cohort record lists each
capture's record and the cohort tables, so a partial re-run shows. No record holds a time stamp, so a
rerun on the same inputs writes the same bytes. Records are JSON with sorted keys, an indent of two
spaces and a final newline.

What the record says about the code that wrote it (the values of `UNITS.md`, "Run record"):
  git_commit         the commit at HEAD of the module's checkout, or "" when it was not read
  git_commit_status  read, or why git_commit is empty: not_a_git_checkout (the module folder is not
                     the top of a git checkout: a release archive, files copied elsewhere) or
                     git_unavailable (git is missing, or failed on a checkout)
  git_dirty          true when a tracked file of the checkout differs from HEAD, false when none
                     does, null when the commit was not read. git runs with GIT_OPTIONAL_LOCKS=0
                     and read-only commands, so it never writes the checkout's index.
  code_sha256        sha256 of the lines "<path><TAB><sha256 of the file>", in C order, over the
                     files that make the tables (CODE_FILES, paths relative to the module): equal
                     for two checkouts that would write the same tables, whatever their commits
  dictionaries       for each dictionary the tables are checked against, by file name: its
                     version line's version and its content_sha256. The cohort's record also names
                     the copy of the column dictionary written beside it (copy).
All five, with consumer_commit, are keys the golden comparison skips.
They describe the checkout when the record is written, as `parameters` describes the configuration
then, not when each table was written: a record written again after the code or a setting changed
names the new code and settings for tables that the earlier ones wrote. Only a table whose columns
are no longer the dictionary's stops the record.

Each table's entry gives its rows, domain and content digest, what a key of its domain with no row
means (absent_row_means, from QC_TABLES), and in a capture's record the capture's status for the
table (capture_status): the one value of the status column the table names in QC_TABLES, read from
that capture-grain table, or assessed when it names none. Before an entry is written, the table's
header is checked against the column dictionary; a table whose columns are not the dictionary's
stops the record.

Two kinds of identity are kept apart. Values derived from content (row counts, the digest of a
barcode list in file order, the number of molecules and a digest of the molecule arrays, a BAM's
read-group ids) are stable between two Cell Ranger runs of the same data. File-level values (sizes,
whole-file and BAM-header digests, an object digest the consumer supplies) are not: a multi molecule
file stores a hash of a config that holds absolute paths, and a BAM header can store samtools'
command line with absolute temporary paths. File-level values sit under the key `file_identity`,
which the golden comparison skips by name, with `git_commit` and `consumer_commit`
(compare_to_golden.RUN_RECORD_SKIPPED_KEYS).

Where each Cell Ranger value comes from:
  tools.cellranger.version                 molecule file metrics_json["cellranger_version"], which
                                           must equal the raw matrix's root attribute software_version
  tools.cellranger.chemistry_name          metrics_json["chemistry_name"]
  tools.cellranger.chemistry_description   metrics_json["chemistry_description"], which must equal the
                                           raw matrix's root attribute chemistry_description
  tools.cellranger.chemistry_by_library_type   metrics_json["chemistry_defs"][<library type>]["name"]
  tools.cellranger.include_introns         metrics_json["analysis_parameters"]["include_introns"]
  tools.cellranger.reference.genomes       distinct values of the raw matrix's matrix/features/genome
                                           over Gene Expression features
  tools.cellranger.reference.fasta_hash, gtf_hash, mkref_version
                                           metrics_json["reference_fasta_hash"],
                                           ["reference_gtf_hash"], ["reference_mkref_version"]

The identity of an input depends on what the file is:
  barcode list (barcodes.tsv.gz)  n_rows; barcode_axis_sha256, the sha256 of its decompressed bytes
                                  (zcat barcodes.tsv.gz | sha256sum), so order and suffix count
  raw matrix (.h5, filetype matrix)   n_features, n_barcodes, n_entries; barcode_axis_sha256 and
                                  feature_axis_sha256 (id, name and type), each built as the
                                  matching barcodes.tsv.gz or features.tsv.gz lists them;
                                  matrix_sha256 over the stored bytes of data, indices and indptr
  molecule file (.h5, filetype molecule)   n_molecules, n_barcodes, n_features, n_libraries;
                                  molecules_sha256 over the stored bytes of MOLECULE_ARRAYS
  BAM                             read_group_ids and library_types in header order, n_references,
                                  references_sha256 over "name<TAB>length" lines; the alignments are
                                  never read
  other table (.csv, .tsv)        n_rows (lines after the header), content_sha256 (decompressed)
  any other file                  file_identity only

Usage outside Snakemake: capture_record() and cohort_record() build the dicts; write_record()
writes one. The rules qc_run_record and qc_cohort_run_record in workflow/rules/qc.smk call main().
"""

import csv
import glob
import gzip
import hashlib
import json
import logging
import os
import shutil
import struct
import subprocess

from check_qc_tables import read_dictionary, read_dictionary_version, table_name
from compare_to_golden import RUN_RECORD_SKIPPED_KEYS, drop_skipped_keys

MODULE = "chromium-preprocessing"
UNITS_VERSION = 1
FILE_IDENTITY = "file_identity"
GENE_EXPRESSION = "Gene Expression"
RUN_ID_LENGTH = 16
# Molecule arrays covered by molecules_sha256, in hashing order.
MOLECULE_ARRAYS = (
    "barcodes",
    "barcode_idx",
    "gem_group",
    "library_idx",
    "feature_idx",
    "umi",
    "umi_type",
    "count",
)
MATRIX_ARRAYS = ("data", "indices", "indptr")
SLICE = 1 << 24  # elements read at a time from an h5 array
READ_BYTES = 1 << 22

# The files that make the tables, as glob patterns relative to the module's folder: code_sha256
# covers them.
CODE_FILES = (
    "workflow/rules/qc.smk",
    "workflow/scripts/qc_*.py",
    "workflow/scripts/check_qc_tables.py",
    "workflow/schemas/qc*",
    "workflow/envs/qc*.yaml",
)
# Values about the code, each a function of the checkout's files: the golden comparison skips them.
CODE_KEYS = ("git_commit", "git_commit_status", "git_dirty", "code_sha256", "dictionaries")
STATUS_ASSESSED = "assessed"

for _key in (FILE_IDENTITY,) + CODE_KEYS:
    if _key not in RUN_RECORD_SKIPPED_KEYS:
        raise ImportError(f"{_key} must be a key the golden comparison skips")


class RecordError(ValueError):
    """The kept files disagree, or an input cannot be identified."""


# --- digests ---------------------------------------------------------------------------------


def _is_gzip(path):
    with open(path, "rb") as raw:
        return raw.read(2) == b"\x1f\x8b"


def _open_content(path):
    """The decompressed bytes of a file, gzipped or not (told by its first bytes)."""
    return gzip.open(path, "rb") if _is_gzip(path) else open(path, "rb")


def content_digest(path):
    """(sha256 of the decompressed content, number of lines) of a text file."""
    digest = hashlib.sha256()
    lines = 0
    last = b"\n"
    with _open_content(path) as handle:
        for chunk in iter(lambda: handle.read(READ_BYTES), b""):
            digest.update(chunk)
            lines += chunk.count(b"\n")
            last = chunk[-1:]
    if last != b"\n":
        lines += 1
    return digest.hexdigest(), lines


def whole_file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(READ_BYTES), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _hash_dataset(digest, dataset):
    """Feed a one-dimensional h5 dataset's values, as stored and little-endian, to a hashlib
    digest, a slice at a time."""
    import numpy as np

    dtype = dataset.dtype if dataset.dtype.byteorder == "|" else dataset.dtype.newbyteorder("<")
    for start in range(0, dataset.shape[0], SLICE):
        digest.update(np.ascontiguousarray(dataset[start : start + SLICE], dtype=dtype))


def _text_axis_sha256(rows):
    """sha256 of rows joined as lines, each ending in a newline, as a .tsv list holds them."""
    digest = hashlib.sha256()
    for row in rows:
        digest.update(row.encode("utf-8") + b"\n")
    return digest.hexdigest()


def _decode(values):
    return [v.decode("utf-8") if isinstance(v, bytes) else str(v) for v in values]


# --- identities of the kept inputs -----------------------------------------------------------


def _file_identity(path, whole_file=True):
    identity = {"size_bytes": os.stat(path).st_size}
    if whole_file:
        identity["sha256"] = whole_file_sha256(path)
    return identity


def barcode_list_identity(path):
    """Row count and barcode_axis_sha256 (zcat barcodes.tsv.gz | sha256sum) of a barcode list."""
    sha256, lines = content_digest(path)
    return {"n_rows": lines, "barcode_axis_sha256": sha256, FILE_IDENTITY: _file_identity(path)}


def text_table_identity(path):
    """Data rows (lines after the header) and the digest of the decompressed content."""
    sha256, lines = content_digest(path)
    return {"n_rows": max(lines - 1, 0), "content_sha256": sha256, FILE_IDENTITY: _file_identity(path)}


def matrix_identity(path):
    """Dimensions, axis digests and a digest of the stored entries of a 10x matrix .h5."""
    import h5py

    with h5py.File(path, "r") as handle:
        group = handle["matrix"]
        n_features, n_barcodes = (int(x) for x in group["shape"][:])
        barcodes = _decode(group["barcodes"][:])
        features = zip(
            _decode(group["features/id"][:]),
            _decode(group["features/name"][:]),
            _decode(group["features/feature_type"][:]),
        )
        matrix = hashlib.sha256()
        for name in MATRIX_ARRAYS:
            _hash_dataset(matrix, group[name])
        identity = {
            "n_features": n_features,
            "n_barcodes": n_barcodes,
            "n_entries": int(group["data"].shape[0]),
            "barcode_axis_sha256": _text_axis_sha256(barcodes),
            "feature_axis_sha256": _text_axis_sha256("\t".join(f) for f in features),
            "matrix_sha256": matrix.hexdigest(),
        }
    identity[FILE_IDENTITY] = _file_identity(path, whole_file=False)
    return identity


def molecule_identity(path):
    """Counts and molecules_sha256 of a molecule_info.h5 (the arrays of MOLECULE_ARRAYS)."""
    import h5py

    with h5py.File(path, "r") as handle:
        molecules = hashlib.sha256()
        for name in MOLECULE_ARRAYS:
            _hash_dataset(molecules, handle[name])
        library_info = json.loads(handle["library_info"][0]) if "library_info" in handle else []
        identity = {
            "n_molecules": int(handle["count"].shape[0]),
            "n_barcodes": int(handle["barcodes"].shape[0]),
            "n_features": int(handle["features/id"].shape[0]),
            "n_libraries": len(library_info),
            "molecules_sha256": molecules.hexdigest(),
        }
    identity[FILE_IDENTITY] = _file_identity(path, whole_file=False)
    return identity


def read_bam_header(path):
    """(header text, [(reference name, length), ...]) of a BAM, read with the standard library.

    A BAM is a series of gzip members (BGZF). It starts with the magic BAM\\1, the length of the
    header text, the text, the number of references and each reference's name and length. Nothing
    after that, and so no alignment, is read.
    """
    with gzip.open(path, "rb") as handle:
        if handle.read(4) != b"BAM\x01":
            raise RecordError(f"{path}: not a BAM file")
        (l_text,) = struct.unpack("<i", handle.read(4))
        text = handle.read(l_text)
        (n_ref,) = struct.unpack("<i", handle.read(4))
        references = []
        for _ in range(n_ref):
            (l_name,) = struct.unpack("<i", handle.read(4))
            name = handle.read(l_name).rstrip(b"\x00").decode("utf-8")
            (l_ref,) = struct.unpack("<i", handle.read(4))
            references.append((name, l_ref))
    return text, references


def bam_identity(path):
    """Read-group ids, library types and the reference list of a BAM header."""
    text, references = read_bam_header(path)
    read_groups = []
    library_types = []
    for line in text.rstrip(b"\x00").decode("utf-8").splitlines():
        fields = line.split("\t")
        if fields[0] == "@RG":
            read_groups.extend(f[3:] for f in fields[1:] if f.startswith("ID:"))
        elif fields[0] == "@CO" and len(fields) > 1 and fields[1].startswith("library_info:"):
            library_types.append(json.loads(fields[1][len("library_info:"):]).get("library_type", ""))
    return {
        "read_group_ids": read_groups,
        "library_types": library_types,
        "n_references": len(references),
        "references_sha256": _text_axis_sha256(f"{n}\t{l}" for n, l in references),
        FILE_IDENTITY: {
            "size_bytes": os.stat(path).st_size,
            "header_sha256": hashlib.sha256(text).hexdigest(),
        },
    }


def h5_filetype(path):
    import h5py

    with h5py.File(path, "r") as handle:
        value = handle.attrs.get("filetype", "")
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def input_identity(path):
    """The identity of one kept input, chosen by what the file is (see the module docstring)."""
    base = os.path.basename(path)
    if base.endswith(".bam"):
        return bam_identity(path)
    if base.endswith(".h5"):
        filetype = h5_filetype(path)
        if filetype == "matrix":
            return matrix_identity(path)
        if filetype == "molecule":
            return molecule_identity(path)
        return {FILE_IDENTITY: _file_identity(path, whole_file=False)}
    if base.startswith("barcodes.tsv"):
        return barcode_list_identity(path)
    if base.endswith((".csv", ".tsv", ".csv.gz", ".tsv.gz")):
        return text_table_identity(path)
    return {FILE_IDENTITY: _file_identity(path)}


# --- Cell Ranger facts -----------------------------------------------------------------------


def cellranger_facts(raw_matrix, molecule_info):
    """Cell Ranger's version, chemistry and reference as the raw matrix and the molecule file
    record them. Raises RecordError when the two files disagree on version or chemistry."""
    import h5py

    with h5py.File(raw_matrix, "r") as handle:
        attrs = {
            k: _decode([v])[0]
            for k, v in handle.attrs.items()
            if k in ("software_version", "chemistry_description")
        }
        feature_type = _decode(handle["matrix/features/feature_type"][:])
        genome = _decode(handle["matrix/features/genome"][:])
    with h5py.File(molecule_info, "r") as handle:
        metrics = json.loads(handle["metrics_json"][()]) if "metrics_json" in handle else {}
    facts = {
        "version": metrics.get("cellranger_version", ""),
        "chemistry_name": metrics.get("chemistry_name", ""),
        "chemistry_description": metrics.get("chemistry_description", ""),
        "chemistry_by_library_type": {
            library_type: definition.get("name", "")
            for library_type, definition in (metrics.get("chemistry_defs") or {}).items()
        },
        "include_introns": (metrics.get("analysis_parameters") or {}).get("include_introns"),
        "reference": {
            "genomes": sorted({g for g, t in zip(genome, feature_type) if t == GENE_EXPRESSION}),
            "fasta_hash": metrics.get("reference_fasta_hash", ""),
            "gtf_hash": metrics.get("reference_gtf_hash", ""),
            "mkref_version": metrics.get("reference_mkref_version", ""),
        },
    }
    checked = (("software_version", "version"), ("chemistry_description", "chemistry_description"))
    for attr, key in checked:
        if attr in attrs and attrs[attr] != facts[key]:
            raise RecordError(
                f"the raw matrix records {attr} {attrs[attr]!r} and the molecule file "
                f"{facts[key]!r}: they come from different Cell Ranger runs"
            )
    return facts


# --- the module's commit and the consumer's object digests -----------------------------------


def module_git_state(module_root):
    """git_commit, git_commit_status and git_dirty of the checkout at module_root (see the module
    docstring). Only read-only git commands run, with GIT_OPTIONAL_LOCKS=0 so that git status does
    not refresh the index; a failure is a status word, never an error."""
    env = dict(os.environ, GIT_OPTIONAL_LOCKS="0")

    def git(*args):
        result = subprocess.run(
            ["git", "-C", module_root, *args], capture_output=True, text=True, timeout=120, env=env
        )
        return result.returncode, result.stdout.strip()

    def state(status, commit="", dirty=None):
        return {"git_commit": commit, "git_commit_status": status, "git_dirty": dirty}

    try:
        code, top = git("rev-parse", "--show-toplevel")
        if code != 0 or not top:
            # git ran but read no checkout here: a broken or unreadable one when the folder has a
            # .git entry, none otherwise.
            if os.path.exists(os.path.join(module_root, ".git")):
                return state("git_unavailable")
            return state("not_a_git_checkout")
        if os.path.realpath(top) != os.path.realpath(module_root):
            return state("not_a_git_checkout")
        code, head = git("rev-parse", "HEAD")
        if code != 0 or len(head) != 40 or any(c not in "0123456789abcdef" for c in head):
            return state("git_unavailable")
        code, changes = git("status", "--porcelain", "--untracked-files=no")
    except (OSError, subprocess.SubprocessError):
        return state("git_unavailable")
    return state("read", head, bool(changes) if code == 0 else None)


def module_git_commit(module_root):
    """The commit checked out at module_root, or "" when module_root is not the top of a git
    checkout (a release archive, files copied into another repository) or git cannot read it."""
    return module_git_state(module_root)["git_commit"]


def code_sha256(module_root, patterns=CODE_FILES):
    """sha256 of the lines "<path><TAB><sha256 of the file>\\n", in C order of the lines, over the
    files of patterns (paths relative to module_root, with /)."""
    lines = set()
    for pattern in patterns:
        for path in glob.glob(os.path.join(module_root, pattern)):
            if os.path.isfile(path):
                relative = os.path.relpath(path, module_root).replace(os.sep, "/")
                lines.add(f"{relative}\t{whole_file_sha256(path)}\n".encode("utf-8"))
    return hashlib.sha256(b"".join(sorted(lines))).hexdigest()


def dictionary_entries(paths):
    """{file name: {"version", "content_sha256"}} of each dictionary file."""
    entries = {}
    for path in paths:
        _, version = read_dictionary_version(str(path))
        entries[os.path.basename(str(path))] = {
            "version": version,
            "content_sha256": content_digest(str(path))[0],
        }
    return entries


def code_state(module_root, dictionaries):
    """The record's values about the code: CODE_KEYS."""
    state = module_git_state(module_root)
    state["code_sha256"] = code_sha256(module_root)
    state["dictionaries"] = dictionary_entries(dictionaries)
    return state


def read_input_digests(path, capture_id):
    """{path relative to the results folder: digest} for one capture, from the consumer's table
    (tab-separated, header capture_id, path, digest). Digests are kept as written."""
    if not path:
        return {}
    digests = {}
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = {"capture_id", "path", "digest"} - set(reader.fieldnames or ())
        if missing:
            raise RecordError(f"{path}: columns {sorted(missing)} are missing")
        for row in reader:
            if row["capture_id"] != capture_id:
                continue
            key = os.path.normpath(row["path"])
            if key in digests:
                raise RecordError(f"{path}: {capture_id} lists {row['path']} twice")
            digests[key] = row["digest"]
    return digests


# --- records ---------------------------------------------------------------------------------


def short_digest(value):
    """The first RUN_ID_LENGTH hex digits of the sha256 of a value's canonical JSON."""
    text = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:RUN_ID_LENGTH]


def run_id(record, sections):
    """Short digest of the named sections of a capture's record, with the skipped keys left out."""
    return short_digest(drop_skipped_keys({k: record[k] for k in sections if k in record}))


def cohort_run_id(record):
    """Short digest of the cohort's settings and each capture's run_id. Like a capture's run_id it
    leaves out the tables, so a table added to every capture changes no run_id."""
    value = {k: record[k] for k in COHORT_RUN_ID_SECTIONS}
    value["captures"] = {c: entry["run_id"] for c, entry in record["captures"].items()}
    return short_digest(value)


CAPTURE_RUN_ID_SECTIONS = (
    "module",
    "units_version",
    "capture_id",
    "mode",
    "tools",
    "parameters",
    "inputs",
)
COHORT_RUN_ID_SECTIONS = ("module", "units_version", "mode", "parameters")


def table_entry(path, spec, dictionary=None):
    """Rows, domain, content digest and absent_row_means of one table. spec: {"domain", and
    optionally "absent_row_means"}. With a dictionary, the header must be the dictionary's columns
    of the table the file name names, or RecordError."""
    digest = hashlib.sha256()
    lines = 0
    head = b""
    last = b"\n"
    with _open_content(path) as handle:
        for chunk in iter(lambda: handle.read(READ_BYTES), b""):
            if lines == 0:
                head += chunk
            digest.update(chunk)
            lines += chunk.count(b"\n")
            last = chunk[-1:]
    if last != b"\n":
        lines += 1
    if dictionary is not None:
        table = table_name(path)
        if table not in dictionary:
            raise RecordError(f"{path}: table {table} is not in the column dictionary")
        header = head.split(b"\n", 1)[0].decode("utf-8").split("\t")
        expected = [c.column for c in dictionary[table]]
        if header != expected:
            raise RecordError(f"{path}: the header {header} is not the dictionary's {expected}")
    return {
        "n_rows": max(lines - 1, 0),
        "domain": spec["domain"],
        "absent_row_means": spec.get("absent_row_means", ""),
        "sha256": digest.hexdigest(),
    }


def capture_status(reference, tables_by_name):
    """The capture's status for a table: the one value of the column `<table>.<column>` names, read
    from that table's file among tables_by_name ({table name: path}); assessed when reference is
    empty. Raises RecordError when the table is not among them or the column has not one value."""
    if not reference:
        return STATUS_ASSESSED
    table, column = reference.rsplit(".", 1)
    if table not in tables_by_name:
        raise RecordError(f"capture status {reference}: table {table} is not among the tables")
    with _open_content(tables_by_name[table]) as handle:
        rows = [line.rstrip(b"\n").decode("utf-8").split("\t") for line in handle]
    if not rows or column not in rows[0]:
        raise RecordError(f"capture status {reference}: no column {column}")
    index = rows[0].index(column)
    values = sorted({row[index] for row in rows[1:]})
    if len(values) != 1 or not values[0]:
        raise RecordError(f"capture status {reference}: the column holds {values}, not one word")
    return values[0]


def capture_record(
    capture_id,
    mode,
    inputs,
    tables,
    parameters,
    git_commit="",
    consumer_commit="",
    results_dir=".",
    object_digests=None,
    code=None,
    dictionary=None,
):
    """The run record of one capture.

    inputs: {name: path or [paths]} of the kept inputs, named as qc.smk names them; raw_matrix and
    molecule_info are required. tables: {path: {"domain", "absent_row_means", "capture_status"}}.
    object_digests: {path relative to results_dir: digest} supplied by the consumer, recorded under
    the input's file_identity. code: the values of CODE_KEYS (code_state()), which replace
    git_commit. dictionary: the column dictionary the tables' headers are checked against.
    """
    object_digests = dict(object_digests or {})
    identities = {}
    used = set()
    for name in sorted(inputs):
        paths = inputs[name]
        many = isinstance(paths, (list, tuple))
        entries = {}
        for path in paths if many else [paths]:
            path = str(path)
            entry = input_identity(path)
            relative = os.path.normpath(os.path.relpath(path, results_dir))
            if relative in object_digests:
                entry.setdefault(FILE_IDENTITY, {})["object_digest"] = object_digests[relative]
                used.add(relative)
            entries[os.path.basename(path)] = entry
        if many:
            if len(entries) != len(paths):
                raise RecordError(f"input {name}: two files share a name")
            identities[name] = entries
        else:
            identities[name] = next(iter(entries.values()))
    if object_digests:
        logging.info(
            "%s: %d of %d supplied digests name an input of this record; the others are not recorded",
            capture_id,
            len(used),
            len(object_digests),
        )

    record = {
        "module": MODULE,
        "units_version": UNITS_VERSION,
        "git_commit": git_commit,
        "consumer_commit": consumer_commit,
        "capture_id": capture_id,
        "mode": mode,
        "tools": {"cellranger": cellranger_facts(str(inputs["raw_matrix"]), str(inputs["molecule_info"]))},
        "parameters": parameters,
        "inputs": identities,
        "tables": {},
    }
    record.update(code or {})
    for path, spec in tables.items():
        record["tables"][os.path.basename(str(path))] = table_entry(str(path), spec, dictionary)
    # Every header is checked before a status column is read.
    by_name = {table_name(str(p)): str(p) for p in tables}
    for path, spec in tables.items():
        entry = record["tables"][os.path.basename(str(path))]
        entry["capture_status"] = capture_status(spec.get("capture_status"), by_name)
    if len(record["tables"]) != len(tables):
        raise RecordError("two tables share a file name")
    record["run_id"] = run_id(record, CAPTURE_RUN_ID_SECTIONS)
    return record


def cohort_record(
    mode,
    capture_records,
    tables,
    parameters,
    git_commit="",
    consumer_commit="",
    code=None,
    dictionary=None,
):
    """The run record of the cohort: each capture's record (its run_id, git_commit, a digest of
    its compared content, tables included, and its file digest) and the cohort tables
    ({path: {"domain", "absent_row_means"}}). The cohort's run_id covers each capture's run_id, not
    its content digest. code and dictionary: as for capture_record()."""
    captures = {}
    for path in capture_records:
        path = str(path)
        with open(path, encoding="utf-8") as handle:
            record = json.load(handle)
        content = json.dumps(
            drop_skipped_keys(record), sort_keys=True, separators=(",", ":"), ensure_ascii=False
        )
        capture_id = record["capture_id"]
        if capture_id in captures:
            raise RecordError(f"two records for capture {capture_id}")
        captures[capture_id] = {
            "run_id": record["run_id"],
            "git_commit": record.get("git_commit", ""),
            "content_sha256": hashlib.sha256(content.encode("utf-8")).hexdigest(),
            FILE_IDENTITY: {"sha256": whole_file_sha256(path)},
        }
    record = {
        "module": MODULE,
        "units_version": UNITS_VERSION,
        "git_commit": git_commit,
        "consumer_commit": consumer_commit,
        "mode": mode,
        "parameters": parameters,
        "captures": captures,
        "tables": {
            os.path.basename(str(p)): table_entry(str(p), spec, dictionary)
            for p, spec in tables.items()
        },
    }
    record.update(code or {})
    record["run_id"] = cohort_run_id(record)
    return record


def record_text(record):
    """A record as JSON text: sorted keys, two-space indent, UTF-8, final newline."""
    return json.dumps(record, sort_keys=True, indent=2, ensure_ascii=False) + "\n"


def copy_dictionary(source, path):
    """Copy a dictionary to path through a temporary file beside it. Returns its content digest."""
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    tmp = os.path.join(directory, f".{os.path.basename(path)}.tmp.{os.getpid()}")
    try:
        shutil.copyfile(source, tmp)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return content_digest(path)[0]


def write_record(record, path):
    """Write a record to a temporary file beside path, then rename it over path."""
    data = record_text(record).encode("utf-8")
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    tmp = os.path.join(directory, f".{os.path.basename(path)}.tmp.{os.getpid()}")
    try:
        with open(tmp, "xb") as handle:
            handle.write(data)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return len(data)


# --- Snakemake entry -------------------------------------------------------------------------


def main(smk):
    module_root = os.path.dirname(os.path.dirname(os.path.abspath(smk.scriptdir)))
    code = code_state(module_root, list(smk.params.dictionaries))
    git_commit = code["git_commit"]
    dictionary = read_dictionary()
    consumer_commit = smk.params.consumer_commit
    table_specs = smk.params.tables
    named = dict(smk.input.items())
    tables = {str(p): table_specs[os.path.basename(str(p))] for p in named.pop("tables", [])}
    if smk.rule == "qc_cohort_run_record":
        # The copy of the column dictionary beside the record, named in the record's dictionaries.
        source = str(named.pop("dictionary"))
        copy = str(smk.output.dictionary)
        entry = code["dictionaries"][os.path.basename(source)]
        if copy_dictionary(source, copy) != entry["content_sha256"]:
            raise RecordError(f"{copy}: the copy's digest is not the dictionary's")
        entry["copy"] = os.path.relpath(copy, os.path.dirname(os.path.abspath(str(smk.output.record))))
        record = cohort_record(
            smk.params.mode,
            list(named.pop("records")),
            tables,
            smk.params.parameters,
            git_commit=git_commit,
            consumer_commit=consumer_commit,
            code=code,
            dictionary=dictionary,
        )
        label = "cohort"
    else:
        digests_file = named.pop("input_digests", "")
        capture_id = smk.wildcards.capture
        inputs = {k: (list(v) if not isinstance(v, str) else v) for k, v in named.items()}
        record = capture_record(
            capture_id,
            smk.params.mode,
            inputs,
            tables,
            smk.params.parameters,
            git_commit=git_commit,
            consumer_commit=consumer_commit,
            results_dir=smk.config["outs"]["results"],
            object_digests=read_input_digests(str(digests_file), capture_id),
            code=code,
            dictionary=dictionary,
        )
        label = capture_id
    size = write_record(record, smk.output.record)
    logging.info(
        "%s: run_id %s, git_commit %s (%s, dirty %s), %d tables, %d bytes written to %s",
        label,
        record["run_id"],
        git_commit or "(none)",
        code["git_commit_status"],
        code["git_dirty"],
        len(record["tables"]),
        size,
        smk.output.record,
    )


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(snakemake)
