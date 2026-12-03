"""Write the FASTQ-set tables of one capture: the FASTQ files Cell Ranger was given, as they are now.

This is the one diagnostics rule that reads an input of the Cell Ranger run rather than a kept
output. It finds the files the way Cell Ranger 9.0.1 does, from the capture's folders in the
libraries table, and describes each file from its size and its first bytes and records. No file is
read in full unless params.qc.fastq.full-count is true.

Which files Cell Ranger takes. The module runs Cell Ranger with the folders of the libraries table's
rows whose fastq_id is the capture (`--fastqs` and `--sample` in count mode; the [libraries] block in
multi mode). Cell Ranger's FASTQ finder (the fastq_set crate, `filenames/bcl2fastq.rs`) lists the
files of each folder and of the folders directly beneath it whose names match bcl2fastq's pattern
`<sample>_S<n>_L<lane>_<read>_<chunk>.fastq[.gz|.lz4]` (or the same without `_L<lane>`), keeps those
whose sample is the capture's name, groups them by sample, S number, lane and chunk, skips a group
without an R1 file, and takes from each group R1 and R2 as the reads and I1 and I2 as the indexes (or,
when the group has an R3 file, R1 and R3 as the reads and R2 and I1 as the indexes). This script
does the same and describes the files taken. FASTQ-named files in those folders that the finder
does not take are counted, not described.

What each file holds. Cell Ranger decides the file type from the first bytes, not the name: gzip (1f
8b), lz4 (04 22 4d 18) or plain text (`@`); anything else stops it. So a plain-text file named
`.fastq.gz` is read without a word. Each file's format is read the same way and set beside what its
name says. Block gzip (BGZF, gzip with a `BC` extra field) is told apart from plain gzip. A sample
of 1,000 records (the module constant fastq_sample_records) gives the read names' instrument, run,
flow cell and lane (Illumina's `<instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>`), what follows
the name, read lengths and the mean bytes of a record. A plain-text or block-gzip file can be
entered at any point, so its sample is spread over 20 evenly spaced places; a plain gzip file is
sampled from its start. lz4 files are not decoded (the env has no lz4 reader).

Read counts and their source. A gzip file's records cannot be counted without reading it all. So a
file's n_records is filled from one of two sources, named in records_source: full_count (every
record read, only with params.qc.fastq.full-count) or size_estimate (a plain-text file only: its size
over the mean bytes of its sampled records). Otherwise it is empty (not_assessed). Cell Ranger's own
read count for the Gene Expression library is read from the kept metrics summary.

A finished run whose FASTQ files have been moved away still gets both tables: no file rows, and a
capture row with the status fastqs_not_found. Where the names are still in a folder and the bytes
are not (links whose targets are gone, or sit on storage the job cannot see), each file has a row with
file_format unreadable, and a folder with no readable file counts as not found.

Outputs (written with qc_io.write_table):
  fastq_files.preprocessing.tsv          one row per file Cell Ranger's finder takes
  captures.preprocessing.fastq.tsv       one row for the capture
"""

import csv
import gzip
import logging
import os
import re
import zlib

import pandas as pd

from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_NOT_ASSESSED,
    STATUS_UNAVAILABLE_IN_SOURCE_RUN,
    read_dictionary,
    write_table,
)

TABLE_FILES = "fastq_files.preprocessing"
TABLE_CAPTURE = "captures.preprocessing.fastq"
DEFAULT_SAMPLE_RECORDS = 1000
SAMPLE_POINTS = 20

# Status of the capture's set: every folder found with a file taken, some, or none.
STATUS_FASTQS_PARTLY_FOUND = "fastqs_partly_found"
STATUS_FASTQS_NOT_FOUND = "fastqs_not_found"
# Source of a record count.
SOURCE_FULL_COUNT = "full_count"
SOURCE_SIZE_ESTIMATE = "size_estimate"

# Cell Ranger 9.0.1's file-name patterns (fastq_set, filenames/bcl2fastq.rs), copied as written:
# the dot before `fastq` is unescaped there too.
BCL2FASTQ = re.compile(r"^([\w_-]+)_S(\d+)_L(\d+)_([RI][A123])_(\d+).fastq(.gz|.lz4)?$")
BCL2FASTQ_NO_LANE = re.compile(r"^([\w_-]+)_S(\d+)_([RI][A123])_(\d+).fastq(.gz|.lz4)?$")
# A file counted as FASTQ-named when the finder does not take it.
FASTQ_NAME = re.compile(r"\.(fastq|fq)(\.gz|\.lz4|\.bz2)?$")

GZIP_MAGIC = b"\x1f\x8b"
BGZF_BLOCK_START = b"\x1f\x8b\x08\x04"
BGZF_MAX_BLOCK = 1 << 16
LZ4_MAGIC = b"\x04\x22\x4d\x18"
# file_format of a file whose name is in the folder and whose bytes cannot be read.
FORMAT_UNREADABLE = "unreadable"
ILLUMINA_NAME_FIELDS = 7
CHUNK_BYTES = 1 << 24


# --- which files Cell Ranger takes -----------------------------------------------------------


def parse_fastq_name(name):
    """(sample, S number, lane or None, read, chunk) of a file name in bcl2fastq's pattern, else
    None. The lane is None for a name without `_L<lane>`."""
    match = BCL2FASTQ.match(name)
    if match:
        sample, s, lane, read, chunk = match.group(1, 2, 3, 4, 5)
        return sample, int(s), int(lane), read, int(chunk)
    match = BCL2FASTQ_NO_LANE.match(name)
    if match:
        sample, s, read, chunk = match.group(1, 2, 3, 4)
        return sample, int(s), None, read, int(chunk)
    return None


def _listdir(path):
    try:
        return sorted(os.listdir(path))
    except OSError:
        return []


def candidate_files(folder):
    """Paths, relative to folder, of the entries of folder and of the folders directly beneath it,
    as Cell Ranger's finder lists them (names only; a subfolder entry is not listed itself)."""
    found = []
    for name in _listdir(folder):
        found.append(name)
        if os.path.isdir(os.path.join(folder, name)):
            found.extend(f"{name}/{inner}" for inner in _listdir(os.path.join(folder, name)))
    return found


def select_files(folder, sample):
    """The files Cell Ranger's finder takes from folder for sample, and the FASTQ-named files it
    leaves. Returns (taken, n_left): taken is a list of dicts with fastq_file (relative to folder),
    read_in_name, read_role and file_name_lane, in file-name order."""
    groups = {}
    fastq_named = set()
    for relative in candidate_files(folder):
        name = os.path.basename(relative)
        if FASTQ_NAME.search(name) and not os.path.isdir(os.path.join(folder, relative)):
            fastq_named.add(relative)
        parsed = parse_fastq_name(name)
        if parsed is None or parsed[0] != sample:
            continue
        _, s, lane, read, chunk = parsed
        groups.setdefault((s, -1 if lane is None else lane, chunk), {})[read] = (relative, lane)
    taken = []
    for key in sorted(groups):
        reads = groups[key]
        if "R1" not in reads:
            continue  # Cell Ranger skips a group without R1
        if "R3" in reads:
            roles = {"R1": "read1", "R3": "read2", "R2": "index1", "I1": "index2"}
        else:
            roles = {"R1": "read1", "R2": "read2", "I1": "index1", "I2": "index2"}
        for read, role in roles.items():
            if read in reads:
                relative, lane = reads[read]
                taken.append(
                    {"fastq_file": relative, "read_in_name": read, "read_role": role,
                     "file_name_lane": lane}
                )
    taken.sort(key=lambda f: f["fastq_file"])
    n_left = len(fastq_named - {f["fastq_file"] for f in taken})
    return taken, n_left


# --- what a file holds -----------------------------------------------------------------------


def file_format(head, size):
    """The file's format from its first bytes, as Cell Ranger decides it: gzip (bgzf when the
    gzip header has a BC extra subfield), lz4, plain (starts with @), empty (under 4 bytes, which
    Cell Ranger cannot open) or other."""
    if size < 4 or len(head) < 4:
        return "empty"
    if head[:2] == GZIP_MAGIC:
        # BGZF: FLG has FEXTRA (bit 2), XLEN at bytes 10-11, first subfield id "BC" at 12-13.
        if len(head) >= 14 and head[3] & 0x04 and head[12:14] == b"BC":
            return "bgzf"
        return "gzip"
    if head[:4] == LZ4_MAGIC:
        return "lz4"
    if head[:1] == b"@":
        return "plain"
    return "other"


def name_format(name):
    """What the file name says: gzip for .gz, lz4 for .lz4, plain otherwise."""
    if name.endswith(".gz"):
        return "gzip"
    if name.endswith(".lz4"):
        return "lz4"
    return "plain"


def is_format_as_named(fmt, named):
    if named == "gzip":
        return fmt in ("gzip", "bgzf")
    return fmt == named


def _open(path, fmt):
    if fmt in ("gzip", "bgzf"):
        return gzip.open(path, "rb")
    if fmt == "plain":
        return open(path, "rb")
    return None


def name_comment(line):
    """What follows the read name on a FASTQ name line: "illumina" for Illumina's
    <read>:<is filtered>:<control>:<index> field, "none" for nothing, "other" for anything else."""
    parts = line[1:].split(None, 1)
    if len(parts) < 2:
        return "none"
    fields = parts[1].split(":")
    if len(fields) >= 4 and fields[0].isdigit() and fields[1] in ("Y", "N") and fields[2].isdigit():
        return "illumina"
    return "other"


def parse_read_name(line):
    """(instrument, run, flow cell, lane) of a FASTQ name line in Illumina's layout, else None."""
    name = line[1:].split(None, 1)[0] if len(line) > 1 else ""
    fields = name.split(":")
    if len(fields) != ILLUMINA_NAME_FIELDS:
        return None
    return fields[0], fields[1], fields[2], fields[3]


def _bgzf_block_at(raw, offset):
    """Position of the first BGZF block that starts at or after offset (a block is at most 64 KiB),
    else None."""
    raw.seek(offset)
    data = raw.read(2 * BGZF_MAX_BLOCK + 18)
    at = data.find(BGZF_BLOCK_START)
    while at >= 0:
        if data[at + 12:at + 14] == b"BC":
            return offset + at
        at = data.find(BGZF_BLOCK_START, at + 1)
    return None


def _text_at(path, fmt, offset, n_bytes):
    """Up to n_bytes of the file's uncompressed text from offset: from that byte of a plain file,
    from the first block at or after it of a bgzf file, from the start of any other gzip file."""
    with open(path, "rb") as raw:
        if fmt == "plain":
            raw.seek(offset)
            return raw.read(n_bytes)
        start = _bgzf_block_at(raw, offset) if offset else 0
        if start is None:
            return b""
        raw.seek(start)
        with gzip.GzipFile(fileobj=raw, mode="rb") as stream:
            return stream.read(n_bytes)


def _records(text, n, resync):
    """Up to n whole FASTQ records (four lines each) from text. With resync the text may start
    inside a record, and the first line that begins a record (@ name, sequence, + line, quality of
    the sequence's length) is found first; without it the text must start with a record."""
    lines = text.split(b"\n")[:-1]  # the last piece may be cut short
    i = 0
    if resync:
        lines = lines[1:]
        while i + 3 < len(lines) and not _is_record(lines, i):
            i += 1
    out = []
    while len(out) < n and i + 3 < len(lines) and _is_record(lines, i):
        out.append(lines[i:i + 4])
        i += 4
    return out


def _is_record(lines, i):
    return (
        lines[i].startswith(b"@") and lines[i + 2].startswith(b"+")
        and len(lines[i + 1].rstrip(b"\r")) == len(lines[i + 3].rstrip(b"\r"))
    )


def sample_records(path, fmt, size, n_records, points=SAMPLE_POINTS):
    """About n_records records of a gzip, bgzf or plain file: n_records / points records at each of
    points evenly spaced places of a plain or bgzf file that is large enough, or the first
    n_records of any other. Returns (records, where) with where "spread" or "start"; records is
    empty when the file's start is not FASTQ records or the stream is damaged."""
    per_point = -(-n_records // points)
    chunk = max(1 << 16, per_point * 2048)
    try:
        if fmt in ("plain", "bgzf") and size > points * chunk:
            records = []
            for k in range(points):
                found = _records(_text_at(path, fmt, k * size // points, chunk), per_point, k > 0)
                if k == 0 and not found:
                    return [], "spread"
                records.extend(found)
            return records, "spread"
        return _records(_text_at(path, fmt, 0, max(1 << 16, n_records * 2048)), n_records, False), "start"
    except (OSError, EOFError, gzip.BadGzipFile, zlib.error) as err:
        logging.warning("%s: could not read sampled records (%s)", path, err)
        return [], "start"


def summarise_records(records):
    """Read-name layout, name comments, instruments, runs, flow cells, lanes and flow-cell lanes,
    read lengths and record bytes of sampled records (lines without their line ends)."""
    out = {
        "n": len(records), "n_illumina": 0, "comments": set(), "bytes": 0, "lengths": [],
        "instruments": set(), "runs": set(), "flowcells": set(), "lanes": set(),
        "flowcell_lanes": set(),
    }
    for name, sequence, plus, quality in records:
        text = name.rstrip(b"\r").decode("utf-8", "replace")
        out["bytes"] += len(name) + len(sequence) + len(plus) + len(quality) + 4
        out["lengths"].append(len(sequence.rstrip(b"\r")))
        out["comments"].add(name_comment(text))
        parsed = parse_read_name(text)
        if parsed:
            out["n_illumina"] += 1
            instrument, run, flowcell, lane = parsed
            out["instruments"].add(instrument)
            out["runs"].add(run)
            out["flowcells"].add(flowcell)
            out["lanes"].add(lane)
            out["flowcell_lanes"].add(f"{flowcell}:{lane}")
    return out


def count_records(path, fmt):
    """Records of a gzip, bgzf or plain file, read in full: line ends over 4. None for other
    formats."""
    handle = _open(path, fmt)
    if handle is None:
        return None
    lines = 0
    with handle:
        while True:
            chunk = handle.read(CHUNK_BYTES)
            if not chunk:
                break
            lines += chunk.count(b"\n")
    return lines // 4


def _sorted_join(values, numeric=False):
    if not values:
        return None
    key = (lambda v: (0, int(v)) if v.isdigit() else (1, v)) if numeric else None
    return ",".join(sorted(values, key=key))


def describe_file(capture_id, fastq_dir, library_feature_type, entry, sample_records_n, full_count):
    """One row of fastq_files.preprocessing for a file the finder takes."""
    path = os.path.join(fastq_dir, entry["fastq_file"])
    try:
        size = os.stat(path).st_size
        with open(path, "rb") as raw:
            magic = raw.read(18)
        fmt = file_format(magic, size)
    except OSError as error:
        # A link whose target is gone (an archived store, a storage project the job cannot see) or
        # a file that cannot be opened: the name is in the folder, the reads are not.
        logging.info("%s cannot be read: %s", path, error)
        size, fmt = None, FORMAT_UNREADABLE
    named = name_format(entry["fastq_file"])
    row = {
        "capture_id": capture_id,
        "fastq_dir": fastq_dir,
        "fastq_file": entry["fastq_file"],
        "library_feature_type": library_feature_type,
        "read_in_name": entry["read_in_name"],
        "read_role": entry["read_role"],
        "file_name_lane": entry["file_name_lane"],
        "n_file_bytes": size,
        "file_format": fmt,
        "file_name_format": named,
        "is_format_as_named": None if fmt == FORMAT_UNREADABLE else is_format_as_named(fmt, named),
        "n_sampled_records": 0,
        "sampled_records_status": STATUS_NOT_ASSESSED,
        "records_sampled_from": None,
        "sampled_read_name_layout": None,
        "sampled_name_comment": None,
        "sampled_instrument_ids": None,
        "sampled_run_numbers": None,
        "sampled_flowcell_ids": None,
        "sampled_lanes": None,
        "is_sampled_lane_as_named": None,
        "sampled_read_length_min": None,
        "sampled_read_length_max": None,
        "sampled_mean_record_bytes": None,
        "n_records": None,
        "records_source": STATUS_NOT_ASSESSED,
    }
    sample, flowcell_lanes = None, set()
    if fmt in ("gzip", "bgzf", "plain"):
        records, where = sample_records(path, fmt, size, int(sample_records_n))
        if records:
            sample = summarise_records(records)
            row["records_sampled_from"] = where
    if sample:
        n = sample["n"]
        row["n_sampled_records"] = n
        row["sampled_records_status"] = STATUS_ASSESSED
        row["sampled_read_name_layout"] = (
            "illumina" if sample["n_illumina"] == n
            else "other" if sample["n_illumina"] == 0 else "mixed"
        )
        comments = sample["comments"]
        row["sampled_name_comment"] = comments.pop() if len(comments) == 1 else "mixed"
        row["sampled_instrument_ids"] = _sorted_join(sample["instruments"])
        row["sampled_run_numbers"] = _sorted_join(sample["runs"], numeric=True)
        row["sampled_flowcell_ids"] = _sorted_join(sample["flowcells"])
        row["sampled_lanes"] = _sorted_join(sample["lanes"], numeric=True)
        if entry["file_name_lane"] is not None and sample["n_illumina"]:
            row["is_sampled_lane_as_named"] = all(
                lane.isdigit() and int(lane) == entry["file_name_lane"] for lane in sample["lanes"]
            )
        row["sampled_read_length_min"] = min(sample["lengths"])
        row["sampled_read_length_max"] = max(sample["lengths"])
        row["sampled_mean_record_bytes"] = sample["bytes"] / n
        flowcell_lanes = sample["flowcell_lanes"]
    if full_count:
        n_records = count_records(path, fmt)
        if n_records is not None:
            row["n_records"] = n_records
            row["records_source"] = SOURCE_FULL_COUNT
    elif fmt == "plain" and sample:
        row["n_records"] = int(round(size / row["sampled_mean_record_bytes"]))
        row["records_source"] = SOURCE_SIZE_ESTIMATE
    return row, flowcell_lanes


# --- Cell Ranger's read count ----------------------------------------------------------------


def _int(text):
    text = str(text).replace(",", "").strip()
    return int(text) if text.isdigit() else None


def cellranger_gex_reads(path):
    """Cell Ranger's Number of Reads for the Gene Expression library from the kept metrics summary:
    the `Number of Reads` column of a count run's file, or the sum of the Gene Expression `Number of
    reads` rows grouped by Fastq ID of a multi run's file. None when the file has neither."""
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    if not rows:
        return None
    header = rows[0]
    if "Number of Reads" in header and len(rows) > 1:
        return _int(rows[1][header.index("Number of Reads")])
    if "Metric Name" in header:
        idx = {name: header.index(name) for name in
               ("Category", "Library Type", "Grouped By", "Metric Name", "Metric Value")
               if name in header}
        if len(idx) < 5:
            return None
        values = [
            _int(r[idx["Metric Value"]]) for r in rows[1:]
            if len(r) == len(header) and r[idx["Category"]] == "Library"
            and r[idx["Library Type"]] == GENE_EXPRESSION and r[idx["Grouped By"]] == "Fastq ID"
            and r[idx["Metric Name"]] == "Number of reads"
        ]
        if values and all(v is not None for v in values):
            return sum(values)
    return None


# --- tables ----------------------------------------------------------------------------------


def capture_row(capture_id, n_dirs, n_dirs_found, file_rows, n_left, flowcell_lanes, gex_reads):
    formats = [r["file_format"] for r in file_rows]
    n_unreadable = formats.count(FORMAT_UNREADABLE)
    status = (
        STATUS_FASTQS_NOT_FOUND if n_dirs_found == 0
        else STATUS_ASSESSED if n_dirs_found == n_dirs and not n_unreadable
        else STATUS_FASTQS_PARTLY_FOUND
    )
    row = {
        "capture_id": capture_id,
        "fastq_set_status": status,
        "n_fastq_dirs": n_dirs,
        "n_fastq_dirs_found": n_dirs_found,
        "n_fastq_files": len(file_rows),
        "n_fastq_files_gzip": formats.count("gzip"),
        "n_fastq_files_bgzf": formats.count("bgzf"),
        "n_fastq_files_lz4": formats.count("lz4"),
        "n_fastq_files_plain": formats.count("plain"),
        "n_fastq_files_other": formats.count("other") + formats.count("empty") + n_unreadable,
        "n_fastq_files_format_not_as_named": sum(r["is_format_as_named"] is False for r in file_rows),
        "n_fastq_files_not_selected": n_left,
        "n_fastq_files_lane_not_as_named": sum(r["is_sampled_lane_as_named"] is False for r in file_rows),
        "n_fastq_files_name_comment_not_illumina": sum(
            r["sampled_name_comment"] not in (None, "illumina") for r in file_rows
        ),
        "fastq_sampled_flowcell_lanes": _sorted_join(flowcell_lanes),
        "n_fastq_sampled_flowcell_lanes": len(flowcell_lanes),
        "n_reads_gex_cellranger": gex_reads,
        "reads_gex_cellranger_status": (
            STATUS_ASSESSED if gex_reads is not None else STATUS_UNAVAILABLE_IN_SOURCE_RUN
        ),
        "n_reads_gex_fastq": None,
        "reads_gex_fastq_source": STATUS_NOT_ASSESSED,
        "reads_gex_fastq_per_cellranger": None,
    }
    read1 = [
        r for r in file_rows
        if r["library_feature_type"] == GENE_EXPRESSION and r["read_role"] == "read1"
    ]
    if status == STATUS_ASSESSED and read1 and all(r["n_records"] is not None for r in read1):
        sources = {r["records_source"] for r in read1}
        row["n_reads_gex_fastq"] = sum(r["n_records"] for r in read1)
        row["reads_gex_fastq_source"] = (
            SOURCE_FULL_COUNT if sources == {SOURCE_FULL_COUNT} else SOURCE_SIZE_ESTIMATE
        )
        if gex_reads:
            row["reads_gex_fastq_per_cellranger"] = row["n_reads_gex_fastq"] / gex_reads
    return row


def _frame(rows, table, dictionary):
    columns = [c.column for c in dictionary[table]]
    return pd.DataFrame(rows, columns=columns)


def main(
    fastq_dirs,
    metrics_summary,
    files_path,
    capture_path,
    capture_id,
    sample_records_n=DEFAULT_SAMPLE_RECORDS,
    full_count=False,
):
    """Write both tables for one capture. fastq_dirs: [library_feature_type, folder] pairs, the
    capture's rows of the libraries table in sheet order; the sample name is capture_id."""
    dictionary = read_dictionary()
    file_rows, flowcell_lanes = [], set()
    n_found, n_left = 0, 0
    for library_feature_type, folder in fastq_dirs:
        folder = str(folder)
        if not os.path.isdir(folder):
            logging.info("%s: folder %s is not there", capture_id, folder)
            continue
        taken, left = select_files(folder, capture_id)
        n_left += left
        if not taken:
            logging.info("%s: folder %s holds no file Cell Ranger would take", capture_id, folder)
            continue
        n_readable = 0
        for entry in taken:
            row, lanes = describe_file(
                capture_id, folder, library_feature_type, entry, sample_records_n, full_count
            )
            file_rows.append(row)
            flowcell_lanes |= lanes
            n_readable += row["file_format"] != FORMAT_UNREADABLE
            logging.info(
                "%s/%s: %s (named %s), %s bytes, %s sampled records, n_records %s (%s)",
                folder, entry["fastq_file"], row["file_format"], row["file_name_format"],
                row["n_file_bytes"], row["n_sampled_records"], row["n_records"],
                row["records_source"],
            )
        # A folder counts as found when at least one file Cell Ranger would take can be read.
        n_found += n_readable > 0
    if len({(r["fastq_dir"], r["fastq_file"]) for r in file_rows}) != len(file_rows):
        raise ValueError(f"{capture_id}: a FASTQ folder is listed twice for one capture")
    gex_reads = cellranger_gex_reads(metrics_summary)
    row = capture_row(
        capture_id, len(fastq_dirs), n_found, file_rows, n_left, flowcell_lanes, gex_reads
    )
    write_table(_frame(file_rows, TABLE_FILES, dictionary), files_path, TABLE_FILES, dictionary)
    write_table(_frame([row], TABLE_CAPTURE, dictionary), capture_path, TABLE_CAPTURE, dictionary)
    logging.info(
        "%s: %s; %d of %d folders, %d files (%d not as named, %d FASTQ-named files not taken); "
        "Gene Expression reads: Cell Ranger %s, FASTQ %s (%s)",
        capture_id, row["fastq_set_status"], n_found, len(fastq_dirs), len(file_rows),
        row["n_fastq_files_format_not_as_named"], n_left, gex_reads, row["n_reads_gex_fastq"],
        row["reads_gex_fastq_source"],
    )
    return row


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(
        fastq_dirs=snakemake.params.fastq_dirs,
        metrics_summary=snakemake.input.metrics_summary,
        files_path=snakemake.output.files,
        capture_path=snakemake.output.capture,
        capture_id=snakemake.wildcards.capture,
        sample_records_n=snakemake.params.sample_records,
        full_count=snakemake.params.full_count,
    )
