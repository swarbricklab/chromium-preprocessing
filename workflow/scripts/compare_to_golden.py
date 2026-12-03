#!/usr/bin/env python3
"""Content-compare a produced Cell Ranger result tree against the golden.

Cell Ranger output is NOT bit-reproducible: Loupe viewer files, HTML reports, BAMs
and a few other artefacts embed timestamps / UUIDs / nondeterministic assembly and
differ between otherwise-identical runs. This was established empirically by running
the test twice and diffing (see issue #137): across two runs, every scientifically
meaningful output — count matrices, per-cell/summary CSVs, .h5 matrices, VDJ
references — was byte-identical, while only the files in IGNORE below varied.

So this is a *deny-list* comparison: every file is compared byte-for-byte
(decompressing .gz first, so gzip's embedded mtime is not a false difference)
EXCEPT files matching IGNORE, which are only checked for presence, not content.

A diagnostics run record (run.json in summary/qc/ or summary/qc/<capture>/) is
compared as JSON instead: both files are parsed, the keys in RUN_RECORD_SKIPPED_KEYS
are dropped at any depth, and the rest must be equal. The report names the keys that
differ. The copy of the column dictionary beside the cohort run record
(summary/qc/qc_columns.tsv) is compared with the checkout's own
workflow/schemas/qc_columns.tsv, not with the golden's copy.

Exit 0 if the produced tree matches the golden (ignoring IGNORE content); exit 1
with a report otherwise.

Usage: compare_to_golden.py <produced_dir> <golden_dir> [--label NAME]
"""
import argparse, gzip, hashlib, json, os, sys

# Files whose *content* legitimately varies run-to-run (checked for presence only).
# Matched by basename suffix, except the exact-name/dir/path cases below.
#
# Our own HTML reports are NOT ignored: their only run-varying field was an injected
# wall-clock timestamp, now pinned via SOURCE_DATE_EPOCH (see run_test.sh and
# cellranger_summary_utils.report_timestamp), so they are deterministic and compared.
# Cell Ranger's *own* web_summary pages (web_summaries/captures/*.html) embed 10x's
# timestamps in their own format and are ignored by path below.
IGNORE_SUFFIXES = (
    ".cloupe", ".vloupe",   # Loupe viewer files (embedded UUIDs/timestamps)
    ".png",                 # plots (matplotlib metadata can vary across environments)
    ".pb",                  # protobuf blobs
    ".check",               # sentinel files (e.g. cloud auth)
    ".mri.tgz",             # cellranger pipestance diagnostic bundle
)
# NOTE: .bam/.bai ARE compared. Count BAMs are byte-identical across runs; the VDJ
# contig BAMs are normalised to a deterministic form by the restructure rules
# (sort --no-PG + strip @PG + re-index), so both are byte-stable (see issue #137).
IGNORE_NAMES = (".snakemake_timestamp",)
IGNORE_DIR_PARTS = ("logs",)   # anything under a logs/ directory
# Cell Ranger's own web summaries (web_summary.html / web_summary_cell_types.html). The
# restructure rules strip the embedded absolute input paths (so the files are portable), but
# these pages also embed Cell Ranger's secondary-analysis output — the differential-expression
# table (gene order + floating-point p-values / log-fold-changes) and the cell-type table row
# order — which is numerically/ordering-nondeterministic run-to-run and cannot be stripped.
# So they are checked for presence only. The deterministic scientific outputs they summarise
# (matrices, metrics CSVs, .h5, VDJ, BAMs) are all content-compared. See issue #137.
IGNORE_PATH_SUBSTRINGS = (
    os.path.join("web_summaries", "captures") + os.sep,
    os.path.join("cell_types", "captures") + os.sep,
)

# Run records of the diagnostics tables (workflow/scripts/qc_run_record.py), compared as JSON: a
# file of this name in summary/qc/ (the cohort's) or in summary/qc/<capture>/. A file of the same
# name anywhere else is compared byte for byte.
RUN_RECORD_NAME = "run.json"
RUN_RECORD_FOLDER = ("summary", "qc")
# Keys of a run record left out of the comparison, at any depth, with the reason. This is the one
# list: the record writer imports it and puts every value that is not stable between two Cell
# Ranger runs of the same data under one of these keys.
RUN_RECORD_SKIPPED_KEYS = {
    "git_commit": "the commit of the module checkout that wrote the record; a clone at another "
    "commit with the same rules writes the same content",
    "consumer_commit": "the consumer repository's commit, passed through config; it says where a "
    "run came from, not what it read or wrote",
    "file_identity": "file-level values (sizes, whole-file and BAM-header digests, object digests "
    "supplied by the consumer) that change between two Cell Ranger runs of the same data or "
    "between clones: a multi molecule file stores a hash of a config that holds absolute paths, "
    "and a BAM header can store samtools' command line with absolute temporary paths",
    "git_commit_status": "whether git_commit could be read; a fact about the checkout",
    "git_dirty": "whether a tracked file of the checkout differs from its commit",
    "code_sha256": "a digest of the diagnostics rules, scripts and schemas the checkout holds, a "
    "function of tracked files",
    "dictionaries": "each dictionary's version and content digest, a function of tracked files; a "
    "unit test checks that the digest equals the file's",
}
# The copy of the column dictionary beside the cohort run record, compared with the checkout's own
# dictionary: the copy is a function of a tracked file, so the golden's copy would test nothing.
DICTIONARY_COPY_NAME = "qc_columns.tsv"
CHECKOUT_DICTIONARY = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "schemas", DICTIONARY_COPY_NAME
)


def is_ignored(rel):
    base = os.path.basename(rel)
    if base in IGNORE_NAMES:
        return True
    if any(base.endswith(s) for s in IGNORE_SUFFIXES):
        return True
    if any(sub in rel for sub in IGNORE_PATH_SUBSTRINGS):
        return True
    parts = rel.split(os.sep)
    if any(p in IGNORE_DIR_PARTS for p in parts):
        return True
    return False


def relfiles(root):
    out = set()
    for dp, _, fs in os.walk(root):
        for f in fs:
            out.add(os.path.relpath(os.path.join(dp, f), root))
    return out


def content_hash(path):
    h = hashlib.md5()
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_run_record(rel):
    """True for a run record: summary/qc/run.json or summary/qc/<capture>/run.json."""
    parts = os.path.normpath(rel).split(os.sep)
    if parts[-1] != RUN_RECORD_NAME:
        return False
    return tuple(parts[-3:-1]) == RUN_RECORD_FOLDER or tuple(parts[-4:-2]) == RUN_RECORD_FOLDER


def is_dictionary_copy(rel):
    """True for the column dictionary's copy beside the cohort run record, summary/qc/qc_columns.tsv."""
    parts = os.path.normpath(rel).split(os.sep)
    return parts[-1] == DICTIONARY_COPY_NAME and tuple(parts[-3:-1]) == RUN_RECORD_FOLDER


def drop_skipped_keys(value, skipped=RUN_RECORD_SKIPPED_KEYS):
    """A parsed JSON value with every dict key named in `skipped` removed, at any depth."""
    if isinstance(value, dict):
        return {k: drop_skipped_keys(v, skipped) for k, v in value.items() if k not in skipped}
    if isinstance(value, list):
        return [drop_skipped_keys(v, skipped) for v in value]
    return value


def json_differences(produced, golden, path=""):
    """Paths of the keys where two parsed JSON values differ, with '/' between levels and [i] for
    a list item. A value of another type differs (true is not 1, 1 is not 1.0)."""
    if isinstance(produced, dict) and isinstance(golden, dict):
        out = []
        for key in sorted(set(produced) | set(golden)):
            sub = f"{path}/{key}" if path else key
            if key not in golden:
                out.append(f"{sub} (only in produced)")
            elif key not in produced:
                out.append(f"{sub} (only in golden)")
            else:
                out.extend(json_differences(produced[key], golden[key], sub))
        return out
    if isinstance(produced, list) and isinstance(golden, list) and len(produced) == len(golden):
        out = []
        for i, (a, b) in enumerate(zip(produced, golden)):
            out.extend(json_differences(a, b, f"{path}[{i}]"))
        return out
    if type(produced) is type(golden) and produced == golden:
        return []
    return [path or "(whole record)"]


def compare_run_records(produced_path, golden_path, skipped=RUN_RECORD_SKIPPED_KEYS):
    """Keys that differ between two run records once the skipped keys are dropped ([] if none)."""
    with open(produced_path, encoding="utf-8") as f:
        produced = json.load(f)
    with open(golden_path, encoding="utf-8") as f:
        golden = json.load(f)
    return json_differences(drop_skipped_keys(produced, skipped), drop_skipped_keys(golden, skipped))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("produced")
    ap.add_argument("golden")
    ap.add_argument("--label", default="")
    args = ap.parse_args()

    tag = f"[{args.label}] " if args.label else ""
    if not os.path.isdir(args.produced):
        print(f"{tag}FAIL: produced dir not found: {args.produced}")
        return 1
    if not os.path.isdir(args.golden):
        print(f"{tag}FAIL: golden dir not found: {args.golden}")
        return 1

    prod, gold = relfiles(args.produced), relfiles(args.golden)

    # Structural differences (ignore-listed files don't count as failures, but
    # a missing/extra *meaningful* output does).
    only_prod = sorted(f for f in (prod - gold) if not is_ignored(f))
    only_gold = sorted(f for f in (gold - prod) if not is_ignored(f))

    # Content differences among compared (non-ignored) common files.
    content_diffs = []
    n_records = 0
    for rel in sorted(prod & gold):
        if is_ignored(rel):
            continue
        produced_file, golden_file = os.path.join(args.produced, rel), os.path.join(args.golden, rel)
        try:
            if is_run_record(rel):
                n_records += 1
                keys = compare_run_records(produced_file, golden_file)
                if keys:
                    shown = ", ".join(keys[:10]) + (f" and {len(keys) - 10} more" if len(keys) > 10 else "")
                    content_diffs.append(f"{rel}  (keys differ: {shown})")
            elif is_dictionary_copy(rel):
                if content_hash(produced_file) != content_hash(CHECKOUT_DICTIONARY):
                    content_diffs.append(f"{rel}  (differs from the checkout's dictionary)")
            elif content_hash(produced_file) != content_hash(golden_file):
                content_diffs.append(rel)
        except (OSError, ValueError) as e:
            content_diffs.append(f"{rel}  (read error: {e})")

    n_compared = sum(1 for f in (prod & gold) if not is_ignored(f))
    n_ignored = len(prod & gold) - n_compared
    ok = not (only_prod or only_gold or content_diffs)

    print(f"{tag}{'PASS' if ok else 'FAIL'}: compared {n_compared} files "
          f"({n_ignored} ignored by content), {len(content_diffs)} differ, "
          f"{len(only_prod)} extra, {len(only_gold)} missing")
    if n_records:
        print(f"{tag}  {n_records} run records compared as JSON without the keys "
              f"{', '.join(RUN_RECORD_SKIPPED_KEYS)}")

    if only_gold:
        print(f"{tag}  MISSING from produced (in golden, not produced):")
        for f in only_gold[:40]:
            print(f"{tag}    - {f}")
    if only_prod:
        print(f"{tag}  EXTRA in produced (not in golden):")
        for f in only_prod[:40]:
            print(f"{tag}    + {f}")
    if content_diffs:
        print(f"{tag}  CONTENT differs from golden:")
        for f in content_diffs[:40]:
            print(f"{tag}    ~ {f}")
        if len(content_diffs) > 40:
            print(f"{tag}    ... and {len(content_diffs) - 40} more")

    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
