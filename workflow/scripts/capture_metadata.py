"""Fill missing Gene Expression index and lane metadata from finished Cell Ranger runs."""

import argparse
import csv
import re
from pathlib import Path

import pysam

from drop_test.cellranger import GENE_EXPRESSION, read_web_summary
from drop_test.diagnostics.alignments.layout import parse_header, parse_read_group_id
from drop_test.diagnostics.counts.run_facts import web_summary_columns


def index_evidence(path, mode):
    """A multi summary can report the second index of a different library."""
    data = read_web_summary(path)
    values = web_summary_columns(data, given=True)
    if values["cellranger_mode"] not in (None, mode):
        raise ValueError(f"{path}: expected a {mode} web summary")
    i1, i2 = values["pct_index1_bases_q30"], values["pct_index2_bases_q30"]
    if i1 is None or not 0 <= i1 <= 100:
        return "unknown", "missing_i1"
    if i2 is None:
        # Do not mistake an unreadable second measurement for an absent index read.
        summary = data.get("summary")
        block = summary.get("diagnostics") if isinstance(summary, dict) else None
        if not isinstance(block, dict):
            block = data["diagnostics"]
        if block.get("i2_bases_with_q30_frac") is not None:
            return "unknown", "invalid_i2"
        return "single", "web_i1_only"
    if not 0 <= i2 <= 100:
        return "unknown", "invalid_i2"
    if mode == "multi":
        return "unknown", "multi_i2"
    return "dual", "web_i1_i2"


def gex_lanes(paths):
    """Read only the headers. A missing lane can hide a mate of another capture."""
    lanes = set()
    for path in paths:
        with (
            open(path, "rb") as stream,
            pysam.AlignmentFile(stream.fileno(), "rb") as bam,
        ):
            text = bam.text
        groups, libraries = parse_header(text)
        if not groups or len(groups) != text.count("@RG\t"):
            raise ValueError(f"{path}: missing read group or read group ID")
        for group in groups:
            parts = parse_read_group_id(group)
            if not parts or not libraries.get(parts[0]):
                raise ValueError(
                    f"{path}: cannot identify the library and lane of {group!r}"
                )
            library, flowcell, lane = parts
            if libraries[library] == GENE_EXPRESSION:
                lanes.add(f"{flowcell}:{lane}")
    if not lanes:
        raise ValueError(f"{paths[0]}: no Gene Expression read groups")
    return ";".join(sorted(lanes))


def enrich(row, mode, summary, bams):
    index = row.get("index_type", "").strip().lower()
    if index:
        if index not in {"single", "dual", "unknown"}:
            raise ValueError(f"{row['capture']}: invalid index_type {index!r}")
        row["index_type_source"] = "supplied"
    else:
        row["index_type"], row["index_type_source"] = index_evidence(summary, mode)
    if row.get("lanes", "").strip():
        row["lanes_source"] = "supplied"
    else:
        row["lanes"] = gex_lanes(bams)
        row["lanes_source"] = "bam_header"
    for lane in row["lanes"].split(";"):
        if not re.fullmatch(r"[^\s:;,]+:[1-9][0-9]*", lane.strip()):
            raise ValueError(f"{row['capture']}: expected flowcell:lane, got {lane!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["count", "multi"])
    parser.add_argument("sheet", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--web", nargs="+", required=True)
    parser.add_argument("--assigned", nargs="+", required=True)
    parser.add_argument("--unassigned", nargs="*", default=[])
    args = parser.parse_args()
    with args.sheet.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, strict=True)
        rows = list(reader)
        columns = list(reader.fieldnames)
    if len(set(columns)) != len(columns) or any(
        None in row or None in row.values() for row in rows
    ):
        raise ValueError(f"{args.sheet}: duplicate columns or wrong number of fields")
    if {"index_type_source", "lanes_source"}.intersection(columns):
        raise ValueError(
            f"{args.sheet}: use the original sheet without index_type_source or lanes_source"
        )
    for name in ("index_type", "lanes", "index_type_source", "lanes_source"):
        if name not in columns:
            columns.append(name)

    # The workflow expands each list in sheet order, with two BAMs per multi capture.
    groups = [args.assigned]
    if args.mode == "multi":
        groups.append(args.unassigned)
    for row, summary, *bams in zip(rows, args.web, *groups, strict=True):
        capture = row["capture"]
        if Path(summary).stem != capture or any(
            Path(bam).parent.name != capture for bam in bams
        ):
            raise ValueError(
                f"{args.sheet}: input paths do not match capture {capture!r}"
            )
        enrich(row, args.mode, summary, bams)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
