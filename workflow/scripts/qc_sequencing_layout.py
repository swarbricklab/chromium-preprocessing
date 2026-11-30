"""Write read_groups.preprocessing.tsv and captures.preprocessing.sequencing.tsv for one capture.

The sequencing layout of a capture as its BAMs record it, read from three places and never from a
whole BAM:

  - The header. Cell Ranger writes one @RG line per library and FASTQ flow-cell lane, with the ID
    <sample>:<library>:<GEM group>:<flow cell>:<lane>, and one `@CO library_info:{...}` line per
    library with its type. The flow cell and lane are the last two fields of the ID. Cell Ranger
    names one flow cell and lane per FASTQ file, not per read, so a file that holds reads of
    several lanes sits under one lane.
  - The leading records: the first `head_records` records of each BAM, in file order. In a
    position-sorted BAM these are the alignments at the start of the first contig, so they are a
    sample of the first records and not a random sample. They give the read names (by Illumina's
    layout <instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>, the instrument id and a check of
    the read group's lane), the length of the transcript read and its aligned length, and the
    sample-index read when a record carries it in a BC tag.
  - The BAM index: records per contig, as `samtools idxstats` reports them (mapped records of
    each contig, unmapped records placed on it, and unmapped records without a position). These
    are records, not reads: every alignment Cell Ranger writes for a read is a record.

Count mode has one BAM. Multi mode has two, the assigned and the unassigned BAM, which list the
same read groups: read groups are their union, leading records are read from each BAM and pooled,
and index counts are summed. With create-bam: false there is no BAM; the read-group table has no
rows and the capture row says bam_not_produced.

The parsing functions take header text and read names, so they need no pysam; main() imports
pysam to read the BAMs.
"""

import collections
import json
import logging
import os

import pandas as pd

from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_BAM_NOT_PRODUCED,
    STATUS_NO_COVERAGE,
    STATUS_NOT_ASSESSED,
    STATUS_UNAVAILABLE_IN_SOURCE_RUN,
    read_dictionary,
    write_table,
)

READ_GROUPS = "read_groups.preprocessing"
CAPTURE = "captures.preprocessing.sequencing"
DEFAULT_HEAD_RECORDS = 200000
DEFAULT_MITOCHONDRIAL_CONTIGS = ("chrM", "MT")
DEFAULT_RDNA_CONTIGS = ("GL000220.1", "KI270733.1")
ILLUMINA_NAME_FIELDS = 7
LIBRARY_INFO = "library_info:"


# --- parsing (no pysam) ----------------------------------------------------------------------


def parse_read_group_id(read_group_id):
    """(library_id, flowcell_id, lane) from Cell Ranger's read group ID
    <sample>:<library>:<GEM group>:<flow cell>:<lane>, split from the right so that a sample name
    may hold a colon. None when the ID lacks the five fields or one of the last four is empty."""
    parts = read_group_id.rsplit(":", 4)
    if len(parts) != 5 or not all(parts[1:]):
        return None
    return parts[1], parts[3], parts[4]


def parse_header(text):
    """Read group IDs (in header order) and {library_id: library_type} from SAM header text."""
    read_group_ids = []
    library_types = {}
    for line in text.splitlines():
        if line.startswith("@RG\t"):
            fields = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
            if "ID" in fields:
                read_group_ids.append(fields["ID"])
        elif line.startswith("@CO\t") and line[4:].startswith(LIBRARY_INFO):
            info = json.loads(line[4 + len(LIBRARY_INFO):])
            library_types[str(info["library_id"])] = info["library_type"]
    return read_group_ids, library_types


def parse_read_name(name):
    """(instrument, flowcell, lane) when a read name has Illumina's seven colon-separated fields,
    else None. The fields are read by that layout, nothing more."""
    fields = name.split(":")
    if len(fields) != ILLUMINA_NAME_FIELDS:
        return None
    return fields[0], fields[2], fields[3]


# --- what the leading records say ------------------------------------------------------------


class RecordSample:
    """Counts over the leading records of a capture's BAMs."""

    def __init__(self, library_of_group, lane_of_group):
        self.library_of_group = library_of_group  # read group ID -> library type
        self.lane_of_group = lane_of_group  # read group ID -> (flowcell, lane)
        self.n_records = 0
        self.n_illumina = 0
        self.n_other_names = 0
        self.n_checkable = 0
        self.n_on_group_lane = 0
        self.instruments = set()
        self.group_records = collections.Counter()
        self.group_illumina = collections.Counter()
        self.group_on_lane = collections.Counter()
        self.group_instruments = collections.defaultdict(set)
        self.lengths = collections.Counter()
        self.n_gex_primary = 0
        self.n_gex_mapped = 0
        self.aligned_bases = 0
        self.sample_index = None

    def add(self, name, read_group, is_primary, is_unmapped, length, aligned_length, sample_index):
        self.n_records += 1
        self.group_records[read_group] += 1
        parsed = parse_read_name(name)
        if parsed is None:
            self.n_other_names += 1
        else:
            instrument, flowcell, lane = parsed
            self.n_illumina += 1
            self.instruments.add(instrument)
            self.group_illumina[read_group] += 1
            self.group_instruments[read_group].add(instrument)
            on_lane = self.lane_of_group.get(read_group)
            if on_lane is not None:
                self.n_checkable += 1
                if (flowcell, lane) == on_lane:
                    self.n_on_group_lane += 1
                    self.group_on_lane[read_group] += 1
        if self.sample_index is None and sample_index is not None:
            self.sample_index = sample_index
        if is_primary and self.library_of_group.get(read_group) == GENE_EXPRESSION:
            self.n_gex_primary += 1
            self.lengths[length] += 1
            if not is_unmapped:
                self.n_gex_mapped += 1
                self.aligned_bases += aligned_length


def sample_records(bam, head_records, sample):
    """Add the first head_records records of an open pysam BAM to sample; returns the number read."""
    n = 0
    for record in bam.fetch(until_eof=True):
        if n >= head_records:
            break
        n += 1
        sample.add(
            record.query_name,
            record.get_tag("RG") if record.has_tag("RG") else "",
            not (record.is_secondary or record.is_supplementary),
            record.is_unmapped,
            record.query_length,
            record.query_alignment_length if not record.is_unmapped else 0,
            record.get_tag("BC") if record.has_tag("BC") else None,
        )
    return n


def index_counts(bam, mitochondrial_contigs, rdna_contigs):
    """Records the index of an open pysam BAM counts: (total, unmapped, mito, rdna, mito contigs
    found, rdna contigs found). mito and rdna are mapped records on those contigs."""
    stats = bam.get_index_statistics()
    mapped = {s.contig: int(s.mapped) for s in stats}
    unmapped_placed = sum(int(s.unmapped) for s in stats)
    unplaced = int(bam.nocoordinate)
    contigs = set(bam.references)
    mito = [c for c in mitochondrial_contigs if c in contigs]
    rdna = [c for c in rdna_contigs if c in contigs]
    total = sum(mapped.values()) + unmapped_placed + unplaced
    return (
        total,
        unmapped_placed + unplaced,
        sum(mapped.get(c, 0) for c in mito),
        sum(mapped.get(c, 0) for c in rdna),
        mito,
        rdna,
    )


# --- the two tables --------------------------------------------------------------------------


def _share(numerator, denominator):
    return numerator / denominator if denominator else None


def read_group_rows(capture_id, groups, library_types, sample):
    """Rows of read_groups.preprocessing: groups maps a read group ID to the BAM roles that list it."""
    rows = []
    for group in sorted(groups):
        parsed = parse_read_group_id(group)
        library_type = library_types.get(parsed[0]) if parsed else None
        header_ok = parsed is not None and library_type is not None
        n_sampled = sample.group_records.get(group, 0) if sample else 0
        n_named = sample.group_illumina.get(group, 0) if sample else 0
        if not n_sampled:
            records_status = STATUS_NO_COVERAGE
        elif not n_named:
            records_status = STATUS_NOT_ASSESSED
        else:
            records_status = STATUS_ASSESSED
        rows.append(
            {
                "capture_id": capture_id,
                "read_group_id": group,
                "flowcell_id": parsed[1] if parsed else None,
                "lane": parsed[2] if parsed else None,
                "library_id": parsed[0] if parsed else None,
                "library_type": library_type,
                "is_in_assigned_bam": "assigned" in groups[group],
                "is_in_unassigned_bam": "unassigned" in groups[group],
                "read_group_header_status": (
                    STATUS_ASSESSED if header_ok else STATUS_UNAVAILABLE_IN_SOURCE_RUN
                ),
                "n_read_group_records_sampled": n_sampled,
                "instrument_id": (
                    ",".join(sorted(sample.group_instruments[group])) if n_named else None
                ),
                "share_read_group_names_on_lane": (
                    _share(sample.group_on_lane.get(group, 0), n_named)
                    if n_named and parsed
                    else None
                ),
                "read_group_records_status": records_status,
            }
        )
    return rows


def capture_row(capture_id, n_bams, groups, library_types, sample, index, sample_index_seen):
    """The row of captures.preprocessing.sequencing. index is (total, unmapped, mito, rdna,
    mito contigs found, rdna contigs found) summed over the BAMs, or None without a BAM."""
    row = {"capture_id": capture_id, "n_bams": n_bams}
    if n_bams == 0:
        row.update(
            {
                "bam_header_status": STATUS_BAM_NOT_PRODUCED,
                "bam_records_status": STATUS_BAM_NOT_PRODUCED,
                "sample_index_status": STATUS_BAM_NOT_PRODUCED,
                "bai_status": STATUS_BAM_NOT_PRODUCED,
                "bai_mito_status": STATUS_BAM_NOT_PRODUCED,
                "bai_rdna_status": STATUS_BAM_NOT_PRODUCED,
            }
        )
        return row

    parsed = {g: parse_read_group_id(g) for g in groups}
    types = {g: library_types.get(p[0]) if p else None for g, p in parsed.items()}
    header_ok = (
        bool(groups)
        and all(p is not None for p in parsed.values())
        and all(t is not None for t in types.values())
    )
    row["n_read_groups"] = len(groups)
    row["bam_header_status"] = STATUS_ASSESSED if header_ok else STATUS_UNAVAILABLE_IN_SOURCE_RUN
    if header_ok:
        row["n_flowcells"] = len({p[1] for p in parsed.values()})
        row["n_flowcell_lanes"] = len({(p[1], p[2]) for p in parsed.values()})
        row["is_gene_expression_only"] = all(t == GENE_EXPRESSION for t in types.values())

    row["n_bam_records_sampled"] = sample.n_records
    if not any(t is not None for t in types.values()):
        # No read group has a library type the header gives, so no record can be told to be Gene
        # Expression: the record columns are empty, and not for want of records.
        row["bam_records_status"] = STATUS_UNAVAILABLE_IN_SOURCE_RUN
    elif sample.n_gex_primary:
        row["n_bam_records_gene_expression"] = sample.n_gex_primary
        row["bam_records_status"] = STATUS_ASSESSED
        if sample.n_illumina == sample.n_records:
            row["read_name_layout"] = "illumina"
        elif sample.n_illumina == 0:
            row["read_name_layout"] = "other"
        else:
            row["read_name_layout"] = "mixed"
        if sample.n_illumina:
            row["instrument_ids"] = ",".join(sorted(sample.instruments))
        row["share_names_on_read_group_lane"] = _share(sample.n_on_group_lane, sample.n_checkable)
        lengths = sample.lengths
        row["read_length_mode"] = min(lengths, key=lambda length: (-lengths[length], length))
        row["read_length_min"] = min(lengths)
        row["read_length_max"] = max(lengths)
        row["mean_aligned_length"] = _share(sample.aligned_bases, sample.n_gex_mapped)
    else:
        row["n_bam_records_gene_expression"] = 0
        row["bam_records_status"] = STATUS_NO_COVERAGE

    if sample_index_seen is not None:
        row["sample_index_read_raw"] = sample_index_seen
        row["sample_index_status"] = STATUS_ASSESSED
    elif sample.n_records == 0:
        row["sample_index_status"] = STATUS_NO_COVERAGE
    else:
        row["sample_index_status"] = STATUS_UNAVAILABLE_IN_SOURCE_RUN

    total, unmapped, mito, rdna, mito_found, rdna_found = index
    counted = STATUS_ASSESSED if total else STATUS_NO_COVERAGE
    row.update(
        {
            "n_bai_records": total,
            "n_bai_unmapped": unmapped,
            "share_bai_unmapped": _share(unmapped, total),
            "bai_status": counted,
        }
    )
    if mito_found:
        row.update({"n_bai_mito": mito, "share_bai_mito": _share(mito, total)})
    row["bai_mito_status"] = counted if mito_found else STATUS_NOT_ASSESSED
    if rdna_found:
        row.update({"n_bai_rdna": rdna, "share_bai_rdna": _share(rdna, total)})
    row["bai_rdna_status"] = counted if rdna_found else STATUS_NOT_ASSESSED
    return row


def _frame(rows, table, dictionary):
    columns = [c.column for c in dictionary[table]]
    return pd.DataFrame([[row.get(c) for c in columns] for row in rows], columns=columns, dtype=object)


def bam_role(path):
    """'unassigned' for a multi capture's unassigned BAM, 'assigned' for any other BAM."""
    return "unassigned" if os.path.basename(path).startswith("unassigned") else "assigned"


def main(
    bams,
    read_groups_path,
    capture_path,
    capture_id,
    head_records=DEFAULT_HEAD_RECORDS,
    mitochondrial_contigs=DEFAULT_MITOCHONDRIAL_CONTIGS,
    rdna_contigs=DEFAULT_RDNA_CONTIGS,
):
    """Write both tables for one capture from its BAMs (paths ending in .bam; each with a .bai
    beside it). An empty list means the run keeps no BAM."""
    dictionary = read_dictionary()
    bams = sorted((str(b) for b in bams), key=lambda b: (bam_role(b) != "assigned", b))
    if len(set(map(bam_role, bams))) != len(bams):
        raise ValueError(f"expected at most one assigned and one unassigned BAM, got {bams}")
    if not bams:
        write_table(_frame([], READ_GROUPS, dictionary), read_groups_path, READ_GROUPS, dictionary)
        row = capture_row(capture_id, 0, {}, {}, None, None, None)
        write_table(_frame([row], CAPTURE, dictionary), capture_path, CAPTURE, dictionary)
        logging.info("%s: the run keeps no BAM; tables written with status %s", capture_id,
                     STATUS_BAM_NOT_PRODUCED)
        return

    import pysam

    groups = collections.defaultdict(set)
    library_types = {}
    headers = []
    for path in bams:
        with pysam.AlignmentFile(path, "rb", index_filename=path + ".bai") as bam:
            group_ids, types = parse_header(str(bam.header))
        headers.append((path, group_ids))
        for group in group_ids:
            groups[group].add(bam_role(path))
        library_types.update(types)

    lane_of_group = {}
    library_of_group = {}
    for group in groups:
        parsed = parse_read_group_id(group)
        if parsed:
            lane_of_group[group] = (parsed[1], parsed[2])
            library_of_group[group] = library_types.get(parsed[0])
    sample = RecordSample(library_of_group, lane_of_group)
    total = [0, 0, 0, 0]
    mito_found, rdna_found = set(), set()
    for path, group_ids in headers:
        with pysam.AlignmentFile(path, "rb", index_filename=path + ".bai") as bam:
            n_read = sample_records(bam, int(head_records), sample)
            counts = index_counts(bam, list(mitochondrial_contigs), list(rdna_contigs))
        for i in range(4):
            total[i] += counts[i]
        mito_found.update(counts[4])
        rdna_found.update(counts[5])
        logging.info(
            "%s: %d read groups; %d leading records read; index: %d records, %d unmapped",
            path, len(group_ids), n_read, counts[0], counts[1],
        )

    index = (*total, sorted(mito_found), sorted(rdna_found))
    rg_rows = read_group_rows(capture_id, groups, library_types, sample)
    row = capture_row(capture_id, len(bams), groups, library_types, sample, index,
                      sample.sample_index)
    n_groups = write_table(_frame(rg_rows, READ_GROUPS, dictionary), read_groups_path, READ_GROUPS,
                           dictionary)
    write_table(_frame([row], CAPTURE, dictionary), capture_path, CAPTURE, dictionary)
    logging.info(
        "%s: %d read groups, %d flow cells, %d flow-cell lanes; read length %s; instruments %s; "
        "mitochondrial contigs %s, ribosomal-DNA contigs %s",
        capture_id, n_groups, row.get("n_flowcells", 0) or 0, row.get("n_flowcell_lanes", 0) or 0,
        row.get("read_length_mode"), row.get("instrument_ids"), sorted(mito_found),
        sorted(rdna_found),
    )


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(
        bams=[p for p in snakemake.input.get("bams", []) if str(p).endswith(".bam")],
        read_groups_path=snakemake.output.read_groups,
        capture_path=snakemake.output.capture,
        capture_id=snakemake.wildcards.capture,
        head_records=snakemake.params.head_records,
        mitochondrial_contigs=snakemake.params.mitochondrial_contigs,
        rdna_contigs=snakemake.params.rdna_contigs,
    )
