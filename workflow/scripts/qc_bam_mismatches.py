"""BAM-pass accumulator: mismatches, aligned bases and soft-clipped bases per barcode.

Writes droplets.preprocessing.mismatches.tsv.gz: one row per barcode with at least the pass's floor of
Gene Expression reads (params.qc.bam-pass.read-floor), from the Gene Expression records of the
capture's BAMs that carry the barcode in their CB tag.

Every count is over reads: records not flagged secondary or supplementary (Cell Ranger 9.0.1 writes
one record per read and flags none). Per barcode, over every contig and again over the screen contigs
(params.qc.reference.mismatch-contigs, default chr19):
  - mapped reads, duplicates included;
  - mismatches: the sum of the nM tag (STAR's mismatches of the alignment kept; soft-clipped bases are
    not aligned and hold none);
  - aligned bases: the sequence less its soft-clipped bases (pysam's query_alignment_length);
  - soft-clipped bases, and the part of them Cell Ranger trimmed before alignment: it keeps the
    template-switch oligo it finds at the read's 5' end (tag ts) and the poly-A at its 3' end (tag pa)
    as soft clips, so a soft clip mixes trimmed adapter with bases the aligner left unaligned. The
    trimmed part is min(ts, 5' clip) + min(pa, 3' clip).
Over every contig only: the barcode's Gene Expression reads (from the pass's own count, mapped or not)
and its unmapped reads, so the share of its reads that did not align sits beside its mismatch rate.

The rate per 100 aligned bases is written for convenience; numerators and denominators are kept as
counts. This is a mismatch flag, not a species call: a donor's own variants, RNA editing and
sequencing errors are mismatches too.
"""

import numpy as np
import pandas as pd

from qc_bam_pass import Accumulator as _Base
from qc_bam_pass import KeyCounts, MergedCounts
from qc_io import STATUS_ASSESSED, STATUS_NO_COVERAGE, STATUS_NOT_ASSESSED, write_table

TABLE = "droplets.preprocessing.mismatches"
DEFAULT_CONTIGS = ("chr19",)

# Counts kept per barcode, in this order.
COUNTS = (
    "n_bam_reads_unmapped",
    "n_bam_reads_mapped",
    "n_mismatches",
    "n_aligned_bases",
    "n_soft_clipped_bases",
    "n_soft_clipped_bases_trimmed",
    "n_bam_reads_mapped_screen",
    "n_mismatches_screen",
    "n_aligned_bases_screen",
    "n_soft_clipped_bases_screen",
)


class _Chunk:
    """Counts of one chunk."""

    def __init__(self, screen):
        self.screen = screen
        self.counts = KeyCounts(len(COUNTS))

    def add(self, view):
        if view.flag & 0x900 or not view.is_gene_expression:
            return  # a secondary or supplementary record, or another library
        barcode = view.barcode
        if barcode is None:
            return
        row = self.counts.row(barcode)
        if view.flag & 4:
            row[0] += 1
            return
        mismatches = view.mismatches
        aligned = view.aligned_bases
        five, three = view.soft_clips
        clipped = five + three
        row[1] += 1
        row[2] += mismatches
        row[3] += aligned
        if clipped:
            ts, pa = view.trimmed_bases
            row[4] += clipped
            row[5] += min(ts, five) + min(pa, three)
        if self.screen:
            row[6] += 1
            row[7] += mismatches
            row[8] += aligned
            row[9] += clipped

    def result(self):
        return self.counts.result()


class Accumulator(_Base):
    tables = (TABLE,)

    def __init__(self, settings, inputs, layout):
        super().__init__(settings, inputs, layout)
        self.contigs = tuple(self.settings.get("contigs", DEFAULT_CONTIGS))
        # Screen contigs present in the BAM headers; a capture without any gets not_assessed.
        present = {c for bam in layout.bams for c in bam.contigs}
        self.screen_contigs = tuple(c for c in self.contigs if c in present)

    def start_chunk(self, chunk):
        return _Chunk(chunk.contig in self.screen_contigs)

    def empty(self):
        return MergedCounts(len(COUNTS))

    def merge(self, merged, result):
        return merged.add(result)

    def write(self, merged, context, paths, dictionary):
        write_table(frame(merged, context, bool(self.screen_contigs), dictionary), paths[TABLE], TABLE, dictionary)


def _per_100(numerator, denominator):
    out = np.full(len(numerator), np.nan)
    has = denominator > 0
    out[has] = 100.0 * numerator[has] / denominator[has]
    return out


def frame(merged, context, screen_in_header, dictionary):
    """The table's rows: one per barcode of context.floor_barcodes, in dictionary column order."""
    columns = [c.column for c in dictionary[TABLE]]
    barcodes = list(context.floor_barcodes)
    if not barcodes:
        return pd.DataFrame(columns=columns, dtype=object)
    counts = pd.DataFrame(merged.array(), index=pd.Index(merged.keys(), dtype=object), columns=COUNTS)
    counts = counts.reindex(barcodes, fill_value=0)
    df = pd.DataFrame({"capture_id": context.capture_id, "barcode": barcodes})
    df["n_bam_reads_gene_expression"] = context.barcode_reads.reindex(barcodes).to_numpy(dtype=np.int64)
    for column in COUNTS:
        df[column] = counts[column].to_numpy(dtype=np.int64)
    reads = df["n_bam_reads_gene_expression"].to_numpy()
    unmapped = df["n_bam_reads_unmapped"].to_numpy()
    df["share_bam_reads_unmapped"] = np.where(reads > 0, unmapped / np.maximum(reads, 1), np.nan)
    df["mismatches_per_100_bases"] = _per_100(
        df["n_mismatches"].to_numpy(), df["n_aligned_bases"].to_numpy()
    )
    df["mismatches_per_100_bases_screen"] = _per_100(
        df["n_mismatches_screen"].to_numpy(), df["n_aligned_bases_screen"].to_numpy()
    )
    screen = [c for c in COUNTS if c.endswith("_screen")] + ["mismatches_per_100_bases_screen"]
    if screen_in_header:
        df["mismatch_screen_status"] = np.where(
            df["n_aligned_bases_screen"].to_numpy() > 0, STATUS_ASSESSED, STATUS_NO_COVERAGE
        )
    else:
        df["mismatch_screen_status"] = STATUS_NOT_ASSESSED
        for column in screen:
            df[column] = None
    df = df.astype({c: object for c in screen})
    return df[columns]
