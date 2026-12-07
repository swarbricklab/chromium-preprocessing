"""BAM-pass accumulator: short cDNA per barcode, from the reads that start with the template-switch oligo,
and a preparation index per capture.

Read 2 of a 3' library starts with the template-switch oligo when the library fragment reaches the 5'
end of its cDNA. Cell Ranger trims those bases and records their number in the ts tag, so a read with
ts above 0 (an oligo read) is read from the 5' end of a whole cDNA. A short cDNA makes that likely: a
barcode whose RNA was degraded has more oligo reads. The first aligned base after the trimmed oligo is
the junction, the cDNA's 5' end in the genome: reference_start + 1 for a read on the forward strand,
reference_end for one on the reverse strand (1-based).

The counted reads: reads (records not flagged secondary or supplementary) of Gene Expression read
groups that are mapped with MAPQ 255, carry a CB and a UB, are not low-support (xf bit 2), have one
gene in GX that the reference's GTF holds, and lie on that gene's strand. Per barcode, of those reads:
  - oligo reads;
  - oligo reads at an annotated start: the junction within start_window bases (default 10) of the 5'
    end of one of the gene's transcripts in the GTF. The rest are internal: inside the transcript;
  - reads and oligo reads in long genes: genes whose span in the GTF (end - start + 1) is longer than
    long_gene_bases (default 20,000). A short mRNA whose true 5' end is near is read whole when it is
    intact, which raises the all-read share in cell types rich in short mRNAs; a long gene has no such
    5' end within reach, so its share follows short cDNA and not the gene mix;
  - reads, and oligo reads at an annotated start, in ribosomal-protein genes (gene names matched by
    the droplet table's ribosomal-protein pattern), for the capture's index;
  - the reads and oligo reads, and the long-gene reads and oligo reads, that Cell Ranger places in an
    exon (RE == E): an intronic read starts with the oligo more often than an exonic one, so the
    shares over exonic reads leave a barcode's share of intronic reads out of the measure.

Writes two tables:
  - droplets.preprocessing.short_cdna.tsv.gz: one row per barcode at or above the pass's floor of Gene
    Expression reads, with the counts and four shares. Compare barcodes within one capture: between
    captures the share moves with the library preparation as well as the RNA.
  - barcode_populations.preprocessing.short_cdna.tsv, with the setting population_tables (the rule sets
    it when the populations accumulator, qc_bam_populations.py, is registered): one row per barcode
    population, the per-barcode counts summed over the population's barcodes (every barcode with a
    counted read, not only those at the floor) and the four shares pooled.
  - captures.preprocessing.short_cdna.tsv: one row per capture. Deep cells are Cell Ranger's cells
    with at least the deep_cell_quantile (default 0.5, the lower median) of the cells' Gene Expression
    reads in the BAM; the other cells are shallow. Pooled over deep cells: the counts, the oligo
    shares, and the preparation index, the share of ribosomal-protein reads that are oligo reads at an
    annotated start. Ribosomal-protein mRNAs are short and assumed intact and alike in every cell, so
    their whole-cDNA share follows how the library was fragmented and cleaned up rather than the RNA.
    Pooled over shallow cells: the long-gene counts and share, the within-capture contrast.

The measure holds for 3' libraries only. In a 5' library the oligo sits beside the barcode of every
molecule and ts means something else, so a capture whose Gene Expression chemistry name (from the
capture table, which reads the molecule file) does not start with SC3P gets precondition_not_met, no
per-barcode row and no value, and its records are not examined.
"""

import bisect
import gzip
import os
import re

import numpy as np
import pandas as pd

import qc_bam_populations
from qc_bam_pass import Accumulator as _Base
from qc_bam_pass import KeyCounts, MergedCounts
from qc_io import (
    STATUS_ASSESSED,
    STATUS_NO_COVERAGE,
    STATUS_NOT_ASSESSED,
    STATUS_PRECONDITION_NOT_MET,
    write_table,
)

DROPLETS = "droplets.preprocessing.short_cdna"
CAPTURES = "captures.preprocessing.short_cdna"
POPULATIONS = "barcode_populations.preprocessing.short_cdna"
THREE_PRIME_PREFIX = "SC3P"
DEFAULTS = {
    "long_gene_bases": 20000,
    "start_window": 10,
    "deep_cell_quantile": 0.5,
    "ribosomal_protein_pattern": r"^RP[LS](\d+[ALXY]*\d*|P\d|A)$",
}
LONG, RIBOSOMAL_PROTEIN = 1, 2  # bits of a gene's kind

# Counts per barcode, in this order.
COUNTS = (
    "n_bam_reads_on_gene",
    "n_bam_reads_on_gene_tso",
    "n_bam_reads_on_gene_tso_at_start",
    "n_bam_reads_on_long_gene",
    "n_bam_reads_on_long_gene_tso",
    "n_bam_reads_on_ribosomal_protein_gene",
    "n_bam_reads_on_ribosomal_protein_gene_tso_at_start",
    "n_bam_reads_on_gene_exon",
    "n_bam_reads_on_gene_tso_exon",
    "n_bam_reads_on_long_gene_exon",
    "n_bam_reads_on_long_gene_tso_exon",
)


# --- the reference ----------------------------------------------------------------------------


def gtf_path(reference):
    """The GTF of a Cell Ranger reference folder: genes/genes.gtf.gz (Cell Ranger 7 and later
    references) or genes/genes.gtf."""
    for name in ("genes.gtf.gz", "genes.gtf"):
        path = os.path.join(str(reference), "genes", name)
        if os.path.exists(path):
            return path
    raise FileNotFoundError(f"{reference}: no genes/genes.gtf.gz or genes/genes.gtf")


_ATTRIBUTE = re.compile(r'(gene_id|gene_name) "([^"]*)"')


def read_annotation(lines, long_gene_bases, ribosomal_protein_pattern):
    """{gene ID: (is on the reverse strand, kind bits, sorted 5' ends of its transcripts)} from GTF
    lines. A gene's span and name come from its gene line; a transcript's 5' end is its start on
    the forward strand and its end on the reverse strand (1-based)."""
    pattern = re.compile(ribosomal_protein_pattern)
    genes, starts = {}, {}
    for line in lines:
        if line.startswith("#"):
            continue
        head = line.split("\t", 3)
        if len(head) < 4 or head[2] not in ("gene", "transcript"):
            continue
        fields = line.rstrip("\n").split("\t")
        start, end, strand = int(fields[3]), int(fields[4]), fields[6]
        attributes = dict(_ATTRIBUTE.findall(fields[8]))
        gene_id = attributes.get("gene_id")
        if not gene_id:
            continue
        if head[2] == "gene":
            kind = (LONG if end - start + 1 > long_gene_bases else 0) | (
                RIBOSOMAL_PROTEIN if pattern.search(attributes.get("gene_name", "")) else 0
            )
            genes[gene_id] = (strand == "-", kind)
        else:
            starts.setdefault(gene_id, set()).add(end if strand == "-" else start)
    return {
        gene_id: (reverse, kind, tuple(sorted(starts.get(gene_id, ()))))
        for gene_id, (reverse, kind) in genes.items()
    }


def load_annotation(reference, long_gene_bases, ribosomal_protein_pattern):
    path = gtf_path(reference)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return read_annotation(handle, long_gene_bases, ribosomal_protein_pattern)


def chemistry_name(capture_table):
    """The Gene Expression chemistry name of the capture table's row ("" when it records none)."""
    table = pd.read_csv(capture_table, sep="\t", dtype=str, keep_default_na=False)
    if len(table) != 1 or "chemistry_name" not in table:
        raise ValueError(f"{capture_table}: expected one capture row with a chemistry_name column")
    return table["chemistry_name"].iloc[0]


def read_barcodes(path):
    """Barcodes of a barcodes.tsv.gz, one per line."""
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle if line.strip()]


# --- the pass ---------------------------------------------------------------------------------


class _Chunk:
    """Counts of one chunk."""

    def __init__(self, genes, window):
        self.genes = genes
        self.window = window
        self.counts = KeyCounts(len(COUNTS))

    def add(self, view):
        flag = view.flag
        # Unmapped, secondary or supplementary, or another library's read.
        if flag & 0x904 or not view.is_gene_expression:
            return
        record = view.record
        if record.mapping_quality != 255:
            return
        barcode = view.barcode
        if barcode is None or view.extra_flags & 2:
            return
        gene = view.gene
        if gene is None:
            return
        found = self.genes.get(gene)  # None for several genes ("a;b") or one the GTF lacks
        if found is None:
            return
        reverse, kind, starts = found
        if bool(flag & 16) != reverse or view.umi is None:
            return
        row = self.counts.row(barcode)
        row[0] += 1
        exon = view.tag("RE") == "E"
        if exon:
            row[7] += 1
        if kind & LONG:
            row[3] += 1
            if exon:
                row[9] += 1
        if kind & RIBOSOMAL_PROTEIN:
            row[5] += 1
        if view.tso_bases > 0:
            row[1] += 1
            if exon:
                row[8] += 1
            if kind & LONG:
                row[4] += 1
                if exon:
                    row[10] += 1
            junction = record.reference_end if reverse else record.reference_start + 1
            window = self.window
            i = bisect.bisect_left(starts, junction - window)
            if i < len(starts) and starts[i] <= junction + window:
                row[2] += 1
                if kind & RIBOSOMAL_PROTEIN:
                    row[6] += 1

    def result(self):
        return self.counts.result()


class _Skip:
    """A chunk of a capture that is not assessed: no record is examined."""

    def add(self, view):
        pass

    def result(self):
        return [], np.zeros((0, len(COUNTS)), dtype=np.int64)


class Accumulator(_Base):
    tables = (DROPLETS, CAPTURES)

    def __init__(self, settings, inputs, layout):
        super().__init__({**DEFAULTS, **(settings or {})}, inputs, layout)
        if self.settings.get("population_tables"):
            self.tables = (DROPLETS, CAPTURES, POPULATIONS)
        self.long_gene_bases = int(self.settings["long_gene_bases"])
        self.window = int(self.settings["start_window"])
        self.quantile = float(self.settings["deep_cell_quantile"])
        self.chemistry = chemistry_name(self.inputs["captures"]) if layout.bams else ""
        self.three_prime = self.chemistry.startswith(THREE_PRIME_PREFIX)
        # The annotation is read once, here in the main process, and shared with every chunk's
        # process by the fork.
        self.genes = (
            load_annotation(
                self.inputs["reference"], self.long_gene_bases,
                self.settings["ribosomal_protein_pattern"],
            )
            if self.three_prime and layout.bams
            else {}
        )

    def start_chunk(self, chunk):
        return _Chunk(self.genes, self.window) if self.three_prime else _Skip()

    def empty(self):
        return MergedCounts(len(COUNTS))

    def merge(self, merged, result):
        return merged.add(result)

    def status(self, context):
        if context.status != STATUS_ASSESSED:
            return context.status
        return STATUS_ASSESSED if self.three_prime else STATUS_PRECONDITION_NOT_MET

    def write(self, merged, context, paths, dictionary):
        status = self.status(context)
        counts = pd.DataFrame(
            merged.array(), index=pd.Index(merged.keys(), dtype=object), columns=COUNTS
        )
        cells = read_barcodes(self.inputs["cell_barcodes"]) if status == STATUS_ASSESSED else []
        write_table(droplet_frame(counts, context, status, dictionary), paths[DROPLETS], DROPLETS, dictionary)
        row = capture_row(counts, context, status, cells, self.quantile, self.genes)
        frame = pd.DataFrame(
            [[row.get(c.column) for c in dictionary[CAPTURES]]],
            columns=[c.column for c in dictionary[CAPTURES]], dtype=object,
        )
        write_table(frame, paths[CAPTURES], CAPTURES, dictionary)
        if POPULATIONS in self.tables:
            frame = population_frame(merged, context, status, dictionary)
            write_table(frame, paths[POPULATIONS], POPULATIONS, dictionary)


def _share(numerator, denominator):
    numerator = np.asarray(numerator, dtype=np.float64)
    denominator = np.asarray(denominator, dtype=np.float64)
    out = np.full(numerator.shape, np.nan)
    has = denominator > 0
    out[has] = numerator[has] / denominator[has]
    return out


def droplet_frame(counts, context, status, dictionary):
    """One row per barcode of context.floor_barcodes when the capture is assessed, else none."""
    columns = [c.column for c in dictionary[DROPLETS]]
    barcodes = list(context.floor_barcodes)
    if status != STATUS_ASSESSED or not barcodes:
        return pd.DataFrame(columns=columns, dtype=object)
    values = counts.reindex(barcodes, fill_value=0)
    df = pd.DataFrame({"capture_id": context.capture_id, "barcode": barcodes})
    for column in COUNTS:
        df[column] = values[column].to_numpy(dtype=np.int64)
    on_gene = df["n_bam_reads_on_gene"].to_numpy()
    tso = df["n_bam_reads_on_gene_tso"].to_numpy()
    at_start = df["n_bam_reads_on_gene_tso_at_start"].to_numpy()
    df["share_bam_reads_on_gene_tso"] = _share(tso, on_gene)
    df["share_bam_reads_on_gene_tso_at_start"] = _share(at_start, on_gene)
    df["share_bam_reads_on_gene_tso_internal"] = _share(tso - at_start, on_gene)
    df["share_bam_reads_on_long_gene_tso"] = _share(
        df["n_bam_reads_on_long_gene_tso"], df["n_bam_reads_on_long_gene"]
    )
    df["share_bam_reads_on_gene_tso_exon"] = _share(
        df["n_bam_reads_on_gene_tso_exon"], df["n_bam_reads_on_gene_exon"]
    )
    df["share_bam_reads_on_long_gene_tso_exon"] = _share(
        df["n_bam_reads_on_long_gene_tso_exon"], df["n_bam_reads_on_long_gene_exon"]
    )
    df["short_cdna_status"] = np.where(on_gene > 0, STATUS_ASSESSED, STATUS_NO_COVERAGE)
    return df[columns]


def deep_cell_floor(cell_reads, quantile):
    """The reads a cell needs to be deep: the given quantile of the cells' reads, taken as an
    observed value (the lower one between two), so a whole number of reads."""
    if not len(cell_reads):
        return None
    return int(np.quantile(np.asarray(cell_reads, dtype=np.int64), quantile, method="lower"))


def capture_row(counts, context, status, cells, quantile, genes):
    """The capture's row: deep and shallow cells, the pooled counts and shares, the index."""
    row = {"capture_id": context.capture_id, "short_cdna_capture_status": status}
    if status != STATUS_ASSESSED:
        return row
    cells = pd.Index(sorted(set(cells)), dtype=object)
    reads = context.barcode_reads.reindex(cells, fill_value=0).to_numpy(dtype=np.int64)
    floor = deep_cell_floor(reads, quantile)
    deep = cells[reads >= floor] if floor is not None else cells[:0]
    shallow = cells.difference(deep)
    pooled_deep = counts.reindex(deep, fill_value=0).sum(axis=0)
    pooled_shallow = counts.reindex(shallow, fill_value=0).sum(axis=0)
    row.update(
        {
            "n_short_cdna_ribosomal_protein_genes": sum(1 for g in genes.values() if g[1] & RIBOSOMAL_PROTEIN),
            "n_short_cdna_long_genes": sum(1 for g in genes.values() if g[1] & LONG),
            "n_short_cdna_deep_cells": len(deep),
            "n_short_cdna_shallow_cells": len(shallow),
            "n_bam_reads_deep_cell_floor": floor,
        }
    )
    for column in COUNTS:
        row["n_deep_cells_" + column[2:]] = int(pooled_deep[column])
    for column in ("n_bam_reads_on_long_gene", "n_bam_reads_on_long_gene_tso"):
        row["n_shallow_cells_" + column[2:]] = int(pooled_shallow[column])

    def share(numerator, denominator):
        return numerator / denominator if denominator else None

    d = pooled_deep
    row["share_deep_cells_bam_reads_on_gene_tso"] = share(d["n_bam_reads_on_gene_tso"], d["n_bam_reads_on_gene"])
    row["share_deep_cells_bam_reads_on_gene_tso_at_start"] = share(
        d["n_bam_reads_on_gene_tso_at_start"], d["n_bam_reads_on_gene"]
    )
    row["share_deep_cells_bam_reads_on_long_gene_tso"] = share(
        d["n_bam_reads_on_long_gene_tso"], d["n_bam_reads_on_long_gene"]
    )
    row["share_deep_cells_ribosomal_protein_tso_at_start"] = share(
        d["n_bam_reads_on_ribosomal_protein_gene_tso_at_start"], d["n_bam_reads_on_ribosomal_protein_gene"]
    )
    row["share_shallow_cells_bam_reads_on_long_gene_tso"] = share(
        pooled_shallow["n_bam_reads_on_long_gene_tso"], pooled_shallow["n_bam_reads_on_long_gene"]
    )
    return row


def population_frame(merged, context, status, dictionary):
    """One row per barcode population: the counts summed over its barcodes and the shares pooled.
    no_corrected_barcode is not_assessed, since a counted read carries a CB tag."""
    columns = [c.column for c in dictionary[POPULATIONS]]
    sums = None
    if status == STATUS_ASSESSED and context.populations is not None:
        sums = context.populations.sum_by_population(
            merged.keys(), merged.array(), np.zeros(len(COUNTS), dtype=np.int64)
        )
    rows = []
    for population in qc_bam_populations.POPULATIONS:
        row = {"capture_id": context.capture_id, "barcode_population": population}
        state = qc_bam_populations.population_status(context, population) if status == STATUS_ASSESSED else status
        if state == STATUS_ASSESSED and population == qc_bam_populations.NO_BARCODE:
            state = STATUS_NOT_ASSESSED
        if state == STATUS_ASSESSED:
            pooled = dict(zip(COUNTS, (int(v) for v in sums[population])))
            on_gene = pooled["n_bam_reads_on_gene"]
            state = STATUS_ASSESSED if on_gene else STATUS_NO_COVERAGE
            for column, value in pooled.items():
                row["n_population_" + column[2:]] = value

            def share(numerator, denominator):
                return numerator / denominator if denominator else None

            row["share_population_bam_reads_on_gene_tso"] = share(pooled["n_bam_reads_on_gene_tso"], on_gene)
            row["share_population_bam_reads_on_gene_tso_at_start"] = share(
                pooled["n_bam_reads_on_gene_tso_at_start"], on_gene
            )
            row["share_population_bam_reads_on_gene_tso_internal"] = share(
                pooled["n_bam_reads_on_gene_tso"] - pooled["n_bam_reads_on_gene_tso_at_start"], on_gene
            )
            row["share_population_bam_reads_on_long_gene_tso"] = share(
                pooled["n_bam_reads_on_long_gene_tso"], pooled["n_bam_reads_on_long_gene"]
            )
            row["share_population_bam_reads_on_gene_tso_exon"] = share(
                pooled["n_bam_reads_on_gene_tso_exon"], pooled["n_bam_reads_on_gene_exon"]
            )
            row["share_population_bam_reads_on_long_gene_tso_exon"] = share(
                pooled["n_bam_reads_on_long_gene_tso_exon"], pooled["n_bam_reads_on_long_gene_exon"]
            )
        row["short_cdna_population_status"] = state
        rows.append(row)
    return pd.DataFrame([[r.get(c) for c in columns] for r in rows], columns=columns, dtype=object)
