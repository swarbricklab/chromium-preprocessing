"""BAM-pass accumulator: how each barcode's reads split over the flow cells a capture was sequenced on.

The flow cell of a read is that of its read group: Cell Ranger writes one read group per library and
FASTQ file, <sample>:<library>:<GEM group>:<flow cell>:<lane>, so the flow cell is the one Cell Ranger
named for the read's FASTQ file, not one read from the read's own name.

Writes two tables:
  - flowcells.preprocessing.run_split.tsv: one row per flow cell and library type of the BAM headers,
    with the records and reads read, reads with a barcode (Gene Expression only) and mapped reads, and
    for Gene Expression the reads confidently mapped to the transcriptome (xf bit 1), with and without
    a barcode, and the flow cell's share of the capture's confidently mapped reads with a barcode: the
    capture's own split, which each barcode's split is compared with. run_split_status says whether
    the split was assessed: precondition_not_met when the capture's Gene Expression read groups name
    one flow cell, not_assessed on another library's rows (Cell Ranger does not align them).
  - droplets.preprocessing.run_split.tsv.gz: when the Gene Expression read groups name two flow cells
    or more, one row per barcode at or above the pass's floor of Gene Expression reads and per Gene
    Expression flow cell, zeros included: the barcode's confidently mapped reads from that flow cell,
    over every flow cell, and the share. A capture on one flow cell gets no row.

Every count is over reads (records not flagged secondary or supplementary). A cell of another library
that reached one run only would draw all its reads from that run; a cell filtered out of one run's
reads would draw none from it. The split shows such a cell only once it has enough reads to differ
from the capture's own split; foreign reads spread thinly over many barcodes do not show.
"""

import numpy as np
import pandas as pd

from qc_bam_pass import Accumulator as _Base
from qc_bam_pass import KeyCounts, MergedCounts
from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_NOT_ASSESSED,
    STATUS_PRECONDITION_NOT_MET,
    write_table,
)

DROPLETS = "droplets.preprocessing.run_split"
FLOWCELLS = "flowcells.preprocessing.run_split"
# Counts per (flow cell, library type), in this order.
FLOWCELL_COUNTS = (
    "n_flowcell_records",
    "n_flowcell_reads",
    "n_flowcell_reads_with_barcode",
    "n_flowcell_reads_mapped",
    "n_flowcell_reads_confidently_mapped",
    "n_flowcell_reads_confidently_mapped_with_barcode",
)
CONFIDENTLY_MAPPED = 1  # xf bit: the read is confidently mapped to the transcriptome


class _Chunk:
    """Counts of one chunk: per (flow cell, library type), and per barcode a count for each Gene
    Expression flow cell. A read group's row and flow-cell column are looked up once per chunk."""

    def __init__(self, layout, split, flowcell_columns, constant_key):
        self.layout = layout
        self.split = split  # whether the Gene Expression reads name two flow cells or more
        self.flowcell_columns = flowcell_columns  # Gene Expression flow cell -> column
        self.flowcells = KeyCounts(len(FLOWCELL_COUNTS))
        self.barcodes = KeyCounts(len(flowcell_columns))
        # One flow cell and one library for every read group: no read group need be decoded.
        self.constant = (self.flowcells.row(constant_key), 0) if constant_key else None
        self.groups = {}  # read group ID -> (flow-cell row, column of the barcode counts)

    def _group(self, group):
        read_group = self.layout.read_groups.get(group)
        if read_group is None or not read_group.flowcell or not read_group.library_type:
            found = (None, None)  # a read group the header does not describe
        else:
            row = self.flowcells.row((read_group.flowcell, read_group.library_type))
            found = (row, self.flowcell_columns.get(read_group.flowcell))
        self.groups[group] = found
        return found

    def add(self, view):
        found = self.constant
        if found is None:
            group = view.read_group
            found = self.groups.get(group) or self._group(group)
        row, column = found
        if row is None:
            return
        row[0] += 1
        if not view.is_read:
            return
        row[1] += 1
        if not view.is_gene_expression:
            return
        barcode = view.barcode
        if barcode is not None:
            row[2] += 1
        if view.flag & 4:
            return
        row[3] += 1
        if not self.split or not view.extra_flags & CONFIDENTLY_MAPPED:
            return
        row[4] += 1
        if barcode is not None:
            row[5] += 1
            self.barcodes.row(barcode)[column] += 1

    def result(self):
        return self.flowcells.result(), self.barcodes.result()


class Accumulator(_Base):
    tables = (FLOWCELLS, DROPLETS)

    def __init__(self, settings, inputs, layout):
        super().__init__(settings, inputs, layout)
        groups = layout.read_groups.values()
        # Every read group needs a flow cell and a library type, or the table has no rows.
        self.complete = all(rg.flowcell and rg.library_type for rg in groups)
        self.flowcells = layout.gene_expression_flowcells
        self.split = self.complete and len(self.flowcells) >= 2
        self.flowcell_columns = {f: i for i, f in enumerate(self.flowcells)}
        keys = {(rg.flowcell, rg.library_type) for rg in groups}
        self.constant_key = (
            next(iter(keys)) if self.complete and len(keys) == 1 and layout.all_gene_expression else None
        )

    def start_chunk(self, chunk):
        return _Chunk(self.layout, self.split, self.flowcell_columns, self.constant_key)

    def empty(self):
        return MergedCounts(len(FLOWCELL_COUNTS)), MergedCounts(max(1, len(self.flowcells)))

    def merge(self, merged, result):
        merged[0].add(result[0])
        merged[1].add(result[1])
        return merged

    def write(self, merged, context, paths, dictionary):
        flowcells, barcodes = merged
        write_table(self.flowcell_frame(flowcells, context, dictionary), paths[FLOWCELLS], FLOWCELLS, dictionary)
        write_table(self.droplet_frame(barcodes, context, dictionary), paths[DROPLETS], DROPLETS, dictionary)

    def flowcell_frame(self, merged, context, dictionary):
        columns = [c.column for c in dictionary[FLOWCELLS]]
        keys = sorted(
            {(rg.flowcell, rg.library_type or "") for rg in self.layout.read_groups.values() if rg.flowcell}
        )
        if not keys or not self.complete:
            return pd.DataFrame(columns=columns, dtype=object)
        counts = pd.DataFrame(
            merged.array(), index=pd.MultiIndex.from_tuples(merged.keys(), names=["f", "l"])
            if merged.keys() else pd.MultiIndex.from_tuples([], names=["f", "l"]),
            columns=FLOWCELL_COUNTS,
        ).reindex(pd.MultiIndex.from_tuples(keys, names=["f", "l"]), fill_value=0)
        df = pd.DataFrame(
            {
                "capture_id": context.capture_id,
                "flowcell_id": [k[0] for k in keys],
                "library_type": [k[1] for k in keys],
            }
        )
        for column in FLOWCELL_COUNTS:
            df[column] = counts[column].to_numpy(dtype=np.int64)
        gex = (df["library_type"] == GENE_EXPRESSION).to_numpy()
        total = int(df.loc[gex, "n_flowcell_reads_confidently_mapped_with_barcode"].sum())
        df["share_capture_reads_confidently_mapped_from_flowcell"] = (
            df["n_flowcell_reads_confidently_mapped_with_barcode"] / total if total else np.nan
        )
        status = STATUS_ASSESSED if self.split else STATUS_PRECONDITION_NOT_MET
        df["run_split_status"] = np.where(gex, status, STATUS_NOT_ASSESSED)
        df = df.astype({c: object for c in FLOWCELL_COUNTS[2:]} | {"share_capture_reads_confidently_mapped_from_flowcell": object})
        df.loc[~gex, "n_flowcell_reads_with_barcode"] = None
        empty = ~gex | (not self.split)
        for column in ("n_flowcell_reads_confidently_mapped", "n_flowcell_reads_confidently_mapped_with_barcode",
                       "share_capture_reads_confidently_mapped_from_flowcell"):
            df.loc[empty, column] = None
        df.loc[~gex, "n_flowcell_reads_mapped"] = None
        return df[columns]

    def droplet_frame(self, merged, context, dictionary):
        """One row per barcode of the floor and Gene Expression flow cell, zeros included."""
        columns = [c.column for c in dictionary[DROPLETS]]
        barcodes = list(context.floor_barcodes)
        if not self.split or not barcodes:
            return pd.DataFrame(columns=columns, dtype=object)
        n_flowcells = len(self.flowcells)
        counts = (
            pd.DataFrame(merged.array(), index=pd.Index(merged.keys(), dtype=object))
            .reindex(barcodes, fill_value=0)
            .to_numpy(dtype=np.int64)
        )
        on = counts.ravel()  # barcode by barcode, flow cells in sorted order
        total = np.repeat(counts.sum(axis=1), n_flowcells)
        df = pd.DataFrame(
            {
                "capture_id": context.capture_id,
                "barcode": np.repeat(np.array(barcodes, dtype=object), n_flowcells),
                "flowcell_id": np.tile(np.array(self.flowcells, dtype=object), len(barcodes)),
                "n_bam_reads_confidently_mapped_on_flowcell": on,
                "n_bam_reads_confidently_mapped": total,
                "share_bam_reads_confidently_mapped_from_flowcell": np.where(
                    total > 0, on / np.maximum(total, 1), np.nan
                ),
            }
        )
        return df[columns]
