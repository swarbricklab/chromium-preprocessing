"""BAM-pass accumulator: reads per flow-cell lane, and how each barcode's reads spread over the lanes.

The lane of a read is the one in the read's own name, which Cell Ranger keeps from the FASTQ file:
Illumina names a read <instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>. The read group's flow cell
and lane are not used for this: Cell Ranger names them from the first read of a FASTQ file, so a file
that holds the reads of several lanes (files merged, or written by another tool) has one read group
and several lanes. The library type of a read is that of its read group.

Writes three tables:
  - lanes.preprocessing.tsv: one row per flow cell, lane and library type: reads, and for Gene
    Expression the reads with a CB tag, the reads confidently mapped to a feature (mapped, xf bit 1),
    those of them with a CB tag and their share of the capture's (the lane shares a barcode is read
    against); and on every row the reads whose read group names another flow cell or lane.
  - captures.preprocessing.lanes.tsv: one row per capture: whether the split was assessed, the Gene
    Expression flow-cell lanes and flow cells the read names give, the Gene Expression reads whose
    name gives no lane, and those whose read group names another flow cell or lane.
  - droplets.preprocessing.lanes.tsv.gz: when the Gene Expression read names give two flow-cell lanes
    or more, one row per barcode at or above the pass's floor of Gene Expression reads: its confidently
    mapped reads with a CB tag (and a lane in the name), the lanes that hold at least one, the leading
    lane (the most reads; on a tie the lowest flow cell, then the lowest lane) and its reads there. A
    barcode's count on every lane is not kept. A capture on one lane gets no row.

Every count is over reads (records not flagged secondary or supplementary).
"""

import numpy as np
import pandas as pd

from qc_bam_pass import Accumulator as _Base
from qc_bam_pass import KeyCounts, MergedCounts
from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_NO_COVERAGE,
    STATUS_NOT_ASSESSED,
    STATUS_PRECONDITION_NOT_MET,
    write_table,
)

LANES = "lanes.preprocessing"
CAPTURES = "captures.preprocessing.lanes"
DROPLETS = "droplets.preprocessing.lanes"
# Counts per (flow cell, lane, library type), in this order.
LANE_COUNTS = (
    "n_lane_reads",
    "n_lane_reads_with_barcode",
    "n_lane_reads_confidently_mapped",
    "n_lane_reads_confidently_mapped_with_barcode",
    "n_lane_reads_read_group_differs",
)
CONFIDENTLY_MAPPED = 1  # xf bit: the read is confidently mapped to the transcriptome


def name_lane(name):
    """(flow cell, lane) from an Illumina read name <instrument>:<run>:<flow cell>:<lane>:<tile>:<x>:<y>,
    or None when the name has fewer fields or a lane that is not a number."""
    fields = name.split(":")
    if len(fields) < 7 or not fields[-4].isdigit():
        return None
    return fields[-5], fields[-4]


def lane_order(lane):
    """Sort key of a (flow cell, lane): the flow cell in C order, then the lane as a number."""
    flowcell, number = lane
    return (flowcell.encode(), int(number))


class _Chunk:
    """Counts of one chunk: per (flow cell, lane, library type), per barcode a count for each lane of
    the chunk, and the reads whose name gives no lane. The lane of a name is parsed once per name
    prefix (<instrument>:<run>:<flow cell>:<lane>) and read group."""

    def __init__(self, layout):
        self.layout = layout
        self.rows = KeyCounts(len(LANE_COUNTS))
        self.lanes = {}  # (flow cell, lane) -> column of the barcode counts
        self.barcodes = {}  # barcode -> [reads per column]
        self.cache = {}  # (read group, name prefix) -> (row, column, is Gene Expression)
        self.no_lane = [0, 0]

    def _entry(self, group, prefix):
        lane = name_lane(prefix + ":0:0:0")
        read_group = self.layout.read_groups.get(group)
        library_type = read_group.library_type if read_group else None
        gex = library_type == GENE_EXPRESSION
        if lane is None or not library_type:
            entry = (None, None, gex)
        else:
            row = self.rows.row(lane + (library_type,))
            differs = (read_group.flowcell, read_group.lane) != lane
            column = self.lanes.setdefault(lane, len(self.lanes)) if gex else None
            entry = (row, column, gex, differs)
        self.cache[(group, prefix)] = entry
        return entry

    def add(self, view):
        if not view.is_read:
            return
        group = view.read_group
        prefix = view.name.rsplit(":", 3)[0]
        entry = self.cache.get((group, prefix)) or self._entry(group, prefix)
        row = entry[0]
        if row is None:
            self.no_lane[0 if entry[2] else 1] += 1
            return
        row[0] += 1
        if entry[3]:
            row[4] += 1
        if not entry[2]:
            return
        barcode = view.barcode
        if barcode is not None:
            row[1] += 1
        if view.flag & 4 or not view.extra_flags & CONFIDENTLY_MAPPED:
            return
        row[2] += 1
        if barcode is None:
            return
        row[3] += 1
        counts = self.barcodes.get(barcode)
        column = entry[1]
        if counts is None:
            counts = self.barcodes[barcode] = [0] * len(self.lanes)
        elif column >= len(counts):
            counts.extend([0] * (len(self.lanes) - len(counts)))
        counts[column] += 1

    def result(self):
        lanes = sorted(self.lanes, key=self.lanes.get)
        keys = list(self.barcodes)
        values = np.zeros((len(keys), len(lanes)), dtype=np.int64)
        for i, counts in enumerate(self.barcodes.values()):
            values[i, : len(counts)] = counts
        return self.rows.result(), (lanes, keys, values), np.array(self.no_lane, dtype=np.int64)


class BarcodeLanes:
    """Per-barcode counts per lane, summed over chunks whose lanes and barcodes differ. The columns
    follow the order lanes arrive in; write() sorts them, so the tables do not depend on it."""

    def __init__(self):
        self.lanes = {}
        self.index = {}
        self.values = np.zeros((0, 0), dtype=np.int64)

    def add(self, result):
        lanes, keys, values = result
        if not len(keys):
            for lane in lanes:
                self.lanes.setdefault(lane, len(self.lanes))
            return self
        columns = np.array([self.lanes.setdefault(lane, len(self.lanes)) for lane in lanes], dtype=np.int64)
        index = self.index
        rows = np.fromiter((index.setdefault(k, len(index)) for k in keys), dtype=np.int64, count=len(keys))
        self._grow(len(index))
        # Keys and lanes are distinct within one result, so an indexed add is exact.
        self.values[np.ix_(rows, columns)] += values
        return self

    def _grow(self, n_rows):
        """Room for n_rows barcodes and every lane seen: rows double, columns follow the lanes."""
        rows_now, columns_now = self.values.shape
        if n_rows <= rows_now and len(self.lanes) <= columns_now:
            return
        rows = max(n_rows, 2 * rows_now) if n_rows > rows_now else rows_now
        grown = np.zeros((rows, max(len(self.lanes), columns_now)), dtype=np.int64)
        grown[:rows_now, :columns_now] = self.values
        self.values = grown

    def table(self):
        """(barcodes, lanes sorted, counts as a barcodes-by-lanes int64 array)."""
        self._grow(len(self.index))
        lanes = sorted(self.lanes, key=lane_order)
        order = [self.lanes[lane] for lane in lanes]
        return list(self.index), lanes, self.values[: len(self.index)][:, order]


class Accumulator(_Base):
    tables = (LANES, CAPTURES, DROPLETS)

    def start_chunk(self, chunk):
        return _Chunk(self.layout)

    def empty(self):
        return MergedCounts(len(LANE_COUNTS)), BarcodeLanes(), np.zeros(2, dtype=np.int64)

    def merge(self, merged, result):
        rows, barcodes, no_lane = merged
        part_rows, part_barcodes, part_no_lane = result
        rows.add(part_rows)
        barcodes.add(part_barcodes)
        return rows, barcodes, no_lane + part_no_lane

    def write(self, merged, context, paths, dictionary):
        rows, barcodes, no_lane = merged
        lanes = lane_frame(rows, context, dictionary)
        gex_lanes = sorted(
            {(f, l) for f, l, t in rows.keys() if t == GENE_EXPRESSION}, key=lane_order
        ) if context.status == STATUS_ASSESSED else []
        status = split_status(context, gex_lanes)
        write_table(lanes, paths[LANES], LANES, dictionary)
        write_table(
            capture_frame(context, status, gex_lanes, lanes, no_lane, dictionary), paths[CAPTURES], CAPTURES, dictionary
        )
        write_table(droplet_frame(barcodes, context, status, dictionary), paths[DROPLETS], DROPLETS, dictionary)


def split_status(context, gex_lanes):
    """assessed when the Gene Expression read names give two flow-cell lanes or more,
    precondition_not_met with one, not_assessed with none (no name gives a lane), or the pass's own
    status when it did not assess the capture."""
    if context.status != STATUS_ASSESSED:
        return context.status
    if not gex_lanes:
        return STATUS_NOT_ASSESSED
    return STATUS_ASSESSED if len(gex_lanes) >= 2 else STATUS_PRECONDITION_NOT_MET


def lane_frame(merged, context, dictionary):
    """One row per flow cell, lane and library type of the read names."""
    columns = [c.column for c in dictionary[LANES]]
    keys = merged.keys()
    if context.status != STATUS_ASSESSED or not keys:
        return pd.DataFrame(columns=columns, dtype=object)
    counts = merged.array()
    gex_total = int(sum(counts[i, 3] for i, k in enumerate(keys) if k[2] == GENE_EXPRESSION))
    rows = []
    for (flowcell, lane, library_type), values in zip(keys, counts):
        gex = library_type == GENE_EXPRESSION
        row = {
            "capture_id": context.capture_id,
            "flowcell_id": flowcell,
            "lane": lane,
            "library_type": library_type,
            "n_lane_reads": int(values[0]),
            "n_lane_reads_read_group_differs": int(values[4]),
            "lane_counts_status": STATUS_ASSESSED if gex else STATUS_NOT_ASSESSED,
        }
        if gex:
            row.update(
                {
                    "n_lane_reads_with_barcode": int(values[1]),
                    "n_lane_reads_confidently_mapped": int(values[2]),
                    "n_lane_reads_confidently_mapped_with_barcode": int(values[3]),
                    "share_capture_reads_confidently_mapped_from_lane": (
                        int(values[3]) / gex_total if gex_total else None
                    ),
                }
            )
        rows.append(row)
    return pd.DataFrame([[r.get(c) for c in columns] for r in rows], columns=columns, dtype=object)


def capture_frame(context, status, gex_lanes, lanes, no_lane, dictionary):
    """The capture's row."""
    columns = [c.column for c in dictionary[CAPTURES]]
    row = {"capture_id": context.capture_id, "lane_split_status": status}
    if context.status == STATUS_ASSESSED:
        gex = lanes[lanes.library_type == GENE_EXPRESSION]
        row.update(
            {
                "n_lane_split_gene_expression_lanes": len(gex_lanes),
                "n_lane_split_gene_expression_flowcells": len({f for f, _ in gex_lanes}),
                "n_lane_split_reads_without_lane": int(no_lane[0]),
                "n_lane_split_reads_read_group_differs": int(gex.n_lane_reads_read_group_differs.astype(int).sum()),
            }
        )
    return pd.DataFrame([[row.get(c) for c in columns]], columns=columns, dtype=object)


def droplet_frame(merged, context, status, dictionary):
    """One row per barcode of the floor, when the capture's split is assessed."""
    columns = [c.column for c in dictionary[DROPLETS]]
    barcodes = list(context.floor_barcodes)
    if status != STATUS_ASSESSED or not barcodes:
        return pd.DataFrame(columns=columns, dtype=object)
    keys, lanes, values = merged.table()
    counts = (
        pd.DataFrame(values, index=pd.Index(keys, dtype=object))
        .reindex(barcodes, fill_value=0)
        .to_numpy(dtype=np.int64)
    )
    total = counts.sum(axis=1)
    # argmax takes the first of equal counts: the lowest lane in the sorted order.
    leading = counts.argmax(axis=1) if counts.shape[1] else np.zeros(len(barcodes), dtype=np.int64)
    if not lanes:
        lanes = [("", "")]
        counts = np.zeros((len(barcodes), 1), dtype=np.int64)
    covered = total > 0
    flowcells = np.array([f for f, _ in lanes], dtype=object)
    numbers = np.array([n for _, n in lanes], dtype=object)
    df = pd.DataFrame(
        {
            "capture_id": context.capture_id,
            "barcode": barcodes,
            "n_lane_split_reads_confidently_mapped": total,
            "n_lane_split_lanes_with_reads": (counts > 0).sum(axis=1),
            "lane_split_leading_flowcell_id": np.where(covered, flowcells[leading], None),
            "lane_split_leading_lane": np.where(covered, numbers[leading], None),
            "n_lane_split_reads_on_leading_lane": np.where(covered, counts[np.arange(len(barcodes)), leading], None),
            "lane_split_leading_status": np.where(covered, STATUS_ASSESSED, STATUS_NO_COVERAGE),
        }
    )
    return df[columns]
