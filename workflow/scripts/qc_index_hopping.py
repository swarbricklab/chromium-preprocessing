"""Write the index-hopping tables of one capture: its molecules that a lane mate also holds.

A molecule is a barcode, a gene and a UMI. Two captures hold different cells, so the same three
values in two libraries sequenced on one flow-cell lane come from a copy (a read that carried the
other library's sample index: index hopping, which copies whole cells into a single-index library),
from a chance repeat, or from an artefact read that many libraries make. This script joins the
capture's Gene Expression molecules with those of every lane mate on all three values and compares
the reads each library gave the molecule. A molecule that a mate holds with more reads is the
likelier copy, and a reversed-UMI null measures chance. The UMI alone repeats by chance (a 12-base
UMI has 16.8 million values), so the barcode is part of the key.

Which captures are joined (params.qc.index-hopping, given as one word: off when its enabled is
false, otherwise the value of its libraries):
  off            none; every capture reads not_assessed.
  single-index   (default) captures whose web summary records no second index read, and captures
                 whose index type the web summary does not settle. A dual-index capture reads
                 not_assessed: a read that took its first index from another library keeps that
                 library's second index, so demultiplexing on both indexes sets it aside.
  all            every capture with a lane mate in the run.

Index type. Cell Ranger's web summary embeds a diagnostics block with the Q30 share of the first
(i1) and the second (i2) index read. With no i2 value the library was read with one index: single.
With an i2 value it was read with two: dual. The block is written once for the capture, so in a
multi run an i2 value can come from another library of the capture, and the Gene Expression
library's index type is left undecided (precondition_not_met). A web summary without the block
reads unavailable_in_source_run. The default setting joins both.

Lane mates are the other captures of the run with a Gene Expression read group on one of the
capture's flow-cell lanes (lane_mates.preprocessing.tsv). The molecule file keeps no lane, so a
shared molecule is joined to every mate on any of the capture's lanes, and the mate it is attributed
to is a candidate source among the mates observed. A library on the lane that is not a capture of
this run is invisible.

The join runs in chunks of the capture's barcodes, so memory follows the chunk size, not the files,
and each mate is read once. It needs both files to list barcodes in sorted order and to store
molecules grouped by barcode, in one GEM group, each molecule once. Cell Ranger 9.0.1's files do,
and the script checks every read and stops otherwise.

The null: a capture molecule counts when a mate holds its barcode and gene with the UMI's bases in
reverse order (computed by reversing the capture's UMIs once per chunk, which pairs the same
molecules as reversing every mate's). A UMI that reads the same backwards (a palindrome) is left out
of the null, since its reversal is itself and a copy would count as chance.

Outputs (written with qc_io.write_table):
  droplets.preprocessing.index_hopping.tsv.gz   one row per barcode at or above the UMI floor
                                                   or called by Cell Ranger that shares a molecule
  captures.preprocessing.index_hopping.tsv      one row for the capture
  capture_pairs.preprocessing.index_hopping.tsv one row per lane mate of the capture

swappedDrops' removal (params.qc.index-hopping.min-frac, given here as min_frac): DropletUtils'
swappedDrops keeps a molecule held by several libraries in the library that gives it the most reads,
when those reads are at least min_frac of the reads summed over every library that holds it
(find_swapped.cpp: double(max_nread) / total_nreads >= minfrac), and removes it from every other
library. From this capture's side it removes three groups that do not overlap: the molecules a mate
holds with more reads, the ties (at a min_frac above 0.5 a tie never reaches it), and the molecules
the capture leads with under min_frac of the summed reads. A molecule no mate holds is kept. The
join keeps each molecule's best mate reads and its mate reads summed over the eligible mates, so the
three groups and their sum are exact for the libraries joined. Per pair the same rule runs on the
two libraries alone, which is what swappedDrops removes from the capture when it is given only them.
"""

import json
import logging
import math

import numpy as np
import pandas as pd

from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_BAM_NOT_PRODUCED,
    STATUS_NO_ELIGIBLE_MATE,
    STATUS_NOT_ASSESSED,
    STATUS_PRECONDITION_NOT_MET,
    STATUS_UNAVAILABLE_IN_SOURCE_RUN,
    read_barcode_list,
    write_table,
)

TABLE_DROPLETS = "droplets.preprocessing.index_hopping"
TABLE_CAPTURE = "captures.preprocessing.index_hopping"
TABLE_PAIRS = "capture_pairs.preprocessing.index_hopping"

SETTINGS = ("off", "single-index", "all")
SINGLE, DUAL = "single", "dual"
LEAD_UNIQUE, LEAD_TIED, LEAD_NONE = "unique", "tied", "no_candidate"
LOWCOUNT_UPPER = 100  # the low-count band is the UMI floor to 99 UMIs
CHUNK_MOLECULES = 1 << 24  # molecules of a file read at a time
# swappedDrops' min.frac and its default; the rule passes params.qc.index-hopping.min-frac.
MIN_FRAC = 0.8


def check_min_frac(min_frac):
    """min_frac as a float, which must lie above 0.5 and at most 1: at 0.5 or under a tie reaches
    it and swappedDrops keeps the tied molecule in one library, so the ties would no longer be part
    of the removal."""
    value = float(min_frac)
    if not 0.5 < value <= 1:
        raise ValueError(f"min_frac is {min_frac!r}; it must lie above 0.5 and at most 1")
    return value


def under_min_frac(own_reads, other_reads, min_frac):
    """Whether a molecule's reads in this library are under min_frac of its reads summed over every
    library that holds it, by swappedDrops' test: not (own / (own + other) >= min_frac), in double
    precision, as find_swapped.cpp computes double(max_nread) / total_nreads. other_reads is the sum
    over the other libraries."""
    own = np.asarray(own_reads, dtype=np.int64)
    total = own + np.asarray(other_reads, dtype=np.int64)
    with np.errstate(divide="ignore", invalid="ignore"):
        share = own.astype(np.float64) / total.astype(np.float64)
    return ~(share >= min_frac)


# --- index type --------------------------------------------------------------------------------


def web_summary_data(text):
    """The data object Cell Ranger embeds in its web summary (`const data = {...}`), or None."""
    start = text.find("const data = ")
    if start < 0:
        return None
    data, _ = json.JSONDecoder().raw_decode(text[start + len("const data = ") :])
    return data


def index_type(web_summary_text, mode):
    """(index_type, index_type_status) from the diagnostics block of a web summary.

    count: dual when the block holds a Q30 share for the second index read (i2), single when it
    holds one for the first (i1) only. multi: single when no library had a second index read; an i2
    value is capture-wide, so it leaves the Gene Expression library's type undecided.
    """
    data = web_summary_data(web_summary_text)
    if data is None:
        return "", STATUS_UNAVAILABLE_IN_SOURCE_RUN
    diagnostics = data.get("diagnostics")
    if diagnostics is None:
        diagnostics = (data.get("summary") or {}).get("diagnostics")
    if not diagnostics or diagnostics.get("i1_bases_with_q30_frac") is None:
        return "", STATUS_UNAVAILABLE_IN_SOURCE_RUN
    if diagnostics.get("i2_bases_with_q30_frac") is None:
        return SINGLE, STATUS_ASSESSED
    if mode == "count":
        return DUAL, STATUS_ASSESSED
    return "", STATUS_PRECONDITION_NOT_MET


# --- lane mates --------------------------------------------------------------------------------


def gene_expression_lanes(lane_mates):
    """{capture_id: set of (flowcell_id, lane)} from the lane-mate table's Gene Expression rows."""
    rows = lane_mates[lane_mates["library_type"] == GENE_EXPRESSION]
    lanes = {}
    for capture, flowcell, lane in zip(rows["capture_id"], rows["flowcell_id"], rows["lane"]):
        lanes.setdefault(capture, set()).add((flowcell, lane))
    return lanes


def mates_of(capture_id, lanes):
    """{mate capture_id: number of the capture's Gene Expression lanes it shares}, in C order."""
    own = lanes.get(capture_id, set())
    shared = {m: len(own & l) for m, l in lanes.items() if m != capture_id and own & l}
    return dict(sorted(shared.items(), key=lambda kv: kv[0].encode("utf-8")))


# --- molecule files ----------------------------------------------------------------------------


def reverse_umi(umi, length):
    """Each 2-bit-encoded UMI with its bases in reverse order."""
    umi = umi.astype(np.uint64, copy=False)
    out = np.zeros_like(umi)
    three = np.uint64(3)
    for i in range(length):
        out |= ((umi >> np.uint64(2 * i)) & three) << np.uint64(2 * (length - 1 - i))
    return out


class MoleculeFile:
    """A 10x molecule_info.h5, read in slices. Barcodes are kept as fixed-width byte strings."""

    def __init__(self, path):
        import h5py

        self.path = path
        self.handle = h5py.File(path, "r")
        h = self.handle
        raw = h["barcodes"][:]
        width = max(1, int(np.char.str_len(raw).max())) if raw.size else 1
        self.barcodes = raw.astype(f"S{width}")
        del raw
        if self.barcodes.size > 1 and not bool(np.all(self.barcodes[1:] > self.barcodes[:-1])):
            raise ValueError(f"{path}: the barcodes are not in sorted order")
        self.gene_ids = np.char.decode(h["features/id"][:], "utf-8")
        self.is_gex = np.char.decode(h["features/feature_type"][:], "utf-8") == GENE_EXPRESSION
        metrics = json.loads(h["metrics_json"][()])
        self.umi_length = int(metrics["chemistry_umi"][0]["length"])
        self.n_molecules = int(h["barcode_idx"].shape[0])
        self.gem_groups = set()
        self._last_stop = None
        self._last_barcode = None

    def first_molecule_at(self, barcode):
        """Index of the first molecule whose barcode index is at least `barcode` (binary search on
        the stored order, which never falls)."""
        dataset = self.handle["barcode_idx"]
        lo, hi = 0, self.n_molecules
        while lo < hi:
            mid = (lo + hi) // 2
            if int(dataset[mid]) < barcode:
                lo = mid + 1
            else:
                hi = mid
        return lo

    def read(self, start, stop):
        """barcode index, feature index, UMI and reads of molecules start to stop, in file order.

        Checks that the molecules share one GEM group with every molecule read before, and that
        their barcode index never falls, within the slice and from the end of the previous read when
        this one starts where that one stopped (the join reads each file in consecutive slices, so
        the whole file is checked)."""
        h = self.handle
        groups = h["gem_group"][start:stop]
        if groups.size:
            self.gem_groups.update({int(groups.min()), int(groups.max())})
        if len(self.gem_groups) > 1:
            raise ValueError(f"{self.path}: more than one GEM group; one per capture is expected")
        barcode = h["barcode_idx"][start:stop].astype(np.int64)
        falls = barcode.size > 1 and not bool(np.all(barcode[1:] >= barcode[:-1]))
        if barcode.size and start == self._last_stop and barcode[0] < self._last_barcode:
            falls = True
        if falls:
            raise ValueError(f"{self.path}: molecules are not grouped by barcode")
        if barcode.size:
            self._last_stop, self._last_barcode = stop, int(barcode[-1])
        return (
            barcode,
            h["feature_idx"][start:stop].astype(np.int64),
            h["umi"][start:stop].astype(np.uint64),
            h["count"][start:stop].astype(np.uint32),
        )

    def close(self):
        self.handle.close()


def _bits(n):
    return max(1, int(math.ceil(math.log2(max(n, 2)))))


class KeyLayout:
    """A molecule key packed in 64 bits: barcode (within a chunk), gene, UMI."""

    def __init__(self, n_barcodes, n_genes, umi_length):
        self.umi_bits = 2 * umi_length
        self.gene_bits = _bits(n_genes)
        self.barcode_bits = _bits(n_barcodes)
        if self.umi_bits + self.gene_bits + self.barcode_bits > 63:
            raise ValueError("a molecule key does not fit in 64 bits")

    def pack(self, barcode, gene, umi):
        return (
            (barcode.astype(np.uint64) << np.uint64(self.gene_bits + self.umi_bits))
            | (gene.astype(np.uint64) << np.uint64(self.umi_bits))
            | umi.astype(np.uint64)
        )


class Mate:
    """One lane mate's molecule file, mapped onto the capture's barcodes and genes."""

    def __init__(self, capture_id, path, target):
        self.capture_id = capture_id
        self.file = MoleculeFile(path)
        f = self.file
        self.eligible = f.umi_length == target.umi_length
        position = np.searchsorted(target.barcodes, f.barcodes)
        inside = position < target.barcodes.size
        found = np.zeros(f.barcodes.size, dtype=bool)
        found[inside] = target.barcodes[position[inside]] == f.barcodes[inside]
        self.barcode_map = np.where(found, position, -1).astype(np.int32)
        gene_index = {g: i for i, g in enumerate(target.gex_gene_ids)}
        self.gene_map = np.array(
            [gene_index.get(g, -1) if is_gex else -1 for g, is_gex in zip(f.gene_ids, f.is_gex)],
            dtype=np.int64,
        )
        self.is_gex = f.is_gex
        self.n_gex_molecules = 0
        self.ranges = None

    def set_chunks(self, boundary_sequences):
        """Molecule ranges of this file that hold the barcodes of each of the capture's chunks."""
        barcode_starts = (
            [0]
            + [int(np.searchsorted(self.file.barcodes, s)) for s in boundary_sequences]
            + [self.file.barcodes.size]
        )
        starts = [self.file.first_molecule_at(b) for b in barcode_starts[:-1]] + [
            self.file.n_molecules
        ]
        starts[0] = 0
        if any(b < a for a, b in zip(starts[:-1], starts[1:])):
            raise ValueError(f"{self.file.path}: molecules are not grouped by barcode")
        self.ranges = list(zip(starts[:-1], starts[1:]))
        del self.file.barcodes


class Target:
    """The capture's own molecule file and its gene axis."""

    def __init__(self, path):
        self.file = MoleculeFile(path)
        f = self.file
        self.barcodes = f.barcodes
        self.umi_length = f.umi_length
        self.gex_gene_ids = f.gene_ids[f.is_gex]
        self.gene_map = np.full(f.gene_ids.size, -1, dtype=np.int64)
        self.gene_map[f.is_gex] = np.arange(int(f.is_gex.sum()))
        self.layout = None

    def chunk_barcodes(self, chunk_molecules):
        """Barcode index boundaries that split the molecules into chunks of about chunk_molecules,
        each starting at a barcode's first molecule."""
        f = self.file
        n_chunks = max(1, int(math.ceil(f.n_molecules / chunk_molecules)))
        dataset = f.handle["barcode_idx"]
        cuts = {int(dataset[(i * f.n_molecules) // n_chunks]) for i in range(1, n_chunks)}
        bounds = [0] + sorted(b for b in cuts if 0 < b < self.barcodes.size) + [self.barcodes.size]
        return bounds


# --- the join ----------------------------------------------------------------------------------


class Join:
    """Per-barcode and per-mate counts of the capture's molecules that its mates also hold."""

    def __init__(self, target, mates, chunk_molecules=CHUNK_MOLECULES, min_frac=MIN_FRAC):
        self.target = target
        self.mates = mates
        self.chunk_molecules = chunk_molecules
        self.min_frac = check_min_frac(min_frac)
        # Molecules the capture leads (every mate gives fewer reads) with under min_frac of the
        # reads summed over the capture and every mate: swappedDrops' third group.
        self.n_mate_fewer_under = np.zeros(target.barcodes.size, dtype=np.int64)
        n = target.barcodes.size
        self.n_molecules = np.zeros(n, dtype=np.int64)
        self.n_shared = np.zeros(n, dtype=np.int64)
        self.n_mate_more = np.zeros(n, dtype=np.int64)
        self.n_mate_equal = np.zeros(n, dtype=np.int64)
        self.n_mate_fewer = np.zeros(n, dtype=np.int64)
        self.n_null = np.zeros(n, dtype=np.int64)
        self.n_candidates = np.zeros(n, dtype=np.int64)
        self.lead_count = np.zeros(n, dtype=np.int64)
        self.lead_mate = np.full(n, -1, dtype=np.int64)
        self.lead_tied = np.zeros(n, dtype=bool)
        self.pair = {
            m.capture_id: dict(shared=0, mate_more=0, equal=0, capture_more=0, null=0)
            for m in mates
        }
        for counts in self.pair.values():
            counts["capture_more_under"] = 0

    def run(self):
        target, mates = self.target, self.mates
        bounds = target.chunk_barcodes(self.chunk_molecules)
        widest = max(b - a for a, b in zip(bounds[:-1], bounds[1:]))
        target.layout = KeyLayout(widest, target.gex_gene_ids.size, target.umi_length)
        starts = [target.file.first_molecule_at(b) for b in bounds[:-1]] + [target.file.n_molecules]
        if any(b < a for a, b in zip(starts[:-1], starts[1:])):
            raise ValueError(f"{target.file.path}: molecules are not grouped by barcode")
        for m in mates:
            m.set_chunks([target.barcodes[b] for b in bounds[1:-1]])
        for i, (b_lo, b_hi) in enumerate(zip(bounds[:-1], bounds[1:])):
            self._chunk(b_lo, b_hi, starts[i], starts[i + 1], [m.ranges[i] for m in mates])
            logging.info("chunk %d of %d: barcodes %d to %d", i + 1, len(bounds) - 1, b_lo, b_hi)

    def _chunk(self, b_lo, b_hi, m_lo, m_hi, mate_ranges):
        target, layout = self.target, self.target.layout
        n_bc = b_hi - b_lo
        barcode, feature, umi, reads = target.file.read(m_lo, m_hi)
        gene = target.gene_map[feature]
        keep = gene >= 0
        local = (barcode[keep] - b_lo).astype(np.int64)
        keys = layout.pack(local, gene[keep], umi[keep])
        reads = reads[keep]
        del barcode, feature, umi, gene, keep
        if keys.size > 1 and not bool(np.all(keys[1:] > keys[:-1])):
            order = np.argsort(keys, kind="stable")
            keys, local, reads = keys[order], local[order], reads[order]
            del order
            if not bool(np.all(keys[1:] > keys[:-1])):
                raise ValueError(f"{target.file.path}: a molecule is listed twice")
        # The null: the capture's keys with the UMI read backwards. A mate molecule that
        # matches one holds the capture's barcode and gene with the reversed UMI, which is the same
        # as reversing the mate's UMI. Palindromic UMIs are left out: their reversal is themselves.
        umi_mask = np.uint64((1 << layout.umi_bits) - 1)
        own_umi = keys & umi_mask
        reversed_umi = reverse_umi(own_umi, target.umi_length)
        not_palindrome = np.flatnonzero(reversed_umi != own_umi)
        null_keys = (keys[not_palindrome] & ~umi_mask) | reversed_umi[not_palindrome]
        del own_umi, reversed_umi
        order = np.argsort(null_keys, kind="stable")
        null_keys, null_position = null_keys[order], not_palindrome[order]
        del order, not_palindrome
        best_mate_reads = np.zeros(keys.size, dtype=np.uint32)
        summed_mate_reads = np.zeros(keys.size, dtype=np.int64)
        null_hit = np.zeros(keys.size, dtype=bool)
        lead_count = np.zeros(n_bc, dtype=np.int64)
        lead_mate = np.full(n_bc, -1, dtype=np.int64)
        lead_tied = np.zeros(n_bc, dtype=bool)
        n_candidates = np.zeros(n_bc, dtype=np.int64)
        for index, (mate, (start, stop)) in enumerate(zip(self.mates, mate_ranges)):
            more_per_barcode = np.zeros(n_bc, dtype=np.int64)
            counts = self.pair[mate.capture_id]
            for s in range(start, stop, self.chunk_molecules):
                e = min(stop, s + self.chunk_molecules)
                m_barcode, m_feature, m_umi, m_reads = mate.file.read(s, e)
                mate.n_gex_molecules += int(mate.is_gex[m_feature].sum())
                if not mate.eligible:
                    continue
                x_barcode = mate.barcode_map[m_barcode]
                m_gene = mate.gene_map[m_feature]
                ok = (x_barcode >= 0) & (m_gene >= 0)
                if not ok.any():
                    continue
                m_local = x_barcode[ok].astype(np.int64) - b_lo
                if m_local.min() < 0 or m_local.max() >= n_bc:
                    # Both barcode lists are sorted, so only a file whose molecules leave barcode
                    # order can put a molecule outside the chunk's barcodes.
                    raise ValueError(f"{mate.file.path}: molecules are not grouped by barcode")
                m_gene, m_umi, m_reads = m_gene[ok], m_umi[ok], m_reads[ok]
                del m_barcode, m_feature, x_barcode, ok
                m_keys = layout.pack(m_local, m_gene, m_umi)
                del m_local, m_gene, m_umi
                # A molecule listed twice in a mate would be counted twice: strictly increasing
                # keys rule it out, and unsorted keys (a multi file) are checked.
                if m_keys.size > 1 and not bool(np.all(m_keys[1:] > m_keys[:-1])):
                    if np.unique(m_keys).size != m_keys.size:
                        raise ValueError(f"{mate.file.path}: a molecule is listed twice")
                hit_x, hit_m = _match(keys, m_keys)
                mate_reads = m_reads[hit_m]
                own_reads = reads[hit_x]
                more = mate_reads > own_reads
                counts["shared"] += int(hit_x.size)
                counts["mate_more"] += int(more.sum())
                counts["equal"] += int((mate_reads == own_reads).sum())
                counts["capture_more"] += int((mate_reads < own_reads).sum())
                # Each mate key is distinct (checked above), so hit_x holds no repeat.
                best_mate_reads[hit_x] = np.maximum(best_mate_reads[hit_x], mate_reads)
                summed_mate_reads[hit_x] += mate_reads.astype(np.int64)
                # The pair alone: the capture leads this mate with under min_frac of their reads.
                led = mate_reads < own_reads
                counts["capture_more_under"] += int(
                    under_min_frac(own_reads[led], mate_reads[led], self.min_frac).sum()
                )
                more_per_barcode += np.bincount(local[hit_x[more]], minlength=n_bc)
                null_index, _ = _match(null_keys, m_keys)
                counts["null"] += int(null_index.size)
                null_hit[null_position[null_index]] = True
            # The leading candidate holds the most of the barcode's molecules with more reads; mates
            # come in C order of capture_id, so a tie keeps the first.
            has = more_per_barcode > 0
            n_candidates += has
            better = more_per_barcode > lead_count
            tie = has & (more_per_barcode == lead_count)
            lead_count[better] = more_per_barcode[better]
            lead_mate[better] = index
            lead_tied[better] = False
            lead_tied[tie] = True
        shared = best_mate_reads > 0
        sl = slice(b_lo, b_hi)
        self.n_molecules[sl] = np.bincount(local, minlength=n_bc)
        self.n_shared[sl] = np.bincount(local[shared], minlength=n_bc)
        self.n_mate_more[sl] = np.bincount(local[best_mate_reads > reads], minlength=n_bc)
        self.n_mate_equal[sl] = np.bincount(
            local[shared & (best_mate_reads == reads)], minlength=n_bc
        )
        self.n_mate_fewer[sl] = np.bincount(
            local[shared & (best_mate_reads < reads)], minlength=n_bc
        )
        self.n_null[sl] = np.bincount(local[null_hit], minlength=n_bc)
        lead = np.flatnonzero(shared & (best_mate_reads < reads))
        lead_under = lead[under_min_frac(reads[lead], summed_mate_reads[lead], self.min_frac)]
        self.n_mate_fewer_under[sl] = np.bincount(local[lead_under], minlength=n_bc)
        del summed_mate_reads, lead, lead_under
        self.n_candidates[sl] = n_candidates
        self.lead_count[sl] = lead_count
        self.lead_mate[sl] = lead_mate
        self.lead_tied[sl] = lead_tied


def _match(sorted_keys, keys):
    """Positions in sorted_keys and in keys of the keys present in both (keys are distinct)."""
    if keys.size == 0 or sorted_keys.size == 0:
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty
    position = np.searchsorted(sorted_keys, keys)
    position[position == sorted_keys.size] = 0
    hit = np.flatnonzero(sorted_keys[position] == keys)
    return position[hit], hit


# --- tables ------------------------------------------------------------------------------------


def _share(numerator, denominator):
    return numerator / denominator if denominator else None


def _cell_index(target, cell_barcodes):
    """Positions of Cell Ranger's cells in the capture's molecule-file barcodes."""
    sequences = np.array(
        [b.rsplit("-", 1)[0] for b in cell_barcodes], dtype=f"S{target.barcodes.dtype.itemsize}"
    )
    position = np.searchsorted(target.barcodes, sequences)
    inside = position < target.barcodes.size
    ok = np.zeros(sequences.size, dtype=bool)
    ok[inside] = target.barcodes[position[inside]] == sequences[inside]
    if not ok.all():
        raise ValueError(
            f"{int((~ok).sum())} Cell Ranger cells are not barcodes of the molecule file"
        )
    return position


def droplet_rows(capture_id, join, is_cell, umi_floor, mate_ids):
    target = join.target
    group = sorted(target.file.gem_groups)[0] if target.file.gem_groups else 1
    rows = (join.n_shared > 0) & ((join.n_molecules >= umi_floor) | is_cell)
    index = np.flatnonzero(rows)
    lead = join.lead_mate[index]
    status = np.where(
        join.n_candidates[index] == 0,
        LEAD_NONE,
        np.where(join.lead_tied[index], LEAD_TIED, LEAD_UNIQUE),
    )
    names = np.array(mate_ids + [""], dtype=object)
    barcodes = np.char.add(np.char.decode(target.barcodes[index], "utf-8"), f"-{group}")
    n_molecules = join.n_molecules[index]
    return pd.DataFrame(
        {
            "capture_id": capture_id,
            "barcode": barcodes,
            "n_molecules_assessed": n_molecules,
            "n_molecules_shared": join.n_shared[index],
            "n_molecules_mate_more_reads": join.n_mate_more[index],
            "n_molecules_mate_equal_reads": join.n_mate_equal[index],
            "n_molecules_mate_fewer_reads": join.n_mate_fewer[index],
            "share_molecules_mate_more_reads": join.n_mate_more[index] / n_molecules,
            "n_candidate_sources": join.n_candidates[index],
            "leading_candidate_capture_id": names[lead],
            "n_molecules_leading_candidate": pd.Series(join.lead_count[index], dtype="Int64").where(
                lead >= 0
            ),
            "leading_candidate_status": status,
            "n_molecules_mate_fewer_reads_under_min_frac": join.n_mate_fewer_under[index],
            "n_molecules_swapped_drops_removed": swapped_drops_removed(join)[index],
        }
    )


def swapped_drops_removed(join):
    """Per barcode, the molecules swappedDrops removes from the capture at the join's min_frac: a
    mate gives more reads, a mate ties, or the capture leads with under min_frac of the summed
    reads. The three groups do not overlap."""
    return join.n_mate_more + join.n_mate_equal + join.n_mate_fewer_under


def swapped_drops_population(join, mask, suffix):
    """The capture row's swappedDrops counts over the barcodes of mask."""
    n = int(join.n_molecules[mask].sum())
    under = int(join.n_mate_fewer_under[mask].sum())
    removed = int(swapped_drops_removed(join)[mask].sum())
    return {
        f"n_molecules_mate_fewer_reads_under_min_frac_{suffix}": under,
        f"n_molecules_swapped_drops_removed_{suffix}": removed,
        f"share_molecules_swapped_drops_removed_{suffix}": _share(removed, n),
    }


def empty_frame(table, columns):
    return pd.DataFrame({c: pd.Series([], dtype=object) for c in columns[table]})


def population(join, mask, suffix, with_null=True):
    """The capture row's counts over the barcodes of mask, with column names ending in suffix."""
    n = int(join.n_molecules[mask].sum())
    shared = int(join.n_shared[mask].sum())
    more = int(join.n_mate_more[mask].sum())
    equal = int(join.n_mate_equal[mask].sum())
    half = int(
        (
            (2 * join.n_mate_more[mask] >= join.n_molecules[mask]) & (join.n_molecules[mask] > 0)
        ).sum()
    )
    row = {
        f"n_molecules_{suffix}": n,
        f"n_molecules_shared_{suffix}": shared,
        f"n_molecules_mate_more_reads_{suffix}": more,
        f"n_molecules_mate_equal_reads_{suffix}": equal,
        f"share_molecules_shared_{suffix}": _share(shared, n),
        f"share_molecules_mate_more_reads_{suffix}": _share(more, n),
        f"n_barcodes_half_mate_more_reads_{suffix}": half,
    }
    if with_null:
        null = int(join.n_null[mask].sum())
        row[f"n_molecules_shared_null_{suffix}"] = null
        row[f"share_molecules_shared_null_{suffix}"] = _share(null, n)
    return row


def main(
    capture_id,
    mode,
    setting,
    create_bam,
    umi_floor,
    web_summary,
    lane_mates_path,
    run_captures,
    molecule_files,
    cell_barcodes,
    out_droplets,
    out_capture,
    out_pairs,
    chunk_molecules=CHUNK_MOLECULES,
    min_frac=MIN_FRAC,
):
    from check_qc_tables import read_dictionary

    if setting not in SETTINGS:
        raise ValueError(f"the index-hopping setting is {setting!r}; expected one of {SETTINGS}")
    min_frac = check_min_frac(min_frac)
    dictionary = read_dictionary()
    columns = {t: [c.column for c in cols] for t, cols in dictionary.items()}
    with open(web_summary, encoding="utf-8") as handle:
        kind, kind_status = index_type(handle.read(), mode)
    lane_mates = pd.read_csv(lane_mates_path, sep="\t", dtype=str, keep_default_na=False)
    lanes = gene_expression_lanes(lane_mates)
    own_lanes = lanes.get(capture_id)
    mates = mates_of(capture_id, lanes) if own_lanes else {}
    if not create_bam:
        lanes_status = STATUS_BAM_NOT_PRODUCED
    elif not own_lanes:
        lanes_status = STATUS_UNAVAILABLE_IN_SOURCE_RUN
    else:
        lanes_status = STATUS_ASSESSED

    if setting == "off" or (setting == "single-index" and kind == DUAL):
        status = STATUS_NOT_ASSESSED
    elif lanes_status != STATUS_ASSESSED:
        status = lanes_status
    elif not mates:
        status = STATUS_NO_ELIGIBLE_MATE
    else:
        status = STATUS_ASSESSED

    row = {c: None for c in columns[TABLE_CAPTURE]}
    row.update(
        capture_id=capture_id,
        index_hopping_setting=setting,
        index_type=kind,
        index_type_status=kind_status,
        mate_lanes_status=lanes_status,
        index_hopping_min_frac=min_frac,
    )
    if lanes_status == STATUS_ASSESSED:
        with_mate = set()
        for mate in mates:
            with_mate |= own_lanes & lanes[mate]
        row.update(
            n_gex_flowcell_lanes=len(own_lanes),
            n_gex_flowcell_lanes_with_mate=len(with_mate),
            n_mates_in_run=len(mates),
        )
    pair_rows = []
    droplets = empty_frame(TABLE_DROPLETS, columns)

    if status == STATUS_ASSESSED:
        paths = dict(zip(run_captures, molecule_files))
        missing = [c for c in [capture_id] + list(mates) if c not in paths]
        if missing:
            raise ValueError(f"no molecule file was given for {missing}")
        target = Target(paths[capture_id])
        mate_files = [Mate(m, paths[m], target) for m in mates]
        eligible = [m for m in mate_files if m.eligible]
        join = Join(target, mate_files, chunk_molecules=chunk_molecules, min_frac=min_frac)
        join.run()
        cells = np.zeros(target.barcodes.size, dtype=bool)
        cells[_cell_index(target, read_barcode_list(cell_barcodes))] = True
        lowcount = ~cells & (join.n_molecules >= umi_floor) & (join.n_molecules < LOWCOUNT_UPPER)
        everything = np.ones(target.barcodes.size, dtype=bool)
        mate_ids = [m.capture_id for m in mate_files]
        if not eligible:
            status = STATUS_NO_ELIGIBLE_MATE
        else:
            droplets = droplet_rows(capture_id, join, cells, umi_floor, mate_ids)
            row.update(
                n_mates_assessed=len(eligible),
                n_barcodes_shared_all=int((join.n_shared > 0).sum()),
                n_barcodes_cells=int(cells.sum()),
                n_barcodes_lowcount=int(lowcount.sum()),
            )
            row.update(population(join, everything, "all"))
            row.update(population(join, cells, "cells"))
            row.update(population(join, lowcount, "lowcount"))
            for mask, suffix in ((everything, "all"), (cells, "cells"), (lowcount, "lowcount")):
                row.update(swapped_drops_population(join, mask, suffix))
        half = (2 * join.n_mate_more >= join.n_molecules) & (join.n_mate_more > 0)
        n_capture = int(join.n_molecules.sum())
        for index, mate in enumerate(mate_files):
            counts = join.pair[mate.capture_id]
            led = (join.lead_mate == index) & (join.n_candidates > 0)
            pair = {
                "capture_id": capture_id,
                "mate_capture_id": mate.capture_id,
                "pair_join_status": (
                    STATUS_ASSESSED if mate.eligible else STATUS_PRECONDITION_NOT_MET
                ),
                "n_shared_gex_flowcell_lanes_pair": mates[mate.capture_id],
                "n_molecules_mate_pair": mate.n_gex_molecules,
            }
            if mate.eligible:
                pair.update(
                    n_molecules_capture_pair=n_capture,
                    n_molecules_shared_pair=counts["shared"],
                    n_molecules_mate_more_reads_pair=counts["mate_more"],
                    n_molecules_equal_reads_pair=counts["equal"],
                    n_molecules_capture_more_reads_pair=counts["capture_more"],
                    share_molecules_shared_of_capture_pair=_share(counts["shared"], n_capture),
                    share_molecules_shared_of_mate_pair=_share(
                        counts["shared"], mate.n_gex_molecules
                    ),
                    n_molecules_shared_null_pair=counts["null"],
                    share_molecules_shared_null_of_capture_pair=_share(counts["null"], n_capture),
                    n_barcodes_led_pair=int(led.sum()),
                    n_cells_half_mate_more_reads_led_pair=int((led & half & cells).sum()),
                )
                pair.update(
                    n_molecules_capture_more_reads_under_min_frac_pair=counts["capture_more_under"],
                    n_molecules_swapped_drops_removed_pair=(
                        counts["mate_more"] + counts["equal"] + counts["capture_more_under"]
                    ),
                )
            pair_rows.append(pair)
        for m in mate_files:
            m.file.close()
        target.file.close()
    row["index_hopping_status"] = status

    capture = pd.DataFrame([row], columns=columns[TABLE_CAPTURE])
    pairs = pd.DataFrame(pair_rows, columns=columns[TABLE_PAIRS])
    n_droplets = write_table(droplets, out_droplets, TABLE_DROPLETS, dictionary)
    write_table(capture, out_capture, TABLE_CAPTURE, dictionary)
    n_pairs = write_table(pairs, out_pairs, TABLE_PAIRS, dictionary)
    logging.info(
        "%s: setting %s, index type %r (%s), lanes %s, %d mates in the run, status %s; "
        "%d barcode rows, %d pair rows",
        capture_id,
        setting,
        kind,
        kind_status,
        lanes_status,
        len(mates),
        status,
        n_droplets,
        n_pairs,
    )
    return capture, droplets, pairs


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    inputs = snakemake.input
    main(
        capture_id=snakemake.wildcards.capture,
        mode=snakemake.params.mode,
        setting=snakemake.params.setting,
        create_bam=bool(snakemake.params.create_bam),
        umi_floor=int(snakemake.params.umi_floor),
        web_summary=inputs.web_summary,
        lane_mates_path=inputs.lane_mates,
        run_captures=list(snakemake.params.run_captures),
        molecule_files=list(inputs.molecule_info) if "molecule_info" in inputs.keys() else [],
        cell_barcodes=inputs.cell_barcodes if "cell_barcodes" in inputs.keys() else None,
        out_droplets=snakemake.output.droplets,
        out_capture=snakemake.output.capture,
        out_pairs=snakemake.output.pairs,
        min_frac=float(snakemake.params.min_frac),
    )
