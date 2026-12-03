"""BAM-pass accumulator: reads whose raw barcode is a called cell's barcode with one base deleted or
inserted, the satellites a molecule file cannot show.

A bead's barcode oligo can be synthesised with one base missing or one base extra. Read 1 then reads
the cell's barcode with that edit, and the UMI and poly(dT) after it move by one base:
  - one base deleted at position k: the raw barcode (CR) is the cell's barcode without base k, then
    the UMI's first base; the raw UMI (UR) ends in the base after the UMI, a T;
  - one base inserted at position k: the raw barcode is the cell's first k bases, the extra base, then
    the cell's bases k to 15 less the last one; the raw UMI starts with the cell's last base.
Cell Ranger corrects such a raw barcode to some other whitelist barcode (one substitution away) or
to none, so the cell's molecules sit under another barcode, or are dropped, with a UMI the cell does
not hold. The UMI base is the marker of each edit: chance makes a raw UMI end in T, or start with one
given base, about one time in four. Only the marked edits are routes; the unmarked ones are counted
for comparison.

Which reads are examined: reads (not flagged secondary or supplementary) of Gene Expression read
groups whose corrected barcode (CB) is not a called cell, and reads with no CB. A read with a CB is
in an uncalled barcode; a read with none is dropped. Called cells' reads, the majority, are not
examined: their raw barcode is not read. A read whose raw barcode equals its CB (exact) is read from
a bead with that whitelist barcode, and the whitelist holds barcodes one deletion or insertion apart
by design, so a bead of the capture can carry a cell's edited barcode by chance: exact reads are
counted apart, against the decoys too, and are not a route. The routes are corrected reads (CB
differs from the raw barcode) and dropped reads, whose raw barcode is not on the whitelist.

The lookup is built before the chunks start: every one-base deletion and insertion (positions 0 to
14; an edit of the last base is a substitution) of each called cell's 16-base barcode, less the
sequences within one substitution of any called cell (a read with such a raw barcode is a cell's read
with a substitution, which Cell Ranger corrects to that cell), keyed by sequence. A raw barcode takes
the first class it meets: inserted and marked, deleted and marked, deleted unmarked, inserted
unmarked; within a class, the source is the cell first in C order, and a read whose class two or more
cells give is counted as ambiguous.

The null is the same search against a decoy set: as many barcodes as called cells, taken from the raw
matrix's barcodes that are neither a called cell nor a droplet candidate (under the UMI floor), those
whose SHA-256 digest of "<decoy_seed>:<barcode>" (hexadecimal, as text) is smallest. Decoys are
beads of the same whitelist and capture that hold no cell, so their edit rate is chance. A decoy's
own reads are left out of the null, as the cells' own reads are left out of the search.

Writes three tables:
  - droplet_pairs.preprocessing.satellite_edits.tsv.gz: one row per uncalled barcode and source (a
    called cell, or a decoy for the null) with at least one marked edited read: reads and molecules
    (reads Cell Ranger counted, xf bit 8) by route;
  - droplets.preprocessing.satellite_edits.tsv.gz: one row per called cell: its reads, the reads
    dropped as its barcode with one base deleted or inserted (marked), their share of the cell's reads
    and dropped reads together, and the molecules of uncalled barcodes traced to it by the two routes;
  - captures.preprocessing.satellite_edits.tsv: one row per capture: the reads examined and, for
    cells and decoys, the reads of each class in uncalled barcodes and among dropped reads, and the
    molecules of the two routes.

The markers rest on the bead design: the barcode, the UMI, then an oligo whose first base is T (the
poly(dT) of a 3' bead, the template-switch oligo of a 5' one). A capture whose Gene Expression
chemistry name (from the capture table) does not start with a prefix in CHEMISTRY_PREFIXES (3' and
5'), or whose cells' barcodes are not 16 bases, gets precondition_not_met, no rows, and its records
are not examined.
"""

import csv
import gzip
import hashlib
import logging
import time

import numpy as np
import pandas as pd

from qc_bam_pass import Accumulator as _Base
from qc_bam_pass import KeyCounts, MergedCounts
from qc_io import STATUS_ASSESSED, STATUS_PRECONDITION_NOT_MET, read_barcode_list, write_table

PAIRS = "droplet_pairs.preprocessing.satellite_edits"
CELLS = "droplets.preprocessing.satellite_edits"
CAPTURES = "captures.preprocessing.satellite_edits"
DEFAULTS = {"decoy_seed": 1}
CHEMISTRY_PREFIXES = ("SC3P", "SC5P")
WIDTH = 16
LETTERS = "ACGT"
_CODES = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODES[_b] = _i

# Classes of an edited raw barcode, in order of precedence. The first two are the routes.
INSERTED, DELETED, DELETED_UNMARKED, INSERTED_UNMARKED = 0, 1, 2, 3
N_CLASSES = 4
CLASS_NAMES = ("base_inserted", "base_deleted", "base_deleted_unmarked", "base_inserted_unmarked")
DELETION, INSERTION = 0, 1  # kind of a variant

# Capture counters: reads by population (uncalled and corrected, dropped, uncalled and exact),
# reference set (cells, decoys) and class; then molecules of the two routes in uncalled barcodes by
# reference set; then the rest.
UNCALLED, DROPPED, EXACT = 0, 1, 2
CELL_SET, DECOY_SET = 0, 1
MOLECULES = 24
EXAMINED_UNCALLED, EXAMINED_DROPPED, NO_RAW_BARCODE, AMBIGUOUS, EXAMINED_EXACT = 28, 29, 30, 31, 32
N_TOTALS = 33


def _total(population, reference, cls):
    return population * 8 + reference * 4 + cls


# --- barcodes and their edits -------------------------------------------------------------------


def sequence(barcode):
    """A barcode without its GEM group suffix ("AAAC...-1" -> "AAAC...")."""
    return barcode.rsplit("-", 1)[0] if "-" in barcode else barcode


def pack(sequences, width=WIDTH):
    """2-bit codes (A 0, C 1, G 2, T 3; first base highest) of barcodes of `width` bases, as uint64.
    Raises on another letter or another length."""
    sequences = list(sequences)
    if any(len(s) != width for s in sequences):
        raise ValueError(f"every barcode must have {width} bases")
    if not sequences:
        return np.zeros(0, dtype=np.uint64)
    raw = np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8).reshape(-1, width)
    codes = _CODES[raw]
    if (codes == 255).any():
        raise ValueError("a barcode holds a letter other than A, C, G or T")
    out = np.zeros(len(sequences), dtype=np.uint64)
    for i in range(width):
        out = (out << np.uint64(2)) | codes[:, i].astype(np.uint64)
    return out


def unpack(codes, width=WIDTH):
    """The sequences of 2-bit codes, as a list of str."""
    codes = np.asarray(codes, dtype=np.uint64)
    letters = np.frombuffer(LETTERS.encode("ascii"), dtype=np.uint8)
    out = np.empty((codes.size, width), dtype=np.uint8)
    for i in range(width):
        out[:, i] = letters[((codes >> np.uint64(2 * (width - 1 - i))) & np.uint64(3)).astype(np.intp)]
    return out.view(f"S{width}").ravel().astype(f"U{width}").tolist()


def _mask(n_bases):
    return np.uint64((1 << (2 * n_bases)) - 1)


def edit_variants(codes, width=WIDTH):
    """Every one-base deletion and insertion of each code, at positions 0 to width - 2 (an edit of the
    last base is a substitution), with any base where one enters. Returns (variant codes, index of
    the source code, kind: DELETION or INSERTION), with repeats (a run of one base gives the same
    deletion at each of its positions)."""
    codes = np.asarray(codes, dtype=np.uint64)
    index = np.arange(codes.size, dtype=np.int64)
    out, src, kind = [], [], []
    for k in range(width - 1):
        shift = np.uint64(2 * (width - k))
        prefix = (codes >> shift) << shift if k > 0 else np.zeros_like(codes)
        deleted = prefix | ((codes & _mask(width - 1 - k)) << np.uint64(2))
        rest = (codes >> np.uint64(2)) & _mask(width - 1 - k)
        for base in range(4):
            out.append(deleted | np.uint64(base))
            src.append(index)
            kind.append(np.full(codes.size, DELETION, dtype=np.int8))
            out.append(prefix | (np.uint64(base) << np.uint64(2 * (width - 1 - k))) | rest)
            src.append(index)
            kind.append(np.full(codes.size, INSERTION, dtype=np.int8))
    if not out:
        return np.zeros(0, np.uint64), np.zeros(0, np.int64), np.zeros(0, np.int8)
    return np.concatenate(out), np.concatenate(src), np.concatenate(kind)


def one_substitution_set(codes, width=WIDTH):
    """The codes and every code one substitution from one of them, sorted and distinct."""
    codes = np.asarray(codes, dtype=np.uint64)
    masks = np.array(
        [b << (2 * (width - 1 - i)) for i in range(width) for b in (1, 2, 3)], dtype=np.uint64
    )
    near = np.concatenate([codes, (codes[:, None] ^ masks[None, :]).ravel()])
    return np.unique(near)


def variant_entries(codes, width=WIDTH):
    """The lookup's entries for one reference set: (variant code, source index, kind), distinct,
    sorted by code then source then kind, less every variant within one substitution of any code of
    the set."""
    variants, src, kind = edit_variants(codes, width)
    keep = ~np.isin(variants, one_substitution_set(codes, width))
    variants, src, kind = variants[keep], src[keep], kind[keep]
    order = np.lexsort((kind, src, variants))
    variants, src, kind = variants[order], src[order], kind[order]
    distinct = np.ones(variants.size, dtype=bool)
    distinct[1:] = (variants[1:] != variants[:-1]) | (src[1:] != src[:-1]) | (kind[1:] != kind[:-1])
    return variants[distinct], src[distinct], kind[distinct]


def build_lookup(reference_sets, width=WIDTH):
    """{raw barcode: hit} over reference sets given in order (called cells, then decoys), each a
    list of sequences. A hit is one int, or a tuple of ints when several sources give the sequence:
    (reference index << 3) | (kind << 2) | the source's last base, where the reference index runs
    over the sets in order; sources in reference order."""
    parts, offset = [], 0
    for sequences in reference_sets:
        codes = pack(sequences, width)
        variants, src, kind = variant_entries(codes, width)
        last = (codes[src] & np.uint64(3)).astype(np.int64) if src.size else np.zeros(0, np.int64)
        parts.append((variants, (src + offset) * 8 + kind.astype(np.int64) * 4 + last))
        offset += len(sequences)
    if not parts:
        return {}
    variants = np.concatenate([p[0] for p in parts])
    values = np.concatenate([p[1] for p in parts])
    order = np.lexsort((values, variants))
    variants, values = variants[order], values[order]
    starts = np.flatnonzero(np.r_[True, variants[1:] != variants[:-1]])
    counts = np.diff(np.r_[starts, variants.size])
    keys = unpack(variants[starts], width)
    single = counts == 1
    lookup = dict(zip([k for k, s in zip(keys, single) if s], values[starts[single]].tolist()))
    for i in np.flatnonzero(~single):
        lookup[keys[i]] = tuple(values[starts[i]:starts[i] + counts[i]].tolist())
    return lookup


def classify(hits, raw_umi, n_cells):
    """The best class and source among one read's hits, for the cells and for the decoys:
    ((class, source, number of sources of that class) or None, the same for decoys)."""
    best = [None, None]
    for code in (hits,) if type(hits) is int else hits:
        source = code >> 3
        if (code >> 2) & 1:  # insertion: the raw UMI starts with the source's last base
            cls = INSERTED if raw_umi and raw_umi[0] == LETTERS[code & 3] else INSERTED_UNMARKED
        else:  # deletion: the raw UMI ends in the first T of the poly(dT)
            cls = DELETED if raw_umi and raw_umi[-1] == "T" else DELETED_UNMARKED
        reference = DECOY_SET if source >= n_cells else CELL_SET
        current = best[reference]
        if current is None or cls < current[0]:
            best[reference] = [cls, source, 1]
        elif cls == current[0] and source != current[1]:
            current[2] += 1
    return best


def decoy_barcodes(pool, n, seed):
    """The n barcodes of the pool whose SHA-256 digest of "<seed>:<barcode>" is smallest, sorted."""
    ranked = sorted(pool, key=lambda b: hashlib.sha256(f"{seed}:{b}".encode("ascii")).hexdigest())
    return sorted(ranked[:n])


def read_column(path, column):
    """One column of a .tsv or .tsv.gz table, as a list of str."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return [row[column] for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)]


def chemistry_name(capture_table):
    """The Gene Expression chemistry name of the capture table's one row ("" when it records none)."""
    names = read_column(capture_table, "chemistry_name")
    if len(names) != 1:
        raise ValueError(f"{capture_table}: expected one capture row")
    return names[0]


# --- the pass -----------------------------------------------------------------------------------


class _Chunk:
    """Counts of one chunk."""

    def __init__(self, cells, decoys, lookup, n_cells):
        self.cells = cells
        self.decoys = decoys
        self.lookup = lookup
        self.n_cells = n_cells
        self.pairs = KeyCounts(4)     # (barcode, source): reads deleted, inserted; molecules the same
        self.dropped = KeyCounts(2)   # cell index: dropped reads deleted, inserted (marked)
        self.totals = [0] * N_TOTALS

    def add(self, view):
        # Reads only, of Gene Expression read groups, outside the called cells.
        if view.flag & 0x900 or not view.is_gene_expression:
            return
        barcode = view.barcode
        if barcode is not None and barcode in self.cells:
            return
        totals = self.totals
        raw = view.raw_barcode
        if raw is None:
            totals[NO_RAW_BARCODE] += 1
            return
        if barcode is None:
            population = DROPPED
            totals[EXAMINED_DROPPED] += 1
        else:
            totals[EXAMINED_UNCALLED] += 1
            # CB is the raw barcode with its GEM group appended when Cell Ranger did not correct it.
            exact = barcode.startswith(raw) and barcode[len(raw):len(raw) + 1] == "-"
            population = EXACT if exact else UNCALLED
            if population == EXACT:
                totals[EXAMINED_EXACT] += 1
        hits = self.lookup.get(raw)
        if hits is not None:
            self._count(view, barcode, hits, population)

    def _count(self, view, barcode, hits, population):
        totals = self.totals
        cell, decoy = classify(hits, view.raw_umi, self.n_cells)
        if cell is not None:
            cls, source, n_sources = cell
            totals[_total(population, CELL_SET, cls)] += 1
            if n_sources > 1:
                totals[AMBIGUOUS] += 1
            if cls <= DELETED and population != EXACT:
                self._route(view, barcode, cls, source, CELL_SET)
        if decoy is not None and (barcode is None or barcode not in self.decoys):
            cls, source, _ = decoy
            totals[_total(population, DECOY_SET, cls)] += 1
            if cls <= DELETED and population != EXACT:
                self._route(view, barcode, cls, source, DECOY_SET)

    def _route(self, view, barcode, cls, source, reference):
        column = 0 if cls == DELETED else 1
        if barcode is None:
            if reference == CELL_SET:
                self.dropped.row(source)[column] += 1
            return
        row = self.pairs.row((barcode, source))
        row[column] += 1
        if view.extra_flags & 8:
            row[2 + column] += 1
            self.totals[MOLECULES + reference * 2 + column] += 1

    def result(self):
        return self.pairs.result(), self.dropped.result(), list(self.totals)


class _Skip:
    """A chunk of a capture that is not assessed: no record is examined."""

    def add(self, view):
        pass

    def result(self):
        return (([], np.zeros((0, 4), np.int64)), ([], np.zeros((0, 2), np.int64)), [0] * N_TOTALS)


class Merged:
    def __init__(self):
        self.pairs = MergedCounts(4)
        self.dropped = MergedCounts(2)
        self.totals = np.zeros(N_TOTALS, dtype=np.int64)


class Accumulator(_Base):
    tables = (PAIRS, CELLS, CAPTURES)

    def __init__(self, settings, inputs, layout):
        super().__init__({**DEFAULTS, **(settings or {})}, inputs, layout)
        self.seed = int(self.settings["decoy_seed"])
        self.cells, self.decoys, self.pool_size = [], [], 0
        self.lookup = {}
        self.precondition = False
        if not layout.bams:  # no BAM: no input is declared, and nothing is read
            return
        started = time.monotonic()
        chemistry = chemistry_name(self.inputs["captures"])
        self.cells = sorted(read_barcode_list(self.inputs["cell_barcodes"]).tolist())
        widths = {len(sequence(c)) for c in self.cells}
        self.precondition = chemistry.startswith(CHEMISTRY_PREFIXES) and widths == {WIDTH}
        if not self.precondition:
            return
        cells = set(self.cells)
        candidates = set(read_column(self.inputs["droplets"], "barcode"))
        pool = [b for b in read_barcode_list(self.inputs["raw_barcodes"]).tolist()
                if b not in cells and b not in candidates and len(sequence(b)) == WIDTH]
        self.pool_size = len(pool)
        self.decoys = decoy_barcodes(pool, len(self.cells), self.seed)
        # Built once here, in the main process, and shared with every chunk's process by the fork.
        self.lookup = build_lookup(
            [[sequence(c) for c in self.cells], [sequence(d) for d in self.decoys]]
        )
        logging.info(
            "satellite edits: %d cells, %d decoys from a pool of %d barcodes; %d edited sequences "
            "(%d given by two or more barcodes), built in %.0f s",
            len(self.cells), len(self.decoys), self.pool_size, len(self.lookup),
            sum(1 for v in self.lookup.values() if type(v) is tuple), time.monotonic() - started,
        )

    def start_chunk(self, chunk):
        if not self.precondition:
            return _Skip()
        return _Chunk(frozenset(self.cells), frozenset(self.decoys), self.lookup, len(self.cells))

    def empty(self):
        return Merged()

    def merge(self, merged, result):
        pairs, dropped, totals = result
        merged.pairs.add(pairs)
        merged.dropped.add(dropped)
        merged.totals += np.asarray(totals, dtype=np.int64)
        return merged

    def status(self, context):
        if context.status != STATUS_ASSESSED:
            return context.status
        return STATUS_ASSESSED if self.precondition and self.cells else STATUS_PRECONDITION_NOT_MET

    def write(self, merged, context, paths, dictionary):
        status = self.status(context)
        assessed = status == STATUS_ASSESSED
        sources = self.cells + self.decoys
        pair_keys = merged.pairs.keys() if assessed else []
        pair_values = merged.pairs.array() if assessed else np.zeros((0, 4), np.int64)
        write_table(self.pair_frame(context, pair_keys, pair_values, sources, dictionary),
                    paths[PAIRS], PAIRS, dictionary)
        write_table(self.cell_frame(context, merged, pair_keys, pair_values, dictionary) if assessed
                    else _empty(CELLS, dictionary), paths[CELLS], CELLS, dictionary)
        row = self.capture_row(context, status, merged)
        frame = pd.DataFrame([[row.get(c.column) for c in dictionary[CAPTURES]]],
                             columns=[c.column for c in dictionary[CAPTURES]], dtype=object)
        write_table(frame, paths[CAPTURES], CAPTURES, dictionary)

    def pair_frame(self, context, keys, values, sources, dictionary):
        if not keys:
            return _empty(PAIRS, dictionary)
        n_cells = len(self.cells)
        source = np.array([k[1] for k in keys], dtype=np.int64)
        df = pd.DataFrame({
            "capture_id": context.capture_id,
            "barcode": [k[0] for k in keys],
            "source_barcode": [sources[s] for s in source],
            "is_source_decoy": source >= n_cells,
            "n_bam_reads_base_deleted": values[:, 0],
            "n_bam_reads_base_inserted": values[:, 1],
            "n_bam_molecules_base_deleted": values[:, 2],
            "n_bam_molecules_base_inserted": values[:, 3],
        })
        return df[[c.column for c in dictionary[PAIRS]]]

    def cell_frame(self, context, merged, pair_keys, pair_values, dictionary):
        n_cells = len(self.cells)
        dropped = np.zeros((n_cells, 2), dtype=np.int64)
        keys = np.asarray(merged.dropped.keys(), dtype=np.int64)
        if keys.size:
            dropped[keys] = merged.dropped.array()
        molecules = np.zeros(n_cells, dtype=np.int64)
        satellites = np.zeros(n_cells, dtype=np.int64)
        if len(pair_keys):
            source = np.array([k[1] for k in pair_keys], dtype=np.int64)
            cell = source < n_cells
            per_pair = pair_values[cell, 2] + pair_values[cell, 3]
            molecules += np.bincount(source[cell], weights=per_pair, minlength=n_cells).astype(np.int64)
            satellites += np.bincount(source[cell][per_pair > 0], minlength=n_cells)
        own = context.barcode_reads.reindex(self.cells, fill_value=0).to_numpy(dtype=np.int64)
        lost = dropped.sum(axis=1)
        total = own + lost
        share = np.full(n_cells, np.nan)
        share[total > 0] = lost[total > 0] / total[total > 0]
        df = pd.DataFrame({
            "capture_id": context.capture_id,
            "barcode": self.cells,
            "n_bam_reads_of_cell": own,
            "n_bam_reads_dropped_as_base_deleted": dropped[:, 0],
            "n_bam_reads_dropped_as_base_inserted": dropped[:, 1],
            "share_bam_reads_dropped_as_base_edited": share,
            "n_bam_molecules_in_edit_satellites": molecules,
            "n_edit_satellite_barcodes": satellites,
        })
        return df[[c.column for c in dictionary[CELLS]]]

    def capture_row(self, context, status, merged):
        row = {"capture_id": context.capture_id, "satellite_edits_status": status}
        if status != STATUS_ASSESSED:
            return row
        t = merged.totals
        row.update({
            "n_satellite_edit_cells": len(self.cells),
            "n_satellite_edit_decoys": len(self.decoys),
            "n_satellite_edit_decoy_pool": self.pool_size,
            "n_bam_reads_called_cells": int(
                context.barcode_reads.reindex(self.cells, fill_value=0).sum()
            ),
            "n_bam_reads_uncalled_examined": int(t[EXAMINED_UNCALLED]),
            "n_bam_reads_uncalled_exact": int(t[EXAMINED_EXACT]),
            "n_bam_reads_dropped_examined": int(t[EXAMINED_DROPPED]),
            "n_bam_reads_examined_without_raw_barcode": int(t[NO_RAW_BARCODE]),
            "n_bam_reads_base_edit_ambiguous": int(t[AMBIGUOUS]),
        })
        for population, word, classes in (
            (UNCALLED, "uncalled", (DELETED, INSERTED, DELETED_UNMARKED, INSERTED_UNMARKED)),
            (DROPPED, "dropped", (DELETED, INSERTED, DELETED_UNMARKED, INSERTED_UNMARKED)),
            (EXACT, "exact", (DELETED, INSERTED)),
        ):
            for cls in classes:
                for reference, suffix in ((CELL_SET, ""), (DECOY_SET, "_decoy")):
                    name = f"n_bam_reads_{word}_{CLASS_NAMES[cls]}{suffix}"
                    row[name] = int(t[_total(population, reference, cls)])
        for cls, column in ((DELETED, 0), (INSERTED, 1)):
            for reference, suffix in ((CELL_SET, ""), (DECOY_SET, "_decoy")):
                name = f"n_bam_molecules_uncalled_{CLASS_NAMES[cls]}{suffix}"
                row[name] = int(t[MOLECULES + reference * 2 + column])
        return row


def _empty(table, dictionary):
    return pd.DataFrame(columns=[c.column for c in dictionary[table]], dtype=object)
