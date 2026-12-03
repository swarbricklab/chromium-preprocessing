"""Write the satellite tables of one capture: uncalled barcodes that hold a called cell's molecules.

A molecule is a barcode, a gene and a UMI. An error in a bead's barcode oligo, or a PCR or
sequencing artefact, can put a cell's molecules under a second barcode: a satellite of the cell.
The molecule keeps its gene and UMI. This script takes every Gene Expression molecule of an uncalled
barcode, finds the called cells that hold a molecule of the same gene and UMI, and sorts each such
pair by how the two barcode sequences relate:

  two_substitutions  the barcodes differ at exactly two positions;
  second_block       the last nine bases (the block next to the UMI) are equal and the first seven
                     are not;
  first_block        the first seven bases are equal and the last nine are not;
  other              none of these.

The block relations need a whitelist built as every pairing of a seven-base first block with a
nine-base second block. Two of Cell Ranger 9.0.1's lists are built so: 3M-february-2018 (3' v3 and
v3.1; 960 first blocks and 3,840 second blocks) and 737K-august-2016 (3' v2 and 5' v2; 480
and 1,536). For any other list the two block relations are not assessed (block_relations_status
not_assessed), and a molecule shared under such a pair counts as other. A molecule takes the first
relation in the order above that any cell holding it has.

A relation traces a molecule to a cell only where chance rarely gives it. A UMI of L bases has 4^L
values (16.8 million at 12 bases, 1.05 million at 10). A barcode has about 33 whitelist barcodes
two substitutions away on the 3' v3 list (about 14 on the 3' v2 list), each sharing one of its
blocks, so a chance match there needs one of those few to be a cell holding the gene with the same
UMI. On the 3' v3 list a barcode shares its second block with 959 other barcodes and
its first block with 3,839, so in a capture of thousands of cells a few cells share its second
block and some 10 to 25 its first, and those cells repeat a molecule's gene and UMI by chance more
often, the more so with 10-base UMIs. So two substitutions always trace; the second block traces
with UMIs of 12 bases or more (block_relations_status second_block_counted) and is reported with
shorter ones (reported); the first block is always reported and never traces. `other` is mostly
chance and never traces. The null measures chance: the same search with the uncalled molecule's UMI
read backwards, given for each relation. A UMI that reads the same backwards (a palindrome) is left
out of the null, since its reversal is itself.

Two more routes need the raw barcode of each read, which the molecule file does not keep: a bead
oligo with one base deleted (base_deleted) or inserted (base_inserted) gives reads whose raw barcode
is the cell's barcode with that edit and whose UMI moved by one base, so the satellite's molecules
carry UMIs the cell does not hold. The BAM pass finds them (workflow/scripts/qc_bam_satellite_edits.py)
and writes, per uncalled barcode and source, the molecules of each route, with a decoy null. When its
tables are given and its status is assessed, this script adds those molecules to the barcode's traced
molecules and to its candidate sources (edit_routes_status assessed). The two kinds are added, not
joined molecule by molecule: a shared molecule keeps the cell's UMI and a molecule of an edited
oligo carries a shifted one, so they are different molecules; each sum is capped at the barcode's
molecules. Without those tables the edit columns are empty and edit_routes_status says why.

source_barcode names the called cell to which most of the barcode's traced molecules trace, by any
route, with the route most of them take (satellite_route; on a tie the first in ALL_ROUTES), how many
and the reads each side gives the molecules the two share. No cut point is set: a barcode with one
traced molecule of fifty names its source, and the counts say how much of it traces.

Outputs (written with qc_io.write_table):
  droplets.preprocessing.satellites.tsv.gz   one row per uncalled droplet candidate (Gene
                                             Expression UMIs at or above the floor, not a Cell
                                             Ranger cell)
  umi_bins.preprocessing.satellites.tsv      one row per UMI bin (bins of umi_bins.preprocessing
                                             from 1 UMI up), uncalled barcodes only
"""

import json
import logging

import numpy as np
import pandas as pd

from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_NOT_ASSESSED,
    read_barcode_list,
    read_dictionary,
    write_table,
)
from qc_index_hopping import MoleculeFile, reverse_umi
from qc_umi_bins import bin_lower_edges

TABLE_DROPLETS = "droplets.preprocessing.satellites"
TABLE_BINS = "umi_bins.preprocessing.satellites"
CHUNK_MOLECULES = 1 << 24

# Routes, in order of precedence: a molecule takes the first route that any cell holding it gives.
ROUTES = ("two_substitutions", "second_block", "first_block")
OTHER = len(ROUTES)          # shared with a cell under an unrelated barcode only
NONE = OTHER + 1             # shared with no cell
ROUTE_NONE = "none"
# The routes of the BAM pass, after the molecule-file relations: codes len(ROUTES) and up in
# ALL_ROUTES, the order a tie between routes for one source is settled in.
EDIT_ROUTES = ("base_deleted", "base_inserted")
ALL_ROUTES = ROUTES + EDIT_ROUTES
# Whitelists built as every pairing of a seven-base first block with a nine-base second block.
BLOCK_WHITELISTS = ("3M-february-2018", "737K-august-2016")
# The second-block relation traces only with UMIs of at least this many bases; the first-block
# relation never traces.
BLOCK_MIN_UMI_LENGTH = 12
FIRST_BLOCK, SECOND_BLOCK = 7, 9
BASES = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    BASES[_b] = _i


# --- barcodes --------------------------------------------------------------------------------


def pack_barcodes(sequences):
    """2-bit codes (A 0, C 1, G 2, T 3; first base highest) of byte-string barcodes of one length
    of at most 32 bases, as uint64. Raises on another letter or mixed lengths."""
    sequences = np.asarray(sequences)
    width = sequences.dtype.itemsize
    if width > 32:
        raise ValueError(f"barcodes of {width} bases; at most 32 are supported")
    raw = np.frombuffer(sequences.tobytes(), dtype=np.uint8).reshape(-1, width)
    codes = BASES[raw]
    if (codes == 255).any():
        raise ValueError("a barcode holds a letter other than A, C, G or T, or barcodes differ in length")
    out = np.zeros(raw.shape[0], dtype=np.uint64)
    for i in range(width):
        out = (out << np.uint64(2)) | codes[:, i].astype(np.uint64)
    return out


# Set bits of each byte value, for counting set bits without np.bitwise_count (NumPy 2.0 or later).
_BITS_OF_BYTE = np.array([bin(value).count("1") for value in range(256)], dtype=np.int64)


def differences(a, b):
    """Positions at which two arrays of 2-bit-coded barcodes differ."""
    z = np.atleast_1d(np.asarray(a, dtype=np.uint64) ^ np.asarray(b, dtype=np.uint64))
    # One bit per base that differs, then the set bits of each value, byte by byte.
    z = np.ascontiguousarray((z | (z >> np.uint64(1))) & np.uint64(0x5555555555555555))
    return _BITS_OF_BYTE[z.view(np.uint8).reshape(z.size, 8)].sum(axis=1).reshape(z.shape)


def cell_positions(molecule_file, cell_barcodes):
    """Positions of Cell Ranger's cells among the molecule file's sorted barcode sequences. Stops
    when a cell is not a barcode of the molecule file."""
    barcodes = molecule_file.barcodes
    sequences = np.array(
        [b.rsplit("-", 1)[0] for b in cell_barcodes], dtype=f"S{barcodes.dtype.itemsize}"
    )
    position = np.searchsorted(barcodes, sequences)
    inside = position < barcodes.size
    found = np.zeros(sequences.size, dtype=bool)
    found[inside] = barcodes[position[inside]] == sequences[inside]
    if not found.all():
        raise ValueError(
            f"{int((~found).sum())} Cell Ranger cells are not barcodes of the molecule file"
        )
    return position


def relation(a, b, width, blocks):
    """Route code of each pair of barcodes: 0 two substitutions, 1 same second block, 2 same first
    block, OTHER otherwise. The block tests apply only when blocks is true."""
    d = differences(a, b)
    out = np.full(a.size, OTHER, dtype=np.int8)
    if blocks:
        low = np.uint64((1 << (2 * SECOND_BLOCK)) - 1)
        same_second = (a & low) == (b & low)
        same_first = (a >> np.uint64(2 * (width - FIRST_BLOCK))) == (b >> np.uint64(2 * (width - FIRST_BLOCK)))
        out[same_first] = 2
        out[same_second] = 1
    out[d == 2] = 0
    return out


def whitelist_name(metrics):
    """The Gene Expression barcode whitelist's name as the molecule file's metrics record it."""
    definition = (metrics.get("chemistry_defs") or {}).get(GENE_EXPRESSION) or {}
    barcode = definition.get("barcode") or metrics.get("chemistry_barcode") or []
    for part in barcode:
        whitelist = (part or {}).get("whitelist") or {}
        if whitelist.get("name"):
            return str(whitelist["name"])
    return ""


def has_blocks(name, width):
    return width == FIRST_BLOCK + SECOND_BLOCK and any(name.startswith(w) for w in BLOCK_WHITELISTS)


# --- the molecule-file routes ----------------------------------------------------------------


class Queries:
    """The Gene Expression molecules of uncalled barcodes: barcode index, key (feature and UMI)
    and reads, in file order."""

    def __init__(self, barcode, key, reads):
        self.barcode, self.key, self.reads = barcode, key, reads


def read_molecules(mf, is_cell, chunk_molecules=CHUNK_MOLECULES):
    """One pass: the queries, and the number of Gene Expression molecules in called cells."""
    umi_bits = np.uint64(2 * mf.umi_length)
    barcodes, keys, reads, n_cell = [], [], [], 0
    for start in range(0, mf.n_molecules, chunk_molecules):
        barcode, feature, umi, count = mf.read(start, min(start + chunk_molecules, mf.n_molecules))
        gex = mf.is_gex[feature]
        cell = is_cell[barcode]
        n_cell += int((gex & cell).sum())
        keep = np.flatnonzero(gex & ~cell)
        barcodes.append(barcode[keep].astype(np.int32))
        keys.append((feature[keep].astype(np.uint64) << umi_bits) | umi[keep])
        reads.append(count[keep])
    # One array at a time, each list emptied once joined, so the parts and the whole of only one
    # array are held at once.
    out = []
    for parts, dtype in ((barcodes, np.int32), (keys, np.uint64), (reads, np.uint32)):
        out.append(np.concatenate(parts) if parts else np.zeros(0, dtype=dtype))
        parts.clear()
    return Queries(*out), n_cell


def _sorted_unique(values):
    """Distinct values, sorted, from an array this function may sort in place."""
    values.sort()
    keep = np.empty(values.size, dtype=bool)
    keep[:1] = True
    np.not_equal(values[1:], values[:-1], out=keep[1:])
    return values[keep]


def wanted_keys(queries, umi_length, chunk_molecules=CHUNK_MOLECULES):
    """The keys a cell molecule must have to matter, sorted and distinct: the queries' keys and
    their keys with the UMI reversed. Each set is made distinct on its own before the two are
    joined, so no copy of both sets in full is made."""
    umi_mask = np.uint64((1 << (2 * umi_length)) - 1)
    observed = _sorted_unique(queries.key.copy())
    reversed_keys = np.empty(queries.key.size, dtype=np.uint64)
    for start in range(0, queries.key.size, chunk_molecules):
        key = queries.key[start:start + chunk_molecules]
        reversed_keys[start:start + chunk_molecules] = (key & ~umi_mask) | reverse_umi(
            key & umi_mask, umi_length
        )
    reversed_keys = _sorted_unique(reversed_keys)
    joined = np.concatenate([observed, reversed_keys])
    del observed, reversed_keys
    return _sorted_unique(joined)


def _in_sorted(sorted_values, values):
    """Whether each value is in sorted_values (sorted, distinct)."""
    if sorted_values.size == 0:
        return np.zeros(values.size, dtype=bool)
    position = np.searchsorted(sorted_values, values)
    np.minimum(position, sorted_values.size - 1, out=position)
    return sorted_values[position] == values


def cell_molecules(mf, is_cell, wanted, chunk_molecules=CHUNK_MOLECULES):
    """Second pass: the called cells' Gene Expression molecules whose key is in `wanted` (sorted,
    distinct), as (key, barcode index, reads) sorted by key then barcode."""
    umi_bits = np.uint64(2 * mf.umi_length)
    parts = []
    for start in range(0, mf.n_molecules, chunk_molecules):
        barcode, feature, umi, count = mf.read(start, min(start + chunk_molecules, mf.n_molecules))
        sel = np.flatnonzero(mf.is_gex[feature] & is_cell[barcode])
        key = (feature[sel].astype(np.uint64) << umi_bits) | umi[sel]
        hit = np.flatnonzero(_in_sorted(wanted, key))
        parts.append((key[hit], barcode[sel[hit]].astype(np.int32), count[sel[hit]]))
    key = np.concatenate([p[0] for p in parts]) if parts else np.zeros(0, dtype=np.uint64)
    barcode = np.concatenate([p[1] for p in parts]) if parts else np.zeros(0, dtype=np.int32)
    reads = np.concatenate([p[2] for p in parts]) if parts else np.zeros(0, dtype=np.uint32)
    order = np.lexsort((barcode, key))
    return key[order], barcode[order], reads[order]


def pairs(sorted_keys, keys):
    """Every (query position, cell-molecule position) with equal keys. Only the queries whose key
    is present get the per-pair arrays."""
    if sorted_keys.size == 0 or keys.size == 0:
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty
    position = np.searchsorted(sorted_keys, keys)
    np.minimum(position, sorted_keys.size - 1, out=position)
    hit = np.flatnonzero(sorted_keys[position] == keys)
    del position
    lo = np.searchsorted(sorted_keys, keys[hit], "left")
    n = np.searchsorted(sorted_keys, keys[hit], "right") - lo
    query = np.repeat(hit, n)
    offset = np.arange(query.size) - np.repeat(np.cumsum(n) - n, n)
    return query, np.repeat(lo, n) + offset


def counted_routes(blocks, umi_length):
    """Route codes that trace a molecule: two substitutions, and the second block when the
    whitelist is block-built and UMIs have at least BLOCK_MIN_UMI_LENGTH bases."""
    return (0, 1) if blocks and umi_length >= BLOCK_MIN_UMI_LENGTH else (0,)


def block_status(blocks, umi_length):
    if not blocks:
        return "not_assessed"
    return "second_block_counted" if umi_length >= BLOCK_MIN_UMI_LENGTH else "reported"


def trace_by_molecule_file(queries, cells, codes, width, blocks, umi_length, counted,
                           chunk_molecules=CHUNK_MOLECULES):
    """Per query molecule: its best relation to a cell that holds its gene and UMI (a route code,
    OTHER, or NONE), and the same under the null (NONE for a palindromic UMI); and the pairs that
    trace it: (query position, cell barcode index, route, cell reads), one per cell holding it under
    its best relation, when that relation is one of the counted routes. Runs over slices of the
    queries, so memory follows the slice."""
    c_key, c_barcode, c_reads = cells
    n = queries.key.size
    best = np.full(n, NONE, dtype=np.int8)
    best_null = np.full(n, NONE, dtype=np.int8)
    palindrome = np.zeros(n, dtype=bool)
    umi_mask = np.uint64((1 << (2 * umi_length)) - 1)
    traced = []
    for start in range(0, n, chunk_molecules):
        key = queries.key[start:start + chunk_molecules]
        barcode = queries.barcode[start:start + chunk_molecules]
        query, j = pairs(c_key, key)
        rel = relation(codes[barcode[query]], codes[c_barcode[j]], width, blocks)
        part = best[start:start + chunk_molecules]
        np.minimum.at(part, query, rel)
        keep = (rel == part[query]) & np.isin(rel, counted)
        traced.append((query[keep] + start, c_barcode[j[keep]], rel[keep], c_reads[j[keep]]))

        umi = key & umi_mask
        rev = reverse_umi(umi, umi_length)
        palindrome[start:start + chunk_molecules] = rev == umi
        eligible = np.flatnonzero(rev != umi)
        null_key = (key[eligible] & ~umi_mask) | rev[eligible]
        del umi, rev
        query, j = pairs(c_key, null_key)
        rel = relation(codes[barcode[eligible[query]]], codes[c_barcode[j]], width, blocks)
        np.minimum.at(best_null[start:start + chunk_molecules], eligible[query], rel)
    joined = tuple(np.concatenate([t[i] for t in traced]) for i in range(4)) if traced else (
        np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int8),
        np.zeros(0, dtype=np.uint32))
    return best, best_null, palindrome, joined


# --- the BAM routes --------------------------------------------------------------------------


class Edits:
    """The BAM routes of a capture. status: edit_routes_status. molecules and null: per barcode
    index, the molecules of base_deleted (row 0) and base_inserted (row 1), and the same under the
    decoy null. pairs: (barcode index, source cell index, route code in ALL_ROUTES, molecules), one
    entry per pair and route with a molecule."""

    def __init__(self, status, n_barcodes):
        self.status = status
        self.molecules = np.zeros((len(EDIT_ROUTES), n_barcodes), dtype=np.int64)
        self.null = np.zeros((len(EDIT_ROUTES), n_barcodes), dtype=np.int64)
        empty = np.zeros(0, dtype=np.int64)
        self.pairs = (empty, empty, empty, empty)

    @property
    def assessed(self):
        return self.status == STATUS_ASSESSED


def _positions(names, barcodes):
    """Index of each barcode among names (sorted), -1 where absent."""
    barcodes = np.asarray(barcodes, dtype=str)
    if not barcodes.size:
        return np.zeros(0, dtype=np.int64)
    position = np.searchsorted(names, barcodes)
    inside = position < names.size
    found = np.zeros(barcodes.size, dtype=bool)
    found[inside] = names[position[inside]] == barcodes[inside]
    return np.where(found, position, -1).astype(np.int64)


def read_edits(pairs_path, capture_path, names, is_cell):
    """The BAM pass's satellite-edit tables of the capture, as an Edits over the molecule file's
    barcodes (names, sorted, with the GEM group appended). Stops when a source named as a cell is
    not a Cell Ranger cell, or a barcode with a molecule of a route is not in the molecule file."""
    capture = pd.read_csv(capture_path, sep="\t", dtype=str, keep_default_na=False)
    if len(capture) != 1:
        raise ValueError(f"{capture_path}: expected one capture row")
    edits = Edits(capture["satellite_edits_status"].iloc[0], names.size)
    if not edits.assessed:
        return edits
    table = pd.read_csv(pairs_path, sep="\t", dtype=str, keep_default_na=False)
    if table.empty:
        return edits
    molecules = table[["n_bam_molecules_base_deleted", "n_bam_molecules_base_inserted"]].to_numpy(
        dtype=np.int64
    )
    barcode = _positions(names, table["barcode"].to_numpy())
    missing = (barcode < 0) & (molecules.sum(axis=1) > 0)
    if missing.any():
        raise ValueError(
            f"{int(missing.sum())} barcodes with a molecule of a BAM route are not barcodes of the "
            "molecule file"
        )
    keep = barcode >= 0
    decoy = table["is_source_decoy"].to_numpy() == "true"
    for row, target in ((~decoy & keep, edits.molecules), (decoy & keep, edits.null)):
        for r in range(len(EDIT_ROUTES)):
            np.add.at(target[r], barcode[row], molecules[row, r])
    cell_rows = np.flatnonzero(~decoy & keep)
    source = _positions(names, table["source_barcode"].to_numpy()[cell_rows])
    if (source < 0).any() or not is_cell[source].all():
        raise ValueError("a source of the BAM routes is not a Cell Ranger cell of the molecule file")
    parts = []
    for r in range(len(EDIT_ROUTES)):
        n = molecules[cell_rows, r]
        has = n > 0
        parts.append((barcode[cell_rows][has], source[has],
                      np.full(int(has.sum()), len(ROUTES) + r, dtype=np.int64), n[has]))
    edits.pairs = tuple(np.concatenate([p[i] for p in parts]) for i in range(4))
    return edits


# --- per barcode and per bin -----------------------------------------------------------------


def summarise(n_barcodes, queries, best, best_null, traced, counted, edits=None):
    """Per uncalled barcode: molecules, molecules by best relation, traced and null counts, the
    candidate sources, the leading source with its route, molecules and reads. `traced` is a list
    of trace-pair tuples (query position, cell barcode index, route code, cell reads) from every
    molecule-file route source; a molecule may appear under several. The null counts the counted
    routes. `edits` (an Edits, or None) adds the BAM routes' molecules per barcode and source."""
    qb = queries.barcode.astype(np.int64)
    out = {"molecules": np.bincount(qb, minlength=n_barcodes)}
    for code in range(len(ROUTES)):
        out[f"route_{code}"] = np.bincount(qb[best == code], minlength=n_barcodes)
    out["other"] = np.bincount(qb[best == OTHER], minlength=n_barcodes)
    out["null"] = np.bincount(qb[np.isin(best_null, counted)], minlength=n_barcodes)

    q = np.concatenate([t[0] for t in traced]).astype(np.int64)
    src = np.concatenate([t[1] for t in traced]).astype(np.int64)
    route = np.concatenate([t[2] for t in traced]).astype(np.int64)
    src_reads = np.concatenate([t[3] for t in traced]).astype(np.int64)
    traced_molecule = np.zeros(queries.key.size, dtype=bool)
    traced_molecule[q] = True
    out["traced"] = np.bincount(qb[traced_molecule], minlength=n_barcodes)
    if edits is not None and edits.assessed:
        # The two kinds are different molecules (see the module docstring); capped all the same.
        out["traced"] = np.minimum(out["molecules"], out["traced"] + edits.molecules.sum(axis=0))
        out["null"] = np.minimum(out["molecules"], out["null"] + edits.null.sum(axis=0))

    # Distinct (molecule, source) pairs of the molecule file, each one molecule, then the BAM
    # routes' (barcode, source, route) entries with their molecules; per (barcode, source):
    # molecules, the reads each side gives the shared ones, molecules by route.
    pair = np.unique(q * np.int64(n_barcodes) + src, return_index=True)[1]
    q, src, route, src_reads = q[pair], src[pair], route[pair], src_reads[pair]
    bar, n = qb[q], np.ones(q.size, dtype=np.int64)
    own, their = queries.reads[q].astype(np.int64), src_reads
    if edits is not None and edits.assessed and edits.pairs[0].size:
        e_bar, e_src, e_route, e_n = edits.pairs
        zero = np.zeros(e_bar.size, dtype=np.int64)
        bar, src, route = np.r_[bar, e_bar], np.r_[src, e_src], np.r_[route, e_route]
        n, own, their = np.r_[n, e_n], np.r_[own, zero], np.r_[their, zero]
    bs = bar * np.int64(n_barcodes) + src
    keys, inverse = np.unique(bs, return_inverse=True)
    n_mol = np.bincount(inverse, weights=n.astype(np.float64)).astype(np.int64)
    own_reads = np.bincount(inverse, weights=own.astype(np.float64)).astype(np.int64)
    their_reads = np.bincount(inverse, weights=their.astype(np.float64)).astype(np.int64)
    route_counts = np.stack(
        [np.bincount(inverse[route == r], weights=n[route == r].astype(np.float64),
                     minlength=keys.size).astype(np.int64)
         for r in range(len(ALL_ROUTES))]
    )
    pb, ps = keys // n_barcodes, keys % n_barcodes
    out["n_sources"] = np.bincount(pb, minlength=n_barcodes)
    # Leading source: most molecules; on a tie the barcode first in C order.
    # The molecule file lists barcodes in sorted order, so index order is C order.
    order = np.lexsort((ps, -n_mol, pb))
    first = np.ones(order.size, dtype=bool)
    first[1:] = pb[order][1:] != pb[order][:-1]
    lead = order[first]
    source = np.full(n_barcodes, -1, dtype=np.int64)
    source[pb[lead]] = ps[lead]
    for name, values in (("source_molecules", n_mol), ("own_reads", own_reads), ("their_reads", their_reads)):
        arr = np.zeros(n_barcodes, dtype=np.int64)
        arr[pb[lead]] = values[lead]
        out[name] = arr
    # Capped as the barcode's traced molecules are (the two kinds of route are added).
    out["source_molecules"] = np.minimum(out["source_molecules"], out["molecules"])
    lead_route = np.full(n_barcodes, -1, dtype=np.int64)
    lead_route[pb[lead]] = np.argmax(route_counts[:, lead], axis=0)
    out["source"], out["source_route"] = source, lead_route
    return out


def droplet_frame(capture_id, summary, candidates, barcode_names, blocks, status, edits):
    """The per-barcode table's columns for the uncalled droplet candidates (barcode indexes)."""
    b = candidates
    has = summary["source"][b] >= 0
    src = np.where(has, summary["source"][b], 0)

    def where_has(values):
        return pd.Series(values, dtype="Int64").where(has)

    def blocked(values):
        return values if blocks else pd.Series([pd.NA] * b.size, dtype="Int64")

    def edited(values):
        return values if edits.assessed else pd.Series([pd.NA] * b.size, dtype="Int64")

    routes = np.array(ALL_ROUTES + (ROUTE_NONE,), dtype=object)
    return pd.DataFrame({
        "capture_id": capture_id,
        "barcode": barcode_names[b],
        "n_molecules_searched": summary["molecules"][b],
        "n_molecules_shared_two_substitutions": summary["route_0"][b],
        "n_molecules_shared_second_block": blocked(summary["route_1"][b]),
        "n_molecules_shared_first_block": blocked(summary["route_2"][b]),
        "block_relations_status": status,
        "n_molecules_shared_other_barcode": summary["other"][b],
        "n_molecules_traced": summary["traced"][b],
        "share_molecules_traced": summary["traced"][b] / summary["molecules"][b],
        "n_molecules_traced_null": summary["null"][b],
        "n_satellite_sources": summary["n_sources"][b],
        "source_barcode": np.where(has, barcode_names[src], None),
        "satellite_route": routes[np.where(has, summary["source_route"][b], len(ALL_ROUTES))],
        "n_molecules_traced_to_source": where_has(summary["source_molecules"][b]),
        "n_reads_shared_in_satellite": where_has(summary["own_reads"][b]),
        "n_reads_shared_in_source": where_has(summary["their_reads"][b]),
        "n_molecules_base_deleted": edited(edits.molecules[0][b]),
        "n_molecules_base_inserted": edited(edits.molecules[1][b]),
        "n_molecules_base_deleted_null": edited(edits.null[0][b]),
        "n_molecules_base_inserted_null": edited(edits.null[1][b]),
        "edit_routes_status": edits.status,
    })


def bin_rows(capture_id, summary, queries, best, best_null, palindrome, uncalled_umis, umi_floor,
             umi_length, blocks, status, counted, edits):
    edges = [e for e in bin_lower_edges(umi_floor) if e > 0]
    uppers = [e - 1 for e in edges[1:]] + [None]
    qb = queries.barcode.astype(np.int64)
    umis_of_molecule = uncalled_umis[qb]
    traced = summary["traced"]
    half = (traced * 2 >= summary["molecules"]) & (traced > 0)
    half_null = (summary["null"] * 2 >= summary["molecules"]) & (summary["null"] > 0)
    rows = []
    for lower, upper in zip(edges, uppers):
        in_bin = (uncalled_umis >= lower) & ((uncalled_umis <= upper) if upper is not None else True)
        mol_in = (umis_of_molecule >= lower) & ((umis_of_molecule <= upper) if upper is not None else True)
        n_b, n_m = int(in_bin.sum()), int(mol_in.sum())
        route = summary["source_route"][in_bin]
        n_traced = int(traced[in_bin].sum())
        untraced_b = int((traced[in_bin] == 0).sum())

        def edited(values):
            return int(values[in_bin].sum()) if edits.assessed else None
        rows.append({
            "capture_id": capture_id,
            "umi_bin_lower": lower,
            "satellite_bin_upper": upper,
            "is_satellite_bin_below_floor": lower < umi_floor,
            "n_uncalled_barcodes_in_bin": n_b,
            "n_uncalled_molecules_in_bin": n_m,
            "n_barcodes_route_two_substitutions_in_bin": int((route == 0).sum()),
            "n_barcodes_route_second_block_in_bin": int((route == 1).sum()) if blocks else None,
            "n_barcodes_untraced_in_bin": untraced_b,
            "share_barcodes_untraced_in_bin": untraced_b / n_b if n_b else None,
            "n_barcodes_half_traced_in_bin": int(half[in_bin].sum()),
            "n_barcodes_half_traced_null_in_bin": int(half_null[in_bin].sum()),
            "n_molecules_two_substitutions_in_bin": int((mol_in & (best == 0)).sum()),
            "n_molecules_second_block_in_bin": int((mol_in & (best == 1)).sum()) if blocks else None,
            "n_molecules_first_block_in_bin": int((mol_in & (best == 2)).sum()) if blocks else None,
            "n_molecules_other_barcode_in_bin": int((mol_in & (best == OTHER)).sum()),
            "n_molecules_two_substitutions_null_in_bin": int((mol_in & (best_null == 0)).sum()),
            "n_molecules_second_block_null_in_bin": int((mol_in & (best_null == 1)).sum()) if blocks else None,
            "n_molecules_first_block_null_in_bin": int((mol_in & (best_null == 2)).sum()) if blocks else None,
            "n_molecules_traced_in_bin": n_traced,
            "share_molecules_untraced_in_bin": (n_m - n_traced) / n_m if n_m else None,
            "n_molecules_null_searched_in_bin": int((mol_in & ~palindrome).sum()),
            "n_molecules_traced_null_in_bin": int(summary["null"][in_bin].sum()),
            "satellite_umi_length": umi_length,
            "bin_block_relations_status": status,
            "n_barcodes_route_base_deleted_in_bin": int((route == len(ROUTES)).sum()) if edits.assessed else None,
            "n_barcodes_route_base_inserted_in_bin": int((route == len(ROUTES) + 1).sum()) if edits.assessed else None,
            "n_molecules_base_deleted_in_bin": edited(edits.molecules[0]),
            "n_molecules_base_inserted_in_bin": edited(edits.molecules[1]),
            "n_molecules_base_deleted_null_in_bin": edited(edits.null[0]),
            "n_molecules_base_inserted_null_in_bin": edited(edits.null[1]),
            "bin_edit_routes_status": edits.status,
        })
    return rows


def _frame(rows, table, dictionary):
    return pd.DataFrame(rows, columns=[c.column for c in dictionary[table]])


def main(molecule_info, cell_barcodes, droplets_path, bins_path, capture_id, umi_floor,
         chunk_molecules=CHUNK_MOLECULES, edit_pairs=None, edit_capture=None,
         edit_status=STATUS_NOT_ASSESSED):
    """Write the two satellite tables. edit_pairs and edit_capture: the BAM pass's
    droplet_pairs.preprocessing.satellite_edits and captures.preprocessing.satellite_edits, or None
    when the run has none, and edit_status the word edit_routes_status then takes."""
    dictionary = read_dictionary()
    mf = MoleculeFile(str(molecule_info))
    try:
        metrics = json.loads(mf.handle["metrics_json"][()])
        width = mf.barcodes.dtype.itemsize
        whitelist = whitelist_name(metrics)
        blocks = has_blocks(whitelist, width)
        status = block_status(blocks, mf.umi_length)
        counted = counted_routes(blocks, mf.umi_length)
        codes = pack_barcodes(mf.barcodes)
        is_cell = np.zeros(mf.barcodes.size, dtype=bool)
        is_cell[cell_positions(mf, read_barcode_list(cell_barcodes))] = True
        queries, n_cell_molecules = read_molecules(mf, is_cell, chunk_molecules)
        group = sorted(mf.gem_groups)[0] if mf.gem_groups else 1
        wanted = wanted_keys(queries, mf.umi_length, chunk_molecules)
    finally:
        mf.close()
    # The second pass opens the file again, so the reader checks the order of every slice afresh.
    second = MoleculeFile(str(molecule_info))
    try:
        cells = cell_molecules(second, is_cell, wanted, chunk_molecules)
    finally:
        second.close()
    del wanted
    names = np.char.add(np.char.decode(mf.barcodes, "ascii"), f"-{group}")
    if edit_pairs is not None and edit_capture is not None:
        edits = read_edits(edit_pairs, edit_capture, names, is_cell)
    else:
        edits = Edits(edit_status, names.size)
    best, best_null, palindrome, traced_pairs = trace_by_molecule_file(
        queries, cells, codes, width, blocks, mf.umi_length, counted, chunk_molecules
    )
    summary = summarise(mf.barcodes.size, queries, best, best_null, [traced_pairs], counted, edits)
    uncalled_umis = summary["molecules"]  # Gene Expression UMIs of each uncalled barcode
    candidates = np.flatnonzero((uncalled_umis >= int(umi_floor)) & ~is_cell)
    frame = droplet_frame(capture_id, summary, candidates, names, blocks, status, edits)
    n_rows = write_table(frame, droplets_path, TABLE_DROPLETS, dictionary)
    brows = bin_rows(capture_id, summary, queries, best, best_null, palindrome, uncalled_umis,
                     int(umi_floor), mf.umi_length, blocks, status, counted, edits)
    write_table(_frame(brows, TABLE_BINS, dictionary), bins_path, TABLE_BINS, dictionary)
    logging.info(
        "%s: whitelist %s (block relations %s), UMI length %d; %d molecules of called cells, %d of "
        "uncalled barcodes, %d cell molecules joined; %d traced by the molecule file, %d under its "
        "null (%d palindromic UMIs left out); edit routes %s: %d and %d molecules deleted and "
        "inserted, %d and %d under the decoy null; %d traced in all, %d under the nulls; %d uncalled "
        "droplet candidates, %d with a source",
        capture_id, whitelist or "unrecorded", status, mf.umi_length, n_cell_molecules,
        queries.key.size, cells[0].size, int(np.unique(traced_pairs[0]).size),
        int(np.isin(best_null, counted).sum()), int(palindrome.sum()), edits.status,
        int(edits.molecules[0].sum()), int(edits.molecules[1].sum()), int(edits.null[0].sum()),
        int(edits.null[1].sum()), int(summary["traced"].sum()), int(summary["null"].sum()), n_rows,
        int((summary["source"][candidates] >= 0).sum()),
    )


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]), level=logging.INFO, format="%(levelname)s %(message)s"
    )
    main(
        molecule_info=snakemake.input.molecule_info,
        cell_barcodes=snakemake.input.cell_barcodes,
        droplets_path=snakemake.output.droplets,
        bins_path=snakemake.output.bins,
        capture_id=snakemake.wildcards.capture,
        umi_floor=snakemake.params.umi_floor,
        edit_pairs=snakemake.input.get("edit_pairs"),
        edit_capture=snakemake.input.get("edit_capture"),
        edit_status=snakemake.params.edit_status,
    )
