"""One pass over every record of a capture's BAMs, feeding each record to a list of accumulators.

The pass reads each BAM once, in chunks: one chunk per contig that the BAM index counts records on,
and one chunk for the unmapped reads without a position, which a loop over contigs never reaches
(planned for every BAM, also when its index counts no such read).
Each chunk runs in a process of its own, at most `processes` at a time, largest chunk first. A
multi capture has two BAMs, the assigned and the unassigned, and both are read.

For every record the engine builds one ReadView, which decodes a value (a tag, the CIGAR, the read
group's library type) the first time an accumulator asks for it and keeps it, so each record is
decoded once whatever the number of accumulators. The engine itself counts records and reads per
chunk, Gene Expression reads without a cell barcode, and Gene Expression reads per barcode, which set
the floor of the per-barcode tables.

Records and reads. A read is a record not flagged secondary (256) or supplementary (2048), so each
read is counted once. Cell Ranger 9.0.1 writes one record per read, also for a read STAR aligned to
several places: that record keeps STAR's `NH` (the number of alignments) and `HI` (the index of the
one kept), so `HI` can be above 1 with no other record of the read in the BAM, and records equal
reads. A BAM that also writes secondary alignments has more records than reads; the capture row keeps
both counts.

Checks the pass makes before it writes anything:
  - before any chunk is read, the first BARCODE_CHECK_RECORDS records with a CB tag of each BAM are
    looked up in the raw matrix's barcode list; when more than BARCODE_CHECK_MAX_SHARE of them are
    not in it, the BAM is most likely another capture's and the pass stops at once. After those
    records the pass only counts, in every chunk, the Gene Expression reads whose CB is not in the
    list (the capture row's n_bam_pass_reads_gene_expression_barcode_not_in_list);
  - each chunk reads as many records as the BAM index counts for its contig (mapped and placed
    unmapped records), and the unplaced chunk as many as the index's unplaced count;
  - every process returns its result: a process that dies (killed, out of memory) or raises ends
    the pass at once, the other processes are killed and nothing is written.
Every count is an integer and per-chunk results are merged by addition, so the tables are the same,
byte for byte, whatever the number of processes and the order in which chunks finish.

Adding an accumulator
---------------------
1. A module `workflow/scripts/qc_bam_<name>.py` with a class `Accumulator(Accumulator)` (below):
   `tables`, `start_chunk(chunk)` returning an object with `add(view)` and `result()`, `empty()`,
   `merge(merged, result)` (integer sums only, so the order of chunks cannot matter) and
   `write(merged, context, paths, dictionary)`.
2. One entry in `QC_BAM_PASS_ACCUMULATORS` in `workflow/rules/qc.smk`, with its tables, its settings
   and any extra inputs (a kept output by name, such as `cell_barcodes`, or a file path); the rule
   declares one output per table listed, and the run record lists the settings with no further change.
3. One `QcTable` line per table, its rows in `workflow/schemas/qc_columns.tsv` (written_by
   `qc_bam_pass`), a README subsection and a unit test.
An accumulator that reads many tags of every record sets `reads_all_tags = True`: the pass then reads
each record through TagDictView, which reads all the tags at once.
A ReadView field another accumulator needs is a new cached property here (and on TagDictView, which
serves every tag from one dict), or `view.tag(name)`; `view.tags` gives the record's tags as a dict.
An accumulator that reads no record (its tables come from the engine's own counts and its inputs)
returns None from `start_chunk`: the pass then calls nothing of it per record.

Barcode populations. An accumulator with an attribute `barcode_populations` (qc_bam_populations.py)
gives the capture's populations, set before the pass; write() then finds them in `context.populations`
(None when no such accumulator is registered), so any accumulator can sum its per-barcode counts by
population.

The functions below take paths, plain values and ReadView-like objects, so the unit tests need no
BAM; only `read_layout` and `read_chunk` import pysam.
"""

import collections
import functools
import importlib
import logging
import multiprocessing
import multiprocessing.connection
import os
import time
import traceback

import numpy as np
import pandas as pd

from check_qc_tables import table_name
from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_BAM_NOT_PRODUCED,
    STATUS_UNAVAILABLE_IN_SOURCE_RUN,
    read_barcode_list,
    read_dictionary,
    write_table,
)
from qc_sequencing_layout import bam_role, parse_header, parse_read_group_id

CAPTURE = "captures.preprocessing.bam_pass"
DEFAULT_MIN_READS = 10
UNPLACED = "*"
# The early check of each BAM's barcodes against the raw matrix's barcode list: the records with a
# CB tag read from the start of the BAM, and the share of them outside the list above which the pass
# stops. A BAM of another capture fails it within seconds (in the test data, 99 per cent of one
# capture's barcodes are not in another's list); a BAM of the right capture, whose CB tags Cell
# Ranger corrected against the same barcodes, passes it.
BARCODE_CHECK_RECORDS = 100_000
BARCODE_CHECK_MAX_SHARE = 0.01

# --- what the BAM headers and indexes say ------------------------------------------------------

ReadGroup = collections.namedtuple("ReadGroup", "library_type flowcell lane")
BamFile = collections.namedtuple("BamFile", "role path contigs index_records unplaced_records")
Chunk = collections.namedtuple("Chunk", "role path contig index_records rank")


class Layout:
    """What the headers and indexes of a capture's BAMs say, before any record is read.

    bams: BamFile per BAM, assigned first. read_groups: {read group ID: ReadGroup}, the union over
    the BAMs. A read group is Gene Expression when the header's library_info line for its library
    says so; a read group without a library type counts as another library.
    """

    def __init__(self, bams, read_groups):
        self.bams = list(bams)
        self.read_groups = dict(read_groups)
        self.gene_expression_groups = frozenset(
            g for g, rg in self.read_groups.items() if rg.library_type == GENE_EXPRESSION
        )
        # True when every read group is Gene Expression: the read group of a record then need not
        # be decoded to know its library.
        self.all_gene_expression = bool(self.read_groups) and len(
            self.gene_expression_groups
        ) == len(self.read_groups)
        self.flowcell_of = {g: rg.flowcell for g, rg in self.read_groups.items()}
        self.gene_expression_flowcells = sorted(
            {rg.flowcell for g, rg in self.read_groups.items() if g in self.gene_expression_groups and rg.flowcell}
        )
        # The raw matrix's barcodes (a frozenset), set by main() when the rule gives the list: every
        # chunk then counts the Gene Expression reads whose CB is not among them.
        self.barcode_list = None


def layout_from_headers(headers):
    """A Layout from [(role, path, header text, [(contig, index records)], unplaced records)]."""
    read_groups = {}
    library_types = {}
    bams = []
    for role, path, text, contigs, unplaced in headers:
        group_ids, types = parse_header(text)
        library_types.update(types)
        for group in group_ids:
            read_groups.setdefault(group, None)
        bams.append(
            BamFile(role, path, [c for c, _ in contigs], dict(contigs), int(unplaced))
        )
    groups = {}
    for group in read_groups:
        parsed = parse_read_group_id(group)
        if parsed is None:
            groups[group] = ReadGroup(None, None, None)
        else:
            library_id, flowcell, lane = parsed
            groups[group] = ReadGroup(library_types.get(library_id), flowcell, lane)
    bams.sort(key=lambda b: (b.role != "assigned", b.path))
    return Layout(bams, groups)


def read_layout(bam_paths):
    """The Layout of a capture's BAMs (each with a .bai beside it), from headers and indexes only."""
    import pysam

    headers = []
    for path in bam_paths:
        with pysam.AlignmentFile(path, "rb", index_filename=path + ".bai") as bam:
            stats = {s.contig: int(s.mapped) + int(s.unmapped) for s in bam.get_index_statistics()}
            contigs = [(c, stats.get(c, 0)) for c in bam.references]
            headers.append((bam_role(path), path, str(bam.header), contigs, bam.nocoordinate))
    return layout_from_headers(headers)


def plan_chunks(layout):
    """Chunks to read: per BAM, each contig the index counts records on, then the unplaced reads.
    The unplaced chunk is always planned, also when the index counts none: an index may leave that
    count out, and the chunk's count check then stops the pass instead of leaving those reads unread.
    rank is the chunk's place in this fixed order; the run starts the largest chunks first."""
    chunks = []
    for bam in layout.bams:
        for contig in bam.contigs:
            n = bam.index_records.get(contig, 0)
            if n:
                chunks.append(Chunk(bam.role, bam.path, contig, n, len(chunks)))
        chunks.append(Chunk(bam.role, bam.path, UNPLACED, bam.unplaced_records, len(chunks)))
    return chunks


# --- one record as the accumulators see it -----------------------------------------------------


_ABSENT = object()  # a tag the record does not carry, in ReadView's cache


class ReadView:
    """One BAM record. Each property is decoded from the record on first use and then kept, so an
    accumulator asks for what it needs and no value is decoded twice.

    Fields: flag, record, chunk, layout; is_unmapped, is_reverse, is_duplicate, mapq, start, end,
    name; is_read (not flagged secondary or supplementary, so one record per read), hit_index (HI),
    n_hits (NH);
    barcode (CB), read_group (RG), library_type, is_gene_expression, flowcell; mismatches (nM, 0 when
    absent); extra_flags (xf, Cell Ranger's per-read flags, 0 when absent); gene (GX, the gene IDs
    Cell Ranger assigned, separated by ";" when several, None when absent); umi (UB, the corrected
    UMI, None when absent); raw_barcode (CR) and raw_umi (UR), the barcode and UMI as read, None when
    absent; aligned_bases (sequence less soft-clipped bases); soft_clips ((5' end,
    3' end) of the read, from the CIGAR and the strand); tso_bases (ts: the template-switch oligo
    bases Cell Ranger trimmed, 0 when absent); trimmed_bases ((ts, pa): the template-switch oligo
    and poly-A bases Cell Ranger trimmed, 0 when absent); tag(name) for any other tag; tags (every
    tag, as a dict).

    A tag present on nearly every record is read with get_tag alone (one scan of the record's tags);
    one that is usually absent, such as ts, is read after has_tag, since a missing tag raises and
    that costs more than the second scan. tag() takes the second form.
    """

    __slots__ = ("record", "flag", "chunk", "layout", "__dict__")

    def __init__(self, record, chunk, layout):
        self.record = record
        self.flag = record.flag
        self.chunk = chunk
        self.layout = layout

    @property
    def is_unmapped(self):
        return bool(self.flag & 4)

    @property
    def is_reverse(self):
        return bool(self.flag & 16)

    @property
    def is_duplicate(self):
        return bool(self.flag & 1024)

    @property
    def is_read(self):
        return not self.flag & 0x900

    @functools.cached_property
    def hit_index(self):
        try:
            return self.record.get_tag("HI")
        except KeyError:
            return None

    @functools.cached_property
    def n_hits(self):
        try:
            return self.record.get_tag("NH")
        except KeyError:
            return None

    @functools.cached_property
    def barcode(self):
        try:
            return self.record.get_tag("CB")
        except KeyError:
            return None

    @functools.cached_property
    def read_group(self):
        try:
            return self.record.get_tag("RG")
        except KeyError:
            return None

    @functools.cached_property
    def is_gene_expression(self):
        layout = self.layout
        if layout.all_gene_expression:
            return True
        return self.read_group in layout.gene_expression_groups

    @functools.cached_property
    def library_type(self):
        group = self.layout.read_groups.get(self.read_group)
        return group.library_type if group else None

    @functools.cached_property
    def flowcell(self):
        return self.layout.flowcell_of.get(self.read_group)

    @functools.cached_property
    def mismatches(self):
        try:
            return self.record.get_tag("nM")
        except KeyError:
            return 0

    @functools.cached_property
    def extra_flags(self):
        try:
            return self.record.get_tag("xf")
        except KeyError:
            return 0

    @functools.cached_property
    def gene(self):
        try:
            return self.record.get_tag("GX")
        except KeyError:
            return None

    @functools.cached_property
    def umi(self):
        try:
            return self.record.get_tag("UB")
        except KeyError:
            return None

    @functools.cached_property
    def raw_barcode(self):
        try:
            return self.record.get_tag("CR")
        except KeyError:
            return None

    @functools.cached_property
    def raw_umi(self):
        try:
            return self.record.get_tag("UR")
        except KeyError:
            return None

    @functools.cached_property
    def aligned_bases(self):
        return self.record.query_alignment_length

    @functools.cached_property
    def soft_clips(self):
        cigar = self.record.cigartuples
        if not cigar:
            return (0, 0)
        left = cigar[0][1] if cigar[0][0] == 4 else 0
        right = cigar[-1][1] if cigar[-1][0] == 4 else 0
        return (right, left) if self.flag & 16 else (left, right)

    @functools.cached_property
    def tso_bases(self):
        record = self.record
        return record.get_tag("ts") if record.has_tag("ts") else 0

    @functools.cached_property
    def trimmed_bases(self):
        record = self.record
        pa = record.get_tag("pa") if record.has_tag("pa") else 0
        return (self.tso_bases, pa)

    def tag(self, name, default=None):
        # An absent tag is remembered as absent, not as the first default asked for, so two
        # accumulators that ask for one tag with different defaults each get their own.
        tags = self.__dict__.setdefault("_tags", {})
        if name not in tags:
            record = self.record
            tags[name] = record.get_tag(name) if record.has_tag(name) else _ABSENT
        value = tags[name]
        return default if value is _ABSENT else value

    @functools.cached_property
    def tags(self):
        """Every tag of the record as a dict, read at once."""
        return dict(self.record.get_tags())

    @property
    def mapq(self):
        return self.record.mapping_quality

    @property
    def start(self):
        return self.record.reference_start

    @property
    def end(self):
        return self.record.reference_end

    @property
    def name(self):
        return self.record.query_name


class TagDictView(ReadView):
    """A ReadView that reads every tag of the record at once (one get_tags call, the first time any
    tag is asked for) and serves each tag from that dict. The pass uses it when an accumulator reads
    many tags of every record (an accumulator class with reads_all_tags = True): one call to read
    them all costs less than a few calls of one tag each."""

    __slots__ = ()

    @functools.cached_property
    def hit_index(self):
        return self.tags.get("HI")

    @functools.cached_property
    def n_hits(self):
        return self.tags.get("NH")

    @functools.cached_property
    def barcode(self):
        return self.tags.get("CB")

    @functools.cached_property
    def read_group(self):
        # A record of another library needs its read group only, to be left out: read that tag
        # alone unless the record's tags are already decoded.
        tags = self.__dict__.get("tags")
        if tags is not None:
            return tags.get("RG")
        try:
            return self.record.get_tag("RG")
        except KeyError:
            return None

    @functools.cached_property
    def mismatches(self):
        return self.tags.get("nM", 0)

    @functools.cached_property
    def extra_flags(self):
        return self.tags.get("xf", 0)

    @functools.cached_property
    def gene(self):
        return self.tags.get("GX")

    @functools.cached_property
    def umi(self):
        return self.tags.get("UB")

    @functools.cached_property
    def raw_barcode(self):
        return self.tags.get("CR")

    @functools.cached_property
    def raw_umi(self):
        return self.tags.get("UR")

    @functools.cached_property
    def tso_bases(self):
        return self.tags.get("ts", 0)

    @functools.cached_property
    def trimmed_bases(self):
        return (self.tso_bases, self.tags.get("pa", 0))

    def tag(self, name, default=None):
        return self.tags.get(name, default)


def view_class_for(accumulators):
    """TagDictView when an accumulator reads all of a record's tags, else ReadView."""
    return TagDictView if any(getattr(a, "reads_all_tags", False) for a in accumulators) else ReadView


# --- integer counts per key --------------------------------------------------------------------


class KeyCounts:
    """Integer counts per key (a barcode, or a tuple such as (barcode, flow cell)) in a chunk:
    `row(key)` gives the key's list of counts to add to; `result()` gives (keys, int64 array)."""

    def __init__(self, n_columns):
        self.n_columns = n_columns
        self.rows = {}

    def row(self, key):
        row = self.rows.get(key)
        if row is None:
            row = self.rows[key] = [0] * self.n_columns
        return row

    def result(self):
        keys = list(self.rows)
        values = np.array(list(self.rows.values()), dtype=np.int64).reshape(len(keys), self.n_columns)
        return keys, values


class MergedCounts:
    """The sum of KeyCounts results over chunks. Keys are added in any order and values summed, so
    the merged counts do not depend on the order chunks finish in."""

    def __init__(self, n_columns):
        self.n_columns = n_columns
        self.index = {}
        self.values = np.zeros((0, n_columns), dtype=np.int64)

    def add(self, result):
        keys, values = result
        if not len(keys):
            return self
        index = self.index
        positions = np.fromiter(
            (index.setdefault(key, len(index)) for key in keys), dtype=np.int64, count=len(keys)
        )
        if len(index) > len(self.values):
            grown = np.zeros((max(len(index), 2 * len(self.values)), self.n_columns), dtype=np.int64)
            grown[: len(self.values)] = self.values
            self.values = grown
        # Keys are distinct within one result, so a plain indexed add is exact.
        self.values[positions] += values
        return self

    def keys(self):
        return list(self.index)

    def array(self):
        return self.values[: len(self.index)]


# --- accumulators ------------------------------------------------------------------------------


class Accumulator:
    """Base class of a BAM-pass accumulator. A subclass sets `tables` (the dictionary names of the
    tables it writes) and implements the five methods. It is built in the main process before the
    chunks are read, and its start_chunk runs in each chunk's process."""

    tables = ()

    def __init__(self, settings, inputs, layout):
        self.settings = dict(settings or {})
        self.inputs = dict(inputs or {})
        self.layout = layout

    def start_chunk(self, chunk):
        """An object with add(view), called for every record of the chunk, and result(), whose
        return value (integers only, picklable) is sent back to the main process; or None for an
        accumulator that reads no record, whose chunk result is then None."""
        raise NotImplementedError

    def empty(self):
        """The merged state before any chunk."""
        raise NotImplementedError

    def merge(self, merged, result):
        """merged plus one chunk's result. Integer sums only, so the order cannot matter."""
        raise NotImplementedError

    def write(self, merged, context, paths, dictionary):
        """Write the tables, {table name: path}, through qc_io.write_table."""
        raise NotImplementedError


Context = collections.namedtuple(
    "Context",
    "capture_id status layout min_reads barcode_reads floor_barcodes populations reads_without_barcode",
    defaults=(None, None),
)
Context.__doc__ = """What every accumulator's write() is given. status: assessed, bam_not_produced or
unavailable_in_source_run (no Gene Expression read group in the headers). barcode_reads: a pandas
Series of Gene Expression reads per barcode, every barcode with one. floor_barcodes: the barcodes
with at least min_reads of them, sorted: the rows of a per-barcode table. populations: the capture's
barcode populations (qc_bam_populations.Populations), or None when no accumulator gives them.
reads_without_barcode: Gene Expression reads without a CB tag, or None before the pass."""


def load_accumulators(specs, named_inputs, layout):
    """Accumulator objects from the rule's registry, [{"name", "settings"}...] in registry order.
    Each takes the inputs named <name>__<input> as {input: path}."""
    accumulators = []
    for spec in specs:
        name = spec["name"]
        prefix = name + "__"
        inputs = {k[len(prefix):]: v for k, v in named_inputs.items() if k.startswith(prefix)}
        module = importlib.import_module("qc_bam_" + name)
        accumulators.append(module.Accumulator(spec.get("settings", {}), inputs, layout))
    return accumulators


# --- the engine's own counts -------------------------------------------------------------------

CORE_COUNTS = (
    "records",
    "reads",
    "records_gene_expression",
    "reads_gene_expression",
    "reads_gene_expression_without_barcode",
    "reads_gene_expression_barcode_not_in_list",
)


class CoreChunk:
    """Records and reads of one chunk, and Gene Expression reads per barcode. With a barcode list
    (Layout.barcode_list), it also counts the Gene Expression reads whose CB is not in it."""

    def __init__(self, barcode_list=None):
        self.counts = dict.fromkeys(CORE_COUNTS, 0)
        self.barcode_reads = {}
        self.barcode_list = barcode_list

    def add(self, view):
        counts = self.counts
        counts["records"] += 1
        gene_expression = view.is_gene_expression
        if gene_expression:
            counts["records_gene_expression"] += 1
        if not view.is_read:
            return
        counts["reads"] += 1
        if gene_expression:
            # The barcode of another library's read is not decoded: in a multi capture those reads
            # are most of the unplaced chunk, which bounds the job's wall time.
            counts["reads_gene_expression"] += 1
            barcode = view.barcode
            if barcode is None:
                counts["reads_gene_expression_without_barcode"] += 1
            else:
                reads = self.barcode_reads
                reads[barcode] = reads.get(barcode, 0) + 1
                if self.barcode_list is not None and barcode not in self.barcode_list:
                    counts["reads_gene_expression_barcode_not_in_list"] += 1

    def result(self):
        keys = list(self.barcode_reads)
        values = np.fromiter(self.barcode_reads.values(), dtype=np.int64, count=len(keys))
        return dict(self.counts), (keys, values.reshape(len(keys), 1))


class ChunkCountMismatch(RuntimeError):
    """A chunk read another number of records than the BAM index counts."""


def read_records(records, chunk, layout, accumulators, view_class=None):
    """Feed records (pysam records, or objects with the attributes ReadView reads) to the core counts
    and every accumulator, each record through one view (view_class_for(accumulators) by default).
    Returns (core result, [accumulator results]). Stops when the number of records differs from the
    chunk's index count."""
    core = CoreChunk(layout.barcode_list)
    states = [acc.start_chunk(chunk) for acc in accumulators]
    adders = [state.add for state in states if state is not None]
    core_add = core.add
    view_class = view_class or view_class_for(accumulators)
    for record in records:
        view = view_class(record, chunk, layout)
        core_add(view)
        for add in adders:
            add(view)
    n = core.counts["records"]
    if chunk.index_records is not None and n != chunk.index_records:
        raise ChunkCountMismatch(
            f"{chunk.path} {chunk.contig}: read {n} records, the BAM index counts {chunk.index_records}"
        )
    return core.result(), [state.result() if state is not None else None for state in states]


def read_chunk(chunk, layout, accumulators):
    """Read one chunk of a BAM (a contig, or the unplaced reads) with pysam."""
    import resource

    import pysam

    started = time.process_time()
    with pysam.AlignmentFile(chunk.path, "rb", index_filename=chunk.path + ".bai") as bam:
        result = read_records(bam.fetch(chunk.contig), chunk, layout, accumulators)
    peak_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    return result + (time.process_time() - started, peak_mb)


class BarcodeListMismatch(RuntimeError):
    """A BAM's barcodes are not the raw matrix's: most likely a BAM of another capture."""


def barcodes_not_in_list(barcodes, barcode_list, limit=BARCODE_CHECK_RECORDS):
    """(records looked at, records whose barcode is not in barcode_list) over the first `limit`
    barcodes of an iterable of CB values (None for a record without one, which is skipped)."""
    n_checked = n_outside = 0
    for barcode in barcodes:
        if barcode is None:
            continue
        n_checked += 1
        if barcode not in barcode_list:
            n_outside += 1
        if n_checked >= limit:
            break
    return n_checked, n_outside


def check_barcode_list(path, barcodes, barcode_list, limit=BARCODE_CHECK_RECORDS,
                       max_share=BARCODE_CHECK_MAX_SHARE):
    """Raise BarcodeListMismatch when more than max_share of the first `limit` CB values of a BAM
    (barcodes, an iterable of CB values or None) are not in barcode_list. Returns (looked at, not
    in the list)."""
    n_checked, n_outside = barcodes_not_in_list(barcodes, barcode_list, limit)
    if n_checked and n_outside > max_share * n_checked:
        raise BarcodeListMismatch(
            f"{path}: {n_outside} of the first {n_checked} records with a CB tag carry a barcode that "
            f"is not in the raw matrix's barcode list (the limit is {max_share:.0%}). The BAM is most "
            "likely another capture's: check that the BAM and the matrix come from the same Cell "
            "Ranger run of this capture"
        )
    return n_checked, n_outside


def first_barcodes(path):
    """The CB value of each record of a BAM from its start (None for a record without one), read
    with pysam without the index."""
    import pysam

    with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
        for record in bam.fetch(until_eof=True):
            yield record.get_tag("CB") if record.has_tag("CB") else None


# --- processes ---------------------------------------------------------------------------------


class WorkerFailed(RuntimeError):
    """A chunk's process died or raised."""


def _child(work, item, conn):
    try:
        result = work(item)
        conn.send(("ok", result))
    except BaseException:  # noqa: BLE001 - every failure goes back to the main process
        try:
            conn.send(("error", traceback.format_exc()))
        finally:
            conn.close()
            os._exit(1)
    conn.close()
    os._exit(0)


def run_chunks(items, work, processes, on_result, order=None):
    """Run work(item) for every item, each in a forked process of its own, at most `processes` at
    a time, in the given order of start (default: the list's order). on_result(i, result) is called
    in this process as each result arrives, in any order. A process that raises, or ends without a
    result (killed, out of memory), ends the run at once: the other processes are killed and
    WorkerFailed is raised."""
    context = multiprocessing.get_context("fork")
    pending = list(order if order is not None else range(len(items)))
    running = {}  # i -> (process, connection)
    try:
        while pending or running:
            while pending and len(running) < max(1, int(processes)):
                i = pending.pop(0)
                receive, send = context.Pipe(duplex=False)
                process = context.Process(target=_child, args=(work, items[i], send), daemon=True)
                process.start()
                send.close()
                running[i] = (process, receive)
            waitables = [conn for _, conn in running.values()]
            waitables += [process.sentinel for process, _ in running.values()]
            ready = set(multiprocessing.connection.wait(waitables))
            for i, (process, conn) in list(running.items()):
                if conn in ready or (process.sentinel in ready and conn.poll()):
                    try:
                        status, payload = conn.recv()
                    except EOFError:
                        process.join()
                        raise WorkerFailed(
                            f"the process of chunk {items[i]!r} ended with exit code "
                            f"{process.exitcode} before sending its result"
                        ) from None
                    conn.close()
                    process.join()
                    del running[i]
                    if status != "ok":
                        raise WorkerFailed(f"chunk {items[i]!r} failed:\n{payload}")
                    on_result(i, payload)
                elif process.sentinel in ready:
                    process.join()
                    raise WorkerFailed(
                        f"the process of chunk {items[i]!r} ended with exit code "
                        f"{process.exitcode} without a result (a negative code is the signal that "
                        "ended it, such as -9 when it was killed for memory)"
                    )
    finally:
        for process, conn in running.values():
            if process.is_alive():
                process.kill()
            process.join()
            conn.close()


# --- the capture row ---------------------------------------------------------------------------


def capture_row(capture_id, status, layout, chunk_counts, barcode_reads, min_reads):
    """The row of captures.preprocessing.bam_pass. chunk_counts: [(Chunk, core counts)]."""
    row = {"capture_id": capture_id, "bam_pass_status": status}
    if status == STATUS_BAM_NOT_PRODUCED:
        row["n_bam_pass_bams"] = 0
        return row
    total = collections.Counter()
    unplaced = collections.Counter()
    unassigned = collections.Counter()
    for chunk, counts in chunk_counts:
        total.update(counts)
        if chunk.contig == UNPLACED:
            unplaced.update(counts)
        if chunk.role == "unassigned":
            unassigned.update(counts)
    floor = barcode_reads[barcode_reads >= min_reads]
    row.update(
        {
            "n_bam_pass_bams": len(layout.bams),
            "n_bam_pass_chunks": len(chunk_counts),
            "n_bam_pass_records": total["records"],
            "n_bam_pass_records_unplaced": unplaced["records"],
            "n_bam_pass_records_unassigned_bam": unassigned["records"],
            "n_bam_pass_records_gene_expression": total["records_gene_expression"],
            "n_bam_pass_reads": total["reads"],
            "n_bam_pass_reads_unplaced": unplaced["reads"],
            "n_bam_pass_reads_unassigned_bam": unassigned["reads"],
            "n_bam_pass_reads_gene_expression": total["reads_gene_expression"],
            "n_bam_pass_reads_gene_expression_without_barcode": total[
                "reads_gene_expression_without_barcode"
            ],
            # Counted only when the pass was given the raw matrix's barcode list.
            "n_bam_pass_reads_gene_expression_barcode_not_in_list": (
                total["reads_gene_expression_barcode_not_in_list"]
                if layout.barcode_list is not None
                else None
            ),
            "n_bam_pass_barcodes_gene_expression": int(len(barcode_reads)),
            "n_bam_pass_barcodes_at_or_above_floor": int(len(floor)),
            "n_bam_pass_reads_in_barcodes_at_or_above_floor": int(floor.sum()),
        }
    )
    return row


def _frame(rows, table, dictionary):
    columns = [c.column for c in dictionary[table]]
    return pd.DataFrame([[row.get(c) for c in columns] for row in rows], columns=columns, dtype=object)


# --- the pass ----------------------------------------------------------------------------------


def output_paths(outputs, accumulators, dictionary):
    """{table name: path} for the capture row and every accumulator's tables, checked: each table an
    accumulator writes has exactly one output, and no output is left over."""
    paths = {}
    for path in outputs:
        name = table_name(str(path))
        if name in paths:
            raise ValueError(f"two outputs for table {name}")
        paths[name] = str(path)
    wanted = [CAPTURE] + [t for acc in accumulators for t in acc.tables]
    missing = [t for t in wanted if t not in paths]
    extra = [t for t in paths if t not in wanted]
    unknown = [t for t in wanted if t not in dictionary]
    if missing or extra or unknown:
        raise ValueError(
            f"outputs of the BAM pass do not match its accumulators' tables: missing {missing}, "
            f"not written by any accumulator {extra}, not in the column dictionary {unknown}"
        )
    return paths


def run_pass(layout, accumulators, processes, log=logging.info):
    """Read every chunk; returns ([(Chunk, core counts)] in chunk order, merged Gene Expression reads
    per barcode, [merged state per accumulator])."""
    chunks = plan_chunks(layout)
    reads = MergedCounts(1)
    merged = [acc.empty() for acc in accumulators]
    core_counts = [None] * len(chunks)

    def work(chunk):
        return read_chunk(chunk, layout, accumulators)

    def on_result(i, result):
        (counts, barcode_reads), states, seconds, peak_mb = result
        core_counts[i] = counts
        reads.add(barcode_reads)
        for k, acc in enumerate(accumulators):
            merged[k] = acc.merge(merged[k], states[k])
        chunk = chunks[i]
        log(
            "chunk %s %s: %d records (index %d), %d reads, %.1f s of CPU, peak %.0f MB",
            chunk.role, chunk.contig, counts["records"], chunk.index_records, counts["reads"], seconds,
            peak_mb,
        )

    largest_first = sorted(range(len(chunks)), key=lambda i: (-chunks[i].index_records, i))
    run_chunks(chunks, work, processes, on_result, order=largest_first)
    barcode_reads = pd.Series(
        reads.array()[:, 0], index=pd.Index(reads.keys(), dtype=object), dtype=np.int64
    )
    return list(zip(chunks, core_counts)), barcode_reads, merged


def main(bams, outputs, capture_id, accumulator_specs, min_reads=DEFAULT_MIN_READS, processes=1,
         named_inputs=None, raw_barcodes=None):
    """Write every table of the pass for one capture. bams: BAM paths, each with a .bai beside it
    ([] when the run keeps no BAM). raw_barcodes: the raw matrix's barcode list, which every BAM's
    CB tags are checked against (check_barcode_list) before the pass, or None for no check."""
    dictionary = read_dictionary()
    bams = sorted((str(b) for b in bams), key=lambda b: (bam_role(b) != "assigned", b))
    if len(set(map(bam_role, bams))) != len(bams):
        raise ValueError(f"expected at most one assigned and one unassigned BAM, got {bams}")
    layout = read_layout(bams) if bams else Layout([], {})
    accumulators = load_accumulators(accumulator_specs, named_inputs or {}, layout)
    paths = output_paths(outputs, accumulators, dictionary)

    if not bams:
        status = STATUS_BAM_NOT_PRODUCED
    elif not layout.gene_expression_groups:
        status = STATUS_UNAVAILABLE_IN_SOURCE_RUN
    else:
        status = STATUS_ASSESSED

    if status == STATUS_BAM_NOT_PRODUCED:
        chunk_counts, barcode_reads, merged = [], pd.Series([], dtype=np.int64), [a.empty() for a in accumulators]
    else:
        if raw_barcodes:
            layout.barcode_list = frozenset(read_barcode_list(raw_barcodes).tolist())
            for bam in layout.bams:
                barcodes = first_barcodes(bam.path)
                try:
                    n_checked, n_outside = check_barcode_list(bam.path, barcodes, layout.barcode_list)
                finally:
                    barcodes.close()
                logging.info(
                    "%s: %d of the first %d records with a CB tag have a barcode outside the raw "
                    "matrix's list of %d", bam.path, n_outside, n_checked, len(layout.barcode_list),
                )
        started = time.monotonic()
        chunk_counts, barcode_reads, merged = run_pass(layout, accumulators, processes)
        logging.info(
            "%s: %d chunks read with %d processes in %.0f s", capture_id, len(chunk_counts),
            processes, time.monotonic() - started,
        )
        if layout.barcode_list is not None:
            logging.info(
                "%s: %d Gene Expression reads have a CB outside the raw matrix's barcode list",
                capture_id,
                sum(counts["reads_gene_expression_barcode_not_in_list"] for _, counts in chunk_counts),
            )
    floor_barcodes = (
        pd.Index(sorted(barcode_reads.index[barcode_reads >= min_reads]), dtype=object)
        if status == STATUS_ASSESSED
        else pd.Index([], dtype=object)
    )
    populations = next(
        (a.barcode_populations for a in accumulators if getattr(a, "barcode_populations", None) is not None),
        None,
    )
    reads_without_barcode = sum(c["reads_gene_expression_without_barcode"] for _, c in chunk_counts)
    context = Context(
        capture_id, status, layout, int(min_reads), barcode_reads, floor_barcodes, populations,
        reads_without_barcode,
    )
    for acc, state in zip(accumulators, merged):
        acc.write(state, context, {t: paths[t] for t in acc.tables}, dictionary)
    row = capture_row(capture_id, status, layout, chunk_counts, barcode_reads, int(min_reads))
    write_table(_frame([row], CAPTURE, dictionary), paths[CAPTURE], CAPTURE, dictionary)
    logging.info(
        "%s: %s; %s records, %s reads, %d barcodes at or above %d Gene Expression reads",
        capture_id, status, row.get("n_bam_pass_records"), row.get("n_bam_pass_reads"),
        len(floor_barcodes), min_reads,
    )


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(
        bams=[p for p in snakemake.input.get("bams", []) if str(p).endswith(".bam")],
        outputs=list(snakemake.output),
        capture_id=snakemake.wildcards.capture,
        accumulator_specs=snakemake.params.accumulators,
        min_reads=snakemake.params.read_floor,
        processes=snakemake.threads,
        named_inputs={k: v for k, v in snakemake.input.items() if k != "bams"},
        raw_barcodes=snakemake.input.get("raw_barcodes"),
    )
