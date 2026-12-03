"""BAM-pass accumulator: reads per read class, per barcode and per capture.

A read class is a named predicate on one read: a tag or flag expression, such as "xf has bit 2 set"
(low_support) or "RE is N" (region_intron). The classes live in one versioned dictionary file,
workflow/schemas/qc_read_classes.tsv, which this accumulator reads and which another module can read
for the same definitions; its header says how each kind of predicate is evaluated. Classes are not
exclusive: a read can be in several.

Which reads. Every read (record not flagged secondary or supplementary) of a Gene Expression read
group is classified, mapped or not, with or without a barcode. A count is over those reads only, so a
class share over a capture or a barcode cannot stand in for the same share among reads at chosen
sites (such as the reads a pileup admits).

Writes two tables:
  - droplets.preprocessing.read_classes.tsv.gz: one row per barcode at or above the pass's floor of
    Gene Expression reads. n_bam_reads_classified is the barcode's Gene Expression reads (the
    denominator of every class), then one column n_bam_reads_class_<name> per class,
    share_bam_reads_intronic: region_intron over region_intron plus region_exon (the per-read
    intronic fraction, DropletQC's nuclear fraction), and share_bam_reads_intronic_off_mitochondrial:
    region_intron over region_intron plus region_exon_off_mitochondrial, the same fraction with the
    mitochondrial genes' exonic reads left out of the denominator.
  - read_classes.preprocessing.tsv: one row per class, over every Gene Expression read of the
    capture: the reads classified, the reads in the class, those of them without a CB tag, and the
    share.
and, with the setting population_tables (the rule sets it when the populations accumulator,
qc_bam_populations.py, is registered), a third:
  - read_classes.preprocessing.populations.tsv: one row per barcode population and class, the same
    counts as the capture's rows summed over the population's barcodes (over every barcode with a
    read, not only those at the floor). The five populations that split every read once sum to the
    capture's rows.
Two kinds of class depend on settings and are not assessed without them: overlaps_intervals (the
intervals of params.qc.reference.read-class-intervals, no default) and putative_optical_duplicate
(params.qc.bam-pass.read-classes.putative-optical-duplicates, default false). Their per-barcode
columns are then empty, with a status column each.

How it counts. Per record, the predicates that read a tag, the flag, the MAPQ, the contig or an
interval set one bit each of an integer code; the barcode's index in the chunk and the code are kept
as one 64-bit number, and the chunk counts each distinct number (compacting with numpy as it goes).
At the end of the chunk each class column is the count over the codes that satisfy it, so a class
made of other classes (all_of) costs nothing per record. Copies made on the flow cell need the reads
of one fragment together: in a position-sorted chunk those are the reads that start at one position,
so the chunk keeps the reads of the current start only.
"""

import array
import collections
import csv
import logging
import os
import re

import numpy as np
import pandas as pd

import qc_bam_populations
from qc_bam_pass import UNPLACED
from qc_bam_pass import Accumulator as _Base
from qc_bam_pass import MergedCounts
from qc_io import STATUS_ASSESSED, STATUS_NO_COVERAGE, STATUS_NOT_ASSESSED, write_table

DROPLETS = "droplets.preprocessing.read_classes"
CAPTURES = "read_classes.preprocessing"
POPULATIONS = "read_classes.preprocessing.populations"
DICTIONARY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "schemas", "qc_read_classes.tsv")
COLUMN_PREFIX = "n_bam_reads_class_"
CODE_BITS = 32  # predicates evaluated per record; the barcode's index takes the upper 32 bits
COMPACT_AT = 4_000_000  # distinct numbers buffered before the chunk compacts them

ReadClass = collections.namedtuple(
    "ReadClass", "name kind tag argument expression cellranger_version definition"
)
RECORD_KINDS = (
    "flag_bits", "tag_bits", "tag_equals", "tag_above", "tag_present", "tag_absent", "tag_contains",
    "tags_differ", "tags_differ_without_suffix", "mapq_equals",
)
KINDS = RECORD_KINDS + ("contig_in", "overlaps_intervals", "all_of", "putative_optical_duplicate")
_NAME = re.compile(r"^[a-z][a-z0-9_]*$")
# Contig sets a class of kind contig_in may name as `@<set>`, as used when the script is run
# without the rule's settings. In the workflow the rule passes params.qc.reference.mitochondrial-contigs.
DEFAULT_CONTIG_SETS = {"mitochondrial_contigs": ("chrM", "MT")}
_VERSION = re.compile(r"^#\s*qc_read_classes version (\S+)\s*$")


class DictionaryError(ValueError):
    """The read-class dictionary breaks one of its rules."""


def read_class_dictionary(path=DICTIONARY):
    """(version, [ReadClass] in file order) from the dictionary file, checked: a version line, known
    kinds, unique names, and an all_of that names classes above it."""
    version = None
    lines = []
    with open(path, encoding="utf-8", newline="") as handle:
        for line in handle:
            if line.startswith("#"):
                match = _VERSION.match(line.rstrip("\n"))
                if match and version is None:
                    version = match.group(1)
                continue
            lines.append(line)
    if version is None:
        raise DictionaryError(f"{path}: no '# qc_read_classes version <v>' line")
    reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
    classes, seen = [], set()
    for row in reader:
        rc = ReadClass(*(row.get(field) or "" for field in ReadClass._fields))
        where = f"{path}: class {rc.name!r}"
        if not _NAME.match(rc.name) or rc.name in seen:
            raise DictionaryError(f"{where}: a name is lower-case letters, digits and _, used once")
        if rc.kind not in KINDS:
            raise DictionaryError(f"{where}: unknown kind {rc.kind!r}")
        if rc.kind.startswith("tag") and len(rc.tag) != 2:
            raise DictionaryError(f"{where}: kind {rc.kind} needs a two-letter tag")
        if rc.kind == "all_of":
            for part in rc.argument.split("&"):
                if part.lstrip("!") not in seen:
                    raise DictionaryError(f"{where}: all_of names {part.lstrip('!')!r}, not a class above it")
        seen.add(rc.name)
        classes.append(rc)
    return version, classes


def _value(text):
    return int(text) if re.fullmatch(r"-?\d+", text) else text


def record_test(rc):
    """A function (flag, tags, record) -> truth for a class of RECORD_KINDS. tags is a dict of the
    record's tags."""
    kind, tag, argument = rc.kind, rc.tag, rc.argument
    if kind == "flag_bits":
        mask = int(argument)
        return lambda flag, tags, record: flag & mask
    if kind == "tag_bits":
        mask = int(argument)
        return lambda flag, tags, record: tags.get(tag, 0) & mask
    if kind == "tag_equals":
        value = _value(argument)
        return lambda flag, tags, record: tags.get(tag) == value
    if kind == "tag_above":
        value = _value(argument)
        return lambda flag, tags, record: tags.get(tag, value) > value
    if kind == "tag_present":
        return lambda flag, tags, record: tag in tags
    if kind == "tag_absent":
        return lambda flag, tags, record: tag not in tags
    if kind == "tag_contains":
        return lambda flag, tags, record: argument in tags.get(tag, "")
    if kind == "tags_differ":
        def differ(flag, tags, record):
            a, b = tags.get(tag), tags.get(argument)
            return a is not None and b is not None and a != b
        return differ
    if kind == "tags_differ_without_suffix":
        def differ_without_suffix(flag, tags, record):
            a, b = tags.get(tag), tags.get(argument)
            return a is not None and b is not None and a.rsplit("-", 1)[0] != b
        return differ_without_suffix
    if kind == "mapq_equals":
        value = int(argument)
        return lambda flag, tags, record: not flag & 4 and record.mapping_quality == value
    raise ValueError(f"{rc.name}: kind {kind} is not evaluated per record")


def parse_interval(text):
    """('chrM', 647, 1601) from 'chrM:648-1601' (1-based, inclusive), as a half-open 0-based span."""
    match = re.fullmatch(r"(.+):(\d+)-(\d+)", str(text).replace(",", ""))
    if not match or int(match.group(2)) < 1 or int(match.group(3)) < int(match.group(2)):
        raise ValueError(f"{text!r} is not an interval contig:start-end (1-based, inclusive)")
    return match.group(1), int(match.group(2)) - 1, int(match.group(3))


# --- putative optical duplicates -------------------------------------------------------------------------


def _clusters(points, distance):
    """Clusters of points (x, y) that single linkage within distance makes, by a grid of cells of
    that size: each point is compared with the points of its own and the eight cells around it."""
    if len(points) < 2:
        return len(points)
    parent = list(range(len(points)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    grid = collections.defaultdict(list)
    limit = distance * distance
    for i, (x, y) in enumerate(points):
        cx, cy = x // distance, y // distance
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for j in grid.get((cx + dx, cy + dy), ()):
                    px, py = points[j]
                    if (px - x) ** 2 + (py - y) ** 2 <= limit:
                        parent[find(i)] = find(j)
        grid[(cx, cy)].append(i)
    return len({find(i) for i in range(len(points))})


class _Copies:
    """Copies made on the flow cell among a chunk's mapped reads with a barcode and a UMI. A fragment
    is the reads with one alignment start, end and strand, barcode and UMI; in a position-sorted
    chunk its reads arrive together, so only the current start's reads are kept."""

    def __init__(self, distance):
        self.distance = distance
        self.start = None
        self.groups = {}
        self.copies = collections.Counter()  # barcode -> copies
        self.names_unparsed = 0
        self.names_seen = 0

    def add(self, record, flag, barcode, umi):
        start = record.reference_start
        if start != self.start:
            self.flush()
            self.start = start
        self.names_seen += 1
        fields = record.query_name.split(":")
        if len(fields) < 7:
            self.names_unparsed += 1
            return
        try:
            point = (int(fields[-2]), int(fields[-1]))
        except ValueError:
            self.names_unparsed += 1
            return
        key = (record.reference_end, flag & 16, barcode, umi)
        tiles = self.groups.get(key)
        if tiles is None:
            tiles = self.groups[key] = {}
        tiles.setdefault((fields[-5], fields[-4], fields[-3]), []).append(point)

    def flush(self):
        for (end, strand, barcode, umi), tiles in self.groups.items():
            for points in tiles.values():
                if len(points) > 1:
                    copies = len(points) - _clusters(points, self.distance)
                    if copies:
                        self.copies[barcode] += copies
        self.groups = {}


# --- one chunk --------------------------------------------------------------------------------


class _Chunk:
    """Counts of one chunk: (barcode index, code) numbers, compacted with numpy as they accumulate,
    and the codes of reads without a barcode."""

    def __init__(self, plan, contig):
        self.plan = plan
        self.tests = plan.tests
        self.chunk_code = plan.contig_code(contig)
        self.intervals = plan.intervals.get(contig, ()) if contig != UNPLACED else ()
        self.copies = _Copies(plan.copy_distance) if plan.copy_distance and contig != UNPLACED else None
        self.ids = {}
        self.buffer = array.array("Q")
        self.parts = []
        self.no_barcode = collections.Counter()

    def add(self, view):
        flag = view.flag
        if flag & 0x900 or not view.is_gene_expression:
            return  # a secondary or supplementary record, or another library's read
        tags = view.tags
        record = view.record
        code = 0 if flag & 4 else self.chunk_code
        for bit, test in self.tests:
            if test(flag, tags, record):
                code |= bit
        if self.intervals and not flag & 4:
            start, end = record.reference_start, record.reference_end
            for low, high, bit in self.intervals:
                if start < high and end > low:
                    code |= bit
        barcode = tags.get("CB")
        if barcode is None:
            self.no_barcode[code] += 1
            return
        ids = self.ids
        index = ids.get(barcode)
        if index is None:
            index = ids[barcode] = len(ids)
        self.buffer.append(index << CODE_BITS | code)
        if len(self.buffer) >= COMPACT_AT:
            self._compact()
        if self.copies is not None and not flag & 4:
            umi = tags.get("UB")
            if umi is not None:
                self.copies.add(record, flag, barcode, umi)

    def _compact(self):
        if len(self.buffer):
            keys, counts = np.unique(np.frombuffer(self.buffer, dtype=np.uint64), return_counts=True)
            self.parts.append((keys, counts.astype(np.int64)))
            self.buffer = array.array("Q")
        if len(self.parts) > 1:
            keys = np.concatenate([k for k, _ in self.parts])
            counts = np.concatenate([c for _, c in self.parts])
            unique, inverse = np.unique(keys, return_inverse=True)
            self.parts = [(unique, np.bincount(inverse, weights=counts, minlength=len(unique)).astype(np.int64))]

    def result(self):
        self._compact()
        if self.copies is not None:
            self.copies.flush()
        keys, counts = self.parts[0] if self.parts else (np.zeros(0, np.uint64), np.zeros(0, np.int64))
        barcodes = list(self.ids)
        index = (keys >> np.uint64(CODE_BITS)).astype(np.int64)
        codes = (keys & np.uint64((1 << CODE_BITS) - 1)).astype(np.int64)
        values = self.plan.columns(codes, counts, index, len(barcodes))
        copy_column = self.plan.copy_column
        if self.copies is not None and copy_column is not None:
            position = {b: i for i, b in enumerate(barcodes)}
            for barcode, copies in self.copies.copies.items():
                values[position[barcode], copy_column] += copies
        no_codes = np.fromiter(self.no_barcode.keys(), dtype=np.int64, count=len(self.no_barcode))
        no_counts = np.fromiter(self.no_barcode.values(), dtype=np.int64, count=len(self.no_barcode))
        no_barcode = self.plan.columns(no_codes, no_counts, np.zeros(len(no_codes), np.int64), 1)[0]
        # Read names examined for copies: [without x and y, all].
        unparsed = np.array(
            [self.copies.names_unparsed, self.copies.names_seen] if self.copies is not None else [0, 0],
            dtype=np.int64,
        )
        return (barcodes, values), no_barcode, unparsed


# --- the classes, compiled --------------------------------------------------------------------


class Plan:
    """The classes compiled: bits of the per-record and per-chunk predicates, and how each column
    is made from the codes. Column 0 is every read classified; column k + 1 is class k."""

    def __init__(self, classes, intervals=None, putative_optical_duplicates=False, contig_sets=None):
        self.classes = classes
        intervals = intervals or {}
        contig_sets = DEFAULT_CONTIG_SETS if contig_sets is None else contig_sets
        self.tests, self.bits, self.contig_bits = [], {}, []
        self.intervals = collections.defaultdict(list)
        self.assessed = {}
        self.copy_distance = None
        self.copy_column = None
        for k, rc in enumerate(classes):
            self.assessed[rc.name] = True
            if rc.kind in RECORD_KINDS or rc.kind in ("contig_in", "overlaps_intervals"):
                if len(self.bits) >= CODE_BITS:
                    raise DictionaryError(f"more than {CODE_BITS} classes evaluated per record")
                bit = 1 << len(self.bits)
                self.bits[rc.name] = bit
                if rc.kind in RECORD_KINDS:
                    self.tests.append((bit, record_test(rc)))
                elif rc.kind == "contig_in":
                    # The argument is contig names separated by `|`, or `@<set>` for a set of
                    # contigs the settings name (the mitochondrial contigs).
                    if rc.argument.startswith("@"):
                        if rc.argument[1:] not in contig_sets:
                            raise DictionaryError(
                                f"class {rc.name}: no contig set {rc.argument[1:]!r} in the settings"
                            )
                        names = contig_sets[rc.argument[1:]]
                    else:
                        names = rc.argument.split("|")
                    self.contig_bits.append((frozenset(names), bit))
                else:
                    spans = intervals.get(rc.argument)
                    self.assessed[rc.name] = bool(spans)
                    for text in spans or ():
                        contig, low, high = parse_interval(text)
                        self.intervals[contig].append((low, high, bit))
            elif rc.kind == "putative_optical_duplicate":
                self.assessed[rc.name] = bool(putative_optical_duplicates)
                if putative_optical_duplicates:
                    self.copy_distance = int(rc.argument)
                    self.copy_column = k + 1
            elif rc.kind == "all_of":
                # assessed only when every class it is made of is
                self.assessed[rc.name] = all(
                    self.assessed[part.lstrip("!")] for part in rc.argument.split("&")
                )

    def contig_code(self, contig):
        code = 0
        for contigs, bit in self.contig_bits:
            if contig in contigs:
                code |= bit
        return code

    def mask(self, rc, codes):
        """Which codes the class holds (a boolean array); for putative_optical_duplicate none: its counts are
        added apart."""
        if rc.name in self.bits:
            return (codes & self.bits[rc.name]) != 0
        if rc.kind == "all_of":
            held = np.ones(len(codes), dtype=bool)
            for part in rc.argument.split("&"):
                name = part.lstrip("!")
                other = next(c for c in self.classes if c.name == name)
                this = self.mask(other, codes)
                held &= ~this if part.startswith("!") else this
            return held
        return np.zeros(len(codes), dtype=bool)

    def columns(self, codes, counts, index, n_rows):
        """An int64 array (n_rows, 1 + classes): per row, reads classified and reads per class."""
        out = np.zeros((n_rows, 1 + len(self.classes)), dtype=np.int64)
        if not len(codes):
            return out
        weights = counts.astype(np.float64)
        out[:, 0] = np.bincount(index, weights=weights, minlength=n_rows).astype(np.int64)
        for k, rc in enumerate(self.classes):
            held = self.mask(rc, codes)
            if held.any():
                out[:, k + 1] = np.bincount(index[held], weights=weights[held], minlength=n_rows).astype(np.int64)
        return out


# --- the accumulator --------------------------------------------------------------------------


class Accumulator(_Base):
    tables = (DROPLETS, CAPTURES)
    reads_all_tags = True  # ask the engine for every tag of a record at once

    def __init__(self, settings, inputs, layout):
        super().__init__(settings, inputs, layout)
        path = self.settings.get("dictionary") or DICTIONARY
        self.version, self.classes = read_class_dictionary(path)
        expected = self.settings.get("dictionary_version")
        if expected is not None and str(expected) != self.version:
            raise DictionaryError(f"{path}: version {self.version}, the rule expects {expected}")
        self.plan = Plan(
            self.classes,
            self.settings.get("intervals"),
            bool(self.settings.get("putative_optical_duplicates")),
            self.settings.get("contig_sets"),
        )
        if self.settings.get("population_tables"):
            self.tables = (DROPLETS, CAPTURES, POPULATIONS)
        # An interval on a contig the BAMs do not have (MT against chrM, say) would count no read
        # and still read as assessed: stop instead.
        if layout.bams:
            contigs = {contig for bam in layout.bams for contig in bam.contigs}
            unknown = sorted(contig for contig in self.plan.intervals if contig not in contigs)
            if unknown:
                raise ValueError(
                    "params.qc.reference.read-class-intervals names contigs that are not in the BAM "
                    "header: "
                    + ", ".join(unknown)
                )

    def start_chunk(self, chunk):
        return _Chunk(self.plan, chunk.contig)

    def empty(self):
        return MergedCounts(1 + len(self.classes)), np.zeros(1 + len(self.classes), dtype=np.int64), np.zeros(2, dtype=np.int64)

    def merge(self, merged, result):
        barcodes, no_barcode, unparsed = merged
        part, part_no_barcode, part_unparsed = result
        barcodes.add(part)
        return barcodes, no_barcode + part_no_barcode, unparsed + part_unparsed

    def write(self, merged, context, paths, dictionary):
        barcodes, no_barcode, names = merged
        unparsed, seen = int(names[0]), int(names[1])
        if unparsed:
            logging.info(
                "read classes: %d of %d reads with a barcode and a UMI had a name without x and y",
                unparsed, seen,
            )
        if seen and unparsed == seen:
            # No read name gives a place on a tile (names rewritten by another tool, say), so no
            # copy can be found: the count would read as zero copies, and is left empty instead.
            for rc in self.classes:
                if rc.kind == "putative_optical_duplicate":
                    self.plan.assessed[rc.name] = False
        write_table(self.droplet_frame(barcodes, context, dictionary), paths[DROPLETS], DROPLETS, dictionary)
        write_table(self.class_frame(barcodes, no_barcode, context, dictionary), paths[CAPTURES], CAPTURES, dictionary)
        if POPULATIONS in self.tables:
            frame = self.population_frame(barcodes, no_barcode, context, dictionary)
            write_table(frame, paths[POPULATIONS], POPULATIONS, dictionary)

    def _status_of(self, kind):
        names = [rc.name for rc in self.classes if rc.kind == kind]
        if not names:
            return STATUS_NOT_ASSESSED
        return STATUS_ASSESSED if all(self.plan.assessed[n] for n in names) else STATUS_NOT_ASSESSED

    def droplet_frame(self, merged, context, dictionary):
        columns = [c.column for c in dictionary[DROPLETS]]
        names = [COLUMN_PREFIX + rc.name for rc in self.classes]
        missing = [n for n in ["n_bam_reads_classified"] + names if n not in columns]
        if missing:
            raise ValueError(f"the column dictionary has no row for {missing}: add one per class")
        barcodes = list(context.floor_barcodes)
        if context.status != STATUS_ASSESSED or not barcodes:
            return pd.DataFrame(columns=columns, dtype=object)
        counts = pd.DataFrame(
            merged.array(), index=pd.Index(merged.keys(), dtype=object),
            columns=["n_bam_reads_classified"] + names,
        ).reindex(barcodes, fill_value=0)
        df = pd.DataFrame({"capture_id": context.capture_id, "barcode": barcodes})
        for column in counts.columns:
            df[column] = counts[column].to_numpy(dtype=np.int64)
        exon = df.get(COLUMN_PREFIX + "region_exon")
        intron = df.get(COLUMN_PREFIX + "region_intron")
        if exon is not None and intron is not None:
            transcribed = (exon + intron).to_numpy()
            df["share_bam_reads_intronic"] = np.where(
                transcribed > 0, intron.to_numpy() / np.maximum(transcribed, 1), np.nan
            )
        nuclear = df.get(COLUMN_PREFIX + "region_exon_off_mitochondrial")
        if nuclear is not None and intron is not None:
            transcribed = (nuclear + intron).to_numpy()
            df["share_bam_reads_intronic_off_mitochondrial"] = np.where(
                transcribed > 0, intron.to_numpy() / np.maximum(transcribed, 1), np.nan
            )
        df["read_class_intervals_status"] = self._status_of("overlaps_intervals")
        df["read_class_putative_optical_duplicate_status"] = self._status_of("putative_optical_duplicate")
        unassessed = [COLUMN_PREFIX + rc.name for rc in self.classes if not self.plan.assessed[rc.name]]
        df = df.astype({c: object for c in unassessed})
        for column in unassessed:
            df[column] = None
        for column in columns:
            if column not in df:
                df[column] = None
        return df[columns]

    def class_frame(self, merged, no_barcode, context, dictionary):
        """One row per class, in name order, over every Gene Expression read of the capture."""
        columns = [c.column for c in dictionary[CAPTURES]]
        totals = merged.array().sum(axis=0) + no_barcode if len(merged.keys()) else no_barcode
        rows = []
        for k, rc in enumerate(self.classes):
            row = {"capture_id": context.capture_id, "read_class": rc.name}
            if context.status != STATUS_ASSESSED:
                row["read_class_status"] = context.status
            elif not self.plan.assessed[rc.name]:
                row["read_class_status"] = STATUS_NOT_ASSESSED
            else:
                classified, in_class = int(totals[0]), int(totals[k + 1])
                row.update(
                    {
                        "read_class_status": STATUS_ASSESSED,
                        "n_capture_reads_classified": classified,
                        "n_capture_reads_in_class": in_class,
                        "n_capture_reads_in_class_without_barcode": int(no_barcode[k + 1]),
                        "share_capture_reads_in_class": in_class / classified if classified else None,
                    }
                )
            rows.append(row)
        rows.sort(key=lambda r: r["read_class"])
        return pd.DataFrame([[r.get(c) for c in columns] for r in rows], columns=columns, dtype=object)

    def population_frame(self, merged, no_barcode, context, dictionary):
        """One row per barcode population and class: the class_frame counts summed over the
        population's barcodes (qc_bam_populations.Populations.sum_by_population)."""
        columns = [c.column for c in dictionary[POPULATIONS]]
        sums = None
        if context.status == STATUS_ASSESSED and context.populations is not None:
            sums = context.populations.sum_by_population(merged.keys(), merged.array(), no_barcode)
        rows = []
        for population in qc_bam_populations.POPULATIONS:
            status = qc_bam_populations.population_status(context, population)
            for k, rc in enumerate(self.classes):
                row = {"capture_id": context.capture_id, "barcode_population": population, "read_class": rc.name}
                if status == STATUS_ASSESSED and not self.plan.assessed[rc.name]:
                    row["read_class_population_status"] = STATUS_NOT_ASSESSED
                elif status != STATUS_ASSESSED:
                    row["read_class_population_status"] = status
                else:
                    classified, in_class = int(sums[population][0]), int(sums[population][k + 1])
                    row.update(
                        {
                            "read_class_population_status": STATUS_ASSESSED if classified else STATUS_NO_COVERAGE,
                            "n_population_reads_classified": classified,
                            "n_population_reads_in_class": in_class,
                            "share_population_reads_in_class": in_class / classified if classified else None,
                        }
                    )
                rows.append(row)
        return pd.DataFrame([[r.get(c) for c in columns] for r in rows], columns=columns, dtype=object)
