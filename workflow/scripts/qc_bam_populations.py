"""BAM-pass accumulator: the barcode populations of a capture, which other accumulators sum their
per-barcode counts by, and one table of reads per population.

A barcode's population is set by Cell Ranger's call and the barcode's Gene Expression UMIs, whatever
its reads. Five populations split every Gene Expression read of the capture once:

  cellranger_cells            barcodes of Cell Ranger's cell list
  uncalled_above_umi_window   other barcodes with more UMIs than the ambient UMI window's upper end
  uncalled_in_umi_window      other barcodes with UMIs from the window's lower to its upper end, both
                              ends included
  uncalled_below_umi_window   every other barcode with a CB tag: under the window's lower end, down to
                              no UMI, and barcodes the raw matrix does not list
  no_corrected_barcode        reads without a CB tag: Cell Ranger could not correct their barcode

so their reads sum to the capture's Gene Expression reads. One set cuts across them:

  ambient_rank_window         the barcodes of the ambient profile's rank window
                              (droplets.preprocessing.ambient_rank_window, which qc_droplets writes
                              from the raw matrix with the profile's own window), also those under the
                              UMI floor

The UMI window is params.qc.ambient.umi-window (settings umi_window), which cannot start under the
UMI floor. So every barcode in or above it, and every Cell Ranger cell, has a row in the droplet table,
which gives the call (is_cellranger_cell) and the UMIs (n_umi); a barcode without a row is uncalled and
under the window. The accumulator reads the two tables once, before the pass, and no .h5 file. It reads
no record: the engine's own counts (Gene Expression reads per barcode and without a barcode) give its
table, and the raw matrix's barcode list, which the pass reads for its CB check, gives the count of the
raw matrix's barcodes under the window.

Writes barcode_populations.preprocessing.tsv: one row per population (the five and the set), with its
kind, its UMI bounds, its barcodes in the raw matrix and in the BAM, its reads and their share of the
capture's. Populations.sum_by_population gives any accumulator its per-barcode counts summed by
population.
"""

import numpy as np
import pandas as pd

from qc_bam_pass import Accumulator as _Base
from qc_io import (
    STATUS_ASSESSED,
    STATUS_NOT_ASSESSED,
    STATUS_PRECONDITION_NOT_MET,
    write_table,
)

TABLE = "barcode_populations.preprocessing"
CELLS = "cellranger_cells"
ABOVE = "uncalled_above_umi_window"
INSIDE = "uncalled_in_umi_window"
BELOW = "uncalled_below_umi_window"
NO_BARCODE = "no_corrected_barcode"
RANK_WINDOW = "ambient_rank_window"
# The populations of a barcode, in the order of their codes (Populations.codes).
BARCODED = (CELLS, ABOVE, INSIDE, BELOW)
PARTITION = BARCODED + (NO_BARCODE,)
CROSS_CUT = (RANK_WINDOW,)
POPULATIONS = PARTITION + CROSS_CUT
KIND_PARTITION = "partition"
KIND_CROSS_CUT = "cross_cut"
DEFAULT_UMI_WINDOW = (10, 100)


def check_umi_window(window):
    """(lower, upper) of a UMI window [lower, upper], integers with 0 <= lower <= upper."""
    lower, upper = (int(v) for v in window)
    if not 0 <= lower <= upper:
        raise ValueError(f"the ambient UMI window needs 0 <= lower <= upper, got [{lower}, {upper}]")
    return lower, upper


class Populations:
    """The barcode populations of one capture.

    barcodes, umis and is_cell: the droplet table's barcodes, their Gene Expression UMIs and Cell
    Ranger's call; window_barcodes: the barcodes of the ambient rank window; umi_window: (lower,
    upper), whose lower end is at or above the droplet table's UMI floor; n_raw_matrix_barcodes: the
    raw matrix's barcodes, or None when unknown.
    """

    def __init__(self, barcodes, umis, is_cell, window_barcodes, umi_window, n_raw_matrix_barcodes=None):
        self.index = pd.Index(np.asarray(barcodes, dtype=object))
        if not self.index.is_unique:
            raise ValueError("the droplet table lists a barcode twice")
        self.umis = np.asarray(umis, dtype=np.int64)
        self.is_cell = np.asarray(is_cell, dtype=bool)
        if not len(self.umis) == len(self.is_cell) == len(self.index):
            raise ValueError("the droplet table's barcodes, UMIs and calls differ in length")
        self.lower, self.upper = check_umi_window(umi_window)
        self.code = self._codes(self.umis, self.is_cell)
        self.window = pd.Index(np.asarray(window_barcodes, dtype=object))
        if not self.window.is_unique:
            raise ValueError("the rank window's table lists a barcode twice")
        # The set exists when the raw matrix has at least the window's first rank of barcodes (else
        # the ambient profile is precondition_not_met and its window table has no row).
        self.rank_window_assessed = len(self.window) > 0
        self.n_raw_matrix_barcodes = n_raw_matrix_barcodes

    def _codes(self, umis, is_cell):
        """Codes of BARCODED: 0 a cell, else 1, 2 or 3 as the UMIs lie above, in or below the window."""
        return np.select(
            [is_cell, umis > self.upper, umis >= self.lower], [0, 1, 2], default=3
        ).astype(np.int8)

    def codes(self, keys):
        """The BARCODED code of each barcode of keys. A barcode without a droplet-table row is
        uncalled and under the window: its UMIs are under the UMI floor, or it has none."""
        positions = self.index.get_indexer(pd.Index(np.asarray(list(keys), dtype=object)))
        codes = np.full(len(positions), BARCODED.index(BELOW), dtype=np.int8)
        listed = positions >= 0
        codes[listed] = self.code[positions[listed]]
        return codes

    def in_rank_window(self, keys):
        """Whether each barcode of keys is in the ambient rank window."""
        return self.window.get_indexer(pd.Index(np.asarray(list(keys), dtype=object))) >= 0

    def sum_by_population(self, keys, values, without_barcode):
        """{population: int64 vector of the columns of values summed over its barcodes}. keys: the
        barcodes of the rows of values (each once); without_barcode: the same columns for the reads
        without a barcode (the no_corrected_barcode row), which also give the number of columns. The
        rank window's vector is None when the set does not exist."""
        without_barcode = np.asarray(without_barcode, dtype=np.int64).ravel()
        width = len(without_barcode)
        values = np.asarray(values, dtype=np.int64).reshape(len(keys), width)
        codes = self.codes(keys)
        sums = {
            name: values[codes == code].sum(axis=0, dtype=np.int64) for code, name in enumerate(BARCODED)
        }
        sums[NO_BARCODE] = without_barcode
        sums[RANK_WINDOW] = (
            values[self.in_rank_window(keys)].sum(axis=0, dtype=np.int64)
            if self.rank_window_assessed
            else None
        )
        return sums

    def raw_matrix_barcodes(self):
        """{population: barcodes of the raw matrix in it}. no_corrected_barcode has none (None); the
        rank window is None when the set does not exist; uncalled_below_umi_window is the raw matrix's
        barcodes less the others, None when the raw matrix's count is unknown."""
        counts = np.bincount(self.code, minlength=len(BARCODED))
        found = {name: int(counts[code]) for code, name in enumerate(BARCODED)}
        found[BELOW] = (
            self.n_raw_matrix_barcodes - sum(found[name] for name in (CELLS, ABOVE, INSIDE))
            if self.n_raw_matrix_barcodes is not None
            else None
        )
        found[NO_BARCODE] = None
        found[RANK_WINDOW] = len(self.window) if self.rank_window_assessed else None
        return found

    def umi_bounds(self, population):
        """(lowest, highest) Gene Expression UMIs of an uncalled barcode in a population, None where
        a bound does not apply."""
        if population == ABOVE:
            return self.upper + 1, None
        if population == INSIDE:
            return self.lower, self.upper
        if population == BELOW:
            return (0, self.lower - 1) if self.lower > 0 else (None, None)
        return None, None


def load_populations(droplets, rank_window, umi_window, n_raw_matrix_barcodes=None):
    """The Populations of a capture from its droplet table and its rank window's barcode table."""
    table = pd.read_csv(
        droplets, sep="\t", usecols=["barcode", "is_cellranger_cell", "n_umi"], dtype=str,
        keep_default_na=False,
    )
    if not table.is_cellranger_cell.isin(["true", "false"]).all():
        raise ValueError(f"{droplets}: is_cellranger_cell holds a value other than true and false")
    window = pd.read_csv(rank_window, sep="\t", usecols=["barcode"], dtype=str, keep_default_na=False)
    return Populations(
        table.barcode.to_numpy(), table.n_umi.astype(np.int64).to_numpy(),
        (table.is_cellranger_cell == "true").to_numpy(), window.barcode.to_numpy(), umi_window,
        n_raw_matrix_barcodes,
    )


def population_status(context, population):
    """A population row's status: the pass's when it did not assess the capture, not_assessed when no
    populations were given, precondition_not_met for the rank window when the set does not exist (the
    raw matrix has fewer barcodes than its first rank), else assessed."""
    if context.status != STATUS_ASSESSED:
        return context.status
    if context.populations is None:
        return STATUS_NOT_ASSESSED
    if population == RANK_WINDOW and not context.populations.rank_window_assessed:
        return STATUS_PRECONDITION_NOT_MET
    return STATUS_ASSESSED


class Accumulator(_Base):
    tables = (TABLE,)

    def __init__(self, settings, inputs, layout):
        super().__init__(settings, inputs, layout)
        self.umi_window = check_umi_window(self.settings.get("umi_window", DEFAULT_UMI_WINDOW))
        # Read before the pass, so a fault in an input stops the job before the costly part, and only
        # when there is a BAM (with create-bam: false no input is declared).
        self.barcode_populations = (
            load_populations(self.inputs["droplets"], self.inputs["rank_window"], self.umi_window)
            if layout.bams
            else None
        )

    def start_chunk(self, chunk):
        return None  # no record is read

    def empty(self):
        return None

    def merge(self, merged, result):
        return merged

    def write(self, merged, context, paths, dictionary):
        write_table(population_frame(context, dictionary), paths[TABLE], TABLE, dictionary)


def population_frame(context, dictionary):
    """One row per population: kind, status, bounds, barcodes and reads."""
    columns = [c.column for c in dictionary[TABLE]]
    populations = context.populations
    rows = []
    if context.status == STATUS_ASSESSED and populations is not None:
        if context.layout.barcode_list is not None:
            populations.n_raw_matrix_barcodes = len(context.layout.barcode_list)
        reads = context.barcode_reads
        sums = populations.sum_by_population(
            list(reads.index), reads.to_numpy(dtype=np.int64), [int(context.reads_without_barcode or 0)]
        )
        with_reads = populations.sum_by_population(
            list(reads.index), np.ones(len(reads), dtype=np.int64), [0]
        )
        in_matrix = populations.raw_matrix_barcodes()
        total = int(sum(int(sums[name][0]) for name in PARTITION))
        if total != int(reads.sum()) + int(context.reads_without_barcode or 0):
            raise AssertionError("the populations' reads do not sum to the capture's")
    for name in POPULATIONS:
        row = {
            "capture_id": context.capture_id,
            "barcode_population": name,
            "barcode_population_kind": KIND_PARTITION if name in PARTITION else KIND_CROSS_CUT,
            "barcode_population_status": population_status(context, name),
        }
        if row["barcode_population_status"] == STATUS_ASSESSED:
            lowest, highest = populations.umi_bounds(name)
            n_reads = int(sums[name][0])
            row.update(
                {
                    "barcode_population_umi_lower": lowest,
                    "barcode_population_umi_upper": highest,
                    "n_barcode_population_raw_matrix_barcodes": in_matrix[name],
                    "n_barcode_population_barcodes_with_reads": (
                        None if name == NO_BARCODE else int(with_reads[name][0])
                    ),
                    "n_barcode_population_reads": n_reads,
                    "share_barcode_population_reads": n_reads / total if total else None,
                }
            )
        rows.append(row)
    return pd.DataFrame([[r.get(c) for c in columns] for r in rows], columns=columns, dtype=object)
