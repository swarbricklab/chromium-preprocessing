"""Write captures.preprocessing.cells.tsv: one row per capture with medians over Cell Ranger's cells.

Every value is the median, over the barcodes Cell Ranger called cells (is_cellranger_cell in the
droplet table), of a column that a per-barcode table of the capture already holds:

  - from droplets.preprocessing: n_umi, n_genes, n_reads, n_molecules_off_mitochondrial and
    share_umi_mitochondrial;
  - from the BAM pass, when the run builds it: share_bam_reads_unmapped
    (droplets.preprocessing.mismatches) and, with the read classes, share_bam_reads_intronic_off_mitochondrial
    (droplets.preprocessing.read_classes).

The median is the ordinary one: the middle value of the cells that have a value, or the mean of the
two middle values when their number is even. A cell with no value (an empty share, or no row in a
BAM-pass table because it has fewer reads than the pass's floor) is left out, and the row counts the
cells that had one. A group of columns whose source was not built, or which holds no called cell, is
empty with a status, never zero.
"""

import logging

import numpy as np
import pandas as pd

from qc_io import (
    STATUS_ASSESSED,
    STATUS_BAM_NOT_PRODUCED,
    STATUS_NO_COVERAGE,
    STATUS_NOT_ASSESSED,
    write_table,
)

TABLE = "captures.preprocessing.cells"
# Columns of the droplet table summarised, in the order of the output's median columns.
DROPLET_COLUMNS = (
    "n_umi",
    "n_genes",
    "n_reads",
    "n_molecules_off_mitochondrial",
    "share_umi_mitochondrial",
)
MISMATCH_COLUMN = "share_bam_reads_unmapped"
READ_CLASS_COLUMN = "share_bam_reads_intronic_off_mitochondrial"


def median_column(column):
    """The output column that holds the median of a per-barcode column."""
    return "median_{}_of_cells".format(column)


def median(values):
    """The median of the values that are not missing (the mean of the two middle ones for an even
    number), as a float; None when no value is left."""
    values = pd.to_numeric(pd.Series(values, dtype=object), errors="raise").dropna()
    if values.empty:
        return None
    return float(np.median(values.to_numpy(dtype=np.float64)))


def read_columns(path, columns, capture_id):
    """The barcode and the named columns of a per-barcode table, numeric columns as numbers with
    NaN for an empty value, after checking that every row belongs to the capture."""
    frame = pd.read_csv(
        path,
        sep="\t",
        usecols=["capture_id", "barcode"] + list(columns),
        dtype=str,
        keep_default_na=False,
        na_values=[],
        quoting=3,
    )
    ids = set(frame["capture_id"])
    if ids - {capture_id}:
        raise ValueError(
            "{}: rows of capture {} where {} was expected".format(
                path, sorted(ids - {capture_id}), capture_id
            )
        )
    for column in columns:
        if column.startswith("is_"):
            continue
        frame[column] = pd.to_numeric(frame[column].replace("", np.nan), errors="raise")
    return frame


def bam_group(cells, table, column, status):
    """(status, number of cells with a value, median) of one BAM-pass column over the cells.

    status is the capture's status for the table's source: assessed (table is a frame of barcode and
    column), or the word that says why the source was not read, in which case table is None. Under
    assessed, a capture whose cells have no value says no_coverage."""
    if status != STATUS_ASSESSED:
        return status, None, None
    values = table.loc[table["barcode"].isin(cells), column].dropna()
    if values.empty:
        return STATUS_NO_COVERAGE, None, None
    return STATUS_ASSESSED, int(len(values)), median(values)


def summarise(capture_id, droplets, mismatches=None, mismatches_status=STATUS_NOT_ASSESSED,
              read_classes=None, read_classes_status=STATUS_NOT_ASSESSED):
    """The capture's row as a one-row DataFrame.

    droplets: the droplet table's barcode, is_cellranger_cell and DROPLET_COLUMNS; mismatches and
    read_classes: frames of barcode and the BAM-pass column, or None with the status that says why
    (not_assessed, bam_not_produced or the BAM pass's own status)."""
    is_cell = droplets["is_cellranger_cell"].astype(str)
    if set(is_cell) - {"true", "false"}:
        raise ValueError("is_cellranger_cell holds a value other than true or false")
    cells_frame = droplets.loc[is_cell == "true"]
    cells = set(cells_frame["barcode"])
    row = {"capture_id": capture_id}
    row["cells_summary_status"] = STATUS_ASSESSED if len(cells_frame) else STATUS_NO_COVERAGE
    row["n_cellranger_cells_summarised"] = len(cells_frame)
    for column in DROPLET_COLUMNS:
        row[median_column(column)] = median(cells_frame[column]) if len(cells_frame) else None
    if not cells:
        # No called cell: the BAM-pass groups are assessed over nothing.
        if mismatches_status == STATUS_ASSESSED:
            mismatches_status = STATUS_NO_COVERAGE
        if read_classes_status == STATUS_ASSESSED:
            read_classes_status = STATUS_NO_COVERAGE
    status, n, value = bam_group(cells, mismatches, MISMATCH_COLUMN, mismatches_status)
    row["cells_mismatches_status"] = status
    row["n_cellranger_cells_with_share_bam_reads_unmapped"] = n
    row[median_column(MISMATCH_COLUMN)] = value
    status, n, value = bam_group(cells, read_classes, READ_CLASS_COLUMN, read_classes_status)
    row["cells_read_classes_status"] = status
    row["n_cellranger_cells_with_share_bam_reads_intronic_off_mitochondrial"] = n
    row[median_column(READ_CLASS_COLUMN)] = value
    return pd.DataFrame([row], dtype=object)


def bam_pass_status(path):
    """The capture's bam_pass_status from captures.preprocessing.bam_pass."""
    frame = pd.read_csv(
        path, sep="\t", usecols=["bam_pass_status"], dtype=str, keep_default_na=False, quoting=3
    )
    if len(frame) != 1:
        raise ValueError("{}: {} rows, one expected".format(path, len(frame)))
    return frame["bam_pass_status"].iloc[0]


def main(capture_id, droplets_path, output, bam_pass=None, mismatches=None, read_classes=None,
         bam_status=STATUS_NOT_ASSESSED, read_classes_off_status=STATUS_NOT_ASSESSED):
    """Read the capture's tables and write its row. bam_pass, mismatches and read_classes are paths
    or None; bam_status is the word for the BAM-pass groups when bam_pass is None (not_assessed or
    bam_not_produced), and read_classes_off_status the word for the read-class group when
    read_classes is None."""
    droplets = read_columns(droplets_path, ("is_cellranger_cell",) + DROPLET_COLUMNS, capture_id)
    mismatch_frame = read_class_frame = None
    mismatches_status = bam_status
    read_classes_status = bam_status if bam_pass is None else read_classes_off_status
    if bam_pass is not None:
        pass_status = bam_pass_status(bam_pass)
        mismatches_status = pass_status
        if pass_status == STATUS_ASSESSED:
            mismatch_frame = read_columns(mismatches, (MISMATCH_COLUMN,), capture_id)
        if read_classes is not None:
            read_classes_status = pass_status
            if pass_status == STATUS_ASSESSED:
                read_class_frame = read_columns(read_classes, (READ_CLASS_COLUMN,), capture_id)
    frame = summarise(
        capture_id,
        droplets,
        mismatches=mismatch_frame,
        mismatches_status=mismatches_status,
        read_classes=read_class_frame,
        read_classes_status=read_classes_status,
    )
    write_table(frame, output, TABLE)
    logging.info(
        "%s: %d cells, statuses %s, %s, %s",
        capture_id,
        frame["n_cellranger_cells_summarised"].iloc[0],
        frame["cells_summary_status"].iloc[0],
        frame["cells_mismatches_status"].iloc[0],
        frame["cells_read_classes_status"].iloc[0],
    )
    return frame


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]), level=logging.INFO, format="%(levelname)s %(message)s"
    )
    main(
        capture_id=snakemake.wildcards.capture,
        droplets_path=snakemake.input.droplets,
        output=snakemake.output.table,
        bam_pass=snakemake.input.get("bam_pass"),
        mismatches=snakemake.input.get("mismatches"),
        read_classes=snakemake.input.get("read_classes"),
        bam_status=snakemake.params.bam_status,
        read_classes_off_status=snakemake.params.read_classes_off_status,
    )
