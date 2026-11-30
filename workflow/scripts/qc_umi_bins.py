"""Write umi_bins.preprocessing.tsv for one capture.

Counts barcodes, their Gene Expression UMIs and Cell Ranger's cells in bins of Gene Expression UMIs,
over every barcode of the capture's raw feature-barcode matrix, so that what lies under the UMI floor
is counted rather than dropped.

Bins: one for barcodes the raw matrix lists with no Gene Expression UMI (barcodes whose reads gave
no counted molecule and, in a multi capture, barcodes seen only by another library), then one
starting at each edge of BASE_EDGES, with the floor added
as an edge. A bin holds the barcodes with lower <= UMIs <= upper, where upper is the next bin's lower
edge minus one; the last bin has no upper edge. With the default floor of 10 the bins are 0, 1, 2 to
4, 5 to 9, 10 to 19, 20 to 49 and so on up to 100,000 and over. Every bin is written, empty or not,
so each capture has the same rows for a given floor.

Inputs: the raw matrix (.h5) and Cell Ranger's cell barcodes (count/filtered/<capture>/barcodes.tsv.gz).
The raw matrix lists every barcode with a corrected barcode on at least one read, so the table is
blind only to reads whose barcode could not be corrected.
"""

import logging

import numpy as np
import pandas as pd

from qc_io import gex_umis_per_barcode, read_barcode_list, read_gex_matrix, write_table

TABLE = "umi_bins.preprocessing"
BASE_EDGES = (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000)


def bin_lower_edges(umi_floor):
    """Lower edges of the bins: 0 for the zero-UMI bin, then BASE_EDGES with the floor added."""
    if int(umi_floor) < 1:
        raise ValueError(f"the UMI floor must be at least 1, got {umi_floor}")
    return [0] + sorted(set(BASE_EDGES) | {int(umi_floor)})


def umi_bins(capture_id, barcodes, umis, cell_barcodes, umi_floor):
    """The umi_bins table of one capture as a DataFrame, in the dictionary's column order."""
    lower = np.array(bin_lower_edges(umi_floor), dtype=np.int64)
    upper = [int(x) - 1 for x in lower[1:]] + [None]
    which = np.searchsorted(lower, umis, side="right") - 1

    is_cell = np.isin(barcodes, cell_barcodes)
    n_missing = len(set(cell_barcodes)) - int(is_cell.sum())
    if n_missing:
        raise ValueError(
            f"{n_missing} of {len(cell_barcodes)} Cell Ranger cells are not barcodes of the raw matrix"
        )
    n_bins = len(lower)
    n_barcodes = np.bincount(which, minlength=n_bins)
    n_umi = np.zeros(n_bins, dtype=np.int64)
    np.add.at(n_umi, which, umis)
    n_cells = np.bincount(which[is_cell], minlength=n_bins)

    if int(n_barcodes.sum()) != len(barcodes) or int(n_cells.sum()) != len(set(cell_barcodes)):
        raise AssertionError("the bins do not add up to the raw matrix and the cell list")
    return pd.DataFrame(
        {
            "capture_id": capture_id,
            "umi_bin_lower": lower,
            "umi_bin_upper": pd.array(upper, dtype="Int64"),
            "n_barcodes_in_bin": n_barcodes.astype(np.int64),
            "n_umi_in_bin": n_umi,
            "n_cellranger_cells_in_bin": n_cells.astype(np.int64),
            "is_below_floor": lower < int(umi_floor),
        }
    )


def main(raw_matrix, cell_barcodes, output, capture_id, umi_floor):
    matrix = read_gex_matrix(raw_matrix)
    umis = gex_umis_per_barcode(matrix)
    cells = read_barcode_list(cell_barcodes)
    table = umi_bins(capture_id, matrix.barcodes, umis, cells, umi_floor)
    n_rows = write_table(table, output, TABLE)
    logging.info(
        "%s: %d barcodes, %d with a Gene Expression UMI, %d at or above %d UMIs, %d cells; "
        "%d rows written to %s",
        capture_id,
        len(umis),
        int((umis > 0).sum()),
        int((umis >= int(umi_floor)).sum()),
        int(umi_floor),
        len(cells),
        n_rows,
        output,
    )
    return table


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(
        raw_matrix=snakemake.input.raw_matrix,
        cell_barcodes=snakemake.input.cell_barcodes,
        output=snakemake.output.table,
        capture_id=snakemake.wildcards.capture,
        umi_floor=snakemake.params.umi_floor,
    )
