"""The ambient profile of one capture over a window of UMI counts: a second descriptive profile of its
ambient RNA, beside the profile over Cell Ranger's rank window (qc_ambient.py).

  - The window. The barcodes of the raw matrix that Cell Ranger did not call a cell and whose Gene
    Expression UMIs lie from min to max, both included (params.qc.ambient.umi-window, [min, max]).
    A Cell Ranger cell inside that range is left out and counted apart. Nothing else is left out:
    satellite barcodes, phantom cells of index hopping and barcodes rich in mitochondrial RNA stay in
    the window, and other tables flag them per barcode. min may not be under the UMI floor
    (check_umi_window), so every barcode of the window is a droplet candidate with a row in the
    droplet table, which flags it (is_in_ambient_umi_window).
  - The profile. Each Gene Expression gene's UMIs summed over the window's barcodes, as counted, not
    smoothed. Genes are ranked as in qc_ambient.py (by UMIs, most first, ties by gene_id in C order),
    and the commonest genes are the first N (the module constant ambient_commonest_genes). The gene
    table lists every Gene Expression gene, with zeros, and each gene's share of the UMIs pooled over
    Cell Ranger's cells.

Status of the profile (one word for the capture):
  assessed      the window holds at least one barcode, and so at least one UMI
  no_coverage   the window holds no barcode
Under no_coverage the gene table has no row and the commonest-gene counts and shares are empty; the
window's barcode and UMI counts are written as 0.

The windows of other tools are credited, not followed: Cell Ranger's second cell-calling step takes its
ambient barcodes by rank, DropletUtils' emptyDrops takes the barcodes of 100 UMIs or fewer and SoupX's
default soup range is 1 to 99 UMIs. The default here, 10 to 100, is the default of sc_pileup's
empties.umi_window, so that the two can be set alike.

API (qc_droplets.py calls these; tests in .tests/unit/test_qc_ambient_umi_window.py):
  check_umi_window(window, umi_floor) -> (min, max)
  build_profile(counts, gex_umis, is_cell, gene_ids, window, n_commonest) -> UmiWindowProfile
  droplet_columns(profile, rows) -> {column: values}
  gene_table(capture_id, profile, features, cell_gene_umis) -> DataFrame
  capture_table(capture_id, profile, mitochondrial, gex_umis) -> DataFrame
"""

import collections

import numpy as np
import pandas as pd

import qc_ambient
from qc_io import STATUS_ASSESSED, STATUS_NO_COVERAGE

GENE_TABLE = "genes.preprocessing.ambient_umi_window"
CAPTURE_TABLE = "captures.preprocessing.ambient_umi_window"
UMI_WINDOW_DEFAULT = (10, 100)

UmiWindowProfile = collections.namedtuple(
    "UmiWindowProfile",
    "status min_umi max_umi in_window n_cells_in_range gene_umis gene_order n_commonest_setting",
)
UmiWindowProfile.__doc__ = """A capture's ambient profile over a UMI window (build_profile).

status: assessed or no_coverage; min_umi, max_umi: the window, both included; in_window: True per
raw-matrix barcode in the window (not a Cell Ranger cell, UMIs in range); n_cells_in_range: Cell
Ranger cells with UMIs in range, left out; gene_umis: UMIs in the window per Gene Expression feature;
gene_order: positions of the features with a UMI in the window, in rank order; n_commonest_setting: N
of the commonest genes.
"""


def _is_whole(value):
    return isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_))


def check_umi_window(window, umi_floor):
    """(min, max) of a configured window, checked: two whole numbers with umi_floor <= min <= max. A
    window that starts under the UMI floor is refused, since barcodes under the floor have no row in
    the droplet table and the window's flag there would miss them."""
    if isinstance(window, (str, bytes)) or len(window) != 2 or not all(_is_whole(v) for v in window):
        raise ValueError(f"the ambient UMI window is two whole numbers [min, max], got {window!r}")
    low, high = int(window[0]), int(window[1])
    if low > high:
        raise ValueError(f"the ambient UMI window [{low}, {high}] starts above its end")
    if low < int(umi_floor):
        raise ValueError(
            f"the ambient UMI window starts at {low} UMIs, under the UMI floor of {int(umi_floor)}: "
            "a barcode under the floor has no row in the droplet table. Set the window's first value "
            "(params.qc.ambient.umi-window) to the floor (params.qc.umi-floor) or above, or lower the floor"
        )
    return low, high


def build_profile(counts, gex_umis, is_cell, gene_ids, window, n_commonest):
    """The profile over a checked window (check_umi_window). counts: the raw matrix's Gene Expression
    counts (scipy CSC, genes by barcodes); gex_umis: UMIs per barcode; is_cell: Cell Ranger cell per
    barcode; gene_ids: the matrix's genes; n_commonest: N of the commonest genes."""
    n_commonest = int(n_commonest)
    if n_commonest < 1:
        raise ValueError(f"the number of the ambient profile's commonest genes must be at least 1, got {n_commonest}")
    if len(set(gene_ids)) != len(gene_ids):
        raise ValueError("the raw matrix lists a Gene Expression gene_id twice")
    low, high = window
    gex_umis = np.asarray(gex_umis, dtype=np.int64)
    is_cell = np.asarray(is_cell, dtype=bool)
    in_range = (gex_umis >= low) & (gex_umis <= high)
    in_window = in_range & ~is_cell
    columns = np.flatnonzero(in_window)
    gene_umis = np.asarray(counts[:, columns].sum(axis=1), dtype=np.int64).ravel()
    status = STATUS_ASSESSED if gene_umis.sum() > 0 else STATUS_NO_COVERAGE
    order = (
        qc_ambient.order_genes(gene_umis, gene_ids) if status == STATUS_ASSESSED else np.zeros(0, np.int64)
    )
    return UmiWindowProfile(
        status, low, high, in_window, int(np.count_nonzero(in_range & is_cell)), gene_umis, order, n_commonest
    )


def droplet_columns(profile, rows):
    """The droplet table's flag of the window, for the barcodes at positions `rows` of the raw matrix."""
    return {"is_in_ambient_umi_window": profile.in_window[np.asarray(rows)]}


def gene_table(capture_id, profile, features, cell_gene_umis):
    """One row per Gene Expression gene of the raw matrix when the profile is assessed, and no row
    otherwise: its name, its UMIs in the window and their share of the window's UMIs, its rank,
    whether it is one of the commonest genes, and its share of the UMIs pooled over Cell Ranger's
    cells. A gene with no UMI in the window has 0 UMIs, a share of 0 and no rank."""
    if len(features) != len(profile.gene_umis) or len(cell_gene_umis) != len(profile.gene_umis):
        raise ValueError("the features and the profile's gene counts differ in length")
    n = len(profile.gene_umis) if profile.status == STATUS_ASSESSED else 0
    order = profile.gene_order
    rank = pd.array([pd.NA] * n, dtype="Int64")
    commonest = np.zeros(n, dtype=bool)
    if n:
        rank[order] = np.arange(1, len(order) + 1, dtype=np.int64)
        commonest[order[: profile.n_commonest_setting]] = True
    umis = profile.gene_umis[:n]
    total = int(profile.gene_umis.sum())
    return pd.DataFrame(
        {
            "capture_id": capture_id,
            "gene_id": features["gene_id"].to_numpy()[:n],
            "ambient_umi_window_gene_name": features["gene_name"].to_numpy()[:n],
            "n_ambient_umi_window_umi_on_gene": umis,
            "share_ambient_umi_window_umi_on_gene": qc_ambient._share(umis, np.full(n, total)),
            "ambient_umi_window_rank_of_gene": rank,
            "is_ambient_umi_window_commonest_gene": commonest,
            "share_cells_umi_on_gene_beside_ambient_umi_window": qc_ambient.cells_gene_shares(cell_gene_umis)[:n],
        },
        index=pd.RangeIndex(n),
    )


def capture_table(capture_id, profile, mitochondrial, gex_umis):
    """The capture's row: the window, its barcodes and UMIs, the Cell Ranger cells left out of it, the
    share of its UMIs from barcodes above 100 UMIs, and the profile's mitochondrial share and
    commonest genes. mitochondrial: True per Gene Expression feature of the mitochondrial gene set."""
    in_window = profile.in_window
    n_barcodes = int(np.count_nonzero(in_window))
    total = int(profile.gene_umis.sum())
    assessed = profile.status == STATUS_ASSESSED
    commonest = profile.gene_order[: profile.n_commonest_setting]
    mitochondrial = np.asarray(mitochondrial, dtype=bool)
    row = {
        "capture_id": capture_id,
        "ambient_umi_window_profile_status": profile.status,
        "ambient_umi_window_min_umi": profile.min_umi,
        "ambient_umi_window_max_umi": profile.max_umi,
        "n_barcodes_in_ambient_umi_window": n_barcodes,
        "n_umi_in_ambient_umi_window": total,
        "mean_umi_per_ambient_umi_window_barcode": total / n_barcodes if n_barcodes else None,
        "n_cellranger_cells_in_ambient_umi_window_range": profile.n_cells_in_range,
        "share_ambient_umi_window_umi_from_barcodes_above_100_umi": (
            qc_ambient.share_from_barcodes_above(gex_umis, in_window) if assessed else None
        ),
        "n_ambient_umi_window_commonest_genes": len(commonest) if assessed else None,
        "n_mitochondrial_ambient_umi_window_commonest_genes": (
            int(mitochondrial[commonest].sum()) if assessed else None
        ),
        "share_ambient_umi_window_umi_mitochondrial": (
            profile.gene_umis[mitochondrial].sum() / total if assessed else None
        ),
        "share_ambient_umi_window_umi_commonest_genes": (
            profile.gene_umis[commonest].sum() / total if assessed else None
        ),
    }
    table = pd.DataFrame([row])
    for column in table.columns:
        if column.startswith("n_") or column in ("ambient_umi_window_min_umi", "ambient_umi_window_max_umi"):
            table[column] = table[column].astype("Int64")
    return table
