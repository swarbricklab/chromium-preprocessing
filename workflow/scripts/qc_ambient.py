"""The ambient profile of one capture: a descriptive profile of its ambient RNA over a stated window of
UMI ranks, each gene's rank in it, and per barcode the UMIs on the profile's commonest genes.

Cell Ranger's second cell-calling step builds its ambient profile from the barcodes at fixed ranks
by Gene Expression UMIs (cell_calling.get_empty_drops_range in Cell Ranger 9.0.1), chosen by rank
alone. It orders the barcodes with numpy's default argsort, which is not stable, so which of several
barcodes tied at a bound's UMI count fall inside its set depends on the sort implementation and on the
CPU. This profile is not that set. It is defined here so that it does not depend on either:

  - The window. Barcodes of the raw matrix are ordered by Gene Expression UMIs, most first, and ties
    are broken by the barcode string in C (byte) order. The window holds the barcodes at ranks
    first_rank to last_rank of that order, counted from 1 and both included. A barcode with no UMI
    can sit in the window; it adds nothing to the profile. The bounds are the ones Cell Ranger 9.0.1
    uses for the capture's chemistry (chemistry_rank_window: ranks 45,001 to 90,000 for most
    chemistries, 80,001 to 160,000 for HT, 3' v4 and 5' v3, and 4,501 to 9,000 for 3' v3 LT), or
    params.qc.ambient.rank-window. A raw matrix with fewer barcodes than last_rank gives a window that
    ends at its last barcode, and one with fewer than first_rank gives an empty window.
  - The profile. Each Gene Expression gene's UMIs summed over the window's barcodes, as counted.
    Cell Ranger smooths its profile (Simple Good-Turing) before testing; this one is not smoothed.
  - The gene ranks. Genes with at least one UMI in the window, ordered by those UMIs, most first, with
    ties broken by gene_id in C order; the rank is the position in that order, counted from 1. The
    commonest genes are the first N of that order (the module constant ambient_commonest_genes), or
    every gene with a UMI in the window when there are fewer. The gene table lists every Gene
    Expression gene: one with no UMI in the window has 0 UMIs and no rank. Beside each gene's share
    of the profile it gives the gene's share of the UMIs pooled over Cell Ranger's cells
    (cells_gene_shares), so the two can be read side by side.
  - Two capture values read the window against UMI counts: the share of its UMIs from barcodes above
    100 UMIs (EMPTYDROPS_LOWER_UMIS, the bound under which DropletUtils' emptyDrops takes barcodes
    as ambient), and its barcodes at or above the UMI floor, which are the ones with a row in the
    droplet table.

Status of the profile (one word for the capture; the droplet table's ambient profile columns carry it too):
  assessed               the window holds at least one Gene Expression UMI
  no_coverage            the window holds barcodes, none with a Gene Expression UMI
  precondition_not_met   the raw matrix has fewer barcodes than the window's first rank
Under the last two the gene table has no row and the commonest-gene counts and shares are empty;
the window's barcode and UMI counts are written (0 for an empty window), and the bound values are
empty under precondition_not_met.

The chemistry is the description of the run's chemistry as Cell Ranger's cell calling reads it: the
only chemistry definition in the molecule file's metrics_json, or the Gene Expression one when there
are several (cellranger.chemistry.get_primary_chemistry_def), else metrics_json's
chemistry_description. Probe or OCM barcodes, which multiply Cell Ranger's window, are not read: this
module builds no table for OCM runs and runs no Flex chemistry. A description that is not in the
lists below, or an empty one, gets ranks 45,001 to 90,000.

API (qc_droplets.py calls these; tests in .tests/unit/test_qc_ambient.py):
  chemistry_rank_window(description) -> (first_rank, last_rank)
  read_chemistry(molecule_info) -> str
  check_rank_window(window) -> None or {"first_rank": int, "last_rank": int}
  rank_window(umis, barcodes, first_rank, last_rank) -> RankWindow
  build_profile(counts, gex_umis, barcodes, gene_ids, chemistry, rank_window_setting, n_commonest)
      -> AmbientProfile
  droplet_columns(profile, counts, gex_umis, rows) -> {column: values}
  gene_table(capture_id, profile, features, cell_gene_umis) -> DataFrame
  capture_table(capture_id, profile, mitochondrial, gex_umis, umi_floor) -> DataFrame
  cells_gene_shares(cell_gene_umis) -> array
  share_from_barcodes_above(gex_umis, in_window, umis) -> float or None
"""

import collections
import json

import numpy as np
import pandas as pd

from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_NO_COVERAGE,
    STATUS_PRECONDITION_NOT_MET,
)

GENE_TABLE = "genes.preprocessing.ambient_rank_window"
CAPTURE_TABLE = "captures.preprocessing.ambient_rank_window"
COMMONEST_GENES_DEFAULT = 20
BOUNDS_FROM_CHEMISTRY = "chemistry"
BOUNDS_FROM_CONFIG = "config"

# Chemistry descriptions of Cell Ranger 9.0.1 (lib/python/cellranger/chemistry_defs.json) that
# cell_calling.get_empty_drops_range does not give its default window of 90,000 partitions. With
# no probe barcodes, the window is ranks n // 2 + 1 to n for n partitions.
LT_CHEMISTRIES = frozenset(["Single Cell 3' v3 LT"])  # CHEMISTRY_SC3P_LT: 9,000
WIDE_CHEMISTRIES = frozenset(  # HT_CHEMISTRIES, SC3P_V4_CHEMISTRIES, SC5P_V3_CHEMISTRIES: 160,000
    [
        "Single Cell 3' v3 HT (polyA)",
        "Single Cell 3' v3 HT (CS1)",
        "Single Cell 5' HT",
        "Single Cell 3' v4 (polyA)",
        "Single Cell 3' v4 (CS1)",
        "Single Cell 3' v4 (polyA) OCM",
        "Single Cell 3' v4 (CS1) OCM",
        "Single Cell 5' PE v3",
        "Single Cell 5' R2-only v3",
        "Single Cell 5' R2-only OCM v3",
        "Single Cell 5' R1-only v3",
    ]
)
PARTITIONS_LT, PARTITIONS_WIDE, PARTITIONS_DEFAULT = 9_000, 160_000, 90_000
# DropletUtils emptyDrops' lower: it takes the barcodes with this many Gene Expression UMIs or fewer as
# ambient. A capture row gives the share of a window's UMIs from barcodes above it.
EMPTYDROPS_LOWER_UMIS = 100

RankWindow = collections.namedtuple(
    "RankWindow",
    "first_rank last_rank in_window n_with_umi umi_at_first n_tied_at_first "
    "n_tied_at_first_in_window umi_at_last n_tied_at_last n_tied_at_last_in_window",
)
RankWindow.__doc__ = """The barcodes at ranks first_rank to last_rank (rank_window).

in_window: True per barcode inside the window. n_with_umi: barcodes inside the window with at least
one UMI. umi_at_first and umi_at_last: the UMIs of the barcodes
at the window's first rank and at its last rank (the raw matrix's last barcode when it ends inside
the window). n_tied_at_first: barcodes of the raw matrix with exactly umi_at_first UMIs, and
n_tied_at_first_in_window: how many of them the tie rule puts inside the window; the same for the
last rank. All six are None when the window is empty.
"""

AmbientProfile = collections.namedtuple(
    "AmbientProfile",
    "status chemistry bounds_source window gene_umis gene_order n_commonest_setting",
)
AmbientProfile.__doc__ = """A capture's ambient profile (build_profile).

status: assessed, no_coverage or precondition_not_met; chemistry: the description read; bounds_source:
chemistry or config; window: a RankWindow; gene_umis: UMIs in the window per Gene Expression feature
(the matrix's feature order); gene_order: positions of the features with at least one UMI in the
window, in rank order; n_commonest_setting: N of the commonest genes.
"""


def chemistry_rank_window(description):
    """The ranks (first, last, counted from 1) of Cell Ranger 9.0.1's ambient barcodes for a
    chemistry description, as cell_calling.get_empty_drops_range gives them without probe barcodes:
    the barcodes it takes are bc_order[::-1][n // 2:n] for n partitions."""
    if description in LT_CHEMISTRIES:
        partitions = PARTITIONS_LT
    elif description in WIDE_CHEMISTRIES:
        partitions = PARTITIONS_WIDE
    else:
        partitions = PARTITIONS_DEFAULT
    return partitions // 2 + 1, partitions


def read_chemistry(molecule_info):
    """The chemistry description Cell Ranger's cell calling reads, from the molecule file's
    metrics_json ("" when the file records none)."""
    import h5py

    with h5py.File(molecule_info, "r") as handle:
        if "metrics_json" not in handle:
            return ""
        metrics = json.loads(handle["metrics_json"][()])
    definitions = metrics.get("chemistry_defs") or {}
    primary = None
    if len(definitions) == 1:
        primary = next(iter(definitions.values()))
    elif GENE_EXPRESSION in definitions:
        primary = definitions[GENE_EXPRESSION]
    description = (primary or {}).get("description") or metrics.get("chemistry_description") or ""
    return str(description)


def check_rank_window(window):
    """A configured window, checked: None (the chemistry's bounds) or a mapping with first_rank and
    last_rank, integers with 1 <= first_rank <= last_rank."""
    if window is None:
        return None
    first, last = int(window["first_rank"]), int(window["last_rank"])
    if not 1 <= first <= last:
        raise ValueError(
            f"the ambient profile's rank window needs 1 <= first rank <= last rank, got {first} and {last}"
        )
    return {"first_rank": first, "last_rank": last}


def rank_window(umis, barcodes, first_rank, last_rank):
    """The barcodes at ranks first_rank to last_rank, with barcodes ordered by UMIs, most first, and
    ties broken by barcode in C order. Only the barcodes tied at a bound's count are sorted by name,
    so the result is the same as a full sort and does not depend on the order of the barcodes."""
    umis = np.asarray(umis, dtype=np.int64)
    barcodes = np.asarray(barcodes)
    n = len(umis)
    start, stop = first_rank - 1, min(last_rank, n)  # positions [start, stop) of the order
    in_window = np.zeros(n, dtype=bool)
    if start >= stop:
        return RankWindow(first_rank, last_rank, in_window, 0, None, None, None, None, None, None)
    descending = np.sort(umis)[::-1]
    at_first, at_last = int(descending[start]), int(descending[stop - 1])
    in_window[(umis < at_first) & (umis > at_last)] = True
    ties = {}
    for value in sorted({at_first, at_last}):
        tied = np.flatnonzero(umis == value)
        tied = tied[np.argsort(barcodes[tied], kind="stable")]
        position = int(np.count_nonzero(umis > value)) + np.arange(len(tied))
        inside = (position >= start) & (position < stop)
        in_window[tied[inside]] = True
        ties[value] = (len(tied), int(inside.sum()))
    if int(in_window.sum()) != stop - start:
        raise AssertionError(f"the window holds {int(in_window.sum())} barcodes, not {stop - start}")
    return RankWindow(
        first_rank,
        last_rank,
        in_window,
        int(np.count_nonzero(in_window & (umis > 0))),
        at_first,
        ties[at_first][0],
        ties[at_first][1],
        at_last,
        ties[at_last][0],
        ties[at_last][1],
    )


def order_genes(gene_umis, gene_ids):
    """Positions of the features with at least one UMI, by UMIs, most first, ties by gene_id in C
    order."""
    gene_umis = np.asarray(gene_umis, dtype=np.int64)
    present = np.flatnonzero(gene_umis > 0)
    ids = np.asarray(gene_ids)[present]
    id_rank = np.empty(len(present), dtype=np.int64)
    id_rank[np.argsort(ids, kind="stable")] = np.arange(len(present))
    return present[np.lexsort((id_rank, -gene_umis[present]))]


def build_profile(counts, gex_umis, barcodes, gene_ids, chemistry, rank_window_setting, n_commonest):
    """The ambient profile of a capture. counts: the raw matrix's Gene Expression counts (scipy CSC,
    genes by barcodes); gex_umis: UMIs per barcode; barcodes and gene_ids: the matrix's axes;
    chemistry: the description read (read_chemistry); rank_window_setting: None or a checked window
    (check_rank_window); n_commonest: N of the commonest genes."""
    n_commonest = int(n_commonest)
    if n_commonest < 1:
        raise ValueError(f"the number of the ambient profile's commonest genes must be at least 1, got {n_commonest}")
    if rank_window_setting is None:
        first, last = chemistry_rank_window(chemistry)
        source = BOUNDS_FROM_CHEMISTRY
    else:
        first, last = rank_window_setting["first_rank"], rank_window_setting["last_rank"]
        source = BOUNDS_FROM_CONFIG
    if len(set(gene_ids)) != len(gene_ids):
        raise ValueError("the raw matrix lists a Gene Expression gene_id twice")
    window = rank_window(gex_umis, barcodes, first, last)
    columns = np.flatnonzero(window.in_window)
    gene_umis = np.asarray(counts[:, columns].sum(axis=1), dtype=np.int64).ravel()
    if not len(columns):
        status = STATUS_PRECONDITION_NOT_MET
    elif gene_umis.sum() == 0:
        status = STATUS_NO_COVERAGE
    else:
        status = STATUS_ASSESSED
    order = order_genes(gene_umis, gene_ids) if status == STATUS_ASSESSED else np.zeros(0, np.int64)
    return AmbientProfile(status, chemistry, source, window, gene_umis, order, n_commonest)


def commonest_genes(profile):
    """Positions of the profile's commonest genes: the first N of the rank order."""
    return profile.gene_order[: profile.n_commonest_setting]


def _share(numerator, denominator):
    numerator = np.asarray(numerator, dtype=np.float64)
    denominator = np.asarray(denominator, dtype=np.float64)
    out = np.full(numerator.shape, np.nan)
    np.divide(numerator, denominator, out=out, where=denominator > 0)
    return out


def droplet_columns(profile, counts, gex_umis, rows):
    """The droplet table's ambient profile columns for the barcodes at positions `rows` of the raw matrix: UMIs
    on the profile's commonest genes and their share of the barcode's UMIs (both empty unless the
    profile is assessed; the share is also empty for a barcode with no UMI), membership of the
    window, and the profile's status."""
    rows = np.asarray(rows)
    if profile.status == STATUS_ASSESSED:
        indicator = np.zeros(counts.shape[0], dtype=np.int64)
        indicator[commonest_genes(profile)] = 1
        on_commonest = np.asarray(counts.T @ indicator, dtype=np.int64).ravel()[rows]
        n_umi = pd.array(on_commonest, dtype="Int64")
        share = _share(on_commonest, np.asarray(gex_umis)[rows])
    else:
        n_umi = pd.array([None] * len(rows), dtype="Int64")
        share = np.full(len(rows), np.nan)
    return {
        "n_umi_ambient_commonest_genes": n_umi,
        "share_umi_ambient_commonest_genes": share,
        "is_in_ambient_rank_window": profile.window.in_window[rows],
        "ambient_commonest_genes_status": profile.status,
    }


def cells_gene_shares(cell_gene_umis):
    """Each gene's share of the Gene Expression UMIs pooled over Cell Ranger's cells (cell_gene_umis:
    UMIs per gene summed over the cells); NaN for every gene when the cells hold no UMI."""
    cell_gene_umis = np.asarray(cell_gene_umis, dtype=np.int64)
    return _share(cell_gene_umis, np.full(len(cell_gene_umis), int(cell_gene_umis.sum())))


def share_from_barcodes_above(gex_umis, in_window, umis=EMPTYDROPS_LOWER_UMIS):
    """The share of a window's Gene Expression UMIs held by its barcodes with more than `umis` UMIs, or
    None when the window holds no UMI."""
    gex_umis = np.asarray(gex_umis, dtype=np.int64)
    in_window = np.asarray(in_window, dtype=bool)
    total = int(gex_umis[in_window].sum())
    if not total:
        return None
    return int(gex_umis[in_window & (gex_umis > umis)].sum()) / total


def gene_table(capture_id, profile, features, cell_gene_umis):
    """One row per Gene Expression gene of the raw matrix when the profile is assessed, and no row
    otherwise: its name, its UMIs in the window, their share of the window's UMIs, its rank and
    whether it is one of the commonest genes, and its share of the UMIs pooled over Cell Ranger's
    cells. A gene with no UMI in the window has 0 UMIs, a share of 0, no rank, and is not a commonest
    gene: every gene is listed, so an absent row never stands for a zero. features: the matrix's Gene
    Expression features (gene_id, gene_name); cell_gene_umis: UMIs per gene over the cells."""
    if len(features) != len(profile.gene_umis) or len(cell_gene_umis) != len(profile.gene_umis):
        raise ValueError("the features and the profile's gene counts differ in length")
    n = len(profile.gene_umis) if profile.status == STATUS_ASSESSED else 0
    order = profile.gene_order
    total = int(profile.gene_umis.sum())
    rank = pd.array([pd.NA] * n, dtype="Int64")
    commonest = np.zeros(n, dtype=bool)
    if n:
        rank[order] = np.arange(1, len(order) + 1, dtype=np.int64)
        commonest[order[: profile.n_commonest_setting]] = True
    umis = profile.gene_umis[:n]
    return pd.DataFrame(
        {
            "capture_id": capture_id,
            "gene_id": features["gene_id"].to_numpy()[:n],
            "ambient_rank_window_gene_name": features["gene_name"].to_numpy()[:n],
            "n_ambient_rank_window_umi_on_gene": umis,
            "share_ambient_rank_window_umi_on_gene": _share(umis, np.full(n, total)),
            "ambient_rank_window_rank_of_gene": rank,
            "is_ambient_rank_window_commonest_gene": commonest,
            "share_cells_umi_on_gene": cells_gene_shares(cell_gene_umis)[:n],
        },
        index=pd.RangeIndex(n),
    )


def capture_table(capture_id, profile, mitochondrial, gex_umis, umi_floor):
    """The capture's row: the window's bounds and how they were chosen, its barcodes and UMIs, the
    ties at each bound, the UMIs at each bound, and the profile's mitochondrial share and commonest
    genes; the share of the window's UMIs from barcodes above EMPTYDROPS_LOWER_UMIS UMIs, and its
    barcodes at or above the UMI floor. mitochondrial: True per Gene Expression feature of the
    mitochondrial gene set; gex_umis: UMIs per raw-matrix barcode."""
    gex_umis = np.asarray(gex_umis, dtype=np.int64)
    window = profile.window
    in_window = window.in_window
    n_barcodes = int(in_window.sum())
    total = int(profile.gene_umis.sum())
    assessed = profile.status == STATUS_ASSESSED
    commonest = commonest_genes(profile)
    row = {
        "capture_id": capture_id,
        "ambient_rank_window_profile_status": profile.status,
        "ambient_rank_window_chemistry_raw": profile.chemistry,
        "ambient_rank_window_bounds_source": profile.bounds_source,
        "ambient_rank_window_first_rank": window.first_rank,
        "ambient_rank_window_last_rank": window.last_rank,
        "n_barcodes_in_ambient_rank_window": n_barcodes,
        "n_barcodes_with_umi_in_ambient_rank_window": window.n_with_umi,
        "n_umi_in_ambient_rank_window": total,
        "mean_umi_per_ambient_rank_window_barcode": total / n_barcodes if n_barcodes else None,
        "n_umi_at_ambient_rank_window_first_rank": window.umi_at_first,
        "n_barcodes_tied_at_ambient_rank_window_first_rank": window.n_tied_at_first,
        "n_tied_barcodes_in_ambient_rank_window_at_first_rank": window.n_tied_at_first_in_window,
        "n_umi_at_ambient_rank_window_last_rank": window.umi_at_last,
        "n_barcodes_tied_at_ambient_rank_window_last_rank": window.n_tied_at_last,
        "n_tied_barcodes_in_ambient_rank_window_at_last_rank": window.n_tied_at_last_in_window,
        "n_ambient_rank_window_commonest_genes": len(commonest) if assessed else None,
        "n_mitochondrial_ambient_rank_window_commonest_genes": (
            int(np.asarray(mitochondrial)[commonest].sum()) if assessed else None
        ),
        "share_ambient_rank_window_umi_mitochondrial": (
            profile.gene_umis[np.asarray(mitochondrial)].sum() / total if assessed else None
        ),
        "share_ambient_rank_window_umi_commonest_genes": (
            profile.gene_umis[commonest].sum() / total if assessed else None
        ),
        "share_ambient_rank_window_umi_from_barcodes_above_100_umi": (
            share_from_barcodes_above(gex_umis, in_window) if assessed else None
        ),
        "n_barcodes_in_ambient_rank_window_at_or_above_umi_floor": int(
            np.count_nonzero(in_window & (gex_umis >= int(umi_floor)))
        ),
    }
    table = pd.DataFrame([row])
    for column in table.columns:
        if column.startswith("n_") or column.endswith("_rank"):
            table[column] = table[column].astype("Int64")
    return table


WINDOW_BARCODE_TABLE = "droplets.preprocessing.ambient_rank_window"


def window_barcode_table(capture_id, profile, barcodes, gex_umis):
    """One row per barcode of the profile's rank window, with its Gene Expression UMIs: every barcode
    of the window, those under the UMI floor and those with no UMI included, so a reader of this
    table needs no raw matrix. No row when the window is empty. barcodes and gex_umis: the raw
    matrix's axis and its UMIs per barcode."""
    rows = np.flatnonzero(profile.window.in_window)
    return pd.DataFrame(
        {
            "capture_id": capture_id,
            "barcode": np.asarray(barcodes)[rows],
            "n_ambient_rank_window_barcode_umi": np.asarray(gex_umis, dtype=np.int64)[rows],
        }
    )
