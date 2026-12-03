"""Write captures.preprocessing.tsv for one capture: one row of values that no other table holds.

Five groups of columns, each with its own status column where its source can be missing:

  run facts      the mode, Cell Ranger's version, the Gene Expression chemistry (name, description,
                 barcode and UMI lengths), the reference genomes and whether introns were counted,
                 as the molecule file's metrics_json and the raw matrix record them
  barcode counts barcodes of the raw matrix, with a Gene Expression UMI, at or above the UMI floor,
                 Cell Ranger's cells, the predemux list and the droplet candidates (the droplet
                 table's domain, counted here from the same definition)
  rank curve     the knee and the inflection of the curve of Gene Expression UMIs against rank over
                 every raw-matrix barcode (rank_curve below)
  second step    the UMI floor of Cell Ranger 9.0.1's second cell-calling step, which follows from the
                 UMIs at the first rank of its fixed ambient window (second_step_umi_floor below)
  web summary    the five values of the web summary's hidden diagnostics block, which no saved
                 table holds (web_summary_diagnostics below)

and the paths, relative to the results folder (outs.results), of the raw matrix and of the two
barcode lists the row was computed from: Cell Ranger's cells and the predemux list.

Every UMI is a Gene Expression UMI, so the antibody counts of a multi capture move no value. Ranks
are over every barcode of the raw matrix: the rank of a barcode is 1 plus the number of barcodes with
more UMIs, as in the droplet table's umi_rank, so no value depends on how tied barcodes are ordered.
"""

import collections
import json
import logging
import math
import os

import numpy as np
import pandas as pd

from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_NO_COVERAGE,
    STATUS_PRECONDITION_NOT_MET,
    STATUS_PREDEMUX_NOT_RUN,
    STATUS_UNAVAILABLE_IN_SOURCE_RUN,
    read_barcode_list,
    write_table,
)
from qc_run_record import cellranger_facts
from qc_ambient import chemistry_rank_window

TABLE = "captures.preprocessing"
SLICE = 1 << 24  # matrix entries read at a time

# --- rank curve: DropletUtils 1.26.0 barcodeRanks(), with its defaults ---------------------------
RANK_CURVE_LOWER = 100  # barcodeRanks' lower: run totals at or below it are left out
RANK_CURVE_EXCLUDE_FROM = 50  # barcodeRanks' exclude.from: leading points left out of the edges
SPLINE_DF = 20  # barcodeRanks' df: degrees of freedom of the spline fitted between the edges

# --- second step: Cell Ranger 9.0.1, cell_calling.py --------------------------------------------
CELLRANGER_VERSION = "cellranger-9.0.1"  # the version whose source the rules below follow
SECOND_STEP_MIN_UMIS = 500  # MIN_UMIS, the second step's floor before the window raises it
# The window's ranks by chemistry description come from qc_ambient.chemistry_rank_window(), which mirrors
# get_empty_drops_range() without probe or OCM barcodes.

# --- web summary ---------------------------------------------------------------------------------
WEB_SUMMARY_MARKER = "const data = "
# Column, and the key of Cell Ranger's diagnostics block it copies (web_summary_builder.py,
# _build_diagnostic_values, for a count run; the same keys at the top level for multi).
WEB_SUMMARY_VALUES = (
    ("share_reads_with_tso", "tso_frac"),
    ("share_reads_low_support_umi", "low_support_umi_reads_frac"),
    ("share_reads_corrected_barcode", "corrected_bc_frac"),
    ("share_index1_bases_q30", "i1_bases_with_q30_frac"),
    ("share_index2_bases_q30", "i2_bases_with_q30_frac"),
)

RankCurve = collections.namedtuple(
    "RankCurve",
    "status n_umi_at_knee knee_umi_rank n_umi_at_inflection inflection_umi_rank bend_log10",
)


# --- inputs ------------------------------------------------------------------------------------


def _decode(values):
    return np.char.decode(np.asarray(values), "utf-8")


def gex_umis_per_raw_barcode(path, slice_size=SLICE):
    """(barcodes, Gene Expression UMIs per barcode) of a 10x raw matrix (.h5), in file order.

    Reads the matrix a slice of entries at a time and keeps only a running sum, so memory follows
    the number of barcodes, not the number of entries. Entries of other feature types (antibody
    captures in a multi capture) count 0. Equal to qc_io.gex_umis_per_barcode(read_gex_matrix(path)).
    """
    import h5py

    with h5py.File(path, "r") as handle:
        group = handle["matrix"]
        n_barcodes = int(group["shape"][1])
        barcodes = _decode(group["barcodes"][:])
        indptr = group["indptr"][:].astype(np.int64)
        is_gex = _decode(group["features/feature_type"][:]) == GENE_EXPRESSION
        data, indices = group["data"], group["indices"]
        n_entries = int(data.shape[0])
        # before[j]: Gene Expression UMIs of the entries before position indptr[j]
        before = np.zeros(len(indptr), dtype=np.int64)
        running = 0
        for start in range(0, n_entries, slice_size):
            stop = min(start + slice_size, n_entries)
            values = data[start:stop].astype(np.int64)
            if not is_gex.all():
                values = np.where(is_gex[indices[start:stop]], values, 0)
            total = np.cumsum(values) + running
            lo = np.searchsorted(indptr, start, side="right")
            hi = np.searchsorted(indptr, stop, side="right")
            before[lo:hi] = total[indptr[lo:hi] - start - 1]
            running = int(total[-1])
    if len(barcodes) != n_barcodes or len(indptr) != n_barcodes + 1:
        raise ValueError(f"{path}: the barcode list and indptr do not match the matrix shape")
    return barcodes, np.diff(before)


def molecule_metrics(path):
    """The molecule file's metrics_json as a dict ({} when the file has none)."""
    import h5py

    with h5py.File(path, "r") as handle:
        if "metrics_json" not in handle:
            return {}
        return json.loads(handle["metrics_json"][()])


Chemistry = collections.namedtuple(
    "Chemistry", "name description barcode_length umi_length n_barcode_parts"
)


def gex_chemistry(metrics):
    """The Gene Expression chemistry as the molecule file's metrics_json records it.

    Read from metrics_json["chemistry_defs"]["Gene Expression"] when the file has it, else from the
    top-level chemistry_name, chemistry_description, chemistry_barcode and chemistry_umi. A length
    sums the lengths of the chemistry's barcode (or UMI) parts, None when unknown; n_barcode_parts
    is more than 1 for a chemistry with a probe or OCM barcode beside the gel-bead barcode.
    """
    definition = (metrics.get("chemistry_defs") or {}).get(GENE_EXPRESSION)
    if definition:
        name, description = definition.get("name"), definition.get("description")
        barcode, umi = definition.get("barcode"), definition.get("umi")
    else:
        name, description = metrics.get("chemistry_name"), metrics.get("chemistry_description")
        barcode, umi = metrics.get("chemistry_barcode"), metrics.get("chemistry_umi")

    def length(parts):
        if not parts:
            return None
        lengths = [part.get("length") for part in parts]
        return int(sum(lengths)) if all(isinstance(x, int) for x in lengths) else None

    return Chemistry(
        name or None, description or None, length(barcode), length(umi), len(barcode or [])
    )


# --- rank curve --------------------------------------------------------------------------------


def rank_runs(umis):
    """Distinct UMI totals, most first, with each run's best rank (1 plus the barcodes with more
    UMIs) and mid-rank (the mean rank of its barcodes, as barcodeRanks places a run)."""
    values, counts = np.unique(np.asarray(umis, dtype=np.int64), return_counts=True)
    values, counts = values[::-1], counts[::-1]
    last = np.cumsum(counts)
    return values, last - counts + 1, last - (counts - 1) / 2.0


def _r_nknots(n):
    """Inner knots R's smooth.spline() places for n distinct x values (stats:::.nknots.smspl)."""
    if n < 50:
        return n
    a1, a2, a3, a4 = np.log2(50), np.log2(100), np.log2(140), np.log2(200)
    if n < 200:
        value = 2 ** (a1 + (a2 - a1) * (n - 50) / 150)
    elif n < 800:
        value = 2 ** (a2 + (a3 - a2) * (n - 200) / 600)
    elif n < 3200:
        value = 2 ** (a3 + (a4 - a3) * (n - 800) / 2400)
    else:
        value = 200 + (n - 3200) ** 0.2
    return int(np.trunc(value))


def _r_seq_positions(n, k):
    """0-based positions R takes with xbar[seq.int(1, n, length.out = k)]: the sequence as R's
    seq.int computes it, each value truncated to an index."""
    values = np.empty(k)
    values[0] = 1.0
    if k > 1:
        values[-1] = float(n)
    by = (n - 1.0) / (k - 1) if k > 2 else 0.0
    for i in range(1, k - 1):
        values[i] = 1.0 + i * by if i < k // 2 else n - (k - 1 - i) * by
    return np.trunc(values).astype(np.int64) - 1


def _penalty_matrix(knots, nk):
    """Integral over the data range of B_i''(t) B_j''(t): the roughness penalty of a cubic spline.
    B'' is linear on each knot interval, so three Gauss-Legendre points per interval are exact."""
    from scipy.interpolate import BSpline

    second = BSpline(knots, np.eye(nk), 3).derivative(2)
    nodes, weights = np.polynomial.legendre.leggauss(3)
    breaks = np.unique(knots)
    omega = np.zeros((nk, nk))
    for lo, hi in zip(breaks[:-1], breaks[1:]):
        half = (hi - lo) / 2.0
        values = second(lo + half * (nodes + 1.0))
        omega += (values.T * (weights * half)) @ values
    return omega


def _brent_spar(criterion, low=-1.5, high=1.5, tol=1e-4, eps=2e-8, maxit=500):
    """R's search for smooth.spline()'s spar (golden section with parabolic steps, as in R's
    sbart.c): the spar in [low, high] that minimises criterion(spar)."""
    golden = 0.381966011250105151795413165634
    a, b = low, high
    v = w = x = a + golden * (b - a)
    d = e = 0.0
    fx = criterion(x)
    fv = fw = fx
    for _ in range(maxit + 1):
        xm = (a + b) * 0.5
        tol1 = eps * abs(x) + tol / 3.0
        tol2 = tol1 * 2.0
        if abs(x - xm) <= tol2 - (b - a) * 0.5:
            break
        golden_step = True
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2.0
            if q > 0.0:
                p = -p
            q = abs(q)
            r, e = e, d
            if not (abs(p) >= abs(0.5 * q * r) or q == 0.0 or p <= q * (a - x) or p >= q * (b - x)):
                d = p / q
                u = x + d
                if u - a < tol2 or b - u < tol2:
                    d = math.copysign(tol1, xm - x)
                golden_step = False
        if golden_step:
            e = (a - x) if x >= xm else (b - x)
            d = golden * e
        u = x + (d if abs(d) >= tol1 else math.copysign(tol1, d))
        fu = criterion(u)
        if not math.isfinite(fu):
            fu = 2e100
        if fu <= fx:
            if u >= x:
                a = x
            else:
                b = x
            v, fv, w, fw, x, fx = w, fw, x, fx, u, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv, w, fw = w, fw, u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
    return x


def spline_knee_position(x, y, df=SPLINE_DF):
    """barcodeRanks()'s knee within its fit window: the position, among the window's points, of the
    least signed curvature d2 / (1 + d1^2)^1.5 of R's smooth.spline(x, y, df = df), and that
    curvature. x must increase.

    The fit follows R's smooth.spline() with its defaults: x values closer than 1e-6 times their
    interquartile range are merged (y averaged), x is scaled to [0, 1], cubic B-splines on R's knots
    (every distinct x below 50 of them, fewer above), and the penalty lambda * integral of f''^2
    with lambda = r * 256^(3 * spar - 1), r the ratio of the inner diagonals of X'WX and of the
    penalty. spar is searched in [-1.5, 1.5] by R's method so the smoother's trace (its degrees of
    freedom) is df; with fewer distinct x than df, R minimises generalized cross-validation instead.
    The derivatives are those of the fit at the distinct x, in x's own units.
    """
    from scipy.interpolate import BSpline

    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    q75, q25 = np.percentile(x, [75, 25])
    tol = 1e-6 * (q75 - q25)
    xx = np.round((x - x.mean()) / tol)
    first = np.concatenate(([True], xx[1:] > xx[:-1]))
    group = np.cumsum(first) - 1
    ux = x[first]
    nx = len(ux)
    wbar = np.bincount(group).astype(np.float64)
    ybar = np.bincount(group, weights=y) / wbar
    yssw = float(np.sum(y**2) - np.sum(wbar * ybar**2))
    r_ux = ux[-1] - ux[0]
    xbar = (ux - ux[0]) / r_ux
    nknots = _r_nknots(nx)
    knots = np.concatenate(
        ([xbar[0]] * 3, xbar[_r_seq_positions(nx, nknots)], [xbar[-1]] * 3)
    )
    nk = nknots + 2
    design = BSpline.design_matrix(xbar, knots, 3).toarray()
    xtwx = design.T @ (design * wbar[:, None])
    xtwy = design.T @ (wbar * ybar)
    omega = _penalty_matrix(knots, nk)
    ratio = np.trace(xtwx[2 : nk - 3, 2 : nk - 3]) / np.trace(omega[2 : nk - 3, 2 : nk - 3])
    by_df = 1 < df <= nx

    def fit(spar):
        system = xtwx + ratio * 256.0 ** (3.0 * spar - 1.0) * omega
        coef = np.linalg.solve(system, xtwy)
        trace = float(np.trace(np.linalg.solve(system, xtwx)))
        return coef, trace

    def criterion(spar):
        coef, trace = fit(spar)
        if by_df:
            return 3.0 + (df - trace) ** 2
        rss = yssw + float(np.sum(wbar * (ybar - design @ coef) ** 2))
        return (rss / wbar.sum()) / (1.0 - trace / wbar.sum()) ** 2

    coef, _ = fit(_brent_spar(criterion))
    spline = BSpline(knots, coef, 3)
    d1 = spline.derivative(1)(xbar) / r_ux
    d2 = spline.derivative(2)(xbar) / r_ux**2
    curvature = d2 / (1.0 + d1**2) ** 1.5
    at = int(np.argmin(curvature))
    return at, float(curvature[at])


def rank_curve(umis, lower=RANK_CURVE_LOWER, exclude_from=RANK_CURVE_EXCLUDE_FROM):
    """The knee and the inflection of the rank curve, as DropletUtils 1.26.0 barcodeRanks() gives
    them with its defaults (lower 100, exclude.from 50, df 20).

    Points: one per distinct UMI total above `lower`, at x = log10(the run's mid-rank) and y =
    log10(the total), most UMIs first. With fewer than three points the status is no_coverage and
    every value is None (barcodeRanks stops there).

    Edges: take the slopes between neighbouring points and leave out those of the leading points
    whose mid-rank is at most `exclude_from` (all but one at most). The right edge is the point that
    starts the steepest remaining slope (the most negative; the first on a tie), and its total is the
    inflection. The left edge is the point that starts the flattest slope from the first kept slope
    up to the right edge.

    Knee: the total of the point of least signed curvature of a smoothing spline with 20 degrees of
    freedom fitted to the points from the left edge to the right edge (spline_knee_position). With
    fewer than four points in that window the knee is the left edge's total. barcodeRanks always
    gives a knee, so a curve without a clear one gets one too.

    Bend (not a barcodeRanks value): how far the points between the edges lie above the straight
    line joining the two edges, at most, in log10 UMIs along y; 0 when no point lies above it or the
    edges are one point. Near 0 the curve between the edges is close to straight, and its knee says
    little.

    Each total is reported with its best rank, so a barcode with umi_rank at or below the knee's
    rank has at least the knee's UMIs.
    """
    values, best, mid = rank_runs(umis)
    keep = values > lower
    if int(keep.sum()) < 3:
        return RankCurve(STATUS_NO_COVERAGE, None, None, None, None, None)
    values, best, mid = values[keep], best[keep], mid[keep]
    x, y = np.log10(mid), np.log10(values.astype(np.float64))
    slopes = np.diff(y) / np.diff(x)
    skip = min(len(slopes) - 1, int((x <= np.log10(exclude_from)).sum()))
    kept = slopes[skip:]
    right = int(np.argmin(kept))
    left = int(np.argmax(kept[: right + 1])) + skip
    right += skip
    window = slice(left, right + 1)
    knee = left + spline_knee_position(x[window], y[window])[0] if right - left >= 3 else left
    bend = 0.0
    if right > left:
        chord = y[left] + (y[right] - y[left]) * (x[window] - x[left]) / (x[right] - x[left])
        bend = max(0.0, float(np.max(y[window] - chord)))
    return RankCurve(
        STATUS_ASSESSED,
        int(values[knee]),
        int(best[knee]),
        int(values[right]),
        int(best[right]),
        bend,
    )


# --- Cell Ranger's second cell-calling step ---------------------------------------------------


def second_step_precondition(version, chemistry, genomes, gem_groups):
    """The first precondition of second_step_umi_floor() the run fails, as a phrase, or None.

    version: Cell Ranger's version; chemistry: gex_chemistry(); genomes: the reference genomes of the
    Gene Expression features; gem_groups: metrics_json["gem_groups"] of the molecule file, which
    records per GEM group the forced cell count (force_cells) the run was given.
    """
    if version != CELLRANGER_VERSION:
        return f"Cell Ranger version {version or 'unknown'}, not {CELLRANGER_VERSION}"
    if not chemistry.description:
        return "no chemistry description"
    if chemistry.n_barcode_parts != 1:
        return "a chemistry with probe or OCM barcodes"
    if len(genomes) != 1:
        return f"{len(genomes)} reference genomes"
    if not isinstance(gem_groups, dict) or len(gem_groups) != 1:
        return f"{len(gem_groups or {})} GEM groups recorded"
    group = next(iter(gem_groups.values()))
    if not isinstance(group, dict) or group.get("force_cells") is not None:
        return "a forced cell count, which skips the second step"
    return None


def second_step_umi_floor(umis, chemistry_description, precondition=None):
    """(status, floor) of Cell Ranger 9.0.1's second cell-calling step for a capture.

    find_nonambient_barcodes() orders the barcodes by Gene Expression UMIs, most first, takes those
    of chemistry_rank_window() as ambient, and tests an uncalled barcode only when it has at least
    max(500, 1 + the largest UMI count in the window). In a list ordered by UMIs that largest count is
    the count at the window's first rank, whatever order tied barcodes take, so the floor is
    max(500, 1 + the UMIs at that rank), and 500 when the raw matrix has fewer barcodes than that
    rank (an empty window). It always uses Cell Ranger's window for the chemistry. With a
    precondition not met (second_step_precondition) the status is precondition_not_met and the floor None.
    """
    if precondition is not None:
        return STATUS_PRECONDITION_NOT_MET, None
    first, _ = chemistry_rank_window(chemistry_description)
    umis = np.asarray(umis, dtype=np.int64)
    at_first = 0
    if len(umis) >= first:
        # The count at rank `first`: the first-th largest value, without a full sort.
        at_first = int(np.partition(umis, len(umis) - first)[len(umis) - first])
    return STATUS_ASSESSED, max(SECOND_STEP_MIN_UMIS, 1 + at_first)


# --- web summary -------------------------------------------------------------------------------


def web_summary_diagnostics(path):
    """(values, layout) from the data object a Cell Ranger web summary embeds.

    The page holds one JSON object after `const data = `. A count run's page keeps the diagnostics
    block at summary.diagnostics; a multi run's per-sample page keeps it at the top level, beside the
    library-prefixed values (ANTIBODY_...) that are not read here. values maps each key of
    WEB_SUMMARY_VALUES to its number, or None when the block lacks it or holds no number (the second
    index read of a single-index library); layout is "count" or "multi" for where the block was
    found, or None, with every value None, when the page has no data object or no block.
    """
    empty = {key: None for _, key in WEB_SUMMARY_VALUES}
    with open(path, encoding="utf-8", errors="replace") as handle:
        text = handle.read()
    start = text.find(WEB_SUMMARY_MARKER)
    if start < 0:
        return empty, None
    try:
        data, _ = json.JSONDecoder().raw_decode(text, start + len(WEB_SUMMARY_MARKER))
    except json.JSONDecodeError:
        return empty, None
    if not isinstance(data, dict):
        return empty, None
    summary = data.get("summary")
    if isinstance(summary, dict) and isinstance(summary.get("diagnostics"), dict):
        block, layout = summary["diagnostics"], "count"
    elif isinstance(data.get("diagnostics"), dict):
        block, layout = data["diagnostics"], "multi"
    else:
        return empty, None
    values = {}
    for _, key in WEB_SUMMARY_VALUES:
        value = block.get(key)
        ok = isinstance(value, (int, float)) and not isinstance(value, bool)
        values[key] = float(value) if ok and math.isfinite(value) else None
    return values, layout


# --- the row -----------------------------------------------------------------------------------


def _in_raw(raw_index, barcodes, what):
    """A mask over the raw matrix's barcodes of those in a list. Stops when a barcode of the list
    is not a raw-matrix barcode, which a wrong GEM-group suffix or files of two runs would cause."""
    listed = np.unique(barcodes)
    position = raw_index.get_indexer(listed)
    missing = listed[position < 0]
    if len(missing):
        raise ValueError(
            f"{len(missing)} of {len(listed)} barcodes of {what} are not barcodes of the raw "
            f"matrix, such as {', '.join(missing[:3])}"
        )
    mask = np.zeros(len(raw_index), dtype=bool)
    mask[position] = True
    return mask


def capture_row(
    capture_id,
    mode,
    barcodes,
    umis,
    cells,
    predemux,
    facts,
    metrics,
    web_summary,
    raw_matrix_path,
    umi_floor,
    filtered_barcodes_path=None,
    predemux_barcodes_path=None,
):
    """The one row of a capture, as {column: value}.

    barcodes, umis: the raw matrix's barcodes and their Gene Expression UMIs; cells, predemux: the
    barcode lists (predemux None when the run has predemux off); facts: qc_run_record's
    cellranger_facts(); metrics: the molecule file's metrics_json; web_summary: the (values, layout)
    pair of web_summary_diagnostics(). The three paths are relative to outs.results; the predemux
    list's is None when the run has predemux off.
    """
    umis = np.asarray(umis, dtype=np.int64)
    raw_index = pd.Index(barcodes)
    if not raw_index.is_unique:
        raise ValueError("the raw matrix lists a barcode twice")
    is_cell = _in_raw(raw_index, cells, "Cell Ranger's cell list")
    is_predemux = None if predemux is None else _in_raw(raw_index, predemux, "the predemux list")
    at_floor = umis >= int(umi_floor)
    is_candidate = at_floor | is_cell | (is_predemux if is_predemux is not None else False)

    chemistry = gex_chemistry(metrics)
    genomes = facts["reference"]["genomes"]
    introns = facts.get("include_introns")
    run_facts = {
        "cellranger_version": facts.get("version") or None,
        "chemistry_name": chemistry.name,
        "chemistry_description": chemistry.description,
        "chemistry_barcode_length": chemistry.barcode_length,
        "chemistry_umi_length": chemistry.umi_length,
        "reference_genomes": ",".join(genomes) or None,
        "is_introns_included": introns if isinstance(introns, bool) else None,
    }
    curve = rank_curve(umis)
    precondition = second_step_precondition(
        facts.get("version"), chemistry, genomes, metrics.get("gem_groups")
    )
    floor_status, floor = second_step_umi_floor(umis, chemistry.description, precondition)
    web_values, web_layout = web_summary

    row = {"capture_id": capture_id, "cellranger_mode": mode}
    row.update(run_facts)
    row["run_facts_status"] = (
        STATUS_ASSESSED
        if all(v is not None for v in run_facts.values())
        else STATUS_UNAVAILABLE_IN_SOURCE_RUN
    )
    row.update(
        {
            "n_raw_matrix_barcodes": len(barcodes),
            "n_barcodes_with_gex_umi": int((umis > 0).sum()),
            "n_barcodes_at_or_above_umi_floor": int(at_floor.sum()),
            "n_cellranger_cells": int(is_cell.sum()),
            "n_predemux_cells": None if is_predemux is None else int(is_predemux.sum()),
            "predemux_list_status": (
                STATUS_PREDEMUX_NOT_RUN if is_predemux is None else STATUS_ASSESSED
            ),
            "n_droplet_candidates": int(is_candidate.sum()),
            "rank_curve_status": curve.status,
            "n_umi_at_knee": curve.n_umi_at_knee,
            "knee_umi_rank": curve.knee_umi_rank,
            "n_umi_at_inflection": curve.n_umi_at_inflection,
            "inflection_umi_rank": curve.inflection_umi_rank,
            "rank_curve_bend_log10": curve.bend_log10,
            "second_step_umi_floor_status": floor_status,
            "second_step_umi_floor_from_ranks": floor,
            "web_summary_status": (
                STATUS_UNAVAILABLE_IN_SOURCE_RUN if web_layout is None else STATUS_ASSESSED
            ),
        }
    )
    for column, key in WEB_SUMMARY_VALUES:
        row[column] = web_values[key]
    row["raw_matrix_path"] = raw_matrix_path
    row["filtered_barcodes_path"] = filtered_barcodes_path
    row["predemux_barcodes_path"] = None if is_predemux is None else predemux_barcodes_path
    return row, precondition, web_layout


def relative_path(path, results_dir):
    """A kept file's path relative to the results folder (outs.results), never absolute, so the table
    reads the same wherever the results folder is."""
    return os.path.normpath(os.path.relpath(path, results_dir))


def build_table(row, dictionary=None):
    """The one-row table, with its columns in the column dictionary's order."""
    from qc_io import read_dictionary

    dictionary = read_dictionary() if dictionary is None else dictionary
    order = [c.column for c in dictionary[TABLE]]
    if set(order) != set(row):
        raise ValueError(
            f"columns built {sorted(row)} differ from the dictionary's {sorted(order)}"
        )
    return pd.DataFrame([[row[c] for c in order]], columns=order, dtype=object)


def main(
    raw_matrix,
    molecule_info,
    cell_barcodes,
    predemux_barcodes,
    web_summary,
    output,
    capture_id,
    mode,
    umi_floor,
    results_dir,
):
    barcodes, umis = gex_umis_per_raw_barcode(raw_matrix)
    facts = cellranger_facts(raw_matrix, molecule_info)
    metrics = molecule_metrics(molecule_info)
    cells = read_barcode_list(cell_barcodes)
    predemux = read_barcode_list(predemux_barcodes) if predemux_barcodes else None
    web = web_summary_diagnostics(web_summary)
    path = os.path.normpath(os.path.relpath(raw_matrix, results_dir))
    row, precondition, layout = capture_row(
        capture_id, mode, barcodes, umis, cells, predemux, facts, metrics, web, path, umi_floor,
        filtered_barcodes_path=relative_path(cell_barcodes, results_dir),
        predemux_barcodes_path=relative_path(predemux_barcodes, results_dir) if predemux_barcodes else None,
    )
    n_rows = write_table(build_table(row), output, TABLE)
    logging.info(
        "%s: %d raw-matrix barcodes, %d with a Gene Expression UMI, %d candidates; knee %s UMIs, "
        "inflection %s UMIs; second-step floor %s (%s: %s)",
        capture_id,
        row["n_raw_matrix_barcodes"],
        row["n_barcodes_with_gex_umi"],
        row["n_droplet_candidates"],
        row["n_umi_at_knee"],
        row["n_umi_at_inflection"],
        row["second_step_umi_floor_from_ranks"],
        row["second_step_umi_floor_status"],
        precondition or "preconditions met",
    )
    logging.info(
        "%s: web summary diagnostics block %s; %d row written to %s",
        capture_id,
        f"found in the {layout} layout" if layout else "not found",
        n_rows,
        output,
    )
    return row


def _optional(value):
    """A named input that a run may not declare: its path, or None when it is an empty list."""
    if isinstance(value, str):
        return value or None
    paths = [str(v) for v in value]
    return paths[0] if paths else None


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(
        raw_matrix=snakemake.input.raw_matrix,
        molecule_info=snakemake.input.molecule_info,
        cell_barcodes=snakemake.input.cell_barcodes,
        predemux_barcodes=_optional(snakemake.input.get("predemux_barcodes", [])),
        web_summary=snakemake.input.web_summary,
        output=snakemake.output.table,
        capture_id=snakemake.wildcards.capture,
        mode=snakemake.params.mode,
        umi_floor=snakemake.params.umi_floor,
        results_dir=snakemake.config["outs"]["results"],
    )
