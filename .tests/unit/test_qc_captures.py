"""Tests of the capture table (workflow/scripts/qc_captures.py).

Synthetic rank curves test the knee, the inflection and Cell Ranger's second-step floor, ties and a curve
with no clear knee among them; the knees and inflections of four curves are the values DropletUtils
1.26.0 barcodeRanks() gave in R on the same totals. Synthetic web-summary pages test the parser on a
count page, a multi page and pages without the block. A small raw matrix written with h5py tests the
reader of Gene Expression UMIs against qc_io's, and a whole row goes through the writer and the
table check. Run with pytest, or as a script: `python .tests/unit/test_qc_captures.py`. Needs numpy,
pandas, scipy and h5py.
"""

import json
import os
import sys
import tempfile

import numpy as np

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_captures as cap  # noqa: E402
import qc_io  # noqa: E402

RNG = np.random.default_rng(7)


def _cells_and_ambient():
    """A curve with a clear knee: 2,000 cells falling slowly from 20,000 to 2,000 UMIs, then a cliff
    to 30,000 ambient RNA barcodes of 120 down to 101 UMIs, and 200,000 barcodes of 0 to 100."""
    cells = np.round(np.geomspace(20000, 2000, 2000)).astype(np.int64)
    cliff = np.round(np.geomspace(1900, 130, 300)).astype(np.int64)
    ambient = np.round(np.linspace(120, 101, 30000)).astype(np.int64)
    low = RNG.integers(0, 101, 200000)
    return np.concatenate([cells, cliff, ambient, low])


def _reference_inflection(umis, lower=100, exclude_from=50):
    """barcodeRanks' inflection written out step by step, as its R source reads."""
    totals = sorted((int(u) for u in umis), reverse=True)
    runs = []  # (total, mid-rank)
    i = 0
    while i < len(totals):
        j = i
        while j < len(totals) and totals[j] == totals[i]:
            j += 1
        length = j - i
        runs.append((totals[i], j - (length - 1) / 2))  # cumsum(lengths) - (lengths - 1) / 2
        i = j
    runs = [r for r in runs if r[0] > lower]
    y = [np.log10(t) for t, _ in runs]
    x = [np.log10(r) for _, r in runs]
    d1n = [(y[k + 1] - y[k]) / (x[k + 1] - x[k]) for k in range(len(y) - 1)]
    skip = min(len(d1n) - 1, sum(1 for v in x if v <= np.log10(exclude_from)))
    tail = d1n[skip:]
    right = tail.index(min(tail)) + skip
    return runs[right][0]


def test_rank_runs_best_and_mid_ranks():
    values, best, mid = cap.rank_runs([5, 9, 5, 5, 0, 9, 1])
    assert values.tolist() == [9, 5, 1, 0]
    assert best.tolist() == [1, 3, 6, 7]  # 1 plus the barcodes with more UMIs
    assert mid.tolist() == [1.5, 4.0, 6.0, 7.0]  # barcodeRanks' run position


def test_inflection_equals_barcode_ranks_definition():
    for umis in (_cells_and_ambient(), RNG.negative_binomial(2, 0.002, 50000), np.arange(1, 5000)):
        curve = cap.rank_curve(umis)
        assert curve.status == "assessed"
        assert curve.n_umi_at_inflection == _reference_inflection(umis), curve
        assert curve.inflection_umi_rank == 1 + int((umis > curve.n_umi_at_inflection).sum())


def test_knee_and_inflection_against_barcode_ranks_in_r():
    # DropletUtils 1.26.0 barcodeRanks() in R 4.4.3, with its defaults, run on these totals (written
    # to a file) gave these knees and inflections.
    cases = (
        ("a straight fall in rank", np.arange(1, 5000), 2498, 102),
        ("totals tied in runs", np.repeat(np.arange(1000, 100, -100), 2 ** np.arange(9)), 400, 300),
        ("cells and ambient", _cells_and_ambient(), 9906, 2000),
        ("a power law", np.round(1e6 / np.arange(1, 20001)).astype(np.int64), 1167, 1024),
    )
    for name, umis, knee, inflection in cases:
        curve = cap.rank_curve(umis)
        assert (curve.n_umi_at_knee, curve.n_umi_at_inflection) == (knee, inflection), (name, curve)
        assert curve.knee_umi_rank == 1 + int((umis > knee).sum()), (name, curve)


def test_knee_of_a_curve_with_cells_and_ambient():
    curve = cap.rank_curve(_cells_and_ambient())
    # The knee sits among the cells, above the cliff whose top is the inflection.
    assert (curve.n_umi_at_knee, curve.knee_umi_rank) == (9906, 611), curve
    assert (curve.n_umi_at_inflection, curve.inflection_umi_rank) == (2000, 2000), curve
    assert curve.bend_log10 > 0.3, curve


def test_ties_do_not_change_the_curve():
    umis = _cells_and_ambient()
    umis[:500] = 7000  # a tie of 500 barcodes among the cells
    shuffled = RNG.permutation(umis)
    assert cap.rank_curve(umis) == cap.rank_curve(shuffled)
    curve = cap.rank_curve(umis)
    for total, rank in (
        (curve.n_umi_at_knee, curve.knee_umi_rank),
        (curve.n_umi_at_inflection, curve.inflection_umi_rank),
    ):
        assert rank == 1 + int((umis > total).sum())


def test_curve_with_no_clear_knee():
    # A power law is a straight line in log-log, up to rounding. barcodeRanks still gives a knee
    # (see the test against R), and the bend says the curve is close to straight.
    ranks = np.arange(1, 20001)
    power = cap.rank_curve(np.round(1e6 / ranks).astype(np.int64))
    clear = cap.rank_curve(_cells_and_ambient())
    assert power.status == "assessed" and power.bend_log10 < 0.01 < 0.3 < clear.bend_log10, power
    # A curve that only flattens with rank: the steepest slope after rank 50 comes first, the edges
    # are neighbours, so the knee is the left edge's total (fewer than four points to fit) and the
    # bend is 0.
    convex = cap.rank_curve(np.round(1e6 / ranks.astype(float) ** 2 + 101).astype(np.int64))
    assert convex.status == "assessed" and convex.bend_log10 == 0.0, convex
    assert (convex.knee_umi_rank, convex.inflection_umi_rank) == (51, 52), convex


def test_spline_helpers_follow_r():
    # stats:::.nknots.smspl and seq.int(1, n, length.out = k) as R 4.4.3 printed them (R truncates
    # 2^log2(50) to 49 too).
    assert [cap._r_nknots(n) for n in (10, 49, 50, 199, 200, 799, 800, 3199, 3200, 10000)] == [
        10, 49, 49, 99, 99, 139, 140, 199, 200, 205,
    ]
    assert cap._r_seq_positions(10, 4).tolist() == [0, 3, 6, 9]
    assert cap._r_seq_positions(4800, 204)[:8].tolist() == [0, 23, 47, 70, 94, 118, 141, 165]
    assert cap._r_seq_positions(5, 5).tolist() == [0, 1, 2, 3, 4]
    # The penalty of a straight line is 0, and the fit of points on a line has no curvature.
    x = np.linspace(0.0, 3.0, 60)
    at, curvature = cap.spline_knee_position(x, 4.0 - 0.5 * x)
    assert abs(curvature) < 1e-6, curvature


def test_too_few_points_is_no_coverage():
    curve = cap.rank_curve([500, 500, 300, 100, 50, 0])
    assert curve == cap.RankCurve("no_coverage", None, None, None, None, None)


def test_chemistry_rank_window():
    assert cap.chemistry_rank_window("Single Cell 3' v3 (polyA)") == (45001, 90000)
    assert cap.chemistry_rank_window("Single Cell 3' v2") == (45001, 90000)
    assert cap.chemistry_rank_window("Single Cell 3' v3 HT (polyA)") == (80001, 160000)
    assert cap.chemistry_rank_window("Single Cell 5' R2-only v3") == (80001, 160000)
    assert cap.chemistry_rank_window("Single Cell 3' v3 LT") == (4501, 9000)


def test_second_step_floor():
    # 100,000 barcodes; rank 45,001 holds 781 UMIs, so the floor is 782.
    umis = np.zeros(100000, dtype=np.int64)
    umis[:45000] = 5000
    umis[45000:50000] = 781
    umis[50000:95000] = 40
    v3 = "Single Cell 3' v3 (polyA)"
    assert cap.second_step_umi_floor(RNG.permutation(umis), v3) == ("assessed", 782)
    # The count at rank 45,001 is the same whatever order tied barcodes take.
    assert cap.second_step_umi_floor(umis[::-1], v3) == ("assessed", 782)
    # The same count at rank 45,001 with ties across the bound: still 782.
    tied = umis.copy()
    tied[44000:46000] = 781
    assert cap.second_step_umi_floor(RNG.permutation(tied), v3) == ("assessed", 782)
    # A low window keeps the default floor of 500.
    umis[45000:50000] = 300
    assert cap.second_step_umi_floor(umis, "Single Cell 3' v2") == ("assessed", 500)
    # Exactly as many barcodes as the first rank, then one fewer (an empty window).
    assert cap.second_step_umi_floor(np.full(45001, 600), v3) == ("assessed", 601)
    assert cap.second_step_umi_floor(np.full(45000, 600), v3) == ("assessed", 500)
    # The HT window starts at rank 80,001.
    ht = np.concatenate([np.full(80000, 5000), np.full(20000, 900)])
    assert cap.second_step_umi_floor(ht, "Single Cell 3' v3 HT (polyA)") == ("assessed", 901)
    assert cap.second_step_umi_floor(ht, v3) == ("assessed", 5001)
    # A precondition not met: no floor.
    assert cap.second_step_umi_floor(umis, v3, precondition="2 GEM groups") == ("precondition_not_met", None)


def test_second_step_preconditions():
    chem = cap.Chemistry("SC3Pv3-polyA", "Single Cell 3' v3 (polyA)", 16, 12, 1)
    groups = {"1": {"force_cells": None, "recovered_cells": None}}
    ok = ("cellranger-9.0.1", chem, ["GRCh38"], groups)
    assert cap.second_step_precondition(*ok) is None
    assert cap.second_step_precondition(*ok[:3], {"1": {"force_cells": None, "recovered_cells": 5000}}) is None
    cases = [
        (("cellranger-8.0.1",) + ok[1:], "Cell Ranger version"),
        ((ok[0], chem._replace(n_barcode_parts=2)) + ok[2:], "probe or OCM"),
        (ok[:2] + (["GRCh38", "mm10"], groups), "2 reference genomes"),
        (ok[:3] + ({"1": {}, "2": {}},), "2 GEM groups"),
        (ok[:3] + ({"1": {"force_cells": 3000}},), "forced cell count"),
        (ok[:3] + (None,), "0 GEM groups"),
    ]
    for args, words in cases:
        assert words in cap.second_step_precondition(*args), (args, words)


def test_gex_chemistry_from_defs_and_from_top_level():
    gex = {
        "name": "SC3Pv3-polyA",
        "description": "Single Cell 3' v3 (polyA)",
        "barcode": [{"kind": "gel_bead", "length": 16}],
        "umi": [{"length": 12, "min_length": 10}],
    }
    metrics = {"chemistry_defs": {"Gene Expression": gex, "Antibody Capture": dict(gex, name="x")}}
    assert cap.gex_chemistry(metrics) == ("SC3Pv3-polyA", "Single Cell 3' v3 (polyA)", 16, 12, 1)
    old = {
        "chemistry_name": "SC3Pv2",
        "chemistry_description": "Single Cell 3' v2",
        "chemistry_barcode": [{"length": 16}],
        "chemistry_umi": [{"length": 10}],
    }
    assert cap.gex_chemistry(old) == ("SC3Pv2", "Single Cell 3' v2", 16, 10, 1)
    assert cap.gex_chemistry({}) == (None, None, None, None, 0)


# --- web summary -------------------------------------------------------------------------------


def _page(data):
    return (
        "<html><head><script>\n"
        f"const data = {json.dumps(data)};\n"
        "const other = {\"a\": 1};\n</script></head><body></body></html>\n"
    )


def _write(tmp, name, text):
    path = os.path.join(tmp, name)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    return path


def test_web_summary_count_and_multi_layouts():
    count_block = {
        "tso_frac": 0.0615,
        "i1_bases_with_q30_frac": 0.911,
        "low_support_umi_reads_frac": 0.0008,
        "corrected_bc_frac": 0.0251,
    }
    multi_block = {
        "corrected_bc_frac": 0.0195,
        "ANTIBODY_corrected_bc_frac": 0.0123,
        "i1_bases_with_q30_frac": 0.932,
        "i2_bases_with_q30_frac": None,
        "low_support_umi_reads_frac": 0.00063,
        "tso_frac": 6.7e-05,
        "unknown_feature_barcode_seqs": {"ANTIBODY_unknown_feature_bcs": {"GGG": 0.0016}},
    }
    with tempfile.TemporaryDirectory() as tmp:
        count = _write(tmp, "count.html", _page({"summary": {"sample": {}, "diagnostics": count_block}}))
        values, layout = cap.web_summary_diagnostics(count)
        assert layout == "count"
        assert values == {
            "tso_frac": 0.0615,
            "low_support_umi_reads_frac": 0.0008,
            "corrected_bc_frac": 0.0251,
            "i1_bases_with_q30_frac": 0.911,
            "i2_bases_with_q30_frac": None,  # absent: a single-index library
        }
        multi = _write(tmp, "multi.html", _page({"library": {}, "diagnostics": multi_block}))
        values, layout = cap.web_summary_diagnostics(multi)
        assert layout == "multi"
        assert values["corrected_bc_frac"] == 0.0195  # not the antibody library's value
        assert values["i2_bases_with_q30_frac"] is None and values["tso_frac"] == 6.7e-05


def test_web_summary_without_the_block():
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in (
            ("no_data.html", "<html><body>no data object</body></html>\n"),
            ("no_block.html", _page({"summary": {"sample": {}}})),
            ("broken.html", "<script>const data = {\"summary\": </script>"),
            ("not_dict.html", _page([1, 2, 3])),
        ):
            values, layout = cap.web_summary_diagnostics(_write(tmp, name, text))
            assert layout is None and set(values.values()) == {None}, name


# --- the raw matrix and a whole row --------------------------------------------------------------


def _write_matrix(path, counts, barcodes, feature_types):
    """A 10x matrix .h5: counts is a dense array, features by barcodes."""
    import h5py
    import scipy.sparse

    csc = scipy.sparse.csc_matrix(counts)
    with h5py.File(path, "w") as handle:
        handle.attrs["filetype"] = "matrix"
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(barcodes, dtype="S")
        group["data"] = csc.data.astype(np.int32)
        group["indices"] = csc.indices.astype(np.int64)
        group["indptr"] = csc.indptr.astype(np.int64)
        group["shape"] = np.array(counts.shape, dtype=np.int32)
        features = group.create_group("features")
        n = counts.shape[0]
        features["id"] = np.array([f"G{i}" for i in range(n)], dtype="S")
        features["name"] = np.array([f"gene{i}" for i in range(n)], dtype="S")
        features["feature_type"] = np.array(feature_types, dtype="S")
        features["genome"] = np.array(
            ["GRCh38" if t == "Gene Expression" else "" for t in feature_types], dtype="S"
        )


def test_gex_umis_reader_matches_qc_io():
    counts = RNG.poisson(0.7, size=(6, 40)).astype(np.int64)
    counts[:, 5] = 0
    types = ["Gene Expression"] * 4 + ["Antibody Capture"] * 2
    barcodes = [f"AAAC{i:04d}-1" for i in range(40)]
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "raw_feature_bc_matrix.h5")
        _write_matrix(path, counts, barcodes, types)
        expected = qc_io.gex_umis_per_barcode(qc_io.read_gex_matrix(path))
        for size in (1, 3, 7, 1 << 24):
            got_barcodes, got = cap.gex_umis_per_raw_barcode(path, slice_size=size)
            assert got_barcodes.tolist() == barcodes
            assert got.tolist() == expected.tolist() == counts[:4].sum(axis=0).tolist(), size


def _row(predemux, umis=None, cells=("B0-1", "B2-1")):
    umis = np.array([30, 12, 9, 0, 3] if umis is None else umis, dtype=np.int64)
    barcodes = np.array([f"B{i}-1" for i in range(len(umis))])
    facts = {
        "version": "cellranger-9.0.1",
        "include_introns": True,
        "reference": {"genomes": ["GRCh38"]},
    }
    metrics = {
        "chemistry_defs": {
            "Gene Expression": {
                "name": "SC3Pv3-polyA",
                "description": "Single Cell 3' v3 (polyA)",
                "barcode": [{"length": 16}],
                "umi": [{"length": 12}],
            }
        },
        "gem_groups": {"1": {"force_cells": None, "recovered_cells": None}},
    }
    web = ({k: 0.01 for _, k in cap.WEB_SUMMARY_VALUES}, "count")
    return cap.capture_row(
        "capA", "count", barcodes, umis, np.array(list(cells), dtype=str), predemux, facts, metrics,
        web, "h5/captures/capA/raw_feature_bc_matrix.h5", 10,
    )


def test_capture_row_through_the_writer():
    with tempfile.TemporaryDirectory() as tmp:
        for predemux in (np.array(["B0-1", "B4-1"]), None):
            row, precondition, layout = _row(predemux)
            assert precondition is None and layout == "count"
            assert row["n_raw_matrix_barcodes"] == 5 and row["n_barcodes_with_gex_umi"] == 4
            assert row["n_barcodes_at_or_above_umi_floor"] == 2 and row["n_cellranger_cells"] == 2
            # candidates: B0, B1 by depth, B2 a cell, and B4 when predemux keeps it
            assert row["n_droplet_candidates"] == (4 if predemux is not None else 3)
            assert row["rank_curve_status"] == "no_coverage" and row["n_umi_at_knee"] is None
            assert row["second_step_umi_floor_status"] == "assessed"
            assert row["second_step_umi_floor_from_ranks"] == 500
            path = os.path.join(tmp, "captures.preprocessing.tsv")
            assert qc_io.write_table(cap.build_table(row), path, cap.TABLE) == 1
            assert check_qc_tables.check_files([path]) == 0
            text = open(path, encoding="utf-8").read()
            if predemux is None:
                assert "\tpredemux_not_run\t" in text
        # A list barcode the raw matrix lacks stops the rule.
        try:
            _row(np.array(["B0-1", "Z9-1"]))
        except ValueError as err:
            assert "not barcodes of the raw matrix" in str(err)
        else:
            raise AssertionError("a predemux barcode outside the raw matrix was accepted")


def test_no_cell_called():
    """Cell Ranger called no cell (and predemux kept none): the row is written and checked, with no
    cell and the candidates the UMI floor gives."""
    with tempfile.TemporaryDirectory() as tmp:
        row, precondition, _ = _row(np.array([], dtype=str), cells=())
        assert precondition is None
        assert row["n_cellranger_cells"] == 0 and row["n_predemux_cells"] == 0
        assert row["n_droplet_candidates"] == row["n_barcodes_at_or_above_umi_floor"] == 2
        path = os.path.join(tmp, "captures.preprocessing.tsv")
        assert qc_io.write_table(cap.build_table(row), path, cap.TABLE) == 1
        assert check_qc_tables.check_files([path]) == 0


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
