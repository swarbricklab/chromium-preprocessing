"""Tests of the cell-calling tables (workflow/scripts/qc_cell_calling.py and its replay helpers).

Nothing here needs Cell Ranger: the preconditions are checked on synthetic run records, the tables
are assembled from a synthetic replay folder, and the replay's launcher is tested on a fake install.
Run with pytest, or as a script: `python .tests/unit/test_qc_cell_calling.py`. Needs numpy, pandas,
scipy and h5py.
"""

import copy
import gzip
import json
import os
import stat
import sys
import tempfile

import h5py
import numpy as np
import pandas as pd

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_cell_calling as cc  # noqa: E402
import qc_cell_calling_replay as replay  # noqa: E402
import qc_io  # noqa: E402

GEX = "Gene Expression"
VERSION = "cellranger-9.0.1"
FASTA, GTF = "f" * 40, "g" * 40

GOOD_META = {
    "matrix_software_version": VERSION,
    "matrix_chemistry_description": "Single Cell 3' v3 (polyA)",
    "matrix_feature_types": [GEX],
    "matrix_gene_genomes": ["GRCh38"],
    "matrix_has_target_sets": False,
    "molecule_cellranger_version": VERSION,
    "molecule_info_type": "count",
    "has_multi_config": False,
    "gem_groups": {"1": {"force_cells": None, "recovered_cells": None}},
    "library_types": [GEX],
    "target_set_names": [],
    "chemistry_defs": {GEX: {"description": "Single Cell 3' v3 (polyA)", "barcode": [{"kind": "gel_bead"}]}},
    "barcode_kinds": ["gel_bead"],
    "run_fasta_hash": FASTA,
    "run_gtf_hash": GTF,
    "reference_json_found": True,
    "reference_fasta_hash": FASTA,
    "reference_gtf_hash": GTF,
    "reference_genomes": ["GRCh38"],
}

# One change of the good records per precondition, and the name it must give.
BREAKS = [
    ("cellranger_version", {"matrix_software_version": "cellranger-8.0.1"}),
    ("cellranger_version", {"molecule_cellranger_version": "cellranger-9.0.0"}),
    ("cellranger_version", {"matrix_software_version": None}),
    ("library_types", {"library_types": ["Antibody Capture", GEX]}),
    ("library_types", {"matrix_feature_types": ["Antibody Capture", GEX]}),
    ("count_pipeline", {"molecule_info_type": "raw"}),
    ("count_pipeline", {"has_multi_config": True}),
    ("count_pipeline", {"gem_groups": {"1": {"force_cells": None, "recovered_cells": None},
                                       "2": {"force_cells": None, "recovered_cells": None}}}),
    ("targeted", {"matrix_has_target_sets": True}),
    ("targeted", {"target_set_names": ["panel"]}),
    ("targeted", {"barcode_kinds": ["gel_bead", "right_probe"]}),
    ("forced_or_expected_cells", {"gem_groups": {"1": {"force_cells": 5000, "recovered_cells": None}}}),
    ("forced_or_expected_cells", {"gem_groups": {"1": {"force_cells": None, "recovered_cells": 8000}}}),
    ("reference", {"reference_json_found": False, "reference_fasta_hash": None, "reference_gtf_hash": None}),
    ("reference", {"reference_gtf_hash": "h" * 40}),
    ("genomes", {"reference_genomes": ["GRCh38", "mm10"]}),
    ("genomes", {"matrix_gene_genomes": ["GRCh38", "mm10"]}),
]


def _expect_error(function, error, words):
    try:
        function()
    except error as err:
        assert words in str(err), f"expected {words!r} in: {err}"
        return
    raise AssertionError(f"expected {error.__name__} with {words!r}")


# --- preconditions ----------------------------------------------------------------------------------


def test_preconditions_hold_on_good_records():
    assert cc.check_preconditions(GOOD_META) == []


def test_each_precondition_is_named_when_it_fails():
    for name, change in BREAKS:
        meta = dict(copy.deepcopy(GOOD_META), **change)
        failed = cc.check_preconditions(meta)
        assert [f[0] for f in failed] == [name], (change, failed)
        assert failed[0][1], "a failed precondition carries a reason"
    # Several failures: all are listed, in the fixed order, so the first named is the earliest.
    meta = dict(copy.deepcopy(GOOD_META), library_types=["Antibody Capture", GEX], molecule_info_type="raw",
                matrix_feature_types=["Antibody Capture", GEX], matrix_software_version="cellranger-7.1.0")
    assert [f[0] for f in cc.check_preconditions(meta)] == ["cellranger_version", "library_types", "count_pipeline"]
    assert set(cc.PRECONDITIONS) == {name for name, _ in BREAKS} | {"cellranger_install"}


def _write_run(tmp, feature_types=(GEX, GEX), version=VERSION, libraries=(GEX,), gem_groups=None, multi=False,
               reference=True, fasta=FASTA):
    raw = os.path.join(tmp, "raw_feature_bc_matrix.h5")
    with h5py.File(raw, "w") as handle:
        handle.attrs["software_version"] = np.bytes_(version)
        handle.attrs["chemistry_description"] = np.bytes_("Single Cell 3' v3 (polyA)")
        features = handle.create_group("matrix/features")
        features["feature_type"] = np.array(feature_types, dtype="S")
        features["genome"] = np.array(["GRCh38" if t == GEX else "" for t in feature_types], dtype="S")
    metrics = {
        "cellranger_version": version,
        "molecule_info_type": "raw" if multi else "count",
        "gem_groups": gem_groups or {"1": {"force_cells": None, "recovered_cells": None}},
        "chemistry_defs": {GEX: {"description": "Single Cell 3' v3 (polyA)", "barcode": [{"kind": "gel_bead"}]}},
        "reference_fasta_hash": FASTA,
        "reference_gtf_hash": GTF,
    }
    if multi:
        metrics["multi_config_sha"] = "0" * 64
    library_info = [{"library_id": i, "library_type": t, "gem_group": 1, "target_set_name": None}
                    for i, t in enumerate(libraries)]
    mol = os.path.join(tmp, "molecule_info.h5")
    with h5py.File(mol, "w") as handle:
        handle["metrics_json"] = json.dumps(metrics)
        handle["library_info"] = np.array([json.dumps(library_info)], dtype=h5py.string_dtype())
    ref = os.path.join(tmp, "reference")
    os.makedirs(ref, exist_ok=True)
    if reference:
        with open(os.path.join(ref, "reference.json"), "w") as handle:
            json.dump({"fasta_hash": fasta, "gtf_hash": GTF, "genomes": ["GRCh38"]}, handle)
    return raw, mol, ref


def test_run_records_read_from_files():
    with tempfile.TemporaryDirectory() as tmp:
        meta = cc.read_run_metadata(*_write_run(tmp))
        assert cc.check_preconditions(meta) == [], meta
        assert meta["matrix_gene_genomes"] == ["GRCh38"] and meta["barcode_kinds"] == ["gel_bead"]
    cases = [
        ("library_types", dict(feature_types=("Antibody Capture", GEX), libraries=(GEX, "Antibody Capture"), multi=True)),
        ("cellranger_version", dict(version="cellranger-8.0.1")),
        ("forced_or_expected_cells", dict(gem_groups={"1": {"force_cells": 3000, "recovered_cells": None}})),
        ("reference", dict(reference=False)),
        ("reference", dict(fasta="e" * 40)),
    ]
    for name, kwargs in cases:
        with tempfile.TemporaryDirectory() as tmp:
            failed = cc.check_preconditions(cc.read_run_metadata(*_write_run(tmp, **kwargs)))
            assert failed and failed[0][0] == name, (kwargs, failed)


# --- tables -----------------------------------------------------------------------------------------

# A synthetic capture: 12 barcodes. B0 to B2 are first-step cells; B3 to B6 have at least the floor
# (40 UMIs) and are tested, B3 and B4 called; B7 has 30 UMIs (above the default floor of 20, below
# the raised one: never tested); B8 to B10 are the ambient set; B11 has no UMI.
BARCODES = np.array([f"B{i}-1" for i in range(12)])
UMIS = np.array([900, 800, 700, 60, 55, 45, 40, 30, 39, 12, 5, 0], dtype=np.int64)
VALUES = {
    "chemistry_description": "Single Cell 3' v3 (polyA)",
    "ambient_rank_low": 8,
    "ambient_rank_high": 11,
    "second_step_fdr": 0.001,
    "first_step_estimated_cells": 3,
    "first_step_umi_cutoff": 80,
    "n_first_step_cells": 3,
    "second_step_umi_floor_default": 20,
    "second_step_umi_floor": 40,
    "n_simulations": 1000,
}
CALLS = pd.DataFrame(
    {
        "barcode": ["B3-1", "B4-1", "B5-1", "B6-1"],
        "umis": [60, 55, 45, 40],
        "ambient_loglk": [-300.123456789, -280.5, -150.25, -149.0],
        "pvalue": [0.000999000999000999, 0.000999000999000999, 0.25, 0.9],
        "pvalue_adj": [0.000999000999000999, 0.000999000999000999, 0.3333333333333333, 0.9],
        "nonambient": [True, True, False, False],
        "genome": ["GRCh38"] * 4,
        "sample": [""] * 4,
    }
)
CELLS = np.array(["B4-1", "B0-1", "B3-1", "B1-1", "B2-1"])


def _replay():
    return cc.Replay(
        values=dict(VALUES),
        first_step=np.array(["B0-1", "B1-1", "B2-1"]),
        ambient=np.array(["B8-1", "B9-1", "B10-1"]),
        called=np.array(["B0-1", "B1-1", "B2-1", "B3-1", "B4-1"]),
        calls=CALLS.copy(),
    )


def test_assemble_tables():
    droplets, capture = cc.assemble_tables("cap", _replay(), BARCODES, UMIS, CELLS)
    dictionary = qc_io.read_dictionary()
    assert list(droplets.columns) == [c.column for c in dictionary[cc.DROPLETS]]
    assert list(capture.columns) == [c.column for c in dictionary[cc.CAPTURES]]
    rows = droplets.set_index("barcode")
    # B7 (between the default and the raised floor) and B11 (no UMI) were never considered: no row.
    assert sorted(rows.index) == sorted(f"B{i}-1" for i in (0, 1, 2, 3, 4, 5, 6, 8, 9, 10))
    assert list(rows.loc[["B0-1", "B3-1", "B5-1", "B9-1"], "cell_calling_step"]) == [
        "first_step", "second_step", "not_called", "not_called"]
    assert list(rows.loc[["B0-1", "B6-1", "B10-1"], "second_step_status"]) == ["not_assessed", "assessed", "not_assessed"]
    assert rows.loc["B5-1", "second_step_pvalue_adj"] == 0.3333333333333333
    assert pd.isna(rows.loc["B0-1", "second_step_pvalue"]) and pd.isna(rows.loc["B8-1", "second_step_log_likelihood"])
    assert list(rows.loc[["B8-1", "B10-1", "B6-1"], "is_in_cell_calling_ambient_set"]) == [True, True, False]
    assert rows.loc["B9-1", "n_umi_cell_calling"] == 12
    row = capture.iloc[0]
    assert row["cell_calling_status"] == "assessed" and pd.isna(row["cell_calling_failed_precondition"])
    expected = {
        "n_cell_calling_cells": 5, "n_first_step_cells": 3, "n_second_step_tested": 4, "n_second_step_cells": 2,
        "n_second_step_kept_ambient": 2, "n_cell_calling_ambient_barcodes": 3, "second_step_umi_floor": 40,
        "n_second_step_untested_below_floor": 2,  # B7 (30 UMIs) and B8 (39 UMIs, in the ambient set)
        "n_second_step_simulations": 1000,
    }
    for column, value in expected.items():
        assert row[column] == value, (column, row[column])
    assert abs(row["second_step_pvalue_floor"] - 1 / 1001) < 1e-15

    with tempfile.TemporaryDirectory() as tmp:
        d_path = os.path.join(tmp, cc.DROPLETS + ".tsv.gz")
        c_path = os.path.join(tmp, cc.CAPTURES + ".tsv")
        assert qc_io.write_table(droplets, d_path, cc.DROPLETS) == 10
        assert qc_io.write_table(capture, c_path, cc.CAPTURES) == 1
        assert check_qc_tables.check_files([d_path, c_path]) == 0
        lines = gzip.open(d_path, "rt").read().splitlines()
        assert lines[1].split("\t")[:2] == ["cap", "B0-1"] and lines[3].split("\t")[1] == "B10-1"  # C locale order
        b3 = next(line for line in lines if line.split("\t")[1] == "B3-1").split("\t")
        assert b3[2:] == ["60", "second_step", "assessed", "-300.123", "0.000999001", "0.000999001", "false"]
        header, values = open(c_path).read().splitlines()
        assert values.startswith("cap\tassessed\t\tSingle Cell 3' v3 (polyA)\t8\t11\t3\t0.001\t"), values


def test_assemble_tables_when_the_second_step_had_no_candidate():
    """No non-cell barcode reaches the floor: Cell Ranger keeps the first step's calls, and the
    replay writes the candidates' header only."""
    values = dict(VALUES, second_step_umi_floor=1000)
    with tempfile.TemporaryDirectory() as tmp:
        empty = cc.Replay(values=values, first_step=np.array(["B0-1", "B1-1", "B2-1"]),
                          ambient=np.array(["B8-1", "B9-1", "B10-1"]), called=np.array(["B0-1", "B1-1", "B2-1"]),
                          calls=CALLS.iloc[:0])
        _write_replay_folder(tmp, empty)
        back = cc.read_replay(tmp)
        assert len(back.calls) == 0
        droplets, capture = cc.assemble_tables("cap", back, BARCODES, UMIS, np.array(["B2-1", "B0-1", "B1-1"]))
        assert sorted(droplets["barcode"]) == ["B0-1", "B1-1", "B10-1", "B2-1", "B8-1", "B9-1"]
        assert set(droplets["second_step_status"]) == {"not_assessed"}
        row = capture.iloc[0]
        assert (row["n_second_step_tested"], row["n_second_step_cells"], row["n_cell_calling_cells"]) == (0, 0, 3)
        assert row["n_second_step_untested_below_floor"] == 6  # B3 to B8: 20 to 999 UMIs, not called
        d_path = os.path.join(tmp, cc.DROPLETS + ".tsv.gz")
        c_path = os.path.join(tmp, cc.CAPTURES + ".tsv")
        qc_io.write_table(droplets, d_path, cc.DROPLETS)
        qc_io.write_table(capture, c_path, cc.CAPTURES)
        assert check_qc_tables.check_files([d_path, c_path]) == 0


def test_no_cell_called():
    """Cell Ranger called no cell: no first-step cell and no second-step candidate. The tables hold
    the ambient set's rows and a capture row of zero cells, written and checked."""
    values = dict(VALUES, second_step_umi_floor=10**9, second_step_umi_floor_default=10**9)
    none = np.array([], dtype=str)
    replay = cc.Replay(values=values, first_step=none, ambient=np.array(["B8-1", "B9-1", "B10-1"]),
                       called=none, calls=CALLS.iloc[:0])
    droplets, capture = cc.assemble_tables("cap", replay, BARCODES, UMIS, none)
    assert sorted(droplets["barcode"]) == ["B10-1", "B8-1", "B9-1"]
    assert set(droplets["cell_calling_step"]) == {"not_called"}
    row = capture.iloc[0]
    assert row["cell_calling_status"] == "assessed"
    assert (row["n_cell_calling_cells"], row["n_first_step_cells"], row["n_second_step_tested"]) == (0, 0, 0)
    with tempfile.TemporaryDirectory() as tmp:
        d_path = os.path.join(tmp, cc.DROPLETS + ".tsv.gz")
        c_path = os.path.join(tmp, cc.CAPTURES + ".tsv")
        qc_io.write_table(droplets, d_path, cc.DROPLETS)
        qc_io.write_table(capture, c_path, cc.CAPTURES)
        assert check_qc_tables.check_files([d_path, c_path]) == 0


def test_replay_that_differs_from_the_kept_cells_stops_the_rule():
    # A kept cell the replay did not call, and a call the kept list lacks.
    _expect_error(lambda: cc.assemble_tables("cap", _replay(), BARCODES, UMIS, CELLS[:-1]), cc.ReplayMismatch,
                  "not exact for this capture")
    _expect_error(lambda: cc.assemble_tables("cap", _replay(), BARCODES, UMIS, np.append(CELLS, "B5-1")),
                  cc.ReplayMismatch, "1 only in the kept list")
    # The stage's own records disagree with each other or with the matrix.
    broken = _replay()._replace(called=np.array(["B0-1", "B1-1", "B2-1", "B3-1", "B5-1"]))
    _expect_error(lambda: cc.assemble_tables("cap", broken, BARCODES, UMIS, broken.called), cc.ReplayMismatch,
                  "first step's calls plus the second step's")
    other_umis = UMIS.copy()
    other_umis[3] = 61
    _expect_error(lambda: cc.assemble_tables("cap", _replay(), BARCODES, other_umis, CELLS), cc.ReplayMismatch,
                  "UMI counts differ")
    untested = _replay()
    untested = untested._replace(calls=untested.calls[untested.calls["barcode"] != "B6-1"])
    _expect_error(lambda: cc.assemble_tables("cap", untested, BARCODES, UMIS, CELLS), cc.ReplayMismatch,
                  "did not test every barcode")
    unknown = _replay()._replace(ambient=np.array(["B8-1", "X-1"]))
    _expect_error(lambda: cc.assemble_tables("cap", unknown, BARCODES, UMIS, CELLS), cc.ReplayMismatch,
                  "not barcodes of the raw matrix")


def test_precondition_tables():
    droplets, capture = cc.precondition_tables("cap", "library_types")
    with tempfile.TemporaryDirectory() as tmp:
        d_path = os.path.join(tmp, cc.DROPLETS + ".tsv.gz")
        c_path = os.path.join(tmp, cc.CAPTURES + ".tsv")
        assert qc_io.write_table(droplets, d_path, cc.DROPLETS) == 0
        assert qc_io.write_table(capture, c_path, cc.CAPTURES) == 1
        assert check_qc_tables.check_files([d_path, c_path]) == 0
        assert len(gzip.open(d_path, "rt").read().splitlines()) == 1
        header, values = open(c_path).read().splitlines()
        fields = values.split("\t")
        assert fields[:3] == ["cap", "precondition_not_met", "library_types"]
        assert fields[3:] == [""] * (len(header.split("\t")) - 3)
    _expect_error(lambda: cc.precondition_tables("cap", "weather"), ValueError, "unknown precondition")


# --- the replay's launcher ----------------------------------------------------------------------


def _fake_install(tmp, version=VERSION):
    """A folder laid out as a Cell Ranger install: env.json, .version, the Python and a launcher
    linked at the top, as the environment module puts it on PATH."""
    install = os.path.join(tmp, "cellranger-x")
    os.makedirs(os.path.join(install, "bin"))
    os.makedirs(os.path.dirname(os.path.join(install, replay.INSTALL_PYTHON)))
    os.symlink(sys.executable, os.path.join(install, replay.INSTALL_PYTHON))
    launcher = os.path.join(install, "bin", "cellranger")
    with open(launcher, "w") as handle:
        handle.write("#!/bin/sh\nexit 0\n")
    os.chmod(launcher, os.stat(launcher).st_mode | stat.S_IXUSR)
    os.symlink("bin/cellranger", os.path.join(install, "cellranger"))
    envs = [
        {"key": "PYTHONPATH", "type": "unset", "value": ""},
        {"key": "NPY_DISABLE_CPU_FEATURES", "type": "string", "value": "AVX512F"},
        {"key": "PYTHONPATH", "type": "path_prepend", "value": "lib/python"},
        {"key": "PATH", "type": "path_prepend", "value": "bin"},
        {"key": "LD_LIBRARY_PATH", "type": "setaside", "value": ""},
    ]
    with open(os.path.join(install, replay.ENV_JSON), "w") as handle:
        json.dump({"envs": envs}, handle)
    with open(os.path.join(install, replay.VERSION_FILE), "w") as handle:
        handle.write(version + "\n")
    return install


def test_find_install_and_version():
    with tempfile.TemporaryDirectory() as tmp:
        install = _fake_install(tmp)
        assert replay.find_install(path=install + os.pathsep + "/nonexistent") == install
        assert replay.find_install(path=os.path.join(install, "bin")) == install
        assert replay.install_version(install) == VERSION
        _expect_error(lambda: replay.find_install(path=tmp), replay.InstallNotFound, "no `cellranger` on PATH")
        os.remove(os.path.join(install, replay.ENV_JSON))
        _expect_error(lambda: replay.find_install(path=install), replay.InstallNotFound, "no folder above it")


def test_cellranger_env_applies_env_json():
    with tempfile.TemporaryDirectory() as tmp:
        install = _fake_install(tmp)
        env = replay.cellranger_env(install, {"PATH": "/usr/bin", "PYTHONPATH": "/mine", "LD_LIBRARY_PATH": "/lib64"})
        assert env["PYTHONPATH"] == os.path.join(install, "lib/python")  # unset first, then prepended
        assert env["PATH"] == os.path.join(install, "bin") + ":/usr/bin"
        assert env["NPY_DISABLE_CPU_FEATURES"] == "AVX512F"
        assert env["LD_LIBRARY_PATH"] == "" and env["_TENX_LD_LIBRARY_PATH"] == "/lib64"
        assert env["PYTHONDONTWRITEBYTECODE"] == "1"


def _toy_second_step(max_umis, default_floor, n_candidates, stop_early=False, result=None):
    """Shaped like the second step's no-candidate path: it sets its floor and candidates, then
    returns nothing; with stop_early it returns before setting them."""
    if stop_early:
        return None
    max_background_umis = max_umis
    emptydrops_minimum_umis = max(default_floor, 1 + max_background_umis)
    eval_bcs = list(range(n_candidates))
    if not eval_bcs:
        return None
    return result


def test_locals_at_return_reads_the_floor_of_a_call_that_returns_nothing():
    before = sys.gettrace()
    local = replay._locals_at_return(_toy_second_step, (781, 500, 0), {})
    assert local == {"max_background_umis": 781, "emptydrops_minimum_umis": 782, "n_eval_bcs": 0,
                     "returned_nothing": True}
    local = replay._locals_at_return(_toy_second_step, (100, 500), {"n_candidates": 0})
    assert local["emptydrops_minimum_umis"] == 500 and local["max_background_umis"] == 100
    # Returned before its floor: the locals are absent, which the worker refuses.
    local = replay._locals_at_return(_toy_second_step, (100, 500, 0), {"stop_early": True})
    assert local["max_background_umis"] is None and local["n_eval_bcs"] is None
    # Candidates and a result: not the case the second call is for.
    _expect_error(lambda: replay._locals_at_return(_toy_second_step, (100, 500, 3), {"result": "calls"}),
                  replay.ReplayError, "did not return nothing")
    assert sys.gettrace() is before


def _write_replay_folder(workdir, replay_obj):
    replay_obj.calls.to_csv(os.path.join(workdir, replay.NONAMBIENT_CALLS), index=False)
    for name, barcodes in ((replay.FIRST_STEP_BARCODES, replay_obj.first_step),
                           (replay.AMBIENT_BARCODES, replay_obj.ambient),
                           (replay.CALLED_BARCODES, replay_obj.called)):
        with open(os.path.join(workdir, name), "w") as handle:
            handle.write("".join(b + "\n" for b in barcodes))
    with open(os.path.join(workdir, replay.REPLAY_JSON), "w") as handle:
        json.dump(replay_obj.values, handle)


def test_read_replay_round_trips_the_floats():
    with tempfile.TemporaryDirectory() as tmp:
        _write_replay_folder(tmp, _replay())
        back = cc.read_replay(tmp)
        assert np.array_equal(back.calls["pvalue_adj"].to_numpy(), CALLS["pvalue_adj"].to_numpy())
        assert np.array_equal(back.calls["ambient_loglk"].to_numpy(), CALLS["ambient_loglk"].to_numpy())
        assert list(back.called) == list(_replay().called) and back.values == VALUES


def _write_matrix(path):
    """A raw matrix of the synthetic capture: one gene holds every UMI of a barcode."""
    with h5py.File(path, "w") as handle:
        handle.attrs["software_version"] = np.bytes_(VERSION)
        handle.attrs["chemistry_description"] = np.bytes_("Single Cell 3' v3 (polyA)")
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(BARCODES, dtype="S")
        nonzero = UMIS > 0
        group["data"] = UMIS[nonzero].astype(np.int32)
        group["indices"] = np.zeros(int(nonzero.sum()), dtype=np.int64)
        group["indptr"] = np.concatenate([[0], np.cumsum(nonzero)]).astype(np.int64)
        group["shape"] = np.array([2, len(BARCODES)], dtype=np.int32)
        features = group.create_group("features")
        features["id"] = np.array(["ENSG00000000001", "ENSG00000000002"], dtype="S")
        features["name"] = np.array(["G1", "G2"], dtype="S")
        features["feature_type"] = np.array([GEX, GEX], dtype="S")
        features["genome"] = np.array(["GRCh38", "GRCh38"], dtype="S")


def test_main_with_an_injected_replay():
    """main() end to end: preconditions, the install on PATH, the replay (here a stand-in that writes
    the synthetic replay folder), the built-in check and both tables; then a run that fails a
    precondition, and an install of another version."""
    with tempfile.TemporaryDirectory() as tmp:
        raw, mol, ref = _write_run(tmp)
        _write_matrix(raw)
        cells = os.path.join(tmp, "barcodes.tsv.gz")
        with gzip.open(cells, "wt") as handle:
            handle.write("".join(b + "\n" for b in CELLS))
        install = _fake_install(tmp)
        log = os.path.join(tmp, "rule.log")
        out_d = os.path.join(tmp, "qc", "cap", cc.DROPLETS + ".tsv.gz")
        out_c = os.path.join(tmp, "qc", "cap", cc.CAPTURES + ".tsv")
        given = {}

        def stand_in(found, args, workdir, handle):
            given.update(args, install=found)
            _write_replay_folder(workdir, _replay())

        old_path = os.environ.get("PATH", "")
        os.environ["PATH"] = install + os.pathsep + old_path
        try:
            cc.main(raw, mol, cells, ref, out_d, out_c, "cap", log, replay=stand_in)
            assert given["install"] == install and given["gem_groups"] == [1] and given["sample_id"] == "cap"
            assert given["matrices_h5"] == os.path.abspath(raw) and given["reference_path"] == os.path.abspath(ref)
            assert check_qc_tables.check_files([out_d, out_c]) == 0
            first = open(out_d, "rb").read()
            cc.main(raw, mol, cells, ref, out_d, out_c, "cap", log, replay=stand_in)
            assert open(out_d, "rb").read() == first, "a rerun gives the same bytes"
            assert open(out_c).read().splitlines()[1].startswith("cap\tassessed\t\t")

            with open(os.path.join(install, replay.VERSION_FILE), "w") as handle:
                handle.write("cellranger-10.0.0\n")
            cc.main(raw, mol, cells, ref, out_d, out_c, "cap", log, replay=stand_in)
            assert open(out_c).read().splitlines()[1].startswith("cap\tprecondition_not_met\tcellranger_install\t")
        finally:
            os.environ["PATH"] = old_path

        # No Cell Ranger on PATH is a set-up error, not a property of the capture: the rule stops.
        os.environ["PATH"] = "/nonexistent"
        try:
            _expect_error(lambda: cc.main(raw, mol, cells, ref, out_d, out_c, "cap", log, replay=stand_in),
                          replay.InstallNotFound, "--use-envmodules")
        finally:
            os.environ["PATH"] = old_path

    with tempfile.TemporaryDirectory() as tmp:
        raw, mol, ref = _write_run(tmp, feature_types=("Antibody Capture", GEX), libraries=(GEX, "Antibody Capture"),
                                   multi=True)
        out_d = os.path.join(tmp, cc.DROPLETS + ".tsv.gz")
        out_c = os.path.join(tmp, cc.CAPTURES + ".tsv")

        def must_not_run(*args):
            raise AssertionError("the replay ran on a capture that fails a precondition")

        cc.main(raw, mol, os.path.join(tmp, "unused"), ref, out_d, out_c, "cap", os.path.join(tmp, "log"),
                replay=must_not_run)
        assert open(out_c).read().splitlines()[1].startswith("cap\tprecondition_not_met\tlibrary_types\t")
        assert check_qc_tables.check_files([out_d, out_c]) == 0


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
