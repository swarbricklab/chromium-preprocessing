"""Replay Cell Ranger's own cell calling on a capture's kept raw matrix.

Cell Ranger calls cells in its stage FILTER_BARCODES and deletes the stage's files, with the values
behind each call, when the run ends. This file runs that stage's own code again, from the Cell Ranger
install, on the kept raw_feature_bc_matrix.h5, and writes what the stage returns into a work folder.
No cell-calling logic is written here: the stage's helpers are wrapped only to copy what they return,
and nothing they receive or return is changed.

Two parts, so that the file can be imported by the qc env and run by Cell Ranger's Python:

  - Helpers, standard library only, used by qc_cell_calling.py in the qc env: find_install() finds
    the install of the `cellranger` on PATH (the environment module the Cell Ranger rules load),
    install_version() reads its version, cellranger_env() applies the install's env.json to an
    environment as the `cellranger` launcher does, and run_replay() runs the worker below in a fresh
    process of the install's own Python.
  - The worker (`python -B qc_cell_calling_replay.py <work folder>`), which runs under that Python:
    it reads args.json from the work folder, calls the stage's main() as Martian would, and writes
    the files named below.

Why the environment matters: the install's env.json sets NPY_DISABLE_CPU_FEATURES=AVX512F, which
selects numpy's sort implementation. The second step takes its ambient barcodes from an unstable sort
by UMIs, where thousands of barcodes can tie, so without the setting the ambient set and the calls can
change. The second step's random generator is seeded once, when cellranger.stats is imported, so each
capture needs a fresh process.

Files the worker writes into the work folder:
  nonambient_calls.csv     the stage's own table of second-step candidates (barcode, umis,
                           ambient_loglk, pvalue, pvalue_adj, nonambient, genome, sample); its
                           header only when the second step had no candidate (no non-cell barcode
                           at its floor), in which case Cell Ranger keeps the first step's calls
  first_step_barcodes.txt  barcodes the first step called, one per line, in the stage's order
  ambient_barcodes.txt     barcodes of the ambient profile, one per line, in matrix order
  called_barcodes.txt      barcodes the stage calls cells in the end, in the stage's order
  replay.json              values of the run: chemistry, ambient ranks, false discovery rate,
                           first-step estimate and cutoff, floors, simulations, and the software
"""

import json
import os
import shutil
import subprocess
import sys

SUPPORTED_VERSION = "cellranger-9.0.1"
ENV_JSON = "env.json"
VERSION_FILE = ".version"
INSTALL_PYTHON = os.path.join("external", "anaconda", "bin", "python")
STAGE_DIR = os.path.join("mro", "rna", "stages", "counter")

ARGS_JSON = "args.json"
NONAMBIENT_CALLS = "nonambient_calls.csv"
FIRST_STEP_BARCODES = "first_step_barcodes.txt"
AMBIENT_BARCODES = "ambient_barcodes.txt"
CALLED_BARCODES = "called_barcodes.txt"
REPLAY_JSON = "replay.json"


class InstallNotFound(RuntimeError):
    """No usable Cell Ranger install was found from PATH."""


class ReplayError(RuntimeError):
    """The worker did not finish, or the stage did not behave as this replay assumes."""


def _is_install(folder):
    return os.path.isfile(os.path.join(folder, ENV_JSON)) and os.access(
        os.path.join(folder, INSTALL_PYTHON), os.X_OK
    )


def find_install(path=None):
    """The Cell Ranger install of the `cellranger` on PATH (or on `path`).

    It is the nearest folder above the executable, as found and then with links resolved, that holds
    env.json and Cell Ranger's own Python. Raises InstallNotFound when there is none.
    """
    executable = shutil.which("cellranger", path=path)
    if executable is None:
        raise InstallNotFound(
            "no `cellranger` on PATH: the cell-calling replay runs Cell Ranger's own code, so run "
            "with --use-envmodules (the rule loads the module named by modules.cellranger) or put "
            "the Cell Ranger install on PATH"
        )
    starts = [os.path.dirname(os.path.abspath(executable)), os.path.dirname(os.path.realpath(executable))]
    for start in starts:
        folder = start
        while True:
            if _is_install(folder):
                return folder
            parent = os.path.dirname(folder)
            if parent == folder:
                break
            folder = parent
    raise InstallNotFound(
        f"`cellranger` on PATH is {executable}, and no folder above it holds {ENV_JSON} and "
        f"{INSTALL_PYTHON}"
    )


def install_version(install):
    """The version an install records in its .version file (such as `cellranger-9.0.1`), or None."""
    try:
        with open(os.path.join(install, VERSION_FILE), encoding="utf-8") as handle:
            return handle.read().strip() or None
    except OSError:
        return None


def cellranger_env(install, environ):
    """A copy of `environ` with the install's env.json applied, as the `cellranger` launcher does.

    Each entry unsets a variable, sets it, prepends an install path to it, or sets it aside (keeps the
    old value under _TENX_<name> and empties it). PYTHONDONTWRITEBYTECODE is set as well, so that the
    replay writes nothing into a shared install.
    """
    with open(os.path.join(install, ENV_JSON), encoding="utf-8") as handle:
        entries = json.load(handle)["envs"]
    env = dict(environ)
    for entry in entries:
        key, kind, value = entry["key"], entry["type"], entry["value"]
        if kind == "unset":
            env.pop(key, None)
        elif kind == "string":
            env[key] = value
        elif kind == "path_prepend":
            path = os.path.join(install, value)
            env[key] = path + (":" + env[key] if env.get(key) else "")
        elif kind == "setaside":
            env["_TENX_" + key] = env.get(key, "")
            env[key] = ""
        else:
            raise ValueError(f"{install}/{ENV_JSON}: unknown entry type {kind!r} for {key}")
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def run_replay(install, args, workdir, log):
    """Run the worker on one capture in a fresh process of the install's Python.

    args holds the stage's inputs that the run recorded (see worker()); it is written to
    <workdir>/args.json together with the install path. The worker's output (Cell Ranger's own prints
    among it) goes to the open file `log`. Raises ReplayError when the worker fails.
    """
    with open(os.path.join(workdir, ARGS_JSON), "w", encoding="utf-8") as handle:
        json.dump(dict(args, install=install), handle, indent=1, sort_keys=True)
    command = [os.path.join(install, INSTALL_PYTHON), "-B", os.path.abspath(__file__), workdir]
    log.flush()
    returncode = subprocess.call(
        command,
        env=cellranger_env(install, os.environ),
        cwd=workdir,
        stdout=log,
        stderr=subprocess.STDOUT,
    )
    if returncode != 0:
        raise ReplayError(f"the replay of Cell Ranger's cell calling failed (exit {returncode}); see the log")


# --- the worker: runs under Cell Ranger's own Python ----------------------------------------------


class _Tee:
    """Copy what is printed to a list as well as to the stream."""

    def __init__(self, stream):
        self.stream = stream
        self.text = []

    def write(self, text):
        self.text.append(text)
        self.stream.write(text)

    def flush(self):
        self.stream.flush()


def _check_environment(install):
    """Stop unless this process is the install's Python with its env.json applied."""
    if not sys.dont_write_bytecode:
        raise ReplayError("run the worker with python -B, so that nothing is written into the install")
    if os.path.realpath(sys.executable) != os.path.realpath(os.path.join(install, INSTALL_PYTHON)):
        raise ReplayError(f"the worker runs under {sys.executable}, not under {install}'s own Python")
    with open(os.path.join(install, ENV_JSON), encoding="utf-8") as handle:
        entries = json.load(handle)["envs"]
    for entry in entries:
        if entry["type"] == "string" and os.environ.get(entry["key"]) != entry["value"]:
            raise ReplayError(
                f"{entry['key']} is {os.environ.get(entry['key'])!r}, the install's {ENV_JSON} sets "
                f"{entry['value']!r}: start the worker with run_replay()"
            )


def _locals_at_return(function, args, kwargs):
    """Call function(*args, **kwargs) and copy three of its local variables as it returns: the
    second step's floor, the most UMIs of an ambient-rank barcode and the number of candidates."""
    code = function.__code__
    found = []

    def on_return(frame, event, arg):
        if event == "return":
            local = frame.f_locals
            found.append(
                {
                    "max_background_umis": local.get("max_background_umis"),
                    "emptydrops_minimum_umis": local.get("emptydrops_minimum_umis"),
                    "n_eval_bcs": len(local["eval_bcs"]) if local.get("eval_bcs") is not None else None,
                    "returned_nothing": arg is None,
                }
            )
        return on_return

    def tracer(frame, event, arg):
        return on_return if event == "call" and frame.f_code is code else None

    previous = sys.gettrace()
    sys.settrace(tracer)
    try:
        function(*args, **kwargs)
    finally:
        sys.settrace(previous)
    if len(found) != 1 or not found[0]["returned_nothing"]:
        raise ReplayError("the second call of the second step did not return nothing, as the first did")
    return found[0]


def worker(workdir):
    """Run FILTER_BARCODES's main on the capture described by <workdir>/args.json.

    args.json holds: install, matrices_h5 (the kept raw matrix), reference_path (the reference
    folder, whose reference.json names the genomes), sample_id, chemistry_defs and gem_groups (both
    as the run recorded them in its molecule file). Every other input of the stage is what
    `cellranger count` passes for a Gene Expression run with no forced or expected cell count:
    `cellranger count` passes every cell-calling setting but those two as null, and the
    preconditions checked in qc_cell_calling.py hold.
    """
    import re
    import resource
    import time

    t_start = time.time()
    with open(os.path.join(workdir, ARGS_JSON), encoding="utf-8") as handle:
        given = json.load(handle)
    install = given["install"]
    _check_environment(install)

    # Martian puts the stage's folder first on sys.path and imports the stage module from it.
    sys.path[0] = os.path.join(install, STAGE_DIR)
    import numpy as np
    import pandas as pd

    import martian
    import filter_barcodes as stage  # its import seeds numpy's global generator, as in a run
    import cellranger.cell_calling as cr_cell
    import cellranger.cell_calling_helpers as helpers
    import cellranger.chemistry as cr_chemistry
    import cellranger.matrix as cr_matrix
    import cellranger.stats  # noqa: F401  its import seeds the second step's generator
    from cellranger.targeted.rtl_multiplexing import get_probe_bc_defn

    for module in (stage, cr_cell, helpers):
        if not os.path.realpath(module.__file__).startswith(os.path.realpath(install) + os.sep):
            raise ReplayError(f"{module.__name__} was imported from {module.__file__}, not from {install}")
    try:
        from numpy.core._multiarray_umath import __cpu_features__ as cpu_features
        avx512f_in_use = bool(cpu_features.get("AVX512F"))
    except ImportError:
        avx512f_in_use = None

    stage_dir = os.path.join(workdir, "stage")
    os.makedirs(stage_dir)
    correction_csv = os.path.join(workdir, "barcode_correction.csv")
    # Zero bytes: the stage reads this file only for Antibody and Antigen libraries; pandas raises
    # EmptyDataError on it and the stage then skips aggregate detection, as for a Gene Expression run.
    open(correction_csv, "w").close()
    null_param = {"per_gem_well": None, "per_sample": None}
    args = {
        "chemistry_defs": given["chemistry_defs"],
        "sample_id": given["sample_id"],
        "matrices_h5": given["matrices_h5"],
        "barcode_correction_csv": correction_csv,
        "is_antibody_only": False,
        "reference_path": given["reference_path"],
        "gem_groups": given["gem_groups"],
        "config": {
            "cell_barcodes": None,
            "disable_ab_aggregate_detection": False,
            "disable_high_occupancy_gem_detection": False,
            "emptydrops_minimum_umis": dict(null_param),
            "force_cells": dict(null_param),
            "global_minimum_umis": dict(null_param),
            "max_mito_percent": dict(null_param),
            "override_library_types": None,
            "override_mode": None,
            "recovered_cells": dict(null_param),
        },
        "target_set": None,
        "multi_graph": None,
        "per_barcode_metrics": None,
        "is_spatial": False,
        "probe_bc_def": None,
    }
    outs = {
        key: os.path.join(stage_dir, name)
        for key, name in {
            "summary": "summary.json",
            "filtered_barcodes": "filtered_barcodes.csv",
            "aggregate_barcodes": "aggregate_barcodes.csv",
            "filtered_matrices_h5": "filtered_matrices.h5",
            "filtered_matrices_mex": "filtered_matrices_mex",
            "nonambient_calls": NONAMBIENT_CALLS,
            "mitochondrial_summary": "mitochondrial_summary.csv",
            "isotype_normalization_factors": "isotype_normalization_factors.csv",
            "filtered_metrics_groups": "filtered_metrics_groups.json",
            "filtered_bcs_groups": "filtered_bcs_groups.bincode",
            "co_mitochondrial_summary": "co_mitochondrial_summary.csv",
        }.items()
    }

    # Wrap the helpers to copy what they return.
    seen = {"find": [], "range": [], "fdr": [], "profile": []}
    find_original = cr_cell.find_nonambient_barcodes

    def wrap(module, name, after):
        original = getattr(module, name)

        def wrapped(*a, **k):
            result = original(*a, **k)
            after(result, a, k)
            return result

        setattr(module, name, wrapped)

    def after_initial(result, a, k):
        seen["first_step_metrics"] = {key: dict(value.__dict__) for key, value in result[0].items()}
        seen["first_step"] = {key: list(value) for key, value in result[1].items()}
        seen["method"] = a[4]

    def after_find(result, a, k):
        entry = {
            "result": result,
            "bcs": np.array(a[0].bcs),
            "chemistry_description": a[2],
            "emptydrops_minimum_umis": k["emptydrops_minimum_umis"],
            "num_sims": k["num_sims"],
        }
        if result is None:
            # Kept for the second call only; otherwise the matrix is not held past the stage.
            entry["args"], entry["kwargs"] = a, k
        seen["find"].append(entry)

    wrap(helpers, "call_initial_cells", after_initial)
    wrap(cr_cell, "find_nonambient_barcodes", after_find)
    wrap(cr_cell, "est_background_profile_sgt", lambda r, a, k: seen["profile"].append(np.array(a[1])))
    wrap(cr_cell, "get_empty_drops_range", lambda r, a, k: seen["range"].append(tuple(int(x) for x in r)))
    wrap(cr_cell, "get_empty_drops_fdr", lambda r, a, k: seen["fdr"].append(float(r)))

    # Run the stage's main as Martian does; keep a copy of what it prints.
    print(f"Cell Ranger's own output from FILTER_BARCODES main ({install}):", flush=True)
    real_stdout = sys.stdout
    tee = _Tee(real_stdout)
    sys.stdout = tee
    t_main = time.time()
    try:
        stage.main(martian.Record(args), martian.Record(outs))
    finally:
        sys.stdout = real_stdout
    t_main = time.time() - t_main
    printed = "".join(tee.text)

    # The part of the stage's join that selects the barcodes: the calls are read back from the
    # chunk's files. Its later filters apply only to probe-barcode and targeted runs.
    filtered_bcs, _ = stage.parse_chunked_filtered_bcs([martian.Record(outs)])
    chemistry_def = cr_chemistry.get_primary_chemistry_def(args["chemistry_defs"])
    probe_bc_offset, _ = get_probe_bc_defn(chemistry_def["barcode"])
    is_targeted = cr_matrix.CountMatrix.load_feature_ref_from_h5_file(args["matrices_h5"]).has_target_features()

    def dec(barcode):
        return barcode.decode() if isinstance(barcode, bytes) else str(barcode)

    problems = []
    if seen.get("method") != helpers.FilterMethod.ORDMAG_NONAMBIENT:
        problems.append(f"the stage chose {seen.get('method')}, not ORDMAG_NONAMBIENT")
    if len(seen.get("first_step", {})) != 1 or len(seen.get("first_step_metrics", {})) != 1:
        problems.append("the first step ran on more than one GEM group or genome")
    if (
        len(seen["find"]) != 1
        or len(seen["range"]) != 1
        or len(seen["fdr"]) != 1
        or len(seen["profile"]) != 1
    ):
        problems.append(
            f"the second step ran {len(seen['find'])} times (ambient ranges {seen['range']}, "
            f"false discovery rates {seen['fdr']}, profiles {len(seen['profile'])}); expected once"
        )
    if probe_bc_offset is not None or is_targeted:
        problems.append("the library has probe barcodes or target features")
    if problems:
        raise ReplayError("; ".join(problems))

    find = seen["find"][0]
    result = find["result"]
    if result is None:
        # The second step returned nothing, so Cell Ranger keeps the first step's calls, and the
        # step's floor was not returned. Accepted only when it had computed its floor and found no
        # candidate (any other stop leaves candidates untested). Both are read from the step's own
        # local variables in a second call with the same arguments, made after the stage has
        # written its outputs. That path returns before the step's random draws, so the second
        # call repeats the first; it is traced, which the stage's own run is not.
        print("A second call of the second step, to read its floor (it returned nothing):", flush=True)
        local = _locals_at_return(find_original, find["args"], find["kwargs"])
        sys.stdout.flush()
        if local["max_background_umis"] is None or local["n_eval_bcs"] != 0:
            raise ReplayError(
                "the second step stopped before testing its candidates (Cell Ranger printed: "
                + " | ".join(line for line in printed.splitlines() if line.strip())
                + ")"
            )
        printed_background = re.findall(r"^Max background UMIs: (\d+)", printed, flags=re.M)
        if printed_background != [str(local["max_background_umis"])]:
            raise ReplayError("the second call of the second step differs from the first")
        floor = int(local["emptydrops_minimum_umis"])
        pd.DataFrame(
            columns=["barcode", "umis", "ambient_loglk", "pvalue", "pvalue_adj", "nonambient", "genome", "sample"]
        ).to_csv(outs["nonambient_calls"], index=False)
    else:
        floor = int(result.emptydrops_minimum_umis)
    calls = pd.read_csv(outs["nonambient_calls"], float_precision="round_trip", dtype={"barcode": str})
    if result is not None and (
        len(calls) != len(result.eval_bcs) or not np.array_equal(calls["pvalue_adj"].to_numpy(), result.pvalues_adj)
    ):
        raise ReplayError("the stage's nonambient_calls.csv does not match what the second step returned")
    (_, genome), first_step = next(iter(seen["first_step"].items()))
    metrics = next(iter(seen["first_step_metrics"].values()))
    found = re.findall(r"^Found recovered_cells = (\d+)", printed, flags=re.M)
    if len(found) != 1:
        raise ReplayError("the first step did not print one estimate of the cell count")
    background = re.findall(r"^Max background UMIs: (\d+)", printed, flags=re.M)
    ambient = find["bcs"][seen["profile"][0]]

    shutil.copyfile(outs["nonambient_calls"], os.path.join(workdir, NONAMBIENT_CALLS))
    for name, barcodes in (
        (FIRST_STEP_BARCODES, first_step),
        (AMBIENT_BARCODES, ambient),
        (CALLED_BARCODES, filtered_bcs),
    ):
        with open(os.path.join(workdir, name), "w", encoding="utf-8") as handle:
            handle.write("".join(dec(b) + "\n" for b in barcodes))

    low, high = seen["range"][0]
    usage = resource.getrusage(resource.RUSAGE_SELF)
    values = {
        "install": install,
        "cellranger_version": install_version(install),
        "python_version": sys.version.split()[0],
        "numpy_version": np.__version__,
        "npy_disable_cpu_features": os.environ.get("NPY_DISABLE_CPU_FEATURES"),
        "avx512f_in_use": avx512f_in_use,
        "filter_method": str(seen["method"]),
        "genome": dec(genome),
        "chemistry_description": find["chemistry_description"],
        "ambient_rank_low": low,
        "ambient_rank_high": high,
        "second_step_fdr": seen["fdr"][0],
        "first_step_estimated_cells": int(found[0]),
        "first_step_umi_cutoff": int(metrics["filtered_bcs_cutoff"]),
        "n_first_step_cells": len(first_step),
        "second_step_umi_floor_default": int(find["emptydrops_minimum_umis"]),
        "second_step_umi_floor": floor,
        "second_step_had_candidates": result is not None,
        "max_ambient_rank_umis": int(background[0]) if len(background) == 1 else None,
        "n_simulations": int(find["num_sims"]),
        "seconds_stage_main": round(t_main, 1),
        "seconds_total": round(time.time() - t_start, 1),
        "cpu_seconds": round(usage.ru_utime + usage.ru_stime, 1),
        "peak_rss_gb": round(usage.ru_maxrss / 1e6, 2),
    }
    with open(os.path.join(workdir, REPLAY_JSON), "w", encoding="utf-8") as handle:
        json.dump(values, handle, indent=1, sort_keys=True)
    print(
        "replay: first step %d cells, second step %d of %d candidates, %d called; "
        "stage main %.0f s, CPU %.0f s, peak %.2f GB"
        % (
            len(first_step),
            int(calls["nonambient"].sum()),
            len(calls),
            len(filtered_bcs),
            t_main,
            values["cpu_seconds"],
            values["peak_rss_gb"],
        ),
        flush=True,
    )
    shutil.rmtree(stage_dir)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: <cellranger install>/external/anaconda/bin/python -B qc_cell_calling_replay.py <work folder>")
    worker(sys.argv[1])
