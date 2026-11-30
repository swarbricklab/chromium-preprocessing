"""Write droplets.preprocessing.cell_calling.tsv.gz and captures.preprocessing.cell_calling.tsv.

Why Cell Ranger called each barcode a cell. Cell Ranger computes these values in its cell-calling
stage and deletes them with its run folder; this rule gets them back by running the stage's own code
again on the kept raw matrix (qc_cell_calling_replay.py, under Cell Ranger's own Python), then checks
that the replay calls exactly the kept cells and writes two tables through the one table writer.

Cell Ranger 9.0.1 calls cells in two steps. The first step calls every barcode within an order of
magnitude of a high-ranking barcode. The second step builds an ambient profile from the barcodes at a
fixed range of UMI ranks, tests every other barcode with at least a floor of UMIs against it, and calls
those whose counts are unlikely under the profile (adjusted p-value at or below a false discovery
rate that depends on the chemistry).

The replay is exact only where its preconditions hold, and they are checked first, from the run's own
records, in this order; the first that fails is named in the capture table:

  cellranger_version        the raw matrix and the molecule file were written by cellranger-9.0.1
  library_types             Gene Expression is the only library type and feature type
  count_pipeline            the run is `cellranger count` with one GEM group, not `cellranger multi`
  targeted                  the library has no target set and no probe barcode
  forced_or_expected_cells  the run was given no forced and no expected cell count
  reference                 the configured reference's hashes equal those the run recorded
  genomes                   the reference and the matrix's genes hold one genome
  cellranger_install        the Cell Ranger on PATH is cellranger-9.0.1

A capture that fails one gets an empty droplet table and a capture row with the status
precondition_not_met, the precondition named and every value empty. A capture that meets them all is
replayed; when the replay's cells differ from the kept filtered barcode list in content, the rule
stops and writes nothing.

Inputs: the kept raw matrix (.h5), molecule file (.h5), Cell Ranger's cell barcodes
(count/filtered/<capture>/barcodes.tsv.gz) and the reference folder of the config.
"""

import collections
import json
import logging
import os
import resource
import tempfile

import numpy as np
import pandas as pd

from qc_io import (
    GENE_EXPRESSION,
    STATUS_ASSESSED,
    STATUS_NOT_ASSESSED,
    STATUS_PRECONDITION_NOT_MET,
    gex_umis_per_barcode,
    read_barcode_list,
    read_dictionary,
    read_gex_matrix,
    write_table,
)
from qc_cell_calling_replay import (
    AMBIENT_BARCODES,
    CALLED_BARCODES,
    FIRST_STEP_BARCODES,
    NONAMBIENT_CALLS,
    REPLAY_JSON,
    SUPPORTED_VERSION,
    find_install,
    install_version,
    run_replay,
)

DROPLETS = "droplets.preprocessing.cell_calling"
CAPTURES = "captures.preprocessing.cell_calling"
PRECONDITIONS = (
    "cellranger_version",
    "library_types",
    "count_pipeline",
    "targeted",
    "forced_or_expected_cells",
    "reference",
    "genomes",
    "cellranger_install",
)
FIRST_STEP = "first_step"
SECOND_STEP = "second_step"
NOT_CALLED = "not_called"

Replay = collections.namedtuple("Replay", "values first_step ambient called calls")


class ReplayMismatch(RuntimeError):
    """The replay's cells are not the kept cells, or the stage did not behave as assumed."""


# --- the run's own records --------------------------------------------------------------------------


def _text(value):
    if value is None:
        return None
    return value.decode() if isinstance(value, bytes) else str(value)


def read_run_metadata(raw_matrix, molecule_info, reference_dir):
    """What the run recorded about itself, as plain values for check_preconditions().

    Reads the raw matrix's attributes and feature list, the molecule file's metrics_json and
    library_info, and <reference_dir>/reference.json. A value that is not recorded is None.
    """
    import h5py

    meta = {}
    with h5py.File(raw_matrix, "r") as handle:
        meta["matrix_software_version"] = _text(handle.attrs.get("software_version"))
        meta["matrix_chemistry_description"] = _text(handle.attrs.get("chemistry_description"))
        features = handle["matrix/features"]
        feature_types = np.char.decode(features["feature_type"][:].astype(bytes), "utf-8")
        genomes = np.char.decode(features["genome"][:].astype(bytes), "utf-8")
        meta["matrix_feature_types"] = sorted(set(feature_types.tolist()))
        meta["matrix_gene_genomes"] = sorted(set(genomes[feature_types == GENE_EXPRESSION].tolist()))
        names = []
        features.visit(names.append)
        meta["matrix_has_target_sets"] = any("target_sets" in name for name in names)
    with h5py.File(molecule_info, "r") as handle:
        metrics = json.loads(_text(handle["metrics_json"][()]))
        libraries = json.loads(_text(handle["library_info"][()][0]))
    meta["molecule_cellranger_version"] = metrics.get("cellranger_version")
    meta["molecule_info_type"] = metrics.get("molecule_info_type")
    meta["has_multi_config"] = "multi_config_sha" in metrics
    meta["gem_groups"] = metrics.get("gem_groups")
    meta["library_types"] = sorted({lib.get("library_type") for lib in libraries})
    meta["target_set_names"] = sorted({lib["target_set_name"] for lib in libraries if lib.get("target_set_name")})
    meta["chemistry_defs"] = metrics.get("chemistry_defs")
    gex_chemistry = (metrics.get("chemistry_defs") or {}).get(GENE_EXPRESSION) or {}
    meta["barcode_kinds"] = sorted({part.get("kind") for part in gex_chemistry.get("barcode") or []})
    meta["run_fasta_hash"] = metrics.get("reference_fasta_hash")
    meta["run_gtf_hash"] = metrics.get("reference_gtf_hash")
    reference_json = os.path.join(reference_dir, "reference.json")
    try:
        with open(reference_json, encoding="utf-8") as handle:
            reference = json.load(handle)
    except (OSError, ValueError):
        reference = {}
    meta["reference_json_found"] = bool(reference)
    meta["reference_fasta_hash"] = reference.get("fasta_hash")
    meta["reference_gtf_hash"] = reference.get("gtf_hash")
    meta["reference_genomes"] = reference.get("genomes")
    return meta


def check_preconditions(meta, version=SUPPORTED_VERSION):
    """The preconditions that fail, in PRECONDITIONS order, as (name, reason) pairs; [] when all hold.

    `meta` is the dictionary read_run_metadata() returns. cellranger_install is checked apart, from
    the install found on PATH (see main()).
    """
    failed = []

    def need(name, ok, reason):
        if not ok:
            failed.append((name, reason))

    need(
        "cellranger_version",
        meta.get("matrix_software_version") == version and meta.get("molecule_cellranger_version") == version,
        f"the raw matrix was written by {meta.get('matrix_software_version')} and the molecule file by "
        f"{meta.get('molecule_cellranger_version')}; the replay is exact for {version} only",
    )
    need(
        "library_types",
        meta.get("library_types") == [GENE_EXPRESSION] and meta.get("matrix_feature_types") == [GENE_EXPRESSION],
        f"library types {meta.get('library_types')} and feature types {meta.get('matrix_feature_types')}; "
        f"the replay needs {GENE_EXPRESSION} only",
    )
    gem_groups = meta.get("gem_groups")
    need(
        "count_pipeline",
        meta.get("molecule_info_type") == "count"
        and not meta.get("has_multi_config")
        and isinstance(gem_groups, dict)
        and len(gem_groups) == 1,
        f"molecule file of type {meta.get('molecule_info_type')!r}, multi config recorded: "
        f"{bool(meta.get('has_multi_config'))}, GEM groups {sorted(gem_groups) if isinstance(gem_groups, dict) else gem_groups}; "
        "the replay passes the inputs of a `cellranger count` run with one GEM group",
    )
    need(
        "targeted",
        not meta.get("matrix_has_target_sets")
        and not meta.get("target_set_names")
        and meta.get("barcode_kinds") == ["gel_bead"],
        f"target sets in the matrix: {bool(meta.get('matrix_has_target_sets'))}, target set names "
        f"{meta.get('target_set_names')}, barcode parts {meta.get('barcode_kinds')}; the replay needs a "
        "gel-bead barcode and no target set",
    )
    groups = gem_groups.values() if isinstance(gem_groups, dict) else []
    need(
        "forced_or_expected_cells",
        isinstance(gem_groups, dict)
        and all(isinstance(g, dict) and g.get("force_cells") is None and g.get("recovered_cells") is None for g in groups),
        f"cell counts given per GEM group: {gem_groups}; the replay passes no forced or expected count",
    )
    need(
        "reference",
        meta.get("reference_json_found")
        and meta.get("reference_fasta_hash") is not None
        and meta.get("reference_fasta_hash") == meta.get("run_fasta_hash")
        and meta.get("reference_gtf_hash") == meta.get("run_gtf_hash"),
        f"reference.json found: {bool(meta.get('reference_json_found'))}; its FASTA and GTF hashes "
        f"{meta.get('reference_fasta_hash')}, {meta.get('reference_gtf_hash')}; the run recorded "
        f"{meta.get('run_fasta_hash')}, {meta.get('run_gtf_hash')}",
    )
    genomes = meta.get("reference_genomes")
    need(
        "genomes",
        isinstance(genomes, list) and len(genomes) == 1 and meta.get("matrix_gene_genomes") == genomes,
        f"reference genomes {genomes}, genomes of the matrix's genes {meta.get('matrix_gene_genomes')}; "
        "the replay needs one genome",
    )
    return failed


# --- the replay's files -----------------------------------------------------------------------------


def _read_lines(path):
    with open(path, encoding="utf-8") as handle:
        return np.array([line.rstrip("\n") for line in handle if line.strip()], dtype=str)


def read_replay(workdir):
    """The files the replay wrote into workdir, as a Replay."""
    with open(os.path.join(workdir, REPLAY_JSON), encoding="utf-8") as handle:
        values = json.load(handle)
    calls = pd.read_csv(
        os.path.join(workdir, NONAMBIENT_CALLS), float_precision="round_trip", dtype={"barcode": str}
    )
    return Replay(
        values=values,
        first_step=_read_lines(os.path.join(workdir, FIRST_STEP_BARCODES)),
        ambient=_read_lines(os.path.join(workdir, AMBIENT_BARCODES)),
        called=_read_lines(os.path.join(workdir, CALLED_BARCODES)),
        calls=calls,
    )


# --- the tables -------------------------------------------------------------------------------------


def _columns(table):
    return [c.column for c in read_dictionary()[table]]


def _capture_row(capture_id, status, failed_precondition=None, values=None):
    """One row of the capture table; values maps a column to its value (missing columns are empty)."""
    values = values or {}
    row = {}
    for column in _columns(CAPTURES):
        if column == "capture_id":
            row[column] = capture_id
        elif column == "cell_calling_status":
            row[column] = status
        elif column == "cell_calling_failed_precondition":
            row[column] = failed_precondition
        else:
            row[column] = values.get(column)
    frame = pd.DataFrame([row], columns=_columns(CAPTURES))
    for column, dictionary_column in zip(frame.columns, read_dictionary()[CAPTURES]):
        if dictionary_column.type == "int":
            frame[column] = pd.array(frame[column].tolist(), dtype="Int64")
        elif dictionary_column.type == "float":
            frame[column] = frame[column].astype("float64")
    return frame


def precondition_tables(capture_id, failed_precondition):
    """The tables of a capture that fails a precondition: no droplet rows, one capture row with the
    status and the precondition named, every value empty."""
    if failed_precondition not in PRECONDITIONS:
        raise ValueError(f"unknown precondition {failed_precondition!r}")
    droplets = pd.DataFrame({column: pd.Series(dtype=object) for column in _columns(DROPLETS)})
    return droplets, _capture_row(capture_id, STATUS_PRECONDITION_NOT_MET, failed_precondition)


def assemble_tables(capture_id, replay, barcodes, umis, cell_barcodes):
    """The two tables of a replayed capture.

    barcodes and umis: every barcode of the raw matrix and its Gene Expression UMIs; cell_barcodes:
    Cell Ranger's kept cell list. Raises ReplayMismatch when the replay's cells differ in content from
    the kept list, or when the stage's records do not agree with each other or with the matrix.
    """
    barcodes = np.asarray(barcodes, dtype=str)
    umis = np.asarray(umis, dtype=np.int64)
    position = pd.Series(np.arange(len(barcodes)), index=barcodes)
    if not position.index.is_unique:
        raise ReplayMismatch("the raw matrix lists a barcode twice")
    calls = replay.calls
    values = replay.values

    for name, listed in (
        ("first-step cells", replay.first_step),
        ("second-step candidates", calls["barcode"].to_numpy(dtype=str)),
        ("ambient barcodes", replay.ambient),
        ("cells", replay.called),
    ):
        unknown = np.setdiff1d(listed, barcodes)
        if len(unknown):
            raise ReplayMismatch(f"{len(unknown)} of the replay's {name} are not barcodes of the raw matrix")

    # The built-in check: the replay calls exactly the kept cells.
    called, kept = set(replay.called.tolist()), set(np.asarray(cell_barcodes, dtype=str).tolist())
    if called != kept:
        raise ReplayMismatch(
            f"the replay called {len(called)} cells and the kept filtered barcode list holds {len(kept)}; "
            f"{len(called - kept)} called only by the replay and {len(kept - called)} only in the kept list. "
            "The replay is not exact for this capture, so no values are written"
        )
    first = set(replay.first_step.tolist())
    second = set(calls.loc[calls["nonambient"].astype(bool), "barcode"].tolist())
    if called != first | second or first & second:
        raise ReplayMismatch("the cells are not the first step's calls plus the second step's")
    candidate_umis = umis[position[calls["barcode"]].to_numpy()]
    if not np.array_equal(candidate_umis, calls["umis"].to_numpy(dtype=np.int64)):
        raise ReplayMismatch("the second step's UMI counts differ from the raw matrix's Gene Expression UMIs")
    floor = int(values["second_step_umi_floor"])
    default_floor = int(values["second_step_umi_floor_default"])
    is_first = np.isin(barcodes, replay.first_step)
    expected = set(barcodes[(umis >= floor) & ~is_first].tolist())
    tested = set(calls["barcode"].tolist())
    if tested != expected:
        raise ReplayMismatch(
            f"the second step tested {len(tested)} barcodes; {len(expected)} non-cells have at least "
            f"{floor} UMIs. The stage did not test every barcode at or above its floor"
        )

    # One row per barcode either step considered: first-step cells, second-step candidates and the
    # ambient set.
    rows = np.union1d(np.union1d(replay.first_step, calls["barcode"].to_numpy(dtype=str)), replay.ambient)
    by_barcode = calls.set_index("barcode")
    in_calls = np.isin(rows, calls["barcode"].to_numpy(dtype=str))
    step = np.where(
        np.isin(rows, replay.first_step), FIRST_STEP, np.where(np.isin(rows, list(second)), SECOND_STEP, NOT_CALLED)
    )
    droplets = pd.DataFrame(
        {
            "capture_id": capture_id,
            "barcode": rows,
            "n_umi_cell_calling": umis[position[rows].to_numpy()],
            "cell_calling_step": step,
            "second_step_status": np.where(in_calls, STATUS_ASSESSED, STATUS_NOT_ASSESSED),
            "second_step_log_likelihood": by_barcode["ambient_loglk"].reindex(rows).to_numpy(dtype=np.float64),
            "second_step_pvalue": by_barcode["pvalue"].reindex(rows).to_numpy(dtype=np.float64),
            "second_step_pvalue_adj": by_barcode["pvalue_adj"].reindex(rows).to_numpy(dtype=np.float64),
            "is_in_cell_calling_ambient_set": np.isin(rows, replay.ambient),
        },
        columns=_columns(DROPLETS),
    )

    n_simulations = int(values["n_simulations"])
    is_called = np.isin(barcodes, replay.called)
    capture = _capture_row(
        capture_id,
        STATUS_ASSESSED,
        values={
            "cell_calling_chemistry_raw": values["chemistry_description"],
            "cell_calling_ambient_rank_low": values["ambient_rank_low"],
            "cell_calling_ambient_rank_high": values["ambient_rank_high"],
            "n_cell_calling_ambient_barcodes": len(replay.ambient),
            "second_step_fdr": values["second_step_fdr"],
            "first_step_estimated_cells": values["first_step_estimated_cells"],
            "first_step_umi_cutoff": values["first_step_umi_cutoff"],
            "second_step_umi_floor_default": default_floor,
            "second_step_umi_floor": floor,
            "n_cell_calling_cells": len(called),
            "n_first_step_cells": len(first),
            "n_second_step_tested": len(calls),
            "n_second_step_cells": len(second),
            "n_second_step_kept_ambient": len(calls) - len(second),
            "n_second_step_untested_below_floor": int(((umis >= default_floor) & (umis < floor) & ~is_called).sum()),
            "n_second_step_simulations": n_simulations,
            "second_step_pvalue_floor": 1.0 / (1 + n_simulations),
        },
    )
    return droplets, capture


# --- the rule ---------------------------------------------------------------------------------------


def main(raw_matrix, molecule_info, cell_barcodes, reference_dir, droplets_out, captures_out, capture_id,
         log_path, replay=run_replay):
    """Check the preconditions, replay the stage when they hold, and write both tables."""
    meta = read_run_metadata(raw_matrix, molecule_info, reference_dir)
    logging.info("%s: run records %s", capture_id, json.dumps(meta, sort_keys=True))
    failed = check_preconditions(meta)
    install = None
    if not failed:
        install = find_install()
        version = install_version(install)
        logging.info("Cell Ranger install on PATH: %s (%s)", install, version)
        if version != SUPPORTED_VERSION:
            failed = [("cellranger_install", f"the install on PATH is {version}; the replay needs {SUPPORTED_VERSION}")]
    for name, reason in failed:
        logging.info("precondition not met: %s: %s", name, reason)

    if failed:
        droplets, capture = precondition_tables(capture_id, failed[0][0])
    else:
        args = {
            "matrices_h5": os.path.abspath(raw_matrix),
            "reference_path": os.path.abspath(reference_dir),
            "sample_id": capture_id,
            "chemistry_defs": meta["chemistry_defs"],
            "gem_groups": sorted(int(g) for g in meta["gem_groups"]),
        }
        with tempfile.TemporaryDirectory(prefix="qc_cell_calling_") as workdir:
            with open(log_path, "a", encoding="utf-8") as log:
                replay(install, args, workdir, log)
            work_bytes = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(workdir) for f in fs)
            result = read_replay(workdir)
        logging.info("replay values %s; work folder held %d bytes", json.dumps(result.values, sort_keys=True), work_bytes)
        matrix = read_gex_matrix(raw_matrix)
        umis = gex_umis_per_barcode(matrix)
        cells = read_barcode_list(cell_barcodes)
        droplets, capture = assemble_tables(capture_id, result, matrix.barcodes, umis, cells)
        logging.info(
            "the replay calls the kept cells (%d), in the kept order: %s",
            len(cells),
            list(result.called) == list(cells),
        )
    n_droplets = write_table(droplets, droplets_out, DROPLETS)
    write_table(capture, captures_out, CAPTURES)
    logging.info(
        "rule peak memory: self %.2f GB, replay %.2f GB",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6,
        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6,
    )
    logging.info(
        "%s: status %s%s; %d droplet rows written to %s",
        capture_id,
        capture.loc[0, "cell_calling_status"],
        f" ({failed[0][0]})" if failed else "",
        n_droplets,
        droplets_out,
    )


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
        reference_dir=snakemake.input.reference,
        droplets_out=snakemake.output.droplets,
        captures_out=snakemake.output.captures,
        capture_id=snakemake.wildcards.capture,
        log_path=str(snakemake.log[0]),
    )
