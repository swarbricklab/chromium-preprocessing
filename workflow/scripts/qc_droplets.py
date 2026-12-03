"""Write droplets.preprocessing.tsv.gz for one capture: one row per droplet candidate.

The rows are the domain `droplet_candidates`: every barcode of the raw matrix with at least the UMI
floor of Gene Expression UMIs (params.qc.umi-floor), every barcode Cell Ranger called a cell, and every
barcode of the predemux list when predemux is on. A barcode in the domain through a list keeps its row
when it has no molecule. The key is (capture_id, barcode), where the barcode is the molecule file's
barcode with its own GEM group appended, as the raw matrix and the BAM CB tag write it.

Inputs: the molecule file (count: molecule_info.h5; multi: the capture-wide raw_molecule_info.h5), the
capture-wide raw matrix (.h5), Cell Ranger's cell barcodes and, when predemux is on, the predemux list.
Every value counts Gene Expression features only, so antibody counts of a multi capture move none.

How the script is built, for a change that adds columns:

  1. load_capture() reads each input once. The molecule file is read in one pass (molecule_pass) that
     keeps per-barcode sums and drops the per-molecule arrays; the raw matrix is read once and kept
     (Capture.matrix: Gene Expression counts, genes by barcodes). It checks that the molecule
     barcodes are raw-matrix barcodes and that Gene Expression UMIs per barcode agree between the
     two files, and stops otherwise.
  2. Each function in COLUMN_GROUPS adds one group of columns. It takes the Capture and returns
     {column: values}, one value per table row (Capture.rows are the rows' positions in the raw
     matrix). A new group is a function add_<group>_columns(capture), appended to COLUMN_GROUPS,
     with its columns added to the column dictionary; build_table() puts the columns in the
     dictionary's order.
  3. write_table() in qc_io.py checks the table against the dictionary and writes it.
"""

import collections
import logging

import numpy as np
import pandas as pd

from qc_io import (
    STATUS_ASSESSED,
    STATUS_PREDEMUX_NOT_RUN,
    gex_umis_per_barcode,
    read_barcode_list,
    read_dictionary,
    read_gex_matrix,
    read_molecule_barcodes,
    write_table,
)

TABLE = "droplets.preprocessing"
# Molecules summed per step of the molecule pass, to bound the temporary arrays.
CHUNK = 1 << 25

# Sums over the Gene Expression molecules of each barcode, aligned to a barcode list.
MoleculeSums = collections.namedtuple(
    "MoleculeSums", "n_umi n_reads n_one_read n_non_transcriptomic"
)

Capture = collections.namedtuple(
    "Capture",
    "capture_id barcodes matrix gex_umis molecule_sums is_cell is_predemux umi_floor rows",
)
Capture.__doc__ = """One capture's inputs, each read once.

capture_id: the capture; barcodes: every barcode of the raw matrix, in file order; matrix: the raw
matrix's Gene Expression part (qc_io.GexMatrix); gex_umis: Gene Expression UMIs per raw-matrix barcode;
molecule_sums: MoleculeSums aligned to barcodes; is_cell: Cell Ranger cell, per raw-matrix barcode;
is_predemux: kept by predemux, per raw-matrix barcode, or None when predemux is off; umi_floor: the
UMI floor; rows: positions in the raw matrix of the table's rows (the droplet candidates).
"""


def _examples(values, n=3):
    return ", ".join(str(v) for v in list(values)[:n])


def molecule_pass(path):
    """Sum the Gene Expression molecules of each barcode of a molecule file, in one pass.

    Returns (barcodes, MoleculeSums): the distinct barcodes that hold a molecule, with their GEM group
    appended (qc_io.read_molecule_barcodes), and per barcode its Gene Expression molecules, the reads
    counted to them (the file's `count`), those with exactly one read, and those Cell Ranger marks
    `umi_type` 0 (none of the molecule's reads confidently mapped to an annotated transcript). When
    the run did not count introns (counts_introns), every counted molecule is transcriptomic by
    construction, so n_non_transcriptomic is None rather than a count of 0.
    """
    import h5py

    molecules = read_molecule_barcodes(path)
    n_barcodes = len(molecules.barcodes)
    n_umi = gex_umis_per_barcode(molecules)
    sums = {name: np.zeros(n_barcodes, dtype=np.int64) for name in MoleculeSums._fields[1:]}
    if counts_introns(path) is False:
        sums["n_non_transcriptomic"] = None
    with h5py.File(path, "r") as handle:
        if "umi_type" not in handle and sums["n_non_transcriptomic"] is not None:
            raise ValueError(
                f"{path}: no umi_type dataset; the non-transcriptomic share needs a molecule file "
                "that records it"
            )
        count, umi_type = handle["count"], handle.get("umi_type")
        for start in range(0, len(molecules.molecule_barcode), CHUNK):
            part = slice(start, start + CHUNK)
            barcode = molecules.molecule_barcode[part]
            is_gex = molecules.is_gex[part]
            reads = count[part]
            weights = {"n_reads": np.where(is_gex, reads, 0), "n_one_read": is_gex & (reads == 1)}
            if sums["n_non_transcriptomic"] is not None:
                weights["n_non_transcriptomic"] = is_gex & (umi_type[part] == 0)
            for name, weight in weights.items():
                sums[name] += np.bincount(barcode, weights=weight, minlength=n_barcodes).astype(
                    np.int64
                )
    return molecules.barcodes, MoleculeSums(n_umi=n_umi, **sums)


def counts_introns(path):
    """Whether the run counted intronic reads (analysis_parameters.include_introns of the molecule
    file's metrics_json): True, False, or None when the file does not record it."""
    import json

    import h5py

    with h5py.File(path, "r") as handle:
        if "metrics_json" not in handle:
            return None
        metrics = json.loads(handle["metrics_json"][()])
    value = (metrics.get("analysis_parameters") or {}).get("include_introns")
    return value if isinstance(value, bool) else None


def align_molecule_sums(molecule_barcodes, sums, raw_index):
    """MoleculeSums of the molecule file's barcodes, moved onto the raw matrix's barcodes (raw_index,
    a pandas Index of them; 0 for a raw-matrix barcode without a molecule). Stops when a molecule
    barcode is not a raw-matrix barcode, which a wrong GEM-group suffix or files of two runs would
    cause."""
    position = raw_index.get_indexer(molecule_barcodes)
    missing = position < 0
    if missing.any():
        raise ValueError(
            f"{int(missing.sum())} of {len(molecule_barcodes)} molecule-file barcodes (with their GEM "
            f"group appended) are not barcodes of the raw matrix, such as "
            f"{_examples(molecule_barcodes[missing])}"
        )
    aligned = {}
    for name, values in sums._asdict().items():
        if values is None:
            aligned[name] = None
            continue
        out = np.zeros(len(raw_index), dtype=np.int64)
        out[position] = values
        aligned[name] = out
    return MoleculeSums(**aligned)


def check_umis_agree(raw_barcodes, matrix_umis, molecule_umis):
    """Stop unless Gene Expression UMIs per barcode are equal in the raw matrix and the molecule file."""
    differ = matrix_umis != molecule_umis
    if differ.any():
        which = np.flatnonzero(differ)[:3]
        detail = ", ".join(
            f"{raw_barcodes[i]} (matrix {matrix_umis[i]}, molecules {molecule_umis[i]})" for i in which
        )
        raise ValueError(
            f"Gene Expression UMIs disagree between the raw matrix and the molecule file for "
            f"{int(differ.sum())} barcodes, such as {detail}"
        )


def membership(raw_index, listed, what):
    """True for each raw-matrix barcode (raw_index, a pandas Index of them) on a barcode list. Stops
    when a listed barcode is not a barcode of the raw matrix."""
    position = raw_index.get_indexer(listed)
    missing = position < 0
    if missing.any():
        absent = sorted(set(np.asarray(listed)[missing]))
        raise ValueError(
            f"{len(absent)} of {len(set(listed))} {what} are not barcodes of the raw matrix, such as "
            f"{_examples(absent)}"
        )
    is_listed = np.zeros(len(raw_index), dtype=bool)
    is_listed[position] = True
    return is_listed


def load_capture(capture_id, molecule_info, raw_matrix, cell_barcodes, predemux_barcodes, umi_floor):
    """Read one capture's inputs once and fix the table's rows. predemux_barcodes is None when
    predemux is off."""
    umi_floor = int(umi_floor)
    if umi_floor < 1:
        raise ValueError(f"the UMI floor must be at least 1, got {umi_floor}")
    molecule_barcodes, sums = molecule_pass(molecule_info)
    matrix = read_gex_matrix(raw_matrix)
    barcodes = matrix.barcodes
    raw_index = pd.Index(barcodes)
    if not raw_index.is_unique:
        raise ValueError(f"{raw_matrix}: the raw matrix lists a barcode twice")
    molecule_sums = align_molecule_sums(molecule_barcodes, sums, raw_index)
    gex_umis = gex_umis_per_barcode(matrix)
    check_umis_agree(barcodes, gex_umis, molecule_sums.n_umi)
    is_cell = membership(raw_index, read_barcode_list(cell_barcodes), "Cell Ranger cells")
    is_predemux = None
    if predemux_barcodes is not None:
        is_predemux = membership(raw_index, read_barcode_list(predemux_barcodes), "predemux barcodes")
    in_domain = (gex_umis >= umi_floor) | is_cell
    if is_predemux is not None:
        in_domain |= is_predemux
    return Capture(
        capture_id=capture_id,
        barcodes=barcodes,
        matrix=matrix,
        gex_umis=gex_umis,
        molecule_sums=molecule_sums,
        is_cell=is_cell,
        is_predemux=is_predemux,
        umi_floor=umi_floor,
        rows=np.flatnonzero(in_domain),
    )


# --- column groups ---------------------------------------------------------------------------


def _share(numerator, denominator):
    """numerator / denominator as floats, NaN (written empty) where the denominator is 0."""
    numerator = np.asarray(numerator, dtype=np.float64)
    denominator = np.asarray(denominator, dtype=np.float64)
    out = np.full(numerator.shape, np.nan)
    np.divide(numerator, denominator, out=out, where=denominator > 0)
    return out


def genes_per_barcode(matrix):
    """Gene Expression features with at least one UMI, per barcode of a GexMatrix."""
    counts = matrix.counts
    if (counts.data == 0).any():
        counts = counts.copy()
        counts.eliminate_zeros()
    return np.diff(counts.indptr).astype(np.int64)


def umi_rank(umis):
    """Rank by UMIs, 1 for the most: 1 plus the number of barcodes with more UMIs. Tied barcodes
    share the best rank of the tie, so the rank does not depend on the order of the barcodes."""
    ordered = np.sort(umis)
    return (len(umis) - np.searchsorted(ordered, umis, side="right") + 1).astype(np.int64)


def add_key_columns(capture):
    return {"capture_id": capture.capture_id, "barcode": capture.barcodes[capture.rows]}


def add_depth_columns(capture):
    """UMIs and genes from the raw matrix, reads from the molecule file."""
    rows = capture.rows
    sums = capture.molecule_sums
    return {
        "n_umi": capture.gex_umis[rows],
        "n_genes": genes_per_barcode(capture.matrix)[rows],
        "n_reads": sums.n_reads[rows],
        "reads_per_umi": _share(sums.n_reads[rows], sums.n_umi[rows]),
    }


def add_molecule_columns(capture):
    """Shares of the barcode's Gene Expression molecules, from the molecule file."""
    rows = capture.rows
    sums = capture.molecule_sums
    if sums.n_non_transcriptomic is None:
        # The run did not count introns: no counted molecule can be non-transcriptomic.
        non_transcriptomic = np.full(len(rows), np.nan)
    else:
        non_transcriptomic = _share(sums.n_non_transcriptomic[rows], sums.n_umi[rows])
    return {
        "share_molecules_one_read": _share(sums.n_one_read[rows], sums.n_umi[rows]),
        "share_molecules_non_transcriptomic": non_transcriptomic,
    }


def add_rank_columns(capture):
    return {"umi_rank": umi_rank(capture.gex_umis)[capture.rows]}


def add_membership_columns(capture):
    """Cell Ranger cell, kept by predemux (empty with a status when predemux is off), at or above
    the UMI floor."""
    rows = capture.rows
    if capture.is_predemux is None:
        kept = pd.array([None] * len(rows), dtype="boolean")
        status = STATUS_PREDEMUX_NOT_RUN
    else:
        kept = capture.is_predemux[rows]
        status = STATUS_ASSESSED
    return {
        "is_cellranger_cell": capture.is_cell[rows],
        "is_predemux_kept": kept,
        "predemux_status": status,
        "is_at_or_above_umi_floor": capture.gex_umis[rows] >= capture.umi_floor,
    }


# A new group of columns appends its add_<group>_columns function here.
COLUMN_GROUPS = [
    add_key_columns,
    add_depth_columns,
    add_molecule_columns,
    add_rank_columns,
    add_membership_columns,
]


def build_table(capture, dictionary=None):
    """The droplet table of one capture, with its columns in the column dictionary's order."""
    columns = {}
    for add in COLUMN_GROUPS:
        group = add(capture)
        repeated = set(group) & set(columns)
        if repeated:
            raise ValueError(f"{add.__name__} adds columns already added: {sorted(repeated)}")
        columns.update(group)
    table = pd.DataFrame(columns, index=pd.RangeIndex(len(capture.rows)))
    dictionary = read_dictionary() if dictionary is None else dictionary
    order = [c.column for c in dictionary[TABLE]]
    if set(order) != set(table.columns):
        raise ValueError(
            f"columns built {sorted(table.columns)} differ from the dictionary's {sorted(order)}"
        )
    return table[order]


def main(
    molecule_info, raw_matrix, cell_barcodes, predemux_barcodes, output, capture_id, umi_floor
):
    capture = load_capture(
        capture_id, molecule_info, raw_matrix, cell_barcodes, predemux_barcodes, umi_floor
    )
    table = build_table(capture)
    n_rows = write_table(table, output, TABLE)
    at_floor = capture.gex_umis >= capture.umi_floor
    logging.info(
        "%s: %d raw-matrix barcodes, %d with a Gene Expression UMI; Gene Expression UMIs agree "
        "between the raw matrix and the molecule file for every barcode",
        capture_id,
        len(capture.barcodes),
        int((capture.gex_umis > 0).sum()),
    )
    logging.info(
        "%s: %d at or above %d UMIs, %d Cell Ranger cells, %s predemux barcodes; %d rows written to %s",
        capture_id,
        int(at_floor.sum()),
        capture.umi_floor,
        int(capture.is_cell.sum()),
        "no" if capture.is_predemux is None else int(capture.is_predemux.sum()),
        n_rows,
        output,
    )
    return table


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
        molecule_info=snakemake.input.molecule_info,
        raw_matrix=snakemake.input.raw_matrix,
        cell_barcodes=snakemake.input.cell_barcodes,
        predemux_barcodes=_optional(snakemake.input.get("predemux_barcodes", [])),
        output=snakemake.output.table,
        capture_id=snakemake.wildcards.capture,
        umi_floor=snakemake.params.umi_floor,
    )
