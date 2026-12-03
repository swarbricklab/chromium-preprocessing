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

Gene shares and sex markers. The settings (Capture.settings) name a Python regular expression per
gene set (GENE_SETS), the number of most abundant genes for the complexity share, and the sex
typing's markers: one X-inactivation gene and a list of chrY genes. A gene set holds every Gene
Expression feature whose name the pattern matches with re.search. A marker is the first feature with
exactly its name, as the sex typing counts it (it makes repeated names unique and keeps the first
one as the name). Column names are fixed whatever the settings. load_capture() resolves the sets
and markers against the raw matrix's feature list before the molecule pass (Capture.selection): a
gene set that matches no feature, an absent X marker or a list of chrY markers none of which is
present stops the rule there, so a zero is never written for a set that the reference does not hold.
A chrY marker absent while others are present, and a marker name held by more than one feature, are
logged once. Each marker gene's count goes to a sibling table,
droplets.preprocessing.sex_markers.tsv.gz, keyed (capture_id, barcode, gene_id), with a row only for
a droplet candidate and marker gene with at least one UMI (build_sex_marker_table).

Ambient profile. qc_ambient.py builds a descriptive profile of the capture's ambient RNA from the raw matrix's
barcodes at a stated window of UMI ranks (the bounds Cell Ranger 9.0.1 uses for the capture's chemistry,
read from the molecule file, or params.qc.ambient.rank-window), with ties broken by barcode. load_capture()
builds it once (Capture.ambient). The droplet table gains each barcode's UMIs on the profile's N commonest
genes (the module constant ambient_commonest_genes) with their share, whether the barcode is in the window, and the
profile's status; two sibling tables hold each gene's UMIs and rank in the profile
(genes.preprocessing.ambient_rank_window.tsv.gz) and the capture's window and profile values
(captures.preprocessing.ambient_rank_window.tsv). A second profile, over the barcodes Cell Ranger did
not call whose UMIs lie in a window of UMI counts (qc_ambient_umi_window.py,
params.qc.ambient.umi-window), adds the flag is_in_ambient_umi_window and two sibling tables of the
same kinds (genes.preprocessing.ambient_umi_window.tsv.gz, captures.preprocessing.ambient_umi_window.tsv).

Molecule counts. The molecule pass also counts each barcode's molecules on the mitochondrial gene set,
mapping the set from the raw matrix's features to the molecule file's (molecule_feature_mask); for
that it reads the file's feature_idx a second time, one step at a time. The rule stops when those
counts differ from the raw matrix's. The droplet table gains the counts behind its two molecule shares
and a non-transcriptomic share over the molecules outside the mitochondrial gene set. Two sibling
tables come from the per-barcode sums already held, with no further read of a file: per bin of Gene
Expression UMIs, over every raw-matrix barcode, the reads, molecules with one read, non-transcriptomic
molecules and mitochondrial UMIs of all barcodes and of Cell Ranger's cells
(umi_bins.preprocessing.molecules.tsv, the bins of qc_umi_bins.py); and one row naming the sex
markers the reference holds (captures.preprocessing.sex_markers.tsv), so a marker absent from the
reference is told apart from a marker with no UMI, neither of which has a row in the sex marker table.
"""

import collections
import logging
import re

import numpy as np
import pandas as pd

import qc_ambient
import qc_ambient_umi_window
from qc_io import (
    GENE_EXPRESSION,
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
SEX_MARKER_TABLE = "droplets.preprocessing.sex_markers"
# Molecules summed per step of the molecule pass, to bound the temporary arrays.
CHUNK = 1 << 25
# The gene sets of the droplet table: the settings key of each and the word its columns carry
# (n_umi_<word>, share_umi_<word>). The patterns are settings; the sets and columns are fixed.
GENE_SETS = {
    "mitochondrial": "mitochondrial",
    "ribosomal-protein": "ribosomal_protein",
    "haemoglobin": "haemoglobin",
    "malat1": "malat1",
}
# The two marker sets of the sex marker table (its sex_marker_set column).
X_MARKER = "x_marker"
CHRY_MARKER = "chry_marker"

# Sums over the Gene Expression molecules of each barcode, aligned to a barcode list. The last two
# count the molecules on the mitochondrial gene set, and are None when molecule_pass is given no set.
MoleculeSums = collections.namedtuple(
    "MoleculeSums",
    "n_umi n_reads n_one_read n_non_transcriptomic n_mitochondrial n_non_transcriptomic_mitochondrial",
    defaults=(None, None),
)

# The gene sets and sex markers resolved against one capture's features (load_capture):
# gene_set_masks {settings key: boolean array over the Gene Expression features}; markers, a
# DataFrame of the marker features (sex_marker_features); marker_counts, their UMIs per table row
# (rows by markers), computed once for the droplet table and the sex marker table.
Selection = collections.namedtuple("Selection", "gene_set_masks markers marker_counts")

Capture = collections.namedtuple(
    "Capture",
    "capture_id barcodes matrix gex_umis molecule_sums is_cell is_predemux umi_floor rows settings "
    "selection ambient ambient_umi_window",
    defaults=(None, None, None, None),
)
Capture.__doc__ = """One capture's inputs, each read once.

capture_id: the capture; barcodes: every barcode of the raw matrix, in file order; matrix: the raw
matrix's Gene Expression part (qc_io.GexMatrix); gex_umis: Gene Expression UMIs per raw-matrix barcode;
molecule_sums: MoleculeSums aligned to barcodes; is_cell: Cell Ranger cell, per raw-matrix barcode;
is_predemux: kept by predemux, per raw-matrix barcode, or None when predemux is off; umi_floor: the
UMI floor; rows: positions in the raw matrix of the table's rows (the droplet candidates); settings:
the rule's settings that change values (check_settings), or None; selection: the gene sets and sex
markers resolved against the capture's features (Selection), or None without settings; ambient: the
ambient profile (qc_ambient.AmbientProfile), built when there are settings, else None;
ambient_umi_window: the ambient profile over a UMI window (qc_ambient_umi_window.UmiWindowProfile),
built when there are settings, else None.
"""


def _examples(values, n=3):
    return ", ".join(str(v) for v in list(values)[:n])


def molecule_pass(path, mitochondrial=None):
    """Sum the Gene Expression molecules of each barcode of a molecule file, in one pass.

    Returns (barcodes, MoleculeSums): the distinct barcodes that hold a molecule, with their GEM group
    appended (qc_io.read_molecule_barcodes), and per barcode its Gene Expression molecules, the reads
    counted to them (the file's `count`), those with exactly one read, and those Cell Ranger marks
    `umi_type` 0 (none of the molecule's reads confidently mapped to an annotated transcript). When
    the run did not count introns (counts_introns), every counted molecule is transcriptomic by
    construction, so n_non_transcriptomic is None rather than a count of 0.

    mitochondrial: True per feature of the molecule file (every feature type, molecule_feature_mask)
    on the mitochondrial gene set, or None. Given, the pass also counts each barcode's molecules on
    the set and, of those, the ones marked umi_type 0 (None when the run did not count introns).
    """
    import h5py

    molecules = read_molecule_barcodes(path)
    n_barcodes = len(molecules.barcodes)
    n_umi = gex_umis_per_barcode(molecules)
    names = list(MoleculeSums._fields[1:4])
    if mitochondrial is not None:
        mitochondrial = np.asarray(mitochondrial, dtype=bool)
        names += ["n_mitochondrial", "n_non_transcriptomic_mitochondrial"]
    sums = {name: np.zeros(n_barcodes, dtype=np.int64) for name in names}
    if counts_introns(path) is False:
        sums["n_non_transcriptomic"] = None
        if mitochondrial is not None:
            sums["n_non_transcriptomic_mitochondrial"] = None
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
                non_transcriptomic = is_gex & (umi_type[part] == 0)
                weights["n_non_transcriptomic"] = non_transcriptomic
            for name, weight in weights.items():
                sums[name] += np.bincount(barcode, weights=weight, minlength=n_barcodes).astype(
                    np.int64
                )
            if mitochondrial is not None:
                # Few molecules are on the set, so their barcodes are counted, not weighted.
                on_set = is_gex & mitochondrial[handle["feature_idx"][part]]
                sums["n_mitochondrial"] += np.bincount(barcode[on_set], minlength=n_barcodes)
                if sums["n_non_transcriptomic_mitochondrial"] is not None:
                    sums["n_non_transcriptomic_mitochondrial"] += np.bincount(
                        barcode[on_set & non_transcriptomic], minlength=n_barcodes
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


def molecule_feature_mask(path, features, mask):
    """A gene set's mask over a molecule file's features, every feature type included, from its mask
    over the raw matrix's Gene Expression features (features: gene_id and gene_name, in file order).
    The two files list the same features: the molecule file's Gene Expression features, in file
    order, must be the raw matrix's (compared by gene_id where the file records ids, else by number),
    and the rule stops otherwise."""
    import h5py

    with h5py.File(path, "r") as handle:
        group = handle["features"]
        feature_type = np.char.decode(group["feature_type"][:], "utf-8")
        ids = np.char.decode(group["id"][:], "utf-8") if "id" in group else None
    gex = np.flatnonzero(feature_type == GENE_EXPRESSION)
    gene_ids = features["gene_id"].to_numpy()
    if len(gex) != len(gene_ids) or (ids is not None and not np.array_equal(ids[gex], gene_ids)):
        raise ValueError(
            f"{path}: its {len(gex)} Gene Expression features are not the raw matrix's "
            f"{len(gene_ids)}, in the same order"
        )
    full = np.zeros(len(feature_type), dtype=bool)
    full[gex] = np.asarray(mask, dtype=bool)
    return full


def check_mitochondrial_agree(raw_barcodes, matrix_umis, molecule_umis):
    """Stop unless UMIs on the mitochondrial gene set per barcode are equal in the raw matrix and the
    molecule file, which checks that the two files' features were matched."""
    differ = matrix_umis != molecule_umis
    if differ.any():
        which = np.flatnonzero(differ)[:3]
        detail = ", ".join(
            f"{raw_barcodes[i]} (matrix {matrix_umis[i]}, molecules {molecule_umis[i]})" for i in which
        )
        raise ValueError(
            f"UMIs on the mitochondrial gene set disagree between the raw matrix and the molecule "
            f"file for {int(differ.sum())} barcodes, such as {detail}"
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


def check_settings(settings):
    """The settings of the gene shares, sex markers and ambient profile, checked: {"gene_sets": {key:
    pattern} with exactly the keys of GENE_SETS, "top_genes": int >= 1, "sex_markers": {"x_marker":
    name, "chry_markers": [names]}, "ambient_commonest_genes": int >= 1, "ambient_rank_window": None or
    {"first_rank": int, "last_rank": int}, "ambient_umi_window": [min, max]}. Repeated chrY markers count
    once. The three ambient profile values may be left out: the rule passes them, and a caller that leaves
    them out gets 20 commonest genes, the chemistry's window and the UMI window [10, 100], which
    load_capture checks against the UMI floor."""
    if settings is None:
        raise ValueError("the gene shares and sex markers need settings (check_settings)")
    gene_sets = dict(settings["gene_sets"])
    if set(gene_sets) != set(GENE_SETS):
        raise ValueError(f"gene sets {sorted(gene_sets)} differ from {sorted(GENE_SETS)}")
    for key, pattern in gene_sets.items():
        try:
            re.compile(pattern)
        except re.error as err:
            raise ValueError(f"gene set {key}: {pattern!r} is not a regular expression: {err}")
    top_genes = int(settings["top_genes"])
    if top_genes < 1:
        raise ValueError(f"top_genes must be at least 1, got {top_genes}")
    x_marker = settings["sex_markers"]["x_marker"]
    chry = settings["sex_markers"]["chry_markers"]
    if isinstance(chry, str):
        chry = chry.split(",")
    if not isinstance(x_marker, str) or not isinstance(chry, (list, tuple)) or not all(
        isinstance(m, str) for m in chry
    ):
        raise ValueError(
            "the sex markers are an X marker name and a list (or comma-separated text) of chrY names"
        )
    x_marker = x_marker.strip()
    chry = [m for m in dict.fromkeys(m.strip() for m in chry) if m]
    if not x_marker or not chry:
        raise ValueError("the sex markers need an X marker and at least one chrY marker")
    if x_marker in chry:
        raise ValueError(f"the X marker {x_marker} is also listed as a chrY marker")
    ambient_commonest_genes = int(settings.get("ambient_commonest_genes", qc_ambient.COMMONEST_GENES_DEFAULT))
    if ambient_commonest_genes < 1:
        raise ValueError(f"ambient_commonest_genes must be at least 1, got {ambient_commonest_genes}")
    return {
        "gene_sets": gene_sets,
        "top_genes": top_genes,
        "sex_markers": {"x_marker": x_marker, "chry_markers": chry},
        "ambient_commonest_genes": ambient_commonest_genes,
        "ambient_rank_window": qc_ambient.check_rank_window(settings.get("ambient_rank_window")),
        # Checked against the UMI floor in load_capture.
        "ambient_umi_window": tuple(
            settings.get("ambient_umi_window", qc_ambient_umi_window.UMI_WINDOW_DEFAULT)
        ),
    }


def load_capture(
    capture_id,
    molecule_info,
    raw_matrix,
    cell_barcodes,
    predemux_barcodes,
    umi_floor,
    settings=None,
):
    """Read one capture's inputs once and fix the table's rows. predemux_barcodes is None when
    predemux is off. settings are those of the gene shares and sex markers (check_settings); the
    columns that need them cannot be built without them. With settings, the gene sets and markers
    are resolved against the raw matrix's feature list first, so a set or marker the reference lacks
    stops the rule before the molecule pass."""
    umi_floor = int(umi_floor)
    if umi_floor < 1:
        raise ValueError(f"the UMI floor must be at least 1, got {umi_floor}")
    gene_set_masks = markers = mitochondrial = None
    if settings is not None:
        settings = check_settings(settings)
        settings["ambient_umi_window"] = qc_ambient_umi_window.check_umi_window(
            settings["ambient_umi_window"], umi_floor
        )
        features = read_gex_features(raw_matrix)
        gene_set_masks = resolve_gene_sets(features, settings["gene_sets"])
        markers = sex_marker_features(features, settings["sex_markers"])
        mitochondrial = molecule_feature_mask(
            molecule_info, features, gene_set_masks["mitochondrial"]
        )
    molecule_barcodes, sums = molecule_pass(molecule_info, mitochondrial)
    matrix = read_gex_matrix(raw_matrix)
    if settings is not None and not matrix.features["gene_id"].equals(features["gene_id"]):
        raise ValueError(f"{raw_matrix}: the feature list changed between two reads")
    barcodes = matrix.barcodes
    raw_index = pd.Index(barcodes)
    if not raw_index.is_unique:
        raise ValueError(f"{raw_matrix}: the raw matrix lists a barcode twice")
    molecule_sums = align_molecule_sums(molecule_barcodes, sums, raw_index)
    gex_umis = gex_umis_per_barcode(matrix)
    check_umis_agree(barcodes, gex_umis, molecule_sums.n_umi)
    if settings is not None:
        check_mitochondrial_agree(
            barcodes,
            umis_on_features(matrix, [gene_set_masks["mitochondrial"]])[:, 0],
            molecule_sums.n_mitochondrial,
        )
    is_cell = membership(raw_index, read_barcode_list(cell_barcodes), "Cell Ranger cells")
    is_predemux = None
    if predemux_barcodes is not None:
        is_predemux = membership(raw_index, read_barcode_list(predemux_barcodes), "predemux barcodes")
    in_domain = (gex_umis >= umi_floor) | is_cell
    if is_predemux is not None:
        in_domain |= is_predemux
    rows = np.flatnonzero(in_domain)
    selection = ambient = ambient_umi_window = None
    if settings is not None:
        selection = Selection(
            gene_set_masks=gene_set_masks,
            markers=markers,
            marker_counts=marker_umis(matrix, markers, rows),
        )
        ambient = qc_ambient.build_profile(
            matrix.counts,
            gex_umis,
            barcodes,
            matrix.features["gene_id"].to_numpy(),
            qc_ambient.read_chemistry(molecule_info),
            settings["ambient_rank_window"],
            settings["ambient_commonest_genes"],
        )
        ambient_umi_window = qc_ambient_umi_window.build_profile(
            matrix.counts,
            gex_umis,
            is_cell,
            matrix.features["gene_id"].to_numpy(),
            settings["ambient_umi_window"],
            settings["ambient_commonest_genes"],
        )
    return Capture(
        capture_id=capture_id,
        barcodes=barcodes,
        matrix=matrix,
        gex_umis=gex_umis,
        molecule_sums=molecule_sums,
        is_cell=is_cell,
        is_predemux=is_predemux,
        umi_floor=umi_floor,
        rows=rows,
        settings=settings,
        selection=selection,
        ambient=ambient,
        ambient_umi_window=ambient_umi_window,
    )


def read_gex_features(path):
    """The Gene Expression features of a 10x feature-barcode matrix (.h5), in file order, as a
    DataFrame with gene_id and gene_name: the rows of qc_io.read_gex_matrix's features, read without
    the counts."""
    import h5py

    with h5py.File(path, "r") as handle:
        group = handle["matrix/features"]
        feature_type = np.char.decode(group["feature_type"][:], "utf-8")
        gene_id = np.char.decode(group["id"][:], "utf-8")
        gene_name = np.char.decode(group["name"][:], "utf-8")
    keep = feature_type == GENE_EXPRESSION
    return pd.DataFrame({"gene_id": gene_id[keep], "gene_name": gene_name[keep]})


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


def _selection(capture):
    if capture.selection is None:
        raise ValueError("the gene shares and sex markers need settings (load_capture(settings=))")
    return capture.selection


def gene_set_features(gene_names, pattern):
    """True for each feature whose name `pattern` matches by Python's re.search: anywhere in the
    name unless the pattern is anchored, and case-sensitive."""
    compiled = re.compile(pattern)
    return np.fromiter(
        (compiled.search(str(name)) is not None for name in gene_names),
        dtype=bool,
        count=len(gene_names),
    )


def resolve_gene_sets(features, gene_sets):
    """{settings key: boolean array over the features} for each gene set, in settings order. Logs
    each set's features, and stops when a pattern matches no feature."""
    names = features["gene_name"].to_numpy()
    masks = {}
    for key, pattern in gene_sets.items():
        mask = gene_set_features(names, pattern)
        if not mask.any():
            raise ValueError(
                f"the gene set {key} ({pattern!r}) matches no Gene Expression feature of the raw "
                f"matrix; set params.qc.reference.gene-sets.{key} for this reference"
            )
        logging.info(
            "gene set %s (%r): %d features: %s", key, pattern, int(mask.sum()), " ".join(names[mask])
        )
        masks[key] = mask
    return masks


def umis_on_features(matrix, masks):
    """Gene Expression UMIs of every raw-matrix barcode on each of several feature sets, as an int64
    array of barcodes by sets. masks: boolean arrays over the matrix's features, one per set. A
    feature in two sets counts in both."""
    indicator = np.column_stack([np.asarray(m, dtype=np.int64) for m in masks])
    return np.asarray(matrix.counts.T @ indicator, dtype=np.int64)


def umis_in_top_genes(counts, columns, n_top, totals):
    """UMIs in the n_top genes with the most UMIs, for each of `columns` (barcodes) of a CSC matrix
    of genes by barcodes. totals: the UMIs of each of those barcodes. The sum of the n_top largest
    counts is the same whichever of several genes tied at the n_top-th count is taken, so it does
    not depend on gene order; a barcode with n_top genes or fewer gives all its UMIs."""
    indptr, data = counts.indptr, counts.data
    starts, ends = indptr[columns], indptr[np.asarray(columns) + 1]
    out = np.asarray(totals, dtype=np.int64).copy()
    for i in np.flatnonzero(ends - starts > n_top):
        values = data[starts[i] : ends[i]]
        cut = len(values) - n_top
        out[i] = int(np.partition(values, cut)[cut:].sum(dtype=np.int64))
    return out


def sex_marker_features(features, sex_markers):
    """The sex typing's marker genes among the Gene Expression features, as a DataFrame with the
    feature's position, gene_id, gene_name and sex_marker_set (X_MARKER or CHRY_MARKER), the X
    marker first and the chrY markers in settings order. A marker is the first feature with exactly
    its name, as the sex typing counts it. Stops when the X marker or every chrY marker is absent.
    Logs once a chrY marker that is absent while others are present, and a marker name that more
    than one feature holds."""
    names = features["gene_name"].to_numpy()
    rows = []
    absent = []
    repeated = []
    for marker_set, markers in (
        (X_MARKER, [sex_markers["x_marker"]]),
        (CHRY_MARKER, sex_markers["chry_markers"]),
    ):
        found = 0
        for marker in markers:
            positions = np.flatnonzero(names == marker)
            if not len(positions):
                absent.append(marker)
                continue
            if len(positions) > 1:
                repeated.append(f"{marker} ({len(positions)} features)")
            rows.append((int(positions[0]), marker_set))
            found += 1
        if not found:
            raise ValueError(
                f"no {marker_set} gene ({', '.join(markers)}) is a Gene Expression feature of the "
                "raw matrix; set params.predemux.sex.xist-gene and chrY-markers for this reference"
            )
    if absent:
        logging.warning("sex markers absent from the reference and not counted: %s", ", ".join(absent))
    if repeated:
        logging.warning(
            "sex marker names held by more than one feature; only the first is counted, as the sex "
            "typing does: %s",
            ", ".join(repeated),
        )
    positions = [p for p, _ in rows]
    return pd.DataFrame(
        {
            "position": positions,
            "gene_id": features["gene_id"].to_numpy()[positions],
            "gene_name": names[positions],
            "sex_marker_set": [s for _, s in rows],
        }
    )


def marker_umis(matrix, markers, rows):
    """UMIs of each marker feature (sex_marker_features) per table row, as rows by markers."""
    n_features = matrix.counts.shape[0]
    masks = []
    for position in markers["position"]:
        mask = np.zeros(n_features, dtype=bool)
        mask[position] = True
        masks.append(mask)
    return umis_on_features(matrix, masks)[rows]


def add_gene_set_columns(capture):
    """UMIs on each gene set and their share of the barcode's Gene Expression UMIs."""
    masks = _selection(capture).gene_set_masks
    sums = umis_on_features(capture.matrix, list(masks.values()))[capture.rows]
    umis = capture.gex_umis[capture.rows]
    columns = {}
    for j, key in enumerate(masks):
        word = GENE_SETS[key]
        columns[f"n_umi_{word}"] = sums[:, j]
        columns[f"share_umi_{word}"] = _share(sums[:, j], umis)
    return columns


def add_top_genes_columns(capture):
    """The share of the barcode's Gene Expression UMIs in its most abundant genes."""
    _selection(capture)
    rows = capture.rows
    umis = capture.gex_umis[rows]
    top = umis_in_top_genes(capture.matrix.counts, rows, capture.settings["top_genes"], umis)
    return {"share_umi_top_genes": _share(top, umis)}


def add_sex_marker_columns(capture):
    """UMIs on the X marker, UMIs summed over the chrY markers, and chrY marker genes detected."""
    selection = _selection(capture)
    counts = selection.marker_counts
    is_x = (selection.markers["sex_marker_set"] == X_MARKER).to_numpy()
    return {
        "n_umi_x_marker": counts[:, is_x].sum(axis=1),
        "n_umi_chry_markers": counts[:, ~is_x].sum(axis=1),
        "n_chry_markers_detected": (counts[:, ~is_x] > 0).sum(axis=1).astype(np.int64),
    }


def _ambient(capture):
    if capture.ambient is None:
        raise ValueError("the ambient RNA columns need settings (load_capture(settings=))")
    return capture.ambient


def add_ambient_columns(capture):
    """UMIs on the ambient profile's commonest genes and their share, membership of the profile's rank
    window, and the profile's status (qc_ambient.droplet_columns)."""
    return qc_ambient.droplet_columns(
        _ambient(capture), capture.matrix.counts, capture.gex_umis, capture.rows
    )


def _empty_counts(n):
    return pd.array([None] * n, dtype="Int64")


def add_molecule_count_columns(capture):
    """The counts behind the two molecule shares (share_molecules_one_read is n_molecules_one_read
    over n_umi, share_molecules_non_transcriptomic is n_molecules_non_transcriptomic over n_umi), and
    the non-transcriptomic share of the molecules outside the mitochondrial gene set, with its
    numerator and denominator. The non-transcriptomic counts are empty when the run did not count
    introns, as the share is."""
    _selection(capture)
    rows = capture.rows
    sums = capture.molecule_sums
    if sums.n_mitochondrial is None:
        raise ValueError("the molecule counts need the mitochondrial gene set (load_capture(settings=))")
    off_set = (sums.n_umi - sums.n_mitochondrial)[rows]
    if sums.n_non_transcriptomic is None:
        non_transcriptomic = off_set_non_transcriptomic = _empty_counts(len(rows))
        share = np.full(len(rows), np.nan)
    else:
        non_transcriptomic = sums.n_non_transcriptomic[rows]
        off_set_non_transcriptomic = (
            sums.n_non_transcriptomic - sums.n_non_transcriptomic_mitochondrial
        )[rows]
        share = _share(off_set_non_transcriptomic, off_set)
    return {
        "n_molecules_one_read": sums.n_one_read[rows],
        "n_molecules_non_transcriptomic": non_transcriptomic,
        "n_molecules_off_mitochondrial": off_set,
        "n_molecules_non_transcriptomic_off_mitochondrial": off_set_non_transcriptomic,
        "share_molecules_non_transcriptomic_off_mitochondrial": share,
    }


def _ambient_umi_window(capture):
    if capture.ambient_umi_window is None:
        raise ValueError("the ambient UMI window needs settings (load_capture(settings=))")
    return capture.ambient_umi_window


def add_ambient_umi_window_columns(capture):
    """Membership of the ambient profile's UMI window (qc_ambient_umi_window.droplet_columns)."""
    return qc_ambient_umi_window.droplet_columns(_ambient_umi_window(capture), capture.rows)


# A new group of columns appends its add_<group>_columns function here.
COLUMN_GROUPS = [
    add_key_columns,
    add_depth_columns,
    add_molecule_columns,
    add_rank_columns,
    add_membership_columns,
    add_gene_set_columns,
    add_top_genes_columns,
    add_sex_marker_columns,
    add_ambient_columns,
    add_molecule_count_columns,
    add_ambient_umi_window_columns,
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


def build_sex_marker_table(capture, dictionary=None):
    """The sex marker table of one capture: one row per droplet candidate and marker gene with at
    least one UMI, so a candidate without a row for a marker gene of the reference has 0 UMIs on it."""
    selection = _selection(capture)
    markers, counts = selection.markers, selection.marker_counts
    row, marker = np.nonzero(counts)
    table = pd.DataFrame(
        {
            "capture_id": capture.capture_id,
            "barcode": capture.barcodes[capture.rows][row],
            "gene_id": markers["gene_id"].to_numpy()[marker],
            "sex_marker_gene_name": markers["gene_name"].to_numpy()[marker],
            "sex_marker_set": markers["sex_marker_set"].to_numpy()[marker],
            "n_umi_on_sex_marker": counts[row, marker],
        },
        index=pd.RangeIndex(len(row)),
    )
    dictionary = read_dictionary() if dictionary is None else dictionary
    order = [c.column for c in dictionary[SEX_MARKER_TABLE]]
    if set(order) != set(table.columns):
        raise ValueError(
            f"columns built {sorted(table.columns)} differ from the dictionary's {sorted(order)}"
        )
    return table[order]


def _in_dictionary_order(table, name, dictionary=None):
    dictionary = read_dictionary() if dictionary is None else dictionary
    order = [c.column for c in dictionary[name]]
    if set(order) != set(table.columns):
        raise ValueError(
            f"columns built {sorted(table.columns)} differ from the dictionary's {sorted(order)}"
        )
    return table[order]


def build_ambient_gene_table(capture, dictionary=None):
    """The ambient profile's gene table of one capture: one row per Gene Expression gene of the raw
    matrix, with zeros for the genes that have no UMI in the profile's rank window (no row when the
    profile is not assessed)."""
    table = qc_ambient.gene_table(
        capture.capture_id, _ambient(capture), capture.matrix.features, cell_gene_umis(capture)
    )
    return _in_dictionary_order(table, qc_ambient.GENE_TABLE, dictionary)


def build_ambient_capture_table(capture, dictionary=None):
    """The capture's ambient profile row. The profile's mitochondrial genes are the droplet table's
    mitochondrial gene set."""
    mitochondrial = _selection(capture).gene_set_masks["mitochondrial"]
    table = qc_ambient.capture_table(
        capture.capture_id, _ambient(capture), mitochondrial, capture.gex_umis, capture.umi_floor
    )
    return _in_dictionary_order(table, qc_ambient.CAPTURE_TABLE, dictionary)


def cell_gene_umis(capture):
    """UMIs per Gene Expression gene pooled over Cell Ranger's cells."""
    cells = np.flatnonzero(capture.is_cell)
    return np.asarray(capture.matrix.counts[:, cells].sum(axis=1), dtype=np.int64).ravel()


def build_ambient_umi_window_gene_table(capture, dictionary=None):
    """The gene table of the ambient profile over a UMI window: one row per Gene Expression gene of
    the raw matrix, zeros included, when the profile is assessed."""
    table = qc_ambient_umi_window.gene_table(
        capture.capture_id, _ambient_umi_window(capture), capture.matrix.features, cell_gene_umis(capture)
    )
    return _in_dictionary_order(table, qc_ambient_umi_window.GENE_TABLE, dictionary)


def build_ambient_umi_window_capture_table(capture, dictionary=None):
    """The capture's row of the ambient profile over a UMI window."""
    mitochondrial = _selection(capture).gene_set_masks["mitochondrial"]
    table = qc_ambient_umi_window.capture_table(
        capture.capture_id, _ambient_umi_window(capture), mitochondrial, capture.gex_umis
    )
    return _in_dictionary_order(table, qc_ambient_umi_window.CAPTURE_TABLE, dictionary)


MOLECULE_BIN_TABLE = "umi_bins.preprocessing.molecules"
SEX_MARKER_CAPTURE_TABLE = "captures.preprocessing.sex_markers"


def _bin_sums(which, n_bins, values):
    """values (int64, one per barcode) summed per bin; exact, since bincount adds int64 weights as
    floats and every sum is checked against the integer total."""
    sums = np.rint(np.bincount(which, weights=values, minlength=n_bins)).astype(np.int64)
    if int(sums.sum()) != int(np.asarray(values, dtype=np.int64).sum()):
        raise AssertionError("the bins' sums do not add up to the capture's total")
    return sums


def build_molecule_bin_table(capture, dictionary=None):
    """Reads, molecules with one read, non-transcriptomic molecules and UMIs on the mitochondrial gene
    set per bin of Gene Expression UMIs, over every barcode of the raw matrix (the bins of
    umi_bins.preprocessing, qc_umi_bins.bin_lower_edges), each for all the bin's barcodes and for its
    Cell Ranger cells. The non-transcriptomic columns are empty when the run did not count introns."""
    import qc_umi_bins

    _selection(capture)
    sums = capture.molecule_sums
    lower = np.array(qc_umi_bins.bin_lower_edges(capture.umi_floor), dtype=np.int64)
    which = np.searchsorted(lower, capture.gex_umis, side="right") - 1
    cell = capture.is_cell
    columns = {"capture_id": capture.capture_id, "umi_bin_lower": lower}
    measures = (
        ("n_reads", sums.n_reads),
        ("n_molecules_one_read", sums.n_one_read),
        ("n_molecules_non_transcriptomic", sums.n_non_transcriptomic),
        ("n_umi_mitochondrial", sums.n_mitochondrial),
    )
    for name, values in measures:
        if values is None:
            columns[f"{name}_in_bin"] = _empty_counts(len(lower))
            columns[f"{name}_of_cellranger_cells_in_bin"] = _empty_counts(len(lower))
            continue
        columns[f"{name}_in_bin"] = _bin_sums(which, len(lower), values)
        columns[f"{name}_of_cellranger_cells_in_bin"] = _bin_sums(
            which, len(lower), np.where(cell, values, 0)
        )
    table = pd.DataFrame(columns, index=pd.RangeIndex(len(lower)))
    return _in_dictionary_order(table, MOLECULE_BIN_TABLE, dictionary)


def build_sex_marker_capture_table(capture, dictionary=None):
    """The capture's row of the sex markers the reference holds: their names, X marker first, then
    the chrY markers found in settings order, and how many were listed and found."""
    markers = _selection(capture).markers
    listed = 1 + len(capture.settings["sex_markers"]["chry_markers"])
    table = pd.DataFrame(
        {
            "capture_id": [capture.capture_id],
            "sex_marker_genes_in_reference": [",".join(markers["gene_name"])],
            "n_sex_marker_genes_listed": [listed],
            "n_sex_marker_genes_in_reference": [len(markers)],
        }
    )
    return _in_dictionary_order(table, SEX_MARKER_CAPTURE_TABLE, dictionary)


def main(
    molecule_info,
    raw_matrix,
    cell_barcodes,
    predemux_barcodes,
    output,
    capture_id,
    umi_floor,
    settings=None,
    sex_markers_output=None,
    ambient_genes_output=None,
    ambient_capture_output=None,
    molecule_bins_output=None,
    sex_marker_capture_output=None,
    ambient_umi_window_genes_output=None,
    ambient_umi_window_capture_output=None,
    ambient_window_barcodes_output=None,
):
    capture = load_capture(
        capture_id,
        molecule_info,
        raw_matrix,
        cell_barcodes,
        predemux_barcodes,
        umi_floor,
        settings,
    )
    table = build_table(capture)
    n_rows = write_table(table, output, TABLE)
    if sex_markers_output is not None:
        n_marker_rows = write_table(
            build_sex_marker_table(capture), sex_markers_output, SEX_MARKER_TABLE
        )
        logging.info(
            "%s: %d barcode and sex marker pairs with a UMI written to %s",
            capture_id,
            n_marker_rows,
            sex_markers_output,
        )
    if ambient_genes_output is not None:
        n_gene_rows = write_table(build_ambient_gene_table(capture), ambient_genes_output, qc_ambient.GENE_TABLE)
        ambient = capture.ambient
        logging.info(
            "%s: ambient rank window %d to %d (%s, chemistry %r), %d barcodes, %d UMIs, status %s; "
            "%d genes written to %s",
            capture_id,
            ambient.window.first_rank,
            ambient.window.last_rank,
            ambient.bounds_source,
            ambient.chemistry,
            int(ambient.window.in_window.sum()),
            int(ambient.gene_umis.sum()),
            ambient.status,
            n_gene_rows,
            ambient_genes_output,
        )
    if ambient_capture_output is not None:
        write_table(build_ambient_capture_table(capture), ambient_capture_output, qc_ambient.CAPTURE_TABLE)
    if molecule_bins_output is not None:
        write_table(build_molecule_bin_table(capture), molecule_bins_output, MOLECULE_BIN_TABLE)
    if sex_marker_capture_output is not None:
        markers = build_sex_marker_capture_table(capture)
        write_table(markers, sex_marker_capture_output, SEX_MARKER_CAPTURE_TABLE)
        logging.info(
            "%s: sex marker genes in the reference: %s",
            capture_id,
            markers["sex_marker_genes_in_reference"].iloc[0],
        )
    if ambient_umi_window_genes_output is not None:
        write_table(
            build_ambient_umi_window_gene_table(capture),
            ambient_umi_window_genes_output,
            qc_ambient_umi_window.GENE_TABLE,
        )
    if ambient_umi_window_capture_output is not None:
        write_table(
            build_ambient_umi_window_capture_table(capture),
            ambient_umi_window_capture_output,
            qc_ambient_umi_window.CAPTURE_TABLE,
        )
    if ambient_window_barcodes_output is not None:
        write_table(
            qc_ambient.window_barcode_table(capture_id, _ambient(capture), capture.barcodes, capture.gex_umis),
            ambient_window_barcodes_output,
            qc_ambient.WINDOW_BARCODE_TABLE,
        )
    window = capture.ambient_umi_window
    if window is not None:
        logging.info(
            "%s: ambient UMI window %d to %d UMIs: %d uncalled barcodes, %d UMIs, %d Cell Ranger cells "
            "in range left out; status %s",
            capture_id,
            window.min_umi,
            window.max_umi,
            int(window.in_window.sum()),
            int(window.gene_umis.sum()),
            window.n_cells_in_range,
            window.status,
        )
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
        settings={
            "gene_sets": dict(snakemake.params.gene_sets),
            "top_genes": snakemake.params.top_genes,
            "sex_markers": dict(snakemake.params.sex_markers),
            "ambient_commonest_genes": snakemake.params.ambient_commonest_genes,
            "ambient_rank_window": snakemake.params.ambient_rank_window,
            "ambient_umi_window": list(snakemake.params.ambient_umi_window),
        },
        sex_markers_output=snakemake.output.sex_markers,
        ambient_genes_output=snakemake.output.ambient_genes,
        ambient_capture_output=snakemake.output.ambient_capture,
        molecule_bins_output=snakemake.output.molecule_bins,
        sex_marker_capture_output=snakemake.output.sex_marker_capture,
        ambient_umi_window_genes_output=snakemake.output.ambient_umi_window_genes,
        ambient_umi_window_capture_output=snakemake.output.ambient_umi_window_capture,
        ambient_window_barcodes_output=snakemake.output.ambient_window_barcodes,
    )
