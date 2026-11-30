"""Write droplets.preprocessing.predemux.tsv.gz for one capture: what the predemux filter did to
each Cell Ranger cell.

The predemux filter (pdmx_convert_seurat.R, then pdmx_filter.R) keeps a Cell Ranger cell when it
passes three tests in turn: genes detected at or above min-gene-count, then the mitochondrial
percentage at or below max-mito, then UMIs at or above min-umi-count. A threshold of -1 skips its
test. The filter keeps the barcode list and one row of counts per capture; the values it tested
are deleted with its temporary files. This script recomputes the three values from the same
matrix, as the filter computes them, and writes one row per Cell Ranger cell: the values, the
outcome of each test taken alone, and the first test failed in the filter's order (none for a cell
the filter keeps). It writes nothing, and stops with an error, unless the cells it keeps are
exactly the filter's barcode list. That check is what ties the table to the filter.

The check sees a difference only when it changes which cells are kept. A setting that keeps the
same cells, such as a UMI floor below every cell that passes the gene test, or another
mito-pattern while the mitochondrial test is off, goes unseen. So the table is built with the
config the filter ran with.

How the filter computes each value (Seurat 5.2.1, SeuratObject 5.3.0), mirrored here:

- Cells. Read10X_h5(use.names = TRUE, unique.features = TRUE) on Cell Ranger's filtered matrix
  (count: filtered_feature_bc_matrix.h5; multi: the sample's feature_bc_matrix.h5), keeping the
  Gene Expression rows when the file holds several feature types. CreateSeuratObject runs with
  min.cells = 0 and min.features = 0, so every barcode of the filtered matrix is a row.
- Genes (nFeature_RNA): Gene Expression features with a count above 0.
- UMIs (nCount_RNA): the sum of Gene Expression counts.
- Mitochondrial percentage (percent.mt, from PercentageFeatureSet): the counts of the features
  whose name matches the pattern, divided by nCount_RNA, times 100. The pattern is searched
  anywhere in the name, as R's grep does. The names are the file's feature names made unique over
  every feature (make.unique: a repeated name gets ".1", ".2" and so on), then with "_" and "|"
  replaced by "-", as Seurat does when it builds the assay. For the GRCh38-2020-A reference and the
  pattern "^MT-" neither change touches a matched name: no Gene Expression name holds "_" or "|"
  and no repeated name starts with "MT-". The table writes the share (0 to 1); the test compares
  the percentage, computed in the filter's order of operations (sum / UMIs * 100), so a value on
  the threshold falls on the same side.
- Tests: genes >= min_genes when min_genes >= 0; percentage <= max_mito when 0 <= max_mito <= 100,
  with a missing percentage (a cell without a UMI, 0 / 0) taken as 0; UMIs >= min_umi when
  min_umi >= 0. Otherwise the test is not applied.

The pattern runs as a Python regular expression, so it must use forms that R's grep (extended
regular expressions) and Python read the same way: literals, ".", "^", "$", alternation, groups,
the quantifiers *, +, ? and {m,n}, bracket lists without a backslash, and a backslash only before
one of . ^ $ * + ? ( ) [ ] { } | and the backslash itself. The script refuses a backslash inside a
bracket list (a literal in R, an escape in Python), any other backslash escape (in R, \\< and \\>
are word boundaries; in Python they are literals), "[:", "[." and "[=" (POSIX classes, collating
elements and equivalence classes) and "(?" (Python group extensions and inline flags).
"""

import logging
import re

import numpy as np
import pandas as pd

from qc_io import GENE_EXPRESSION, read_barcode_list, read_gex_matrix, write_table

TABLE = "droplets.preprocessing.predemux"

# The filter's steps, in the order it applies them.
STEP_MIN_GENES = "min_genes"
STEP_MAX_MITO = "max_mito"
STEP_MIN_UMI = "min_umi"
STEPS = (STEP_MIN_GENES, STEP_MAX_MITO, STEP_MIN_UMI)
NO_STEP_FAILED = "none"

OUTCOME_PASSED = "passed"
OUTCOME_FAILED = "failed"
OUTCOME_NOT_APPLIED = "not_applied"

COLUMNS = (
    "capture_id",
    "barcode",
    "n_genes_filter_tested",
    "n_umi_filter_tested",
    "n_umi_mito_pattern",
    "share_umi_mito_pattern",
    "min_genes_outcome",
    "max_mito_outcome",
    "min_umi_outcome",
    "first_failed_step",
)

# A backslash before one of these characters stands for the character itself, in R's extended
# regular expressions and in Python alike.
SAME_ESCAPES = frozenset(".^$*+?()[]{}|\\")
# Forms that R's extended regular expressions and Python read differently, refused anywhere.
REFUSED_FORMS = (
    ("[:", "a POSIX character class"),
    ("[.", "a POSIX collating element"),
    ("[=", "a POSIX equivalence class"),
    ("(?", "a Python group extension or inline flag"),
)


class PredemuxMismatch(RuntimeError):
    """The recomputed filter does not keep exactly the filter's barcode list."""


# --- feature names as the filter sees them ---------------------------------------------------


def r_make_unique(names, sep="."):
    """R's make.unique: the second and later copies of a name get sep and the first counter value
    from 1 that gives a name not yet in use (the original names and the names made so far)."""
    out = list(names)
    in_use = set(out)
    seen = set()
    next_counter = {}
    for i, name in enumerate(out):
        if name not in seen:
            seen.add(name)
            continue
        counter = next_counter.get(name, 1)
        while f"{name}{sep}{counter}" in in_use:
            counter += 1
        out[i] = f"{name}{sep}{counter}"
        in_use.add(out[i])
        next_counter[name] = counter + 1
    return out


def seurat_feature_names(names, feature_types):
    """Names of the Gene Expression features as the filter's Seurat object holds them, in file
    order: every name of the file made unique (Read10X_h5 with unique.features = TRUE, before it
    splits the matrix by feature type), then the Gene Expression ones with "_" and "|" replaced by
    "-" (SeuratObject's CheckFeaturesNames, when the assay is built)."""
    unique = r_make_unique(names)
    renamed = [
        name.replace("_", "-").replace("|", "-")
        for name, kind in zip(unique, feature_types)
        if kind == GENE_EXPRESSION
    ]
    if len(set(renamed)) != len(renamed):
        # A name repeated after the replacement is a case this recomputation does not mirror, so
        # the script stops rather than guess how the filter would count it.
        raise ValueError("Gene Expression feature names repeat once '_' and '|' are replaced by '-'")
    return renamed


def check_mito_pattern(pattern):
    """Raise ValueError unless the pattern uses only forms that R's grep (extended regular
    expressions) and Python's re read the same way (see the module docstring)."""

    def refuse(what):
        raise ValueError(
            f"mito-pattern {pattern!r} uses {what}, which R's grep and Python read differently. "
            "Supported: literals, '.', '^', '$', alternation, groups, the quantifiers *, +, ? and "
            "{m,n}, bracket lists without a backslash, and a backslash only before one of "
            ". ^ $ * + ? ( ) [ ] { } | \\"
        )

    for form, what in REFUSED_FORMS:
        if form in pattern:
            refuse(f"{form!r} ({what})")
    i, n = 0, len(pattern)
    while i < n:
        if pattern[i] == "\\":
            following = pattern[i + 1] if i + 1 < n else ""
            if not following:
                refuse("a trailing backslash")
            if following not in SAME_ESCAPES:
                escape = "\\" + following
                refuse(f"the escape {escape!r}")
            i += 2
        elif pattern[i] == "[":
            j = i + 1
            if j < n and pattern[j] == "^":
                j += 1
            if j < n and pattern[j] == "]":  # a ']' first in the list is a literal
                j += 1
            while j < n and pattern[j] != "]":
                if pattern[j] == "\\":
                    refuse("a backslash inside a bracket list (a literal in R, an escape in Python)")
                j += 1
            i = j + 1
        else:
            i += 1


def mito_features(names, pattern):
    """Whether each name matches the mitochondrial pattern, searched anywhere in the name."""
    check_mito_pattern(pattern)
    regex = re.compile(pattern)
    return np.array([regex.search(name) is not None for name in names], dtype=bool)


def read_feature_names(path):
    """Names and feature types of every feature of a 10x feature-barcode matrix (.h5), in file
    order."""
    import h5py

    with h5py.File(path, "r") as handle:
        features = handle["matrix/features"]
        names = np.char.decode(np.asarray(features["name"][:]), "utf-8")
        types = np.char.decode(np.asarray(features["feature_type"][:]), "utf-8")
    return names, types


# --- the three values and the tests ----------------------------------------------------------


def filter_values(filtered_matrix, mito_pattern):
    """Per Cell Ranger cell: barcodes, genes detected, UMIs and UMIs of the features the pattern
    matches, from the filtered matrix, over Gene Expression features."""
    check_mito_pattern(mito_pattern)
    matrix = read_gex_matrix(filtered_matrix)
    names, types = read_feature_names(filtered_matrix)
    gex_names = seurat_feature_names(names.tolist(), types.tolist())
    if len(gex_names) != matrix.counts.shape[0]:
        raise AssertionError("feature names and matrix rows do not line up")
    counts = matrix.counts  # Gene Expression features by barcodes
    n_genes = np.asarray((counts > 0).sum(axis=0, dtype=np.int64)).ravel()
    n_umi = np.asarray(counts.sum(axis=0, dtype=np.int64)).ravel()
    is_mito = mito_features(gex_names, mito_pattern)
    n_umi_mito = np.asarray(counts[is_mito, :].sum(axis=0, dtype=np.int64)).ravel()
    return matrix.barcodes, n_genes, n_umi, n_umi_mito, int(is_mito.sum())


def mito_percentage(n_umi_mito, n_umi):
    """The filter's percent.mt: mitochondrial UMIs / UMIs * 100, in that order; NaN without UMIs."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.asarray(n_umi_mito, dtype=np.float64) / np.asarray(n_umi, dtype=np.float64) * 100


def applied(step, threshold):
    """Whether the filter applies a step at this threshold (pdmx_filter.R's own conditions)."""
    if step == STEP_MAX_MITO:
        if threshold < -1 or threshold > 100:
            raise ValueError(f"max-mito must be -1 or between 0 and 100, got {threshold}")
        return threshold != -1 and 0 <= threshold <= 100
    if threshold < -1:
        raise ValueError(f"{step} must be -1 or at least 0, got {threshold}")
    return threshold != -1 and threshold >= 0


def step_passes(n_genes, n_umi, n_umi_mito, min_genes, max_mito, min_umi):
    """For each step, whether each cell passes it taken alone, or None when it is not applied."""
    passes = {}
    passes[STEP_MIN_GENES] = (
        np.asarray(n_genes) >= min_genes if applied(STEP_MIN_GENES, min_genes) else None
    )
    if applied(STEP_MAX_MITO, max_mito):
        percent = mito_percentage(n_umi_mito, n_umi)
        percent[np.isnan(percent)] = 0  # the filter counts a missing percentage as 0
        passes[STEP_MAX_MITO] = percent <= max_mito
    else:
        passes[STEP_MAX_MITO] = None
    passes[STEP_MIN_UMI] = (
        np.asarray(n_umi) >= min_umi if applied(STEP_MIN_UMI, min_umi) else None
    )
    return passes


def predemux_cell_values(capture_id, barcodes, n_genes, n_umi, n_umi_mito, min_genes, max_mito, min_umi):
    """The table of one capture as a DataFrame, in the dictionary's column order."""
    n = len(barcodes)
    passes = step_passes(n_genes, n_umi, n_umi_mito, min_genes, max_mito, min_umi)
    first_failed = np.full(n, NO_STEP_FAILED, dtype=object)
    outcome = {}
    for step in STEPS:
        if passes[step] is None:
            outcome[step] = np.full(n, OUTCOME_NOT_APPLIED, dtype=object)
            continue
        outcome[step] = np.where(passes[step], OUTCOME_PASSED, OUTCOME_FAILED).astype(object)
        first_failed[(first_failed == NO_STEP_FAILED) & ~passes[step]] = step
    n_umi = np.asarray(n_umi, dtype=np.int64)
    n_umi_mito = np.asarray(n_umi_mito, dtype=np.int64)
    with np.errstate(divide="ignore", invalid="ignore"):
        share = np.where(n_umi > 0, n_umi_mito / np.maximum(n_umi, 1), np.nan)
    return pd.DataFrame(
        {
            "capture_id": capture_id,
            "barcode": np.asarray(barcodes, dtype=object),
            "n_genes_filter_tested": np.asarray(n_genes, dtype=np.int64),
            "n_umi_filter_tested": n_umi,
            "n_umi_mito_pattern": n_umi_mito,
            "share_umi_mito_pattern": share,
            "min_genes_outcome": outcome[STEP_MIN_GENES],
            "max_mito_outcome": outcome[STEP_MAX_MITO],
            "min_umi_outcome": outcome[STEP_MIN_UMI],
            "first_failed_step": first_failed,
        },
        columns=list(COLUMNS),
    )


def kept_barcodes(table):
    """The barcodes the filter keeps: those that fail no applied test."""
    return table.loc[table["first_failed_step"] == NO_STEP_FAILED, "barcode"]


def losses_per_step(table):
    """Cells dropped at each step, as the filter's summary counts them (cells_discarded_by_*)."""
    counts = table["first_failed_step"].value_counts()
    return {step: int(counts.get(step, 0)) for step in STEPS}


def check_against_filter_list(table, listed):
    """Raise PredemuxMismatch unless the kept barcodes are exactly the filter's list."""
    listed = list(listed)
    listed_set = set(listed)
    if len(listed_set) != len(listed):
        raise PredemuxMismatch(f"the filter's list repeats {len(listed) - len(listed_set)} barcodes")
    kept = set(kept_barcodes(table))
    if kept == listed_set:
        return
    only_here = sorted(kept - listed_set)
    only_listed = sorted(listed_set - kept)
    outside = sorted(listed_set - set(table["barcode"]))
    raise PredemuxMismatch(
        f"the recomputed filter keeps {len(kept)} barcodes and the filter's list holds "
        f"{len(listed_set)}: {len(only_here)} kept here are not listed (first: {only_here[:3]}), "
        f"{len(only_listed)} listed are not kept here (first: {only_listed[:3]}), "
        f"{len(outside)} listed are not Cell Ranger cells. Either the list was made from another "
        "matrix, or with other predemux settings (thresholds or mito-pattern) than this run's "
        "config, or the filter's code or its Seurat version no longer computes the values as this "
        "script does. The table is not written."
    )


def main(filtered_matrix, predemux_barcodes, output, capture_id, min_genes, max_mito, min_umi, mito_pattern):
    barcodes, n_genes, n_umi, n_umi_mito, n_mito_features = filter_values(filtered_matrix, mito_pattern)
    table = predemux_cell_values(capture_id, barcodes, n_genes, n_umi, n_umi_mito, min_genes, max_mito, min_umi)
    listed = read_barcode_list(predemux_barcodes)
    logging.info(
        "%s: %d Cell Ranger cells; %d Gene Expression features match mito-pattern %r; thresholds "
        "min-gene-count %s, max-mito %s, min-umi-count %s",
        capture_id, len(table), n_mito_features, mito_pattern, min_genes, max_mito, min_umi,
    )
    losses = losses_per_step(table)
    logging.info(
        "%s: dropped at each step in the filter's order: %s; kept %d",
        capture_id,
        ", ".join(f"{step} {losses[step]}" for step in STEPS),
        len(kept_barcodes(table)),
    )
    check_against_filter_list(table, listed)
    logging.info("%s: the kept set equals the filter's list of %d barcodes", capture_id, len(listed))
    n_rows = write_table(table, output, TABLE)
    logging.info("%s: %d rows written to %s", capture_id, n_rows, output)
    return table


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    try:
        main(
            filtered_matrix=snakemake.input.filtered_matrix,
            predemux_barcodes=snakemake.input.predemux_barcodes,
            output=snakemake.output.table,
            capture_id=snakemake.wildcards.capture,
            min_genes=snakemake.params.min_genes,
            max_mito=snakemake.params.max_mito,
            min_umi=snakemake.params.min_umi,
            mito_pattern=snakemake.params.mito_pattern,
        )
    except Exception:
        logging.exception("qc_predemux_cell_values failed")
        raise
