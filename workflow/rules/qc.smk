# workflow/rules/qc.smk

# Diagnostics tables, enabled by 'params.extras.qc'. They measure and flag; none filters a barcode
# or changes an existing output.
#
# The contract every table follows:
#   - A per-capture table lives in <results>/summary/qc/<capture>/ and a cohort table in
#     <results>/summary/, or, when outs.qc names a root of their own, in <root>/<capture>/ and
#     <root>/ (qc_dir below).
#   - It is written by write_table() in workflow/scripts/qc_io.py, which checks it against the
#     column dictionary workflow/schemas/qc_columns.tsv. workflow/scripts/check_qc_tables.py runs
#     the same checks on files.
#   - A rule reads kept outputs only, through qc_input(), which declares an input only when this
#     run's mode and settings produce it. A rule never reads tmp/<capture>, never adds an output to
#     a Cell Ranger, restructure or predemux rule, and runs in an env file of its own
#     (workflow/envs/qc.yaml or another new one), never in an existing env. So turning 'qc' on for
#     a finished run adds its own jobs to the plan and no Cell Ranger, restructure or predemux job
#     that the run would not plan without it.
#   - Count and ordinary multi are supported. HTO and OCM are not: qc_targets() returns nothing
#     for them.
#
# To add a per-capture table: add its rows to qc_columns.tsv, append one QcTable line to
# QC_TABLES, and add its rule at the end of this file with output qc_table("<name>").path.
# qc_targets() then asks for it for every capture, and qc_tables() lists it for any rule that
# reads every table.
#
# Snakemake 7.32.4's parser, under Python 3.12, has three traps for anyone editing this file:
#   - It re-spaces an f-string, so a message reads "Table  x  has no rows", and an f-string with a
#     !r conversion does not parse at all. Messages here are built with str.format.
#   - A line inside a call that starts with rule= is read as the rule keyword, a SyntaxError. Keep
#     rule= on a line that starts with something else, as the QcTable lines do.
#   - A name assigned at the top level is a global of the Snakefile and is passed to Snakemake's
#     shell formatting, so a name such as _pattern (the first parameter of snakemake.utils.format)
#     makes every shell rule fail in a dry run. Give a top-level name the prefix QC_, qc_ or _qc_,
#     and keep other names inside functions.

import collections
import csv
import re

from snakemake.exceptions import WorkflowError


# --- Settings ---------------------------------------------------------------------------------------
# params.qc is merged once over QC_DEFAULTS: a key left out keeps its default, and a block given in
# part keeps the defaults of the keys it leaves out. workflow/schemas/qc.json, which the Snakefile
# checks before it includes this file, refuses an unknown, old or misplaced key, so such a key stops
# the run instead of leaving a default in force. The defaults are written here only: the schema's
# descriptions state none, and .tests/unit/test_qc_settings.py checks that the config templates'
# commented values equal this dict. A part that writes tables of its own is a block with enabled; an
# option inside a part is a plain value. Three settings stay where they were: params.extras.qc turns
# the tables on, and params.predemux.mito-pattern and params.predemux.sex belong to the predemux
# filter and its sex typing.
QC_DEFAULTS = {
    "umi-floor": 10,
    "provenance": {
        "consumer-commit": "",
        "input-digests": "",
    },
    "reference": {
        # Gene sets of the droplet table: one Python regular expression per set, matched with
        # re.search against each Gene Expression feature's name. The column names are fixed; only
        # the patterns are settings, and a set left out keeps its default. The defaults are for human
        # references (on GRCh38-2020-A: the 13 chrM genes, 87 RPL and RPS genes, 10 haemoglobin
        # genes, MALAT1). The mitochondrial pattern is apart from params.predemux.mito-pattern,
        # which R reads for the filter.
        "gene-sets": {
            "mitochondrial": "^MT-",
            "ribosomal-protein": r"^RP[LS](\d+[ALXY]*\d*|P\d|A)$",
            "haemoglobin": r"^HB[ABDEGMQZ]\d*$",
            "malat1": "^MALAT1$",
        },
        "mitochondrial-contigs": ["chrM", "MT"],
        "rdna-contigs": ["GL000220.1", "KI270733.1"],
        # The mismatch table's screen contigs: chr19 carries no immunoglobulin or T-cell receptor
        # locus.
        "mismatch-contigs": ["chr19"],
        # Interval sets of the read classes of kind overlaps_intervals, by name: no default, since a
        # reference GTF may not hold the genes (mitochondrial_rrna takes the set of that name).
        "read-class-intervals": {},
    },
    "ambient": {
        # auto: the ranks Cell Ranger 9.0.1 takes as ambient for the capture's chemistry, which
        # differ by chemistry; or {"first-rank": ..., "last-rank": ...}.
        "rank-window": "auto",
        # [min, max] Gene Expression UMIs of the uncalled barcodes of the profile over a UMI window,
        # both included; min may not be under umi-floor.
        "umi-window": [10, 100],
    },
    "index-hopping": {
        "enabled": True,
        "libraries": "single-index",
        # swappedDrops' min.frac: the share of a molecule's summed reads its leading library needs
        # to keep it. Above 0.5, so that a tie is always removed.
        "min-frac": 0.8,
    },
    "cell-calling": {
        "enabled": False,
    },
    "fastq": {
        "full-count": False,
    },
    "bam-pass": {
        "enabled": True,
        "read-floor": 10,
        "read-classes": {
            "enabled": True,
            "putative-optical-duplicates": False,
        },
        "satellite-edits": {
            "enabled": True,
        },
    },
}
# Numbers that fix what a column means or how a file is sampled. They are module constants and not
# settings, so that a column name keeps one meaning in every run. Every run record lists them under
# these names among its parameters.
QC_CONSTANTS = {
    # Leading records read from each BAM for the read names, instruments and read lengths of the
    # sequencing-layout tables: a sample of the first records, not of the whole BAM.
    "bam_head_records": 200000,
    # The share of a barcode's UMIs in its N most abundant genes (share_umi_top_genes).
    "top_genes": 50,
    # The ambient profile's N commonest genes (share_umi_ambient_commonest_genes).
    "ambient_commonest_genes": 20,
    # Short cDNA: a gene whose span in the GTF is longer than this many bases is a long gene; a
    # junction within this many bases of a transcript's 5' end is at a start; deep cells are the cells
    # with at least this quantile of the cells' Gene Expression reads (0.5, the lower median).
    "short_cdna_long_gene_bases": 20000,
    "short_cdna_start_window": 10,
    "short_cdna_deep_cell_quantile": 0.5,
    # Records sampled from each FASTQ file, spread over 20 places of a plain-text or block-gzip file
    # or taken from the start of a plain gzip file.
    "fastq_sample_records": 1000,
}


def qc_merge_settings(defaults, given):
    """The settings: the defaults updated from the given block, key by key. A block given in part
    keeps the defaults of the keys it leaves out; any other value replaces its default whole. An
    absent or empty block gives the defaults."""
    merged = dict(defaults)
    for key, value in (given or {}).items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = qc_merge_settings(merged[key], value)
        else:
            merged[key] = value
    return merged


QC_SETTINGS = qc_merge_settings(QC_DEFAULTS, config["params"].get("qc"))

QC_SUPPORTED_MODE = not (
    config["params"]["extras"].get("hto", False) or config["params"]["extras"].get("ocm", False)
)
QC_PREDEMUX = bool(config["params"]["extras"].get("predemux", False))
QC_CREATE_BAM = bool(config["params"]["gene-expression"].get("create-bam", True))
QC_UMI_FLOOR = int(QC_SETTINGS["umi-floor"])
QC_CELL_CALLING = bool(QC_SETTINGS["cell-calling"]["enabled"])
QC_BAM_PASS = bool(QC_SETTINGS["bam-pass"]["enabled"])
QC_READ_CLASSES = QC_BAM_PASS and bool(QC_SETTINGS["bam-pass"]["read-classes"]["enabled"])
QC_SATELLITE_EDITS = QC_BAM_PASS and bool(
    QC_SETTINGS["bam-pass"]["satellite-edits"]["enabled"]
)
# The Cell Ranger module of the Cell Ranger rules. Not an f-string inside envmodules: Snakemake 7.32.4
# on Python 3.12 splits one there into two module names.
QC_CELLRANGER_MODULE = "cellranger/{}".format(config["modules"]["cellranger"])
QC_DICTIONARY = Path(workflow.basedir) / "workflow" / "schemas" / "qc_columns.tsv"
# outs.qc (optional): a root of the diagnostics tables' own, so a consumer stage can own them apart
# from Cell Ranger's summary folder. Unset, every table stays under <results>/summary/.
QC_ROOT = str(config["outs"].get("qc", "") or "")


def qc_gene_sets():
    """The gene-set patterns of params.qc.reference.gene-sets, each checked."""
    gene_sets = dict(QC_SETTINGS["reference"]["gene-sets"])
    for key, pattern in gene_sets.items():
        try:
            re.compile(pattern)
        except re.error as err:
            raise WorkflowError(
                "params.qc.reference.gene-sets.{}: {!r} is not a regular expression: {}".format(
                    key, pattern, err
                )
            )
    return gene_sets


def qc_sex_markers():
    """
    The sex typing's markers (params.predemux.sex, with the defaults of rule predemux_sex_calls),
    so the droplet table counts the genes that sex_calls.csv sums, whether or not predemux is on.
    """
    sex = (config["params"].get("predemux") or {}).get("sex") or {}
    x_marker = sex.get("xist-gene", "XIST")
    chry = sex.get("chrY-markers", "RPS4Y1,DDX3Y,UTY,USP9Y,EIF1AY,KDM5D")
    # chrY-markers may be comma-separated text or a list of names; nothing else is accepted.
    if isinstance(chry, str):
        chry = chry.split(",")
    if not isinstance(x_marker, str) or not isinstance(chry, list) or not all(
        isinstance(m, str) for m in chry
    ):
        raise WorkflowError(
            "params.predemux.sex: xist-gene is a gene name, and chrY-markers is comma-separated "
            "gene names or a list of them"
        )
    markers = {
        "x_marker": x_marker.strip(),
        "chry_markers": list(dict.fromkeys(m.strip() for m in chry if m.strip())),
    }
    if not markers["x_marker"] or not markers["chry_markers"]:
        raise WorkflowError("params.predemux.sex: xist-gene and chrY-markers may not be empty")
    if markers["x_marker"] in markers["chry_markers"]:
        raise WorkflowError("params.predemux.sex: xist-gene is also listed in chrY-markers")
    return markers


def qc_ambient_settings():
    """
    The ambient profile's settings: the number of its commonest genes (the module constant
    ambient_commonest_genes) and its rank window (params.qc.ambient.rank-window: None for auto, the
    bounds Cell Ranger uses for the capture's chemistry, or first-rank and last-rank), checked.
    """
    commonest = int(QC_CONSTANTS["ambient_commonest_genes"])
    window = QC_SETTINGS["ambient"]["rank-window"]
    if window == "auto":
        window = None
    else:
        window = {"first_rank": int(window["first-rank"]), "last_rank": int(window["last-rank"])}
        if not 1 <= window["first_rank"] <= window["last_rank"]:
            raise WorkflowError(
                "params.qc.ambient.rank-window: first-rank must be at least 1 and at most last-rank"
            )
    return {"ambient_commonest_genes": commonest, "ambient_rank_window": window}


def qc_ambient_umi_window_setting():
    """
    The window of the ambient profile over UMI counts (params.qc.ambient.umi-window), checked: [min,
    max] Gene Expression UMIs, both included. A window that starts under params.qc.umi-floor is
    refused: the droplet table has no row for a barcode under the floor, so it could not flag the
    window's barcodes there.
    """
    window = QC_SETTINGS["ambient"]["umi-window"]
    if (
        not isinstance(window, (list, tuple))
        or len(window) != 2
        or not all(isinstance(v, int) and not isinstance(v, bool) for v in window)
    ):
        raise WorkflowError(
            "params.qc.ambient.umi-window: two whole numbers [min, max], got {!r}".format(window)
        )
    low, high = int(window[0]), int(window[1])
    if low > high:
        raise WorkflowError(
            "params.qc.ambient.umi-window: [{}, {}] starts above its end".format(low, high)
        )
    if low < QC_UMI_FLOOR:
        raise WorkflowError(
            "params.qc.ambient.umi-window starts at {} UMIs, under params.qc.umi-floor ({}): the "
            "droplet table has no row for a barcode under the floor. Set the window's first value to "
            "the floor or above, or lower the floor.".format(low, QC_UMI_FLOOR)
        )
    return [low, high]


def qc_dir(cohort=False):
    """
    Folder of the diagnostics tables: <results>/summary/qc/{capture}/ for a per-capture table,
    <results>/summary/ for a cohort table; with outs.qc set, <root>/{capture}/ and <root>/.
    """
    if QC_ROOT:
        return Path(QC_ROOT) if cohort else Path(QC_ROOT) / "{capture}"
    if cohort:
        return out_dir / "summary"
    return out_dir / "summary" / "qc" / "{capture}"


def qc_dictionary_rows(table):
    """Rows of the column dictionary for one table, in column order."""
    with open(QC_DICTIONARY, encoding="utf-8", newline="") as handle:
        # QUOTE_NONE, as check_qc_tables.read_dictionary reads it: a quote is plain text. A line
        # that starts with # (the version line) is not a row.
        lines = (line for line in handle if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        return [r for r in reader if r["table"] == table]


def qc_dictionary_key(table):
    """Key columns of a table, in key order, as the column dictionary declares them."""
    rows = qc_dictionary_rows(table)
    if not rows:
        raise WorkflowError("Table {} has no rows in {}".format(table, QC_DICTIONARY))
    key = sorted((int(r["key_position"]), r["column"]) for r in rows if r["key_position"])
    return tuple(column for _, column in key)


# What a key of a table's domain with no row in the table means, when the table is joined to
# another on its key (QcTable.absent_row_means):
#   zero            the table lists only the rows of its domain whose counts are not all zero, so a
#                   key of the domain with no row holds 0 in every count
#   outside_domain  the table has a row for every key of its domain, which is narrower than the
#                   table it is joined to: a key with no row is outside the domain, and its values
#                   are unknown, not zero
#   not_applicable  the table has a row for every key of its domain, and its domain is the whole
#                   unit (every capture, every UMI bin, every droplet candidate): no key lacks a row
#   see_columns     what a missing row means differs between columns; their definitions say it
QC_ABSENT_ROW_MEANS = ("zero", "outside_domain", "not_applicable", "see_columns")


class QcTable(
    collections.namedtuple(
        "QcTable",
        (
            "file",
            "rule",
            "domain",
            "absent_row_means",
            "enabled",
            "per_capture",
            "capture_status",
            "copy_of",
        ),
        defaults=(
            True,  # enabled
            True,  # per_capture
            None,  # capture_status
            None,  # copy_of
        ),
    )
):
    """
    One diagnostics table. file: its file name; rule: the rule that writes it; domain: the rows
    it covers; absent_row_means: what a key of its domain with no row means (QC_ABSENT_ROW_MEANS);
    enabled: whether this run builds it; per_capture: one file per capture (True) or
    one for the cohort (False).
    copy_of: for a cohort table that only stacks the rows of a per-capture table, that table's
    QcTable (it shares that table's file name and column dictionary rows), else None.
    capture_status: "<table>.<column>", the status column of a table with one row per capture whose
    word is the capture's status for this table (the run record lists it), or None when the table
    is assessed whenever it is built.
    """

    __slots__ = ()

    @property
    def name(self):
        """The table's name in the column dictionary: the file name without .tsv or .tsv.gz."""
        return self.file.split(".tsv")[0]

    @property
    def key(self):
        return qc_dictionary_key(self.name)

    @property
    def path(self):
        return qc_dir(cohort=not self.per_capture) / self.file


# Diagnostics tables, one line per table. To add a table, append its line here.
QC_TABLES = [
    QcTable("umi_bins.preprocessing.tsv", rule="qc_umi_bins", domain="raw_matrix_barcodes", absent_row_means="not_applicable"),
    QcTable("droplets.preprocessing.tsv.gz", rule="qc_droplets", domain="droplet_candidates", absent_row_means="not_applicable"),
    QcTable("droplets.preprocessing.predemux.tsv.gz", rule="qc_predemux_cell_values", domain="cellranger_cells", absent_row_means="outside_domain", enabled=QC_PREDEMUX),
    QcTable("read_groups.preprocessing.tsv", rule="qc_sequencing_layout", domain="bam_read_groups", absent_row_means="not_applicable", capture_status="captures.preprocessing.sequencing.bam_header_status"),
    QcTable("captures.preprocessing.sequencing.tsv", rule="qc_sequencing_layout", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.sequencing.bam_header_status"),
    QcTable(
        "lane_mates.preprocessing.tsv", rule="qc_lane_mates", domain="run_read_group_lanes",
        absent_row_means="not_applicable",
        per_capture=False,
    ),
    QcTable(
        "droplets.preprocessing.index_hopping.tsv.gz", rule="qc_index_hopping",
        domain="droplet_candidates_sharing_a_molecule",
        absent_row_means="see_columns",
        capture_status="captures.preprocessing.index_hopping.index_hopping_status",
    ),
    QcTable(
        "captures.preprocessing.index_hopping.tsv", rule="qc_index_hopping", domain="capture",
        absent_row_means="not_applicable",
        capture_status="captures.preprocessing.index_hopping.index_hopping_status",
    ),
    QcTable(
        "capture_pairs.preprocessing.index_hopping.tsv", rule="qc_index_hopping",
        domain="lane_mates_in_run",
        absent_row_means="outside_domain",
        capture_status="captures.preprocessing.index_hopping.index_hopping_status",
    ),
    # One row per droplet candidate and sex marker gene with at least one UMI.
    # (Snakemake reads `rule` at the start of a line as its keyword, so it shares a line here.)
    QcTable(
        "droplets.preprocessing.sex_markers.tsv.gz", rule="qc_droplets",
        domain="droplet_candidates_sex_markers_nonzero",
        absent_row_means="zero",
    ),
    # One row per Gene Expression gene (every gene, with zeros, when the profile is assessed), and
    # one row per capture.
    QcTable("genes.preprocessing.ambient_rank_window.tsv.gz", rule="qc_droplets", domain="gene_expression_genes_of_assessed_profiles", absent_row_means="outside_domain", capture_status="captures.preprocessing.ambient_rank_window.ambient_rank_window_profile_status"),
    QcTable("captures.preprocessing.ambient_rank_window.tsv", rule="qc_droplets", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.ambient_rank_window.ambient_rank_window_profile_status"),
    QcTable("captures.preprocessing.tsv", rule="qc_captures", domain="capture", absent_row_means="not_applicable"),
    QcTable("droplets.preprocessing.cell_calling.tsv.gz", rule="qc_cell_calling", domain="barcodes_considered_by_cell_calling", absent_row_means="outside_domain", capture_status="captures.preprocessing.cell_calling.cell_calling_status", enabled=QC_CELL_CALLING),
    QcTable("captures.preprocessing.cell_calling.tsv", rule="qc_cell_calling", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.cell_calling.cell_calling_status", enabled=QC_CELL_CALLING),
    QcTable("captures.preprocessing.bam_pass.tsv", rule="qc_bam_pass", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_BAM_PASS),
    QcTable("droplets.preprocessing.mismatches.tsv.gz", rule="qc_bam_pass", domain="barcodes_at_or_above_bam_read_floor", absent_row_means="outside_domain", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_BAM_PASS),
    QcTable("flowcells.preprocessing.run_split.tsv", rule="qc_bam_pass", domain="read_group_flowcell_library_types", absent_row_means="not_applicable", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_BAM_PASS),
    QcTable("droplets.preprocessing.run_split.tsv.gz", rule="qc_bam_pass", domain="barcodes_at_or_above_bam_read_floor_by_gene_expression_flowcell", absent_row_means="outside_domain", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_BAM_PASS),
    QcTable("droplets.preprocessing.short_cdna.tsv.gz", rule="qc_bam_pass", domain="barcodes_at_or_above_bam_read_floor_of_three_prime_captures", absent_row_means="outside_domain", capture_status="captures.preprocessing.short_cdna.short_cdna_capture_status", enabled=QC_BAM_PASS),
    QcTable("captures.preprocessing.short_cdna.tsv", rule="qc_bam_pass", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.short_cdna.short_cdna_capture_status", enabled=QC_BAM_PASS),
    QcTable("droplets.preprocessing.read_classes.tsv.gz", rule="qc_bam_pass", domain="barcodes_at_or_above_bam_read_floor", absent_row_means="outside_domain", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_READ_CLASSES),
    QcTable("read_classes.preprocessing.tsv", rule="qc_bam_pass", domain="read_classes_of_dictionary", absent_row_means="not_applicable", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_READ_CLASSES),
    QcTable("fastq_files.preprocessing.tsv", rule="qc_fastq_set", domain="fastq_files_taken_by_cellranger", absent_row_means="not_applicable", capture_status="captures.preprocessing.fastq.fastq_set_status"),
    QcTable("captures.preprocessing.fastq.tsv", rule="qc_fastq_set", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.fastq.fastq_set_status"),
    QcTable("droplets.preprocessing.satellites.tsv.gz", rule="qc_satellites", domain="uncalled_droplet_candidates", absent_row_means="outside_domain"),
    QcTable("umi_bins.preprocessing.satellites.tsv", rule="qc_satellites", domain="uncalled_barcodes_by_umi_bin", absent_row_means="not_applicable"),
    QcTable("droplet_pairs.preprocessing.satellite_edits.tsv.gz", rule="qc_bam_pass", domain="uncalled_barcodes_by_edit_source", absent_row_means="zero", capture_status="captures.preprocessing.satellite_edits.satellite_edits_status", enabled=QC_SATELLITE_EDITS),
    QcTable("droplets.preprocessing.satellite_edits.tsv.gz", rule="qc_bam_pass", domain="cellranger_cells_of_assessed_captures", absent_row_means="outside_domain", capture_status="captures.preprocessing.satellite_edits.satellite_edits_status", enabled=QC_SATELLITE_EDITS),
    QcTable("captures.preprocessing.satellite_edits.tsv", rule="qc_bam_pass", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.satellite_edits.satellite_edits_status", enabled=QC_SATELLITE_EDITS),
    QcTable("umi_bins.preprocessing.molecules.tsv", rule="qc_droplets", domain="raw_matrix_barcodes", absent_row_means="not_applicable"),
    QcTable("captures.preprocessing.sex_markers.tsv", rule="qc_droplets", domain="capture", absent_row_means="not_applicable"),
    QcTable("genes.preprocessing.ambient_umi_window.tsv.gz", rule="qc_droplets", domain="gene_expression_genes_of_assessed_profiles", absent_row_means="outside_domain", capture_status="captures.preprocessing.ambient_umi_window.ambient_umi_window_profile_status"),
    QcTable("captures.preprocessing.ambient_umi_window.tsv", rule="qc_droplets", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.ambient_umi_window.ambient_umi_window_profile_status"),
    QcTable("droplets.preprocessing.ambient_rank_window.tsv.gz", rule="qc_droplets", domain="ambient_rank_window_barcodes", absent_row_means="outside_domain", capture_status="captures.preprocessing.ambient_rank_window.ambient_rank_window_profile_status"),
    QcTable("barcode_populations.preprocessing.tsv", rule="qc_bam_pass", domain="barcode_populations", absent_row_means="not_applicable", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_BAM_PASS),
    QcTable("barcode_populations.preprocessing.short_cdna.tsv", rule="qc_bam_pass", domain="barcode_populations", absent_row_means="not_applicable", capture_status="captures.preprocessing.short_cdna.short_cdna_capture_status", enabled=QC_BAM_PASS),
    QcTable("lanes.preprocessing.tsv", rule="qc_bam_pass", domain="read_name_flowcell_lane_library_types", absent_row_means="not_applicable", capture_status="captures.preprocessing.lanes.lane_split_status", enabled=QC_BAM_PASS),
    QcTable("captures.preprocessing.lanes.tsv", rule="qc_bam_pass", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.lanes.lane_split_status", enabled=QC_BAM_PASS),
    QcTable("droplets.preprocessing.lanes.tsv.gz", rule="qc_bam_pass", domain="barcodes_at_or_above_bam_read_floor_of_captures_on_two_or_more_lanes", absent_row_means="outside_domain", capture_status="captures.preprocessing.lanes.lane_split_status", enabled=QC_BAM_PASS),
    QcTable("read_classes.preprocessing.populations.tsv", rule="qc_bam_pass", domain="barcode_populations_by_read_class_of_dictionary", absent_row_means="not_applicable", capture_status="captures.preprocessing.bam_pass.bam_pass_status", enabled=QC_READ_CLASSES),
    QcTable("captures.preprocessing.cells.tsv", rule="qc_capture_cells", domain="capture", absent_row_means="not_applicable", capture_status="captures.preprocessing.cells.cells_summary_status"),
]


def qc_table(name):
    """The registered table of this name (the dictionary name, without .tsv or .tsv.gz), not a
    cohort copy of it."""
    for table in QC_TABLES:
        if table.name == name and table.copy_of is None:
            return table
    raise WorkflowError("Diagnostics table {} is not registered in QC_TABLES".format(name))


def qc_tables(per_capture=True):
    """
    Tables this run builds, per capture (default) or for the cohort, in registry order. Checks
    that each has rows in the column dictionary written by its rule (for a copy, by the rule of
    the table it copies).
    """
    tables = [t for t in QC_TABLES if t.enabled and t.per_capture == per_capture]
    for table in tables:
        if table.absent_row_means not in QC_ABSENT_ROW_MEANS:
            raise WorkflowError(
                "Table {}: absent_row_means is {!r}, not one of {}".format(
                    table.name, table.absent_row_means, ", ".join(QC_ABSENT_ROW_MEANS)
                )
            )
        writers = {r["written_by"] for r in qc_dictionary_rows(table.name)}
        writer = table.copy_of.rule if table.copy_of is not None else table.rule
        if writers != {writer}:
            raise WorkflowError(
                "Table {}: written_by in {} is {}, ".format(table.name, QC_DICTIONARY, sorted(writers)) +
                "the registry says {}".format(writer)
            )
    return tables


def _qc_kept_outputs():
    """Kept outputs of this run that a diagnostics rule may read, by name ([] when not produced)."""
    if mode == "count":
        raw_matrix = rules.restructure_raw_h5.output.h5
        molecule_info = rules.restructure_h5.output.mol
        bams = [rules.restructure_bams.output.ass_bam, rules.restructure_bams.output.ass_bai]
    else:
        raw_matrix = rules.restructure_raw_h5.output.raw_mat
        molecule_info = rules.restructure_raw_h5.output.raw_mol
        bams = [
            rules.restructure_bams.output.ass_bam,
            rules.restructure_bams.output.ass_bai,
            rules.restructure_bams.output.unass_bam,
            rules.restructure_bams.output.unass_bai,
        ]
    return {
        "raw_matrix": raw_matrix,
        "molecule_info": molecule_info,
        "raw_barcodes": rules.restructure_counts.output.raw_bc,
        "cell_barcodes": rules.restructure_counts.output.filtered_bc,
        "metrics_summary": rules.restructure_summary.output.metrics,
        "web_summary": rules.restructure_summary.output.web,
        "predemux_barcodes": (
            rules.predemux_filter_seurat.output.barcodes if QC_PREDEMUX else []
        ),
        "bams": bams if QC_CREATE_BAM else [],
        "filtered_matrix": rules.restructure_h5.output.mat,
    }


def qc_input(name):
    """
    Input function for a kept output of this run, by name. It gives [] when the run does not
    produce the file, so a diagnostics rule never asks Snakemake to make it.

      raw_matrix         capture-wide raw feature-barcode matrix (.h5), both modes
      molecule_info      count: molecule_info.h5; multi: the capture-wide raw_molecule_info.h5
      raw_barcodes       count/raw/<capture>/barcodes.tsv.gz
      cell_barcodes      Cell Ranger's cells, count/filtered/<capture>/barcodes.tsv.gz
      metrics_summary    summary/metrics/<capture>.csv
      web_summary        the capture's web summary under the reports folder
      predemux_barcodes  the predemux list; [] when predemux is off
      bams               BAM and index; multi adds the unassigned BAM; [] when create-bam is off
      filtered_matrix    Cell Ranger's filtered matrix (.h5), the file the predemux filter reads
    """

    def _input(wildcards):
        if not QC_SUPPORTED_MODE:
            raise WorkflowError("The diagnostics tables do not support HTO or OCM runs")
        kept = _qc_kept_outputs()[name]
        paths = expand(kept, capture=wildcards.capture)
        return paths if isinstance(kept, list) else paths[0]

    return _input


rule qc_umi_bins:
    """
    Barcodes, Gene Expression UMIs and Cell Ranger cells per bin of Gene Expression UMIs, over
    every barcode of the raw matrix, so that what lies under the UMI floor is counted. The floor
    is a bin edge, and every bin is written, empty or not.
    """
    input:
        raw_matrix = qc_input("raw_matrix"),
        cell_barcodes = qc_input("cell_barcodes")
    output:
        table = qc_table("umi_bins.preprocessing").path
    log:
        log_dir/"qc/qc_umi_bins/{capture}.log"
    params:
        umi_floor = QC_UMI_FLOOR
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_umi_bins.py"


# --- Run record ---------------------------------------------------------------------------------
# One run.json per capture, written after the capture's tables, and one for the cohort. A record
# is not a table: it has no dictionary rows and is not in QC_TABLES. It lists every registered
# table of the capture (qc_tables(), read when the job is planned) and identifies every kept output
# of _qc_kept_outputs() that this run produces, so a table or an input name added later is recorded
# without a change here. No table rule writes to a record. workflow/scripts/qc_run_record.py says
# what each value is and where it comes from.

# The dictionaries the tables are checked against, one per line: the run records list each one's
# version and digest, and the cohort's record a copy of the column dictionary beside it.
QC_DICTIONARIES = [
    str(QC_DICTIONARY),
]
QC_CONSUMER_COMMIT = str(QC_SETTINGS["provenance"]["consumer-commit"] or "")
QC_INPUT_DIGESTS = str(QC_SETTINGS["provenance"]["input-digests"] or "")


def qc_run_record_path(cohort=False):
    """A capture's run record, <results>/summary/qc/{capture}/run.json, or the cohort's,
    <results>/summary/qc/run.json; with outs.qc set, <root>/{capture}/run.json and <root>/run.json."""
    if cohort:
        return (Path(QC_ROOT) if QC_ROOT else out_dir / "summary" / "qc") / "run.json"
    return qc_dir() / "run.json"


def qc_dictionary_copy_path():
    """The copy of the column dictionary beside the cohort run record."""
    return qc_run_record_path(cohort=True).parent / QC_DICTIONARY.name


def qc_table_spec(table):
    """What a run record says about a table besides its rows and digest."""
    return {
        "domain": table.domain,
        "absent_row_means": table.absent_row_means,
        "capture_status": table.capture_status or "",
    }


def qc_run_record_targets():
    """Every capture's run record and the cohort's."""
    return expand(qc_run_record_path(), capture=captures.index) + [
        str(qc_run_record_path(cohort=True))
    ]


# Settings of tables defined further down this file. A table whose rows depend on a setting adds
# it here where it reads the setting from the config: QC_RUN_PARAMETERS["name"] = value. The run
# record rules read the parameters when their jobs are planned, so every entry is seen.
QC_RUN_PARAMETERS = {}


def qc_run_parameters():
    """The settings a table's rows depend on, as a run record lists them."""
    parameters = {"umi_floor": QC_UMI_FLOOR, "predemux": QC_PREDEMUX, "create_bam": QC_CREATE_BAM}
    parameters.update(QC_CONSTANTS)
    parameters.update(QC_RUN_PARAMETERS)
    if QC_PREDEMUX:
        predemux = config["params"]["predemux"]
        parameters["predemux_thresholds"] = {
            "min_gene_count": predemux["min-gene-count"],
            "min_umi_count": predemux["min-umi-count"],
            "max_mito": predemux["max-mito"],
            "mito_pattern": predemux["mito-pattern"],
        }
    return parameters


def _qc_run_record_inputs(wildcards):
    """Named inputs of a capture's run record: its tables, every kept output this run produces
    (BAM indexes left out, since the record reads BAM headers only) and the consumer's table of
    object digests when one is configured."""
    inputs = {
        "tables": expand(
            [t.path for t in qc_tables(per_capture=True)], capture=wildcards.capture
        )
    }
    for name in _qc_kept_outputs():
        paths = qc_input(name)(wildcards)
        if isinstance(paths, list):
            paths = [p for p in paths if not p.endswith(".bai")]
        if paths:
            inputs[name] = paths
    if QC_INPUT_DIGESTS:
        inputs["input_digests"] = QC_INPUT_DIGESTS
    return inputs


localrules:
    qc_cohort_run_record,


rule qc_run_record:
    """
    The run record of a capture: module and commit, Cell Ranger's version, chemistry and reference
    as the kept files record them, parameters, an identity for each kept input, and each table's
    rows, domain and content digest.
    """
    input:
        unpack(_qc_run_record_inputs)
    output:
        record = qc_run_record_path()
    log:
        log_dir/"qc/qc_run_record/{capture}.log"
    params:
        tables = lambda wildcards: {t.file: qc_table_spec(t) for t in qc_tables(per_capture=True)},
        dictionaries = lambda wildcards: list(QC_DICTIONARIES),
        parameters = lambda wildcards: qc_run_parameters(),
        mode = mode,
        consumer_commit = QC_CONSUMER_COMMIT
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_run_record.py"


rule qc_cohort_run_record:
    """
    The run record of the cohort: each capture's run_id, commit and digests, and the cohort tables'
    rows, domains and content digests; and a copy of the column dictionary beside it.
    """
    input:
        records = expand(qc_run_record_path(), capture=captures.index),
        tables = lambda wildcards: [str(t.path) for t in qc_tables(per_capture=False)],
        dictionary = str(QC_DICTIONARY)
    output:
        record = qc_run_record_path(cohort=True),
        dictionary = qc_dictionary_copy_path()
    log:
        log_dir/"qc/qc_cohort_run_record.log"
    params:
        tables = lambda wildcards: {t.file: qc_table_spec(t) for t in qc_tables(per_capture=False)},
        dictionaries = lambda wildcards: list(QC_DICTIONARIES),
        parameters = lambda wildcards: qc_run_parameters(),
        mode = mode,
        consumer_commit = QC_CONSUMER_COMMIT
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_run_record.py"


QC_GENE_SETS = qc_gene_sets()
QC_SEX_MARKERS = qc_sex_markers()
QC_RUN_PARAMETERS["reference_gene_sets"] = dict(QC_GENE_SETS)
QC_RUN_PARAMETERS["sex_markers"] = dict(QC_SEX_MARKERS)
QC_AMBIENT = qc_ambient_settings()
QC_RUN_PARAMETERS["ambient_rank_window"] = (
    {"source": "chemistry"}
    if QC_AMBIENT["ambient_rank_window"] is None
    else dict(QC_AMBIENT["ambient_rank_window"], source="config")
)
QC_AMBIENT_UMI_WINDOW = qc_ambient_umi_window_setting()
QC_RUN_PARAMETERS["ambient_umi_window"] = list(QC_AMBIENT_UMI_WINDOW)


rule qc_droplets:
    """
    One row per droplet candidate: every barcode with at least the UMI floor of Gene Expression
    UMIs, every Cell Ranger cell and, when predemux is on, every barcode of the predemux list. It
    gives UMIs, genes, reads, reads per UMI, the shares of molecules with one read and of
    non-transcriptomic molecules, the UMI rank and the memberships. Gene Expression UMIs are
    counted from the molecule file and from the raw matrix, and the rule stops if they differ.
    It also gives the UMIs and shares on four gene sets, the share in the barcode's most abundant
    genes and the sex typing's marker counts, with each marker gene's count in a sibling table. A
    descriptive ambient profile over a stated window of UMI ranks gives each barcode's share on the
    profile's commonest genes, and two sibling tables with each gene's rank in the profile and the
    capture's window and profile values.
    The counts behind the molecule shares and a non-transcriptomic share over the molecules outside
    the mitochondrial gene set are in the droplet table too; from the same sums, a sibling table per
    UMI bin gives reads, molecules with one read, non-transcriptomic molecules and mitochondrial UMIs
    of all barcodes and of Cell Ranger's cells, and one row names the sex markers the reference holds.
    A second descriptive ambient profile, over the barcodes Cell Ranger did not call whose UMIs lie in
    params.qc.ambient.umi-window, gives a droplet flag and two sibling tables of the same kinds.
    A last sibling lists every barcode of the rank window with its UMIs, those under the UMI floor
    included, for the BAM pass's barcode populations.
    """
    input:
        molecule_info = qc_input("molecule_info"),
        raw_matrix = qc_input("raw_matrix"),
        cell_barcodes = qc_input("cell_barcodes"),
        predemux_barcodes = qc_input("predemux_barcodes")
    output:
        table = qc_table("droplets.preprocessing").path,
        sex_markers = qc_table("droplets.preprocessing.sex_markers").path,
        ambient_genes = qc_table("genes.preprocessing.ambient_rank_window").path,
        ambient_capture = qc_table("captures.preprocessing.ambient_rank_window").path,
        molecule_bins = qc_table("umi_bins.preprocessing.molecules").path,
        sex_marker_capture = qc_table("captures.preprocessing.sex_markers").path,
        ambient_umi_window_genes = qc_table("genes.preprocessing.ambient_umi_window").path,
        ambient_umi_window_capture = qc_table("captures.preprocessing.ambient_umi_window").path,
        ambient_window_barcodes = qc_table("droplets.preprocessing.ambient_rank_window").path
    log:
        log_dir/"qc/qc_droplets/{capture}.log"
    params:
        umi_floor = QC_UMI_FLOOR,
        gene_sets = QC_GENE_SETS,
        top_genes = QC_CONSTANTS["top_genes"],
        sex_markers = QC_SEX_MARKERS,
        ambient_commonest_genes = QC_AMBIENT["ambient_commonest_genes"],
        ambient_rank_window = QC_AMBIENT["ambient_rank_window"],
        ambient_umi_window = QC_AMBIENT_UMI_WINDOW
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_droplets.py"
QC_PREDEMUX_SETTINGS = config["params"].get("predemux", {}) if QC_PREDEMUX else {}


def _qc_predemux_list(wildcards):
    """The predemux list, with a clear error when the run has no predemux filter."""
    if not QC_PREDEMUX:
        raise WorkflowError(
            "droplets.preprocessing.predemux is built only when params.extras.predemux is true"
        )
    return qc_input("predemux_barcodes")(wildcards)


rule qc_predemux_cell_values:
    """
    What the predemux filter did to each Cell Ranger cell: the three values it tests (genes,
    UMIs, the share of UMIs in features matching mito-pattern), each test's outcome taken alone
    and the first test failed in the filter's order (none for a cell it keeps). The values are
    recomputed from the kept filtered matrix, so the filter does not re-run; the job stops, and
    writes nothing, unless the cells it keeps are exactly the filter's barcode list. That check
    sees only a difference in the kept cells, so the run's config must be the one the filter ran
    with. Built only when predemux is on.
    """
    input:
        filtered_matrix = qc_input("filtered_matrix"),
        predemux_barcodes = _qc_predemux_list
    output:
        table = qc_table("droplets.preprocessing.predemux").path
    log:
        log_dir/"qc/qc_predemux_cell_values/{capture}.log"
    params:
        min_genes = QC_PREDEMUX_SETTINGS.get("min-gene-count"),
        max_mito = QC_PREDEMUX_SETTINGS.get("max-mito"),
        min_umi = QC_PREDEMUX_SETTINGS.get("min-umi-count"),
        mito_pattern = QC_PREDEMUX_SETTINGS.get("mito-pattern")
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_predemux_cell_values.py"
QC_MITOCHONDRIAL_CONTIGS = list(QC_SETTINGS["reference"]["mitochondrial-contigs"])
QC_RDNA_CONTIGS = list(QC_SETTINGS["reference"]["rdna-contigs"])
QC_RUN_PARAMETERS["reference_mitochondrial_contigs"] = QC_MITOCHONDRIAL_CONTIGS
QC_RUN_PARAMETERS["reference_rdna_contigs"] = QC_RDNA_CONTIGS


rule qc_sequencing_layout:
    """
    The sequencing layout of one capture, read from its BAMs' headers, their indexes and their
    leading records, never a whole BAM: one row per read group (flow cell, lane, library and its
    type, which BAM lists it), and one row for the capture (flow cells and lanes, instruments,
    read length, the index's unmapped, mitochondrial and ribosomal-DNA shares). Multi reads the
    assigned and the unassigned BAM. With create-bam: false no BAM is declared and both tables
    say bam_not_produced.
    """
    input:
        bams = qc_input("bams")
    output:
        read_groups = qc_table("read_groups.preprocessing").path,
        capture = qc_table("captures.preprocessing.sequencing").path
    log:
        log_dir/"qc/qc_sequencing_layout/{capture}.log"
    params:
        head_records = QC_CONSTANTS["bam_head_records"],
        mitochondrial_contigs = QC_MITOCHONDRIAL_CONTIGS,
        rdna_contigs = QC_RDNA_CONTIGS
    conda:
        "../envs/qc_bam.yaml"
    script:
        "../scripts/qc_sequencing_layout.py"


rule qc_lane_mates:
    """
    Which of this run's captures shared each flow-cell lane, by library type, from every capture's
    read-group table. A capture outside this run that shared a lane is invisible here.
    """
    input:
        read_groups = expand(qc_table("read_groups.preprocessing").path, capture=captures.index)
    output:
        table = qc_table("lane_mates.preprocessing").path
    log:
        log_dir/"qc/qc_lane_mates/lane_mates.log"
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_lane_mates.py"


QC_INDEX_HOPPING = QC_SETTINGS["index-hopping"]
QC_RUN_PARAMETERS["index_hopping_enabled"] = bool(QC_INDEX_HOPPING["enabled"])
QC_RUN_PARAMETERS["index_hopping_libraries"] = str(QC_INDEX_HOPPING["libraries"])
QC_INDEX_HOPPING_MIN_FRAC = float(QC_INDEX_HOPPING["min-frac"])
QC_RUN_PARAMETERS["index_hopping_min_frac"] = QC_INDEX_HOPPING_MIN_FRAC
# The setting as the capture table records it (index_hopping_setting): off when the join is not
# enabled, otherwise the libraries joined.
QC_INDEX_HOPPING_SETTING = (
    str(QC_INDEX_HOPPING["libraries"]) if QC_INDEX_HOPPING["enabled"] else "off"
)


def _qc_index_hopping_inputs(wildcards):
    """
    The capture's web summary and the run's lane-mate table always. When the setting can join the
    capture and the run keeps BAMs (without them no lane is known): its cell list and the molecule
    file of every capture of the run, since which captures are mates is read from the lane-mate
    table only when the job runs.
    """
    inputs = {
        "web_summary": qc_input("web_summary")(wildcards),
        "lane_mates": str(qc_table("lane_mates.preprocessing").path),
    }
    if QC_INDEX_HOPPING_SETTING != "off" and QC_CREATE_BAM:
        inputs["cell_barcodes"] = qc_input("cell_barcodes")(wildcards)
        inputs["molecule_info"] = expand(
            _qc_kept_outputs()["molecule_info"], capture=list(captures.index)
        )
    return inputs


rule qc_index_hopping:
    """
    Molecules (barcode, gene, UMI) of a capture that a lane mate also holds, with the reads each
    library gave them: per barcode, for the capture, and per lane mate. Which captures are joined
    follows params.qc.index-hopping and the index type the web summary records. The mates are
    the captures the lane-mate table puts on one of the capture's Gene Expression flow-cell lanes,
    read when the job runs; every capture's molecule file is declared, so adding a capture to the
    run re-runs this rule for every capture. With the reads each library gave, it counts what
    DropletUtils' swappedDrops removes from the capture at params.qc.index-hopping.min-frac.
    """
    input:
        unpack(_qc_index_hopping_inputs)
    output:
        droplets = qc_table("droplets.preprocessing.index_hopping").path,
        capture = qc_table("captures.preprocessing.index_hopping").path,
        pairs = qc_table("capture_pairs.preprocessing.index_hopping").path
    log:
        log_dir/"qc/qc_index_hopping/{capture}.log"
    params:
        setting = QC_INDEX_HOPPING_SETTING,
        mode = mode,
        create_bam = QC_CREATE_BAM,
        umi_floor = QC_UMI_FLOOR,
        run_captures = list(captures.index),
        min_frac = QC_INDEX_HOPPING_MIN_FRAC
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_index_hopping.py"


# --- Capture table and cohort copies ------------------------------------------------------------
# captures.preprocessing.tsv: one row per capture of values no other table holds. Every per-capture
# table whose unit has few rows per capture also gets a cohort copy in <results>/summary/.


rule qc_captures:
    """
    One row per capture: the mode, Cell Ranger's version, chemistry and reference as the kept
    files record them; barcodes of the raw matrix, with a Gene Expression UMI, at or above the UMI
    floor, Cell Ranger's cells, the predemux list and the droplet candidates; the knee and the
    inflection of the rank curve; the floor of Cell Ranger 9.0.1's second cell-calling step; the
    web summary's hidden diagnostics values; and the raw matrix's path relative to the results
    folder.
    """
    input:
        raw_matrix = qc_input("raw_matrix"),
        molecule_info = qc_input("molecule_info"),
        cell_barcodes = qc_input("cell_barcodes"),
        predemux_barcodes = qc_input("predemux_barcodes"),
        web_summary = qc_input("web_summary")
    output:
        table = qc_table("captures.preprocessing").path
    log:
        log_dir/"qc/qc_captures/{capture}.log"
    params:
        umi_floor = QC_UMI_FLOOR,
        mode = mode
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_captures.py"


# Cohort copies. A per-capture table gets a copy, <results>/summary/<its file name> with every
# capture's rows in key order, when its unit (the part of its file name before ".preprocessing")
# is listed here: units with a few rows per capture. The per-barcode and per-gene units (droplets,
# genes) are not listed. A table opts in by its unit alone, so a later
# captures.preprocessing.<topic>.tsv or capture_pairs.preprocessing.<topic>.tsv registered in
# QC_TABLES (the list at the top of this file) gets its copy with no change here. Each copy is
# registered in QC_TABLES with copy_of set, so qc_targets() asks for it and the cohort run record
# lists it with its rows and digest. A cohort table of its own (lane_mates) is not a copy.
QC_COHORT_COPY_UNITS = ("captures", "capture_pairs", "read_groups", "umi_bins", "flowcells", "read_classes", "barcode_populations", "lanes")


def _qc_cohort_copies():
    """A cohort copy for each registered per-capture table of a unit in QC_COHORT_COPY_UNITS."""
    cohort_files = {t.file for t in QC_TABLES if not t.per_capture}
    copies = []
    for table in QC_TABLES:
        unit = table.file.split(".preprocessing")[0]
        if not table.per_capture or unit not in QC_COHORT_COPY_UNITS:
            continue
        if table.file in cohort_files:
            raise WorkflowError(
                "{} is registered as a cohort table and would also be a cohort copy".format(table.file)
            )
        copies.append(
            QcTable(
                table.file, rule="qc_cohort_copy", domain=table.domain, enabled=table.enabled,
                absent_row_means=table.absent_row_means,
                capture_status=table.capture_status,
                per_capture=False, copy_of=table,
            )
        )
    return copies


QC_TABLES.extend(_qc_cohort_copies())


def _qc_check_capture_names():
    """
    A capture's folder shares a folder with the cohort run record and the column dictionary's copy
    (summary/qc/, or the root of outs.qc), and with outs.qc set with every cohort table too: stop
    when a capture of the sheet has the name of one of those files, rather than let a capture folder
    and a cohort file collide.
    """
    cohort_files = {t.file for t in QC_TABLES if not t.per_capture} | {"run.json"}
    cohort_files.add(qc_dictionary_copy_path().name)
    clash = sorted(set(str(c) for c in captures.index) & cohort_files)
    if clash:
        raise WorkflowError(
            "Captures named like a cohort diagnostics file: {}. Rename them in the captures "
            "sheet.".format(", ".join(clash))
        )


_qc_check_capture_names()


def _qc_cohort_copy_parts(wildcards):
    """Every capture's part of the table a cohort copy stacks."""
    for table in qc_tables(per_capture=False):
        if table.copy_of is not None and table.file == wildcards.qc_cohort_copy:
            return expand(table.copy_of.path, capture=captures.index)
    raise WorkflowError(
        "{} is not a cohort copy this run builds".format(wildcards.qc_cohort_copy)
    )


localrules:
    qc_cohort_copy,


rule qc_cohort_copy:
    """
    The cohort copy of a small per-capture table: every capture's rows in key order, in
    <results>/summary/ under the same file name and with the same columns.
    """
    input:
        parts = _qc_cohort_copy_parts
    output:
        table = qc_dir(cohort=True) / "{qc_cohort_copy}"
    log:
        log_dir/"qc/qc_cohort_copy/{qc_cohort_copy}.log"
    wildcard_constraints:
        qc_cohort_copy = "|".join(re.escape(t.file) for t in QC_TABLES if t.copy_of is not None)
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_cohort_copy.py"


# --- Cell-calling values ---------------------------------------------------------------------------
# Optional (params.qc.cell-calling.enabled). Its two tables are registered in QC_TABLES above, so
# the capture row gets its cohort copy like every other.
QC_RUN_PARAMETERS["cell_calling_enabled"] = QC_CELL_CALLING


rule qc_cell_calling:
    """
    Why Cell Ranger called each barcode a cell: Cell Ranger's own cell-calling stage
    (FILTER_BARCODES) run again on the kept raw matrix, under the Python that ships with Cell
    Ranger and with its env.json applied, one fresh process per capture. Optional
    (params.qc.cell-calling.enabled), because it runs Cell Ranger's internal code: a run that fails a
    precondition of the replay (another Cell Ranger version, a multi run, a forced or expected
    cell count, among others) gets the status precondition_not_met and no values. The rule stops
    when the replay's cells differ from the kept cells. Cell Ranger is found on PATH, from the
    environment module the Cell Ranger rules load.
    """
    input:
        raw_matrix = qc_input("raw_matrix"),
        molecule_info = qc_input("molecule_info"),
        cell_barcodes = qc_input("cell_barcodes"),
        # ancient(): a folder input is timed by the folder itself, so a re-checkout or a file
        # added to the reference would re-plan this rule; the reference precondition compares
        # the hashes of its reference.json instead.
        reference = ancient(config["ref"]["gene-expression"])
    output:
        droplets = qc_table("droplets.preprocessing.cell_calling").path,
        captures = qc_table("captures.preprocessing.cell_calling").path
    log:
        log_dir/"qc/qc_cell_calling/{capture}.log"
    conda:
        "../envs/qc.yaml"
    envmodules:
        QC_CELLRANGER_MODULE
    script:
        "../scripts/qc_cell_calling.py"


# --- One pass over each BAM -------------------------------------------------------------------------
# params.qc.bam-pass.enabled (default true when qc is on): one job per capture reads every record of
# its BAMs once, one process per contig plus one for the unmapped reads without a position, and
# hands each record to the accumulators below, which write the per-barcode tables.
# workflow/scripts/qc_bam_pass.py says how the pass is read and checked and how to add an accumulator.
#
# Accumulators, in the order they see each record: name -> the tables it writes (their dictionary
# names), its settings, and optional extra inputs as {input: a kept output's name in
# _qc_kept_outputs(), or a path, in which {capture} stands for the capture}. The name is the module
# workflow/scripts/qc_bam_<name>.py. To add one, append its entry here: the rule declares one output
# per table of each accumulator listed, and the pass checks that they match the module's tables.
QC_BAM_PASS_READ_FLOOR = int(QC_SETTINGS["bam-pass"]["read-floor"])
QC_MISMATCH_CONTIGS = list(QC_SETTINGS["reference"]["mismatch-contigs"])
# short_cdna: the GTF of the reference folder (ancient(): a re-checkout or a file added to the
# folder must not re-plan the pass), the capture table for the chemistry, and Cell Ranger's cells.
# A kept output flagged ancient() (the cell list) does not re-plan the pass when only its time
# changes: Cell Ranger writing new cells also writes a new BAM, which does.
QC_SHORT_CDNA_SETTINGS = {
    "long_gene_bases": QC_CONSTANTS["short_cdna_long_gene_bases"],
    "start_window": QC_CONSTANTS["short_cdna_start_window"],
    "deep_cell_quantile": QC_CONSTANTS["short_cdna_deep_cell_quantile"],
    "ribosomal_protein_pattern": qc_gene_sets()["ribosomal-protein"],
}
QC_BAM_PASS_ACCUMULATORS = {
    "mismatches": {
        "tables": ["droplets.preprocessing.mismatches"],
        "settings": {"contigs": QC_MISMATCH_CONTIGS},
    },
    "run_split": {
        "tables": ["flowcells.preprocessing.run_split", "droplets.preprocessing.run_split"],
    },
    "short_cdna": {
        "tables": ["droplets.preprocessing.short_cdna", "captures.preprocessing.short_cdna"],
        "settings": QC_SHORT_CDNA_SETTINGS,
        "inputs": {
            "reference": ancient(config["ref"]["gene-expression"]),
            # ancient(): the chemistry of a finished run does not change, and without it any re-run
            # of qc_captures would re-plan the pass, the costliest diagnostics job, for every capture.
            "captures": ancient(qc_table("captures.preprocessing").path),
            "cell_barcodes": ancient("cell_barcodes"),
        },
    },
}
# read_classes (params.qc.bam-pass.read-classes.enabled, default true): the classes of
# workflow/schemas/qc_read_classes.tsv, whose version the run record lists. Off, the accumulator
# is not registered and the rule declares none of its tables.
QC_READ_CLASS_DICTIONARY = Path(workflow.basedir) / "workflow" / "schemas" / "qc_read_classes.tsv"


def qc_read_class_settings():
    """The read classes' settings: the dictionary's version, the intervals of each interval set
    (params.qc.reference.read-class-intervals), the contigs of the class mitochondrial
    (params.qc.reference.mitochondrial-contigs) and whether putative optical duplicates are counted
    (params.qc.bam-pass.read-classes.putative-optical-duplicates)."""
    version = None
    with open(QC_READ_CLASS_DICTIONARY, encoding="utf-8") as handle:
        for line in handle:
            match = re.match(r"^#\s*qc_read_classes version (\S+)\s*$", line)
            if match:
                version = match.group(1)
                break
    if version is None:
        raise WorkflowError("{} has no version line".format(QC_READ_CLASS_DICTIONARY))
    intervals = QC_SETTINGS["reference"]["read-class-intervals"] or {}
    return {
        "dictionary_version": version,
        "intervals": {name: [str(i) for i in spans] for name, spans in intervals.items()},
        "contig_sets": {"mitochondrial_contigs": [str(c) for c in QC_MITOCHONDRIAL_CONTIGS]},
        "putative_optical_duplicates": bool(
            QC_SETTINGS["bam-pass"]["read-classes"]["putative-optical-duplicates"]
        ),
    }


if QC_READ_CLASSES:
    QC_DICTIONARIES.append(str(QC_READ_CLASS_DICTIONARY))
    QC_BAM_PASS_ACCUMULATORS["read_classes"] = {
        "tables": ["droplets.preprocessing.read_classes", "read_classes.preprocessing"],
        "settings": qc_read_class_settings(),
    }
QC_RUN_PARAMETERS["bam_pass_read_classes_enabled"] = QC_READ_CLASSES
# satellite_edits (params.qc.bam-pass.satellite-edits.enabled, default true): reads whose raw
# barcode is a called cell's barcode with one base deleted or inserted, with a decoy null. Its
# inputs: the capture table for the chemistry, Cell Ranger's cells, and the raw matrix's barcodes
# less the droplet table's, the pool of decoys. The two diagnostics tables are ancient(): a re-run
# of their cheap rules must not re-plan the pass. qc_satellites reads its tables. Off, it is not
# registered and the rule declares none of its tables.
if QC_SATELLITE_EDITS:
    QC_BAM_PASS_ACCUMULATORS["satellite_edits"] = {
        "tables": [
            "droplet_pairs.preprocessing.satellite_edits",
            "droplets.preprocessing.satellite_edits",
            "captures.preprocessing.satellite_edits",
        ],
        # umi_floor is listed because the decoys are drawn from the barcodes under it: a change of
        # the floor then re-runs the pass, and the run record says which floor the null used.
        "settings": {"decoy_seed": 1, "umi_floor": QC_UMI_FLOOR},
        "inputs": {
            "captures": ancient(qc_table("captures.preprocessing").path),
            "cell_barcodes": ancient("cell_barcodes"),
            "raw_barcodes": ancient("raw_barcodes"),
            "droplets": ancient(qc_table("droplets.preprocessing").path),
        },
    }
QC_RUN_PARAMETERS["bam_pass_satellite_edits_enabled"] = QC_SATELLITE_EDITS


# populations: each barcode's population (Cell Ranger's cells; uncalled barcodes above, inside and
# under params.qc.ambient.umi-window; reads without a corrected barcode; and the ambient rank window
# across them), from the droplet table (call and UMIs) and the rank window's barcode table, read
# before the pass. It reads no record. The read classes and short cDNA write their counts by
# population beside their tables. Both inputs are ancient(): a re-run of qc_droplets alone must not
# re-plan the pass.
QC_BAM_PASS_ACCUMULATORS["populations"] = {
    "tables": ["barcode_populations.preprocessing"],
    "settings": {"umi_window": list(QC_AMBIENT_UMI_WINDOW)},
    "inputs": {
        "droplets": ancient(qc_table("droplets.preprocessing").path),
        "rank_window": ancient(qc_table("droplets.preprocessing.ambient_rank_window").path),
    },
}
for _qc_name, _qc_table in (
    ("short_cdna", "barcode_populations.preprocessing.short_cdna"),
    ("read_classes", "read_classes.preprocessing.populations"),
):
    if _qc_name in QC_BAM_PASS_ACCUMULATORS:
        QC_BAM_PASS_ACCUMULATORS[_qc_name]["tables"].append(_qc_table)
        QC_BAM_PASS_ACCUMULATORS[_qc_name]["settings"] = dict(
            QC_BAM_PASS_ACCUMULATORS[_qc_name]["settings"], population_tables=True
        )
# lanes: reads per flow-cell lane and library type, from each read's own name (not its read group's),
# and each barcode's leading lane where the names give two lanes or more. No setting and no input.
QC_BAM_PASS_ACCUMULATORS["lanes"] = {
    "tables": ["lanes.preprocessing", "captures.preprocessing.lanes", "droplets.preprocessing.lanes"],
}
QC_RUN_PARAMETERS["bam_pass_enabled"] = QC_BAM_PASS
QC_RUN_PARAMETERS["bam_pass_read_floor"] = QC_BAM_PASS_READ_FLOOR
QC_RUN_PARAMETERS["bam_pass_accumulators"] = {
    name: spec.get("settings", {}) for name, spec in QC_BAM_PASS_ACCUMULATORS.items()
}


def _qc_bam_pass_inputs(wildcards):
    """
    The capture's BAMs and indexes, and each accumulator's extra inputs, named
    <accumulator>__<input>. A kept output (by name) or a path input with {capture} in it (another
    diagnostics table of the capture) is given for this capture, and stays ancient() when it was
    flagged so. With create-bam: false there is no BAM and no extra input is declared: nothing would
    read one, and the pass must not wait on another rule or need the reference to say
    bam_not_produced.
    """
    kept = _qc_kept_outputs()
    inputs = {"bams": qc_input("bams")(wildcards)}
    if inputs["bams"]:
        # The raw matrix's barcode list, which the pass checks each BAM's CB tags against. ancient(),
        # as every input of the pass but the BAMs: a new time stamp alone must not re-run it.
        inputs["raw_barcodes"] = ancient(qc_input("raw_barcodes")(wildcards))
    if not inputs["bams"]:
        return inputs
    for name, spec in QC_BAM_PASS_ACCUMULATORS.items():
        for key, source in spec.get("inputs", {}).items():
            is_ancient = "ancient" in getattr(source, "flags", {})
            text = str(source)
            if text in kept:
                path = qc_input(text)(wildcards)
                if is_ancient:
                    path = ancient(path)
            elif "{capture}" in text:
                path = text.replace("{capture}", wildcards.capture)
                if is_ancient:
                    path = ancient(path)
            else:
                path = source
            inputs["{}__{}".format(name, key)] = path
    return inputs


def _qc_bam_pass_outputs():
    """The pass's capture row, then each table of each accumulator in QC_BAM_PASS_ACCUMULATORS,
    named by its dictionary name with _ for each dot."""
    outputs = {"capture": qc_table("captures.preprocessing.bam_pass").path}
    for spec in QC_BAM_PASS_ACCUMULATORS.values():
        for table in spec.get("tables", []):
            outputs[table.replace(".", "_")] = qc_table(table).path
    return outputs


rule qc_bam_pass:
    """
    One pass over every record of the capture's BAMs (the assigned and the unassigned BAM of a multi
    capture), in one process per contig and one for the unmapped reads without a position. Writes a
    capture row of records and reads read, and each accumulator's tables: mismatches, aligned and
    soft-clipped bases per barcode; reads per flow cell for the capture and, when it was sequenced
    on two flow cells or more, per barcode; reads that start with the template-switch oligo per
    barcode, with a preparation index per capture (3' libraries); reads per read class, per
    barcode and per capture (params.qc.bam-pass.read-classes); and reads outside the called cells
    whose raw barcode is a called cell's barcode with one base deleted or inserted, per uncalled
    barcode and source, per cell and per capture, with a decoy null (3' and 5' libraries;
    params.qc.bam-pass.satellite-edits). Reads, read classes and short cDNA are also summed by barcode
    population: Cell Ranger's cells, uncalled barcodes by the ambient UMI window, reads without a
    corrected barcode, and the ambient rank window across them. Reads per flow-cell lane come from
    each read's name, with each barcode's leading lane when the names give two lanes or more.
    Stops, and writes nothing, when a chunk reads another number of records than the BAM index
    counts or a process dies. With create-bam: false no BAM is declared and the capture row says
    bam_not_produced.
    It also stops, before any chunk is read, when more than 1 per cent of the first 100,000 records
    with a CB tag of a BAM carry a barcode outside the raw matrix's barcode list, as a BAM of another
    capture would.
    """
    input:
        unpack(_qc_bam_pass_inputs)
    output:
        **_qc_bam_pass_outputs()
    log:
        log_dir/"qc/qc_bam_pass/{capture}.log"
    # Processes at once. Keep equal to this rule's threads in profiles/workflow/config.yaml, which
    # sets the CPUs of the cluster job.
    threads: 4
    params:
        accumulators = [
            {"name": name, "settings": spec.get("settings", {})}
            for name, spec in QC_BAM_PASS_ACCUMULATORS.items()
        ],
        read_floor = QC_BAM_PASS_READ_FLOOR
    conda:
        "../envs/qc_bam.yaml"
    script:
        "../scripts/qc_bam_pass.py"


# --- FASTQ set -------------------------------------------------------------------------------------
# The FASTQ files Cell Ranger was given, described from their size, first bytes and a sample of
# records. The folders come from the libraries table and are params, not inputs: a finished run whose
# FASTQ files were moved away still builds the tables (status fastqs_not_found), and the rule never
# asks for them.
QC_FASTQ_FULL_COUNT = bool(QC_SETTINGS["fastq"]["full-count"])
QC_RUN_PARAMETERS["fastq_full_count"] = QC_FASTQ_FULL_COUNT


def qc_fastq_dirs(wildcards):
    """[feature_types, folder] of the capture's rows of the libraries table, in sheet order: the
    folders Cell Ranger was given for it, with the capture's name as the sample name."""
    rows = libraries[libraries["fastq_id"] == wildcards.capture]
    return [[str(t), str(f)] for t, f in zip(rows["feature_types"], rows["fastqs"])]


rule qc_fastq_set:
    """
    The FASTQ set Cell Ranger was given for a capture, as it is on disk now: the files Cell Ranger's
    finder takes from the capture's folders in the libraries table, each with its size, its format
    from its first bytes beside what its name says, and what a sample of its records gives
    (instrument, run, flow cell and lane in the read names, read lengths); and one row for the
    capture with the files by format, Cell Ranger's own read count for the Gene Expression library
    and, where one exists, the same count from the files with its source. No file is read in full
    unless params.qc.fastq.full-count is true.
    """
    input:
        metrics_summary = qc_input("metrics_summary")
    output:
        files = qc_table("fastq_files.preprocessing").path,
        capture = qc_table("captures.preprocessing.fastq").path
    log:
        log_dir/"qc/qc_fastq_set/{capture}.log"
    params:
        fastq_dirs = qc_fastq_dirs,
        sample_records = QC_CONSTANTS["fastq_sample_records"],
        full_count = QC_FASTQ_FULL_COUNT
    resources:
        # A full count reads every file: measured 140 s of CPU for 9.7 GB of block gzip.
        runtime = 240 if QC_FASTQ_FULL_COUNT else 20
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_fastq_set.py"


# --- Satellites ------------------------------------------------------------------------------------
# Uncalled barcodes that hold a called cell's molecules under a second barcode, from the molecule file
# and, when the BAM pass's satellite-edit tables are built, from the raw barcode of each read. The
# per-barcode table is a sibling of the droplet table on (capture_id, barcode); the bin table's unit
# is umi_bins, so it gets a cohort copy.


def _qc_satellites_inputs(wildcards):
    """
    The molecule file and the cells; and the BAM pass's satellite-edit tables of the capture when the
    run builds them (params.qc.bam-pass.enabled and params.qc.bam-pass.satellite-edits.enabled true,
    and BAMs kept). They are
    plain inputs: a new pass re-runs this rule, while nothing this rule writes is an input of the pass.
    """
    inputs = {
        "molecule_info": qc_input("molecule_info")(wildcards),
        "cell_barcodes": qc_input("cell_barcodes")(wildcards),
    }
    if QC_SATELLITE_EDITS and QC_CREATE_BAM:
        for key, table in (
            ("edit_pairs", "droplet_pairs.preprocessing.satellite_edits"),
            ("edit_capture", "captures.preprocessing.satellite_edits"),
        ):
            inputs[key] = expand(qc_table(table).path, capture=wildcards.capture)[0]
    return inputs


rule qc_satellites:
    """
    For each Gene Expression molecule of a barcode Cell Ranger did not call, the called cells that
    hold a molecule of the same gene and UMI, and how the two barcodes relate (two substitutions,
    the same second block, the same first block, or none of these), with a reversed-UMI null; and,
    from the BAM pass, the molecules whose raw barcode is a called cell's barcode with one base
    deleted or inserted, with a decoy null. One row per uncalled droplet candidate names the cell to
    which most of its traced molecules trace (source_barcode) and the route; one row per UMI bin counts
    barcodes and molecules by route, the bins below the UMI floor included. Nothing is filtered and
    no cut point is set.
    """
    input:
        unpack(_qc_satellites_inputs)
    output:
        droplets = qc_table("droplets.preprocessing.satellites").path,
        bins = qc_table("umi_bins.preprocessing.satellites").path
    log:
        log_dir/"qc/qc_satellites/{capture}.log"
    params:
        umi_floor = QC_UMI_FLOOR,
        # edit_routes_status when the pass's tables are not inputs.
        edit_status = "not_assessed" if QC_CREATE_BAM else "bam_not_produced"
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_satellites.py"


# --- Medians over a capture's called cells ---------------------------------------------------------
def _qc_capture_cells_inputs(wildcards):
    """
    The droplet table; and, when the run builds them (params.qc.bam-pass.enabled, BAMs kept), the BAM
    pass's capture row and its mismatch table, with its read-class table when
    params.qc.bam-pass.read-classes.enabled is true. They are plain inputs: a new pass re-runs this
    rule, while nothing this rule writes is an input of the pass.
    """
    inputs = {"droplets": expand(qc_table("droplets.preprocessing").path, capture=wildcards.capture)[0]}
    if QC_BAM_PASS and QC_CREATE_BAM:
        tables = [
            ("bam_pass", "captures.preprocessing.bam_pass"),
            ("mismatches", "droplets.preprocessing.mismatches"),
        ]
        if QC_READ_CLASSES:
            tables.append(("read_classes", "droplets.preprocessing.read_classes"))
        for key, table in tables:
            inputs[key] = expand(qc_table(table).path, capture=wildcards.capture)[0]
    return inputs


rule qc_capture_cells:
    """
    One row per capture: the median, over Cell Ranger's cells, of the droplet table's UMIs, genes,
    reads, UMIs outside the mitochondrial gene set and mitochondrial share, and, when the BAM pass
    is built, of the unmapped share and the intronic share without the mitochondrial genes, with the
    number of cells behind each median. A median whose source was not built is empty with a status.
    """
    input:
        unpack(_qc_capture_cells_inputs)
    output:
        table = qc_table("captures.preprocessing.cells").path
    log:
        log_dir/"qc/qc_capture_cells/{capture}.log"
    params:
        # The status of the BAM-pass medians when the pass's tables are not inputs, and of the
        # read-class median when only the read classes are off.
        bam_status = "not_assessed" if QC_CREATE_BAM else "bam_not_produced",
        read_classes_off_status = "not_assessed"
    conda:
        "../envs/qc.yaml"
    script:
        "../scripts/qc_capture_cells.py"
