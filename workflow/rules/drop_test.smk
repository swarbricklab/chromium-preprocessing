# workflow/rules/drop_test.smk
#
# drop-test measures each barcode and capture. MultiQC reports on the cohort and each capture.
# README.md, "Diagnostics with drop-test", describes the rules and their outputs.

from html import escape
from urllib.parse import quote

import yaml

DROP_TEST_DIR = out_dir / "drop_test"
DROP_TEST_CONFIG = config["deps"].get("drop-test-config")
# A different package pin can change the column dictionary, even on runs that check only mtime.
DROP_TEST_SETTINGS = [Path(workflow.basedir) / "workflow/envs/drop_test.yaml"]
if DROP_TEST_CONFIG:
    DROP_TEST_SETTINGS.append(DROP_TEST_CONFIG)
DROP_TEST_OPTIONS = ["--config", DROP_TEST_CONFIG] if DROP_TEST_CONFIG else []

# Only the experimental switches change the DAG. The CLI applies all defaults and validates the file.
experiments = {}
if DROP_TEST_CONFIG:
    with open(DROP_TEST_CONFIG, encoding="utf-8") as settings:
        options = yaml.safe_load(settings)
    if options is not None:
        if not isinstance(options, dict) or not isinstance(
            options.get("experimental", {}), dict
        ):
            raise ValueError(
                "{}: expected a mapping of drop-test settings".format(DROP_TEST_CONFIG)
            )
        experiments = options.get("experimental", {})

DROP_TEST_GTF = []
if experiments.get("short_cdna") and config["params"]["gene-expression"]["create-bam"]:
    genes = Path(config["ref"]["gene-expression"]) / "genes"
    for gtf in (genes / "genes.gtf", genes / "genes.gtf.gz"):
        if gtf.is_file():
            DROP_TEST_GTF = [str(gtf)]
            break


def drop_test_experimental(name, *tables):
    """Only the enabled tables belong to the jobs that write them."""
    folder = DROP_TEST_DIR / "{capture}/experimental"
    barcodes = "barcodes_{}.tsv.gz".format(name)
    if experiments.get(name):
        return [folder / table for table in (barcodes, *tables)]
    # The report reads every barcode table it finds. Do not mix in an old experiment.
    for capture in captures.index:
        previous = DROP_TEST_DIR / capture / "experimental" / barcodes
        if previous.exists():
            raise ValueError(
                "{} would be reused with {} off. Use fresh results.".format(
                    previous, name
                )
            )
    return []


# The kept Cell Ranger files that drop-test reads, as plain paths: a reference to another rule's
# output would tie its job to these rules, and then --allowed-rules could not keep Cell Ranger and
# the restructure rules out of a run over finished captures. They are ancient(), so that a kept
# file touched or copied does not re-plan these rules under --rerun-triggers mtime. count and
# multi name the outputs of the raw matrix and the molecule file differently.
DROP_TEST_CELLS = ancient(str(rules.restructure_counts.output.filtered_bc))
DROP_TEST_METRICS = ancient(str(rules.restructure_summary.output.metrics))
DROP_TEST_WEB_SUMMARY = ancient(str(rules.restructure_summary.output.web))
if mode == "count":
    DROP_TEST_RAW_MATRIX = ancient(str(rules.restructure_raw_h5.output.h5))
    DROP_TEST_MOLECULES = ancient(str(rules.restructure_h5.output.mol))
else:
    DROP_TEST_RAW_MATRIX = ancient(str(rules.restructure_raw_h5.output.raw_mat))
    DROP_TEST_MOLECULES = ancient(str(rules.restructure_raw_h5.output.raw_mol))


def drop_test_bams(wildcards):
    """The capture's BAMs and their indexes, kept files like those above; none when the run made
    no BAM."""
    if not config["params"]["gene-expression"]["create-bam"]:
        return {"bams": [], "indexes": []}
    bam = rules.restructure_bams.output
    bams, indexes = [bam.ass_bam], [bam.ass_bai]
    if mode == "multi":
        bams, indexes = bams + [bam.unass_bam], indexes + [bam.unass_bai]
    return {
        "bams": [ancient(str(path)) for path in bams],
        "indexes": [ancient(str(path)) for path in indexes],
    }


def drop_test_fastq_dirs(wildcards):
    """The folders of the capture's Gene Expression FASTQ files, as libraries.csv lists them. They
    are passed as a parameter: drop-test records a folder that is missing (fastq_set_status), where
    a missing input would stop the whole run."""
    rows = libraries[
        (libraries["fastq_id"] == wildcards.capture)
        & (libraries["feature_types"] == "Gene Expression")
    ]
    return list(rows["fastqs"])


def drop_test_tool_pairs(wildcards):
    """The table and summary of each published tool this run made for the capture, by tool."""
    pairs = {}
    if config["params"]["extras"]["droplet-tools"]:
        for name in droplet_tools_names():
            output = getattr(rules, name).output
            pairs[name] = [output.table, output.summary]
    swapped = config["params"]["extras"].get("swapped-drops", False)
    if swapped and wildcards.capture in swapped_drops_captures():
        pairs["swapped_drops"] = [
            rules.swapped_drops.output.barcodes,
            rules.swapped_drops.output.summary,
        ]
    return pairs


def drop_test_tool_options(wildcards, input):
    """import's options, one per tool pair: --barcode-ranks TABLE SUMMARY and so on."""
    options = []
    for name in drop_test_tool_pairs(wildcards):
        options.append("--" + name.replace("_", "-"))
        options.extend(getattr(input, name))
    return options


rule drop_test_counts:
    """
    Read the capture's raw matrix, cell list, metrics summary and web summary. The tables hold each
    barcode's UMIs, genes, gene-set per cents and sex-marker counts, and the capture's run facts,
    Cell Ranger's summary values and alerts, and the empty-droplet plateau.
    """
    input:
        raw_matrix=DROP_TEST_RAW_MATRIX,
        cells=DROP_TEST_CELLS,
        metrics=DROP_TEST_METRICS,
        web_summary=DROP_TEST_WEB_SUMMARY,
        settings=DROP_TEST_SETTINGS,
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_counts.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_counts.tsv",
        umi_bins=DROP_TEST_DIR / "{capture}/umi_bins.tsv",
        record=DROP_TEST_DIR / "{capture}/counts.json",
    log:
        log_dir / "drop_test/counts/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        options=DROP_TEST_OPTIONS,
        out=DROP_TEST_DIR,
    shell:
        "drop-test counts {params.options:q} --raw-matrix {input.raw_matrix:q} --cells {input.cells:q} "
        "--metrics {input.metrics:q} --web-summary {input.web_summary:q} "
        "--capture-id {wildcards.capture:q} --out {params.out:q} > {log:q} 2>&1"


rule drop_test_molecules:
    """
    Read the capture's molecule file. The tables hold each barcode's reads per molecule and
    molecules with one read, and the capture's chemistry and the molecule file's facts.
    """
    input:
        molecule_info=DROP_TEST_MOLECULES,
        cells=DROP_TEST_CELLS,
        settings=DROP_TEST_SETTINGS,
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_molecules.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_molecules.tsv",
        record=DROP_TEST_DIR / "{capture}/molecules.json",
        satellites=drop_test_experimental("satellites", "umi_bins_satellites.tsv"),
    log:
        log_dir / "drop_test/molecules/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        options=DROP_TEST_OPTIONS,
        out=DROP_TEST_DIR,
    shell:
        "drop-test molecules {params.options:q} --molecule-info {input.molecule_info:q} --cells {input.cells:q} "
        "--capture-id {wildcards.capture:q} --out {params.out:q} > {log:q} 2>&1"


rule drop_test_alignments:
    """
    Read the capture's BAMs in one pass, with the rule's threads reading contigs in parallel. The
    tables hold unmapped reads, mismatches and Cell Ranger's read classes for each barcode and the
    capture, and the read groups, flow cells and lanes of the BAM headers. The raw matrix gives the
    chemistry, which some read classes need.
    """
    input:
        unpack(drop_test_bams),
        gtf=DROP_TEST_GTF,
        cells=DROP_TEST_CELLS,
        raw_matrix=DROP_TEST_RAW_MATRIX,
        settings=DROP_TEST_SETTINGS,
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_alignments.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_alignments.tsv",
        read_groups=DROP_TEST_DIR / "{capture}/read_groups.tsv",
        read_classes=DROP_TEST_DIR / "{capture}/read_classes.tsv",
        record=DROP_TEST_DIR / "{capture}/alignments.json",
        lanes=drop_test_experimental("lanes", "lanes.tsv", "captures_lanes.tsv"),
        short_cdna=drop_test_experimental("short_cdna", "captures_short_cdna.tsv"),
        satellite_edits=drop_test_experimental(
            "satellite_edits",
            "captures_satellite_edits.tsv",
            "barcode_pairs_satellite_edits.tsv.gz",
        ),
    log:
        log_dir / "drop_test/alignments/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    threads: 8
    params:
        options=DROP_TEST_OPTIONS,
        bams=lambda wildcards, input: ["--bam=" + bam for bam in input.bams],
        gtf=["--gtf=" + path for path in DROP_TEST_GTF],
        out=DROP_TEST_DIR,
    shell:
        "drop-test alignments {params.options:q} {params.bams:q} {params.gtf:q} --cells {input.cells:q} "
        "--raw-matrix {input.raw_matrix:q} --threads {threads} "
        "--capture-id {wildcards.capture:q} --out {params.out:q} > {log:q} 2>&1"


rule drop_test_fastq:
    """
    Read the FASTQ files that the capture's Gene Expression library was counted from. The tables
    hold each file's format, sampled records and read count.
    """
    input:
        settings=DROP_TEST_SETTINGS,
    output:
        files=DROP_TEST_DIR / "{capture}/fastq_files.tsv",
        captures=DROP_TEST_DIR / "{capture}/captures_fastq.tsv",
        record=DROP_TEST_DIR / "{capture}/fastq.json",
    log:
        log_dir / "drop_test/fastq/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        options=DROP_TEST_OPTIONS,
        fastq_dirs=drop_test_fastq_dirs,
        out=DROP_TEST_DIR,
    shell:
        "drop-test fastq {params.options:q} {params.fastq_dirs:q} --capture-id {wildcards.capture:q} "
        "--out {params.out:q} > {log:q} 2>&1"


rule drop_test_import:
    """
    Read the results of the published tools that this run made for the capture into one pair of
    tables. A tool that the run did not make is recorded as not assessed.
    """
    input:
        unpack(drop_test_tool_pairs),
        counts=rules.drop_test_counts.output,
        settings=DROP_TEST_SETTINGS,
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_imported.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_imported.tsv",
        ambient_genes=DROP_TEST_DIR / "{capture}/ambient_genes.tsv.gz",
        record=DROP_TEST_DIR / "{capture}/import.json",
    log:
        log_dir / "drop_test/import/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        options=DROP_TEST_OPTIONS,
        capture_dir=lambda wildcards: DROP_TEST_DIR / wildcards.capture,
        tools=drop_test_tool_options,
    shell:
        "drop-test import {params.options:q} {params.capture_dir:q} {params.tools:q} > {log:q} 2>&1"


rule drop_test_flags:
    """
    Flag each barcode and the capture by the rule sets of the common guides. A flag is advisory
    and removes no barcode.
    """
    input:
        counts=rules.drop_test_counts.output,
        fastq=rules.drop_test_fastq.output,
        imported=rules.drop_test_import.output,
        settings=DROP_TEST_SETTINGS,
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_flags.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_flags.tsv",
        record=DROP_TEST_DIR / "{capture}/flags.json",
    log:
        log_dir / "drop_test/flags/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        options=DROP_TEST_OPTIONS,
        capture_dir=lambda wildcards: DROP_TEST_DIR / wildcards.capture,
    shell:
        "drop-test flags {params.options:q} {params.capture_dir:q} > {log:q} 2>&1"


def drop_test_report_options(wildcards, input):
    """Only the report reads the optional cell types and library metadata."""
    options = DROP_TEST_OPTIONS.copy()
    if input.cell_types:
        options.extend(["--cell-types", input.cell_types[0]])
    index = captures.loc[wildcards.capture].get("index_type")
    if pd.notna(index) and str(index).strip():
        options.extend(["--index-type", str(index).strip().lower()])
    if "lanes" in captures:
        lanes = sorted(_capture_lanes(wildcards.capture))
        if lanes:
            options.extend(["--lanes", ";".join(lanes)])
    return options


rule drop_test_report:
    """
    Prepare MultiQC content for the cohort and for this capture alone.
    """
    input:
        rules.drop_test_counts.output,
        rules.drop_test_molecules.output,
        rules.drop_test_alignments.output,
        rules.drop_test_fastq.output,
        rules.drop_test_import.output,
        rules.drop_test_flags.output,
        settings=DROP_TEST_SETTINGS,
        cell_types=(
            [out_dir / "annotation/{capture}/cell_types.csv"]
            if config["params"]["extras"]["annotate"]
            else []
        ),
    output:
        config=DROP_TEST_DIR / "{capture}/multiqc_config.yaml",
        cohort=directory(DROP_TEST_DIR / "{capture}/multiqc"),
        detail=directory(DROP_TEST_DIR / "{capture}/multiqc_capture"),
        record=DROP_TEST_DIR / "{capture}/report.json",
    log:
        log_dir / "drop_test/report/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        options=drop_test_report_options,
        capture_dir=lambda wildcards: DROP_TEST_DIR / wildcards.capture,
    shell:
        "drop-test report {params.options:q} {params.capture_dir:q} > {log:q} 2>&1"


localrules:
    multiqc_web_summary,


rule multiqc_web_summary:
    """
    Link a web summary under a name that ends in summary.html, since MultiQC skips other HTML
    files. The link is symbolic: Snakemake touches every output of a finished job, and a hard link
    shares its inode with the kept web summary, whose time would then change.
    """
    input:
        DROP_TEST_WEB_SUMMARY,
    output:
        html=temp(report_dir / "multiqc/web_summaries/{capture}_web_summary.html"),
    shell:
        "ln -sfr {input:q} {output:q}"


# MultiQC's Cell Ranger module reads the web summaries of cellranger count only.
MULTIQC_SUMMARY = [rules.multiqc_web_summary.output.html] if mode == "count" else []


def capture_links(wildcards):
    """Keep the list of capture reports folded on large cohorts."""
    links = [
        '<a href="captures/{}.html">{}</a>'.format(
            quote(capture, safe=""), escape(capture)
        )
        for capture in captures.index
    ]
    return (
        '<a href="#drop_test_cohort">Which captures stand apart?</a> · '
        '<a href="#drop_test_rank">Where does the cell population end?</a>'
        "<details><summary>Open a capture report</summary>"
        + " · ".join(links)
        + "</details>"
    )


rule multiqc_capture:
    """Show the diagnostics of one capture, including its barcode distributions."""
    input:
        settings=rules.drop_test_report.output.config,
        summary=MULTIQC_SUMMARY,
        report=rules.drop_test_report.output.detail,
    output:
        html=report_dir / "multiqc/captures/{capture}.html",
    log:
        log_dir / "multiqc/captures/{capture}.log",
    conda:
        "../envs/multiqc.yaml"
    params:
        out=report_dir / "multiqc/captures",
        title=lambda wildcards: "Capture " + escape(wildcards.capture),
        link=(
            '<a href="#drop_test_cell_scatter">Which cells stand apart?</a> · '
            '<a href="#drop_test_rank">How clear is the cell boundary?</a> · '
            '<a href="../multiqc_report.html">Compare all captures</a>'
        ),
    shell:
        "multiqc --strict --no-version-check --module cellranger --module custom_content "
        "--config {input.settings:q} --outdir {params.out:q} --no-data-dir "
        "--title {params.title:q} --filename={wildcards.capture:q}.html --comment {params.link:q} "
        "{input.summary:q} {input.report:q} > {log:q} 2>&1"


rule drop_test_cohort:
    """Combine the capture summaries once for the cohort explorer."""
    input:
        expand(rules.drop_test_report.output.record, capture=captures.index),
    output:
        temp(directory(report_dir / "multiqc/cohort")),
    log:
        log_dir / "drop_test/cohort.log",
    conda:
        "../envs/drop_test.yaml"
    shell:
        "drop-test cohort {input:q} --out {output:q} > {log:q} 2>&1"


rule multiqc:
    """Compare the captures in one report."""
    input:
        settings=expand(rules.drop_test_report.output.config, capture=captures.index),
        pages=expand(rules.multiqc_capture.output.html, capture=captures.index),
        summaries=expand(MULTIQC_SUMMARY, capture=captures.index),
        reports=expand(rules.drop_test_report.output.cohort, capture=captures.index),
        cohort=rules.drop_test_cohort.output,
    output:
        html=report_dir / "multiqc/multiqc_report.html",
        data=directory(report_dir / "multiqc/multiqc_data"),
    log:
        log_dir / "multiqc/multiqc.log",
    conda:
        "../envs/multiqc.yaml"
    params:
        out=report_dir / "multiqc",
        links=capture_links,
    shell:
        "multiqc --strict --no-version-check --module cellranger --module custom_content "
        "--config {input.settings[0]:q} --outdir {params.out:q} "
        "--title 'Capture comparison' --filename multiqc_report.html --comment {params.links:q} "
        "{input.summaries:q} {input.reports:q} {input.cohort:q} > {log:q} 2>&1"


def drop_test_targets():
    return [
        rules.multiqc.output.html,
        rules.multiqc.output.data,
    ]
