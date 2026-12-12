# workflow/rules/drop_test.smk
#
# drop-test's diagnostics of every barcode and of each capture, and one MultiQC page over all
# captures. README.md, "Diagnostics with drop-test", describes the rules and their outputs.

DROP_TEST_DIR = out_dir / "drop_test"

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
        out=DROP_TEST_DIR,
    shell:
        "drop-test counts --raw-matrix {input.raw_matrix:q} --cells {input.cells:q} "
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
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_molecules.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_molecules.tsv",
        record=DROP_TEST_DIR / "{capture}/molecules.json",
    log:
        log_dir / "drop_test/molecules/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        out=DROP_TEST_DIR,
    shell:
        "drop-test molecules --molecule-info {input.molecule_info:q} --cells {input.cells:q} "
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
        cells=DROP_TEST_CELLS,
        raw_matrix=DROP_TEST_RAW_MATRIX,
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_alignments.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_alignments.tsv",
        read_groups=DROP_TEST_DIR / "{capture}/read_groups.tsv",
        read_classes=DROP_TEST_DIR / "{capture}/read_classes.tsv",
        record=DROP_TEST_DIR / "{capture}/alignments.json",
    log:
        log_dir / "drop_test/alignments/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    threads: 8
    params:
        bams=lambda wildcards, input: ["--bam=" + bam for bam in input.bams],
        out=DROP_TEST_DIR,
    shell:
        "drop-test alignments {params.bams:q} --cells {input.cells:q} "
        "--raw-matrix {input.raw_matrix:q} --threads {threads} "
        "--capture-id {wildcards.capture:q} --out {params.out:q} > {log:q} 2>&1"


rule drop_test_fastq:
    """
    Read the FASTQ files that the capture's Gene Expression library was counted from. The tables
    hold each file's format, sampled records and read count.
    """
    output:
        files=DROP_TEST_DIR / "{capture}/fastq_files.tsv",
        captures=DROP_TEST_DIR / "{capture}/captures_fastq.tsv",
        record=DROP_TEST_DIR / "{capture}/fastq.json",
    log:
        log_dir / "drop_test/fastq/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        fastq_dirs=drop_test_fastq_dirs,
        out=DROP_TEST_DIR,
    shell:
        "drop-test fastq {params.fastq_dirs:q} --capture-id {wildcards.capture:q} "
        "--out {params.out:q} > {log:q} 2>&1"


rule drop_test_import:
    """
    Read the results of the published tools that this run made for the capture into one pair of
    tables. A tool that the run did not make is recorded as not assessed.
    """
    input:
        unpack(drop_test_tool_pairs),
        counts=rules.drop_test_counts.output,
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
        capture_dir=lambda wildcards: DROP_TEST_DIR / wildcards.capture,
        tools=drop_test_tool_options,
    shell:
        "drop-test import {params.capture_dir:q} {params.tools:q} > {log:q} 2>&1"


rule drop_test_flags:
    """
    Flag each barcode and the capture by the rule sets of the common guides. A flag is advisory
    and removes no barcode.
    """
    input:
        counts=rules.drop_test_counts.output,
        fastq=rules.drop_test_fastq.output,
        imported=rules.drop_test_import.output,
    output:
        barcodes=DROP_TEST_DIR / "{capture}/barcodes_flags.tsv.gz",
        captures=DROP_TEST_DIR / "{capture}/captures_flags.tsv",
        record=DROP_TEST_DIR / "{capture}/flags.json",
    log:
        log_dir / "drop_test/flags/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        capture_dir=lambda wildcards: DROP_TEST_DIR / wildcards.capture,
    shell:
        "drop-test flags {params.capture_dir:q} > {log:q} 2>&1"


rule drop_test_report:
    """
    Reduce the capture's tables to MultiQC custom content, one file per section of the page, under
    multiqc/.
    """
    input:
        rules.drop_test_counts.output,
        rules.drop_test_molecules.output,
        rules.drop_test_alignments.output,
        rules.drop_test_fastq.output,
        rules.drop_test_import.output,
        rules.drop_test_flags.output,
    output:
        multiqc=directory(DROP_TEST_DIR / "{capture}/multiqc"),
        record=DROP_TEST_DIR / "{capture}/report.json",
    log:
        log_dir / "drop_test/report/{capture}.log",
    conda:
        "../envs/drop_test.yaml"
    params:
        capture_dir=lambda wildcards: DROP_TEST_DIR / wildcards.capture,
    shell:
        "drop-test report {params.capture_dir:q} > {log:q} 2>&1"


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


# MultiQC's Cell Ranger module reads the web summaries of `cellranger count` only.
if mode == "count":
    DROP_TEST_WEB_SUMMARIES = expand(
        rules.multiqc_web_summary.output.html, capture=captures.index
    )
else:
    DROP_TEST_WEB_SUMMARIES = []


rule multiqc:
    """
    One MultiQC page over all captures, from drop-test's custom content and, in count mode, Cell
    Ranger's web summaries. Both name a sample by the capture, so a capture's values share a row.
    drop-test's correlation heat maps are left out, since each is a section of its own. MultiQC's
    --ignore does not stop custom content found by its file name, so the files are listed.
    """
    input:
        web_summaries=DROP_TEST_WEB_SUMMARIES,
        reports=expand(rules.drop_test_report.output.multiqc, capture=captures.index),
    output:
        html=report_dir / "multiqc/multiqc_report.html",
        data=directory(report_dir / "multiqc/multiqc_data"),
    log:
        log_dir / "multiqc/multiqc.log",
    conda:
        "../envs/multiqc.yaml"
    params:
        out=report_dir / "multiqc",
    shell:
        """
        files=$(mktemp)
        trap 'rm -f "$files"' EXIT
        find -L {input.web_summaries:q} {input.reports:q} -type f \
            ! -name '*_correlations_mqc.json' | sort >"$files"
        multiqc --strict --no-version-check --module cellranger --module custom_content \
            --outdir {params.out:q} --file-list "$files" >{log:q} 2>&1
        """


def drop_test_targets():
    return [rules.multiqc.output.html, rules.multiqc.output.data]
