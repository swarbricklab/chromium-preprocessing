# workflow/rules/droplet_tools.smk
#
# Run three tools of DropletUtils on each capture's raw matrix, Gene Expression features only:
#   barcode_ranks    barcodeRanks: the knee and the inflection of the barcode rank curve
#   ambient_profile  ambientProfileEmpty: each gene's share of the RNA in the barcodes taken as empty
#   empty_drops      emptyDrops: a test of each barcode against that profile (off by default)
#
# Each writes a pair under <results>/droplet_tools/<capture>/<tool>/: a table under the tool's own
# column names, and a one-row summary with the capture, the settings and the DropletUtils version.
# This is the shape drop-test's `import` reads (its docs/tool_results.md). The rules measure only:
# no other rule reads their results to filter a barcode.
#
# The floor `lower` is the same for the three tools. ambientProfileEmpty and emptyDrops take every
# barcode at or below it as empty, so it has to suit the run: where empty droplets hold more UMIs
# than the floor, the profile comes from other droplets than Cell Ranger's ambient range.

DROPLET_TOOLS = config["params"]["droplet-tools"]

# The capture's raw matrix, a kept output of Cell Ranger. It is a plain path, since a reference to
# another rule's output would tie its job to these rules, and then --allowed-rules could not keep
# Cell Ranger and the restructure rules out of a run over finished captures. It is ancient(), so
# that a kept file touched or copied does not re-plan these rules under --rerun-triggers mtime.
# count names the output h5 and multi raw_mat.
if mode == "count":
    DROPLET_TOOLS_RAW_MATRIX = ancient(str(rules.restructure_raw_h5.output.h5))
else:
    DROPLET_TOOLS_RAW_MATRIX = ancient(str(rules.restructure_raw_h5.output.raw_mat))


rule barcode_ranks:
    """
    DropletUtils barcodeRanks on the capture's Gene Expression counts: the barcodes above `lower`
    UMIs with their rank, and the knee and inflection in the summary.
    """
    input:
        raw_matrix=DROPLET_TOOLS_RAW_MATRIX,
    output:
        table=out_dir / "droplet_tools/{capture}/barcode_ranks/barcode_ranks.tsv.gz",
        summary=out_dir / "droplet_tools/{capture}/barcode_ranks/summary.tsv",
    log:
        log_dir / "droplet_tools/barcode_ranks/{capture}.log",
    conda:
        "../envs/swapped_drops.yaml"
    params:
        lower=DROPLET_TOOLS["lower"],
        exclude_from=50,
    script:
        "../scripts/droplet_tools.R"


rule ambient_profile:
    """
    DropletUtils ambientProfileEmpty on the capture's Gene Expression counts: each gene's UMIs in
    the barcodes of `lower` UMIs or fewer, and its share of the ambient RNA.
    """
    input:
        raw_matrix=DROPLET_TOOLS_RAW_MATRIX,
    output:
        table=out_dir / "droplet_tools/{capture}/ambient_profile/ambient_profile.tsv.gz",
        summary=out_dir / "droplet_tools/{capture}/ambient_profile/summary.tsv",
    log:
        log_dir / "droplet_tools/ambient_profile/{capture}.log",
    conda:
        "../envs/swapped_drops.yaml"
    params:
        lower=DROPLET_TOOLS["lower"],
    script:
        "../scripts/droplet_tools.R"


rule empty_drops:
    """
    DropletUtils emptyDrops on the capture's Gene Expression counts: the barcodes above `lower`
    UMIs, each tested against the ambient profile by Monte Carlo with a set seed.
    """
    input:
        raw_matrix=DROPLET_TOOLS_RAW_MATRIX,
    output:
        table=out_dir / "droplet_tools/{capture}/empty_drops/empty_drops.tsv.gz",
        summary=out_dir / "droplet_tools/{capture}/empty_drops/summary.tsv",
    log:
        log_dir / "droplet_tools/empty_drops/{capture}.log",
    conda:
        "../envs/swapped_drops.yaml"
    params:
        lower=DROPLET_TOOLS["lower"],
        niters=10000,
        seed=DROPLET_TOOLS["seed"],
    script:
        "../scripts/droplet_tools.R"


def droplet_tools_names():
    """The rules of the tools this run makes, in the order of drop-test's document."""
    names = ["barcode_ranks", "ambient_profile"]
    if DROPLET_TOOLS["empty-drops"]:
        names.append("empty_drops")
    return names


def droplet_tools_targets():
    return [
        path
        for name in droplet_tools_names()
        for path in expand(list(getattr(rules, name).output), capture=captures.index)
    ]
