import pandas as pd
from pathlib import Path
from snakemake.utils import validate, min_version

min_version("7.32.4")

captures=pd.read_csv(config['deps']['captures']).set_index('capture', drop=False)
validate(captures, "workflow/schemas/captures.json")
libraries=pd.read_csv(config['deps']['libraries'])
validate(libraries,"workflow/schemas/libraries.json")

out_dir=Path(config['outs']['results'])
report_dir=Path(config['outs']['reports'])
log_dir=Path(config['outs']['logs'])

# Optional feature flags. Normalise them once here so a config that simply omits
# a flag is treated as "off" rather than raising KeyError. New optional features
# (e.g. ocm) can then be added without breaking configs written before they
# existed. Keep this list in sync with the flags consumed across the rules.
_extras = config.setdefault('params', {}).setdefault('extras', {})
for _flag in ('hto', 'ocm', 'aggr', 'predemux', 'annotate', 'droplet-tools', 'drop-test'):
    _extras.setdefault(_flag, False)

include: 'workflow/rules/preflight.smk'
include: 'workflow/rules/common.smk'
include: 'workflow/rules/targets.smk'
include: 'workflow/rules/summarise.smk'

# Find which assays and VDJ sub-assays are present in the libraries
assays = find_assays(libraries)
if 'vdj' in assays:
    vdj_assays = find_vdj_assays(libraries)

# Derive the pipeline mode from assays and config
if assays == ['gene-expression'] and not config['params']['extras'].get('hto', False) and not config['params']['extras'].get('ocm', False):
    mode = "count"
else:
    mode = "multi"

if not preflight_check():
    exit()

# The following section dynamically loads rule files depending on config choices
# and validates config schemas according to these selections
# A list of final targets is built depending on these choices.

targets = [report_dir/"cellranger/master_index.html"]

if assays == ['gene-expression'] and not config['params']['extras'].get('hto', False) and not config['params']['extras'].get('ocm', False):
    # When only gene-expression libraries are present and no HTO/OCM demux, use 'cellranger count'
    print("Running cellranger count")
    include: 'workflow/rules/cellranger_count.smk'
    include: 'workflow/rules/restructure_count.smk'
    validate(config,"workflow/schemas/count.json")
    targets.extend(count_targets())
elif assays == ['vdj']:
    # Technically 'cellranger vdj' allows VDJ libraries to be processed alone
    # But so far we never do this, so there are no rules defined for this case
    print("No support for 'cellranger vdj' yet")
    print("Use multi by providing gene expression libraries as well")
else:
    # Use 'cellranger multi' if more than one assay present
    print("Running cellranger multi")
    include: 'workflow/rules/cellranger_multi.smk'
    if config['params']['extras'].get('hto') or config['params']['extras'].get('ocm'):
        samples=pd.read_csv(config['deps']['captures']).set_index('sample', drop=False)
        if config['params']['extras'].get('hto'):
            print("Running HTO demux")
            validate(captures,"workflow/schemas/hto.json")
        else:
            print("Running OCM demux")
            validate(captures,"workflow/schemas/ocm.json")
        include: 'workflow/rules/restructure_hto_ocm.smk'
        targets.extend(hto_ocm_targets())
    else:
        include: 'workflow/rules/restructure_multi.smk'
        validate(config,"workflow/schemas/multi.json")
        targets.extend(multi_targets())
# Optionally use 'cellranger aggr' to aggregate split pools
if config['params']['extras']['aggr']:
    print("Running cellranger aggr")
    include: 'workflow/rules/cellranger_aggr.smk'
    targets.extend(aggr_count_targets())
    if 'vdj' in assays:
        targets.extend(aggr_vdj_targets())
    validate(config,"workflow/schemas/aggr.json")
    validate(captures, "workflow/schemas/aggr_captures.json")

# Optionally run the 'pre-demux' filtering workflow
if config['params']['extras']['predemux']:
    if config['params']['extras'].get('hto') or config['params']['extras'].get('ocm'):
        # The predemux rules read the capture-level outputs of a count or an ordinary multi run,
        # which an HTO or OCM run does not write (its outputs are per sample).
        raise RuntimeError(
            "params.extras.predemux is not supported with params.extras.hto or params.extras.ocm: "
            "set predemux to false for an HTO or OCM run."
        )
    print("Running pre-demux cell filtering")
    include: 'workflow/rules/predemux.smk'
    targets.extend(predemux_targets())
    validate(config, "workflow/schemas/predemux.json")

# Lane mates are resolved while reading the capture sheet, before any jobs run.
# Request this rule separately, then use its output as deps.captures.
metadata_sheet = out_dir / "capture_metadata/captures.csv"
if (
    "gene-expression" in assays
    and not _extras["hto"] and not _extras["ocm"]
    and config["params"]["gene-expression"]["create-bam"]
    and Path(config["deps"]["captures"]).resolve() != metadata_sheet.resolve()
):
    rule capture_metadata:
        """Fill missing index types and lanes from web summaries and BAM headers."""
        input:
            sheet=config["deps"]["captures"],
            program=Path(workflow.basedir) / "workflow/scripts/capture_metadata.py",
            environment=Path(workflow.basedir) / "workflow/envs/drop_test.yaml",
            web=expand(str(rules.restructure_summary.output.web), capture=captures.index),
            assigned=expand(str(rules.restructure_bams.output.ass_bam), capture=captures.index),
            unassigned=expand(str(rules.restructure_bams.output.unass_bam), capture=captures.index) if mode == "multi" else []
        output:
            metadata_sheet
        log:
            log_dir / "capture_metadata.log"
        conda:
            "workflow/envs/drop_test.yaml"
        shell:
            "python {input.program:q} {mode:q} {input.sheet:q} {output:q} "
            "--web {input.web:q} --assigned {input.assigned:q} "
            "--unassigned {input.unassigned:q} > {log:q} 2>&1"

# Optionally remove index-hopped (and chimeric) molecules with DropletUtils
if config['params']['extras'].get('swapped-drops', False):
    if config['params']['extras'].get('hto') or config['params']['extras'].get('ocm'):
        # The rule reads the capture-level molecule file and raw matrix of a count or an
        # ordinary multi run, which an HTO or OCM run does not write.
        raise RuntimeError(
            "params.extras.swapped-drops is not supported with params.extras.hto or "
            "params.extras.ocm: set swapped-drops to false for an HTO or OCM run."
        )
    print("Running swapped-drops (index hopping removal)")
    validate(config, "workflow/schemas/swapped_drops.json")
    include: 'workflow/rules/swapped_drops.smk'
    targets.extend(swapped_drops_targets())

# Optionally run DropletUtils' tools on each raw matrix (barcodeRanks, ambientProfileEmpty, emptyDrops)
if config['params']['extras']['droplet-tools']:
    if config['params']['extras'].get('hto') or config['params']['extras'].get('ocm'):
        # The rules read the capture-level raw matrix of a count or an ordinary multi run,
        # which an HTO or OCM run does not write.
        raise RuntimeError(
            "params.extras.droplet-tools is not supported with params.extras.hto or "
            "params.extras.ocm: set droplet-tools to false for an HTO or OCM run."
        )
    print("Running droplet-tools (DropletUtils on the raw matrix)")
    validate(config, "workflow/schemas/droplet_tools.json")
    include: 'workflow/rules/droplet_tools.smk'
    targets.extend(droplet_tools_targets())

# Report on the cohort and each capture when drop-test is enabled.
if config['params']['extras']['drop-test']:
    if config['params']['extras'].get('hto') or config['params']['extras'].get('ocm'):
        # The rules read the capture-level files of a count or an ordinary multi run, which an
        # HTO or OCM run does not write.
        raise RuntimeError(
            "params.extras.drop-test is not supported with params.extras.hto or "
            "params.extras.ocm: set drop-test to false for an HTO or OCM run."
        )
    print("Running drop-test (diagnostics) and MultiQC")
    include: 'workflow/rules/drop_test.smk'
    targets.extend(drop_test_targets())

# Optionally use 'cellranger annotate' to assign cell type labels
if config['params']['extras']['annotate']:
    print("Running cellranger annotate")
    include: 'workflow/rules/annotate.smk'
    targets.extend(annotate_targets())

include: 'workflow/rules/html_reports.smk'

wildcard_constraints:
    capture = "[^/]+"

rule all:
    default_target: True
    input:
        targets
