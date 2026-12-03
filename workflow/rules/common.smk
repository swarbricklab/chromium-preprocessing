from snakemake.io import expand
from snakemake.shell import shell
import pandas as pd
import itertools

# Global shell helpers for the restructure rules.
#   lc  = "link or copy": hardlink src -> dst (instant, no data copy, byte-identical to cp),
#         falling back to cp when src/dst are on different filesystems (EXDEV).
#   lcr = recursive variant for directory trees (cp -al, falling back to cp -r).
# Cell Ranger source dirs are temp(); after restructuring, snakemake unlinks them and the
# hardlinked outputs (same inode) remain. Because a hardlink is byte-identical to a copy,
# the outputs' md5s are unchanged — no golden change, no DVC-superpipeline churn — while the
# "copy" becomes pure filesystem metadata, so these rules can run as localrules (no PBS job).
# Defined as a shell.prefix so every rule's shell has them; they have no side effects where
# unused. NEVER hardlink a file that is subsequently modified in place (sed -i, samtools) —
# that would corrupt the still-linked temp inode; those rules keep using cp + their transform.
# shell.prefix replaces Snakemake's default prefix, 'set -euo pipefail; ', so it is restated
# first: without it a rule fails only if its last command fails, and a failed cellranger run
# followed by a successful cleanup command is reported as a success.
shell.prefix(
    'set -euo pipefail; '
    'lc(){{ ln -f "$1" "$2" 2>/dev/null || cp -f "$1" "$2"; }}; '
    'lcr(){{ rm -rf "$2"; cp -al "$1" "$2" 2>/dev/null || cp -r "$1" "$2"; }}; '
)

# With params.extras.keep-cellranger-outs, Cell Ranger's output folder (its outs/, since the
# pipestance internals are removed after each run) and the config files it ran from are kept
# as ordinary outputs instead of temp(). A target added to the workflow later is then
# restructured from the kept folder, with no Cell Ranger rerun, and counting a new capture
# does not rebuild the config of a capture already counted. The restructured outputs are
# hardlinks into the folder, so keeping it costs little extra space.
def cr_temp(path):
    if config['params']['extras'].get('keep-cellranger-outs', False):
        return path
    return temp(path)

# Determine which assays are present in libraries.csv
def find_assays(libraries):
    assays=libraries['feature_types'].unique()
    mapping = {
        "Gene Expression": "gene-expression",
        "VDJ-B": "vdj",
        "VDJ-T": "vdj",
        "Antibody Capture": "feature"
    }
    for assay in assays:
        if assay not in mapping.keys():
            print("Unexpected assay (feature_type) in libraries.csv: {}".format(assay))
            exit()
    return [mapping.get(assay, assay) for assay in assays]

# Determine which supported VDJ assays are present (VDJ-T or VDJ-B)
def find_vdj_assays(libraries):
    supported_vdj_assays = {
        'VDJ-T': 'vdj_t',
        'VDJ-B': 'vdj_b'
    }
    assays=libraries['feature_types'].unique()
    vdj_assays = []
    for assay in assays:
        if 'VDJ' in assay:
            if assay == 'VDJ':
                print("Auto-detection of VDJ assays not supported.")
                print("Specify a particular type of VDJ assay for 'feature_types' in 'libraries.csv'. Eg, 'VDJ-B' or 'VDJ-T'")
                exit()
            elif assay not in supported_vdj_assays.keys():
                print("Unsupported assay type: " + assay)
                exit()
            else:
                vdj_assays.extend([assay])
        else:
            # Non-VDJ assay
            pass 
    return [supported_vdj_assays.get(assay, assay) for assay in vdj_assays]

# Get fastq paths for capture of interest from libraries.csv
# Used in rule cellranger_count
def get_fastqs(wildcards):
    libraries=pd.read_csv(config['deps']['libraries'])
    capture_subset=libraries[libraries['fastq_id'] == wildcards.capture]
    return capture_subset['fastqs'].tolist()

# Translate aggr options in config to a string that can be passed to 'cellranger aggr/count'
# Used in rules cellrange_count and cellranger_aggr
def get_options(section):
    def handle_wildcards(wildcards):
        options=""
        # Here 'flags' are parameters that did not take a value
        flags=["no-secondary"]
        # The rename map translates parameters that have different names in multi config versus count/aggr CLI
        rename_map={ 'no-secondary': 'nosecondary'}
        for parameter,value in config["params"][section].items():
            if parameter in flags:
                # Only add to option string if true, whether YAML gives a boolean or a string
                if str(value).lower() == "true":
                    # Rename if necessary
                    if parameter in rename_map.keys():
                        parameter = rename_map[parameter]
                    options=options+" --"+parameter
                else:
                    pass
            else:
                if type(value) is bool:
                    value=str(value).lower()
                options=options+" --"+parameter+" "+str(value)
        return options
    return handle_wildcards

# Return h5 files for given pool
def get_h5_in_pool(wildcards):
    capture_list = captures[captures['pool'] == wildcards.pool].index.tolist()
    return expand(out_dir/"h5/captures/{capture}/molecule_info.h5",capture=capture_list)

# Return pb files for given pool
def get_pb_in_pool(wildcards):
    capture_list = captures[captures['pool'] == wildcards.pool].index.tolist()
    return expand(
        out_dir/"vdj/{vdj_assay}/results/{capture}/vdj_contig_info.pb",
        capture=capture_list,
        vdj_assay=wildcards.vdj_assay
    )

# Returns individual source bam files to be merged as part of aggr
def get_source_bams(wildcards):
    capture_list = captures[captures["pool"] == wildcards.pool].index.tolist()
    source_bams = expand(
        out_dir/"bam/count/captures/{capture}/assigned_alignments.bam",
        capture=capture_list
    )
    return source_bams
