# workflow/rules/swapped_drops.smk
#
# Remove index-hopped molecules (DropletUtils::swappedDrops) and, optionally, PCR-chimeric
# molecules (DropletUtils::chimericDrops) from a capture's Gene Expression molecules, and write
# a cleaned copy of its raw feature-barcode matrix.
#
# Which captures are cleaned
#   Only captures whose `index_type` (captures.csv) is listed in
#   params.swapped-drops.index-types. The default is single-index only: with dual indexes a
#   hopped read carries an index pair that matches no library and is discarded at
#   demultiplexing, so dual-index captures have nothing to remove.
#
# Lane mates
#   A capture's lane mates are the other captures of this run whose `lanes` (captures.csv)
#   share at least one lane with it, whatever their index type: a dual-index library on the
#   lane can still give reads to a single-index capture. Each capture is cleaned in its own job
#   against only its own mates. A molecule can only have hopped between libraries that shared a
#   lane, so mates of mates do not change the result, and memory stays bounded by one capture's
#   lane group. Libraries on the lane that are not in this run are invisible.
#
# What is and is not cleaned
#   Only the Gene Expression library is read. The output keeps the features and barcodes of
#   Cell Ranger's raw matrix (Gene Expression rows only), so it can be read in its place. The
#   BAM is not touched: pileups still see hopped reads. Cell Ranger's cell calls were made on
#   uncleaned counts.

SWAPPED_DROPS = config["params"].get("swapped-drops", {})
SWAPPED_DROPS_INDEX_TYPES = [str(t) for t in SWAPPED_DROPS.get("index-types", ["single"])]
SWAPPED_DROPS_MIN_FRAC = float(SWAPPED_DROPS.get("min-frac", 0.8))
CHIMERIC_DROPS = bool(SWAPPED_DROPS.get("chimeric-drops", False))
CHIMERIC_MIN_FRAC = float(SWAPPED_DROPS.get("chimeric-min-frac", 0.8))


def _capture_lanes(capture):
    """The set of lane IDs captures.csv gives a capture (`;`-separated); empty if none."""
    value = captures.loc[capture, "lanes"] if "lanes" in captures.columns else None
    if value is None or pd.isna(value):
        return set()
    return {lane.strip() for lane in str(value).split(";") if lane.strip()}


def _capture_index_type(capture):
    """The capture's `index_type` from captures.csv, lower case; 'unknown' when blank."""
    if "index_type" not in captures.columns:
        return "unknown"
    value = captures.loc[capture, "index_type"]
    if value is None or pd.isna(value) or str(value).strip() == "":
        return "unknown"
    return str(value).strip().lower()


def swapped_drops_captures():
    """Captures this run cleans: those whose index type is listed in index-types."""
    return [c for c in captures.index if _capture_index_type(c) in SWAPPED_DROPS_INDEX_TYPES]


def swapped_drops_mates(capture):
    """The other captures of this run that share at least one lane with `capture`, sorted."""
    lanes = _capture_lanes(capture)
    return sorted(
        other for other in captures.index
        if other != capture and lanes & _capture_lanes(other)
    )


def _molecule_info(capture):
    # count: molecule_info.h5; multi: the capture-wide raw_molecule_info.h5 (all libraries;
    # the script keeps the Gene Expression one).
    if mode == "count":
        return str(rules.restructure_h5.output.mol).format(capture=capture)
    return str(rules.restructure_raw_h5.output.raw_mol).format(capture=capture)


def _raw_matrix(capture):
    if mode == "count":
        return str(rules.restructure_raw_h5.output.h5).format(capture=capture)
    return str(rules.restructure_raw_h5.output.raw_mat).format(capture=capture)


def _swapped_drops_inputs(wildcards):
    mates = swapped_drops_mates(wildcards.capture)
    return {
        "molecule_info": _molecule_info(wildcards.capture),
        "raw_matrix": _raw_matrix(wildcards.capture),
        "mate_molecule_info": [_molecule_info(m) for m in mates],
    }


rule swapped_drops:
    """
    Clean one capture's Gene Expression molecules: with chimeric-drops on, chimericDrops first
    (within each library), then swappedDrops against the capture's lane mates. Writes the
    cleaned raw matrix (Cell Ranger HDF5 layout, Gene Expression only), a per-barcode table of
    the molecules removed, and a one-row capture summary.
    """
    input:
        unpack(_swapped_drops_inputs)
    output:
        matrix = out_dir/"swapped_drops/{capture}/raw_feature_bc_matrix.h5",
        barcodes = out_dir/"swapped_drops/{capture}/removed_by_barcode.tsv.gz",
        summary = out_dir/"swapped_drops/{capture}/summary.tsv"
    log:
        log_dir/"swapped_drops/{capture}.log"
    params:
        mates = lambda wildcards: swapped_drops_mates(wildcards.capture),
        min_frac = SWAPPED_DROPS_MIN_FRAC,
        chimeric_drops = CHIMERIC_DROPS,
        chimeric_min_frac = CHIMERIC_MIN_FRAC,
        library = "Gene Expression"
    conda:
        "../envs/swapped_drops.yaml"
    script:
        "../scripts/swapped_drops.R"


def swapped_drops_targets():
    return expand(list(rules.swapped_drops.output), capture=swapped_drops_captures())
