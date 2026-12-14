# Make sure we have a reference for each assay present
def check_refs():
    for assay in assays:
        if assay not in config["ref"]:
            print("Missing reference for {} in config file".format(assay))
            return False
        if not os.path.exists(config["ref"][assay]):
            print("Reference not found: {}".format(config["ref"][assay]))
            return False
    return True

# Check captures against libraries
# Here captures and libraries are pandas dataframes
# derived from captures.csv and libraries.csv
def check_captures():
    capture_set=set(captures.index)
    fastq_set=set(libraries['fastq_id'].tolist())
    return capture_set == fastq_set

# If aggr enabled then make sure captures.csv has a pool column
# Default to true if not using aggr
def check_pool_column():
    return 'pool' in captures.columns or not config['params']['extras']['aggr']

def check_unique_captures():
    # HTO and OCM have one row per sample. Ordinary runs use capture as the key.
    if _extras["hto"] or _extras["ocm"]:
        return not _extras["aggr"] or not captures.duplicated(["pool", "capture"]).any()
    return captures.index.is_unique


def _capture_lanes(capture):
    """The set of lane IDs captures.csv gives a capture (`;`-separated); empty if none."""
    value = captures.loc[capture, "lanes"]
    if pd.isna(value):
        return set()
    return {lane.strip() for lane in str(value).split(";") if lane.strip()}


def check_swapped_drops_columns():
    if not config['params']['extras'].get('swapped-drops', False):
        return True
    if 'index_type' not in captures.columns:
        print("params.extras.swapped-drops needs an 'index_type' column in captures.csv "
              "(single or dual; blank means unknown)")
        return False
    allowed = {'single', 'dual', 'unknown'}
    index_types = captures['index_type'].fillna('').astype(str).str.strip().str.lower()
    bad = sorted(set(index_types[index_types != '']) - allowed)
    if bad:
        print(f"Unrecognised index_type values in captures.csv: {bad} (use single or dual)")
        return False
    listed = config['params'].get('swapped-drops', {}).get('index-types', ['single'])
    cleaned = [c for c, t in zip(captures.index, index_types) if (t or 'unknown') in listed]
    if 'lanes' not in captures.columns:
        print("params.extras.swapped-drops needs a 'lanes' column in captures.csv "
              "(the capture's sequencing lanes, ';'-separated, e.g. HVKNCDSX3:1;HVKNCDSX3:2)")
        return False
    # Even a capture excluded from cleaning can be a lane mate.
    no_lanes = [c for c in captures.index if not _capture_lanes(c)]
    if cleaned and no_lanes:
        print(f"swapped-drops needs lanes for all possible mates. Missing in captures.csv: {no_lanes}")
        return False
    unknown = [c for c, t in zip(captures.index, index_types) if t in ('', 'unknown')]
    if unknown:
        print(f"Note: captures with no index_type (treated as 'unknown'): {unknown}")
    return True

def preflight_check():
    preflight_checks = [
        check_refs,
        check_captures,
        check_pool_column,
        check_unique_captures,
        check_swapped_drops_columns
    ]
    for check in preflight_checks:
        if not check():
            raise RuntimeError("Preflight check failed: " + check.__name__)
