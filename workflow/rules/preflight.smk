# This rule file contains functions defining pre-flight checks
# These checks ensure that the configuration files are well formed

# Make sure all assays match the supported assay-types
def check_assays():
    supported_assays=['gene-expression', 'feature', 'vdj']
    for assay in assays:
        if not assay in supported_assays:
            print("Unsupported assay type: {}".format)
            print("Only the follow assay types are supported {}".format(supported_assays))
            exit()
    return True

# Make sure we have a reference for each assay present
def check_refs():
    for assay in assays:
        # Check if there is an entry in the config file under 'ref'
        if not assay in config["ref"]:
            print("Missing reference for {} in config file".format(assay))
            exit()
        # Make sure that specified reference exists
        if not os.path.exists(config["ref"][assay]):
            print("Reference not found: {}".format(config["ref"][assay]))
            exit()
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

# Make sure captures are unique per pool
def check_unique_captures():
    if not config['params']['extras']['aggr']:
        # Not using aggr so no pools
        return True
    else:
        for pool in captures['pool'].unique():
            capture_subset=captures.loc[captures['pool'] == pool]
            return capture_subset['capture'].is_unique

def _capture_lanes(capture):
    """The set of lane IDs captures.csv gives a capture (`;`-separated); empty if none."""
    value = captures.loc[capture, "lanes"]
    if pd.isna(value):
        return set()
    return {lane.strip() for lane in str(value).split(";") if lane.strip()}


# If swapped-drops is enabled, captures.csv must say each capture's index type and which
# lanes the captures to be cleaned were sequenced on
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
    no_lanes = [c for c in cleaned if not _capture_lanes(c)]
    if no_lanes:
        print(f"Captures to be cleaned by swapped-drops have no lanes in captures.csv: {no_lanes}")
        return False
    unknown = [c for c, t in zip(captures.index, index_types) if t in ('', 'unknown')]
    if unknown:
        print(f"Note: captures with no index_type (treated as 'unknown'): {unknown}")
    print(f"swapped-drops will clean {len(cleaned)} of {len(captures)} captures "
          f"(index types {listed})")
    return True

def preflight_check():
    preflight_checks = [
        check_assays,
        check_refs,
        check_captures,
        check_pool_column,
        check_unique_captures,
        check_swapped_drops_columns
    ]
    for check in preflight_checks:
        if not check():
            # Raise an exception immediately if a check fails.
            raise RuntimeError(f"Preflight check: failed {check.__name__}")
        else:
            print(f"Preflight check passed: {check.__name__}")
    print("All preflight checks passed!")
    return True


