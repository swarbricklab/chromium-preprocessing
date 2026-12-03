"""Write lane_mates.preprocessing.tsv: which of this run's captures shared each flow-cell lane.

Reads every capture's read_groups.preprocessing.tsv and writes one row per capture, flow cell, lane
and library type, with the number of the capture's read groups there and the number of other
captures of this run on the same lane: of the same library type, and of any library type. Read
groups without a flow cell, lane or library type (read_group_header_status other than assessed)
have no row, and neither has a capture without a BAM.

The table sees only the captures of this run. A library of another project, or a capture processed
in another output folder, that shared the lane is invisible, so n_lane_mates is a lower bound on the
libraries a lane held.

A later step finds a capture's lane mates by grouping the rows on (flowcell_id, lane,
library_type): every other capture_id in the capture's groups is a mate.
"""

import logging

import pandas as pd

from qc_io import STATUS_ASSESSED, write_table

TABLE = "lane_mates.preprocessing"
LANE = ["flowcell_id", "lane"]


def lane_mates(read_groups):
    """The lane_mates table from the read-group rows of every capture (a DataFrame of text)."""
    groups = read_groups[read_groups["read_group_header_status"] == STATUS_ASSESSED]
    key = ["capture_id", "flowcell_id", "lane", "library_type"]
    table = groups.groupby(key, sort=True).size().rename("n_read_groups_on_lane").reset_index()
    same_type = table.groupby(LANE + ["library_type"])["capture_id"].transform("nunique")
    any_type = (
        table[["capture_id"] + LANE]
        .drop_duplicates()
        .groupby(LANE)["capture_id"]
        .nunique()
        .rename("n_captures_any")
    )
    table = table.join(any_type, on=LANE)
    table["n_lane_mates"] = (same_type - 1).astype("int64")
    table["n_lane_mates_any_library_type"] = (table.pop("n_captures_any") - 1).astype("int64")
    table["n_read_groups_on_lane"] = table["n_read_groups_on_lane"].astype("int64")
    return table[key + ["n_read_groups_on_lane", "n_lane_mates", "n_lane_mates_any_library_type"]]


def read_read_groups(paths):
    """Every capture's read-group table, as text with empty strings kept."""
    frames = [pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False) for p in paths]
    return pd.concat(frames, ignore_index=True)


def main(read_group_paths, output):
    read_groups = read_read_groups(read_group_paths)
    table = lane_mates(read_groups)
    n_rows = write_table(table, output, TABLE)
    shared = table[table["n_lane_mates"] > 0]
    logging.info(
        "%d read-group tables, %d captures with read groups, %d rows written to %s; "
        "%d rows of %d captures share a lane with a capture of this run of the same library type",
        len(read_group_paths),
        read_groups["capture_id"].nunique(),
        n_rows,
        output,
        len(shared),
        shared["capture_id"].nunique(),
    )
    return table


if "snakemake" in globals():
    logging.basicConfig(
        filename=str(snakemake.log[0]),
        level=logging.INFO,
        format="%(levelname)s %(message)s",
    )
    main(read_group_paths=list(snakemake.input.read_groups), output=snakemake.output.table)
