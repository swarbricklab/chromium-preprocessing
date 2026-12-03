"""Tests of swappedDrops' removal in the index-hopping tables (qc_index_hopping.py).

DropletUtils' swappedDrops keeps a molecule that several libraries hold in the library that gives it
the most reads, when those reads are at least min.frac of the reads summed over every library that
holds it, and removes it from every other library. From one capture's side it removes three groups:
a mate gives more reads, a mate ties, or the capture leads with under min.frac of the summed reads.

Capture X, on one lane with Y and Z, holds in one barcode (reads in X, Y, Z):
  m1  4, 1, -   kept at 0.8: 4 of 5 reads is exactly 0.8, and the test is "at least"
  m2  2, 1, -   removed: X leads, so the more-reads rule alone keeps it, but 2 of 3 is under 0.8
  m3  4, 1, 1   removed: 4 of 6 over three libraries; each pair alone (4 of 5) keeps it
  m4  3, 3, -   removed: a tie
  m5  1, -, 5   removed: Z gives more reads
  m6  7, -, -   kept: no other library holds it, so it is never counted
A second barcode holds molecules of Y only, which X's tables never count. A brute-force copy of
find_swapped.cpp's loop checks the tables on random reads over three libraries, at several min.frac.

Run with pytest, or as a script: `python .tests/unit/test_qc_index_hopping_swapped_drops.py`.
Needs h5py, numpy and pandas.
"""

import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "workflow", "scripts")))
sys.path.insert(0, HERE)

import check_qc_tables  # noqa: E402
import qc_index_hopping as hopping  # noqa: E402
import qc_lane_mates  # noqa: E402
from qc_io import write_table  # noqa: E402
from test_qc_index_hopping import (  # noqa: E402
    BC1,
    BC2,
    GENES,
    raises,
    read,
    umi,
    web_summary,
    write_cells,
    write_molecules,
)

X = {
    BC1: [
        ("ENSG0", umi("AAAC"), 4),  # m1
        ("ENSG1", umi("AAAG"), 2),  # m2
        ("ENSG2", umi("AAAT"), 4),  # m3
        ("ENSG3", umi("AACA"), 3),  # m4
        ("ENSG0", umi("AACC"), 1),  # m5
        ("ENSG1", umi("AACG"), 7),  # m6
    ],
}
Y = {
    BC1: [
        ("ENSG0", umi("AAAC"), 1),
        ("ENSG1", umi("AAAG"), 1),
        ("ENSG2", umi("AAAT"), 1),
        ("ENSG3", umi("AACA"), 3),
    ],
    BC2: [("ENSG0", umi("CCCC"), 2)],
}
Z = {BC1: [("ENSG2", umi("AAAT"), 1), ("ENSG0", umi("AACC"), 5)]}


def make_run(tmp, data):
    """Captures of data ({capture: molecules}) on one flow-cell lane, each read with one index,
    with BC1 a Cell Ranger cell. Returns a function that runs the join for one capture and returns
    its three tables."""
    files, webs, cells, groups = {}, {}, {}, []
    for cap, molecules in data.items():
        files[cap] = os.path.join(tmp, f"{cap}.molecule_info.h5")
        write_molecules(files[cap], molecules)
        webs[cap] = os.path.join(tmp, f"{cap}.html")
        web_summary(webs[cap], i2=False)
        cells[cap] = os.path.join(tmp, f"{cap}.cells.tsv")
        write_cells(cells[cap], [b for b in (BC1,) if b in molecules])
        groups.append(
            dict(
                capture_id=cap,
                flowcell_id="FC1",
                lane="1",
                library_type="Gene Expression",
                read_group_header_status="assessed",
            )
        )
    lane_mates = os.path.join(tmp, "lane_mates.preprocessing.tsv")
    table = qc_lane_mates.lane_mates(pd.DataFrame(groups))
    write_table(table, lane_mates, "lane_mates.preprocessing")

    def run(cap, min_frac=0.8, chunk=1 << 24, tag=""):
        out = os.path.join(tmp, f"out_{cap}_{min_frac}_{chunk}{tag}")
        os.makedirs(out, exist_ok=True)
        names = (hopping.TABLE_DROPLETS, hopping.TABLE_CAPTURE, hopping.TABLE_PAIRS)
        paths = [os.path.join(out, f"{t}.tsv") for t in names]
        paths[0] += ".gz"
        hopping.main(
            capture_id=cap,
            mode="count",
            setting="all",
            create_bam=True,
            umi_floor=1,
            web_summary=webs[cap],
            lane_mates_path=lane_mates,
            run_captures=list(data),
            molecule_files=[files[c] for c in data],
            cell_barcodes=cells[cap],
            out_droplets=paths[0],
            out_capture=paths[1],
            out_pairs=paths[2],
            chunk_molecules=chunk,
            min_frac=min_frac,
        )
        assert check_qc_tables.check_files(paths) == 0
        return [read(p) for p in paths]

    return run


def ints(row, *columns):
    return tuple(int(row[c]) for c in columns)


GROUPS = (
    "n_molecules_mate_more_reads",
    "n_molecules_mate_equal_reads",
    "n_molecules_mate_fewer_reads_under_min_frac",
    "n_molecules_swapped_drops_removed",
)


def test_under_min_frac():
    under = hopping.under_min_frac
    # 4 to 1 kept (exactly 0.8), 2 to 1 removed, 4 to 1 to 1 removed, a tie removed.
    assert under([4, 2, 4, 3], [1, 1, 2, 3], 0.8).tolist() == [False, True, True, True]
    # At 1.0 only a library that holds every read keeps the molecule.
    assert under([4, 7, 1], [1, 0, 0], 1.0).tolist() == [True, False, False]
    # No read at all is never at least min_frac, as 0 / 0 in find_swapped.cpp.
    assert under([0], [0], 0.8).tolist() == [True]


def test_min_frac_bounds():
    assert hopping.check_min_frac(1) == 1.0
    assert hopping.check_min_frac("0.8") == 0.8
    for value in (0.5, 0.3, 1.01):
        raises(lambda: hopping.check_min_frac(value), "above 0.5 and at most 1")


def test_the_three_groups_and_their_sum():
    with tempfile.TemporaryDirectory() as tmp:
        run = make_run(tmp, {"X": X, "Y": Y, "Z": Z})
        droplets, capture, pairs = run("X")
        assert list(droplets["barcode"]) == [f"{BC1}-1"]
        row = droplets.iloc[0]
        # m5 a mate more, m4 a tie, m2 and m3 led under 0.8; m1 and m6 kept.
        assert ints(row, *GROUPS) == (1, 1, 2, 4)
        assert ints(row, "n_molecules_assessed", "n_molecules_shared") == (6, 5)
        assert int(row["n_molecules_mate_fewer_reads"]) == 3  # m1, m2, m3: the leading side

        cap = capture.iloc[0]
        assert cap["index_hopping_min_frac"] == "0.8"
        for suffix in ("all", "cells"):
            more, equal, under, removed = ints(cap, *(f"{c}_{suffix}" for c in GROUPS))
            assert (more, equal, under, removed) == (1, 1, 2, 4)
            assert cap[f"share_molecules_swapped_drops_removed_{suffix}"] == "0.666667"
        # No uncalled barcode under 100 UMIs: zero molecules, an empty share.
        assert int(cap["n_molecules_swapped_drops_removed_lowcount"]) == 0
        assert cap["share_molecules_swapped_drops_removed_lowcount"] == ""

        # Each pair alone: m3 is 4 of 5 with either mate, so neither pair removes it.
        by_mate = {r["mate_capture_id"]: r for _, r in pairs.iterrows()}
        pair_columns = (
            "n_molecules_mate_more_reads_pair",
            "n_molecules_equal_reads_pair",
            "n_molecules_capture_more_reads_under_min_frac_pair",
            "n_molecules_swapped_drops_removed_pair",
        )
        assert ints(by_mate["Y"], *pair_columns) == (0, 1, 1, 2)  # m4 tied, m2 led under
        assert ints(by_mate["Z"], *pair_columns) == (1, 0, 0, 1)  # m5


def test_min_frac_changes_only_the_led_group():
    with tempfile.TemporaryDirectory() as tmp:
        run = make_run(tmp, {"X": X, "Y": Y, "Z": Z})
        # At 1.0, m1 (4 of 5) is removed too; m6, alone, is still kept.
        row = run("X", min_frac=1.0)[0].iloc[0]
        assert ints(row, *GROUPS) == (1, 1, 3, 5)
        # At 0.6, m2 and m3 (2 of 3, 4 of 6) are kept; the mate-more and the tie are not.
        droplets, capture, _ = run("X", min_frac=0.6)
        assert ints(droplets.iloc[0], *GROUPS) == (1, 1, 0, 2)
        assert capture.iloc[0]["index_hopping_min_frac"] == "0.6"


def test_capture_not_assessed_leaves_the_counts_empty():
    with tempfile.TemporaryDirectory() as tmp:
        run = make_run(tmp, {"X": X})  # no lane mate
        droplets, capture, pairs = run("X")
        cap = capture.iloc[0]
        assert cap["index_hopping_status"] == "no_eligible_mate"
        assert cap["index_hopping_min_frac"] == "0.8"
        assert cap["n_molecules_swapped_drops_removed_all"] == ""
        assert len(droplets) == 0 and len(pairs) == 0


def swapped_drops_reference(libraries, min_frac):
    """find_swapped.cpp's loop, written out: for each (barcode, gene, UMI) held by any library, the
    library with the most reads keeps it when double(max) / total >= min_frac. Returns, per library,
    {barcode: molecules removed}."""
    combos = {}
    for lib, molecules in libraries.items():
        for barcode, rows in molecules.items():
            for gene, u, reads in rows:
                combos.setdefault((barcode, gene, u), []).append((lib, reads))
    removed = {lib: {} for lib in libraries}
    for (barcode, _, _), held in combos.items():
        best_lib, best = held[0]
        total = 0
        for lib, reads in held:
            total += reads
            if reads > best:
                best_lib, best = lib, reads
        keeper = best_lib if best / total >= min_frac else None
        for lib, _ in held:
            if lib != keeper:
                removed[lib][barcode] = removed[lib].get(barcode, 0) + 1
    return removed


def random_libraries(seed):
    """Three libraries over 12 barcodes, 4 genes and 16 UMIs: each library holds each possible
    molecule with probability one third, with 1 to 6 reads, so every split occurs."""
    rng = np.random.RandomState(seed)
    barcodes = sorted("".join(rng.choice(list("ACGT"), 16)) for _ in range(12))
    umis = [umi(a + b + "AC") for a in "ACGT" for b in "ACGT"]
    libraries = {}
    for lib in ("P", "Q", "R"):
        molecules = {}
        for barcode in barcodes:
            rows = [
                (gene, u, int(rng.randint(1, 7)))
                for gene in GENES
                for u in umis
                if rng.rand() < 1 / 3
            ]
            if rows:
                molecules[barcode] = rows
        libraries[lib] = molecules
    return libraries


def test_tables_equal_a_copy_of_the_tool_on_random_reads():
    with tempfile.TemporaryDirectory() as tmp:
        libraries = random_libraries(7)
        run = make_run(tmp, libraries)
        checked = 0
        for min_frac in (0.51, 0.6, 0.8, 1.0):
            expected = swapped_drops_reference(libraries, min_frac)
            for cap in libraries:
                # chunk=50 splits the capture's molecules into several chunks.
                droplets, capture, pairs = run(cap, min_frac=min_frac, chunk=50)
                got = dict(
                    zip(
                        (b.rsplit("-", 1)[0] for b in droplets["barcode"]),
                        droplets["n_molecules_swapped_drops_removed"].astype(int),
                    )
                )
                want = {b: n for b, n in expected[cap].items()}
                # A barcode without a row has no shared molecule and so no removal.
                assert {b: n for b, n in got.items() if n} == want, (cap, min_frac)
                parts = droplets[list(GROUPS[:3])].astype(int).sum(axis=1)
                assert (parts == droplets[GROUPS[3]].astype(int)).all()
                total = int(capture.iloc[0]["n_molecules_swapped_drops_removed_all"])
                assert total == sum(want.values())
                # Each pair row equals the tool given the two libraries alone.
                for _, pair in pairs.iterrows():
                    mate = pair["mate_capture_id"]
                    alone = swapped_drops_reference(
                        {cap: libraries[cap], mate: libraries[mate]}, min_frac
                    )
                    assert int(pair["n_molecules_swapped_drops_removed_pair"]) == sum(
                        alone[cap].values()
                    ), (cap, mate, min_frac)
                checked += 1
        assert checked == 12


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
