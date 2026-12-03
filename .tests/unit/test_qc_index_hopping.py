"""Tests of the index-hopping tables (workflow/scripts/qc_index_hopping.py).

Each test writes small molecule files with h5py, a web summary holding only the diagnostics block,
a cell list and a lane-mate table. Four captures: A (single index), B and C (dual index) on one
flow-cell lane, and D (single index) alone on another. Barcodes are 16 bases, UMIs 4 bases.

  - A copy: A holds a molecule with 1 read that B holds with 7.
  - A tie: A and C give a molecule 2 reads each.
  - A chance repeat: B holds one of A's genes and UMIs under other barcodes, which must not count.
  - A barcode held by three captures, with a tie between two candidate sources.
  - A capture with no mate (D), and the settings off and single-index.
  - The reversed-UMI null, with a palindromic UMI left out of it.
  - Files that break the order the join needs: unsorted barcodes, molecules out of barcode order
    within a read and across two reads, a molecule listed twice, two GEM groups.

Run with pytest, or as a script: `python .tests/unit/test_qc_index_hopping.py`. Needs h5py,
numpy and pandas.
"""

import json
import os
import sys
import tempfile

import h5py
import numpy as np
import pandas as pd

SCRIPTS = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts"
)
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import qc_index_hopping as copies  # noqa: E402
import qc_lane_mates  # noqa: E402
from qc_io import write_table  # noqa: E402

GENES = ["ENSG0", "ENSG1", "ENSG2", "ENSG3"]
BC1, BC2, BC3, BC4 = (base * 16 for base in "ACGT")
BC5 = "AC" * 8
UMI_LENGTH = 4


def umi(text):
    """A UMI written as bases, 2-bit encoded with A=0, C=1, G=2, T=3, first base highest."""
    value = 0
    for base in text:
        value = value * 4 + "ACGT".index(base)
    return value


def write_h5(path, barcodes, rows, umi_length=UMI_LENGTH, gem_groups=None):
    """A molecule file with the barcode list and molecule rows (barcode index, gene index, UMI,
    reads) exactly as given, in that order."""
    arr = np.array(rows, dtype=np.int64).reshape(-1, 4)
    groups = np.ones(len(arr), dtype=np.uint16) if gem_groups is None else np.array(gem_groups)
    with h5py.File(path, "w") as h:
        h.create_dataset("barcodes", data=np.array(barcodes, dtype="S43"))
        h.create_dataset("barcode_idx", data=arr[:, 0].astype(np.uint64))
        h.create_dataset("feature_idx", data=arr[:, 1].astype(np.uint32))
        h.create_dataset("umi", data=arr[:, 2].astype(np.uint32))
        h.create_dataset("count", data=arr[:, 3].astype(np.uint32))
        h.create_dataset("gem_group", data=groups.astype(np.uint16))
        h.create_dataset("library_idx", data=np.zeros(len(arr), dtype=np.uint16))
        h.create_dataset("umi_type", data=np.ones(len(arr), dtype=np.uint32))
        h.create_dataset("features/id", data=np.array(GENES, dtype="S15"))
        types = np.array(["Gene Expression"] * len(GENES), dtype="S15")
        h.create_dataset("features/feature_type", data=types)
        metrics = json.dumps({"chemistry_umi": [{"length": umi_length}]})
        h.create_dataset("metrics_json", data=metrics)


def write_molecules(path, molecules, umi_length=UMI_LENGTH):
    """molecules: {barcode: [(gene, umi, reads), ...]}; written sorted and grouped by barcode, as
    Cell Ranger writes them."""
    barcodes = sorted(molecules)
    rows = sorted(
        (b, GENES.index(gene), u, reads)
        for b, bc in enumerate(barcodes)
        for gene, u, reads in molecules[bc]
    )
    write_h5(path, barcodes, rows, umi_length=umi_length)


def web_summary(path, i2, multi=False):
    diagnostics = {"i1_bases_with_q30_frac": 0.95, "i2_bases_with_q30_frac": 0.93 if i2 else None}
    data = {"diagnostics": diagnostics} if multi else {"summary": {"diagnostics": diagnostics}}
    with open(path, "w") as handle:
        handle.write(f"<html><script>const data = {json.dumps(data)};\n</script></html>\n")


def write_cells(path, barcodes):
    with open(path, "w") as handle:
        handle.write("".join(f"{b}-1\n" for b in barcodes))


# In A, BC1:
#   ENSG0 ACGT, 1 read: B holds it with 7, a copy.
#   ENSG1 CCGA, 2 reads: C holds it with 2, a tie.
#   ENSG2 AACC, 1 read: B and C each hold it with 3, two candidate sources.
#   ENSG3 GTCA, 5 reads: B holds it with 1, so A has more.
# In A, BC2:
#   ENSG0 ACGT: B holds this gene and UMI under BC1 and BC3, not BC2, so it is not shared.
#   ENSG1 TTGG: B holds the reversal GGTT under BC2, a match of the null.
#   ENSG2 ACCA: B holds this palindrome with 3 reads, a copy left out of the null.
# In A, BC4: one molecule, shared with C, under a floor of 2. BC5 shares nothing.
A = {
    BC1: [
        ("ENSG0", umi("ACGT"), 1),
        ("ENSG1", umi("CCGA"), 2),
        ("ENSG2", umi("AACC"), 1),
        ("ENSG3", umi("GTCA"), 5),
    ],
    BC2: [("ENSG0", umi("ACGT"), 1), ("ENSG1", umi("TTGG"), 4), ("ENSG2", umi("ACCA"), 2)],
    BC4: [("ENSG0", umi("CATG"), 1)],
    BC5: [("ENSG3", umi("GGGG"), 3), ("ENSG2", umi("CCCC"), 1), ("ENSG1", umi("AAAA"), 1)],
}
B = {
    BC1: [("ENSG0", umi("ACGT"), 7), ("ENSG2", umi("AACC"), 3), ("ENSG3", umi("GTCA"), 1)],
    BC2: [("ENSG1", umi("GGTT"), 9), ("ENSG2", umi("ACCA"), 3)],
    BC3: [("ENSG0", umi("ACGT"), 6)],
}
C = {
    BC1: [("ENSG1", umi("CCGA"), 2), ("ENSG2", umi("AACC"), 3)],
    BC4: [("ENSG0", umi("CATG"), 4)],
}
D = {BC1: [("ENSG0", umi("ACGT"), 9)]}


class Run:
    """Four captures in a temporary folder. A capture's cells are BC1 and BC5 where it has them."""

    def __init__(self, tmp, captures=("A", "B", "C", "D"), mate_umi_length=None):
        self.tmp = tmp
        data = {"A": A, "B": B, "C": C, "D": D}
        index = {"A": False, "B": True, "C": True, "D": False}
        lanes = {"A": ("FC1", "1"), "B": ("FC1", "1"), "C": ("FC1", "1"), "D": ("FC2", "1")}
        self.captures = list(captures)
        self.molecules, self.web, self.cells = {}, {}, {}
        groups = []
        for cap in self.captures:
            self.molecules[cap] = os.path.join(tmp, f"{cap}.molecule_info.h5")
            length = mate_umi_length if (mate_umi_length and cap != "A") else UMI_LENGTH
            write_molecules(self.molecules[cap], data[cap], umi_length=length)
            self.web[cap] = os.path.join(tmp, f"{cap}.html")
            web_summary(self.web[cap], index[cap])
            self.cells[cap] = os.path.join(tmp, f"{cap}.cells.tsv")
            write_cells(self.cells[cap], [b for b in (BC1, BC5) if b in data[cap]])
            flowcell, lane = lanes[cap]
            groups.append(
                dict(
                    capture_id=cap,
                    flowcell_id=flowcell,
                    lane=lane,
                    library_type="Gene Expression",
                    read_group_header_status="assessed",
                )
            )
        self.lane_mates = os.path.join(tmp, "lane_mates.preprocessing.tsv")
        table = qc_lane_mates.lane_mates(pd.DataFrame(groups))
        write_table(table, self.lane_mates, "lane_mates.preprocessing")

    def capture(self, cap, setting="single-index", create_bam=True, umi_floor=2, chunk=1 << 24,
                tag=""):
        out = os.path.join(self.tmp, f"out{tag}", cap)
        os.makedirs(out, exist_ok=True)
        names = (copies.TABLE_DROPLETS, copies.TABLE_CAPTURE, copies.TABLE_PAIRS)
        paths = [os.path.join(out, f"{t}.tsv") for t in names]
        paths[0] += ".gz"
        copies.main(
            capture_id=cap,
            mode="count",
            setting=setting,
            create_bam=create_bam,
            umi_floor=umi_floor,
            web_summary=self.web[cap],
            lane_mates_path=self.lane_mates,
            run_captures=self.captures,
            molecule_files=[self.molecules[c] for c in self.captures],
            cell_barcodes=self.cells[cap],
            out_droplets=paths[0],
            out_capture=paths[1],
            out_pairs=paths[2],
            chunk_molecules=chunk,
        )
        assert check_qc_tables.check_files(paths) == 0
        return [read(p) for p in paths], paths


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def values(row, *columns):
    return tuple(row[c] for c in columns)


def raises(function, words):
    try:
        function()
    except ValueError as err:
        assert words in str(err), err
        return
    raise AssertionError(f"no error with {words!r}")


def test_index_type():
    def page(data):
        return f"const data = {json.dumps(data)};"

    both = {"i1_bases_with_q30_frac": 0.9, "i2_bases_with_q30_frac": 0.8}
    one = {"i1_bases_with_q30_frac": 0.9, "i2_bases_with_q30_frac": None}
    count_single = page({"summary": {"diagnostics": {"i1_bases_with_q30_frac": 0.9}}})
    count_dual = page({"summary": {"diagnostics": both}})
    assert copies.index_type(count_dual, "count") == ("dual", "assessed")
    assert copies.index_type(count_single, "count") == ("single", "assessed")
    assert copies.index_type(page({"diagnostics": both}), "multi") == ("", "precondition_not_met")
    assert copies.index_type(page({"diagnostics": one}), "multi") == ("single", "assessed")
    missing = ("", "unavailable_in_source_run")
    assert copies.index_type("<html>no data</html>", "count") == missing
    assert copies.index_type('const data = {"summary": {}};', "count") == missing


def test_reverse_umi():
    codes = np.array([umi("ACGT"), umi("AACC"), umi("ACCA")], dtype=np.uint64)
    assert copies.reverse_umi(codes, 4).tolist() == [umi("TGCA"), umi("CCAA"), umi("ACCA")]


def test_single_index_capture_with_two_mates():
    with tempfile.TemporaryDirectory() as tmp:
        run = Run(tmp)
        (droplets, capture, pairs), _ = run.capture("A")
        row = capture.iloc[0]
        assert values(row, "index_hopping_status", "index_type") == ("assessed", "single")
        assert values(row, "n_mates_in_run", "n_mates_assessed") == ("2", "2")
        assert list(zip(pairs["mate_capture_id"], pairs["pair_join_status"])) == [
            ("B", "assessed"),
            ("C", "assessed"),
        ]
        d = droplets.set_index("barcode")
        # BC4 has one molecule, under the floor of 2, and BC5 shares none.
        assert list(d.index) == [f"{BC1}-1", f"{BC2}-1"]
        bc1 = d.loc[f"{BC1}-1"]
        counts = ("n_molecules_assessed", "n_molecules_shared", "n_molecules_mate_more_reads",
                  "n_molecules_mate_equal_reads", "n_molecules_mate_fewer_reads")
        assert values(bc1, *counts) == ("4", "4", "2", "1", "1")
        assert bc1["share_molecules_mate_more_reads"] == "0.5"
        assert bc1["n_candidate_sources"] == "2"
        lead = ("leading_candidate_capture_id", "n_molecules_leading_candidate",
                "leading_candidate_status")
        assert values(bc1, *lead) == ("B", "2", "unique")
        # BC2: only the palindrome copy is shared; ACGT sits under other barcodes in B.
        bc2 = d.loc[f"{BC2}-1"]
        assert values(bc2, "n_molecules_shared", "n_molecules_mate_more_reads") == ("1", "1")
        assert bc2["leading_candidate_capture_id"] == "B"
        assert row["n_barcodes_shared_all"] == "3"
        totals = ("n_molecules_all", "n_molecules_shared_all", "n_molecules_mate_more_reads_all",
                  "n_molecules_mate_equal_reads_all")
        assert values(row, *totals) == ("11", "6", "4", "1")
        # The null: B's GGTT reversed is TTGG, which A holds under BC2; B's ACCA is a palindrome
        # and stays out of the null; no reversal of C matches.
        assert row["n_molecules_shared_null_all"] == "1"
        # Cells are BC1 and BC5: 7 molecules, 4 shared, 2 with more reads in a mate.
        cells = ("n_barcodes_cells", "n_molecules_cells", "n_molecules_shared_cells",
                 "n_molecules_mate_more_reads_cells", "n_barcodes_half_mate_more_reads_cells")
        assert values(row, *cells) == ("2", "7", "4", "2", "1")
        # Low count (2 to 99 UMIs, not called): BC2 only.
        low = ("n_barcodes_lowcount", "n_molecules_lowcount",
               "n_molecules_mate_more_reads_lowcount")
        assert values(row, *low) == ("1", "3", "1")
        p = pairs.set_index("mate_capture_id")
        b = ("n_molecules_shared_pair", "n_molecules_mate_more_reads_pair",
             "n_molecules_capture_more_reads_pair", "n_molecules_shared_null_pair")
        assert values(p.loc["B"], *b) == ("4", "3", "1", "1")
        c = ("n_molecules_shared_pair", "n_molecules_equal_reads_pair",
             "n_molecules_mate_more_reads_pair")
        assert values(p.loc["C"], *c) == ("3", "1", "2")
        mate_molecules = (p.loc["B", "n_molecules_mate_pair"], p.loc["C", "n_molecules_mate_pair"])
        assert mate_molecules == ("6", "3")
        assert (p.loc["B", "n_barcodes_led_pair"], p.loc["C", "n_barcodes_led_pair"]) == ("2", "1")
        assert p.loc["B", "n_cells_half_mate_more_reads_led_pair"] == "1"


def test_no_cell_called():
    """Cell Ranger called no cell in A: the join still runs, the cell counts are 0 and the shares
    over cells are empty, and every table is written and checked."""
    with tempfile.TemporaryDirectory() as tmp:
        run = Run(tmp)
        write_cells(run.cells["A"], [])
        (droplets, capture, pairs), _ = run.capture("A")
        row = capture.iloc[0]
        assert row["index_hopping_status"] == "assessed"
        assert values(row, "n_barcodes_cells", "n_molecules_cells", "n_molecules_shared_cells") == ("0", "0", "0")
        assert row["n_molecules_shared_all"] == "6" and len(droplets) == 2 and len(pairs) == 2


def test_tie_between_candidates_and_chunks():
    with tempfile.TemporaryDirectory() as tmp:
        run = Run(tmp)
        # C holds BC1's AACC with 3 reads, as B does; without B's ACGT copy the two tie.
        b = {k: list(v) for k, v in B.items()}
        b[BC1] = [m for m in b[BC1] if m[0] != "ENSG0"]
        write_molecules(run.molecules["B"], b)
        (droplets, _, _), paths_one = run.capture("A", setting="all", umi_floor=1)
        bc1 = droplets.set_index("barcode").loc[f"{BC1}-1"]
        lead = ("leading_candidate_capture_id", "n_molecules_leading_candidate",
                "leading_candidate_status")
        assert values(bc1, *lead) == ("B", "1", "tied")
        # The same tables when the files are read one or two molecules at a time.
        for chunk in (1, 2):
            tag = f"_chunk{chunk}"
            _, paths_chunk = run.capture("A", setting="all", umi_floor=1, chunk=chunk, tag=tag)
            for x, y in zip(paths_one, paths_chunk):
                assert open(x, "rb").read() == open(y, "rb").read(), (x, chunk)


def test_settings_and_statuses():
    with tempfile.TemporaryDirectory() as tmp:
        run = Run(tmp)
        expected = {
            ("A", "off"): "not_assessed",
            ("B", "single-index"): "not_assessed",
            ("B", "all"): "assessed",
            ("D", "single-index"): "no_eligible_mate",
            ("D", "all"): "no_eligible_mate",
        }
        for (cap, setting), status in expected.items():
            (droplets, capture, pairs), _ = run.capture(cap, setting=setting, tag=f"_{setting}")
            row = capture.iloc[0]
            assert row["index_hopping_status"] == status, (cap, setting, row["index_hopping_status"])
            assert row["index_hopping_setting"] == setting
            if status != "assessed":
                assert len(droplets) == 0 and len(pairs) == 0
                assert row["n_mates_assessed"] == "" and row["n_molecules_all"] == ""
        # B joined under 'all'. Its BC1 molecule ACGT has 7 reads and A holds it with 1, so in B
        # it is shared with fewer reads in the mate, not a copy; AACC ties with C (3 reads); GTCA
        # has 1 read and A holds it with 5, a copy.
        (droplets, capture, _), _ = run.capture("B", setting="all", tag="_b")
        assert capture.iloc[0]["index_type"] == "dual"
        bc1 = droplets.set_index("barcode").loc[f"{BC1}-1"]
        counts = ("n_molecules_assessed", "n_molecules_shared", "n_molecules_mate_more_reads",
                  "n_molecules_mate_equal_reads", "n_molecules_mate_fewer_reads")
        assert values(bc1, *counts) == ("3", "3", "1", "1", "1")
        # Without BAMs no lane is known.
        (_, capture, _), _ = run.capture("A", create_bam=False, tag="_nobam")
        row = capture.iloc[0]
        assert values(row, "index_hopping_status", "mate_lanes_status") == ("bam_not_produced",) * 2
        assert row["n_mates_in_run"] == ""


def test_mate_withheld_and_capture_alone():
    with tempfile.TemporaryDirectory() as tmp:
        for name in ("full", "less", "alone"):
            os.makedirs(os.path.join(tmp, name))
        (_, cap_full, pairs_full), _ = Run(os.path.join(tmp, "full")).capture("A")
        less = Run(os.path.join(tmp, "less"), captures=("A", "B", "D"))
        (_, cap_less, pairs_less), _ = less.capture("A")
        alone = Run(os.path.join(tmp, "alone"), captures=("A",))
        (droplets, cap_alone, pairs_alone), _ = alone.capture("A")
        assert list(pairs_full["mate_capture_id"]) == ["B", "C"]
        assert list(pairs_less["mate_capture_id"]) == ["B"]
        assert values(cap_less.iloc[0], "n_mates_in_run", "n_mates_assessed") == ("1", "1")
        shared = "n_molecules_shared_all"
        assert int(cap_less.iloc[0][shared]) < int(cap_full.iloc[0][shared])
        row = cap_alone.iloc[0]
        assert values(row, "index_hopping_status", "n_mates_in_run") == ("no_eligible_mate", "0")
        assert len(droplets) == 0 and len(pairs_alone) == 0


def test_mate_with_another_umi_length():
    with tempfile.TemporaryDirectory() as tmp:
        run = Run(tmp, captures=("A", "B"), mate_umi_length=5)
        (droplets, capture, pairs), _ = run.capture("A")
        assert capture.iloc[0]["index_hopping_status"] == "no_eligible_mate"
        assert list(pairs["pair_join_status"]) == ["precondition_not_met"]
        assert pairs.iloc[0]["n_molecules_shared_pair"] == ""
        assert len(droplets) == 0


def test_pair_rows_in_both_directions():
    with tempfile.TemporaryDirectory() as tmp:
        run = Run(tmp)
        pairs = {}
        for cap in ("A", "B"):
            (_, _, rows), _ = run.capture(cap, setting="all", tag="_both")
            pairs[cap] = rows.set_index("mate_capture_id")
        ab, ba = pairs["A"].loc["B"], pairs["B"].loc["A"]
        # The shared molecules of a pair are the same from both sides; who gives more reads swaps.
        assert ab["n_molecules_shared_pair"] == ba["n_molecules_shared_pair"]
        assert ab["n_molecules_mate_more_reads_pair"] == ba["n_molecules_capture_more_reads_pair"]
        assert ab["n_molecules_equal_reads_pair"] == ba["n_molecules_equal_reads_pair"]
        assert ab["n_molecules_mate_pair"] == ba["n_molecules_capture_pair"]


def test_files_the_join_cannot_read():
    with tempfile.TemporaryDirectory() as tmp:
        def path(name):
            return os.path.join(tmp, f"{name}.molecule_info.h5")

        # Barcodes not in sorted order.
        write_h5(path("unsorted"), [BC2, BC1], [(0, 0, 1, 1), (1, 0, 1, 1)])
        raises(lambda: copies.MoleculeFile(path("unsorted")), "not in sorted order")

        # Molecules out of barcode order within one read.
        write_h5(path("within"), [BC1, BC2], [(1, 0, 1, 1), (0, 0, 1, 1)])
        raises(lambda: copies.MoleculeFile(path("within")).read(0, 2), "not grouped by barcode")

        # Out of order only across two consecutive reads: each read alone is in order.
        rows = [(0, 0, 1, 1), (1, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 1)]
        write_h5(path("across"), [BC1, BC2], rows)
        f = copies.MoleculeFile(path("across"))
        f.read(0, 2)
        raises(lambda: f.read(2, 4), "not grouped by barcode")
        f.close()

        # Two GEM groups.
        write_h5(path("groups"), [BC1, BC2], [(0, 0, 1, 1), (1, 0, 1, 1)], gem_groups=[1, 2])
        raises(lambda: copies.MoleculeFile(path("groups")).read(0, 2), "more than one GEM group")

        # Through the join: a capture whose molecule is listed twice, a mate with two GEM groups,
        # and a mate whose order breaks between two reads of one molecule each.
        cases = (
            ("A", [BC1], [(0, 0, 1, 1), (0, 0, 1, 1)], None, "listed twice"),
            ("B", [BC1, BC2], [(0, 0, 1, 7), (1, 1, 1, 7)], [1, 2], "more than one GEM group"),
            ("B", [BC1, BC2], [(1, 0, 1, 7), (0, 0, 1, 7)], None, "not grouped by barcode"),
        )
        for i, (cap, barcodes, rows, groups, words) in enumerate(cases):
            folder = os.path.join(tmp, f"join{i}")
            os.makedirs(folder)
            run = Run(folder, captures=("A", "B"))
            write_h5(run.molecules[cap], barcodes, rows, gem_groups=groups)
            raises(lambda: run.capture("A", chunk=1), words)

if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
