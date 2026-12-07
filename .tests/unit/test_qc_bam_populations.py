"""Tests of the barcode populations of the BAM pass (workflow/scripts/qc_bam_populations.py) and of the
population tables of the read classes and short cDNA.

Made-up barcodes and records (no BAM) check: which population a barcode falls in, with both ends of
the UMI window included, Cell Ranger's call before the UMIs and a barcode without a droplet-table row
under the window; that the rank window's barcode table (qc_ambient.window_barcode_table) holds the
ambient profile's window, also under the UMI floor; that the five populations split every read once and
sum to the capture's counts, for the reads, every read class and the short-cDNA counts; that the cells'
row equals the per-barcode rows of the cells; the statuses where nothing was assessed; and the reads
whose barcode is outside the raw matrix's list in the pass's capture row. The last test writes a small
BAM, droplet table and rank-window table and runs the whole pass.
Run with pytest, or as a script: `python .tests/unit/test_qc_bam_populations.py`. Needs numpy and
pandas and, for the last test, pysam.
"""

import gzip
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "workflow", "scripts")))
sys.path.insert(0, HERE)

import check_qc_tables  # noqa: E402
import qc_ambient  # noqa: E402
import qc_bam_pass as bp  # noqa: E402
import qc_bam_populations as po  # noqa: E402
import qc_bam_read_classes as rc  # noqa: E402
import qc_bam_short_cdna as sc  # noqa: E402
import test_qc_bam_read_classes as trc  # noqa: E402
import test_qc_bam_short_cdna as tsc  # noqa: E402
from qc_io import read_dictionary, write_table  # noqa: E402
from test_qc_bam_pass import M, Record, _write_bam  # noqa: E402

DICTIONARY = read_dictionary()


def populations(rows, cells, window_barcodes=(), window=(10, 100), n_raw=None):
    """Populations from droplet-table rows {barcode: UMIs}, the cells among them and the rank window."""
    barcodes = list(rows)
    return po.Populations(
        barcodes, [rows[b] for b in barcodes], [b in cells for b in barcodes], list(window_barcodes), window, n_raw
    )


def raises(error, function, *args):
    try:
        function(*args)
    except error:
        return
    raise AssertionError(f"{function.__name__}{args} did not raise {error.__name__}")


def test_population_follows_the_call_then_the_umis_with_both_window_ends_included():
    # F-1 is a cell with no UMI and E-1 a predemux barcode under the floor: the call comes first. C-1
    # (100) and D-1 (10) sit on the window's ends. Z-1 has no droplet-table row.
    rows = {"A-1": 500, "B-1": 101, "C-1": 100, "D-1": 10, "E-1": 9, "F-1": 0}
    pop = populations(rows, {"A-1", "F-1"}, ["B-1", "E-1"], n_raw=20)
    names = [po.BARCODED[c] for c in pop.codes(["A-1", "B-1", "C-1", "D-1", "E-1", "F-1", "Z-1"])]
    assert names == [po.CELLS, po.ABOVE, po.INSIDE, po.INSIDE, po.BELOW, po.CELLS, po.BELOW], names
    assert pop.umi_bounds(po.ABOVE) == (101, None)
    assert pop.umi_bounds(po.INSIDE) == (10, 100)
    assert pop.umi_bounds(po.BELOW) == (0, 9)
    assert pop.umi_bounds(po.CELLS) == (None, None)
    # Under the window: the raw matrix's 20 barcodes less 2 cells, 1 above and 2 inside.
    assert pop.raw_matrix_barcodes() == {
        po.CELLS: 2, po.ABOVE: 1, po.INSIDE: 2, po.BELOW: 15, po.NO_BARCODE: None, po.RANK_WINDOW: 2,
    }
    assert populations(rows, set())._codes(np.array([5]), np.array([False]))[0] == po.BARCODED.index(po.BELOW)
    assert populations(rows, set()).raw_matrix_barcodes()[po.BELOW] is None  # the raw matrix's count unknown
    assert list(pop.in_rank_window(["B-1", "C-1", "E-1", "Z-1"])) == [True, False, True, False]


def test_bad_inputs_stop():
    raises(ValueError, po.check_umi_window, (11, 10))
    raises(ValueError, po.check_umi_window, (-1, 5))
    raises(ValueError, po.Populations, ["A-1", "A-1"], [3, 4], [False, False], [], (10, 100))
    raises(ValueError, po.Populations, ["A-1"], [3, 4], [False], [], (10, 100))
    raises(ValueError, po.Populations, ["A-1"], [3], [False], ["B-1", "B-1"], (10, 100))


def test_rank_window_table_holds_the_profiles_window_also_under_the_umi_floor():
    barcodes = np.array(["G-1", "B-1", "D-1", "C-1", "A-1", "E-1", "F-1"])
    umis = np.array([200, 5, 3, 3, 3, 1, 0])
    # Ranks 2 to 4: B-1 (5), then of the three tied at 3 the first two by barcode: A-1, C-1.
    window = qc_ambient.rank_window(umis, barcodes, 2, 4)
    profile = qc_ambient.AmbientProfile("assessed", "", "config", window, None, None, 20)
    table = qc_ambient.window_barcode_table("capA", profile, barcodes, umis)
    assert sorted(zip(table.barcode, table.n_ambient_rank_window_barcode_umi)) == [("A-1", 3), ("B-1", 5), ("C-1", 3)]
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, qc_ambient.WINDOW_BARCODE_TABLE + ".tsv.gz")
        write_table(table, path, qc_ambient.WINDOW_BARCODE_TABLE, DICTIONARY)
        assert check_qc_tables.check_files([path]) == 0
    # Every barcode of the window is under a UMI floor of 10: the droplet table holds none of them.
    assert table.n_ambient_rank_window_barcode_umi.max() < 10
    pop = populations({"G-1": 200}, {"G-1"}, table.barcode)
    assert list(pop.in_rank_window(barcodes)) == [False, True, False, True, True, False, False]
    # A raw matrix with fewer barcodes than the first rank: an empty window, no row, no set.
    empty = qc_ambient.AmbientProfile("precondition_not_met", "", "config", qc_ambient.rank_window(umis, barcodes, 8, 9), None, None, 20)
    assert len(qc_ambient.window_barcode_table("capA", empty, barcodes, umis)) == 0
    assert not populations({"G-1": 200}, set(), []).rank_window_assessed


def test_sums_split_every_read_once():
    # C-1 (5 UMIs) is under the floor and has no droplet-table row. The window holds D-1 and B-1.
    pop = populations({"A-1": 500, "B-1": 50, "D-1": 200}, {"A-1"}, ["D-1", "B-1"])
    keys = ["D-1", "A-1", "C-1", "B-1", "Z-1"]
    values = np.array([[10, 1], [20, 2], [3, 0], [7, 7], [1, 1]])
    sums = pop.sum_by_population(keys, values, [4, 2])
    partition = sum(sums[name] for name in po.PARTITION)
    assert list(partition) == list(values.sum(axis=0) + [4, 2])
    assert list(sums[po.CELLS]) == [20, 2] and list(sums[po.ABOVE]) == [10, 1]
    assert list(sums[po.INSIDE]) == [7, 7] and list(sums[po.BELOW]) == [4, 1]
    assert list(sums[po.RANK_WINDOW]) == [17, 8]
    empty = pop.sum_by_population([], np.zeros((0, 2), dtype=np.int64), [0, 0])
    assert all(list(v) == [0, 0] for v in empty.values())


def context(pop, reads, without, status="assessed", raw=None):
    series = pd.Series(reads, dtype=np.int64)
    series.index = pd.Index(series.index, dtype=object)
    floor = pd.Index(sorted(series.index), dtype=object)
    layout = bp.Layout([], {})
    layout.barcode_list = None if raw is None else frozenset(raw)
    return bp.Context("capA", status, layout, 1, series, floor, pop, without)


def check_written(frame, table):
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, table + ".tsv")
        write_table(frame, path, table, DICTIONARY)
        assert check_qc_tables.check_files([path]) == 0
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).set_index("barcode_population")


def test_population_table():
    pop = populations({"A-1": 500, "B-1": 50, "D-1": 200}, {"A-1"}, ["D-1", "B-1"])
    raw = ["A-1", "B-1", "C-1", "D-1", "E-1"]
    table = check_written(
        po.population_frame(context(pop, {"A-1": 20, "B-1": 7, "C-1": 3, "D-1": 10, "Z-1": 1}, 4, raw=raw), DICTIONARY),
        po.TABLE,
    )
    partition = table.loc[list(po.PARTITION)]
    assert partition.n_barcode_population_reads.astype(int).sum() == 45
    assert abs(partition.share_barcode_population_reads.astype(float).sum() - 1) < 1e-5
    assert table.loc[po.BELOW, "n_barcode_population_barcodes_with_reads"] == "2"  # C-1 and Z-1
    assert table.loc[po.BELOW, "n_barcode_population_raw_matrix_barcodes"] == "2"  # C-1 and E-1
    assert table.loc[po.NO_BARCODE, "n_barcode_population_reads"] == "4"
    assert table.loc[po.NO_BARCODE, "n_barcode_population_raw_matrix_barcodes"] == ""
    assert table.loc[po.RANK_WINDOW, "barcode_population_kind"] == "cross_cut"
    assert table.loc[po.RANK_WINDOW, "n_barcode_population_reads"] == "17"
    assert table.loc[po.RANK_WINDOW, "n_barcode_population_raw_matrix_barcodes"] == "2"
    assert table.loc[po.ABOVE, "barcode_population_umi_lower"] == "101"
    assert table.loc[po.ABOVE, "barcode_population_umi_upper"] == ""
    # An empty rank window: that row only is precondition_not_met.
    short = populations({"A-1": 500}, {"A-1"}, [])
    table = check_written(po.population_frame(context(short, {"A-1": 2}, 0), DICTIONARY), po.TABLE)
    assert table.loc[po.RANK_WINDOW, "barcode_population_status"] == "precondition_not_met"
    assert table.loc[po.RANK_WINDOW, "n_barcode_population_reads"] == ""
    assert table.loc[po.CELLS, "barcode_population_status"] == "assessed"
    # No BAM: every row says so and holds no value; no populations given: not_assessed.
    table = check_written(po.population_frame(context(None, {}, None, "bam_not_produced"), DICTIONARY), po.TABLE)
    assert set(table.barcode_population_status) == {"bam_not_produced"} and len(table) == 6
    assert set(table.n_barcode_population_reads) == {""}
    table = check_written(po.population_frame(context(None, {"A-1": 1}, 0), DICTIONARY), po.TABLE)
    assert set(table.barcode_population_status) == {"not_assessed"}


def test_read_class_populations_sum_to_the_capture_and_match_the_cells_rows():
    lay = trc.layout(chr1=8, chrm=2, unplaced=2)
    acc = trc.accumulator(lay, population_tables=True)
    assert rc.POPULATIONS in acc.tables and rc.POPULATIONS not in trc.accumulator(lay).tables
    merged, ctx = trc.run(acc, lay)
    # AAAC-1 is a cell with 5 UMIs; CCCG-1 is uncalled with 50 (inside the window) and is the only
    # barcode of the rank window.
    pop = populations({"AAAC-1": 5, "CCCG-1": 50, "GGGG-1": 200}, {"AAAC-1"}, ["CCCG-1"])
    ctx = ctx._replace(populations=pop, reads_without_barcode=1)
    barcodes, no_barcode, _ = merged
    capture = acc.class_frame(barcodes, no_barcode, ctx, DICTIONARY).set_index("read_class")
    droplets = acc.droplet_frame(barcodes, ctx, DICTIONARY).set_index("barcode")
    frame = acc.population_frame(barcodes, no_barcode, ctx, DICTIONARY)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, rc.POPULATIONS + ".tsv")
        write_table(frame, path, rc.POPULATIONS, DICTIONARY)
        assert check_qc_tables.check_files([path]) == 0
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    assessed = table[table.read_class_population_status.isin(["assessed", "no_coverage"])]
    for name, row in capture[capture.read_class_status == "assessed"].iterrows():
        rows = assessed[(assessed.read_class == name) & assessed.barcode_population.isin(po.PARTITION)]
        assert rows.n_population_reads_in_class.astype(int).sum() == int(row.n_capture_reads_in_class), name
        assert rows.n_population_reads_classified.astype(int).sum() == int(row.n_capture_reads_classified)
        cells = assessed[(assessed.read_class == name) & (assessed.barcode_population == po.CELLS)].iloc[0]
        assert int(cells.n_population_reads_in_class) == int(droplets.loc["AAAC-1", "n_bam_reads_class_" + name])
        window = assessed[(assessed.read_class == name) & (assessed.barcode_population == po.RANK_WINDOW)].iloc[0]
        assert int(window.n_population_reads_in_class) == int(droplets.loc["CCCG-1", "n_bam_reads_class_" + name])
    above = table[table.barcode_population == po.ABOVE]
    assert set(above.read_class_population_status) <= {"no_coverage", "not_assessed"}
    unset = table[table.read_class == "mitochondrial_rrna"]
    assert set(unset.read_class_population_status) == {"not_assessed"}


def test_short_cdna_populations_sum_the_per_barcode_counts():
    lay = tsc.layout()
    made = tsc.accumulator(lay)
    acc = sc.Accumulator(dict(made.settings, population_tables=True), made.inputs, lay)
    assert sc.POPULATIONS in acc.tables and sc.POPULATIONS not in made.tables
    merged, ctx = tsc.run(acc, lay)
    pop = populations({"A": 300, "B": 40}, {"A"}, ["B", "C"])
    ctx = ctx._replace(populations=pop, reads_without_barcode=0)
    droplets = sc.droplet_frame(
        pd.DataFrame(merged.array(), index=pd.Index(merged.keys(), dtype=object), columns=sc.COUNTS),
        ctx, "assessed", DICTIONARY,
    ).set_index("barcode")
    table = check_written(sc.population_frame(merged, ctx, "assessed", DICTIONARY), sc.POPULATIONS)
    for column in sc.COUNTS:
        name = "n_population_" + column[2:]
        assert int(table.loc[po.CELLS, name]) == int(droplets.loc["A", column]), column
        assert int(table.loc[po.INSIDE, name]) == int(droplets.loc["B", column]), column
        assert int(table.loc[po.RANK_WINDOW, name]) == int(droplets.loc["B", column]), column
    assert table.loc[po.NO_BARCODE, "short_cdna_population_status"] == "not_assessed"
    assert table.loc[po.ABOVE, "short_cdna_population_status"] == "no_coverage"
    assert table.loc[po.ABOVE, "n_population_bam_reads_on_gene"] == "0"
    assert table.loc[po.ABOVE, "share_population_bam_reads_on_gene_tso"] == ""
    assert table.loc[po.CELLS, "share_population_bam_reads_on_gene_tso"] == droplets.loc["A", "share_bam_reads_on_gene_tso"].__format__(".6g")
    # A capture that is not 3': every row says precondition_not_met.
    table = check_written(sc.population_frame(merged, ctx, "precondition_not_met", DICTIONARY), sc.POPULATIONS)
    assert set(table.short_cdna_population_status) == {"precondition_not_met"}


def test_capture_row_counts_reads_outside_the_raw_list_over_the_whole_pass():
    lay = trc.layout(chr1=8, chrm=2, unplaced=2)
    recs = trc.records()
    chunks = {c.contig: c for c in bp.plan_chunks(lay)}
    counted = []
    for barcode_list in (None, frozenset(["AAAC-1"])):
        lay.barcode_list = barcode_list
        counts = [(chunks[k], bp.read_records(recs[k], chunks[k], lay, [])[0][0]) for k in chunks]
        row = bp.capture_row("capA", "assessed", lay, counts, pd.Series({"AAAC-1": 7, "CCCG-1": 1}), 1)
        counted.append(row["n_bam_pass_reads_gene_expression_barcode_not_in_list"])
    # CCCG-1's one read is outside the list; the antibody read and the read without a CB are not counted.
    assert counted == [None, 1], counted


# --- the whole pass on a small BAM (pysam and h5py) ------------------------------------------------


def _write_table(path, header, rows):
    with gzip.open(path, "wt") as handle:
        handle.write("\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_whole_pass_writes_the_population_tables():
    try:
        import pysam  # noqa: F401
    except ImportError:
        print("pysam is missing: the whole-pass test is skipped")
        return
    header = {
        "HD": {"VN": "1.4", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 100000}, {"SN": "chrM", "LN": 16569}],
        "RG": [{"ID": trc.GEX, "SM": "capA"}, {"ID": trc.ADT, "SM": "capA"}],
        "CO": [
            'library_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}',
            'library_info:{"library_id":1,"library_type":"Antibody Capture","gem_group":1}',
        ],
    }
    tags = dict(NH=1, HI=1, nM=0, xf=25, CR="AAAC", UB="ACGT", UR="ACGT", RG=trc.GEX, RE="E", GX="G1")
    records = [
        ("r1", "chr1", 1500, 0, [(M, 91)], dict(tags, CB="AAAC-1")),
        ("r2", "chr1", 2000, 0, [(M, 91)], dict(tags, CB="AAAC-1", RE="N")),
        ("r3", "chr1", 2100, 0, [(M, 91)], dict(tags, CB="CCCG-1", CR="CCCG")),
        ("r4", "chrM", 100, 0, [(M, 91)], dict(tags, CB="GGGT-1", CR="GGGT")),
        ("r5", None, 0, 4, None, dict(NH=0, HI=0, CR="TTTT", UR="ACGT", RG=trc.GEX)),
        ("r6", None, 0, 4, None, dict(NH=0, HI=0, CB="AAAC-1", RG=trc.ADT)),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        bam = os.path.join(tmp, "assigned_alignments.bam")
        _write_bam(bam, records, header)
        listed = os.path.join(tmp, "barcodes.tsv.gz")
        with gzip.open(listed, "wt") as handle:
            handle.write("AAAC-1\nCCCG-1\nGGGT-1\nTTTA-1\n")
        # The droplet table: AAAC-1 a cell (12 UMIs), CCCG-1 uncalled with 50. GGGT-1 (2 UMIs) and
        # TTTA-1 (none) are under the floor, with no row, and are the rank window's two barcodes.
        droplets = os.path.join(tmp, "droplets.preprocessing.tsv.gz")
        _write_table(droplets, ["capture_id", "barcode", "n_umi", "is_cellranger_cell"],
                     [("capA", "AAAC-1", 12, "true"), ("capA", "CCCG-1", 50, "false")])
        window = os.path.join(tmp, "droplets.preprocessing.ambient_rank_window.tsv.gz")
        _write_table(window, ["capture_id", "barcode", "n_ambient_rank_window_barcode_umi"],
                     [("capA", "GGGT-1", 2), ("capA", "TTTA-1", 0)])
        named = {"populations__droplets": droplets, "populations__rank_window": window}
        specs = [
            {"name": "read_classes", "settings": {"population_tables": True}},
            {"name": "populations", "settings": {"umi_window": [10, 100]}},
        ]
        names = ["captures.preprocessing.bam_pass.tsv", "droplets.preprocessing.read_classes.tsv.gz",
                 "read_classes.preprocessing.tsv", "read_classes.preprocessing.populations.tsv",
                 "barcode_populations.preprocessing.tsv"]
        contents = []
        for processes in (1, 2):
            outputs = [os.path.join(tmp, str(processes), n) for n in names]
            bp.main([bam], outputs, "capA", specs, min_reads=1, processes=processes, named_inputs=named,
                    raw_barcodes=listed)
            assert check_qc_tables.check_files(outputs) == 0
            contents.append([open(p, "rb").read() for p in outputs])
        assert contents[0] == contents[1]
        capture = pd.read_csv(outputs[0], sep="\t", dtype=str, keep_default_na=False).iloc[0]
        assert capture.n_bam_pass_reads_gene_expression_barcode_not_in_list == "0"
        table = pd.read_csv(outputs[4], sep="\t", dtype=str, keep_default_na=False).set_index("barcode_population")
        assert table.n_barcode_population_reads.to_dict() == {
            po.ABOVE: "0", po.RANK_WINDOW: "1", po.CELLS: "2", po.NO_BARCODE: "1", po.BELOW: "1", po.INSIDE: "1",
        }
        partition = table.loc[list(po.PARTITION), "n_barcode_population_reads"].astype(int).sum()
        assert str(partition) == capture.n_bam_pass_reads_gene_expression == "5"
        classes = pd.read_csv(outputs[3], sep="\t", dtype=str, keep_default_na=False)
        intron = classes[(classes.read_class == "region_intron")].set_index("barcode_population")
        assert intron.loc[po.CELLS, "n_population_reads_in_class"] == "1"
        assert intron.loc[po.RANK_WINDOW, "n_population_reads_in_class"] == "0"
        assert table.loc[po.RANK_WINDOW, "n_barcode_population_raw_matrix_barcodes"] == "2"


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
