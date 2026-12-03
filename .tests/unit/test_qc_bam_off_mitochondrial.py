"""Tests of the read-class dictionary's version 2 and the exonic short-cDNA counts
(workflow/schemas/qc_read_classes.tsv, workflow/scripts/qc_bam_read_classes.py and
workflow/scripts/qc_bam_short_cdna.py).

Made-up records (no BAM) check: the class region_exon_off_mitochondrial and the intronic share without
the mitochondrial exonic reads, against the share with them recomputed from the per-barcode counts; a
barcode with mitochondrial exonic reads only; the class's contigs from the setting; and the short-cDNA
counts over exonic reads, against the counts over every read.
Run with pytest, or as a script: `python .tests/unit/test_qc_bam_off_mitochondrial.py`. Needs numpy and
pandas.
"""

import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "workflow", "scripts")))
sys.path.insert(0, HERE)

import qc_bam_read_classes as rc  # noqa: E402
import qc_bam_short_cdna as sc  # noqa: E402
import test_qc_bam_read_classes as trc  # noqa: E402
import test_qc_bam_short_cdna as tsc  # noqa: E402
from qc_io import read_dictionary  # noqa: E402

DICTIONARY = read_dictionary()


def test_dictionary_version_2_has_the_class_off_the_mitochondrial_contigs():
    version, classes = rc.read_class_dictionary()
    assert version == "2"
    found = {c.name: c for c in classes}["region_exon_off_mitochondrial"]
    assert (found.kind, found.argument) == ("all_of", "region_exon&!mitochondrial")
    columns = [c.column for c in DICTIONARY[rc.DROPLETS]]
    assert "n_bam_reads_class_region_exon_off_mitochondrial" in columns
    assert "share_bam_reads_intronic_off_mitochondrial" in columns


def _records():
    """Barcode AAAC-1: two nuclear exonic reads and one intronic read on chr1, two exonic and one
    intergenic read on chrM. Barcode CCCG-1: one exonic read on chrM only."""
    gex = trc.gex
    return {
        "chr1": [gex(start=100), gex(start=110), gex(RE="N", start=120)],
        "chrM": [gex(start=1000), gex(start=1100), gex(RE="I", GX=None, start=2000),
                 gex(barcode="CCCG-1", raw="CCCG", start=3000)],
        "*": [],
    }


def _droplets(**settings):
    lay = trc.layout(3, 4, 0)
    acc = trc.accumulator(lay, **settings)
    merged, ctx = trc.run(acc, lay, recs=_records())
    barcodes, _, _ = merged
    return acc.droplet_frame(barcodes, ctx, DICTIONARY).set_index("barcode")


def test_share_without_the_mitochondrial_exonic_reads():
    df = _droplets()
    a = df.loc["AAAC-1"]
    assert a.n_bam_reads_class_region_exon == 4 and a.n_bam_reads_class_region_exon_off_mitochondrial == 2
    assert abs(a.share_bam_reads_intronic - 1 / 5) < 1e-12
    assert abs(a.share_bam_reads_intronic_off_mitochondrial - 1 / 3) < 1e-12
    # The same share recomputed from the per-barcode counts of version 1: exonic reads less the
    # mitochondrial reads that are not intergenic.
    exon_off = a.n_bam_reads_class_region_exon - (a.n_bam_reads_class_mitochondrial - a.n_bam_reads_class_mitochondrial_intergenic)
    assert exon_off == a.n_bam_reads_class_region_exon_off_mitochondrial
    c = df.loc["CCCG-1"]
    assert c.n_bam_reads_class_region_exon_off_mitochondrial == 0
    assert c.share_bam_reads_intronic == 0 and pd.isna(c.share_bam_reads_intronic_off_mitochondrial)


def test_the_class_follows_the_mitochondrial_contigs_setting():
    # With MT as the only mitochondrial contig, chrM's exonic reads count as nuclear.
    df = _droplets(contig_sets={"mitochondrial_contigs": ["MT"]})
    a = df.loc["AAAC-1"]
    assert a.n_bam_reads_class_region_exon_off_mitochondrial == a.n_bam_reads_class_region_exon == 4


def test_short_cdna_counts_over_exonic_reads():
    lay = tsc.layout(chr1=4, unplaced=0)
    acc = tsc.accumulator(lay)
    recs = {
        "chr1": [
            tsc.read("A", "G3", 20000, ts=5, RE="E"),
            tsc.read("A", "G3", 21000, ts=5, RE="N"),
            tsc.read("A", "G3", 22000, RE="E"),
            tsc.read("A", "G1", 2100, RE="E"),
        ],
        "*": [],
    }
    merged, ctx = tsc.run(acc, lay, records=recs)
    counts = pd.DataFrame(merged.array(), index=pd.Index(merged.keys(), dtype=object), columns=sc.COUNTS)
    a = sc.droplet_frame(counts, ctx, "assessed", DICTIONARY).set_index("barcode").loc["A"]
    assert (a.n_bam_reads_on_gene, a.n_bam_reads_on_gene_exon) == (4, 3)
    assert (a.n_bam_reads_on_gene_tso, a.n_bam_reads_on_gene_tso_exon) == (2, 1)
    assert (a.n_bam_reads_on_long_gene, a.n_bam_reads_on_long_gene_exon) == (3, 2)
    assert (a.n_bam_reads_on_long_gene_tso, a.n_bam_reads_on_long_gene_tso_exon) == (2, 1)
    assert abs(a.share_bam_reads_on_long_gene_tso - 2 / 3) < 1e-12
    assert abs(a.share_bam_reads_on_long_gene_tso_exon - 1 / 2) < 1e-12
    assert abs(a.share_bam_reads_on_gene_tso_exon - 1 / 3) < 1e-12


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
