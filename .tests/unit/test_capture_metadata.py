"""Exercise the metadata rule's reader in the drop-test environment."""

import csv
import json
from pathlib import Path
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory

import pysam


def bam(path, lane):
    libraries = ["Gene Expression", "Antibody Capture"]
    header = {
        "SQ": [{"SN": "chr1", "LN": 1}],
        "RG": [
            {"ID": f"sample:{i}:1:{cell}:{lane}"}
            for i, cell in enumerate(["FC", "ADT"])
        ],
        "CO": [
            "library_info:" + json.dumps({"library_id": i, "library_type": lib})
            for i, lib in enumerate(libraries)
        ],
    }
    with pysam.AlignmentFile(path, "wb", header=header):
        pass


def test_metadata(tmp_path):
    root = tmp_path
    program = (
        Path(__file__).resolve().parents[2] / "workflow/scripts/capture_metadata.py"
    )
    sheet, output = root / "input.csv", root / "output.csv"
    sheet.write_text("capture,pool,index_type,lanes\nA,01,,\nB,02,single,X:1\n")
    assigned, other = root / "A/assigned.bam", root / "A/other.bam"
    (root / "A").mkdir()
    bam(assigned, 2)
    bam(other, 1)
    web = root / "A.html"

    def check(mode, diagnostics):
        data = {"diagnostics": diagnostics}
        if mode == "count":
            data = {"summary": data}
        else:
            data["summary"] = "multi"
        web.write_text("const data = " + json.dumps(data))
        cmd = [
            executable,
            program,
            mode,
            sheet,
            output,
            "--web",
            web,
            root / "B.html",
            "--assigned",
            assigned,
            root / "B/assigned.bam",
        ]
        if mode == "multi":
            cmd.extend(["--unassigned", other, root / "B/other.bam"])
        run(cmd, check=True)
        with output.open() as handle:
            a, b = csv.DictReader(handle)
        assert a["pool"] == "01" and a["lanes_source"] == "bam_header"
        assert a["lanes"] == ("FC:1;FC:2" if mode == "multi" else "FC:2")
        assert b["index_type"] == "single" and b["lanes"] == "X:1"
        assert b["index_type_source"] == b["lanes_source"] == "supplied"
        return a["index_type"], a["index_type_source"]

    first = {"i1_bases_with_q30_frac": 0.9}
    both = dict(first, i2_bases_with_q30_frac=0)
    assert check("count", both) == ("dual", "web_i1_i2")
    assert check("multi", both) == ("unknown", "multi_i2")
    assert check("count", first) == ("single", "web_i1_only")
    assert check("multi", dict(first, i2_bases_with_q30_frac=None)) == (
        "single",
        "web_i1_only",
    )
    assert check("count", {}) == ("unknown", "missing_i1")
    assert check("count", dict(first, i2_bases_with_q30_frac="?")) == (
        "unknown",
        "invalid_i2",
    )


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        test_metadata(Path(folder))
