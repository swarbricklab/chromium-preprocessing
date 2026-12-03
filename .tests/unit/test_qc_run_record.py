"""Tests of the run record (workflow/scripts/qc_run_record.py) and of the JSON comparison of run
records in workflow/scripts/compare_to_golden.py.

Each test builds its own small inputs, so no fixture data is needed. Run with pytest, or as a
script: `python .tests/unit/test_qc_run_record.py`. Needs numpy and h5py.
"""

import contextlib
import gzip
import io
import json
import os
import struct
import subprocess
import sys
import tempfile

import h5py
import numpy as np

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "workflow", "scripts")
sys.path.insert(0, os.path.abspath(SCRIPTS))

import check_qc_tables  # noqa: E402
import compare_to_golden  # noqa: E402
import qc_run_record  # noqa: E402

# The column dictionary of the demo tables the records list.
DEMO_DICTIONARY = (
    "# qc_columns version 1\n"
    "table\tcolumn\tkey_position\ttype\tunit\tnumerator\tdenominator\tblind_to\twritten_by\n"
    "demo.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\tdemo\n"
    "demo.preprocessing\tbin\t2\tint\tbin\t\t\t\tdemo\n"
    "demo.preprocessing\tn\t\tint\tbin\t\t\t\tdemo\n"
    "democap.preprocessing\tcapture_id\t1\tid\tcapture\t\t\t\tdemo\n"
    "democap.preprocessing\tdemo_status\t\tcategory\tcapture\t\t\t\tdemo\n"
)

BARCODES = ["AAAA-1", "CCCC-1", "GGGG-1", "TTTT-1"]
FEATURE_TYPES = ["Gene Expression", "Gene Expression", "Antibody Capture"]
METRICS = {
    "cellranger_version": "cellranger-9.0.1",
    "chemistry_name": "SC3Pv3-polyA",
    "chemistry_description": "Single Cell 3' v3 (polyA)",
    "chemistry_defs": {
        "Gene Expression": {"name": "SC3Pv3-polyA"},
        "Antibody Capture": {"name": "SC3Pv3-polyA"},
    },
    "analysis_parameters": {"include_introns": True},
    "reference_fasta_hash": "f" * 40,
    "reference_gtf_hash": "a" * 40,
    "reference_mkref_version": "4.0.0",
    "multi_config_sha": "1" * 64,
}
PARAMETERS = {"umi_floor": 10, "predemux": False, "create_bam": True}


def _write_gz(path, text):
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
            handle.write(text.encode("utf-8"))


def _write_matrix(path, version="cellranger-9.0.1", chemistry="Single Cell 3' v3 (polyA)"):
    with h5py.File(path, "w") as handle:
        handle.attrs["software_version"] = version
        handle.attrs["chemistry_description"] = chemistry
        handle.attrs["filetype"] = "matrix"
        group = handle.create_group("matrix")
        group["barcodes"] = np.array(BARCODES, dtype="S")
        group["data"] = np.array([1, 2, 5, 3], dtype=np.int32)
        group["indices"] = np.array([0, 1, 0, 2], dtype=np.int64)
        group["indptr"] = np.array([0, 2, 2, 3, 4], dtype=np.int64)
        group["shape"] = np.array([3, 4], dtype=np.int32)
        features = group.create_group("features")
        features["id"] = np.array(["ENSG1", "ENSG2", "AB1"], dtype="S")
        features["name"] = np.array(["G1", "G2", "CD3"], dtype="S")
        features["feature_type"] = np.array(FEATURE_TYPES, dtype="S")
        features["genome"] = np.array(["GRCh38", "GRCh38", ""], dtype="S")


def _write_molecules(path, counts=(1, 2, 1, 4), metrics=None):
    n = len(counts)
    with h5py.File(path, "w") as handle:
        handle.attrs["filetype"] = "molecule"
        handle["barcodes"] = np.array(["AAAA", "CCCC", "GGGG", "TTTT"], dtype="S")
        handle["barcode_idx"] = np.array([0, 0, 2, 3][:n], dtype=np.uint64)
        handle["gem_group"] = np.ones(n, dtype=np.uint16)
        handle["library_idx"] = np.zeros(n, dtype=np.uint16)
        handle["feature_idx"] = np.array([0, 1, 0, 2][:n], dtype=np.uint32)
        handle["umi"] = np.arange(n, dtype=np.uint32)
        handle["umi_type"] = np.ones(n, dtype=np.uint32)
        handle["count"] = np.array(counts, dtype=np.uint32)
        handle.create_group("features")["id"] = np.array(["ENSG1", "ENSG2", "AB1"], dtype="S")
        handle["library_info"] = np.array([json.dumps([{"library_id": 0, "library_type": "Gene Expression"}])], dtype="S")
        handle["metrics_json"] = json.dumps(metrics or METRICS)


def _write_bam(path, program_line="@PG\tID:samtools\tCL:samtools cat -o /tmp/run1/out.bam"):
    text = "\n".join(
        [
            "@HD\tVN:1.4\tSO:coordinate",
            "@SQ\tSN:chr1\tLN:1000",
            "@SQ\tSN:chr2\tLN:500",
            "@PG\tID:cellranger\tPN:Cell Ranger\tVN:cellranger-9.0.1",
            program_line,
            "@RG\tID:cap:0:1:FLOWCELL:1\tSM:cap\tLB:0.1",
            "@RG\tID:cap:0:1:FLOWCELL:2\tSM:cap\tLB:0.1",
            '@CO\tlibrary_info:{"library_id":0,"library_type":"Gene Expression","gem_group":1}',
        ]
    ).encode("utf-8") + b"\n"
    body = b"BAM\x01" + struct.pack("<i", len(text)) + text + struct.pack("<i", 2)
    for name, length in ((b"chr1", 1000), (b"chr2", 500)):
        body += struct.pack("<i", len(name) + 1) + name + b"\x00" + struct.pack("<i", length)
    body += b"\x00" * 64  # where alignments would start; never read
    with gzip.open(path, "wb") as handle:
        handle.write(body)


def _capture_tree(tmp, cells="CCCC-1\nAAAA-1\n", table_rows=("cap\t0\t1",)):
    """A capture's kept inputs and one table, laid out under tmp/results."""
    results = os.path.join(tmp, "results")
    paths = {
        "raw_matrix": os.path.join(results, "h5", "cap", "raw_feature_bc_matrix.h5"),
        "molecule_info": os.path.join(results, "h5", "cap", "molecule_info.h5"),
        "raw_barcodes": os.path.join(results, "count", "raw", "cap", "barcodes.tsv.gz"),
        "cell_barcodes": os.path.join(results, "count", "filtered", "cap", "barcodes.tsv.gz"),
        "metrics_summary": os.path.join(results, "summary", "metrics", "cap.csv"),
        "web_summary": os.path.join(tmp, "reports", "cap.html"),
        "bams": [os.path.join(results, "bam", "cap", "assigned_alignments.bam")],
    }
    for value in paths.values():
        for path in value if isinstance(value, list) else [value]:
            os.makedirs(os.path.dirname(path), exist_ok=True)
    _write_matrix(paths["raw_matrix"])
    _write_molecules(paths["molecule_info"])
    _write_gz(paths["raw_barcodes"], "".join(b + "\n" for b in BARCODES))
    _write_gz(paths["cell_barcodes"], cells)
    with open(paths["metrics_summary"], "w") as handle:
        handle.write("Estimated Number of Cells,Median Genes per Cell\n2,1\n")
    with open(paths["web_summary"], "w") as handle:
        handle.write("<html>run-specific</html>\n")
    _write_bam(paths["bams"][0])
    table = os.path.join(results, "summary", "qc", "cap", "demo.preprocessing.tsv")
    os.makedirs(os.path.dirname(table), exist_ok=True)
    with open(table, "w") as handle:
        handle.write("capture_id\tbin\tn\n" + "".join(r + "\n" for r in table_rows))
    return results, paths, {table: {"domain": "raw_matrix_barcodes", "absent_row_means": "not_applicable"}}


def _dictionary(tmp):
    path = os.path.join(tmp, "qc_columns.tsv")
    with open(path, "w") as handle:
        handle.write(DEMO_DICTIONARY)
    return path


def _record(results, paths, tables, **kwargs):
    kwargs.setdefault("dictionary", check_qc_tables.read_dictionary(_dictionary(os.path.dirname(results))))
    return qc_run_record.capture_record(
        "cap", "count", paths, tables, PARAMETERS, results_dir=results, **kwargs
    )


def test_record_text_is_deterministic():
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp)
        out = os.path.join(results, "summary", "qc", "cap", "run.json")
        qc_run_record.write_record(_record(results, paths, tables, git_commit="abc"), out)
        first = open(out, "rb").read()
        # Inputs given in another order, a second time: the same bytes.
        reordered = dict(reversed(list(paths.items())))
        qc_run_record.write_record(_record(results, reordered, tables, git_commit="abc"), out)
        assert open(out, "rb").read() == first
        text = first.decode("utf-8")
        assert text.endswith("}\n") and not text.endswith("\n\n")
        parsed = json.loads(text)
        assert text == json.dumps(parsed, sort_keys=True, indent=2, ensure_ascii=False) + "\n"
        assert '\n  "capture_id": "cap",\n' in text
        assert not [f for f in os.listdir(os.path.dirname(out)) if ".tmp." in f]


def test_record_content():
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp)
        record = _record(results, paths, tables, git_commit="abc", consumer_commit="def")
        assert record["module"] == "chromium-preprocessing" and record["units_version"] == 1
        assert (record["git_commit"], record["consumer_commit"]) == ("abc", "def")
        cellranger = record["tools"]["cellranger"]
        assert cellranger["version"] == "cellranger-9.0.1"
        assert cellranger["chemistry_name"] == "SC3Pv3-polyA"
        assert cellranger["chemistry_by_library_type"]["Antibody Capture"] == "SC3Pv3-polyA"
        assert cellranger["reference"]["genomes"] == ["GRCh38"]
        assert cellranger["include_introns"] is True
        assert "multi_config_sha" not in json.dumps(record)
        inputs = record["inputs"]
        assert inputs["raw_barcodes"]["n_rows"] == 4 and inputs["cell_barcodes"]["n_rows"] == 2
        # The raw matrix's barcode axis digest equals that of the raw barcode list.
        assert inputs["raw_matrix"]["barcode_axis_sha256"] == inputs["raw_barcodes"]["barcode_axis_sha256"]
        assert inputs["raw_matrix"]["n_entries"] == 4 and inputs["raw_matrix"]["n_features"] == 3
        # The feature axis digest is that of the three columns a features.tsv.gz lists.
        features = os.path.join(tmp, "features.tsv.gz")
        _write_gz(features, "ENSG1\tG1\tGene Expression\nENSG2\tG2\tGene Expression\nAB1\tCD3\tAntibody Capture\n")
        assert inputs["raw_matrix"]["feature_axis_sha256"] == qc_run_record.content_digest(features)[0]
        assert inputs["molecule_info"]["n_molecules"] == 4 and inputs["molecule_info"]["n_libraries"] == 1
        assert inputs["metrics_summary"]["n_rows"] == 1
        assert set(inputs["web_summary"]) == {"file_identity"}
        bam = inputs["bams"]["assigned_alignments.bam"]
        assert bam["read_group_ids"] == ["cap:0:1:FLOWCELL:1", "cap:0:1:FLOWCELL:2"]
        assert bam["library_types"] == ["Gene Expression"] and bam["n_references"] == 2
        table = record["tables"]["demo.preprocessing.tsv"]
        assert table["n_rows"] == 1 and table["domain"] == "raw_matrix_barcodes"
        assert table["absent_row_means"] == "not_applicable" and table["capture_status"] == "assessed"
        assert len(record["run_id"]) == 16


def test_barcode_list_order_and_suffix():
    """A reordered list keeps its count and changes its digest; so does a list without suffixes.
    The digest is that of the decompressed bytes (zcat barcodes.tsv.gz | sha256sum)."""
    with tempfile.TemporaryDirectory() as tmp:
        lists = {
            "original": "CCCC-1\nAAAA-1\nTTTT-1\n",
            "reordered": "AAAA-1\nCCCC-1\nTTTT-1\n",
            "no_suffix": "CCCC\nAAAA\nTTTT\n",
        }
        identity = {}
        for name, text in lists.items():
            path = os.path.join(tmp, name, "barcodes.tsv.gz")
            os.makedirs(os.path.dirname(path))
            _write_gz(path, text)
            identity[name] = qc_run_record.barcode_list_identity(path)
        assert {i["n_rows"] for i in identity.values()} == {3}
        digests = {i["barcode_axis_sha256"] for i in identity.values()}
        assert len(digests) == 3
        import hashlib

        assert identity["original"]["barcode_axis_sha256"] == hashlib.sha256(lists["original"].encode()).hexdigest()


def test_table_digest_follows_content():
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp, table_rows=("cap\t0\t1", "cap\t1\t5"))
        before = _record(results, paths, tables)
        for path in tables:
            with open(path, "w") as handle:
                handle.write("capture_id\tbin\tn\ncap\t0\t1\ncap\t1\t6\n")
        after = _record(results, paths, tables)
        name = "demo.preprocessing.tsv"
        assert before["tables"][name]["n_rows"] == after["tables"][name]["n_rows"] == 2
        assert before["tables"][name]["sha256"] != after["tables"][name]["sha256"]
        # run_id covers the inputs and parameters, not the tables.
        assert before["run_id"] == after["run_id"]


def test_run_id_and_skipped_keys():
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp)
        base = _record(results, paths, tables, git_commit="abc")
        other_commit = _record(results, paths, tables, git_commit="", consumer_commit="xyz")
        assert base["run_id"] == other_commit["run_id"]
        changed = qc_run_record.capture_record(
            "cap", "count", paths, tables, dict(PARAMETERS, umi_floor=20), results_dir=results
        )
        assert changed["run_id"] != base["run_id"]
        # A BAM header that differs only in samtools' command line: the header digest (skipped)
        # changes, the read groups (compared) do not.
        _write_bam(paths["bams"][0], program_line="@PG\tID:samtools\tCL:samtools cat -o /elsewhere/out.bam")
        moved = _record(results, paths, tables, git_commit="abc")
        old_bam = base["inputs"]["bams"]["assigned_alignments.bam"]
        new_bam = moved["inputs"]["bams"]["assigned_alignments.bam"]
        assert old_bam["file_identity"]["header_sha256"] != new_bam["file_identity"]["header_sha256"]
        assert old_bam["read_group_ids"] == new_bam["read_group_ids"]
        assert moved["run_id"] == base["run_id"]
        assert compare_to_golden.json_differences(
            compare_to_golden.drop_skipped_keys(moved), compare_to_golden.drop_skipped_keys(base)
        ) == []
        # A molecule file whose metrics differ only in multi_config_sha: the same compared content.
        _write_molecules(paths["molecule_info"], metrics=dict(METRICS, multi_config_sha="2" * 64))
        rewritten = _record(results, paths, tables, git_commit="abc")
        drop = compare_to_golden.drop_skipped_keys
        assert drop(rewritten["inputs"]) == drop(moved["inputs"])
        # One read count changed: molecules_sha256 changes.
        _write_molecules(paths["molecule_info"], counts=(1, 2, 1, 5))
        assert _record(results, paths, tables)["run_id"] != base["run_id"]


def test_object_digests_from_the_consumer():
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp)
        table = os.path.join(tmp, "input_digests.tsv")
        with open(table, "w") as handle:
            handle.write(
                "capture_id\tpath\tdigest\n"
                "cap\tbam/cap/assigned_alignments.bam\tmd5:0123\n"
                "other\tbam/other/assigned_alignments.bam\tmd5:4567\n"
                "cap\th5/cap/not_read.h5\tmd5:89ab\n"
            )
        digests = qc_run_record.read_input_digests(table, "cap")
        assert digests == {"bam/cap/assigned_alignments.bam": "md5:0123", "h5/cap/not_read.h5": "md5:89ab"}
        record = _record(results, paths, tables, object_digests=digests)
        bam = record["inputs"]["bams"]["assigned_alignments.bam"]
        assert bam["file_identity"]["object_digest"] == "md5:0123"
        assert "object_digest" not in record["inputs"]["molecule_info"]["file_identity"]
        assert record["run_id"] == _record(results, paths, tables)["run_id"]


def test_cellranger_files_that_disagree_stop_the_record():
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp)
        _write_matrix(paths["raw_matrix"], version="cellranger-8.0.1")
        try:
            _record(results, paths, tables)
        except qc_run_record.RecordError as err:
            assert "different Cell Ranger runs" in str(err)
        else:
            raise AssertionError("expected a RecordError")


def test_git_commit():
    with tempfile.TemporaryDirectory() as tmp:
        assert qc_run_record.module_git_commit(tmp) == ""
        if subprocess.run(["git", "--version"], capture_output=True).returncode != 0:
            return
        # No user or system git config: a signing setting or a hook of the person running the
        # test must not reach these throwaway commits.
        env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@t", GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@t",
                   GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_SYSTEM=os.devnull)
        subprocess.run(["git", "init", "-q", tmp], check=True, env=env)
        subprocess.run(["git", "-C", tmp, "commit", "-q", "--allow-empty", "-m", "x"], check=True, env=env)
        head = subprocess.run(["git", "-C", tmp, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        assert qc_run_record.module_git_commit(tmp) == head
        # A folder inside a checkout is not the top of one: no commit is claimed for it.
        inner = os.path.join(tmp, "modules", "copy")
        os.makedirs(inner)
        assert qc_run_record.module_git_commit(inner) == ""


def test_cohort_record():
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp)
        record_path = os.path.join(results, "summary", "qc", "cap", "run.json")
        qc_run_record.write_record(_record(results, paths, tables, git_commit="abc"), record_path)
        cohort = qc_run_record.cohort_record("count", [record_path], {}, PARAMETERS, git_commit="abc")
        entry = cohort["captures"]["cap"]
        assert entry["git_commit"] == "abc" and entry["file_identity"]["sha256"]
        assert cohort["tables"] == {}
        # The capture's record rewritten by another commit: its content digest and the cohort's
        # run_id stay, its commit and file digest change.
        qc_run_record.write_record(_record(results, paths, tables, git_commit="def"), record_path)
        again = qc_run_record.cohort_record("count", [record_path], {}, PARAMETERS, git_commit="abc")
        assert again["captures"]["cap"]["content_sha256"] == entry["content_sha256"]
        assert again["captures"]["cap"]["git_commit"] == "def"
        assert again["captures"]["cap"]["file_identity"] != entry["file_identity"]
        assert again["run_id"] == cohort["run_id"]
        # A table added to the capture: its run_id and the cohort's stay (run_id covers settings
        # and inputs, not tables written), and its content digest in the cohort record changes.
        extra = os.path.join(results, "summary", "qc", "cap", "extra.preprocessing.tsv")
        with open(extra, "w") as handle:
            handle.write("capture_id\tn\ncap\t1\n")
        with_table = _record(
            results, paths, dict(tables, **{extra: {"domain": "droplet_candidates"}}), git_commit="def", dictionary=None
        )
        assert with_table["run_id"] == _record(results, paths, tables)["run_id"]
        qc_run_record.write_record(with_table, record_path)
        added = qc_run_record.cohort_record("count", [record_path], {}, PARAMETERS, git_commit="abc")
        assert added["run_id"] == cohort["run_id"]
        assert added["captures"]["cap"]["run_id"] == entry["run_id"]
        assert added["captures"]["cap"]["content_sha256"] != entry["content_sha256"]
        # Another parameter changes the cohort's run_id.
        other = qc_run_record.cohort_record("count", [record_path], {}, dict(PARAMETERS, umi_floor=20))
        assert other["run_id"] != cohort["run_id"]


def test_table_contract_in_the_record():
    """A table's capture status is read from the status column it names; a header that is not the
    dictionary's stops the record, as does a status column with more than one word."""
    with tempfile.TemporaryDirectory() as tmp:
        results, paths, tables = _capture_tree(tmp)
        status_table = os.path.join(results, "summary", "qc", "cap", "democap.preprocessing.tsv")
        with open(status_table, "w") as handle:
            handle.write("capture_id\tdemo_status\ncap\tbam_not_produced\n")
        [(table, spec)] = tables.items()
        both = {
            table: dict(spec, capture_status="democap.preprocessing.demo_status"),
            status_table: {"domain": "capture", "absent_row_means": "not_applicable"},
        }
        record = _record(results, paths, both)
        assert record["tables"]["demo.preprocessing.tsv"]["capture_status"] == "bam_not_produced"
        assert record["tables"]["democap.preprocessing.tsv"]["capture_status"] == "assessed"
        for text, words in (
            ("capture_id\tdemo_status\ncap\tassessed\ncap\tnot_assessed\n", "not one word"),
            ("capture_id\tstatus\ncap\tassessed\n", "not the dictionary's"),
        ):
            with open(status_table, "w") as handle:
                handle.write(text)
            try:
                _record(results, paths, both)
            except qc_run_record.RecordError as err:
                assert words in str(err), err
            else:
                raise AssertionError(f"expected a RecordError with {words!r}")


def _git(repo, *args):
    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@t", GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@t",
               GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_SYSTEM=os.devnull)
    return subprocess.run(["git", "-C", repo, *args], check=True, env=env, capture_output=True, text=True).stdout


def test_git_state_and_code_digest():
    """git_commit_status and git_dirty, read without writing the checkout's index; code_sha256
    over the code files by path and content; each dictionary's version and digest."""
    with tempfile.TemporaryDirectory() as tmp:
        state = qc_run_record.module_git_state(tmp)
        assert state == {"git_commit": "", "git_commit_status": "not_a_git_checkout", "git_dirty": None}
        if subprocess.run(["git", "--version"], capture_output=True).returncode != 0:
            return
        os.makedirs(os.path.join(tmp, "workflow", "schemas"))
        os.makedirs(os.path.join(tmp, "workflow", "scripts"))
        dictionary = _dictionary(os.path.join(tmp, "workflow", "schemas"))
        script = os.path.join(tmp, "workflow", "scripts", "qc_demo.py")
        with open(script, "w") as handle:
            handle.write("print(1)\n")
        _git(tmp, "init", "-q")
        _git(tmp, "add", "-A")
        _git(tmp, "commit", "-q", "-m", "x")
        head = _git(tmp, "rev-parse", "HEAD").strip()
        state = qc_run_record.module_git_state(tmp)
        assert state == {"git_commit": head, "git_commit_status": "read", "git_dirty": False}, state
        # An edited tracked file: dirty, and the index file is not rewritten by the reading.
        index = os.path.join(tmp, ".git", "index")
        before = os.stat(index).st_mtime_ns, open(index, "rb").read()
        with open(script, "w") as handle:
            handle.write("print(2)\n")
        assert qc_run_record.module_git_state(tmp)["git_dirty"] is True
        assert (os.stat(index).st_mtime_ns, open(index, "rb").read()) == before
        # A folder with a .git entry that git cannot read: git_unavailable.
        with tempfile.TemporaryDirectory() as broken:
            with open(os.path.join(broken, ".git"), "w") as handle:
                handle.write("gitdir: /nonexistent\n")
            assert qc_run_record.module_git_state(broken)["git_commit_status"] == "git_unavailable"
        # code_sha256: the C-ordered lines "<path>\t<sha256>" of the code files.
        import hashlib

        lines = sorted(
            f"{rel}\t{qc_run_record.whole_file_sha256(os.path.join(tmp, rel))}\n"
            for rel in ("workflow/schemas/qc_columns.tsv", "workflow/scripts/qc_demo.py")
        )
        expected = hashlib.sha256("".join(lines).encode()).hexdigest()
        assert qc_run_record.code_sha256(tmp) == expected
        with open(os.path.join(tmp, "workflow", "scripts", "other.py"), "w") as handle:
            handle.write("not code of the tables\n")
        assert qc_run_record.code_sha256(tmp) == expected
        # The digest a record lists for a dictionary is the digest of the file.
        code = qc_run_record.code_state(tmp, [dictionary])
        entry = code["dictionaries"]["qc_columns.tsv"]
        assert entry == {"version": "1", "content_sha256": hashlib.sha256(open(dictionary, "rb").read()).hexdigest()}
        assert set(code) == set(qc_run_record.CODE_KEYS)


def test_module_dictionaries_digest_in_a_record():
    """The repository's column dictionary: the version and digest a record lists are the file's."""
    import hashlib

    path = check_qc_tables.DICTIONARY
    entry = qc_run_record.dictionary_entries([path])["qc_columns.tsv"]
    assert entry["content_sha256"] == hashlib.sha256(open(path, "rb").read()).hexdigest()
    assert entry["version"] == check_qc_tables.read_dictionary_version(path)[1]
    with tempfile.TemporaryDirectory() as tmp:
        copy = os.path.join(tmp, "qc", "qc_columns.tsv")
        assert qc_run_record.copy_dictionary(path, copy) == entry["content_sha256"]


def test_json_differences():
    golden = {"git_commit": "a", "inputs": {"x": {"n_rows": 3, "file_identity": {"size_bytes": 1}}}, "flag": True}
    produced = {"git_commit": "b", "inputs": {"x": {"n_rows": 3, "file_identity": {"size_bytes": 2}}}, "flag": True}
    drop = compare_to_golden.drop_skipped_keys
    assert compare_to_golden.json_differences(drop(produced), drop(golden)) == []
    produced["inputs"]["x"]["n_rows"] = 4
    produced["extra"] = []
    assert compare_to_golden.json_differences(drop(produced), drop(golden)) == [
        "extra (only in produced)",
        "inputs/x/n_rows",
    ]
    assert compare_to_golden.json_differences({"flag": 1}, {"flag": True}) == ["flag"]
    assert compare_to_golden.json_differences([1, 2], [1, 3]) == ["[1]"]


def _compare_trees(produced, golden):
    out = io.StringIO()
    argv = sys.argv
    sys.argv = ["compare_to_golden.py", produced, golden]
    try:
        with contextlib.redirect_stdout(out):
            status = compare_to_golden.main()
    finally:
        sys.argv = argv
    return status, out.getvalue()


def test_compare_to_golden_reads_run_records_as_json():
    with tempfile.TemporaryDirectory() as tmp:
        record = {"git_commit": "a", "consumer_commit": "", "run_id": "r", "inputs": {"b": {"n_rows": 3}}}
        trees = {}
        for name, commit, rows in (("golden", "a", 3), ("same", "b", 3), ("changed", "b", 4)):
            root = os.path.join(tmp, name)
            os.makedirs(os.path.join(root, "summary", "qc", "cap"))
            with open(os.path.join(root, "summary", "qc", "cap", "run.json"), "w") as handle:
                handle.write(json.dumps(dict(record, git_commit=commit, inputs={"b": {"n_rows": rows}}), indent=4))
            with open(os.path.join(root, "summary", "table.tsv"), "w") as handle:
                handle.write("a\n")
            trees[name] = root
        status, text = _compare_trees(trees["same"], trees["golden"])
        assert status == 0 and "PASS" in text and "1 run records compared as JSON" in text, text
        status, text = _compare_trees(trees["changed"], trees["golden"])
        assert status == 1 and "keys differ: inputs/b/n_rows" in text, text
        # Any other file is still compared byte for byte.
        with open(os.path.join(trees["same"], "summary", "table.tsv"), "w") as handle:
            handle.write("b\n")
        status, text = _compare_trees(trees["same"], trees["golden"])
        assert status == 1 and "~ summary/table.tsv" in text, text
        # A file named run.json outside summary/qc/ is compared byte for byte too.
        for name, commit in (("golden", "a"), ("changed", "b")):
            os.makedirs(os.path.join(trees[name], "reports"))
            with open(os.path.join(trees[name], "reports", "run.json"), "w") as handle:
                handle.write(json.dumps(dict(record, git_commit=commit)))
        status, text = _compare_trees(trees["changed"], trees["golden"])
        assert "~ reports/run.json" in text and "keys differ: inputs/b/n_rows" in text, text
        # The code keys are skipped; the dictionary copy is compared with the checkout's dictionary.
        import shutil

        for key in qc_run_record.CODE_KEYS:
            assert key in compare_to_golden.RUN_RECORD_SKIPPED_KEYS
        shutil.rmtree(os.path.join(trees["golden"], "reports"))
        for name in ("golden", "same"):
            with open(os.path.join(trees[name], "summary", "table.tsv"), "w") as handle:
                handle.write("a\n")
            with open(os.path.join(trees[name], "summary", "qc", "qc_columns.tsv"), "w") as handle:
                handle.write("an older dictionary\n")
        status, text = _compare_trees(trees["same"], trees["golden"])
        assert status == 1 and "qc_columns.tsv  (differs from the checkout's dictionary)" in text, text
        shutil.copyfile(compare_to_golden.CHECKOUT_DICTIONARY, os.path.join(trees["same"], "summary", "qc", "qc_columns.tsv"))
        status, text = _compare_trees(trees["same"], trees["golden"])
        assert status == 0, text
        assert compare_to_golden.is_dictionary_copy("count_test/summary/qc/qc_columns.tsv")
        assert not compare_to_golden.is_dictionary_copy("summary/qc/cap/qc_columns.tsv")
        is_record = compare_to_golden.is_run_record
        assert is_record("summary/qc/run.json") and is_record("count_test/summary/qc/cap/run.json")
        assert not is_record("reports/run.json") and not is_record("summary/qc/cap/deep/run.json")
        assert not is_record("summary/run.json") and not is_record("summary/qc/cap/run.json.gz")


if __name__ == "__main__":
    tests = [(name, f) for name, f in sorted(globals().items()) if name.startswith("test_")]
    for name, test in tests:
        test()
        print(f"ok   {name}")
    print(f"{len(tests)} tests passed")
