"""Check drop-test records for presence even when their content can vary."""

from pathlib import Path
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory


def test_record_presence():
    compare = Path(__file__).resolve().parents[2] / "workflow/scripts/compare_to_golden.py"
    with TemporaryDirectory() as folder:
        actual, golden = Path(folder, "actual"), Path(folder, "golden")
        record = Path("drop_test/capture/counts.json")
        for root in (actual, golden):
            (root / record.parent).mkdir(parents=True)
        (golden / record).write_text('{"size_bytes": 100}')
        cmd = [executable, compare, actual, golden]
        missing = run(cmd, capture_output=True, text=True)
        assert missing.returncode == 1 and str(record) in missing.stdout
        (actual / record).write_text('{"size_bytes": 101}')
        run(cmd, check=True)


if __name__ == "__main__":
    test_record_presence()
