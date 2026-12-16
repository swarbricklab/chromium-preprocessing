"""Check both levels of the fixture reports, which vary between runs."""

import csv
import sys
from pathlib import Path
from urllib.parse import quote


def check_page(path, mode, detail):
    html = path.read_text(encoding="utf-8")
    assert 'id="analysis_dirs_wrapper"' not in html, path
    assert 'id="drop_test_rank"' in html, path
    assert 'id="cellranger-count-bcrank-plot"' not in html, path
    assert ('id="drop_test_correlations"' in html) == detail, path
    assert html.count('id="dt-explore"') == 1, path
    assert html.count('id="dt-profile"') == 1, path
    assert ('id="drop_test_cell_scatter"' in html) == detail, path
    assert ('id="drop_test_cohort"' in html) != detail, path
    if detail:
        assert 'id="drop_test_types"' in html and 'id="drop_test_shares"' in html, path
    else:
        assert 'id="dt-bars"' in html and 'id="drop_test_composition"' not in html, path
        assert ('id="drop_test_covariation"' in html) == (mode == "count"), path
        assert 'id="drop_test_mito_distribution"' in html, path
    assert ('id="cellranger"' in html) == (mode == "count"), path
    if mode == "count":
        assert html.index('id="cellranger"') < html.index('id="drop_test_capture"'), path
    return html


if __name__ == "__main__":
    mode, results = sys.argv[1:]
    folder = Path(results, "reports", "multiqc")
    cohort = check_page(folder / "multiqc_report.html", mode, detail=False)
    with open(f"config/tests/{mode}/captures.csv", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            capture = row["capture"]
            assert f'href="captures/{quote(capture)}.html"' in cohort, capture
            page = check_page(folder / "captures" / f"{capture}.html", mode, detail=True)
            assert 'href="../multiqc_report.html"' in page, capture
