"""B15: the committed report is what the templates and the data produce (a review found it one render behind a document it embeds)."""
import pytest

from ucatlas.paths import PROCESSED, ROOT

pytestmark = pytest.mark.skipif(not (PROCESSED / "validation_shortlist.parquet").exists(), reason="needs the processed data of a full local workspace")


def test_the_committed_report_is_a_fresh_render(tmp_path):
    from ucatlas.render import render
    out = render(ROOT / "runs" / "2026-11-28" / "findings.json", out=tmp_path / "report.html")
    assert out.read_bytes() == (ROOT / "reports" / "uc_report.html").read_bytes(), "re-render the report (scripts/render.py 2026-11-28) and commit it"
