"""B15: the committed report is what the templates and the data produce (a review found it one render behind a document it embeds)."""
import pytest

from ucatlas.paths import PROCESSED, ROOT

pytestmark = pytest.mark.skipif(not (PROCESSED / "validation_shortlist.parquet").exists(), reason="needs the processed data of a full local workspace")


def test_the_committed_report_is_a_fresh_render(tmp_path):
    from ucatlas.render import render
    from ucatlas.runs import PUBLISHED_RUN
    out = render(ROOT / "runs" / PUBLISHED_RUN / "findings.json", out=tmp_path / "report.html")
    assert out.read_bytes() == (ROOT / "reports" / "uc_report.html").read_bytes(), "re-render the report (scripts/render.py 2026-12-26_v2decision1c) and commit it"


def test_the_published_report_is_the_complete_run_with_five_per_list_and_counts_the_dropped_findings_apart():
    """The published report is the run X6c (runs.PUBLISHED_RUN): five genes per list, no failure in the retained text, and the findings the checks dropped before assembly counted apart."""
    import json
    from ucatlas.runs import PUBLISHED_RUN
    html = (ROOT / "reports" / "uc_report.html").read_text(encoding="utf-8")
    v = json.loads((ROOT / "runs" / PUBLISHED_RUN / "verification_final.json").read_text(encoding="utf-8"))
    dropped = sum(1 for d in v["detail"] if str(d.get("location", "")).startswith("dropped earlier"))
    assert dropped > 0 and v["unsupported"] - dropped == 0, "the failures of the run are the findings dropped before assembly, none in the retained text"
    assert "Five genes from each of the first four lists" in html and "Four genes from each" not in html
    assert f"{dropped} findings of the specialists dropped by the checks before the text was assembled" in html
    assert "Reviewer (Claude Sonnet 5.5): " in html      # the reviewer is the expert-reviewer agent of the run, whose session used one model only
    assert "0 unsupported" in html and "No failures detected by the automatic checks in the retained text" in html
