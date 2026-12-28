import runpy
from pathlib import Path

import pytest

from ucatlas import publication as pub


@pytest.mark.skipif(not (pub.ROOT / "data" / "graph" / "kg.sqlite").exists() or not (pub.ROOT / "data" / "processed" / "validation_shortlist.parquet").exists(),
                    reason="the archived run is rendered again for it: needs the graph and the processed data of a full local workspace")
def test_archived_review_sheet(tmp_path):
    cases = runpy.run_path(str(pub.ROOT / "scripts/audit_claims.py"))["cases"]
    records = list(cases(tmp_path))
    assert len(records) == 6 and len({r["location"] for r in records}) == 5
    assert all(r["cited"] and not r["eligible_for_blind_test"] for r in records)
    report = (tmp_path / "archived_report.html").read_text(encoding="utf8")      # the report of the archived run 2026-11-28 (the published report is now the run X6c)
    assert pub.SCOPE in report
    assert "expert review" not in report.lower()
    assert "THIRD_PARTY_NOTICES.md" in report
    assert all(before not in report for before, _ in pub.EDITS)
    assert pub.editorial_view("other", "other-run") == "other"


def test_preview_is_limited():
    preview = runpy.run_path(str(pub.ROOT / "scripts/public_summary.py"))["summary"]()
    for forbidden in ("<script", "base64,", "<img", "AlphaGenome", "runs/", "viewer.b64"):
        assert forbidden not in preview
    assert preview.count("<tr>") == 34
