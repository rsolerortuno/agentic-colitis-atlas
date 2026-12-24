"""B15: the published report says what colocalising means."""
from pathlib import Path

REPORT = Path(__file__).resolve().parents[1] / "reports" / "uc_report.html"


def test_the_report_defines_colocalising():
    t = REPORT.read_text(encoding="utf-8")
    assert "coloc H4) of at least 0.8, or a colocalisation CLPP of at least 0.01" in t
