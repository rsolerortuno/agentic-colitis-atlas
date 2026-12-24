"""B15: the published report says what colocalising means."""
from pathlib import Path

REPORT = Path(__file__).resolve().parents[1] / "reports" / "uc_report.html"


def test_the_report_defines_colocalising():
    t = REPORT.read_text(encoding="utf-8")
    assert "coloc H4) of at least 0.8, or a colocalisation CLPP of at least 0.01" in t


def test_the_report_shows_the_sensitivity_of_the_splicing_layers_to_heterogeneity():
    t = REPORT.read_text(encoding="utf-8")
    assert "Sensitivity to heterogeneity and pleiotropy (added after a review)" in t and "GPR35, IRF5, NPIPA3, ZNF300" in t


def test_the_report_shows_the_random_effects_result_of_the_v3_layers():
    t = REPORT.read_text(encoding="utf-8")
    assert "Still significant with random effects (B15)" in t and "23 of the 64 significant plasma proteins stay at q &lt; 0.05" in t


def test_the_agents_tab_shows_the_k20_comparison_with_its_model_caveat():
    t = REPORT.read_text(encoding="utf-8")
    assert "The same comparison at 20 targets (added in Block 15)" in t and "Sonnet 5.5 as the orchestrator" in t
    assert "Reading rule, fixed beforehand" in t and "of the 20 targets of each run are in the composition-confounded set" in t
