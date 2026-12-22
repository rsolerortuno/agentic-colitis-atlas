"""Offline unit tests for M27 composition/target gate and updated traffic-light rules."""
from __future__ import annotations

from ucatlas.factory.lights import build_candidate_lights
from ucatlas.verify import check_target_gate


def test_target_gate_blocks_target_wording_without_composition() -> None:
    bad_decisions = {
        "composition_active": False,
        "terminology_mode": "candidate_signal",
        "blocks": [
            {
                "key": "target",
                "title": "Convergence target ranking",
                "cards": [{"gene": "MMP3", "profile_title": "Convergence target ranking", "statement": "MMP3 is higher."}],
            }
        ],
    }
    bad_html = '<section id="tab-decision"><h2>Target decision (4/16 slots)</h2></section>'
    res = check_target_gate(bad_decisions, report_html=bad_html, composition_active=False)
    assert res["passed"] is False
    assert len(res["violations"]) >= 2


def test_target_gate_passes_candidate_signal_mode_without_composition() -> None:
    ok_decisions = {
        "composition_active": False,
        "terminology_mode": "candidate_signal",
        "blocks": [
            {
                "key": "target",
                "title": "Convergence candidate signal ranking",
                "cards": [{"gene": "MMP3", "profile_title": "Convergence candidate signal ranking", "statement": "MMP3 is higher."}],
            }
        ],
    }
    ok_html = (
        '<section id="tab-decision">'
        "<h2>Candidate signal decision (4/16 slots)</h2>"
        "<div class='note'>Nominated genes are labeled candidate signal rather than target until composition is checked.</div>"
        "</section>"
    )
    res = check_target_gate(ok_decisions, report_html=ok_html, composition_active=False)
    assert res["passed"] is True
    assert res["violations"] == []


def test_target_gate_unlocks_target_mode_when_composition_active() -> None:
    ok_decisions = {
        "composition_active": True,
        "terminology_mode": "target",
        "blocks": [
            {
                "key": "target",
                "title": "Convergence target ranking",
                "cards": [{"gene": "MMP3", "profile_title": "Convergence target ranking", "statement": "MMP3 is higher."}],
            }
        ],
    }
    ok_html = '<section id="tab-decision"><h2>Target decision (4/16 slots)</h2></section>'
    res = check_target_gate(ok_decisions, report_html=ok_html, composition_active=True)
    assert res["passed"] is True


def test_lights_2of2_sc_replication_composition_and_oa_proteomics_cap() -> None:
    row = {"gene": "MMP3", "meta_log2fc": 2.9, "meta_padj": 1e-4, "n_cohorts_sig": 2, "evidence_id": "EV:expression_meta:1"}
    # 2/2 replicated + intrinsic + healthy proteomics -> green, green, green
    lights_2 = build_candidate_lights(
        row,
        n_cohorts_total=4,
        ot_profile=None,
        optional_records={
            "sc_summary": {
                "MMP3": {
                    "study": "GSE243917+GSE200815+GSE246416",
                    "dominant_lineage": "fibroblast",
                    "dominant_share": 0.92,
                    "atlases_tested": 2,
                    "atlases_agree": 2,
                    "composition_verdict": "intrinsic",
                    "composition_retained": 0.78,
                }
            },
            "proteomics_de": {
                "MMP3": {
                    "study": "PXD027703",
                    "contrast": "ra_vs_oa",
                    "control_type": "disease_control",
                    "effect_value": 1.4,
                    "effect_unit": "log2_ratio",
                }
            },
        },
    )
    by_crit = {lt["criterion"]: lt for lt in lights_2}
    assert by_crit["Single-cell"]["state"] == "green"
    assert by_crit["Composition"]["state"] == "green"
    # OA control must cap Proteomics at amber even when agreeing in direction!
    assert by_crit["Proteomics"]["state"] == "amber"
    assert "OA" in by_crit["Proteomics"]["explanation"]

    # Single-atlas sc_summary + composition influx -> amber, red
    lights_1 = build_candidate_lights(
        row,
        n_cohorts_total=4,
        ot_profile=None,
        optional_records={
            "sc_summary": {
                "MMP3": {
                    "study": "GSE243917",
                    "dominant_lineage": "fibroblast",
                    "dominant_share": 0.92,
                    "atlases_tested": 1,
                    "atlases_agree": 1,
                    "composition_verdict": "composition",
                    "composition_retained": 0.05,
                }
            },
        },
    )
    by_crit_1 = {lt["criterion"]: lt for lt in lights_1}
    assert by_crit_1["Single-cell"]["state"] == "amber"
    assert by_crit_1["Composition"]["state"] == "red"
