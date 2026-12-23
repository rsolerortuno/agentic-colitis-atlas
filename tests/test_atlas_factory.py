"""100% offline tests for Atlas Factory (conversational config drafting, approval gate, build, modular HTML, MCP)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ucatlas.atlas_app import AtlasMCPService, PackageManager, QuestionRequest, ask_atlas
from ucatlas.factory import build_atlas_from_config, draft_atlas_config, validate_atlas_config


def _make_offline_inputs(seed: int = 7) -> dict:
    rng = np.random.default_rng(seed)
    genes = ["MMP3", "CXCL13", "TNFAIP6", "IL6", "STAT1", "PPARG", "AQP8", "CDH1"] + [f"SYN{i}" for i in range(42)]
    cohorts = {}
    for gse, shift in [("GSE90001", 0.0), ("GSE90002", 0.2)]:
        mat = rng.normal(loc=6.0, scale=0.35, size=(len(genes), 12))
        # Strong upregulated genes in cases (cols 0..5) vs controls (cols 6..11)
        for i in range(5):
            mat[i, :6] += 2.6 + shift
        # Strong downregulated genes
        for i in (5, 6, 7):
            mat[i, :6] -= 2.2 + shift
        df = pd.DataFrame(mat, index=genes, columns=[f"S{j}" for j in range(12)])
        cohorts[gse] = {"matrix": df, "case_idx": list(range(6)), "control_idx": list(range(6, 12))}

    ot = {
        "id": "EFO_0000685",
        "name": "rheumatoid arthritis",
        "associatedTargets": {
            "rows": [
                {"score": 0.91, "target": {"approvedSymbol": "IL6"}, "datatypeScores": [{"id": "genetic_association", "score": 0.85}]},
                {"score": 0.78, "target": {"approvedSymbol": "MMP3"}, "datatypeScores": [{"id": "genetic_association", "score": 0.40}]},
                {"score": 0.72, "target": {"approvedSymbol": "CXCL13"}, "datatypeScores": [{"id": "genetic_association", "score": 0.35}]},
            ]
        },
        "knownDrugs": {
            "rows": [
                {"phase": 4, "drug": {"name": "TOCILIZUMAB", "maximumClinicalTrialPhase": 4}, "target": {"approvedSymbol": "IL6"}},
            ]
        },
    }
    uniprot = {
        "IL6": {"gene": "IL6", "accession": "P05231", "protein_name": "Interleukin-6", "url": "https://www.uniprot.org/uniprotkb/P05231"},
        "MMP3": {"gene": "MMP3", "accession": "P08254", "protein_name": "Stromelysin-1", "url": "https://www.uniprot.org/uniprotkb/P08254"},
    }
    return {"cohorts": cohorts, "open_targets": ot, "uniprot": uniprot}


def test_conversational_config_drafting_approval_gate_and_end_to_end_offline_build(tmp_path: Path):
    proj = tmp_path / "ra_factory"
    home = tmp_path / "atlas_home"
    svc = AtlasMCPService(home=home)

    # 1. Conversational iteration 1: draft unapproved config via MCP tool
    d1 = svc.draft_atlas_config(
        dest_dir=str(proj),
        atlas_id="ra_synth",
        disease="rheumatoid arthritis",
        mondo_id="EFO:0000685",
        contrast_label="in RA synovium vs healthy control",
        cohorts=[
            {"gse_id": "GSE90001", "title": "Cohort 1", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        approved=False,
    )
    assert d1["ready_to_build"] is False
    assert d1["validation"]["valid_schema"] is True

    # Build MUST be blocked before human approval
    with pytest.raises(PermissionError, match="Build blocked"):
        build_atlas_from_config(d1["config_path"], offline_inputs=_make_offline_inputs())

    # 2. Conversational iteration 2: user adds 2nd cohort and signs explicit approval
    d2 = svc.draft_atlas_config(
        dest_dir=str(proj),
        atlas_id="ra_synth",
        disease="rheumatoid arthritis",
        mondo_id="EFO:0000685",
        contrast_label="in RA synovium vs healthy control",
        cohorts=[
            {"gse_id": "GSE90001", "title": "Cohort 1", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE90002", "title": "Cohort 2", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        approved=True,
        approved_by="Rafael Soler",
    )
    assert d2["ready_to_build"] is True
    v2 = svc.validate_atlas_config(d2["config_path"])
    assert v2["ready_to_build"] is True and v2["n_cohorts"] == 2

    # 3. Deterministic build -> verify -> render modular report.html -> validate -> install into ATLAS_HOME
    built = build_atlas_from_config(
        d2["config_path"],
        install_home=home,
        offline_inputs=_make_offline_inputs(),
    )
    assert built["package_validation"]["valid"] is True
    assert built["verified_findings_count"] >= 4
    report_html = Path(built["report_html"])
    assert report_html.exists()
    html_text = report_html.read_text(encoding="utf-8")
    assert "Rheumatoid Arthritis Multi-Omics Atlas" in html_text
    assert "TOCILIZUMAB" in html_text
    assert "EV:expression_meta:" in html_text

    # 4. Query newly built atlas via MCP and LangGraph ask_atlas
    atlases = svc.list_atlases()
    assert atlases["all_integrity_ok"] is True
    assert any(a["atlas_id"] == "ra_synth" for a in atlases["atlases"])

    ex = svc.explore_gene("ra_synth", "IL6", limit=10)
    assert ex["found"] is True
    plot = svc.plot_data_gene("ra_synth", "IL6")
    assert plot["found"] is True and len(plot["expression_by_cohort"]) >= 2

    ans = ask_atlas(QuestionRequest(question="What does the atlas show for IL6?", atlas_id="ra_synth"), home=home)
    assert ans.status == "answered"
    assert "IL6" in (ans.answer or "")
    assert "RA synovium" in (ans.answer or "")
    assert ans.citations


def test_custom_weights_total_abstention_and_adaptive_layers_offline(tmp_path: Path):
    """Verify configurable layers, custom weights, 0/4 total abstention, and unified colitis-style HTML."""
    proj = tmp_path / "strict_factory"
    home = tmp_path / "atlas_home"
    svc = AtlasMCPService(home=home)

    # 1. Invalid weights & bounds rejected cleanly by schema
    bad = svc.draft_atlas_config(
        dest_dir=str(proj),
        atlas_id="bad_cfg",
        disease="sample disease",
        mondo_id="MONDO:0001234",
        cohorts=[{"gse_id": "GSE90001", "case_pattern": "RA", "control_pattern": "healthy"}],
        ranking={
            "default_profile": "target",
            "profiles": [{"key": "target", "title": "Bad", "weights": {"unknown_stream": 1.0}}],
        },
        approved=True,
        approved_by="Tester",
    )
    assert bad["ready_to_build"] is False and "error" in bad

    bad_sel = svc.draft_atlas_config(
        dest_dir=str(proj),
        atlas_id="bad_sel",
        disease="sample disease",
        mondo_id="MONDO:0001234",
        cohorts=[{"gse_id": "GSE90001", "case_pattern": "RA", "control_pattern": "healthy"}],
        selection={"min_per_list": 5, "max_per_list": 4},
        approved=True,
        approved_by="Tester",
    )
    assert bad_sel["ready_to_build"] is False and "error" in bad_sel

    # 2. Valid config: disable open_targets & uniprot; add a strict profile that MUST abstain 0/4
    draft = svc.draft_atlas_config(
        dest_dir=str(proj),
        atlas_id="strict_demo",
        disease="sample inflammatory arthritis",
        mondo_id="EFO:0000685",
        contrast_label="in inflamed synovium vs healthy",
        cohorts=[
            {"gse_id": "GSE90001", "title": "Cohort 1", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE90002", "title": "Cohort 2", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers={
            "bulk_expression": {"enabled": True, "notes": "2 synthetic cohorts"},
            "open_targets": {"enabled": False, "notes": "Disabled for minimal-layer test"},
            "uniprot": {"enabled": False, "notes": "Disabled for minimal-layer test"},
            "spatial": {"enabled": False, "notes": "No spatial dataset available"},
        },
        ranking={
            "default_profile": "expr_focus",
            "profiles": [
                {
                    "key": "expr_focus",
                    "title": "Expression-weighted list",
                    "description": "Prioritizes strong replicated RNA changes.",
                    "weights": {"expression": 0.7, "replication": 0.3},
                    "min_score": 0.50,
                    "min_abs_log2fc": 1.0,
                    "min_cohorts_sig": 2,
                },
                {
                    "key": "ultra_strict",
                    "title": "Ultra-strict genetics list (expected 0/4)",
                    "description": "Requires genetic support when Open Targets is disabled.",
                    "weights": {"genetics": 0.6, "expression": 0.4},
                    "require_genetic_support": True,
                    "min_score": 0.90,
                    "min_abs_log2fc": 0.5,
                    "min_cohorts_sig": 2,
                },
            ],
        },
        selection={
            "min_per_list": 0,
            "max_per_list": 4,
            "allow_abstention": True,
            "deduplicate_across_lists": True,
        },
        approved=True,
        approved_by="Rafael Soler",
    )
    assert draft["ready_to_build"] is True
    assert draft["validation"]["active_layers"] == ["bulk_expression"]
    assert "spatial" in draft["validation"]["inactive_layers"]

    built = build_atlas_from_config(
        draft["config_path"],
        install_home=home,
        offline_inputs=_make_offline_inputs(),
    )
    dec_sum = built["decision_summary"]
    assert dec_sum["problems"] == []
    assert dec_sum["per_list"]["expr_focus"] == 4
    assert dec_sum["per_list"]["ultra_strict"] == 0
    assert dec_sum["abstained_per_list"]["ultra_strict"] == 4
    assert dec_sum["abstention_rate"] == 0.5
    assert dec_sum["conditional_coverage"] == 1.0

    # Verify decisions.json was written cleanly
    dec_json = json.loads(Path(built["decisions_json"]).read_text(encoding="utf-8"))
    assert dec_json["summary"]["per_list"]["ultra_strict"] == 0

    # Verify unified colitis-style HTML structure, EV modal, abstention card, and zero broken inactive tabs
    html_text = Path(built["report_html"]).read_text(encoding="utf-8")
    assert "--bg:#fbfbfa" in html_text
    assert 'id="navmenu"' in html_text
    assert 'id="evModalBackdrop"' in html_text
    assert 'id="evlist"' in html_text
    assert "Calibrated abstention (0/4 filled)" in html_text
    assert "insufficient_evidence" in html_text
    # Inactive layers MUST NOT produce empty clinical/proteins tabs
    assert 'id="tab-clinical"' not in html_text
    assert 'id="tab-proteins"' not in html_text
    # Active layers ARE rendered
    assert 'id="tab-overview"' in html_text
    assert 'id="tab-decision"' in html_text
    assert 'id="tab-candidates"' in html_text
    assert 'id="tab-expression"' in html_text
    assert 'id="tab-provenance"' in html_text
