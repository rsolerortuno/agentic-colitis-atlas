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
