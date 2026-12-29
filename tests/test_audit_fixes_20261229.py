"""Regression tests for the 2026-12-29 scientific integrity audit fixes (Colitis).

Covers:
- AlphaGenome Atlas exact track selection, cell-line exclusion, and persisted track-group recording.
- Contradiction-aware structured QA grading (v2) and 8-cohort v4 reference snapshot (keeping historical qa.yaml untouched).
- HGNC previous-symbol alias resolution (IL8 -> CXCL8) in the standalone read-only MCP package server.
- Persistence of duplicates_removed counts in verify_agents() and verify_final().
- Per-transcript SHA-256 and byte-size traceability in X5 audit_tool_replies.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

from ucatlas import alphagenome_uc as ag
from ucatlas import qa, semantic, verify
from ucatlas.atlas_app import mcp_server as M
from ucatlas.atlas_app import packages as P
from ucatlas.atlas_app.contracts import SUPPORTED_SCHEMA_VERSION
from ucatlas.graph import GraphStore
from ucatlas.paths import GRAPH_DB, PROCESSED, ROOT


def test_alphagenome_track_selection_excludes_cell_lines_and_records_exact_names(tmp_path: Path):
    meta = pd.DataFrame({
        "track_id": ["T1", "T2", "T3", "T4", "T5", "T6", "T7"],
        "biosample_name": [
            "colonic mucosa",
            "transverse colon",
            "Caco-2 colon carcinoma cell line",
            "primary T cell",
            "Jurkat T cell leukemia",
            "CD14-positive monocyte",
            "HepG2 liver cell line",
        ],
    })
    sel = ag.select_atlas_tracks(meta)
    assert sel["colon tissue"]["biosample_names"] == ["colonic mucosa", "transverse colon"]
    assert sel["colon tissue"]["track_ids"] == ["T1", "T2"]
    assert sel["blood T cells"]["biosample_names"] == ["primary T cell"]
    assert sel["blood T cells"]["track_ids"] == ["T4"]
    assert sel["blood monocytes"]["biosample_names"] == ["CD14-positive monocyte"]
    assert sel["blood monocytes"]["track_ids"] == ["T6"]

    out_path = tmp_path / "atlas_track_groups.json"
    saved = ag.record_atlas_track_groups(meta, out_path=out_path)
    assert out_path.is_file()
    loaded = json.loads(out_path.read_text(encoding="utf-8"))
    assert loaded["groups"] == saved["groups"]
    assert "Jurkat T cell leukemia" not in loaded["groups"]["blood T cells"]["biosample_names"]
    assert "Caco-2 colon carcinoma cell line" not in loaded["groups"]["colon tissue"]["biosample_names"]


def test_structured_qa_rejects_contradictions_and_preserves_concise_negatives():
    # Contradictory direction statements must be rejected
    r1 = qa.grade_answer_structured("CA9 decreased, not increased", {"expected_direction": "up"})
    assert not r1["correct"] and r1["reasons"]

    # Wrong rank-1 gene with negated target must be rejected
    r2 = qa.grade_answer_structured("EGFR ranks first, not CA9", {"expected_top_gene": "CA9"})
    assert not r2["correct"] and r2["reasons"]

    # Sign/numeric contradiction must be rejected even when direction word matches
    r3 = qa.grade_answer_structured(
        "AQP8 decreased, log2FC = +9.0",
        {"expected_direction": "down", "expected_numeric": {"value": -5.763, "tol": 0.2}},
    )
    assert not r3["correct"] and len(r3["reasons"]) >= 2

    # Valid structured answer passes
    r4 = qa.grade_answer_structured(
        "AQP8 is decreased in UC biopsies (log2FC = -5.76).",
        {"expected_direction": "down", "expected_numeric": {"value": -5.763, "tol": 0.2}},
    )
    assert r4["correct"], r4["reasons"]

    # Concise 'No' is accepted when expected_boolean is False
    r5 = qa.grade_answer_structured("No", {"expected_boolean": False})
    assert r5["correct"], r5["reasons"]


@pytest.mark.skipif(not (PROCESSED / "meta.parquet").exists(), reason="Needs local processed meta.parquet")
def test_v4_eight_cohort_reference_checks_separate_from_historical_five_cohort_qa():
    ref = qa.v4_reference_checks()
    assert ref["LCN2"]["n_cohorts"] == 8
    assert ref["LCN2"]["n_sig_up"] == 7
    assert abs(ref["AQP8"]["meta_log2fc"] - (-5.7633)) < 1e-3
    assert abs(ref["HMGCS2"]["meta_log2fc"] - (-4.0390)) < 1e-3
    assert ref["convergence_rank1"]["gene"] == "CXCR2"
    assert abs(ref["convergence_rank1"]["score"] - 6.5952) < 1e-3


def test_atlas_app_resolves_hgnc_previous_symbols_without_fabricating(tmp_path: Path):
    src = tmp_path / "src_alias"
    src.mkdir()
    st = GraphStore(src / "kg.sqlite")
    st.add_node("HGNC:6025", "Gene", "CXCL8", symbol="CXCL8")
    st.add_node("DISEASE:UC", "Disease", "ulcerative colitis")
    ev = "EV:expression_meta:cxcl8alias1"
    st.add_evidence(
        ev, "expression_meta", "DATASET:META", date="2026-11-28",
        gene="CXCL8", layer="rna", log2fc=3.69, padj=3.14e-33, significant=True,
    )
    st.add_claim("HGNC:6025", "upregulated_in", "DISEASE:UC", ev)
    st.conn.commit()
    st.conn.close()
    (src / "chunks.json").write_text("[]", encoding="utf-8")
    P._write_manifest(
        src,
        {
            "atlas_id": "alias_uc",
            "title": "Alias test UC",
            "version": "1.0.0",
            "schema_version": SUPPORTED_SCHEMA_VERSION,
            "disease": "ulcerative colitis",
            "contrast_label": "inflamed vs control",
            "is_synthetic": True,
            "redistributable": True,
            "license": "MIT",
            "provenance": "synthetic test",
        },
        ["kg.sqlite", "chunks.json"],
    )
    pm = P.PackageManager(home=tmp_path / "home")
    pm.install("alias_uc", source=src)
    svc = M.AtlasMCPService(home=tmp_path / "home")

    # IL8 resolves explicitly to CXCL8
    res = svc.explore_gene("alias_uc", "IL8", limit=5)
    assert res["found"] is True and res["count"] == 1
    assert res["resolved_gene"] == "CXCL8" and res["alias_resolved"] is True

    # plot_data_gene also resolves IL8 -> CXCL8 explicitly
    pdata = svc.plot_data_gene("alias_uc", "IL8")
    assert pdata["found"] is True and pdata["resolved_gene"] == "CXCL8" and pdata["alias_resolved"] is True

    # Nonexistent gene never fabricates
    missing = svc.explore_gene("alias_uc", "FAKEGENE999")
    assert missing["found"] is False and missing["count"] == 0 and "resolved_gene" not in missing


def test_verify_persists_duplicates_removed_in_agents_and_final(tmp_path: Path, monkeypatch):
    st = GraphStore(tmp_path / "kg.sqlite")
    ev = "EV:expression_meta:dupcheck01"
    with st.batch():
        st.add_node("HGNC:1", "Gene", "SERPINB5")
        st.add_node("MONDO:0005101", "Disease", "ulcerative colitis")
        st.add_evidence(
            ev, "expression_meta", "DATASET:META", date="2026-11-28",
            gene="SERPINB5", layer="rna", log2fc=3.007, padj=1.19e-30, i2=0.82, significant=True,
        )
        st.add_claim("HGNC:1", "upregulated_in", "MONDO:0005101", ev)
    monkeypatch.setattr(verify, "GraphStore", lambda: st)
    monkeypatch.setattr(verify.provenance, "run_store", lambda _d: st)
    monkeypatch.setattr(verify.provenance, "load_basis", lambda _d: None)
    monkeypatch.setattr(verify, "resolve_gene", lambda g: g)
    monkeypatch.setattr("ucatlas.semantic._DRUGS", None)

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    claim = {"evidence_id": ev, "field": ["i2"], "display": "0.82", "unit": "native"}
    ann = semantic.numeric_claim_text(claim, st.get_evidence([ev])[0])
    stmt = {
        "gene": "SERPINB5",
        "statement": f"SERPINB5 heterogeneity is 0.82 {ann}.",
        "evidence_ids": [ev],
        "numeric_claims": [claim],
    }
    (run_dir / "agent_expression.json").write_text(json.dumps({"findings": [stmt]}), encoding="utf-8")
    rep_agents = verify.verify_agents(run_dir)
    assert rep_agents["agents"]["agent_expression.json"]["duplicates_removed"] == 1
    assert rep_agents["duplicates_removed_total"] == 1

    findings = {"agent_findings": {"expression": {"findings": [stmt]}}, "narrative": {"summary": [], "sections": {}}, "targets": []}
    fpath = run_dir / "findings.json"
    fpath.write_text(json.dumps(findings), encoding="utf-8")
    rep_final = verify.verify_final(fpath, write=False)
    assert rep_final["duplicates_removed"] == 1
    assert not (run_dir / "verification_final.json").exists()


def test_audit_tool_replies_records_transcript_sha256_and_policy(tmp_path: Path):
    spec = importlib.util.spec_from_file_location("audit_tool_replies_uc", ROOT / "scripts" / "audit_tool_replies.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    class _DummyBlinder:
        def blind_obj(self, obj):
            return obj

        def blind_text(self, s):
            return s

        def encode_gene(self, g):
            return g

    tdir = tmp_path / "2026-12-26_v2blind1" / "transcripts"
    tdir.mkdir(parents=True)
    tfile = tdir / "omics-agent.jsonl"
    tfile.write_text(
        json.dumps({"message": {"content": [{"type": "tool_use", "id": "t1", "name": "mcp__omics-mcp__meta_analysis"}]}}) + "\n"
        + json.dumps({"message": {"content": [{"type": "tool_result", "tool_use_id": "t1", "content": "{\"gene\":\"GENE_00001\"}"}]}}) + "\n",
        encoding="utf-8",
    )
    res = mod.audit(_DummyBlinder(), [tfile])
    assert res["exposed_replies"] == 0 and res["tool_replies"] == 1
    entry = res["per_transcript"][0]
    assert entry["run"] == "2026-12-26_v2blind1"
    assert len(entry["sha256"]) == 64 and entry["bytes"] == tfile.stat().st_size
    assert "outside git" in res["transcript_archive_policy"]
