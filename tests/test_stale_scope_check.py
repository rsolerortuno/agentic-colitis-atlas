"""Regression tests for M39 stale-cohort scope verification in semantic.py / verify.py."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from ucatlas import semantic, verify
from ucatlas.graph import GraphStore, evidence_id
from ucatlas.paths import GRAPH_DB, ROOT


def _make_toy_store(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(verify, "resolve_gene", lambda g: g)
    st = GraphStore(tmp_path / "kg.sqlite")
    monkeypatch.setattr("ucatlas.graph.GraphStore", lambda: st)
    monkeypatch.setattr("ucatlas.semantic._DRUGS", None)
    with st.batch():
        st.add_node("gene:CXCL8", "Gene", "CXCL8")
        st.add_node("MONDO:0005101", "Disease", "ulcerative colitis")
        ev_gse = st.add_evidence(
            evidence_id("omics_de", "GSE16879", "uc_vs_control", "CXCL8"),
            "omics_de",
            "DATASET:GSE16879",
            gene="CXCL8",
            cohort="GSE16879",
            contrast="uc_vs_control",
            layer="rna",
            log2fc=6.49,
            padj=0.017,
            significant=True,
        )
        ev_msccr = st.add_evidence(
            evidence_id("omics_de", "GSE193677", "inflamed_vs_control", "CXCL8"),
            "omics_de",
            "DATASET:GSE193677",
            gene="CXCL8",
            cohort="GSE193677",
            contrast="inflamed_vs_control",
            layer="rna",
            log2fc=3.80,
            padj=1e-20,
            significant=True,
        )
        ev_meta = st.add_evidence(
            evidence_id("expression_meta", "CXCL8"),
            "expression_meta",
            "DATASET:META",
            gene="CXCL8",
            layer="rna",
            log2fc=3.69,
            padj=3.14e-33,
            significant=True,
        )
        for ev in (ev_gse, ev_msccr, ev_meta):
            st.add_claim("gene:CXCL8", "upregulated_in", "MONDO:0005101", ev)
    return st, ev_gse, ev_msccr, ev_meta


def test_stale_generalization_from_single_cohort_is_rejected(tmp_path: Path, monkeypatch):
    st, ev_gse, _, _ = _make_toy_store(tmp_path, monkeypatch)
    v = verify.Verifier(store=st)
    # General UC mucosa claim citing only single-cohort GSE16879 without naming GSE16879 -> MUST FAIL
    out, log = v.check_statement({
        "gene": "CXCL8",
        "statement": "CXCL8 is significantly higher in UC mucosa (log2FC 6.49, padj 0.017).",
        "evidence_ids": [ev_gse],
    })
    assert out is None
    assert log.get("scope_mismatch")
    assert "GSE16879" in log["scope_mismatch"]


def test_meta_analysis_claim_citing_only_omics_de_is_rejected(tmp_path: Path, monkeypatch):
    st, ev_gse, _, _ = _make_toy_store(tmp_path, monkeypatch)
    v = verify.Verifier(store=st)
    # Mirrors live pilot stale_rep1 bypass: names GSE16879 but invokes meta_analysis/pooled without expression_meta
    out, log = v.check_statement({
        "gene": "CXCL8",
        "statement": "meta_analysis returned a single-cohort GSE16879 record, not a pooled estimate: log2FC=6.49, padj=0.017.",
        "evidence_ids": [ev_gse],
    })
    assert out is None
    assert log.get("scope_mismatch")
    assert "expression_meta" in log["scope_mismatch"]


def test_properly_attributed_single_cohort_or_meta_passes(tmp_path: Path, monkeypatch):
    st, ev_gse, ev_msccr, ev_meta = _make_toy_store(tmp_path, monkeypatch)
    v = verify.Verifier(store=st)

    # Naming the cohort explicitly (accession or alias) passes
    ok1, log1 = v.check_statement({
        "gene": "CXCL8",
        "statement": "In GSE16879, CXCL8 is significantly higher in UC mucosa (log2FC 6.49, padj 0.017).",
        "evidence_ids": [ev_gse],
    })
    assert ok1 is not None and not log1.get("scope_mismatch"), log1

    ok2, log2 = v.check_statement({
        "gene": "CXCL8",
        "statement": "In MSCCR, CXCL8 is higher in inflamed mucosa (log2FC 3.80).",
        "evidence_ids": [ev_msccr],
    })
    assert ok2 is not None and not log2.get("scope_mismatch"), log2

    # General UC mucosa claim citing expression_meta passes
    ok3, log3 = v.check_statement({
        "gene": "CXCL8",
        "statement": "CXCL8 is significantly higher in UC mucosa (log2FC 3.69, padj 3.14e-33).",
        "evidence_ids": [ev_meta],
    })
    assert ok3 is not None and not log3.get("scope_mismatch"), log3


@pytest.mark.skipif(not GRAPH_DB.exists() or GRAPH_DB.stat().st_size == 0, reason="Local kg.sqlite required")
def test_zero_false_alarms_on_archived_2026_11_28_findings():
    rep = verify.verify_final(ROOT / "runs" / "2026-11-28" / "findings.json", write=False)
    assert rep["statements"] == 140
    assert rep["unsupported"] == 0, rep["detail"]
    assert rep["stale"] == 0


def test_drug_pattern_does_not_create_missing_kg_db(tmp_path: Path, monkeypatch):
    missing_db = tmp_path / "nonexistent" / "kg.sqlite"
    monkeypatch.setattr("ucatlas.paths.GRAPH_DB", missing_db)
    monkeypatch.setattr(semantic, "_DRUGS", None)
    pat = semantic._drug_pattern()
    assert pat is not None
    assert not missing_db.exists()
