"""Unit tests for calibrated abstention in decision.py and verify.py."""
import json
from pathlib import Path

import pytest

from ucatlas import decision, verify
from ucatlas.graph import GraphStore, evidence_id


@pytest.fixture(autouse=True)
def _four_slots_per_list(monkeypatch):
    """These tests were written for the rule of the run of 2026-11-28, four genes per list (decision.FROZEN_PER_LIST); the live rule has its own test at the end."""
    monkeypatch.setattr(decision, "PER_LIST", decision.FROZEN_PER_LIST)


def _fake_pool(per_list=None):
    return {
        "first_in_class": [{"gene": f"FIC{i}"} for i in range(1, 6)],
        "known": [{"gene": f"KWN{i}"} for i in range(1, 6)],
        "repurposing": [{"gene": f"REP{i}"} for i in range(1, 6)],
        "genetic": [{"gene": f"GEN{i}"} for i in range(1, 6)],
    }


def _mk_target(gene: str, lst: str) -> dict:
    return {"gene": gene, "list": lst, "rationale": f"{gene} is supported.", "evidence_ids": [f"EV:test:{gene}"]}


def test_full_nomination_4_of_4_per_list(monkeypatch):
    monkeypatch.setattr(decision, "pool", _fake_pool)
    monkeypatch.setattr(decision, "_clinical_genes", lambda: set())
    targets = [
        _mk_target(f"{prefix}{i}", lst)
        for lst, prefix in [("first_in_class", "FIC"), ("known", "KWN"), ("repurposing", "REP"), ("genetic", "GEN")]
        for i in range(1, 5)
    ]
    res = decision.check({"targets": targets})
    assert res["problems"] == []
    assert res["chosen"] == 16
    assert res["abstained_slots"] == 0
    assert res["abstention_rate"] == 0.0
    assert res["conditional_coverage"] == 1.0


def test_partial_abstention_2_nominated_2_abstained(monkeypatch):
    monkeypatch.setattr(decision, "pool", _fake_pool)
    monkeypatch.setattr(decision, "_clinical_genes", lambda: set())
    targets = (
        [_mk_target(f"FIC{i}", "first_in_class") for i in (1, 2)]
        + [_mk_target(f"KWN{i}", "known") for i in range(1, 5)]
        + [_mk_target(f"REP{i}", "repurposing") for i in range(1, 5)]
        + [_mk_target(f"GEN{i}", "genetic") for i in range(1, 5)]
    )
    abstentions = [
        {
            "list": "first_in_class",
            "status": "insufficient_evidence",
            "slots": 2,
            "reason": "Only two candidates pass protein replication and vital-organ safety thresholds.",
            "missing_evidence": "proteomics and safety replication for remaining pool genes",
        }
    ]
    res = decision.check({"targets": targets, "abstentions": abstentions})
    assert res["problems"] == []
    assert res["chosen"] == 14
    assert res["abstained_slots"] == 2
    assert res["abstained_per_list"]["first_in_class"] == 2
    assert res["abstention_rate"] == round(2 / 16, 4)
    assert res["conditional_coverage"] == 1.0


def test_total_abstention_0_of_4_valid(monkeypatch):
    monkeypatch.setattr(decision, "pool", _fake_pool)
    monkeypatch.setattr(decision, "_clinical_genes", lambda: set())
    abstentions = [
        {
            "list": lst,
            "status": "insufficient_evidence",
            "slots": 4,
            "reason": f"No candidates in {lst} meet independent replication and direction criteria.",
        }
        for lst in ("first_in_class", "known", "repurposing", "genetic")
    ]
    res = decision.check({"targets": [], "abstentions": abstentions})
    assert res["problems"] == []
    assert res["chosen"] == 0
    assert res["abstained_slots"] == 16
    assert res["abstention_rate"] == 1.0
    assert res["conditional_coverage"] is None


def test_abstention_rejected_when_missing_reason_or_wrong_status(monkeypatch):
    monkeypatch.setattr(decision, "pool", _fake_pool)
    monkeypatch.setattr(decision, "_clinical_genes", lambda: set())
    targets = [
        _mk_target(f"{prefix}{i}", lst)
        for lst, prefix in [("known", "KWN"), ("repurposing", "REP"), ("genetic", "GEN")]
        for i in range(1, 5)
    ] + [_mk_target("FIC1", "first_in_class"), _mk_target("FIC2", "first_in_class")]

    # Empty reason & wrong status must fail both abstention validation and slot accounting
    bad = decision.check({
        "targets": targets,
        "abstentions": [
            {"list": "first_in_class", "status": "insufficient_evidence", "slots": 1, "reason": "short"},
            {"list": "first_in_class", "status": "skipped", "slots": 1, "reason": "Valid length but invalid status"},
        ],
    })
    assert any("reason is missing or too short" in p for p in bad["problems"])
    assert any("status must be 'insufficient_evidence'" in p for p in bad["problems"])
    assert any("first_in_class: 2 genes chosen + 0 abstained" in p for p in bad["problems"])


def test_abstention_with_invalid_evidence_id_flagged_in_verify_final(tmp_path, monkeypatch):
    st = GraphStore(tmp_path / "kg.sqlite")
    ev_ok = evidence_id("omics_de", "FIC1", "rna")
    with st.batch():
        st.add_node("gene:FIC1", "Gene", "FIC1")
        st.add_node("MONDO:0005101", "Disease", "ulcerative colitis")
        st.add_evidence(ev_ok, "omics_de", "DATASET:TOY", gene="FIC1", layer="rna", log2fc=2.0, padj=1e-5, significant=True)
        st.add_claim("gene:FIC1", "upregulated_in", "MONDO:0005101", ev_ok)

    monkeypatch.setattr(verify, "GraphStore", lambda: st)
    monkeypatch.setattr("ucatlas.graph.GraphStore", lambda: st)
    monkeypatch.setattr(verify, "resolve_gene", lambda g: g)
    monkeypatch.setattr(decision, "pool", lambda per_list=None: {"first_in_class": [{"gene": "FIC1"}], "known": [], "repurposing": [], "genetic": []})
    monkeypatch.setattr(decision, "_clinical_genes", lambda: set())

    findings_path = tmp_path / "findings.json"
    findings_path.write_text(json.dumps({
        "agent_findings": {},
        "narrative": {"summary": [], "sections": {}, "limitations": []},
        "targets": [],
        "abstentions": [{
            "list": "first_in_class",
            "status": "insufficient_evidence",
            "slots": 1,
            "reason": "Evidence is insufficient to nominate FIC1 as a target.",
            "evidence_ids": ["EV:nonexistent:deadbeef"],
        }],
    }), encoding="utf-8")
    rep = verify.verify_final(findings_path)
    assert rep["unsupported"] == 1
    assert rep["detail"][0]["location"] == "abstentions[0]"
    assert rep["decision"]["abstention_rate"] == 1.0


def test_the_live_rule_asks_for_five_per_list_and_a_run_keeps_the_rule_it_was_made_under(monkeypatch):
    monkeypatch.setattr(decision, "PER_LIST", 5)
    monkeypatch.setattr(decision, "pool", _fake_pool)
    monkeypatch.setattr(decision, "_clinical_genes", lambda: set())
    lists = [("first_in_class", "FIC"), ("known", "KWN"), ("repurposing", "REP"), ("genetic", "GEN")]
    five = [_mk_target(f"{prefix}{i}", lst) for lst, prefix in lists for i in range(1, 6)]
    four = [t for t in five if not t["gene"].endswith("5")]
    live = decision.check({"targets": five})
    assert live["problems"] == [] and live["chosen"] == 20 and live["slots_total"] == 20
    assert "first_in_class: 4 genes chosen + 0 abstained = 4, 5 slots required" in decision.check({"targets": four})["problems"]
    old = decision.check({"targets": four}, per_list=4)         # the run of 2026-11-28 is checked against the rule it records
    assert old["problems"] == [] and old["slots_total"] == 16 and "up to 4 genes" in old["rule"]
    assert decision.check({"targets": five}, per_list=4)["problems"], "five genes are too many under the rule of four"
    assert "up to 5 genes" in decision.RULE_TEXT and decision.rule_text(4) != decision.rule_text(5)
    assert decision.view({"targets": five}, per_list=4)["per_list"] == 4 and decision.view({"targets": five})["per_list"] == 5
