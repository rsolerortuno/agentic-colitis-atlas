"""Adversarial TDD tests for Round 4 (Codex review fixes) — Colitis.

Tests structured QA v2 (numeric context/conflict, symmetric boolean, ranking subject/position/polarity,
unicode/scientific notation, multi-subject/context shifts), real QA v2 integration (evals/qa_v2.yaml,
grade_answers_v2, run_qa structured mode while keeping legacy qa.yaml untouched), and extended HGNC
alias & standalone package edge cases.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from ucatlas import qa
from ucatlas.atlas_app import mcp_server as M
from ucatlas.atlas_app import packages as P
from ucatlas.atlas_app.contracts import SUPPORTED_SCHEMA_VERSION
from ucatlas.graph import GraphStore
from ucatlas.paths import ROOT


# ------------------------------------------------------------------ Bug 1: Conflicting numeric values & context
def test_codex_bug1_rejects_conflicting_numeric_values_in_same_context():
    # Exact Codex counterexample
    r = qa.grade_answer_structured(
        "AQP8 decreased, log2FC = -5.76 and log2FC = -99.",
        {"expected_direction": "down", "expected_numeric": {"value": -5.76, "tol": 0.01}},
    )
    assert not r["correct"], r

    # Generalised alternative phrasings / conflicting numbers / ambiguous "or"
    for ans in (
        "HMGCS2 is downregulated (log2FC = -4.04; also reported as log2FC = -0.50).",
        "AQP8 log2FC is −5.76 or −1.20 in UC biopsies.",
        "AQP8 decreased with log2FC = -5.76e0 and log2FC = -1.5e1.",
        "In the meta-analysis AQP8 log2FC = -12.4, whereas in GSE16879 log2FC = -5.76.",
    ):
        spec = {
            "expected_direction": "down",
            "expected_numeric": {"value": -5.76 if "AQP8" in ans else -4.04, "tol": 0.05, "context": "meta" if "meta-analysis" in ans else None},
        }
        res = qa.grade_answer_structured(ans, spec)
        assert not res["correct"], (ans, res)


def test_numeric_context_distinguishes_ci_other_metrics_unicode_and_scientific_notation():
    spec = {"expected_direction": "down", "expected_numeric": {"value": -5.763, "tol": 0.05}}

    # Valid with 95% CI, padj, Unicode minus, and scientific notation
    for ans in (
        "AQP8 decreased in UC biopsies: log2FC = −5.76 (95% CI [−6.12, −5.40], padj = 1.2e-30, I2 = 0.71).",
        "AQP8 is downregulated with log2FC = -5.76e0 (p = 3.4e-25 across 8 cohorts).",
        "AQP8 meta-analysis log2FC = -5.76; in cohort GSE16879 log2FC = -3.10.",
    ):
        s = dict(spec)
        if "GSE16879" in ans:
            s = {"expected_direction": "down", "expected_numeric": {"value": -5.763, "tol": 0.05, "context": "meta"}}
        res = qa.grade_answer_structured(ans, s)
        assert res["correct"], (ans, res)

    # Wrong gene attribution must fail
    res_wrong_gene = qa.grade_answer_structured(
        "LCN2 has log2FC = -5.76 while AQP8 has log2FC = +2.10.",
        {"expected_subject": "AQP8", "expected_direction": "down", "expected_numeric": {"value": -5.763, "tol": 0.05}},
    )
    assert not res_wrong_gene["correct"], res_wrong_gene


# ------------------------------------------------------------------ Bug 2: Symmetric boolean validation
@pytest.mark.parametrize("ans", [
    "Yes",
    "Yes.",
    "Yes, it was measured.",
    "Yes, detected in the cohort.",
    "Yes and no.",
    "Unknown.",
    "Cannot be determined from the data.",
    "Insufficient evidence.",
    "",
    "   ",
    "It is not unmeasured.",
    "No, it was measured.",
    "Yes, it was not measured.",
    "Neither yes nor no.",
])
def test_codex_bug2_expected_boolean_false_rejects_affirmatives_unknowns_and_contradictions(ans):
    r = qa.grade_answer_structured(ans, {"expected_boolean": False})
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans,expected_kind", [
    ("No", "negative_result"),
    ("No.", "negative_result"),
    ("No, it was not measured.", "not_measured"),
    ("Not available.", "not_measured"),
])
def test_codex_bug2_expected_boolean_false_accepts_clear_negatives_and_classifies_status(ans, expected_kind):
    r = qa.grade_answer_structured(ans, {"expected_boolean": False})
    assert r["correct"], (ans, r)
    assert r["status_classification"] == expected_kind
    # Absence of evidence and not_detected must NOT be equated with proof of not_measured
    r_noev = qa.grade_answer_structured("No evidence of measurement in this proteome.", {"expected_boolean": False})
    assert not r_noev["correct"] and r_noev["status_classification"] == "no_evidence" and r_noev["verdict"] == "abstain_review"
    r_nodet = qa.grade_answer_structured("Not detected.", {"expected_boolean": False})
    assert not r_nodet["correct"] and r_nodet["status_classification"] == "not_detected"


@pytest.mark.parametrize("ans", [
    "Yes",
    "Yes.",
    "Yes, it was measured.",
    "Yes, CXCL8 is higher in inflamed mucosa.",
])
def test_codex_bug2_expected_boolean_true_accepts_clear_affirmatives(ans):
    r = qa.grade_answer_structured(ans, {"expected_boolean": True})
    assert r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "No",
    "No.",
    "No, it was not measured.",
    "Not detected.",
    "Not available.",
    "Yes and no.",
    "Unknown.",
    "",
    "Yes, it was not measured.",
    "It is not absent, wait no it is absent.",
])
def test_codex_bug2_expected_boolean_true_rejects_negatives_unknowns_and_contradictions(ans):
    r = qa.grade_answer_structured(ans, {"expected_boolean": True})
    assert not r["correct"], (ans, r)


# ------------------------------------------------------------------ Bug 3: Ranking subject, position, polarity, context
@pytest.mark.parametrize("ans", [
    "CA9 does not rank first.",
    "CA9 is not the top-ranked gene.",
    "CA9 ranks second.",
    "CA9 ranks last.",
    "CA9 is among the top genes.",
    "CA9 is not first; VHL is first.",
    "VHL ranks first, followed by CA9.",
    "CA9 was previously first but is now second.",
    "CA9 ranks first in protein expression but not in convergence.",
    "CXCR2 does not rank #1 in convergence.",
    "CXCR2 is ranked 3rd overall.",
    "Not CXCR2, but LCN2 is the top-ranked gene.",
])
def test_codex_bug3_ranking_rejects_negated_demoted_vague_or_wrong_context_claims(ans):
    target = "CA9" if "CA9" in ans else "CXCR2"
    r = qa.grade_answer_structured(
        ans,
        {"expected_top_gene": target, "expected_ranking_context": "convergence", "pattern": target},
    )
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "CXCR2 ranks first.",
    "CXCR2 is the top-ranked gene in the convergence ranking.",
    "Rank #1 in convergence is CXCR2, followed by LCN2.",
    "CXCR2 ranks first in convergence (not LCN2).",
])
def test_codex_bug3_ranking_accepts_valid_top1_claims(ans):
    r = qa.grade_answer_structured(
        ans,
        {"expected_top_gene": "CXCR2", "expected_ranking_context": "convergence", "pattern": "CXCR2"},
    )
    assert r["correct"], (ans, r)


def test_ranking_rejects_wrong_profile_when_target_context_is_omitted():
    r = qa.grade_answer_structured(
        "CXCR2 ranks first in proteomics expression.",
        {"expected_top_gene": "CXCR2", "expected_ranking_context": "convergence", "pattern": "CXCR2"},
    )
    assert not r["correct"], r


# ------------------------------------------------------------------ Section 3: Real QA v2 integration
def test_qa_v2_spec_and_grade_answers_v2_integration(tmp_path: Path):
    spec_path = ROOT / "evals" / "qa_v2.yaml"
    assert spec_path.is_file(), "versioned evals/qa_v2.yaml must exist separately from frozen qa.yaml"

    answers = [
        {"id": "q01", "answer": "AQP8 is decreased in UC biopsies (meta-analysis log2FC = −5.76, 95% CI [−6.2, −5.3])."},
        {"id": "q02", "answer": "LCN2 is significantly increased in 7 of 8 cohorts."},
        {"id": "q03", "answer": "Vedolizumab is an approved antibody targeting ITGB7."},
        {"id": "q04", "answer": "The UniProt accession of TNF is P01375."},
        {"id": "q05", "answer": "Yes, CXCL8 is higher in inflamed than non-inflamed mucosa (log2FC = +1.97)."},
        {"id": "q06", "answer": "HMGCS2 is decreased in UC biopsies compared with controls (log2FC = -4.04)."},
        {"id": "q07", "answer": "CXCR2 ranks first in the deterministic convergence ranking (score 6.60)."},
        {"id": "q08", "answer": "Guselkumab and mirikizumab target IL23A."},
        {"id": "q09", "answer": "Ozanimod and etrasimod are S1PR1 modulators."},
        {"id": "q10", "answer": "No, FAKEGENE999 is not measured in this atlas."},
    ]
    ans_path = tmp_path / "answers_good.json"
    ans_path.write_text(json.dumps(answers), encoding="utf-8")
    res_good = qa.grade_answers_v2(ans_path, "test-model")
    assert res_good["grader_version"] == "structured_v3"
    res_good_v21 = qa.grade_answers_v2(ans_path, "test-model", legacy_v21=True)
    assert res_good_v21["grader_version"] == "structured_v2"
    assert res_good_v21["correct"] == res_good_v21["total"] == 10
    assert len(res_good["qa_spec_sha256"]) == 64
    assert res_good["correct"] == res_good["total"] == 10, [r for r in res_good["results"] if not r["correct"]]

    # Adversarial corruptions must be caught by grade_answers_v2 (where regex would have passed!)
    bad = list(answers)
    bad[0] = {"id": "q01", "answer": "AQP8 decreased, log2FC = -5.76 and log2FC = -99."}
    bad[6] = {"id": "q07", "answer": "CXCR2 does not rank first in convergence."}
    bad[9] = {"id": "q10", "answer": "Yes"}
    bad_path = tmp_path / "answers_bad.json"
    bad_path.write_text(json.dumps(bad), encoding="utf-8")
    res_bad = qa.grade_answers_v2(bad_path, "test-model")
    assert res_bad["correct"] == 7
    by_id = {r["id"]: r for r in res_bad["results"]}
    assert not by_id["q01"]["correct"] and by_id["q01"]["reasons"]
    assert not by_id["q07"]["correct"] and by_id["q07"]["reasons"]
    assert not by_id["q10"]["correct"] and by_id["q10"]["reasons"]


# ------------------------------------------------------------------ Section 5.3: Extended HGNC alias & standalone checks
def test_hgnc_alias_edge_cases_collisions_ambiguity_and_verify_claims_scope(tmp_path: Path, monkeypatch):
    # Force standalone behaviour with NO local HGNC file available
    monkeypatch.setattr("ucatlas.literature_entities.resolve_gene", lambda _g: (_ for _ in ()).throw(FileNotFoundError("standalone")))

    src = tmp_path / "pkg_standalone"
    src.mkdir()
    st = GraphStore(src / "kg.sqlite")
    st.add_node("HGNC:6025", "Gene", "CXCL8", symbol="CXCL8")
    st.add_node("HGNC:1", "Gene", "GENE_A", symbol="GENE_A")
    st.add_node("HGNC:2", "Gene", "GENE_B", symbol="GENE_B")
    st.add_node("DISEASE:UC", "Disease", "ulcerative colitis")
    ev_meta = "EV:expression_meta:cxcl8meta1"
    ev_single = "EV:omics_de:cxcl8gse16879"
    st.add_evidence(
        ev_meta, "expression_meta", "DATASET:META", date="2026-11-28",
        gene="CXCL8", layer="rna", log2fc=3.69, padj=3.14e-33, significant=True,
    )
    st.add_evidence(
        ev_single, "omics_de", "DATASET:GSE16879", date="2026-11-28",
        gene="CXCL8", cohort="GSE16879", layer="rna", log2fc=2.15, padj=1e-6, significant=True,
    )
    ev_gene_a = "EV:expression_meta:geneacoll1"
    st.add_evidence(
        ev_gene_a, "expression_meta", "DATASET:META", date="2026-11-28",
        gene="GENE_A", layer="rna", log2fc=1.5, padj=1e-4, significant=True,
    )
    st.add_claim("HGNC:6025", "upregulated_in", "DISEASE:UC", ev_meta)
    st.add_claim("HGNC:6025", "upregulated_in", "DISEASE:UC", ev_single)
    st.add_claim("HGNC:1", "upregulated_in", "DISEASE:UC", ev_gene_a)
    st.conn.commit()
    st.conn.close()
    (src / "chunks.json").write_text("[]", encoding="utf-8")
    # Package-local aliases.json with an ambiguous alias and a canonical collision ("GENE_A": "GENE_B")
    (src / "aliases.json").write_text(
        json.dumps({"AMBIG1": ["GENE_A", "GENE_B"], "OLD_A": "GENE_A", "GENE_A": "GENE_B"}),
        encoding="utf-8",
    )
    P._write_manifest(
        src,
        {
            "atlas_id": "standalone_uc",
            "title": "Standalone UC Alias Test",
            "version": "1.0.0",
            "schema_version": SUPPORTED_SCHEMA_VERSION,
            "disease": "ulcerative colitis",
            "contrast_label": "inflamed vs control",
            "is_synthetic": True,
            "redistributable": True,
            "license": "MIT",
            "provenance": "synthetic test",
        },
        ["kg.sqlite", "chunks.json", "aliases.json"],
    )
    pm = P.PackageManager(home=tmp_path / "home")
    pm.install("standalone_uc", source=src)
    svc = M.AtlasMCPService(home=tmp_path / "home")

    # Canonical symbol does not set alias_resolved (and wins over any alias collision)
    canon = svc.explore_gene("standalone_uc", "CXCL8")
    assert canon["found"] is True and not canon.get("alias_resolved")

    # Obsolete symbol resolves without repo HGNC file
    obs = svc.explore_gene("standalone_uc", "IL8")
    assert obs["found"] is True and obs["resolved_gene"] == "CXCL8" and obs["alias_resolved"] is True

    # Ambiguous alias must NOT silently resolve to an arbitrary gene
    amb = svc.explore_gene("standalone_uc", "AMBIG1")
    assert amb["found"] is False

    # verify_claims via obsolete alias works on faithful claim and catches cohort scope_mismatch
    ok_claim = svc.verify_claims(
        "standalone_uc",
        [{"gene": "IL8", "statement": "CXCL8 is increased in UC biopsies.", "evidence_ids": [ev_meta]}],
    )
    assert ok_claim["all_passed"] is True, ok_claim

    scope_bad = svc.verify_claims(
        "standalone_uc",
        [{"gene": "IL8", "statement": "Across all 8 cohorts in the meta-analysis, CXCL8 is increased.", "evidence_ids": [ev_single]}],
    )
    assert scope_bad["all_passed"] is False
    assert any("scope" in e.lower() or "cohort" in e.lower() or "meta" in e.lower() for e in scope_bad["claims"][0]["errors"])

    # Canonical node name collision: if GENE_A exists as a canonical node, querying GENE_A returns GENE_A (never alias-resolved)
    res_coll = svc.explore_gene("standalone_uc", "GENE_A")
    assert res_coll["found"] is True and res_coll["gene"] == "GENE_A" and not res_coll.get("alias_resolved")


def test_qa_cli_runs_structured_v2_without_touching_legacy_files(tmp_path: Path):
    answers = [{"id": f"q{i:02d}", "answer": "No"} for i in range(1, 11)]
    ans_in = tmp_path / "in.json"
    ans_out = tmp_path / "out.json"
    ans_in.write_text(json.dumps(answers), encoding="utf-8")
    rc = qa.main(["--answers", str(ans_in), "--model", "cli-test", "--out", str(ans_out)])
    assert rc == 0 and ans_out.is_file()
    out = json.loads(ans_out.read_text(encoding="utf-8"))
    assert out["grader_version"] == "structured_v3" and out["correct"] == 1 and out["total"] == 10
    out_v21 = qa.grade_answers_v2(ans_in, "cli-test", legacy_v21=True)
    assert out_v21["grader_version"] == "structured_v2" and out_v21["correct"] == 1 and out_v21["total"] == 10
    assert not qa.grade_answer_structured("No", {"expected_direction": "down"})["correct"]
    assert not qa.grade_answer_structured("Unchanged in biopsies.", {"expected_direction": "up"})["correct"]
