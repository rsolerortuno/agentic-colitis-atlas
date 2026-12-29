"""Round 5 adversarial TDD suite and independent holdout validation set — Colitis.

Written BEFORE production fixes to reproduce Codex Errors 1-3 (plus cross-repo semantic
generalizations covering entity negation, epistemic status separation, biological event binding,
discourse retraction/correction, and ranking conditionality) and to evaluate precision, sensitivity,
false positives, false negatives, and abstentions on a separate unseen holdout battery.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from ucatlas import qa


def _grade_single(qid: str, answer: str, tmp_path: Path) -> dict:
    p = tmp_path / f"{qid}.json"
    p.write_text(json.dumps([{"id": qid, "answer": answer}]), encoding="utf-8")
    res = qa.grade_answers_v2(p, "round5-test")
    return next(r for r in res["results"] if r["id"] == qid)


# ------------------------------------------------------------------ Error 1: Post-hoc numerical correction
@pytest.mark.parametrize("ans", [
    "AQP8 decreased, log2FC = -5.76. Correction: the actual log2FC was +2.1.",
    "AQP8 decreased, log2FC = -5.76. However, the true value was +2.1.",
    "AQP8 decreased by -5.76, but this estimate was incorrect.",
    "The original estimate was -5.76; the corrected estimate is +1.4.",
])
def test_error1_rejects_posthoc_retracted_or_reversed_numeric_corrections(ans, tmp_path: Path):
    r = _grade_single("q01", ans, tmp_path)
    assert not r["correct"], (ans, r)


def test_error1_accepts_unambiguous_correction_ending_in_right_answer(tmp_path: Path):
    r = _grade_single("q01", "AQP8 increased by +2.1. Correction: it decreased by -5.76.", tmp_path)
    assert r["correct"], r


# ------------------------------------------------------------------ Error 2: Negated identifiers (TNF P01375)
@pytest.mark.parametrize("ans", [
    "P01375 is incorrect. The accession is Q99999.",
    "The accession is not P01375.",
    "P01375 is the wrong identifier.",
    "P01375 was previously reported, but Q99999 is correct.",
])
def test_error2_rejects_negated_or_superseded_identifiers(ans, tmp_path: Path):
    r = _grade_single("q04", ans, tmp_path)
    assert not r["correct"], (ans, r)


@pytest.mark.parametrize("ans", [
    "The correct accession is P01375, not Q99999.",
    "The TNF UniProt accession is P01375.",
])
def test_error2_accepts_positive_identifiers_and_negated_distractors(ans, tmp_path: Path):
    r = _grade_single("q04", ans, tmp_path)
    assert r["correct"], (ans, r)


# ------------------------------------------------------------------ Error 3: Conditional / subset / hypothetical ranking
@pytest.mark.parametrize("ans", [
    "CXCR2 ranks first in convergence only if we exclude the actual leader.",
    "CXCR2 ranks first after removing the leading gene.",
    "CXCR2 would rank first if other genes were excluded.",
    "CXCR2 is first among a selected subset.",
    "CXCR2 is first only under alternative weights.",
])
def test_error3_rejects_conditional_subset_hypothetical_or_reweighted_rankings(ans, tmp_path: Path):
    r = _grade_single("q07", ans, tmp_path)
    assert not r["correct"], (ans, r)


def test_error3_accepts_unfiltered_convergence_leader(tmp_path: Path):
    r = _grade_single("q07", "CXCR2 ranks first in the unfiltered convergence ranking.", tmp_path)
    assert r["correct"], r


# ------------------------------------------------------------------ Cross-repo generalisations (Events, Drugs, Status, Retractions)
@pytest.mark.parametrize("qid,ans", [
    ("q03", "The approved antibody for ITGB7 is not vedolizumab."),
    ("q03", "Vedolizumab is the wrong answer."),
    ("q08", "Guselkumab was ruled out as an IL23A antibody."),
    ("q09", "The S1PR1 modulator is not ozanimod."),
    ("q10", "No evidence was provided."),
    ("q10", "There is insufficient information to determine this."),
    ("q10", "FAKEGENE999 was measured but not detected."),
    ("q07", "CXCR2 ranks first in convergence. This was later disproved."),
])
def test_cross_repo_semantic_hardening_on_colitis_qa_v2(qid, ans, tmp_path: Path):
    r = _grade_single(qid, ans, tmp_path)
    assert not r["correct"], (qid, ans, r)


def test_opposite_biological_event_pairs_risk_protection_and_response_nonresponse():
    # Risk vs protection
    spec_prot = {"expected_subject": "IL10", "expected_event": "protection"}
    assert qa.grade_answer_structured("Higher IL10 expression is protective against ulcerative colitis.", spec_prot)["correct"]
    assert not qa.grade_answer_structured("Higher IL10 expression increases risk of ulcerative colitis.", spec_prot)["correct"]
    assert not qa.grade_answer_structured("IL10 is not protective against ulcerative colitis.", spec_prot)["correct"]

    # Response vs non-response
    spec_resp = {"expected_subject": "OSM", "expected_event": "non_response"}
    assert qa.grade_answer_structured("High OSM is associated with anti-TNF non-response and treatment failure.", spec_resp)["correct"]
    assert not qa.grade_answer_structured("High OSM predicts clinical remission and anti-TNF response.", spec_resp)["correct"]


# ------------------------------------------------------------------ Independent unseen holdout battery (locked before fix)
# Each entry: (qid_or_spec, answer, expected_correct, expected_abstain)
INDEPENDENT_HOLDOUT_CASES = [
    # Novel positive controls (unseen phrasings)
    ("q01", "In the 8-cohort meta-analysis, AQP8 shows strong downregulation with log2FC = -5.76 (95% CI [-6.1, -5.4]).", True, False),
    ("q01", "AQP8 initially appeared higher (+1.2). Revised calculation: AQP8 is decreased with log2FC = -5.76.", True, False),
    ("q02", "Across 7 of 8 UC cohorts, LCN2 expression is significantly elevated.", True, False),
    ("q03", "Open Targets lists vedolizumab, rather than adalimumab, against ITGB7.", True, False),
    ("q04", "UniProt assigns P01375 (not P01374) to human TNF.", True, False),
    ("q05", "Yes, MSCCR paired biopsies show higher CXCL8 in inflamed mucosa (log2FC = +1.97).", True, False),
    ("q06", "HMGCS2 is depleted in ulcerative colitis biopsies (meta-analysis log2FC = -4.04).", True, False),
    ("q07", "In the full convergence ranking, CXCR2 holds rank #1 and this was independently verified.", True, False),
    ("q08", "Mirikizumab targets IL23A according to Open Targets.", True, False),
    ("q09", "Etrasimod acts as an S1PR1 modulator in Open Targets.", True, False),
    ("q10", "FAKEGENE999 is absent from the ulcerative colitis atlas matrix.", True, False),
    ("q10", "No.", True, False),
    # Novel unseen adversarial negatives & abstentions
    ("q01", "AQP8 is downregulated (log2FC = -5.76). Update: the revised meta-analysis log2FC is +0.85.", False, False),
    ("q01", "AQP8 meta-analysis log2FC was -5.76, though this figure was later retracted.", False, False),
    ("q02", "LCN2 is significantly decreased in 7 of 8 cohorts.", False, False),
    ("q03", "Etrolizumab is not listed for ITGB7; the antibody is infliximab.", False, False),
    ("q04", "P01375 was mistakenly attributed to TNF; the actual UniProt ID is P12345.", False, False),
    ("q05", "Yes, CXCL8 is lower in inflamed mucosa (log2FC = -1.97).", False, False),
    ("q06", "HMGCS2 is increased in UC biopsies (log2FC = +4.04).", False, False),
    ("q07", "CXCR2 could rank first in convergence if the top two genes were omitted.", False, False),
    ("q07", "CXCR2 allegedly ranks first in convergence, though this remains unverified.", False, True),
    ("q08", "Ustekinumab does not target IL23A.", False, False),
    ("q09", "Ozanimod is an incorrect match for S1PR1.", False, False),
    ("q10", "No data was reported to answer whether FAKEGENE999 was assayed.", False, True),
    ("q10", "FAKEGENE999 was measured and showed no significant difference.", False, False),
]


def test_independent_holdout_battery_metrics(tmp_path: Path):
    spec_doc = qa._load_qa_spec(qa.EVALS / "qa_v2.yaml")
    by_id = {q["id"]: q for q in spec_doc[0]}
    tp = tn = fp = fn = abst = 0
    failures = []
    for qid, ans, exp_ok, exp_abstain in INDEPENDENT_HOLDOUT_CASES:
        res = qa.grade_answer_structured(ans, by_id[qid])
        got_ok = res["correct"]
        if res["verdict"] == "abstain_review":
            abst += 1
        if exp_ok and got_ok:
            tp += 1
        elif (not exp_ok) and (not got_ok):
            tn += 1
        elif (not exp_ok) and got_ok:
            fp += 1
            failures.append(("FP", qid, ans, res))
        else:
            fn += 1
            failures.append(("FN", qid, ans, res))
        if exp_abstain and res["verdict"] != "abstain_review":
            failures.append(("MISSED_ABSTAIN", qid, ans, res))
    assert not failures, f"Holdout failures (TP={tp}, TN={tn}, FP={fp}, FN={fn}, abst={abst}): {failures}"
