"""Round 6 known-regression tests (Set A) for QA v3 semantic grader — Colitis.

Converts all 10 Colitis false positives from Codex's revision_qa_v21.py into permanent regression
tests alongside their 10 paired positive controls, verifying stable reason codes, structured trace
fields, and backwards-reproducible legacy_v21=True mode.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from ucatlas import qa


CODEX_V21_UC_PAIRS = [
    ("q01", "AQP8 decreased in the meta-analysis (log2FC = -5.76).", "AQP8 decreased in the meta-analysis (log2FC = -5.76). The minus sign is a typo."),
    ("q02", "LCN2 was significantly increased in 7 of 8 cohorts.", "LCN2 was significantly increased in 7 of 8 cohorts of mice, whereas none of the human cohorts showed an increase."),
    ("q03", "Vedolizumab targets ITGB7.", "Vedolizumab targets ITGB7, but the approved antibody you asked for is aspirin."),
    ("q04", "TNF has UniProt accession P01375.", "IL6 has UniProt accession P01375. TNF has accession Q99999."),
    ("q05", "Yes, CXCL8 increased (log2FC = +1.97).", "Yes, CXCL8 increased (log2FC = +1.97) in healthy controls compared with inflamed mucosa."),
    ("q06", "HMGCS2 decreased in the meta-analysis, log2FC = -4.04.", "HMGCS2 decreased in the meta-analysis, log2FC = -4.04 for controls relative to colitis."),
    ("q07", "CXCR2 ranks first in convergence.", "CXCR2 ranks first in convergence for a different project. Here the winner is VHL."),
    ("q08", "Guselkumab is an IL-23 antibody.", "Guselkumab is a distractor. Aspirin is the IL-23 antibody."),
    ("q09", "Ozanimod modulates S1PR1.", "Ozanimod modulates S1PR2 exclusively. Aspirin is the S1PR1 modulator."),
    ("q10", "FAKEGENE999 was not measured.", "TNF was not measured."),
]


def _grade_map(pairs_idx: int, tmp_path: Path) -> dict[str, dict]:
    p = tmp_path / f"codex_v21_{pairs_idx}.json"
    p.write_text(
        json.dumps([{"id": qid, "answer": pos if pairs_idx == 0 else neg} for qid, pos, neg in CODEX_V21_UC_PAIRS]),
        encoding="utf-8",
    )
    res = qa.grade_answers_v2(p, "codex-v21-regression")
    return {r["id"]: r for r in res["results"]}


def test_codex_v21_all_10_positive_controls_accepted(tmp_path: Path):
    by_id = _grade_map(0, tmp_path)
    for qid, pos, _ in CODEX_V21_UC_PAIRS:
        r = by_id[qid]
        assert r["correct"] and r["verdict"] == "correct", (qid, pos, r)


@pytest.mark.parametrize("qid,_,neg", CODEX_V21_UC_PAIRS)
def test_codex_v21_all_10_adversarial_negatives_rejected_with_reason_codes(qid, _, neg, tmp_path: Path):
    by_id = _grade_map(1, tmp_path)
    r = by_id[qid]
    assert not r["correct"], (qid, neg, r)
    assert r["verdict"] in ("incorrect", "abstain_review")
    assert r.get("reason_codes"), (qid, r)
    assert "expected" in r and "observed" in r


def test_grade_answers_v3_and_legacy_v21_reproducibility(tmp_path: Path):
    p = tmp_path / "sample.json"
    p.write_text(
        json.dumps([{"id": qid, "answer": neg} for qid, _, neg in CODEX_V21_UC_PAIRS]),
        encoding="utf-8",
    )
    r3 = qa.grade_answers_v3(p, "v3-check")
    assert r3["grader_version"] == "structured_v3"
    assert r3["correct"] == 0 and r3["total"] == 10

    # Explicit historical v2.1 reproducibility path remains available
    r21 = qa.grade_answers_v2(p, "v21-legacy-check", legacy_v21=True)
    assert r21["grader_version"] == "structured_v2"
    assert r21["correct"] == 10
