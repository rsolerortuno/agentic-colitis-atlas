"""Regression test running the full conversational evaluation harness (dev + held-out eval)."""
from evals.eval_ask_atlas import run_evaluation


def test_conversational_dev_and_eval_suites_pass():
    rep = run_evaluation(include_colitis=False)
    for split in ("dev", "eval"):
        s = rep[split]
        assert s["passed"] == s["total"], s["results"]
        assert s["broken_citations"] == 0
        assert s["citation_coverage"] == 1.0
        assert s["abstention_accuracy"] == 1.0
        assert s["max_revisions_seen"] <= 1
    assert rep["qa_regression"]["historical_questions_preserved"] == 10
