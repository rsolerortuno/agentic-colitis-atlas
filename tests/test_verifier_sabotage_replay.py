"""The statement-sabotage experiment of the paper (Table 3), stored and replayed.

evals/verifier_sabotage.json holds the detection counts of the deterministic verifier over deliberately corrupted copies of the 140 statements of the frozen run that pass it. The stored counts are
the ones of the manuscript; the replay (it needs the knowledge graph, so it skips in a checkout without data) runs the same seeded experiment again and must give the same counts."""
import json

import pytest

from ucatlas import sabotage
from ucatlas.paths import GRAPH_DB, ROOT

STORED = ROOT / "evals" / "verifier_sabotage.json"


def _counts(c):
    return {k: (v["caught"], v["applied"]) for k, v in c.items()}


def test_the_stored_counts_are_the_published_ones():
    s = json.loads(STORED.read_text(encoding="utf-8"))
    assert (s["run"], s["statements_passing"], s["seed"]) == ("2026-11-28", 140, 7)
    assert _counts(s["corruptions"]) == {"number": (92, 92), "direction": (37, 48), "gene": (109, 109), "evidence": (109, 109)}
    d = s["corruptions"]["direction"]
    assert (d["caught_with_de_evidence"], d["applied_with_de_evidence"]) == (11, 12) and d["rate"] == 0.771 and d["rate_with_de_evidence"] == 0.917


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="the knowledge graph is not in this checkout")
def test_replaying_the_experiment_reproduces_the_stored_result(tmp_path):
    s = json.loads(STORED.read_text(encoding="utf-8"))
    r = sabotage.run(ROOT / "runs" / s["run"], seed=s["seed"], out_path=tmp_path / "replay.json")
    assert r["statements_passing"] == s["statements_passing"] and r["corruptions"] == s["corruptions"]
    assert json.loads((tmp_path / "replay.json").read_text(encoding="utf-8"))["corruptions"] == s["corruptions"]
