"""B16: the ablation of the colitis target profile. The result needs the data; the reading rule fixed before it is tested here."""
from ucatlas import target_ablation as ta


def test_the_reading_rule_is_the_one_written_before_the_computation():
    assert ta.reading([0.01, 0.09]) == "carries the result"
    assert ta.reading([-0.02, 0.09]) == "not detectable"
    assert ta.reading([-0.09, -0.01]) == "removing it raises the average precision"
    assert ta.reading([0.0, 0.05]) == "not detectable"                          # an interval that touches 0 does not exclude it


# ---------------------------------------------------------------------------------------------------- the ablation on a synthetic table (no data needed)
import json

import numpy as np
import pandas as pd
import pytest

WEIGHTS = {"expression_up": 2.0, "tissue_change": 1.0, "genetics": 2.0}


def _synthetic(monkeypatch, tmp_path, shift: float = 0.0):
    """400 genes, 20 'clinical targets'; only the expression stream separates them, the other two are noise."""
    rng = np.random.default_rng(7)
    genes = [f"G{i:03d}" for i in range(400)]
    t = pd.DataFrame({"gene": genes})
    t["c_expression_up"] = np.r_[0.7 + 0.3 * rng.random(20), 0.5 * rng.random(380)]
    t["c_tissue_change"] = rng.random(400)
    t["c_genetics"] = rng.random(400)
    t["score_target"] = sum(w * t[f"c_{k}"] for k, w in WEIGHTS.items()) + shift
    monkeypatch.setattr(ta.evaluate, "build_score_table", lambda: (t.copy(), {}))
    monkeypatch.setattr(ta.evaluate, "clinical_targets", lambda: pd.DataFrame({"gene": genes[:20]}))
    monkeypatch.setattr(ta, "load", lambda: {"profiles": {"target": dict(WEIGHTS)}})
    monkeypatch.setattr(ta, "SUMMARY", tmp_path / "ablation.json")
    return t


def test_only_the_stream_that_separates_the_targets_carries_the_result(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    s = ta.run(write=False)
    p = s["profiles"]
    assert (s["n_gold"], s["universe"], s["weights"]) == (20, 400, WEIGHTS) and s["stored_score_equals_the_weighted_sum"] is True and s["max_abs_difference"] < 1e-9
    assert list(p) == [ta.FULL, "without expression_up", "without tissue_change", "without genetics"]
    assert p["without expression_up"]["reading"] == "carries the result" and p["without expression_up"]["delta_ap_ci95"][0] > 0
    assert p["without tissue_change"]["reading"] != "carries the result" and p["without genetics"]["reading"] != "carries the result"
    assert "reading" not in p[ta.FULL] and p[ta.FULL]["weight"] is None
    assert [p[f"without {k}"]["weight"] for k in WEIGHTS] == list(WEIGHTS.values())
    for k in WEIGHTS:                                                                                  # the paired difference is the difference of the two average precisions
        assert abs(p[f"without {k}"]["delta_ap_full_minus_without"] - (p[ta.FULL]["ap"] - p[f"without {k}"]["ap"])) < 1e-4
    assert s["bootstrap"] == {"replicates": ta.evaluate.DEFAULT_BOOTSTRAP_REPLICATES, "seed": ta.evaluate.DEFAULT_SEED}


def test_the_score_without_a_stream_is_the_stored_score_minus_weight_times_component(monkeypatch, tmp_path):
    t = _synthetic(monkeypatch, tmp_path)
    seen = {}
    real = ta.evaluate.evaluate_group

    def spy(table, scores, *a, **k):
        for label, col in scores.items():
            seen[col] = table[col].to_numpy(float).copy()
        return real(table, scores, *a, **k)

    monkeypatch.setattr(ta.evaluate, "evaluate_group", spy)
    ta.run(write=False)
    for k, w in WEIGHTS.items():
        assert np.allclose(seen[f"ablate_{k}"], t["score_target"] - w * t[f"c_{k}"], atol=1e-12)


def test_the_recall_is_taken_at_20_and_at_100(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    ks, real = [], ta.evaluate.recall_at_k

    def spy(s, g, k):
        ks.append(k)
        return real(s, g, k)

    monkeypatch.setattr(ta.evaluate, "recall_at_k", spy)
    s = ta.run(write=False)
    assert ks.count(20) == 4 and "recall_at_100" in s["profiles"][ta.FULL]


def test_a_stored_score_that_is_not_the_weighted_sum_stops_the_ablation(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path, shift=1e-6)
    with pytest.raises(ValueError, match="not the weighted sum"):
        ta.run(write=False)


def test_the_summary_is_written_only_on_request(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    ta.run(write=False)
    assert not (tmp_path / "ablation.json").exists()
    s = ta.run(write=True)
    raw = (tmp_path / "ablation.json").read_bytes()
    assert raw.endswith(b"}\n") and json.loads(raw)["profiles"]["without expression_up"]["reading"] == s["profiles"]["without expression_up"]["reading"]


def test_the_reading_rule_is_strict_at_both_ends_of_the_interval():
    assert ta.reading([-0.09, 0.0]) == "not detectable"                          # an upper limit of 0 does not exclude 0
    assert ta.reading([0.0000001, 0.05]) == "carries the result"


def test_a_difference_between_the_stored_score_and_the_weighted_sum_above_the_tolerance_stops_the_ablation(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path, shift=1.5e-9)                              # above 1e-9
    with pytest.raises(ValueError):
        ta.run(write=False)
    _synthetic(monkeypatch, tmp_path, shift=5e-10)                               # below it: accepted
    assert ta.run(write=False)["max_abs_difference"] < 1e-9
