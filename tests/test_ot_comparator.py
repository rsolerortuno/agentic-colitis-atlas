"""B16: the Open Targets comparator of colitis. The result needs the data; these tests fix what is written before it: the labels and the columns."""
from ucatlas import ot_comparator as oc


def test_the_overall_score_is_labelled_circular_and_the_genetic_one_is_not_an_independent_resource():
    assert "circular" in oc.C1 and "known drugs" in oc.C1
    assert "stream" in oc.LABEL and "post hoc" in oc.LABEL
    assert oc.SCORES[oc.C1] == "ot_score" and oc.SCORES[oc.C2] == "ot_genetic"


def test_describe_counts_the_genes_with_a_record_and_the_distinct_scores():
    d = oc.describe([0, 0, 0.5, 0.5, 0.9])
    assert d == {"genes_with_a_record": 3, "distinct_scores": 3, "genes": 5}


# ---------------------------------------------------------------------------------------------------- the comparator on a synthetic table (no data needed)
import json

import numpy as np
import pandas as pd
import pytest


def _synthetic(monkeypatch, tmp_path, same_genetics=True):
    rng = np.random.default_rng(11)
    genes = [f"G{i:03d}" for i in range(300)]
    gold = genes[:15]
    t = pd.DataFrame({"gene": genes})
    t["score_target"] = rng.random(300) + np.r_[np.full(15, 0.6), np.zeros(285)]
    t["score_target_no_ligand"] = rng.random(300) + np.r_[np.full(15, 0.3), np.zeros(285)]
    t["ot_score"] = np.r_[0.8 + 0.2 * rng.random(15), 0.5 * rng.random(285)]                       # circular: it separates the targets
    t["ot_genetic"] = np.where(rng.random(300) < 0.3, rng.random(300), 0.0)                         # a block of ties at 0
    t["only_genetics"] = t["ot_genetic"] if same_genetics else t["ot_genetic"] + 1e-3 * rng.random(300)
    monkeypatch.setattr(oc.evaluate, "build_score_table", lambda: (t.copy(), {}))
    monkeypatch.setattr(oc.evaluate, "clinical_targets", lambda: pd.DataFrame({"gene": gold}))
    monkeypatch.setattr(oc, "SUMMARY", tmp_path / "comparator.json")
    return t, set(gold)


def test_the_four_scores_are_measured_with_the_evaluation_of_the_atlas_and_described(monkeypatch, tmp_path):
    t, gold = _synthetic(monkeypatch, tmp_path)
    s = oc.run(write=False)
    assert (s["n_gold"], s["universe"]) == (15, 300) and list(s["scores"]) == list(oc.SCORES)
    for label, col in oc.SCORES.items():
        x, m = s["scores"][label], oc.evaluate.metrics(t, col, gold)
        assert x["column"] == col and x["ap"] == m["ap"] and x["auroc"] == m["auroc"] and x["ap_ci95"] == m["ap_ci95"]
        assert x["genes"] == 300 and x["genes_with_a_record"] == int((t[col] > 0).sum()) and x["distinct_scores"] == int(t[col].nunique())
    assert s["scores"][oc.C1]["ap"] > 5 * s["scores"][oc.C2]["ap"]                                    # the circular overall score wins, the genetic datatype is near chance
    assert s["scores"][oc.C2]["distinct_scores"] < 300 and s["scores"][oc.C2]["genes_with_a_record"] < 150
    assert s["bootstrap"] == {"replicates": oc.evaluate.DEFAULT_BOOTSTRAP_REPLICATES, "seed": oc.evaluate.DEFAULT_SEED}


def test_the_paired_differences_are_the_four_profile_minus_comparator_contrasts(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    s = oc.run(write=False)
    paired = s["paired_ap_differences"]
    assert len(paired) == 4
    for p in paired:
        a, b = s["scores"][p["score_a"]]["ap"], s["scores"][p["score_b"]]["ap"]
        assert abs(p["delta_ap"] - (a - b)) < 1e-4 and p["score_a"] in (oc.TARGET, oc.TARGET_NL) and p["score_b"] in (oc.C1, oc.C2)
    assert {(p["score_a"], p["score_b"]) for p in paired} == {(a, b) for a in (oc.TARGET, oc.TARGET_NL) for b in (oc.C1, oc.C2)}


def test_the_recall_is_taken_at_20_and_at_100(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    ks, real = [], oc.evaluate.recall_at_k

    def spy(s, g, k):
        ks.append(k)
        return real(s, g, k)

    monkeypatch.setattr(oc.evaluate, "recall_at_k", spy)
    s = oc.run(write=False)
    assert 20 in ks and ks.count(20) == 4 and "recall_at_100" in s["scores"][oc.C1]


def test_the_genetic_comparator_is_checked_against_the_existing_genetics_alone_row(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path, same_genetics=True)
    assert oc.run(write=False)["c2_equals_the_existing_genetics_alone_row"] is True
    _synthetic(monkeypatch, tmp_path, same_genetics=False)
    assert oc.run(write=False)["c2_equals_the_existing_genetics_alone_row"] is False


def test_the_summary_is_written_only_on_request(monkeypatch, tmp_path):
    _synthetic(monkeypatch, tmp_path)
    oc.run(write=False)
    assert not (tmp_path / "comparator.json").exists()
    s = oc.run(write=True)
    raw = (tmp_path / "comparator.json").read_bytes()
    assert raw.endswith(b"}\n") and json.loads(raw)["scores"][oc.C1]["ap"] == s["scores"][oc.C1]["ap"]
