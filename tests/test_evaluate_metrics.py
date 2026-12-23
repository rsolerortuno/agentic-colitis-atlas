"""Phase 2 synthetic tests for tie-aware AP, midrank AUROC, Recall@k bounds, and paired bootstrap."""
import math

import numpy as np
import pandas as pd
import pytest

from ucatlas import evaluate as ev


def _reference_step_ap(score: np.ndarray, gold: np.ndarray) -> float:
    """Textbook threshold-grouped step-function AP (exact definition of sklearn average_precision_score)."""
    s = np.asarray(score, dtype=float)
    g = np.asarray(gold, dtype=bool)
    total_p = int(g.sum())
    if total_p == 0:
        return float("nan")
    thresholds = sorted(set(s.tolist()), reverse=True)
    tp = 0
    k = 0
    prev_recall = 0.0
    ap = 0.0
    for thr in thresholds:
        mask = s == thr
        tp += int(g[mask].sum())
        k += int(mask.sum())
        recall = tp / total_p
        precision = tp / k
        ap += (recall - prev_recall) * precision
        prev_recall = recall
    return ap


def _reference_mann_whitney_auroc(score: np.ndarray, gold: np.ndarray) -> float:
    """Explicit O(P*U) pairwise Mann-Whitney U reference implementation."""
    pos = np.asarray(score, dtype=float)[np.asarray(gold, dtype=bool)]
    neg = np.asarray(score, dtype=float)[~np.asarray(gold, dtype=bool)]
    if pos.size == 0 or neg.size == 0:
        return float("nan")
    wins = 0.0
    for p in pos:
        for n in neg:
            if p > n:
                wins += 1.0
            elif p == n:
                wins += 0.5
    return wins / (pos.size * neg.size)


def test_all_tied_scores():
    scores = np.ones(10, dtype=float)
    gold = np.array([True, True, True] + [False] * 7)
    assert math.isclose(ev.average_precision(scores, gold), 0.3, rel_tol=0, abs_tol=1e-12)
    assert math.isclose(ev.auroc(scores, gold), 0.5, rel_tol=0, abs_tol=1e-12)
    # Step AP (0.3) differs sharply from trapezoidal PR-AUC (0.65) under all-tied scores!
    assert math.isclose(ev.pr_auc_trapezoid(scores, gold), 0.65, rel_tol=0, abs_tol=1e-12)
    r4 = ev.recall_at_k(scores, gold, 4)
    assert r4["tie_at_cutoff"] is True
    assert r4["tie_group_size"] == 10
    assert r4["min_hits"] == 0
    assert r4["max_hits"] == 3
    assert math.isclose(r4["expected_hits"], 1.2, abs_tol=1e-4)
    assert math.isclose(r4["expected"], 0.4, abs_tol=1e-6)


def test_partial_ties_match_reference_and_differ_from_trapezoid():
    # Three threshold groups: 0.9 (1 pos, 1 neg -> tp=1, k=2, P=0.5, R=1/3),
    # 0.5 (2 pos, 2 neg -> tp=3, k=6, P=0.5, R=1.0), 0.1 (0 pos, 4 neg)
    scores = np.array([0.9, 0.9, 0.5, 0.5, 0.5, 0.5, 0.1, 0.1, 0.1, 0.1])
    gold = np.array([True, False, True, True, False, False, False, False, False, False])
    ap = ev.average_precision(scores, gold)
    ref_ap = _reference_step_ap(scores, gold)
    assert math.isclose(ap, 0.5, abs_tol=1e-12)
    assert math.isclose(ap, ref_ap, abs_tol=1e-12)
    assert ev.pr_auc_trapezoid(scores, gold) > ap  # linear interpolation overestimates at R=0..1/3

    auc = ev.auroc(scores, gold)
    assert math.isclose(auc, _reference_mann_whitney_auroc(scores, gold), abs_tol=1e-12)

    # Cutoff k=2 aligns cleanly with boundary between 0.9 and 0.5 -> no tie straddling cutoff
    r2 = ev.recall_at_k(scores, gold, 2)
    assert r2["tie_at_cutoff"] is False
    assert r2["min_hits"] == r2["max_hits"] == 1
    assert r2["expected_hits"] == 1.0

    # Cutoff k=4 straddles the 0.5 tie group (2 pos, 2 neg; 2 slots remaining)
    r4 = ev.recall_at_k(scores, gold, 4)
    assert r4["tie_at_cutoff"] is True
    assert r4["tie_group_size"] == 4
    assert r4["min_hits"] == 1  # 1 above + 0 in tie
    assert r4["max_hits"] == 3  # 1 above + 2 in tie
    assert math.isclose(r4["expected_hits"], 2.0, abs_tol=1e-6)  # 1 + 2*(2/4)


def test_no_positives_and_all_positives():
    scores = np.array([3.0, 2.0, 1.0, 1.0])
    no_pos = np.array([False, False, False, False])
    assert math.isnan(ev.average_precision(scores, no_pos))
    assert math.isnan(ev.auroc(scores, no_pos))
    assert math.isnan(ev.pr_auc_trapezoid(scores, no_pos))
    assert math.isnan(ev.recall_at_k(scores, no_pos, 2)["expected"])

    all_pos = np.array([True, True, True, True])
    assert math.isclose(ev.average_precision(scores, all_pos), 1.0, abs_tol=1e-12)
    assert math.isnan(ev.auroc(scores, all_pos))

    df = pd.DataFrame({"gene": ["G1", "G2", "G3", "G4"], "s": scores})
    res, paired = ev.evaluate_group(df, {"s": "s"}, gold=set(), n_boot=50, seed=7)
    assert res["s"]["n_gold"] == 0
    assert res["s"]["ap"] is None and res["s"]["auroc"] is None and res["s"]["recall_at_100"] is None
    assert paired == []


def test_permutation_invariance_metrics_and_bootstrap():
    rng = np.random.default_rng(123)
    n = 60
    genes = [f"G{i:03d}" for i in range(n)]
    # Heavy ties + continuous scores
    s_tied = rng.choice([0.0, 0.25, 0.5, 0.75, 1.0], size=n)
    s_cont = rng.normal(size=n)
    gold = set(genes[:10])
    df = pd.DataFrame({"gene": genes, "tied": s_tied, "cont": s_cont})
    comps = [("cont", "tied", "continuous vs tied")]

    base_res, base_paired = ev.evaluate_group(df, {"tied": "tied", "cont": "cont"}, gold, n_boot=200, seed=11, comparators=comps)
    for _ in range(15):
        perm = rng.permutation(n)
        df_p = df.iloc[perm].reset_index(drop=True)
        res_p, paired_p = ev.evaluate_group(df_p, {"tied": "tied", "cont": "cont"}, gold, n_boot=200, seed=11, comparators=comps)
        assert res_p == base_res
        assert paired_p == base_paired


def test_weighted_bootstrap_matches_explicit_resampling():
    rng = np.random.default_rng(99)
    scores = rng.choice([0.0, 0.2, 0.5, 0.5, 0.8, 1.0], size=40)
    gold = np.array([True] * 8 + [False] * 32)
    w_pos, w_neg = ev._bootstrap_weights(8, 32, n_boot=25, seed=5, stratified=True)
    ap_fast, auc_fast = ev._bootstrap_distributions(scores, gold, w_pos, w_neg)

    pos_scores = scores[gold]
    neg_scores = scores[~gold]
    for b in range(25):
        s_rep = np.concatenate([
            np.repeat(pos_scores, w_pos[b].astype(int)),
            np.repeat(neg_scores, w_neg[b].astype(int)),
        ])
        g_rep = np.array([True] * int(w_pos[b].sum()) + [False] * int(w_neg[b].sum()))
        assert math.isclose(ap_fast[b], _reference_step_ap(s_rep, g_rep), abs_tol=1e-12)
        assert math.isclose(auc_fast[b], _reference_mann_whitney_auroc(s_rep, g_rep), abs_tol=1e-12)


def test_paired_bootstrap_identical_vs_dominating():
    genes = [f"G{i:03d}" for i in range(100)]
    gold = set(genes[:15])
    perfect = np.array([1.0] * 15 + [0.0] * 85)
    random_like = np.linspace(0.0, 1.0, 100)
    df = pd.DataFrame({"gene": genes, "a": perfect, "a_copy": perfect, "b": random_like})
    comps = [("a", "a_copy", "identical"), ("a", "b", "dominating")]
    _, paired = ev.evaluate_group(df, {"a": "a", "a_copy": "a_copy", "b": "b"}, gold, n_boot=300, seed=7, comparators=comps)
    assert paired[0]["delta_ap"] == 0.0
    assert paired[0]["delta_ap_ci95"] == [0.0, 0.0]
    assert paired[1]["delta_ap"] > 0.5
    assert paired[1]["delta_ap_ci95"][0] > 0.5
