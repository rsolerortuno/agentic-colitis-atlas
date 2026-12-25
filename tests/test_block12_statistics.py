"""B16 review: the statistics behind the headline numbers of the Block 12 confirmatory evaluations, reproduced for the cells that the paper reports.

A mutation probe (evals/history.md, 2026-12-25) caught only 15 of 51 changes in mcnemar_exact_and_diff and none of 2 in attach_multiplicity with the earlier tests: the exact p value
was tested on one example, the paired difference and its interval, the rates and the Holm adjustment not at all. The expected values below are those of the paper and are also worked out
here by hand."""
import math

import numpy as np
import pytest

from ucatlas.block12.audit_m36_m50 import exact_jaccard_detail
from ucatlas.block12.decision_matrix_m50_m54 import rbo_score
from ucatlas.block12.panel_m51 import mcnemar_exact_and_diff
from ucatlas.block12.reconcile_m49 import attach_multiplicity
from ucatlas.fault_injection import proportion_stats, wilson_ci


def _pairs(a, b, c, d):
    """Outcomes of n pairs: a both correct, b visible only, c blinded only, d both wrong."""
    vis = [True] * a + [True] * b + [False] * c + [False] * d
    bld = [True] * a + [False] * b + [True] * c + [False] * d
    return vis, bld


@pytest.mark.parametrize("cell,pairs,vis_rate,bld_rate,p,diff,ci", [
    ("UC claude-sonnet-5-5, 10/20 to 1/20", (0, 10, 1, 9), 0.5, 0.05, 0.011719, 0.45, [0.1916, 0.7084]),            # p = 2 * 12 / 2048; se = sqrt(11 - 81 / 20) / 20
    ("UC gpt-6.3-astra, 13/20 to 1/20", (1, 12, 0, 7), 0.65, 0.05, 0.000488, 0.6, [0.3853, 0.8147]),                  # p = 2 * 0.5 ** 12
    ("ccRCC claude-sonnet-5-5, 16/20 to 0/20", (0, 16, 0, 4), 0.8, 0.0, 0.000031, 0.8, [0.6247, 0.9753]),             # p = 2 * 0.5 ** 16
])
def test_the_mcnemar_cells_of_the_paper_are_reproduced(cell, pairs, vis_rate, bld_rate, p, diff, ci):
    r = mcnemar_exact_and_diff(*_pairs(*pairs))
    a, b, c, d = pairs
    assert r["n_pairs"] == 20 and r["transitions"] == {"both_correct": a, "visible_only_correct_b": b, "blinded_only_correct_c": c, "both_wrong": d}, cell
    assert (r["visible_correct"], r["blinded_correct"]) == (a + b, a + c) and r["visible_rate"] == vis_rate and r["blinded_rate"] == bld_rate
    assert abs(r["mcnemar_exact_p_two_sided"] - p) < 1e-6 and r["paired_diff_visible_minus_blinded"] == diff
    assert r["paired_diff_95_ci"] == ci
    assert r["visible_wilson_95_ci_descriptive"] == list(wilson_ci(a + b, 20)) and r["blinded_wilson_95_ci_descriptive"] == list(wilson_ci(a + c, 20))


def test_mcnemar_is_symmetric_in_the_direction_of_the_change_and_has_no_test_without_discordant_pairs():
    up, down = mcnemar_exact_and_diff(*_pairs(0, 1, 9, 10)), mcnemar_exact_and_diff(*_pairs(0, 9, 1, 10))
    assert up["mcnemar_exact_p_two_sided"] == down["mcnemar_exact_p_two_sided"] and up["paired_diff_visible_minus_blinded"] == -down["paired_diff_visible_minus_blinded"]
    none = mcnemar_exact_and_diff(*_pairs(5, 0, 0, 5))
    assert none["mcnemar_exact_p_two_sided"] == 1.0 and none["paired_diff_visible_minus_blinded"] == 0.0 and none["paired_diff_95_ci"] == [0.0, 0.0]
    clipped = mcnemar_exact_and_diff(*_pairs(0, 5, 0, 0))                                      # every pair changes: the interval is cut at the logical limits
    assert clipped["paired_diff_visible_minus_blinded"] == 1.0 and clipped["paired_diff_95_ci"][1] == 1.0 and clipped["paired_diff_95_ci"][0] == 1.0
    empty = mcnemar_exact_and_diff([], [])
    assert empty["n_pairs"] == 0 and empty["visible_rate"] is None and empty["blinded_rate"] is None and empty["paired_diff_visible_minus_blinded"] == 0.0


def test_the_wilson_intervals_agree_with_statsmodels_and_reproduce_the_percentages_of_the_paper():
    from statsmodels.stats.proportion import proportion_confint
    for k, n in [(10, 20), (1, 20), (16, 20), (13, 20), (0, 20), (0, 19), (19, 19), (1, 1), (3, 8), (7, 7), (0, 1)]:
        lo, hi = proportion_confint(k, n, alpha=0.05, method="wilson")
        assert abs(wilson_ci(k, n)[0] - lo) < 6e-5 and abs(wilson_ci(k, n)[1] - hi) < 6e-5, (k, n)
    pct = lambda k, n: tuple(round(100 * x, 1) for x in wilson_ci(k, n))
    assert pct(10, 20) == (29.9, 70.1) and pct(1, 20) == (0.9, 23.6) and pct(13, 20) == (43.3, 81.9) and pct(16, 20) == (58.4, 91.9) and pct(0, 20) == (0.0, 16.1)
    assert pct(0, 19) == (0.0, 16.8) and pct(19, 19) == (83.2, 100.0)                                      # the intervals of the renal verifier before and after the port
    assert wilson_ci(0, 0) == (0.0, 0.0) and wilson_ci(3, -2) == (0.0, 0.0) and wilson_ci(1, 1)[0] > 0.2
    assert proportion_stats(3, 8) == {"k": 3, "n": 8, "rate": 0.375, "wilson_95_ci": list(wilson_ci(3, 8))}
    assert proportion_stats(0, 0) == {"k": 0, "n": 0, "rate": None, "wilson_95_ci": None}
    assert proportion_stats(1, 1)["rate"] == 1.0 and proportion_stats(2, 3)["rate"] == 0.6667


def test_the_holm_and_benjamini_hochberg_adjustments_are_attached_without_changing_the_rows():
    rows = [{"name": "a", "bootstrap_p_two_sided": 0.01}, {"name": "b", "bootstrap_p_two_sided": 0.04}, {"name": "c", "bootstrap_p_two_sided": 0.03}, {"name": "d", "bootstrap_p_two_sided": None}]
    out = attach_multiplicity(rows)
    assert [r["name"] for r in out] == ["a", "b", "c", "d"] and all("p_holm_adjusted_new" not in r for r in rows)             # the input is not modified
    assert np.allclose([r["p_holm_adjusted_new"] for r in out], [0.04, 0.09, 0.09, 1.0])                                     # 0.01 * 4, 0.03 * 3 and 0.04 * 2 made monotone, a missing p counts as 1
    assert np.allclose([r["p_bh_adjusted_new"] for r in out], [0.04, 0.16 / 3, 0.16 / 3, 1.0])                              # p * 4 / rank, made monotone from the largest
    assert attach_multiplicity([]) == []


def test_rank_biased_overlap_is_one_for_identical_lists_zero_for_disjoint_or_empty_ones_and_uses_p_equal_to_0_8_by_default():
    assert rbo_score(["A", "B", "C"], ["A", "B", "C"]) == 1.0 and rbo_score(["A", "B"], ["C", "D"]) == 0.0
    assert rbo_score([], ["A"]) == 0.0 and rbo_score(["A"], []) == 0.0 and rbo_score([], []) == 0.0
    a, b = ["A", "B", "C", "D"], ["B", "A", "D", "E"]
    p = 0.8
    acc = sum(p ** (d - 1) * len(set(a[:d]) & set(b[:d])) / d for d in range(1, 5))
    assert rbo_score(a, b) == round(acc / sum(p ** (d - 1) for d in range(1, 5)), 6) == rbo_score(a, b, p=0.8)
    assert rbo_score(a, b, p=0.5) != rbo_score(a, b, p=0.8) and 0 < rbo_score(a, b, p=0.5) < 1
    assert rbo_score(["A", "B"], ["A"]) == round((1.0 + 0.8 * 0.5) / 1.8, 6)                          # unequal lengths: the shorter list stops growing


def test_the_exact_jaccard_detail_is_case_insensitive_and_zero_for_two_empty_lists():
    d = exact_jaccard_detail(["il1b", "TNF", "tnf"], ["TNF", "IL6"])
    assert (d["n_a"], d["n_b"], d["n_intersection"], d["n_union"]) == (2, 2, 1, 3) and d["jaccard_fraction"] == "1/3" and math.isclose(d["jaccard_exact"], 1 / 3)
    assert d["intersection"] == ["TNF"] and d["only_in_a"] == ["IL1B"]
    assert exact_jaccard_detail([], [])["jaccard_exact"] == 0.0
