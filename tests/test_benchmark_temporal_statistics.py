"""B16 review: the exact McNemar test of the ground-truth benchmark and the DerSimonian-Laird pooling of the temporal holdout, against worked answers, scipy and statsmodels.

A mutation probe (evals/history.md, 2026-12-25) found no direct test of the DerSimonian-Laird pooling of the temporal holdout; neither module is changed."""
import numpy as np
from scipy import stats
from statsmodels.stats.meta_analysis import combine_effects

from ucatlas.benchmark_ground_truth import mcnemar_exact_two_sided
from ucatlas.temporal_holdout import _dersimonian_laird


def test_the_exact_mcnemar_test_has_worked_answers_and_ignores_the_order_of_the_discordant_counts():
    assert mcnemar_exact_two_sided(0, 0) == 1.0
    assert abs(mcnemar_exact_two_sided(0, 5) - 2 * 0.5 ** 5) < 1e-15                          # 1 / 16
    assert abs(mcnemar_exact_two_sided(1, 5) - 14 / 64) < 1e-15                               # n = 6: 2 * (1 + 6) / 64
    assert abs(mcnemar_exact_two_sided(8, 2) - 112 / 1024) < 1e-15                            # n = 10: 2 * (1 + 10 + 45) / 1024
    assert mcnemar_exact_two_sided(5, 1) == mcnemar_exact_two_sided(1, 5) and mcnemar_exact_two_sided(3, 3) == 1.0
    for b, c in ((7, 19), (12, 12), (0, 30), (4, 11)):
        assert abs(mcnemar_exact_two_sided(b, c) - stats.binomtest(min(b, c), b + c, 0.5).pvalue) < 1e-15


def test_one_cohort_returns_its_own_estimate_and_standard_error_with_the_variance_floor():
    mu, se, p = _dersimonian_laird(np.array([0.8]), np.array([0.4]))
    assert abs(mu - 0.8) < 1e-12 and abs(se - 0.4) < 1e-12 and abs(p - 2 * stats.norm.sf(2.0)) < 1e-12
    mu, se, p = _dersimonian_laird(np.array([0.5]), np.array([0.0]))                          # a zero standard error is floored at 1e-6 (variance 1e-12)
    assert abs(mu - 0.5) < 1e-12 and abs(se - 1e-6) < 1e-15 and p < 1e-300


def test_two_cohorts_worked_out_by_hand_and_homogeneous_cohorts_keep_the_fixed_effect_estimate():
    mu, se, p = _dersimonian_laird(np.array([1.0, 2.0]), np.array([0.1, 0.1]))                # Q = 50, tau2 = 0.49, weights 2, variance 1 / 4
    assert abs(mu - 1.5) < 1e-12 and abs(se - 0.5) < 1e-12 and abs(p - 2 * stats.norm.sf(3.0)) < 1e-12
    mu, se, p = _dersimonian_laird(np.array([1.0, 1.1]), np.array([0.5, 0.5]))                # Q = 0.02 < k - 1: tau2 is 0
    assert abs(mu - 1.05) < 1e-12 and abs(se - np.sqrt(1 / 8)) < 1e-12 and abs(p - 2 * stats.norm.sf(1.05 / np.sqrt(1 / 8))) < 1e-12


def test_the_pooled_estimate_agrees_with_statsmodels_over_random_sets_of_cohorts():
    rng = np.random.default_rng(21)
    for _ in range(30):
        k = int(rng.integers(2, 9))
        fc, se = rng.normal(0.5, 0.6, k), rng.uniform(0.05, 0.9, k)
        res = combine_effects(fc, se ** 2, method_re="dl")
        row = "random effect" if res.tau2 >= 0 else "fixed effect"                            # statsmodels does not truncate a negative tau2
        sf = res.summary_frame()
        mu, s, p = _dersimonian_laird(fc, se)
        assert abs(mu - sf.loc[row, "eff"]) < 1e-9 and abs(s - sf.loc[row, "sd_eff"]) < 1e-9
        assert abs(p - 2 * stats.norm.sf(abs(sf.loc[row, "eff"] / sf.loc[row, "sd_eff"]))) < 1e-12
