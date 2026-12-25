"""B16: the Hartung-Knapp sensitivity of the expression meta-analysis. The helper is checked against values worked out by hand."""
import numpy as np
from scipy import stats

from ucatlas import meta_sensitivity as ms
from ucatlas.expression import random_effects


def test_two_cohorts_give_the_t_distribution_with_one_degree_of_freedom():
    est, se, p, k = ms.hksj(np.array([1.0, 2.0]), np.array([0.1, 0.1]))                 # worked out by hand: tau2 = 0.49, both weights 2, variance 0.25
    assert k == 2 and abs(est - 1.5) < 1e-12 and abs(se - 0.5) < 1e-12
    assert abs(p - 2 * stats.t.sf(3.0, 1)) < 1e-12 and p > 0.2                           # the normal test of the pinned code gives 0.0027
    assert random_effects(np.array([1.0, 2.0]), np.array([0.1, 0.1]))[2] < 0.003


def test_the_variance_is_never_narrower_than_the_dersimonian_laird_one_and_the_p_value_never_smaller():
    rng = np.random.default_rng(3)
    for _ in range(200):
        k = int(rng.integers(2, 9))
        fc, se = rng.normal(0.5, 0.3, k), rng.uniform(0.05, 0.4, k)
        e, s, p, _ = ms.hksj(fc, se)
        e0, s0, p0, _, _ = random_effects(fc, se)
        assert abs(e - e0) < 1e-12 and s >= s0 - 1e-12 and p >= p0 - 1e-12


def test_a_gene_in_one_cohort_has_no_pooled_p_value():
    est, se, p, k = ms.hksj(np.array([0.7]), np.array([0.2]))
    assert k == 1 and est == 0.7 and np.isnan(se) and np.isnan(p)
