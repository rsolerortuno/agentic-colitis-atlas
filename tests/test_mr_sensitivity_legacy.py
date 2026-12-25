"""B16 review: the older MR sensitivity module (ucatlas.mr_sensitivity, the code behind the sensitivity records of the pinned graph) gives the same estimates as its generalisation ucatlas.qtl_sensitivity, whose estimators are tested against worked answers, statsmodels and scipy (test_qtl_sensitivity_estimators.py).

A mutation probe (evals/history.md, 2026-12-25) found no test of the older module at all; mr_sensitivity.py is not changed."""
import numpy as np
import pandas as pd
import pytest

from ucatlas import mr_sensitivity as old
from ucatlas import qtl_sensitivity as new


def _instruments(n, seed):
    rng = np.random.default_rng(seed)
    bx = rng.normal(0, 0.2, n)
    return pd.DataFrame({"gene": "G", "studyId": "S", "beta_exposure": bx, "se_exposure": rng.uniform(0.01, 0.05, n),
                         "beta_outcome": 0.4 * bx + rng.normal(0, 0.03, n), "se_outcome": rng.uniform(0.02, 0.06, n)})


def test_the_constants_of_the_older_module_are_those_of_the_generalisation():
    assert (old.N_OUTCOME, old.N_BOOT, old.RNG_SEED) == (new.N_OUTCOME, new.N_BOOT, new.RNG_SEED) == (12366 + 33609, 1000, 7)


def test_the_weighted_median_of_the_older_module_is_the_same_function():
    rng = np.random.default_rng(5)
    for n in (1, 2, 5, 9):
        b, w = rng.normal(size=n), rng.uniform(0.1, 3.0, n)
        assert old._wmedian(b, w) == new._wmedian(b, w)
    assert old._wmedian(np.array([4.0, 1.0, 3.0, 2.0]), np.ones(4)) == 2.5


@pytest.mark.parametrize("n", [1, 2, 3, 4, 7, 12])
def test_every_quantity_of_the_older_module_equals_the_same_quantity_of_the_generalisation(n):
    d = _instruments(n, 100 + n)
    a = old.per_estimate(d, 5000.0, np.random.default_rng(old.RNG_SEED))
    b = new.per_estimate(d, 5000.0, np.random.default_rng(old.RNG_SEED), old.N_OUTCOME)
    assert set(a) <= set(b)
    expected = {"n", "r2_exposure", "r2_outcome", "steiger_correct_direction"} | ({"cochran_q", "het_p"} if n >= 2 else set()) | ({"egger_slope", "egger_slope_p", "egger_intercept", "egger_intercept_p", "wmedian", "wmedian_se", "wmedian_p"} if n >= 3 else set())
    assert set(a) == expected
    for k, v in a.items():
        if isinstance(v, float):
            assert v == pytest.approx(b[k], rel=1e-12, abs=1e-12), k
        else:
            assert v == b[k], k
