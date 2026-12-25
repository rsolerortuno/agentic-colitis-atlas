"""B16 review: the statistics of the colitis expression stream (ucatlas.expression: Benjamini-Hochberg, Welch, paired t, patient means, DerSimonian-Laird, replication), against worked answers and scipy and
statsmodels. A mutation probe (evals/history.md, 2026-12-25) caught only 13 of 82 changes in these functions with the tests of the earlier blocks. Nothing in expression.py changed."""
import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.meta_analysis import combine_effects

from ucatlas import expression as E


# ------------------------------------------------------------------------------------------------------------------------------------ DerSimonian-Laird
def test_two_cohorts_worked_out_by_hand():
    est, se, p, i2, k = E.random_effects(np.array([1.0, 2.0]), np.array([0.1, 0.1]))
    assert k == 2 and abs(est - 1.5) < 1e-12 and abs(se - 0.5) < 1e-12 and abs(p - 2 * stats.norm.sf(3.0)) < 1e-12        # Q = 50, tau2 = 49 / 100 = 0.49, weights 2, variance 1 / 4
    assert abs(i2 - 0.98) < 1e-12                                                                                         # (Q - (k - 1)) / Q


def test_a_heterogeneity_below_its_degrees_of_freedom_is_truncated_to_the_fixed_effect_result():
    fc, s = np.array([1.00, 1.05, 0.95]), np.array([0.2, 0.2, 0.2])
    est, se, p, i2, k = E.random_effects(fc, s)
    q = np.sum((fc - fc.mean()) ** 2 / 0.04)
    assert q < 2 and i2 == 0.0 and abs(est - 1.0) < 1e-12 and abs(se - np.sqrt(0.04 / 3)) < 1e-12 and k == 3             # tau2 = 0: the random-effects estimate is the fixed-effect one


def test_a_single_valid_cohort_has_its_own_estimate_and_error_and_none_gives_missing_values():
    est, se, p, i2, k = E.random_effects(np.array([0.7, np.nan, 5.0, 1.0]), np.array([0.2, 0.1, 0.0, np.inf]))             # only the first cohort is usable (missing fc, zero se, infinite se)
    assert k == 1 and est == 0.7 and abs(se - 0.2) < 1e-12 and abs(p - 2 * stats.norm.sf(3.5)) < 1e-12 and i2 == 0.0
    none = E.random_effects(np.array([np.nan]), np.array([0.1]))
    assert none[4] == 0 and all(np.isnan(x) for x in none[:4])
    assert E.random_effects(np.array([]), np.array([]))[4] == 0
    assert E.random_effects(np.array([1.0, 2.0]), np.array([0.1, -0.1]))[4] == 1                                         # a negative error is not usable either


@pytest.mark.filterwarnings("ignore:invalid value encountered in sqrt")                              # statsmodels takes the root of a negative variance for some untruncated tau2
def test_the_estimate_and_error_agree_with_statsmodels_for_random_cohorts():
    rng = np.random.default_rng(4)
    checked = 0
    for _ in range(300):
        k = int(rng.integers(2, 9))
        fc, se = rng.normal(0.5, 0.6, k), rng.uniform(0.05, 0.9, k)
        res = combine_effects(fc, se ** 2, method_re="dl")
        row = "random effect" if res.tau2 >= 0 else "fixed effect"                                                         # statsmodels does not truncate a negative tau2
        sf = res.summary_frame()
        est, s, p, i2, kk = E.random_effects(fc, se)
        assert kk == k and abs(est - sf.loc[row, "eff"]) < 1e-9 and abs(s - sf.loc[row, "sd_eff"]) < 1e-9
        assert abs(p - 2 * stats.norm.sf(abs(sf.loc[row, "eff"] / sf.loc[row, "sd_eff"]))) < 1e-12
        q = float(res.q)
        assert abs(i2 - (max(0.0, (q - (k - 1)) / q) if q > 0 else 0.0)) < 1e-9
        checked += 1
    assert checked == 300


# ------------------------------------------------------------------------------------------------------------------------------------ Welch, paired, patient means, BH
def _frame(n_genes=4, n=8, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame(rng.normal(size=(n_genes, n)), columns=[f"s{i}" for i in range(n)], index=[f"G{i}" for i in range(n_genes)])


def test_welch_reports_the_difference_of_means_the_welch_error_and_the_scipy_test():
    x = _frame(n=9)
    a, b = [f"s{i}" for i in range(4)], [f"s{i}" for i in range(4, 9)]
    r = E.welch(x, a, b)
    t, p = stats.ttest_ind(x[a], x[b], axis=1, equal_var=False)
    assert np.allclose(r["log2fc"], x[a].mean(axis=1) - x[b].mean(axis=1)) and np.allclose(r["t"], t) and np.allclose(r["p"], p)
    assert np.allclose(r["se"], np.sqrt(x[a].var(axis=1, ddof=1) / 4 + x[b].var(axis=1, ddof=1) / 5))
    assert np.allclose(r["log2fc"] / r["se"], r["t"])                                                                     # the Welch t is the difference over this error
    assert (r["n1"] == 4).all() and (r["n2"] == 5).all() and np.allclose(r["mean_disease"], x[a].mean(axis=1)) and np.allclose(r["mean_control"], x[b].mean(axis=1))
    assert list(r.index) == list(x.index)


def test_the_paired_test_is_the_one_sample_test_of_the_differences():
    x = _frame(n=8, seed=3)
    a, b = [f"s{i}" for i in range(4)], [f"s{i}" for i in range(4, 8)]
    r = E.paired(x, a, b)
    d = x[a].values - x[b].values
    t, p = stats.ttest_1samp(d, 0, axis=1)
    assert np.allclose(r["log2fc"], d.mean(axis=1)) and np.allclose(r["se"], d.std(axis=1, ddof=1) / 2) and np.allclose(r["t"], t) and np.allclose(r["p"], p)
    assert np.allclose(r["log2fc"] / r["se"], r["t"]) and (r["n1"] == 4).all() and (r["n2"] == 4).all()
    assert np.allclose(r["mean_disease"], x[a].mean(axis=1)) and np.allclose(r["mean_control"], x[b].mean(axis=1)) and list(r.index) == list(x.index)


def test_the_biopsies_of_one_patient_in_one_group_are_averaged_and_unknown_columns_are_ignored():
    x = pd.DataFrame({"s1": [1.0, 10.0], "s2": [3.0, 20.0], "s3": [5.0, 30.0], "s4": [7.0, 40.0], "zz": [99.0, 99.0]}, index=["A", "B"])
    samples = pd.DataFrame({"sample": ["s1", "s2", "s3", "s4"], "patient": [1, 1, 1, 2], "group": ["inf", "inf", "ctl", "inf"]})
    m = E.patient_means(x, samples)
    assert sorted(m.columns) == ["1|ctl", "1|inf", "2|inf"]
    assert m.loc["A", "1|inf"] == 2.0 and m.loc["B", "1|inf"] == 15.0 and m.loc["A", "1|ctl"] == 5.0 and m.loc["B", "2|inf"] == 40.0
    assert list(m.index) == ["A", "B"]


def test_benjamini_hochberg_ignores_missing_p_values_and_keeps_them_missing():
    q = E._bh(pd.Series([0.01, 0.04, np.nan, 0.03]))
    assert np.allclose(q[[0, 1, 3]], [0.03, 0.04, 0.04]) and np.isnan(q[2])                                               # p * 3 / rank, made monotone, over the three that exist
    assert np.isnan(E._bh(pd.Series([np.nan, np.nan]))).all() and len(E._bh(pd.Series([], dtype=float))) == 0


# ------------------------------------------------------------------------------------------------------------------------------------ replication
def _de(rows_by_cohort):
    out = []
    for cohort, rows in rows_by_cohort.items():
        for gene, padj, fc in rows:
            out.append({"cohort": cohort, "contrast": "inflamed_vs_control", "gene": gene, "padj": padj, "log2fc": fc})
    return pd.DataFrame(out)


def test_replication_counts_the_discovery_changes_that_are_significant_in_the_same_direction_elsewhere():
    discovery = [("G1", 0.01, 2.0), ("G2", 0.01, -1.5), ("G3", 0.01, 0.9), ("G4", 0.05, 3.0), ("G5", 0.01, 1.0), ("G6", 0.01, 2.5), ("G7", 0.001, -2.0), ("G8", 0.01, 2.0)]
    # G3 changes by less than 1 log2 unit, G4 has padj equal to the limit: neither is a discovery change; G5 changes by exactly 1: it is one
    other = [("G1", 0.01, 1.5), ("G2", 0.01, 0.5), ("G5", 0.20, 1.0), ("G7", 0.04, -1.0), ("G8", 0.05, 1.0), ("G3", 0.001, 5.0), ("G4", 0.001, 5.0)]     # G8 sits on the padj limit: tested, not significant
    de = _de({E.COHORTS[0]: discovery, **{c: other for c in E.COHORTS[1:]}})
    r = E.replication(de)
    assert list(r["cohort"]) == E.COHORTS[1:]
    row = r.iloc[0]
    assert row["discovery_changes"] == 6                                                      # G1, G2, G5, G6, G7, G8
    assert row["tested"] == 5 and row["replicated_same_direction"] == 2                       # G6 is missing; G1 and G7 replicate; G2 has the opposite sign, G5 and G8 (padj = 0.05) are not significant
    assert row["share"] == 0.4
    d = pd.Series({"G1": 2.0, "G2": -1.5, "G5": 1.0, "G7": -2.0, "G8": 2.0}); o = pd.Series({"G1": 1.5, "G2": 0.5, "G5": 1.0, "G7": -1.0, "G8": 1.0})
    assert abs(row["rho"] - stats.spearmanr(d, o).statistic) < 1e-12
    strict = E.replication(de, padj=0.02, min_fc=2.0).iloc[0]                                 # G1, G6, G7 and G8 are discovery changes; G6 is missing and only G1 has padj below 0.02
    assert strict["discovery_changes"] == 4 and strict["tested"] == 3 and strict["replicated_same_direction"] == 1
    other_contrast = de[(de.cohort != E.COHORTS[0]) | (de.contrast == "inflamed_vs_control")].copy()
    other_contrast.loc[(other_contrast.cohort == E.COHORTS[0]) & (other_contrast.gene == "G1"), "contrast"] = "uc_vs_control"
    assert E.replication(other_contrast).iloc[0]["discovery_changes"] == 5                    # only the inflamed-versus-control contrast of the discovery cohort counts
