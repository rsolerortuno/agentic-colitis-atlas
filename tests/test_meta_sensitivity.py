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


def test_cohorts_without_a_usable_standard_error_are_dropped():
    est, se, p, k = ms.hksj(np.array([1.0, 2.0, 3.0, np.nan]), np.array([0.1, 0.0, 0.1, 0.1]))   # a zero and a missing value are not cohorts
    assert k == 2 and abs(est - 2.0) < 1e-12


def test_homogeneous_cohorts_get_the_floor_of_the_dersimonian_laird_variance():
    est, se, p, k = ms.hksj(np.array([1.0, 1.0, 1.0]), np.array([0.1, 0.1, 0.1]))               # q = 0, tau2 = 0, three weights of 100: the HKSJ variance is 0 and the floor 1/300 applies
    assert k == 3 and abs(est - 1.0) < 1e-12 and abs(se - np.sqrt(1 / 300)) < 1e-12


def test_unexplained_heterogeneity_widens_the_variance_beyond_the_floor():
    fc, se = np.array([1.4, 0.5, -0.7]), np.array([0.3, 0.1, 0.7])                              # a case in which the HKSJ variance is the wider one (the audit checks 2,000 genes against statsmodels)
    w = 1 / se ** 2
    fixed = np.sum(w * fc) / np.sum(w)
    q = np.sum(w * (fc - fixed) ** 2)
    tau2 = (q - 2) / (np.sum(w) - np.sum(w ** 2) / np.sum(w))
    ws = 1 / (se ** 2 + tau2)
    est = np.sum(ws * fc) / np.sum(ws)
    var_hk, var_dl = np.sum(ws * (fc - est) ** 2) / (2 * np.sum(ws)), 1 / np.sum(ws)
    assert var_hk > 1.4 * var_dl                                                                  # the HKSJ variance is the larger one here, so it is the one that is returned
    e, s, p, k = ms.hksj(fc, se)
    assert k == 3 and abs(e - est) < 1e-12 and abs(s - np.sqrt(var_hk)) < 1e-12
    assert abs(p - 2 * stats.t.sf(abs(est / np.sqrt(var_hk)), 2)) < 1e-12


def test_meta_table_pools_each_gene_and_adjusts_over_the_genes_with_two_cohorts():
    import pandas as pd
    rows = []
    for gene, vals in {"A": [(0.8, 0.1), (1.0, 0.1), (0.9, 0.2)], "B": [(2.0, 0.1)], "C": [(0.5, 0.1), (0.1, 0.1)]}.items():
        for i, (lfc, s) in enumerate(vals):
            rows.append({"gene": gene, "contrast": "inflamed_vs_control", "log2fc": lfc, "se": s, "cohort": f"c{i}"})
    rows.append({"gene": "A", "contrast": "other_contrast", "log2fc": 9.0, "se": 0.01, "cohort": "x"})   # a contrast that the meta-analysis does not pool
    m = ms.meta_table(pd.DataFrame(rows)).set_index("gene")
    assert m["k"].to_dict() == {"A": 3, "B": 1, "C": 2}
    assert m.loc["B", ["q_dl", "q_hk"]].isna().all()                                            # one cohort: no q
    assert m.loc[["A", "C"], ["q_dl", "q_hk"]].notna().all().all()
    p = m.loc[["A", "C"], "p_hk"].to_numpy()
    expected = np.minimum(np.minimum.accumulate((np.sort(p) * 2 / np.arange(1, 3))[::-1])[::-1], 1)[np.argsort(np.argsort(p))]
    assert np.allclose(m.loc[["A", "C"], "q_hk"].to_numpy(), expected, rtol=1e-12)               # Benjamini-Hochberg over the two pooled genes only
    assert (m.loc[["A", "C"], "p_hk"] >= m.loc[["A", "C"], "p_dl"] - 1e-12).all() and (m.loc[["A", "C"], "se_hk"] >= m.loc[["A", "C"], "se_dl"] - 1e-12).all()


def test_the_top_list_breaks_ties_alphabetically():
    import pandas as pd
    genes = pd.Series(["G", "B", "D", "A", "C"])
    score = pd.Series([1.0, 2.0, 2.0, 1.0, 3.0])
    assert ms._top(score, genes, 4) == ["C", "B", "D", "A"]


def test_recompute_gates_the_expression_and_replication_streams_with_hartung_knapp_and_keeps_the_pinned_weights():
    import pandas as pd
    from ucatlas.config import load
    cfg = load()["convergence"]; sw = cfg["stream_weights"]; tw = load()["profiles"]["target"]
    comps = ["expression", "replication", "inflammation", "genetics", "literature", "tractability", "expression_up", "tissue_change", "tractability_predicted", "expression_any"]
    t = pd.DataFrame({"gene": ["A", "B", "C", "D", "E", "F"], "meta_log2fc": [1.5, -9.0, 2.0, 3.0, 0.6, 0.6], "n_cohorts_same_direction": [4, 8, 2, 8, 5, 5]})
    for c in comps:
        t[f"c_{c}"] = 0.0
    t["c_genetics"] = [0.25, 0.0, 0.5, 0.0, 0.0, 0.0]
    meta = pd.DataFrame({"gene": ["A", "B", "C", "E", "F"], "q_hk": [0.01, 0.01, 0.2, 0.07, 0.02]})   # D is not in the table; C and E are not significant (E sits between 0.05 and 0.10); F is significant with a small increase
    out = ms.recompute(t, meta)
    n_coh = len(ms.COHORTS)
    c_expr = np.array([min(1.5 / cfg["expression_cap"], 1), 1.0, 0.0, 0.0, 0.0, 0.6 / cfg["expression_cap"]])   # B is capped at 1; C and E fail the test; D is missing
    c_rep = np.array([4 / n_coh, 1.0, 0.0, 0.0, 0.0, 5 / n_coh])
    assert np.allclose(out["c_expression"].to_numpy(), c_expr)
    conv = sw["expression"] * c_expr + sw["replication"] * c_rep + sw["genetics"] * t["c_genetics"].to_numpy()
    assert np.allclose(out["convergence"].to_numpy(), conv)
    up = np.where(t["meta_log2fc"].to_numpy() > 0, c_expr, 0.0)                                  # the target profile counts only increases
    assert np.allclose(out["target"].to_numpy(), tw["expression_up"] * up + tw["genetics"] * t["c_genetics"].to_numpy())
