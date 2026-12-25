"""B16: the second outcome of the colitis Mendelian-randomisation layers (FinnGen R13, K11_UC_STRICT2). The measures are the ones fixed in evals/history.md before the
file was downloaded; these tests use small synthetic tables, so they run without the data."""
import pandas as pd

from ucatlas import second_outcome as so


def _table(genes, beta, se, p, q):
    return pd.DataFrame({"gene": genes, "studyId": "S", "beta": beta, "se": se, "p": p, "q": q})


def test_conversion_keeps_the_wanted_positions_and_names_the_columns_the_engine_reads():
    src = iter(["#chrom\tpos\tref\talt\trsids\tnearest_genes\tpval\tmlogp\tbeta\tsebeta\taf_alt\n",
                "1\t100\tA\tG\trs1,rs2\tX\t0.01\t2\t0.5\t0.1\t0.2\n",
                "1\t101\tA\tG\trs3\tX\t0.5\t0.3\t0.1\t0.1\t0.2\n",
                "23\t50\tC\tT\t\tY\t0.2\t0.7\t-0.2\t0.1\t0.3\n",
                "chr2\t7\tT\tC\trs9\tZ\t0.3\t0.5\t0.3\t0.2\t0.4\n"])
    out = list(so.finngen_to_ssf(src, {("1", "100"), ("X", "50"), ("2", "7")}))
    assert out[0].split("\t")[:3] == ["chromosome", "base_pair_location", "effect_allele"] and out[0].strip().endswith("rsid")
    rows = [r.rstrip("\n").split("\t") for r in out[1:]]
    assert rows == [["1", "100", "G", "A", "0.5", "0.1", "0.01", "rs1"], ["X", "50", "T", "C", "-0.2", "0.1", "0.2", ""], ["2", "7", "C", "T", "0.3", "0.2", "0.3", "rs9"]]


def test_expected_same_sign_is_one_half_at_the_nominal_threshold_and_ignores_the_sign():
    assert abs(float(so.expected_same_sign(1.959964 * 0.1, 0.1)) - 0.5) < 1e-6
    assert float(so.expected_same_sign(-0.5, 0.1)) == float(so.expected_same_sign(0.5, 0.1))
    assert float(so.expected_same_sign(0.0, 0.1)) < 0.03


def test_replication_counts_the_sign_and_applies_the_exact_one_sided_binomial():
    g = [f"G{i}" for i in range(12)]
    first = _table(g, [1.0] * 12, 0.1, 1e-6, 0.001)
    sign = [1.0] * 10 + [-1.0] * 2                                                  # 10 of 12 keep the sign: P(X >= 10) = 79 / 4096
    second = _table(g, sign, 0.1, [0.001] * 10 + [0.5, 0.6], 0.5)
    r = so.replication(first, second)
    assert r["same_sign"] == [10, 12] and r["nominal_replication"] == [10, 12]
    assert abs(r["same_sign_binomial_p_one_sided"] - 79 / 4096) < 1e-4
    assert r["verdict"] == "replicates in direction"


def test_replication_is_not_judged_with_fewer_than_ten_testable_genes_and_ignores_non_hits():
    g = [f"G{i}" for i in range(8)]
    first = _table(g + ["N"], [1.0] * 9, 0.1, 0.5, [0.001] * 8 + [0.9])
    second = _table(g + ["N"], [1.0] * 8 + [-1.0], 0.1, 0.5, 0.5)
    r = so.replication(first, second)
    assert r["significant_first_and_tested_second"] == 8 and r["same_sign"] == [8, 8]                  # the non-hit N is not in the share
    assert r["verdict"].startswith("not judged")


def test_a_share_below_the_fixed_threshold_does_not_replicate_even_if_it_is_above_one_half():
    g = [f"G{i}" for i in range(20)]
    first = _table(g, [1.0] * 20, 0.1, 1e-6, 0.001)
    second = _table(g, [1.0] * 13 + [-1.0] * 7, 0.1, 0.5, 0.5)                       # 0.65 < 0.70
    assert so.replication(first, second)["verdict"] == "does not replicate in direction"


def test_genes_significant_only_in_the_second_outcome_are_listed_apart():
    first = _table(["A", "B"], [1.0, 1.0], 0.1, 0.5, [0.001, 0.9])
    second = _table(["A", "B", "C"], [1.0, 1.0, 1.0], 0.1, 0.5, [0.001, 0.01, 0.02])
    assert [x["gene"] for x in so.new_in_second(first, second)] == ["B", "C"]


def test_the_specification_is_the_one_written_before_the_download():
    o = so.SECOND_OUTCOME
    assert o["n_total"] == 7447 + 491820 and o["format"] == "gwas_ssf" and o["log_odds"] is True and len(o["md5"]) == 32 and o["bytes"] == 803752575
    assert o["source_file"].startswith("finngen_r13_uc_strict2/") and o["file"].endswith(".ssf.tsv.gz")
    assert (so.SAME_SIGN_MIN, so.MIN_TESTABLE, so.COVERAGE_MIN) == (0.70, 10, 0.90)


def test_second_config_changes_only_the_outcome_and_leaves_the_input_alone():
    c = {"outcome": {"name": "first"}, "layers": {"plasma": {}}, "p_instrument": 5e-8}
    c2 = so.second_config(c)
    assert c["outcome"] == {"name": "first"} and c2["outcome"]["name"] == so.SECOND_OUTCOME["name"] and c2["layers"] == c["layers"] and c2["p_instrument"] == 5e-8


def test_the_instruments_of_a_layer_are_counted_only_over_its_own_studies_when_two_layers_share_a_table():
    inst = pd.DataFrame({"studyId": ["gtex_a", "gtex_a", "gtex_b", "cell_x", "cell_x", "cell_y"]})
    assert so.layer_instrument_count(inst, {"gtex_a", "gtex_b"}) == 3 and so.layer_instrument_count(inst, {"cell_x", "cell_y"}) == 3
    assert so.layer_instrument_count(inst, set()) == 0


def test_the_estimate_that_replicates_is_the_one_of_the_same_study_even_when_the_second_outcome_has_no_q():
    first = pd.DataFrame({"gene": ["A"] * 12, "studyId": [f"S{i}" for i in range(12)], "beta": 1.0, "se": 0.1, "p": 1e-6, "q": 0.001})
    second = first[["gene", "studyId", "se", "p"]].assign(beta=[1.0] * 11 + [-1.0], p=0.001)                  # no q column: per-study estimates of the harmonised instruments
    r = so.replication(first, second)
    assert r["same_sign"] == [11, 12] and r["tested_in_both"] == 12


# ---------------------------------------------------------------------------------------------------- boundaries of the rule written before the download
def test_the_verdict_has_sharp_boundaries_at_ten_genes_a_share_of_seventy_percent_and_p_below_five_percent():
    assert so._verdict(0.9, 0.001, 9).startswith("not judged") and so._verdict(None, None, 50).startswith("not judged")
    assert so._verdict(0.7, 0.01, 10) == "replicates in direction"                       # exactly ten genes and exactly 70% pass
    assert so._verdict(0.69, 0.01, 10) == "does not replicate in direction"
    assert so._verdict(0.9, 0.05, 20) == "does not replicate in direction"               # p must be below 0.05, not equal to it
    assert so._verdict(0.9, 0.2, 20) == "does not replicate in direction"                # a large share with a large p (and the reverse) is not enough
    assert so._verdict(0.5, 0.001, 20) == "does not replicate in direction"


def test_replication_reports_every_measure_for_a_worked_example():
    g = [f"G{i}" for i in range(12)]
    q = [1e-6] * 10 + [0.05, 0.07]                                                       # q = 0.05 is not significant (strictly below), 0.07 is not either: ten hits
    first = _table(g, [0.1 * (i + 1) for i in range(12)], 0.05, 0.001, q)
    sign = [1.0] * 8 + [-1.0] * 2 + [1.0, 1.0]
    p2 = [0.04, 0.05, 0.2, 0.001, 0.5, 0.5, 0.5, 0.5, 0.001, 0.001, 0.001, 0.001]        # 0.05 is not nominal; 0.001 of the two reversed signs does not count
    second = _table(g, [s * 0.1 * (i + 1) for i, s in enumerate(sign)], 0.1, p2, 0.5)
    r = so.replication(first, second)
    assert (r["estimates_first"], r["significant_first"], r["estimates_second"], r["tested_in_both"], r["significant_first_and_tested_second"]) == (12, 10, 12, 12, 10)
    assert r["same_sign"] == [8, 10] and r["same_sign_share"] == 0.8
    assert r["nominal_replication"] == [2, 10] and r["nominal_replication_share"] == 0.2      # G0 (p = 0.04) and G3 (p = 0.001); G1 has p = 0.05 exactly and the two reversed genes do not count
    bound = sum(float(so.expected_same_sign(0.1 * (i + 1), 0.1)) for i in range(10))
    assert abs(r["expected_nominal_replication_upper_bound"] - round(bound, 2)) < 1e-9
    assert abs(r["same_sign_binomial_p_one_sided"] - 56 / 1024) < 1e-3                       # P(X >= 8 of 10) = 56 / 1024
    assert r["verdict"] == "does not replicate in direction"                                 # 0.8 passes the share but p = 0.055 does not pass 0.05
    assert abs(r["spearman_rho_all_tested"] - round(float(__import__("scipy.stats", fromlist=["x"]).spearmanr(first["beta"], second["beta"])[0]), 4)) < 1e-9
    assert abs(r["pearson_r_all_tested"] - round(float(__import__("numpy").corrcoef(first["beta"], second["beta"])[0, 1]), 4)) < 1e-9


def test_a_smaller_q_cut_removes_hits_and_the_default_is_five_percent():
    g = [f"G{i}" for i in range(12)]
    first = _table(g, [1.0] * 12, 0.1, 0.001, [0.001] * 6 + [0.02] * 6)
    second = _table(g, [1.0] * 12, 0.1, 0.001, 0.5)
    assert so.replication(first, second)["significant_first_and_tested_second"] == 12
    assert so.replication(first, second, q_cut=0.01)["significant_first_and_tested_second"] == 6
    assert so.replication(first, second, q_cut=0.001)["significant_first_and_tested_second"] == 0         # q = 0.001 is not below 0.001
    assert so.replication(first, second, q_cut=0.001)["verdict"].startswith("not judged")


def test_the_correlation_of_all_tested_estimates_needs_three_estimates_that_vary():
    two = so.replication(_table(["A", "B"], [1.0, 2.0], 0.1, 0.5, 0.5), _table(["A", "B"], [1.0, 2.0], 0.1, 0.5, 0.5))
    assert "spearman_rho_all_tested" not in two                                         # two estimates
    flat = so.replication(_table(["A", "B", "C"], [1.0, 1.0, 1.0], 0.1, 0.5, 0.5), _table(["A", "B", "C"], [1.0, 2.0, 3.0], 0.1, 0.5, 0.5))
    assert "spearman_rho_all_tested" not in flat                                        # the first outcome does not vary
    flat2 = so.replication(_table(["A", "B", "C"], [1.0, 2.0, 3.0], 0.1, 0.5, 0.5), _table(["A", "B", "C"], [2.0, 2.0, 2.0], 0.1, 0.5, 0.5))
    assert "pearson_r_all_tested" not in flat2                                          # the second outcome does not vary
    mono = so.replication(_table(list("ABCD"), [1.0, 2.0, 3.0, 4.0], 0.1, 0.5, 0.5), _table(list("ABCD"), [1.0, 4.0, 9.0, 16.0], 0.1, 0.5, 0.5))
    assert mono["spearman_rho_all_tested"] == 1.0 and abs(mono["pearson_r_all_tested"] - 0.9844) < 1e-4


def test_new_in_second_is_sorted_by_q_limited_and_excludes_the_hits_of_the_first_outcome():
    g = [f"G{i}" for i in range(20)]
    first = _table(g, [1.0] * 20, 0.1, 0.5, [0.001] + [0.5] * 19)                         # only G0 is a hit of the first outcome
    second = _table(g, [0.123456] * 20, 0.1, [0.01234567] * 20, [0.001] + [0.01 + 0.002 * i for i in range(1, 20)])        # q of G1 is 0.012 ... G19 is 0.048
    out = so.new_in_second(first, second)
    assert len(out) == 15 and out[0]["gene"] == "G1" and "G0" not in {x["gene"] for x in out}    # the smallest q first; G0 is a hit of the first outcome
    assert [x["q"] for x in out] == sorted(x["q"] for x in out)
    assert out[0]["beta"] == 0.1235 and out[0]["p"] == 0.0123                                # beta to four decimals, p to three significant figures
    assert [x["gene"] for x in so.new_in_second(first, second, top=3)] == ["G1", "G2", "G3"]
    assert [x["gene"] for x in so.new_in_second(first, second, q_cut=0.02)] == ["G1", "G2", "G3", "G4"]
    assert so.new_in_second(first, second, q_cut=0.012) == []                                # q = 0.012 is not below 0.012
    assert so.new_in_second(first, _table(g, [1.0] * 20, 0.1, 0.5, [0.05] * 20)) == []       # q = 0.05 is not significant


def test_the_plasma_subsets_split_the_hits_by_robustness_and_keep_the_three_controls(monkeypatch):
    import numpy as np
    from ucatlas import qtl_sensitivity as qs

    genes = [f"G{i}" for i in range(12)] + ["IL12B", "IL10", "CD274"]
    first = pd.DataFrame({"gene": genes, "studyId": "S", "beta": 1.0, "se": 0.1, "p": 1e-6, "q": [1e-6] * 14 + [0.2]})              # CD274 is not a hit of the first outcome
    est2 = pd.DataFrame({"gene": genes, "studyId": "S", "beta": [1.0] * 6 + [-1.0] * 6 + [1.0, -1.0, 1.0], "se": 0.1, "p": 0.001, "q": 0.5})
    sens = pd.DataFrame({"gene": genes, "q": [0.001] * 15, "q_random": [0.001] * 6 + [0.5] * 9})                                    # the first six stay significant with random effects
    monkeypatch.setattr(so, "_first_table", lambda layer: first)
    monkeypatch.setattr(so.pd, "read_parquet", lambda *a, **k: pd.DataFrame({"studyId": ["S"], "nSamples": [1000]}))
    monkeypatch.setattr(qs, "layer_table", lambda layer, st, rng: sens)
    out = so.plasma_subsets(first, est2)
    stay, lose = out["stay_significant_with_random_effects"], out["lose_significance_with_random_effects"]
    assert stay["genes_in_first"] == 6 and stay["same_sign"] == [6, 6]
    assert lose["genes_in_first"] == 8 and lose["same_sign"] == [1, 8]                       # 14 hits minus the six that stay: six reversed genes and IL10 reverse, IL12B keeps its sign
    assert [c["gene"] for c in out["controls"]] == ["IL12B", "IL10", "CD274"]
    assert [c["same_sign"] for c in out["controls"]] == [True, False, True] and out["controls"][0]["second"] == {"beta": 1.0, "p": 0.001}


def test_a_small_p_value_does_not_make_a_share_below_seventy_percent_replicate():
    g = [f"G{i}" for i in range(100)]
    first = _table(g, [1.0] * 100, 0.1, 1e-6, 0.001)
    second = _table(g, [1.0] * 65 + [-1.0] * 35, 0.1, 0.5, 0.5)                          # 65% keep the sign: P(X >= 65 of 100) = 0.0018, far below 0.05
    r = so.replication(first, second)
    assert r["same_sign_binomial_p_one_sided"] < 0.01 and r["same_sign_share"] == 0.65
    assert r["verdict"] == "does not replicate in direction"                               # the share is below 0.70 whatever the p value
    third = _table(g, [1.0] * 70 + [-1.0] * 30, 0.1, 0.5, 0.5)
    assert so.replication(first, third)["verdict"] == "replicates in direction"           # exactly 70% with p < 0.05


def test_three_estimates_are_enough_for_the_correlation():
    r = so.replication(_table(list("ABC"), [1.0, 2.0, 3.0], 0.1, 0.5, 0.5), _table(list("ABC"), [1.0, 2.0, 4.0], 0.1, 0.5, 0.5))
    assert r["spearman_rho_all_tested"] == 1.0 and "pearson_r_all_tested" in r


def test_a_gene_at_the_q_limit_in_the_first_outcome_is_not_one_of_its_hits():
    first = _table(["X", "Y"], [1.0, 1.0], 0.1, 0.5, [0.05, 0.001])                      # X sits on the limit: not a hit
    second = _table(["X", "Y"], [1.0, 1.0], 0.1, 0.5, [0.01, 0.001])
    assert [x["gene"] for x in so.new_in_second(first, second)] == ["X"]


def test_the_plasma_split_uses_strict_limits_on_both_the_first_q_and_the_random_effects_q(monkeypatch):
    from ucatlas import qtl_sensitivity as qs

    genes = ["STAY", "Q_ON_LIMIT", "R_ON_LIMIT", "NOT_A_HIT"]
    first = pd.DataFrame({"gene": genes, "studyId": "S", "beta": 1.0, "se": 0.1, "p": 1e-6, "q": [1e-6, 1e-6, 1e-6, 0.05]})
    est2 = pd.DataFrame({"gene": genes, "studyId": "S", "beta": 1.0, "se": 0.1, "p": 0.001, "q": 0.5})
    sens = pd.DataFrame({"gene": genes, "q": [0.001, 0.05, 0.001, 0.2], "q_random": [0.001, 0.001, 0.05, 0.001]})
    monkeypatch.setattr(so, "_first_table", lambda layer: first)
    monkeypatch.setattr(so.pd, "read_parquet", lambda *a, **k: pd.DataFrame({"studyId": ["S"], "nSamples": [1000]}))
    monkeypatch.setattr(qs, "layer_table", lambda layer, st, rng: sens)
    out = so.plasma_subsets(first, est2)
    stay, lose = out["stay_significant_with_random_effects"], out["lose_significance_with_random_effects"]
    assert stay["genes_in_first"] == 1 and stay["significant_first_and_tested_second"] == 1
    assert lose["genes_in_first"] == 2 and lose["significant_first_and_tested_second"] == 2        # the two genes on the limit lose; the gene that was never a hit is in neither
    assert out["controls"] == []                                                                   # none of the three plasma controls is in this table
