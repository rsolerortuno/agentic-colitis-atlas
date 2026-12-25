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
