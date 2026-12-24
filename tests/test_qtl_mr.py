"""B13-M64: the common MR engine (synthetic data; the regression against the v3 estimates is scripts/qtl_mr_regression.py)."""
import gzip
import io
import json

import numpy as np
import pandas as pd
import pytest

from ucatlas import qtl_mr


def _study():
    return pd.DataFrame({
        "studyId": ["gtex-v10_ge_a", "gtex-v10_sqtl_b", "cedar_c", "sc_CD4_ENSG1", "sc_Bcell_ENSG1"],
        "projectId": ["GTEx-v10", "GTEx-v10", "CEDAR", "IBDverse", "IBDverse"],
        "studyType": ["eqtl", "sqtl", "eqtl", "sceqtl", "sceqtl"],
        "biosampleId": ["UBERON_1", "UBERON_1", "UBERON_2", None, None],
        "geneId": ["E1", "E1", "E2", "E1", "E1"], "nSamples": [100, 100, 50, 10, 10]})


def test_select_studies_by_project_type_biosample_and_label():
    sym = {"E1": "GENE1", "E2": "GENE2"}
    s = qtl_mr.select_studies([{"project": "GTEx-v10", "study_type": "sqtl", "biosample": ["UBERON_1"],
                                "biosample_names": {"UBERON_1": "kidney cortex"}}], _study(), sym)
    assert list(s["studyId"]) == ["gtex-v10_sqtl_b"] and s["label"].iloc[0] == "GTEx kidney cortex" and s["gene"].iloc[0] == "GENE1"
    cells = qtl_mr.select_studies([{"project": "IBDverse", "study_type": "sceqtl", "label_regex": r"sc_(.*)_ENSG"}], _study(), sym)
    assert sorted(cells["label"]) == ["Bcell", "CD4"]
    both = qtl_mr.select_studies([{"project": "GTEx-v10", "study_type": "eqtl"}, {"project": "CEDAR"}], _study(), sym)
    assert set(both["studyId"]) == {"gtex-v10_ge_a", "cedar_c"}                   # the union of selectors, one row per study


def test_filter_part_keeps_wanted_studies_and_reduces_the_locus():
    import pyarrow as pa
    import pyarrow.parquet as pq
    locus = [[{"variantId": "1_5_A_C", "posteriorProbability": 0.9, "beta": 0.2, "is95CredibleSet": True},
              {"variantId": "1_6_A_G", "posteriorProbability": 0.1, "beta": 0.1, "is95CredibleSet": False}]]
    t = pa.table({"studyLocusId": ["x"], "studyId": ["keep"], "variantId": ["1_5_A_C"], "chromosome": ["1"], "position": [5],
                  "beta": [0.2], "zScore": [6.0], "pValueMantissa": [1.0], "pValueExponent": [-9], "isTransQtl": [False], "locus": locus})
    buf = io.BytesIO()
    pq.write_table(t, buf)
    kept = qtl_mr.filter_part_bytes(buf.getvalue(), {"keep"}, 5e-8)
    assert len(kept) == 1 and json.loads(kept["locus"].iloc[0]) == [["1_5_A_C", 0.9, 0.2]]
    assert qtl_mr.filter_part_bytes(buf.getvalue(), {"other"}, 5e-8).empty
    assert qtl_mr.filter_part_bytes(buf.getvalue(), {"keep"}, 1e-12).empty              # p = 1e-9 is not below 1e-12


def _cs(**kw):
    base = {"studyLocusId": "L1", "studyId": "S1", "variantId": "1_100_A_G", "chromosome": "1", "position": 100, "beta": 0.5, "zScore": 5.0,
            "pValueMantissa": 1.0, "pValueExponent": -9, "isTransQtl": False, "se": 0.1, "p": 1e-9, "locus": json.dumps([["1_100_A_G", 0.9, 0.5], ["1_101_C_T", 0.1, 0.4]])}
    base.update(kw)
    return pd.DataFrame([base])


def test_instruments_filters_trans_mhc_and_fills_z_from_p():
    st = pd.DataFrame({"studyId": ["S1"], "gene": ["G"]})
    assert len(qtl_mr.instruments(_cs(), st, 5e-8, ["6", 25_000_000, 34_000_000], False)) == 1
    assert qtl_mr.instruments(_cs(isTransQtl=True), st, 5e-8, ["6", 25_000_000, 34_000_000], False).empty
    assert qtl_mr.instruments(_cs(chromosome="6", position=30_000_000), st, 5e-8, ["6", 25_000_000, 34_000_000], False).empty
    nz = _cs(zScore=np.nan)
    assert qtl_mr.instruments(nz, st, 5e-8, ["6", 25_000_000, 34_000_000], False).empty        # plasma rule: no z, no instrument
    filled = qtl_mr.instruments(nz, st, 5e-8, ["6", 25_000_000, 34_000_000], True)             # eQTL rule: |z| from the p-value
    assert len(filled) == 1 and 6.0 < float(filled["zScore"].iloc[0]) < 6.2


def _gwas(rows):
    return pd.DataFrame(rows, columns=["chrom", "pos", "effect", "other", "beta", "se", "p", "rsid"])


def test_harmonise_flips_alleles_skips_palindromes_and_uses_a_tag_when_the_lead_is_missing():
    cs = _cs().assign(gene="G")
    flipped = qtl_mr.harmonise(cs, _gwas([("1", "100", "A", "G", 0.2, 0.05, 1e-4, "rs1")]))      # outcome effect allele = ref: sign flips
    assert flipped["beta_outcome"].iloc[0] == pytest.approx(-0.2)
    same = qtl_mr.harmonise(cs, _gwas([("1", "100", "G", "A", 0.2, 0.05, 1e-4, "rs1")]))
    assert same["beta_outcome"].iloc[0] == pytest.approx(0.2)
    pal = _cs(variantId="1_100_A_T", locus=json.dumps([])).assign(gene="G")
    assert qtl_mr.harmonise(pal, _gwas([("1", "100", "A", "T", 0.2, 0.05, 1e-4, "rs1")])).empty
    tag = qtl_mr.harmonise(cs, _gwas([("1", "101", "T", "C", 0.1, 0.05, 1e-3, "rs2")]))           # lead missing: the credible-set tag is used
    assert tag["gwas_variant"].iloc[0] == "1_101_C_T" and tag["beta_exposure"].iloc[0] == pytest.approx(0.4)


def test_per_study_wald_ratio_and_ivw():
    h = pd.DataFrame({"gene": ["G"] * 2, "studyId": ["S"] * 2, "beta_exposure": [0.5, 0.5], "se_exposure": [0.1, 0.1],
                      "beta_outcome": [0.1, 0.3], "se_outcome": [0.05, 0.05], "p_exposure": [1e-9, 1e-10],
                      "lead_variant": ["a", "b"], "substitute_pp": [None, None]})
    ivw = qtl_mr.per_study(h).iloc[0]
    assert ivw["method"] == "IVW" and ivw["n_instruments"] == 2 and ivw["beta"] == pytest.approx(0.4)
    wald = qtl_mr.per_study(h.iloc[:1]).iloc[0]
    assert wald["method"] == "Wald ratio" and wald["beta"] == pytest.approx(0.2) and wald["se"] == pytest.approx(0.1)


def test_summarise_kinds():
    est = pd.DataFrame({"gene": ["G", "G", "H"], "studyId": ["a", "b", "c"], "n_instruments": [1, 3, 1], "min_p_exposure": [1e-9, 1e-8, 1e-9],
                        "p": [0.01, 0.2, 0.5], "beta": [0.1, 0.1, 0.1], "se": [0.05] * 3, "method": ["Wald ratio"] * 3})
    tissue = qtl_mr.summarise(est, "tissue").set_index("gene")
    assert tissue.loc["G", "studyId"] == "b" and tissue.loc["G", "studies"] == 2         # most instruments wins, not the smallest p
    cell = qtl_mr.summarise(est, "cell").set_index("gene")
    assert cell.loc["G", "studyId"] == "a" and cell.loc["G", "p"] == pytest.approx(0.02) and cell.loc["G", "p_raw"] == pytest.approx(0.01)
    with pytest.raises(ValueError):
        qtl_mr.summarise(est, "nope")


def test_read_outcome_both_formats(tmp_path):
    ssf = tmp_path / "ssf.tsv.gz"
    with gzip.open(ssf, "wt") as f:
        f.write("chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\tp_value\n1\t100\tG\tA\t0.2\t0.05\t1e-4\n2\t5\tC\tG\t0.1\t0.1\t0.5\n")
    g = qtl_mr.read_outcome(ssf, "gwas_ssf", {"1_100_A_G"})
    assert len(g) == 1 and g["effect"].iloc[0] == "G" and g["beta"].iloc[0] == pytest.approx(0.2)
    cat = tmp_path / "cat.tsv.gz"
    with gzip.open(cat, "wt") as f:
        f.write("hm_chrom\thm_pos\thm_effect_allele\thm_other_allele\thm_beta\tstandard_error\tp_value\thm_rsid\n1\t100\tG\tA\t0.3\t0.05\t1e-4\trs9\n")
    assert qtl_mr.read_outcome(cat, "gwas_catalog_harmonised", {"1_100_A_G"})["rsid"].iloc[0] == "rs9"
    with pytest.raises(ValueError):
        qtl_mr.read_outcome(cat, "other", set())


def test_controls_positive_and_negative():
    t = pd.DataFrame({"gene": ["TYMP", "UMOD", "USP28", "N1", "N2", "N3", "N4"], "beta": [-0.3, 0.2, 0.1, 0.1, 0.1, 0.1, 0.1],
                      "se": [0.1] * 7, "p": [0.003, 0.04, 0.4, 0.5, 0.6, 0.7, 0.01], "q": [0.1] * 7, "n_instruments": [1] * 7,
                      "method": ["Wald ratio"] * 7, "or_per_sd": [0.74, 1.2, 1.1, 1.1, 1.1, 1.1, 1.1]})
    pos = qtl_mr.evaluate_positive(t, [{"gene": "TYMP", "direction": -1}, {"gene": "UMOD", "direction": 1},
                                       {"gene": "USP28", "direction": -1}, {"gene": "MISSING", "direction": 1}])
    assert [i["recovered"] for i in pos["items"]] == [True, True, False, False] and pos["recovered"] == 2
    neg = qtl_mr.evaluate_negative(t, ["N1", "N2", "N3", "N4", "ABSENT"])
    assert neg["with_an_estimate"] == 4 and neg["p_below_alpha"] == 1 and neg["no_systematic_signal"] is True


def test_missing_extract_is_reported_not_skipped():
    c = {"p_instrument": 5e-8, "mhc": ["6", 1, 2], "q_coloc": 0.05, "outcome": {"file": "x", "format": "gwas_ssf"},
         "layers": {"L": {"kind": "tissue", "extract": "extra/does_not_exist.parquet", "select": [{"project": "p"}]}}}
    assert qtl_mr.run_layer("L", c) == {"status": "extract_missing", "extract": "extra/does_not_exist.parquet"}
