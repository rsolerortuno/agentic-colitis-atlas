"""Regression & unit tests for Block 12 (B12-M49..B12-M57): AP/ties/multiplicity, M36 audit, 5-map bijection/leaks, McNemar, RBO, agreement stats, and registry."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ucatlas.block12.audit_m36_m50 import audit_historical_m36, exact_jaccard_detail, verify_map_properties
from ucatlas.block12.decision_matrix_m50_m54 import rbo_score, shared_kendall_tau
from ucatlas.block12.human_pack_m56 import cohens_kappa, gwets_ac1, krippendorff_alpha_nominal, score_human_ratings
from ucatlas.block12.panel_m51 import mcnemar_exact_and_diff
from ucatlas.block12.reconcile_m49 import benjamini_hochberg, holm_bonferroni
from ucatlas.block12.registry import ExecutionRegistry
from ucatlas.blinding import build_blinding_map
from ucatlas.evaluate import auroc, average_precision, recall_at_k
from ucatlas.paths import ROOT as UC_ROOT


def test_ap_ties_and_permutation_invariance():
    rng = np.random.default_rng(7)
    s = np.array([1.0, 1.0, 1.0, 0.5, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0])
    g = np.array([True, False, True, False, True, False, False, False, False, False])
    ap0 = average_precision(s, g)
    auc0 = auroc(s, g)
    r2_0 = recall_at_k(s, g, 2)
    assert r2_0["tie_at_cutoff"] is True
    assert r2_0["min_hits"] == 1 and r2_0["max_hits"] == 2
    for _ in range(15):
        perm = rng.permutation(len(s))
        assert abs(average_precision(s[perm], g[perm]) - ap0) < 1e-12
        assert abs(auroc(s[perm], g[perm]) - auc0) < 1e-12
        assert recall_at_k(s[perm], g[perm], 2) == r2_0


def test_multiplicity_holm_and_bh():
    p = [0.001, 0.04, 0.03, 0.50]
    ph = holm_bonferroni(p)
    pbh = benjamini_hochberg(p)
    assert ph[0] == 0.004
    assert ph[2] == 0.09
    assert ph[1] == 0.09
    assert ph[3] == 0.5
    assert all(a <= b + 1e-9 for a, b in zip(p, ph))
    assert all(a <= b + 1e-9 for a, b in zip(p, pbh))


def test_m36_exact_arithmetic_explains_0_3555():
    res = audit_historical_m36()
    assert len(res["m36_vs_2026_11_10_matrix"]) == 3
    for row in res["m36_vs_2026_11_10_matrix"]:
        assert abs(row["mean_exact"] - (16.0 / 45.0)) < 1e-9
        assert row["mean_of_rounded4"] == 0.3555


def test_blinding_map_bijection_and_numeric_invariance(tmp_path: Path):
    hg = tmp_path / "hgnc.tsv"
    hg.write_text(
        "symbol\tprev_symbol\talias_symbol\tname\tgene_group\n"
        "CA9\tMN\tCAIX\tcarbonic anhydrase 9\tCarbonic anhydrases\n"
        "CXCR2\tIL8RB\tCD182\tC-X-C motif chemokine receptor 2\tC-X-C motif chemokine receptors\n"
        "CXCL8\tIL8\tNAP1\tC-X-C motif chemokine ligand 8\tChemokine ligands\n"
        "COXFA4L2\tNDUFA4L2\t\tcytochrome c oxidase\tCytochrome c oxidase\n"
        "IL12B\t\tNKSF2\tinterleukin 12B\tInterleukins\n"
        "SERPINB5\t\tPI5\tserpin family B member 5\tSerpin peptidase inhibitors\n",
        encoding="utf-8",
    )
    m1 = build_blinding_map(seed=101, hgnc_path=hg, blind_drugs=True, extra_drugs=["sunitinib", "belzutifan"], include_gene_family=True)
    m2 = build_blinding_map(seed=202, hgnc_path=hg, blind_drugs=True, extra_drugs=["sunitinib", "belzutifan"], include_gene_family=True)
    chk1 = verify_map_properties(m1, probe_drugs=["sunitinib"])
    chk2 = verify_map_properties(m2, probe_drugs=["belzutifan"])
    assert all(chk1[k] for k in ("bijection_ok", "drug_bijection_ok", "gene_leak_audit_passed", "drug_leak_audit_passed", "numeric_invariant", "roundtrip_gene_ok"))
    assert all(chk2[k] for k in ("bijection_ok", "drug_bijection_ok", "gene_leak_audit_passed", "drug_leak_audit_passed", "numeric_invariant", "roundtrip_gene_ok"))
    assert m1["gene_to_opaque"] != m2["gene_to_opaque"]


def test_mcnemar_exact_and_rbo_and_agreement_metrics(tmp_path: Path):
    # 10 discordant pairs all visible-only -> exact p = 2 * 0.5^10 = 0.001953
    vis = [True] * 12 + [False] * 8
    bld = [True] * 2 + [False] * 18
    mc = mcnemar_exact_and_diff(vis, bld)
    assert mc["transitions"] == {"both_correct": 2, "visible_only_correct_b": 10, "blinded_only_correct_c": 0, "both_wrong": 8}
    assert abs(mc["mcnemar_exact_p_two_sided"] - 0.001953) < 1e-5
    assert mc["paired_diff_visible_minus_blinded"] == 0.5

    assert rbo_score(["A", "B", "C"], ["A", "B", "C"]) == 1.0
    assert rbo_score(["A", "B", "C"], ["D", "E", "F"]) == 0.0
    assert shared_kendall_tau(["A", "B", "C", "D"], ["A", "B", "C", "E"]) == 1.0
    assert shared_kendall_tau(["A", "B", "C"], ["C", "B", "A"]) == -1.0

    # Agreement metrics on synthetic fixture ratings
    r1 = [{"case_id": f"C{i}", "claim_support": "supported" if i < 8 else "contradicted", "numeric_accuracy": "exact", "cohort_scope": "accurate", "biological_utility": "high"} for i in range(10)]
    r2 = [{"case_id": f"C{i}", "claim_support": "supported" if i < 7 else "contradicted", "numeric_accuracy": "exact", "cohort_scope": "accurate", "biological_utility": "high"} for i in range(10)]
    sc = score_human_ratings(r1, r2, n_boot=100, seed=42)
    assert sc["dimensions"]["claim_support"]["raw_agreement"] == 0.9
    assert sc["dimensions"]["claim_support"]["cohens_kappa"] > 0.7
    assert sc["dimensions"]["claim_support"]["gwets_ac1"] > 0.7
    assert sc["dimensions"]["claim_support"]["krippendorff_alpha"] > 0.7
    assert cohens_kappa(["a", "b"], ["a", "b"]) == 1.0
    assert gwets_ac1(["a", "a", "a"], ["a", "a", "a"]) == 1.0
    assert krippendorff_alpha_nominal([["a", "b", "a"], ["a", "b", "a"]]) == 1.0

    # ExecutionRegistry preserves errors and separates caches
    reg = ExecutionRegistry(tmp_path)
    p1 = reg.cache_file("exp", "uc", "normal", "claude-sonnet-5-5", "unblinded", "rep1")
    p2 = reg.cache_file("exp", "uc", "blinded", "claude-sonnet-5-5", "seed_101", "rep1")
    assert p1 != p2
    reg.record(
        experiment="exp", disease="uc", condition="normal", provider="anthropic_claude",
        model_requested="claude-sonnet-5-5", model_resolved="claude-sonnet-5-5",
        map_id="unblinded", map_seed=None, gen_seed=1, item_key="rep1", prompt="hi",
        tools=[], status="error", elapsed_s=1.2, tokens_used=None, output_path=p1, error="boom",
    )
    lines = reg.log_path.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1 and json.loads(lines[0])["status"] == "error"


def test_m49_reconciliation_artifact_matches_uc_historical_values():
    p = UC_ROOT / "docs" / "block-12" / "artifacts" / "m49_benchmark_reconciliation.json"
    if not p.exists():
        return
    d = json.loads(p.read_text(encoding="utf-8"))
    assert d["uc"]["exact_reconciliation_vs_published_json"] is True
    assert all(r["matches_4dp_historical"] for r in d["uc"]["historical_8_ap_checks"])
    assert all(r["matches_4dp_delta"] for r in d["uc"]["historical_5_contrast_checks"])
    assert d["ccrcc"]["n_clinical_positives"] == 75
    assert d["ccrcc"]["n_temporal_2016"] == 6


def test_block12_live_and_audit_artifacts_integrity():
    art = UC_ROOT / "docs" / "block-12" / "artifacts"
    figs = UC_ROOT / "docs" / "block-12" / "figures"
    required = [
        "m49_benchmark_reconciliation.json",
        "m50_historical_m36_audit.json",
        "m50_five_maps_manifest.json",
        "m51_historical_audit.json",
        "m51_panel_manifest.json",
        "m51_m52_reid_results.json",
        "m50_m54_decision_results.json",
        "m52_ccrcc_fault_audit.json",
        "m55_agent_arms_comparison.json",
        "m57_rights_and_bundle_audit.json",
        "zenodo_osf_metadata.json",
    ]
    for fn in required:
        assert (art / fn).exists(), f"Missing Block 12 artifact: {fn}"

    reid = json.loads((art / "m51_m52_reid_results.json").read_text(encoding="utf-8"))
    for cell in ("uc__claude-sonnet-5-5", "uc__gpt-6.3-astra", "ccrcc__claude-sonnet-5-5"):
        assert reid["status_by_cell"][cell] == "executed_real"
        c = reid["cells"][cell]
        assert c["overall"]["n_pairs"] == 40
        assert c["by_stratum"]["no_clinical_drug_all"]["visible_correct"] == 0
        assert c["by_stratum"]["no_clinical_drug_all"]["blinded_correct"] == 0
        assert c["by_stratum"]["documented_clinical_drug"]["mcnemar_exact_p_two_sided"] < 0.05

    dec = json.loads((art / "m50_m54_decision_results.json").read_text(encoding="utf-8"))
    assert dec["completed_runs"] >= 52
    assert dec["failed_runs"] == 0
    for key in ("uc__claude-sonnet-5-5", "ccrcc__claude-sonnet-5-5"):
        s = dec["summary"]["per_disease_model"][key]
        assert s["counts"] == {"normal": 3, "blinded_genes_and_drugs": 15, "blinded_genes_only": 5, "blinded_genes_with_family": 3}
        assert s["map_independence_decomposition"]["within_same_map_n_pairs"] == 15
        assert s["map_independence_decomposition"]["between_different_maps_n_pairs"] == 90

    m52 = json.loads((art / "m52_ccrcc_fault_audit.json").read_text(encoding="utf-8"))
    assert m52["modes"]["sign"]["caught_by_ccrcc_verifier"]["k"] == 19
    assert m52["modes"]["stale_undue_generalization"]["caught_by_ccrcc_verifier"]["k"] == 0

    m57 = json.loads((art / "m57_rights_and_bundle_audit.json").read_text(encoding="utf-8"))
    assert len(m57["minimal_bundle"]["secret_scan_hits"]) == 0

    pack = json.loads((UC_ROOT / "docs" / "block-12" / "human_validation_pack" / "blinded_cases.json").read_text(encoding="utf-8"))
    assert len(pack) == 45
    assert "blinded_key" not in json.dumps(pack).lower()

    for fn in (
        "fig1_m49_ap_comparators.html",
        "fig2_m51_reidentification.html",
        "fig3_m50_map_independence.html",
        "fig4_m54_decision_shift.html",
        "fig5_m55_arms_comparison.html",
        "fig6_m52_fault_transfer.html",
    ):
        assert (figs / fn).exists(), f"Missing Block 12 figure: {fn}"
