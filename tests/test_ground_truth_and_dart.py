"""Deterministic offline unit tests for Phase C ground-truth benchmark and DART cell-type analysis."""
from __future__ import annotations

import json
from pathlib import Path

from ucatlas.benchmark_ground_truth import evaluate_nomination_set, mcnemar_exact_two_sided
from ucatlas.dart_celltype import (
    audit_compartment_fidelity,
    evaluate_moa_concordance,
    normalize_compartment,
    score_gene_dart,
)


def test_nomination_set_enrichment_and_mcnemar():
    universe = {f"G{i}" for i in range(1000)}
    positives = {f"G{i}" for i in range(20)}
    nominated = {"G0", "G1", "G2", "G3", "G100", "G101", "G102", "G103", "G104", "G105"}

    res = evaluate_nomination_set(nominated, positives, universe)
    assert res["k_nominated"] == 10
    assert res["tp"] == 4
    assert res["precision_at_k"] == 0.4
    assert res["recall_at_k"] == 0.2
    assert res["fold_enrichment"] == 20.0
    assert res["fisher_p_greater"] < 1e-4

    # McNemar exact two-sided
    assert mcnemar_exact_two_sided(0, 0) == 1.0
    assert mcnemar_exact_two_sided(2, 2) == 1.0
    assert mcnemar_exact_two_sided(10, 0) < 0.005


def test_dart_directionality_offtarget_and_moa_concordance():
    up_gene = score_gene_dart(
        gene="TNF",
        meta_log2fc=2.4,
        meta_padj=1e-12,
        retained_fraction=0.75,
        composition_verdict="intrinsic",
        dominant_lineage="myeloid",
        dominant_lineage_share=0.82,
        n_atlases_agree=4,
        strongly_constrained=False,
        has_mendelian_lof=False,
        n_safety_events=0,
    )
    down_gene = score_gene_dart(
        gene="PPARG",
        meta_log2fc=-1.8,
        meta_padj=1e-8,
        retained_fraction=0.80,
        composition_verdict="intrinsic",
        dominant_lineage="epithelial",
        dominant_lineage_share=0.90,
        n_atlases_agree=4,
    )
    risky_gene = score_gene_dart(
        gene="RISKY",
        meta_log2fc=2.4,
        meta_padj=1e-12,
        retained_fraction=0.75,
        composition_verdict="intrinsic",
        dominant_lineage="myeloid",
        dominant_lineage_share=0.30,
        n_atlases_agree=1,
        strongly_constrained=True,
        has_mendelian_lof=True,
        n_safety_events=2,
    )

    assert up_gene["expected_therapeutic_moa"] == "inhibitor"
    assert down_gene["expected_therapeutic_moa"] == "agonist"
    assert risky_gene["dart_score"] < up_gene["dart_score"]
    assert len(risky_gene["off_target_alerts"]) == 4

    anc = evaluate_moa_concordance(
        {"TNF": up_gene, "PPARG": down_gene},
        {"TNF": "inhibitor", "PPARG": "agonist"},
    )
    assert anc["n_concordant"] == 2
    assert anc["concordance_rate"] == 1.0


def test_compartment_fidelity_audit(tmp_path: Path):
    findings = {
        "targets": [
            {"gene": "SERPINB5", "list": "known", "rationale": "Strongly epithelial expression in inflamed mucosa."},
            {"gene": "CXCL1", "list": "known", "rationale": "Driven by myeloid neutrophils and macrophages."},
            {"gene": "DRIFT", "list": "first_in_class", "rationale": "Attributed to endothelial vessels here."},
        ]
    }
    fp = tmp_path / "findings.json"
    fp.write_text(json.dumps(findings), encoding="utf-8")

    scores = {
        "SERPINB5": {"dominant_compartment": normalize_compartment("epithelial"), "dominant_lineage_share": 0.95},
        "CXCL1": {"dominant_compartment": normalize_compartment("myeloid"), "dominant_lineage_share": 0.72},
        "DRIFT": {"dominant_compartment": normalize_compartment("epithelial"), "dominant_lineage_share": 0.88},
    }
    audit = audit_compartment_fidelity(fp, scores)
    assert audit["targets_with_compartment_mention"] == 3
    assert audit["concordant_count"] == 2
    assert audit["compartment_fidelity_rate"] == round(2 / 3, 4)
