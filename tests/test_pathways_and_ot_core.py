"""Offline tests for P1.3 Pathways ORA (separated from TF activity) and P1.4 Open Targets tractability/safety/repurposing."""
from __future__ import annotations

from ucatlas.factory.opentargets_core import parse_target_profile
from ucatlas.factory.pathways_core import parse_gmt_text, run_pathway_ora


def test_pathway_ora_within_family_fdr_null_results_and_tf_separation():
    gmt = "\n".join([
        "Cytokine Signaling in Immune system\tR-HSA-1280215\t" + "\t".join([f"UP{i}" for i in range(15)] + [f"BG{i}" for i in range(5)]),
        "Extracellular matrix organization\tR-HSA-1474244\t" + "\t".join([f"DN{i}" for i in range(12)] + [f"BG{i}" for i in range(8)]),
        "Unrelated metabolic pathway\tR-HSA-9999999\t" + "\t".join(["UP0"] + [f"BG{i}" for i in range(20, 45)]),
    ])
    sets = parse_gmt_text(gmt, collection="Reactome")
    universe = [f"UP{i}" for i in range(25)] + [f"DN{i}" for i in range(20)] + [f"BG{i}" for i in range(400)]

    res = run_pathway_ora(
        up_genes=[f"UP{i}" for i in range(15)],
        down_genes=[f"DN{i}" for i in range(12)],
        universe_genes=universe,
        gene_sets=sets,
        min_set_size=10,
        max_set_size=500,
    )
    assert res["universe_size"] == 445
    assert res["upregulated"]["significant_count"] == 1
    assert res["upregulated"]["rows"][0]["pathway_id"] == "R-HSA-1280215"
    assert res["upregulated"]["rows"][0]["padj"] < 0.01
    assert len(res["upregulated"]["null_examples"]) >= 1  # unrelated pathway kept as null example
    assert res["downregulated"]["significant_count"] == 1
    assert res["downregulated"]["rows"][0]["pathway_id"] == "R-HSA-1474244"
    # Strictly separated from TF activity
    assert res["tf_activity"]["available"] is False
    assert "strictly separated" in res["tf_activity"]["status_reason"].lower()


def test_opentargets_tractability_safety_and_indication_split():
    raw_ra_target = {
        "id": "ENSG00000136244",
        "approvedSymbol": "IL6",
        "tractability": [
            {"modality": "AB", "label": "Approved Drug", "value": True},
            {"modality": "AB", "label": "UniProt loc high conf", "value": True},
            {"modality": "SM", "label": "High-Quality Pocket", "value": True},
            {"modality": "PR", "label": "Literature", "value": False},
        ],
        "geneticConstraint": [{"constraintType": "lof", "score": 0.12, "oe": 0.45, "oeUpper": 0.89}],
        "safetyLiabilities": [{"event": "Infection susceptibility", "datasource": "OpenTargets"}],
        "drugAndClinicalCandidates": {
            "rows": [
                {
                    "maxClinicalStage": "APPROVAL",
                    "diseases": [{"disease": {"id": "MONDO_0008383", "name": "rheumatoid arthritis"}}],
                    "drug": {
                        "id": "CHEMBL1", "name": "TOCILIZUMAB", "maximumClinicalStage": "APPROVAL",
                        "mechanismsOfAction": {"rows": [{"actionType": "ANTAGONIST", "targets": [{"approvedSymbol": "IL6"}]}]},
                    },
                },
                {
                    "maxClinicalStage": "PHASE_2",
                    "diseases": [{"disease": {"id": "EFO_0000384", "name": "Crohn disease"}}],
                    "drug": {
                        "id": "CHEMBL2", "name": "OLOKIZUMAB", "maximumClinicalStage": "PHASE_2",
                        "mechanismsOfAction": {"rows": [{"actionType": "ANTAGONIST", "targets": [{"approvedSymbol": "IL6"}]}]},
                    },
                },
            ]
        },
    }
    parsed = parse_target_profile(raw_ra_target, index_disease_id="MONDO:0008383", index_disease_name="rheumatoid arthritis")
    assert parsed["tractability"]["antibody"]["status"] == "clinical"
    assert parsed["tractability"]["small_molecule"]["status"] == "predicted_structural"
    assert parsed["tractability"]["protac"]["status"] == "not_reported"
    assert parsed["safety"]["gnomad_loeuf"] == 0.89
    assert parsed["safety"]["strongly_constrained"] is False
    assert parsed["safety"]["safety_liabilities_count"] == 1
    assert parsed["drugs"]["category"] == "index_disease"
    assert parsed["drugs"]["index_disease"][0]["drug"] == "TOCILIZUMAB"
    assert parsed["drugs"]["other_indications"][0]["drug"] == "OLOKIZUMAB"

    # Repurposing-only gene + broad drug (>5 targets) + missing LOEUF (never coerced to 0)
    raw_repurp = {
        "id": "ENSG00000149968",
        "approvedSymbol": "MMP3",
        "tractability": [{"modality": "SM", "label": "High-Quality Ligand", "value": True}],
        "geneticConstraint": [],
        "safetyLiabilities": [],
        "drugAndClinicalCandidates": {
            "rows": [
                {
                    "maxClinicalStage": "PHASE_3",
                    "diseases": [{"disease": {"id": "EFO_0000311", "name": "breast carcinoma"}}],
                    "drug": {
                        "id": "CHEMBL9", "name": "SELECTIVE_MMP3I", "maximumClinicalStage": "PHASE_3",
                        "mechanismsOfAction": {"rows": [{"actionType": "INHIBITOR", "targets": [{"approvedSymbol": "MMP3"}]}]},
                    },
                },
                {
                    "maxClinicalStage": "PHASE_2",
                    "diseases": [{"disease": {"id": "EFO_0000311", "name": "cancer"}}],
                    "drug": {
                        "id": "CHEMBL10", "name": "BROAD_MMPI", "maximumClinicalStage": "PHASE_2",
                        "mechanismsOfAction": {"rows": [{"actionType": "INHIBITOR", "targets": [{"approvedSymbol": f"MMP{i}"} for i in range(1, 8)]}]},
                    },
                },
            ]
        },
    }
    p2 = parse_target_profile(raw_repurp, index_disease_id="MONDO:0008383", index_disease_name="rheumatoid arthritis")
    assert p2["safety"]["gnomad_loeuf"] is None
    assert p2["safety"]["strongly_constrained"] is None
    assert p2["drugs"]["category"] == "other_indications"
    assert p2["drugs"]["other_indications"][0]["drug"] == "SELECTIVE_MMP3I"
    assert p2["drugs"]["ambiguous_or_broad"][0]["drug"] == "BROAD_MMPI"
