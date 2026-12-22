"""Offline integration tests for Universal Atlas Core (minimal, partial, 5 connectors, incompatible, total abstention, draft preview, reproducibility)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ucatlas.factory import (
    build_atlas_from_config,
    draft_atlas_config,
    write_synthetic_connector_fixture,
)
from ucatlas.factory.proteins3d_core import package_proteins_payload


def _rich_offline_inputs(seed: int = 13) -> dict:
    rng = np.random.default_rng(seed)
    genes = ["MMP3", "CXCL13", "IL6", "STAT1", "TNFAIP6", "PPARG", "AQP8", "CDH1"] + [f"PROT{i}" for i in range(40)]
    cohorts = {}
    for gse, shift in [("GSE91001", 0.0), ("GSE91002", 0.15)]:
        mat = rng.normal(loc=6.0, scale=0.35, size=(len(genes), 12))
        for i in range(5):
            mat[i, :6] += 2.6 + shift
        for i in (5, 6, 7):
            mat[i, :6] -= 2.2 + shift
        cohorts[gse] = {"matrix": pd.DataFrame(mat, index=genes, columns=[f"S{j}" for j in range(12)]), "case_idx": list(range(6)), "control_idx": list(range(6, 12))}

    ot = {
        "id": "MONDO_0008383",
        "name": "rheumatoid arthritis",
        "associatedTargets": {
            "rows": [
                {"score": 0.90, "target": {"id": "ENSG00000136244", "approvedSymbol": "IL6"}, "datatypeScores": [{"id": "genetic_association", "score": 0.85}]},
                {"score": 0.72, "target": {"id": "ENSG00000149968", "approvedSymbol": "MMP3"}, "datatypeScores": [{"id": "genetic_association", "score": 0.35}]},
                {"score": 0.65, "target": {"id": "ENSG00000156234", "approvedSymbol": "CXCL13"}, "datatypeScores": [{"id": "genetic_association", "score": 0.25}]},
            ]
        },
        "drugAndClinicalCandidates": {
            "rows": [
                {
                    "maxClinicalStage": "APPROVAL",
                    "drug": {"id": "CHEMBL1", "name": "TOCILIZUMAB", "maximumClinicalStage": "APPROVAL", "mechanismsOfAction": {"rows": [{"targets": [{"approvedSymbol": "IL6"}]}]}},
                }
            ]
        },
    }
    ot_details = {
        "ENSG00000136244": {
            "id": "ENSG00000136244", "approvedSymbol": "IL6",
            "tractability": [{"modality": "AB", "label": "Approved Drug", "value": True}],
            "geneticConstraint": [{"constraintType": "lof", "score": 0.1, "oe": 0.5, "oeUpper": 0.92}],
            "safetyLiabilities": [{"event": "Infection risk"}],
            "drugAndClinicalCandidates": {
                "rows": [{
                    "maxClinicalStage": "APPROVAL",
                    "diseases": [{"disease": {"id": "MONDO_0008383", "name": "rheumatoid arthritis"}}],
                    "drug": {"id": "CHEMBL1", "name": "TOCILIZUMAB", "maximumClinicalStage": "APPROVAL", "mechanismsOfAction": {"rows": [{"actionType": "ANTAGONIST", "targets": [{"approvedSymbol": "IL6"}]}]}},
                }]
            },
        },
        "ENSG00000149968": {
            "id": "ENSG00000149968", "approvedSymbol": "MMP3",
            "tractability": [{"modality": "SM", "label": "High-Quality Pocket", "value": True}],
            "geneticConstraint": [{"constraintType": "lof", "score": 0.05, "oe": 0.6, "oeUpper": 0.85}],
            "safetyLiabilities": [],
            "drugAndClinicalCandidates": {
                "rows": [{
                    "maxClinicalStage": "PHASE_2",
                    "diseases": [{"disease": {"id": "EFO_0000311", "name": "other cancer"}}],
                    "drug": {"id": "CHEMBL2", "name": "REPURP_MMP3I", "maximumClinicalStage": "PHASE_2", "mechanismsOfAction": {"rows": [{"actionType": "INHIBITOR", "targets": [{"approvedSymbol": "MMP3"}]}]}},
                }]
            },
        },
    }
    uniprot = {
        "IL6": {"gene": "IL6", "accession": "P05231", "protein_name": "Interleukin-6", "url": "https://www.uniprot.org/uniprotkb/P05231"},
        "MMP3": {"gene": "MMP3", "accession": "P08254", "protein_name": "Stromelysin-1", "url": "https://www.uniprot.org/uniprotkb/P08254"},
    }
    gmt = (
        "Cytokine Signaling\tR-HSA-1280215\t" + "\t".join(["IL6", "MMP3", "CXCL13", "STAT1", "TNFAIP6"] + [f"PROT{i}" for i in range(10)]) + "\n"
        "Barrier Program\tR-HSA-1234567\t" + "\t".join(["PPARG", "AQP8", "CDH1"] + [f"PROT{i}" for i in range(10, 22)])
    )
    string_edges = [
        {"source_gene": "IL6", "target_gene": "MMP3", "combined_score": 0.91, "experimental_score": 0.6, "database_score": 0.8, "relation_kind": "string_physical_experimental", "source_db": "STRING v12.0"},
        {"source_gene": "IL6", "target_gene": "CXCL13", "combined_score": 0.78, "experimental_score": 0.0, "database_score": 0.5, "relation_kind": "string_functional_association", "source_db": "STRING v12.0"},
    ]
    sample_pdb = "ATOM      1  CA  ALA A   1      10.000  10.000  10.000  1.00 91.00           C\nEND\n"
    af_payload = package_proteins_payload(
        proteins=[{
            "gene": "IL6", "accession": "P05231", "protein_name": "Interleukin-6",
            "species": "Homo sapiens", "isoform": "canonical (F1)", "chain": "A",
            "residue_count": 1, "mean_plddt": 91.0, "model": "AF-P05231-F1", "version": "4",
            "source_url": "https://alphafold.ebi.ac.uk/entry/P05231", "uniprot_url": "https://www.uniprot.org/uniprotkb/P05231",
            "sha256": "0" * 64, "experimental": False, "evidence_type": "Predicted monomer", "pockets": [], "pdb": sample_pdb,
        }],
        unavailable=[{"gene": "MMP3", "accession": "P08254", "reason": "test_unavailable"}],
    )
    return {
        "cohorts": cohorts,
        "open_targets": ot,
        "ot_target_details": ot_details,
        "uniprot": uniprot,
        "pathways_gmt": gmt,
        "string_edges": string_edges,
        "alphafold_structures": af_payload,
    }


def test_full_five_connectors_draft_preview_zero_cdn_split_site_and_reproducibility(tmp_path: Path):
    proj = tmp_path / "full_proj"
    proj.mkdir()
    opt_specs = {}
    for key in ("sc_summary", "spatial_summary", "proteomics_de", "mr_results", "treatment_response"):
        rel = f"connectors/{key}.parquet"
        _, sha = write_synthetic_connector_fixture(key, proj / rel, disease="rheumatoid arthritis", genes=["IL6", "MMP3", "CXCL13"])
        opt_specs[key] = {
            "path": rel, "enabled": True, "expected_sha256": sha, "source": "synthetic",
            "species": "Homo sapiens", "disease": "rheumatoid arthritis", "organ": "synovium",
            "license": "CC0 1.0", "redistributable": True, "reviewed": True, "reviewed_by": "Tester",
        }

    # Unapproved config MUST be blocked in production, allowed ONLY with allow_draft_preview=True
    draft = draft_atlas_config(
        proj,
        atlas_id="ra_full_synth",
        version="2.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[
            {"gse_id": "GSE91001", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE91002", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers={
            "bulk_expression": {"enabled": True, "required": True},
            "open_targets": {"enabled": True},
            "pathways": {"enabled": True},
            "safety": {"enabled": True},
            "uniprot": {"enabled": True},
            "string_network": {"enabled": True},
            "alphafold_structures": {"enabled": True},
            "literature": {"enabled": True, "required": False},  # unimplemented -> must NOT be announced active
        },
        optional_parquets=opt_specs,
        sensitivity={"n_replicates": 100, "seed": 42, "concentration": 20.0},
        approved=False,
    )
    assert draft["ready_to_build"] is False

    with pytest.raises(PermissionError, match="Build blocked"):
        build_atlas_from_config(draft["config_path"], offline_inputs=_rich_offline_inputs())

    b1 = build_atlas_from_config(
        draft["config_path"],
        output_dir=tmp_path / "out1",
        offline_inputs=_rich_offline_inputs(),
        allow_draft_preview=True,
        emit_split_site=True,
    )
    b2 = build_atlas_from_config(
        draft["config_path"],
        output_dir=tmp_path / "out2",
        offline_inputs=_rich_offline_inputs(),
        allow_draft_preview=True,
        emit_split_site=False,
    )

    assert b1["build_mode"] == "draft_preview"
    # Deterministic reproducibility across two independent builds
    d1 = json.loads(Path(b1["decisions_json"]).read_text(encoding="utf-8"))
    d2 = json.loads(Path(b2["decisions_json"]).read_text(encoding="utf-8"))
    assert d1["summary"] == d2["summary"]
    assert d1["blocks"] == d2["blocks"]

    cov = json.loads(Path(b1["coverage_json"]).read_text(encoding="utf-8"))
    by_layer = {l["key"]: l for l in cov["layers"]}
    assert by_layer["literature"]["implemented"] is False
    assert by_layer["literature"]["processed"] is False
    for lk in ("single_cell", "spatial", "proteomics", "genetics_mr", "treatment_response", "pathways", "string_network", "alphafold_structures"):
        assert by_layer[lk]["processed"] is True, lk

    # Single-file HTML has ZERO CDN URLs, draft banner, all 5 connector tabs, Cytoscape, 3Dmol, traffic lights
    html_txt = Path(b1["report_html"]).read_text(encoding="utf-8")
    assert "https://cdn.plot.ly/plotly-2.35.2.min.js" not in html_txt
    assert "TECHNICAL DRAFT PREVIEW" in html_txt
    for marker in ('id="tab-coverage"', 'id="tab-cohorts"', 'id="tab-validation"', 'id="tab-pathways"', 'id="tab-network"', 'id="tab-proteins"', 'id="tab-opt_sc"', 'id="tab-opt_spatial"', 'id="tab-opt_prot"', 'id="tab-opt_mr"', 'id="tab-opt_tx"', 'id="cy-box"', 'id="protein-canvas"', 'class="lt-badge'):
        assert marker in html_txt, f"Missing marker: {marker}"

    # Split static site assets exist locally
    site_dir = Path(b1["split_site_dir"])
    assert (site_dir / "index.html").exists()
    for asset in ("plotly.min.js", "cytoscape.min.js", "3Dmol-min.js", "proteins.b64"):
        assert (site_dir / "assets" / asset).exists()

    # Removing one optional connector (sc_summary) removes ONLY tab-opt_sc without altering ranking scores
    opt_no_sc = {k: v for k, v in opt_specs.items() if k != "sc_summary"}
    d_nosc = draft_atlas_config(
        proj,
        atlas_id="ra_full_synth",
        version="2.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[
            {"gse_id": "GSE91001", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE91002", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers={"bulk_expression": {"enabled": True, "required": True}, "open_targets": {"enabled": True}},
        optional_parquets=opt_no_sc,
        sensitivity={"n_replicates": 100, "seed": 42, "concentration": 20.0},
        approved=False,
    )
    b3 = build_atlas_from_config(d_nosc["config_path"], output_dir=tmp_path / "out3", offline_inputs=_rich_offline_inputs(), allow_draft_preview=True)
    html3 = Path(b3["report_html"]).read_text(encoding="utf-8")
    assert 'id="tab-opt_sc"' not in html3
    assert 'id="tab-opt_mr"' in html3


def test_minimal_package_bulk_only(tmp_path: Path):
    proj = tmp_path / "minimal_proj"
    proj.mkdir()
    draft = draft_atlas_config(
        proj,
        atlas_id="ra_minimal",
        version="1.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[
            {"gse_id": "GSE91001", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE91002", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers={
            "bulk_expression": {"enabled": True, "required": True},
            "open_targets": {"enabled": False},
            "pathways": {"enabled": False},
            "safety": {"enabled": False},
            "uniprot": {"enabled": False},
            "string_network": {"enabled": False},
            "alphafold_structures": {"enabled": False},
            "literature": {"enabled": False},
        },
        sensitivity={"n_replicates": 50, "seed": 42, "concentration": 20.0},
        approved=False,
    )
    res = build_atlas_from_config(
        draft["config_path"],
        output_dir=tmp_path / "out_min",
        offline_inputs={"cohorts": _rich_offline_inputs()["cohorts"]},
        allow_draft_preview=True,
    )
    cov = json.loads(Path(res["coverage_json"]).read_text(encoding="utf-8"))
    by_layer = {l["key"]: l for l in cov["layers"]}
    assert by_layer["bulk_expression"]["processed"] is True
    assert by_layer["open_targets"]["processed"] is False
    assert by_layer["pathways"]["processed"] is False
    assert by_layer["literature"]["implemented"] is False
    html_txt = Path(res["report_html"]).read_text(encoding="utf-8")
    assert "https://cdn.plot.ly/plotly-2.35.2.min.js" not in html_txt
    assert '<script src="https://cdn.' not in html_txt
    assert 'id="tab-expression"' in html_txt
    assert 'id="tab-coverage"' in html_txt
    assert 'id="tab-pathways"' not in html_txt
    assert 'id="tab-proteins"' not in html_txt


def test_partial_package_and_visual_module_invariance(tmp_path: Path):
    """Adding visual/presentation modules (STRING network, 3D proteins) must not alter ranking scores or Dirichlet intervals."""
    proj = tmp_path / "partial_proj"
    proj.mkdir()
    base_layers = {
        "bulk_expression": {"enabled": True, "required": True},
        "open_targets": {"enabled": True},
        "pathways": {"enabled": False},
        "safety": {"enabled": False},
        "uniprot": {"enabled": False},
        "string_network": {"enabled": False},
        "alphafold_structures": {"enabled": False},
    }
    visual_layers = {
        **base_layers,
        "uniprot": {"enabled": True},
        "string_network": {"enabled": True},
        "alphafold_structures": {"enabled": True},
    }
    d_base = draft_atlas_config(
        proj / "base",
        atlas_id="ra_partial",
        version="1.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[
            {"gse_id": "GSE91001", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE91002", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers=base_layers,
        sensitivity={"n_replicates": 100, "seed": 42, "concentration": 20.0},
        approved=False,
    )
    d_vis = draft_atlas_config(
        proj / "vis",
        atlas_id="ra_partial",
        version="1.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[
            {"gse_id": "GSE91001", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE91002", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers=visual_layers,
        sensitivity={"n_replicates": 100, "seed": 42, "concentration": 20.0},
        approved=False,
    )
    r_base = build_atlas_from_config(
        d_base["config_path"],
        output_dir=tmp_path / "out_base",
        offline_inputs=_rich_offline_inputs(),
        allow_draft_preview=True,
    )
    r_vis = build_atlas_from_config(
        d_vis["config_path"],
        output_dir=tmp_path / "out_vis",
        offline_inputs=_rich_offline_inputs(),
        allow_draft_preview=True,
    )
    dec_base = json.loads(Path(r_base["decisions_json"]).read_text(encoding="utf-8"))
    dec_vis = json.loads(Path(r_vis["decisions_json"]).read_text(encoding="utf-8"))
    assert dec_base["summary"] == dec_vis["summary"]
    def _calc_signature(dec_obj: dict) -> list:
        sig = []
        for blk in dec_obj["blocks"]:
            sig.append((
                blk["key"],
                blk["eligible_count"],
                [
                    (c["gene"], c["score"], c["sensitivity"], c["components"], c.get("meta_log2fc"), c.get("meta_padj"))
                    for c in blk.get("cards", [])
                ],
                blk.get("abstentions", []),
            ))
        return sig
    assert _calc_signature(dec_base) == _calc_signature(dec_vis)
    assert 'id="tab-proteins"' not in Path(r_base["report_html"]).read_text(encoding="utf-8")
    assert 'id="tab-proteins"' in Path(r_vis["report_html"]).read_text(encoding="utf-8")


def test_total_abstention_and_incompatible_connector_rejection(tmp_path: Path):
    proj = tmp_path / "abst_proj"
    proj.mkdir()
    # 1. Total abstention (threshold requires min_cohorts_sig=5 when only 2 cohorts exist -> 0/16 filled)
    strict_profiles = {
        "profiles": [
            {
                "key": k,
                "title": f"Strict {k}",
                "weights": {"expression": 0.6, "replication": 0.4},
                "min_score": 0.4,
                "min_abs_log2fc": 0.5,
                "max_padj": 0.05,
                "min_cohorts_sig": 5,
            }
            for k in ("target", "novel", "repurposing", "biomarker")
        ]
    }
    d_abst = draft_atlas_config(
        proj,
        atlas_id="ra_total_abst",
        version="1.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[
            {"gse_id": "GSE91001", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE91002", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers={"bulk_expression": {"enabled": True, "required": True}, "open_targets": {"enabled": True}},
        ranking=strict_profiles,
        selection={"min_per_list": 0, "max_per_list": 4},
        sensitivity={"n_replicates": 50, "seed": 42, "concentration": 20.0},
        approved=False,
    )
    r_abst = build_atlas_from_config(
        d_abst["config_path"],
        output_dir=tmp_path / "out_abst",
        offline_inputs=_rich_offline_inputs(),
        allow_draft_preview=True,
    )
    dec = json.loads(Path(r_abst["decisions_json"]).read_text(encoding="utf-8"))
    assert dec["summary"]["chosen"] == 0
    assert dec["summary"]["abstained_slots"] == 16
    assert dec["summary"]["abstention_rate"] == pytest.approx(1.0)
    assert dec["summary"]["problems"] == []
    assert "Explicit abstention" in Path(r_abst["report_html"]).read_text(encoding="utf-8")

    # 2. Incompatible connector format (missing required columns + wrong disease) must be cleanly rejected
    bad_dir = tmp_path / "bad_conn"
    bad_dir.mkdir()
    bad_pq = bad_dir / "connectors" / "mr_results.parquet"
    bad_pq.parent.mkdir(parents=True)
    pd.DataFrame({"wrong_col": ["IL6"], "val": [1.0]}).to_parquet(bad_pq, index=False)
    d_bad = draft_atlas_config(
        bad_dir,
        atlas_id="ra_bad_conn",
        version="1.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[
            {"gse_id": "GSE91001", "case_pattern": "RA", "control_pattern": "healthy"},
            {"gse_id": "GSE91002", "case_pattern": "RA", "control_pattern": "healthy"},
        ],
        layers={"bulk_expression": {"enabled": True, "required": True}, "genetics_mr": {"enabled": True, "required": True}},
        optional_parquets={
            "mr_results": {
                "path": "connectors/mr_results.parquet",
                "enabled": True,
                "species": "Homo sapiens",
                "disease": "ulcerative colitis",
                "organ": "colon",
                "license": "CC0 1.0",
                "redistributable": True,
                "reviewed": True,
                "reviewed_by": "Tester",
            }
        },
        sensitivity={"n_replicates": 50, "seed": 42, "concentration": 20.0},
        approved=False,
    )
    r_bad = build_atlas_from_config(
        d_bad["config_path"],
        output_dir=tmp_path / "out_bad",
        offline_inputs=_rich_offline_inputs(),
        allow_draft_preview=True,
    )
    cov_bad = json.loads(Path(r_bad["coverage_json"]).read_text(encoding="utf-8"))
    mr_layer = {l["key"]: l for l in cov_bad["layers"]}["genetics_mr"]
    assert mr_layer["processed"] is False
    assert cov_bad["warnings"] or cov_bad["errors"]
