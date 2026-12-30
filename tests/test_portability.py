"""Multi-atlas portability, multi-omic ranking, --local-full, and strict cross-atlas isolation tests."""
from __future__ import annotations

import json
import os
import sqlite3
from pathlib import Path

import pytest

from ucatlas.atlas_app import (
    AtlasMCPService,
    PackageManager,
    QuestionRequest,
    ask_atlas,
    build_demo_package,
)
from ucatlas.atlas_app.adapters_registry import CCRCC_EXCLUDED_TYPES, COLITIS_EXCLUDED_TYPES
from ucatlas.atlas_app.packages import _write_manifest
from ucatlas.atlas_app.contracts import SUPPORTED_SCHEMA_VERSION
from ucatlas.graph import GraphStore, SCHEMA, evidence_id
from ucatlas.paths import GRAPH_DB

# Use the same explicit peer as the parity test, retaining the original sibling default.
_peer = Path(os.environ.get("ATLAS_PEER_REPO") or Path(__file__).resolve().parents[2] / "ccrcc-graphrag")
CCRCC_KG = _peer / "data" / "graph" / "kg.sqlite"


def _build_synthetic_atlas_with_collision(dest: Path, atlas_id: str, disease: str, contrast: str, pmid: str, lfc: float):
    """Build a tiny valid atlas with a deliberately colliding evidence_id + gene symbol to prove isolation."""
    dest.mkdir(parents=True, exist_ok=True)
    db = dest / "kg.sqlite"
    st = GraphStore(db)
    st.add_node("GENE:SHARED_TARGET", "Gene", "SHARED_TARGET", symbol="SHARED_TARGET")
    st.add_node(f"DISEASE:{atlas_id.upper()}", "Disease", disease)

    # Deliberately identical evidence_id across two different atlases (mirrors real EV:literature:1f4e8bd4d272 collision)
    colliding_id = "EV:omics_de:1f4e8bd4d272"
    unique_id = evidence_id("omics_de", atlas_id, "SHARED_TARGET", pmid)

    st.add_evidence(
        colliding_id,
        "omics_de",
        f"DATASET:{atlas_id.upper()}_MAIN",
        date="2026-12-22",
        gene="SHARED_TARGET",
        cohort=f"{atlas_id.upper()}_COHORT",
        layer="rna",
        log2fc=lfc,
        padj=1e-6,
        significant=True,
    )
    st.add_claim("GENE:SHARED_TARGET", "differentially_expressed_in", f"DISEASE:{atlas_id.upper()}", colliding_id)

    st.add_evidence(
        unique_id,
        "cohort_metadata",
        f"DATASET:{atlas_id.upper()}_META",
        date="2026-12-22",
        cohort=f"{atlas_id.upper()}_COHORT",
        summary=f"Cohort for {disease} ({pmid})",
    )
    st.add_claim(f"DISEASE:{atlas_id.upper()}", "has_cohort", f"DISEASE:{atlas_id.upper()}", unique_id)
    st.conn.commit()
    st.conn.close()

    chunks = [
        {"evidence_id": colliding_id, "source": f"DATASET:{atlas_id.upper()}_MAIN", "title": "SHARED_TARGET", "gene": "SHARED_TARGET", "text": f"SHARED_TARGET {disease}"},
        {"evidence_id": unique_id, "source": f"DATASET:{atlas_id.upper()}_META", "title": f"{atlas_id} cohort", "gene": "", "text": f"{atlas_id} cohort {disease}"},
    ]
    (dest / "chunks.json").write_text(json.dumps(chunks), encoding="utf-8")
    return _write_manifest(
        dest,
        {
            "atlas_id": atlas_id,
            "version": "1.0.0",
            "schema_version": SUPPORTED_SCHEMA_VERSION,
            "title": f"Synthetic {disease} Atlas",
            "disease": disease,
            "contrast_label": contrast,
            "provenance": f"Synthetic portability isolation fixture for {atlas_id}",
            "license": "CC0-1.0 / MIT",
            "redistributable": True,
            "exclusions": ["Synthetic fixture only."],
            "maintainers": ["Test"],
            "language": "en",
            "report_url": None,
            "is_synthetic": True,
        },
        ["kg.sqlite", "chunks.json"],
    )


def test_cross_atlas_colliding_key_isolation_and_hot_switch(tmp_path: Path):
    """Same gene symbol AND same EV ID in two installed atlases must never bleed citations, answers, or caches."""
    src_a = tmp_path / "src_a"
    src_b = tmp_path / "src_b"
    _build_synthetic_atlas_with_collision(src_a, "atlas_a", "disease alpha", "in alpha tissue", "PMID:11111", 2.50)
    _build_synthetic_atlas_with_collision(src_b, "atlas_b", "disease beta", "in beta tumour", "PMID:22222", -3.10)

    home = tmp_path / "home"
    pm = PackageManager(home=home)
    pm.install("atlas_a", source=src_a)
    pm.install("atlas_b", source=src_b)

    svc = AtlasMCPService(home=home)

    # Hot-switch A -> B -> A without restarting AtlasMCPService
    a1 = svc.explore_gene("atlas_a", "SHARED_TARGET")
    b1 = svc.explore_gene("atlas_b", "SHARED_TARGET")
    a2 = svc.explore_gene("atlas_a", "SHARED_TARGET")

    assert a1["records"][0]["props"]["log2fc"] == 2.50
    assert b1["records"][0]["props"]["log2fc"] == -3.10
    assert a2["records"][0]["props"]["log2fc"] == 2.50
    assert a1["records"][0]["source"] == "DATASET:ATLAS_A_MAIN"
    assert b1["records"][0]["source"] == "DATASET:ATLAS_B_MAIN"

    # Verify direction check respects each atlas's sign on the SAME colliding evidence_id
    chk_a = svc.verify_claims(
        "atlas_a",
        [{"statement": "SHARED_TARGET is higher in alpha tissue (log2FC 2.50).", "gene": "SHARED_TARGET", "evidence_ids": ["EV:omics_de:1f4e8bd4d272"]}],
    )
    assert chk_a["all_passed"] is True

    # Same claim must FAIL against atlas_b (opposite sign and wrong number!)
    chk_b_fail = svc.verify_claims(
        "atlas_b",
        [{"statement": "SHARED_TARGET is higher in alpha tissue (log2FC 2.50).", "gene": "SHARED_TARGET", "evidence_ids": ["EV:omics_de:1f4e8bd4d272"]}],
    )
    assert chk_b_fail["all_passed"] is False

    # LangGraph ask_atlas hot-switch uses each atlas's disease-specific contrast_label
    ra = ask_atlas(QuestionRequest(question="What does the atlas show for SHARED_TARGET?", atlas_id="atlas_a"), home=home)
    rb = ask_atlas(QuestionRequest(question="What does the atlas show for SHARED_TARGET?", atlas_id="atlas_b"), home=home)
    ra2 = ask_atlas(QuestionRequest(question="What does the atlas show for SHARED_TARGET?", atlas_id="atlas_a"), home=home)

    assert ra.status == "answered" and "2.50" in (ra.answer or "") and "in alpha tissue" in (ra.answer or "")
    assert rb.status == "answered" and "-3.10" in (rb.answer or "") and "in beta tumour" in (rb.answer or "")
    assert ra2.status == "answered" and "2.50" in (ra2.answer or "")
    assert all(c.atlas_id == "atlas_a" for c in ra.citations)
    assert all(c.atlas_id == "atlas_b" for c in rb.citations)


@pytest.fixture(scope="module")
def shared_real_packages_home(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Export real colitis (clean) and ccrcc once per module to keep full pytest fast."""
    home = tmp_path_factory.mktemp("real_atlases_home")
    pm = PackageManager(home=home)
    if GRAPH_DB.exists():
        pm.install("colitis", source_kg=GRAPH_DB)
    if CCRCC_KG.exists():
        pm.install("ccrcc", source_kg=CCRCC_KG)
    return home


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="Local colitis kg.sqlite not present")
def test_colitis_multiomic_ranking_and_local_full_flag(shared_real_packages_home: Path, tmp_path: Path):
    """Verify SERPINB5 returns key multi-omic layers first, and --local-full marks redistributable=False."""
    pm_shared = PackageManager(home=shared_real_packages_home)
    with pm_shared.open_store("colitis") as st:
        assert st.manifest.redistributable is True
        types_present = set(st.stats()["evidence_by_type"].keys())
        assert not (types_present & set(COLITIS_EXCLUDED_TYPES))

        top_serpin = st.explore_gene("SERPINB5", limit=12)
        top_types = [r.type for r in top_serpin]
        assert "expression_meta" in top_types[:3]
        assert "proteomics_de" in top_types[:4]
        assert "composition_effect" in top_types[:8]
        assert "mendelian_randomization_gut" in top_types[:10]

    resp = ask_atlas(QuestionRequest(question="What does the atlas show for SERPINB5?", atlas_id="colitis"), home=shared_real_packages_home)
    assert resp.status == "answered"
    assert "SERPINB5" in (resp.answer or "")
    assert "log2FC" in (resp.answer or "")

    # Install --local-full in isolated tmp_path: includes all local types and marks redistributable=False
    pm_full = PackageManager(home=tmp_path)
    full_info = pm_full.install("colitis", source_kg=GRAPH_DB, version="2026.11.28-full", local_full=True)
    assert full_info["redistributable"] is False
    assert full_info["local_full"] is True
    with pm_full.open_store("colitis", version="2026.11.28-full") as st_full:
        assert st_full.manifest.redistributable is False
        full_types = set(st_full.stats()["evidence_by_type"].keys())
        assert "genetic_target" in full_types


@pytest.mark.skipif(not (GRAPH_DB.exists() and CCRCC_KG.exists()), reason="Both local UC and ccRCC kg.sqlite required")
def test_real_colitis_and_ccrcc_portability_and_isolation(shared_real_packages_home: Path):
    """End-to-end portability test on real UC and ccRCC graphs (strictly read-only on ccrcc-graphrag)."""
    pm = PackageManager(home=shared_real_packages_home)
    doc = pm.doctor()
    assert doc["ok"] is True
    by_id = {p["atlas_id"]: p for p in doc["packages"]}
    assert set(by_id) == {"colitis", "ccrcc"}
    assert by_id["ccrcc"]["redistributable"] is True
    assert by_id["colitis"]["redistributable"] is True

    with pm.open_store("ccrcc") as cc_st:
        cc_types = set(cc_st.stats()["evidence_by_type"].keys())
        assert not (cc_types & set(CCRCC_EXCLUDED_TYPES))
        assert "omics_de" in cc_types and "tcga_de" in cc_types and "depmap_dependency" in cc_types

    svc = AtlasMCPService(home=shared_real_packages_home)

    # Hot-switch colitis -> ccrcc -> colitis on overlapping gene CA9 and SERPINB5
    uc_ca9 = svc.explore_gene("colitis", "CA9", limit=10)
    cc_ca9 = svc.explore_gene("ccrcc", "CA9", limit=10)
    uc_serpin = svc.explore_gene("colitis", "SERPINB5", limit=10)

    assert uc_ca9["atlas_id"] == "colitis" and uc_ca9["found"] is True
    assert cc_ca9["atlas_id"] == "ccrcc" and cc_ca9["found"] is True
    assert uc_serpin["atlas_id"] == "colitis" and uc_serpin["found"] is True
    assert all(r["atlas_id"] == "ccrcc" for r in cc_ca9["records"])
    assert all(r["atlas_id"] == "colitis" for r in uc_ca9["records"])

    # Cross-atlas citation rejection: a ccRCC-only evidence_id must fail in colitis
    cc_only_id = next(r["evidence_id"] for r in cc_ca9["records"] if r["type"] == "tcga_de")
    cross_chk = svc.get_evidence("colitis", [cc_only_id])
    assert cross_chk["valid_count"] == 0
    assert cross_chk["invalid_ids"] == [cc_only_id]

    # Plot data on CA9 in ccRCC returns CPTAC/TCGA/confirmatory/survival/dependency series
    cc_plot = svc.plot_data_gene("ccrcc", "CA9")
    assert cc_plot["found"] is True
    assert len(cc_plot["expression_by_cohort"]) >= 2

    # Conversational ask_atlas on ccRCC CA9 + cohort provenance
    r_cc_ca9 = ask_atlas(QuestionRequest(question="What does the atlas show for CA9?", atlas_id="ccrcc"), home=shared_real_packages_home)
    assert r_cc_ca9.status == "answered"
    assert "CA9" in (r_cc_ca9.answer or "")
    assert "ccRCC" in (r_cc_ca9.answer or "")
    assert all(c.atlas_id == "ccrcc" for c in r_cc_ca9.citations)

    r_cc_cohorts = ask_atlas(QuestionRequest(question="Which cohorts and datasets appear in this atlas version?", atlas_id="ccrcc"), home=shared_real_packages_home)
    assert r_cc_cohorts.status == "answered"
    assert r_cc_cohorts.citations
    assert all(c.atlas_id == "ccrcc" for c in r_cc_cohorts.citations)
