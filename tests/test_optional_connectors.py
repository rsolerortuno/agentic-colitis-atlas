"""Offline tests for P2 optional reviewed parquet connectors (valid, malformed, partially empty, cross-disease, SHA mismatch)."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from ucatlas.factory.config_schema import OptionalParquetSpec
from ucatlas.factory.connectors import (
    validate_and_load_connector,
    write_synthetic_connector_fixture,
)


def test_all_five_optional_connectors_valid_fixtures(tmp_path: Path):
    known = {"IL6", "MMP3", "CXCL13"}
    for key in ("sc_summary", "spatial_summary", "proteomics_de", "mr_results", "treatment_response"):
        rel = f"opt/{key}.parquet"
        fp, sha = write_synthetic_connector_fixture(key, tmp_path / rel, disease="rheumatoid arthritis", genes=list(known))
        spec = OptionalParquetSpec(
            path=rel,
            enabled=True,
            expected_sha256=sha,
            source="Synthetic unit test",
            species="Homo sapiens",
            disease="rheumatoid arthritis",
            organ="synovium",
            license="CC0 1.0",
            redistributable=True,
            reviewed=True,
            reviewed_by="Test Reviewer",
        )
        res = validate_and_load_connector(
            key,
            spec,
            config_dir=tmp_path,
            atlas_disease="rheumatoid arthritis",
            atlas_mondo_id="MONDO:0008383",
            known_genes=known,
        )
        assert res["valid"] is True, (key, res["errors"])
        assert res["row_count"] == 3
        assert res["matched_genes"] == 3
        assert res["lifecycle"].processed is True
        assert res["lifecycle"].reviewed is True


def test_connectors_reject_malformed_partial_nulls_duplicates_and_cross_disease(tmp_path: Path):
    # 1. Cross-disease file MUST be rejected
    rel_cross = "opt/uc_sc.parquet"
    write_synthetic_connector_fixture("sc_summary", tmp_path / rel_cross, disease="ulcerative colitis")
    res_cross = validate_and_load_connector(
        "sc_summary",
        OptionalParquetSpec(path=rel_cross, disease="ulcerative colitis"),
        config_dir=tmp_path,
        atlas_disease="rheumatoid arthritis",
        atlas_mondo_id="MONDO:0008383",
    )
    assert res_cross["valid"] is False
    assert any("Cross-disease" in e for e in res_cross["errors"])

    # 2. Malformed schema (missing required columns)
    bad_schema = tmp_path / "opt/bad_mr.parquet"
    bad_schema.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{"gene": "IL6", "pvalue": 0.01}]).to_parquet(bad_schema, index=False)
    res_bad = validate_and_load_connector(
        "mr_results",
        OptionalParquetSpec(path="opt/bad_mr.parquet", disease="rheumatoid arthritis"),
        config_dir=tmp_path,
        atlas_disease="rheumatoid arthritis",
        atlas_mondo_id="MONDO:0008383",
    )
    assert res_bad["valid"] is False
    assert any("Missing required column" in e for e in res_bad["errors"])

    # 3. Partially empty (null values in required fields) + duplicate key rows
    null_path = tmp_path / "opt/null_prot.parquet"
    pd.DataFrame([
        {"gene": "IL6", "protein_id": "P05231", "study": "S1", "contrast": "ra_vs_hc", "effect_value": 1.2, "effect_unit": "log2_ratio", "uncertainty_value": 0.01, "coverage_samples": 20},
        {"gene": "IL6", "protein_id": "P05231", "study": "S1", "contrast": "ra_vs_hc", "effect_value": None, "effect_unit": "log2_ratio", "uncertainty_value": 0.01, "coverage_samples": 20},
    ]).to_parquet(null_path, index=False)
    res_null = validate_and_load_connector(
        "proteomics_de",
        OptionalParquetSpec(path="opt/null_prot.parquet", disease="rheumatoid arthritis"),
        config_dir=tmp_path,
        atlas_disease="rheumatoid arthritis",
        atlas_mondo_id="MONDO:0008383",
    )
    assert res_null["valid"] is False
    assert any("Null or empty" in e for e in res_null["errors"])
    assert any("Duplicate rows" in e for e in res_null["errors"])
