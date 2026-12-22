"""P0 tests for Universal Atlas Core common data contract, 6-state layer lifecycle, and content-bound approval."""
from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from pydantic import ValidationError

from ucatlas.factory.config_schema import (
    AtlasFactoryConfig,
    compute_config_content_sha256,
    draft_atlas_config,
    validate_atlas_config,
)
from ucatlas.factory.contracts import CoverageSummary, LayerLifecycleRecord, PresentationModuleRecord, TrafficLight


def test_content_bound_approval_invalidates_on_edit_and_legacy_v1_migrates(tmp_path: Path):
    # 1. Draft v2 config signed by human
    d = draft_atlas_config(
        tmp_path / "v2",
        atlas_id="ra_test",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        cohorts=[{"gse_id": "GSE55235", "case_pattern": "RA", "control_pattern": "healthy"}],
        approved=True,
        approved_by="Rafael Soler",
    )
    assert d["ready_to_build"] is True
    assert d["schema_version"] == "2.0"
    cfg_path = Path(d["config_path"])

    # Mutating a weight or contrast MUST invalidate the content-bound approval hash
    raw = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    raw["contrast_label"] = "in modified contrast vs control"
    cfg_path.write_text(yaml.safe_dump(raw, sort_keys=False), encoding="utf-8")

    v_stale = validate_atlas_config(cfg_path)
    assert v_stale["ready_to_build"] is False
    assert any(i["code"] == "stale_human_approval" for i in v_stale["issues"])

    # 2. Legacy v1 config (without schema_version) still validates with migration notice
    legacy_path = tmp_path / "legacy.yaml"
    legacy_path.write_text(
        yaml.safe_dump({
            "atlas_id": "legacy_ra",
            "version": "1.0.0",
            "disease": "rheumatoid arthritis",
            "mondo_id": "MONDO:0008383",
            "cohorts": [{"gse_id": "GSE55235", "case_pattern": "RA", "control_pattern": "healthy"}],
            "approved": True,
            "approved_by": "Author",
        }),
        encoding="utf-8",
    )
    v_leg = validate_atlas_config(legacy_path)
    assert v_leg["valid_schema"] is True
    assert v_leg["ready_to_build"] is True
    assert v_leg["schema_version"] == "1.0"
    assert v_leg["migrations"]


def test_unimplemented_layer_never_silently_active_and_absolute_parquet_rejected(tmp_path: Path):
    # Optional unimplemented layer (literature) emits warning; required unimplemented layer blocks build
    d_opt = draft_atlas_config(
        tmp_path / "opt",
        atlas_id="opt_layer",
        disease="sample disease",
        mondo_id="MONDO:0001234",
        cohorts=[{"gse_id": "GSE10001", "case_pattern": "case", "control_pattern": "ctrl"}],
        layers={"literature": {"enabled": True, "required": False}},
        approved=True,
        approved_by="Tester",
    )
    assert any(i["code"] == "layer_not_implemented" and i["severity"] == "warning" for i in d_opt["validation"]["issues"])

    d_req = draft_atlas_config(
        tmp_path / "req",
        atlas_id="req_layer",
        disease="sample disease",
        mondo_id="MONDO:0001234",
        cohorts=[{"gse_id": "GSE10001", "case_pattern": "case", "control_pattern": "ctrl"}],
        layers={"literature": {"enabled": True, "required": True}},
        approved=True,
        approved_by="Tester",
    )
    assert d_req["ready_to_build"] is False
    assert any(i["code"] == "layer_not_implemented" and i["severity"] == "error" for i in d_req["validation"]["issues"])

    # Absolute path in optional_parquets is forbidden
    with pytest.raises(ValidationError, match="relative to config directory"):
        draft_atlas_config(
            tmp_path / "abs",
            atlas_id="abs_bad",
            disease="sample disease",
            mondo_id="MONDO:0001234",
            cohorts=[{"gse_id": "GSE10001", "case_pattern": "case", "control_pattern": "ctrl"}],
            optional_parquets={"sc_summary": {"path": "C:/secret/sc_summary.parquet"}},
            approved=False,
        )


def test_lifecycle_and_presentation_contracts_separate_explicitly():
    layer = LayerLifecycleRecord(
        key="single_cell",
        requested=True,
        implemented=True,
        available=False,
        processed=False,
        reviewed=False,
        redistributable=False,
        status_code="blocked_permissions",
        status_reason="AMP-RA Phase 2 (syn52297840) requires Synapse Data Use Agreement.",
    )
    widget = PresentationModuleRecord(
        key="protein_3d_viewer",
        enabled=True,
        offline_capable=True,
        depends_on_layers=["alphafold_structures"],
    )
    light = TrafficLight(
        criterion="Single-cell specificity",
        state="grey",
        label="Not measured",
        explanation="No open single-cell summary parquet is configured for this atlas.",
        source="Data Coverage",
    )
    cov = CoverageSummary(
        atlas_id="ra_synovium",
        version="2.0.0-draft",
        disease="rheumatoid arthritis",
        mondo_id="MONDO:0008383",
        build_mode="draft_preview",
        config_content_sha256="a" * 64,
        approval_verified=False,
        generated_utc="2026-12-22T20:00:00+00:00",
        layers=[layer],
        presentation_modules=[widget],
    )
    assert cov.layers[0].kind == "scientific_layer"
    assert cov.presentation_modules[0].kind == "presentation_module"
    assert light.state == "grey"
