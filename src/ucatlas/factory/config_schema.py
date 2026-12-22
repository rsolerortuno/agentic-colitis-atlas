"""Strict Pydantic v2 schema and conversational YAML drafter/validator for Atlas Factory configs."""
from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field


class CohortSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    gse_id: str = Field(pattern=r"^GSE\d+$")
    title: str = ""
    platform: str = ""
    contrast: str = "disease_vs_control"
    case_pattern: str = Field(min_length=1)
    control_pattern: str = Field(min_length=1)
    min_samples_per_group: int = Field(default=3, ge=2)
    notes: str = ""


class AtlasFactoryConfig(BaseModel):
    """Declarative, human-approved recipe for building a verified documentary multi-omics atlas."""
    model_config = ConfigDict(extra="forbid")
    atlas_id: str = Field(pattern=r"^[a-z0-9][a-z0-9_-]{0,63}$")
    version: str = Field(default="0.1.0", min_length=1)
    disease: str = Field(min_length=2)
    mondo_id: str = Field(pattern=r"^(MONDO|EFO)[:_]\d+$")
    open_targets_id: str | None = None
    template_type: Literal["inflammatory", "oncology"] = "inflammatory"
    contrast_label: str = Field(default="in disease vs control", min_length=3)
    cohorts: list[CohortSpec] = Field(min_length=1)
    license: str = "CC BY 4.0 (original structured outputs; third-party datasets retain provider terms)"
    redistributable: bool = True
    exclusions: list[str] = Field(default_factory=lambda: [
        "Raw GEO series matrices excluded from distributable query package (reconstruct via frozen inputs.json SHA-256).",
        "No verbatim copyrighted PubMed abstract excerpts included.",
    ])
    maintainers: list[str] = Field(default_factory=lambda: ["Rafael Soler"])
    approved: bool = False
    approved_by: str | None = None
    approved_utc: str | None = None


def draft_atlas_config(
    dest_dir: Path | str,
    *,
    atlas_id: str,
    disease: str,
    mondo_id: str,
    cohorts: list[dict[str, Any]],
    template_type: Literal["inflammatory", "oncology"] = "inflammatory",
    contrast_label: str = "in disease vs control",
    version: str = "0.1.0",
    open_targets_id: str | None = None,
    license_str: str = "CC BY 4.0 (original structured outputs; third-party datasets retain provider terms)",
    redistributable: bool = True,
    exclusions: list[str] | None = None,
    maintainers: list[str] | None = None,
    approved: bool = False,
    approved_by: str | None = None,
) -> dict[str, Any]:
    """Create or iteratively update `config.yaml` during a guided conversation, validating schema strictly."""
    approved_utc = datetime.now(timezone.utc).isoformat() if (approved and approved_by) else None
    payload: dict[str, Any] = {
        "atlas_id": atlas_id,
        "version": version,
        "disease": disease,
        "mondo_id": mondo_id,
        "open_targets_id": open_targets_id or mondo_id.replace(":", "_"),
        "template_type": template_type,
        "contrast_label": contrast_label,
        "cohorts": cohorts,
        "license": license_str,
        "redistributable": redistributable,
        "maintainers": maintainers or ["Rafael Soler"],
        "approved": bool(approved),
        "approved_by": approved_by,
        "approved_utc": approved_utc,
    }
    if exclusions is not None:
        payload["exclusions"] = exclusions

    cfg = AtlasFactoryConfig.model_validate(payload)
    out_dir = Path(dest_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg_path = out_dir / "config.yaml"
    cfg_path.write_text(
        yaml.safe_dump(cfg.model_dump(mode="json"), sort_keys=False, allow_unicode=False),
        encoding="utf-8",
    )
    validation = validate_atlas_config(cfg_path)
    return {
        "config_path": str(cfg_path),
        "atlas_id": cfg.atlas_id,
        "approved": cfg.approved,
        "ready_to_build": validation["ready_to_build"],
        "validation": validation,
    }


def validate_atlas_config(config_path: Path | str) -> dict[str, Any]:
    """Validate an Atlas Factory `config.yaml` and enforce the explicit human-approval build gate."""
    p = Path(config_path).resolve()
    issues: list[dict[str, str]] = []

    def add(severity: str, code: str, message: str) -> None:
        issues.append({"severity": severity, "code": code, "message": message})

    if not p.exists():
        add("error", "missing_config", f"Config file not found: {p}")
        return {"valid_schema": False, "ready_to_build": False, "issues": issues}

    try:
        raw = yaml.safe_load(p.read_text(encoding="utf-8"))
        cfg = AtlasFactoryConfig.model_validate(raw)
    except Exception as exc:
        add("error", "invalid_schema", f"Config schema error: {exc}")
        return {"valid_schema": False, "ready_to_build": False, "issues": issues}

    # Duplicate GSE check
    gse_ids = [c.gse_id for c in cfg.cohorts]
    if len(set(gse_ids)) != len(gse_ids):
        add("error", "duplicate_cohort", f"Duplicate GSE IDs in cohorts: {gse_ids}")

    if cfg.redistributable and "UNLICENSED" in cfg.license.upper():
        add("error", "unlicensed_redistributable", "redistributable=true is invalid when license is UNLICENSED")

    if not cfg.approved or not (cfg.approved_by and cfg.approved_by.strip()):
        add(
            "warning",
            "awaiting_human_approval",
            "Human approval gate not yet signed (set approved=true and approved_by='<name>' after reviewing cohorts and contrasts).",
        )

    errors = [i for i in issues if i["severity"] == "error"]
    ready = len(errors) == 0 and cfg.approved and bool(cfg.approved_by and cfg.approved_by.strip())
    return {
        "valid_schema": len(errors) == 0,
        "ready_to_build": ready,
        "atlas_id": cfg.atlas_id,
        "disease": cfg.disease,
        "mondo_id": cfg.mondo_id,
        "n_cohorts": len(cfg.cohorts),
        "approved": cfg.approved,
        "approved_by": cfg.approved_by,
        "issues": issues,
    }
