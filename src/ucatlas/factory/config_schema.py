"""Strict Pydantic v2 schema and conversational YAML drafter/validator for Atlas Factory configs."""
from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

ALLOWED_RANKING_STREAMS = frozenset({
    "expression",
    "replication",
    "genetics",
    "open_targets",
    "clinical_precedence",
    "novelty",
})

CANONICAL_LAYER_NAMES = (
    "bulk_expression",
    "proteomics",
    "single_cell",
    "spatial",
    "genetics_mr",
    "open_targets",
    "uniprot",
    "safety",
    "literature",
)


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


class LayerSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: bool = False
    notes: str = ""


class AtlasLayersConfig(BaseModel):
    """Explicit per-layer availability map; inactive layers are cleanly omitted or marked in the unified report."""
    model_config = ConfigDict(extra="forbid")
    bulk_expression: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=True,
            notes="GEO case-vs-control bulk expression cohorts and DerSimonian-Laird meta-analysis.",
        )
    )
    proteomics: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Not configured for this atlas.")
    )
    single_cell: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Not configured for this atlas.")
    )
    spatial: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Not configured for this atlas.")
    )
    genetics_mr: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Not configured for this atlas.")
    )
    open_targets: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=True,
            notes="Open Targets disease associations, genetic score, and clinical drug precedence.",
        )
    )
    uniprot: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=True,
            notes="UniProtKB/Swiss-Prot reviewed protein annotations for top candidates.",
        )
    )
    safety: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Not configured for this atlas.")
    )
    literature: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=False,
            notes="External literature is queried live via MCP hybrid mode (not embedded verbatim).",
        )
    )

    def active_names(self) -> list[str]:
        return [name for name in CANONICAL_LAYER_NAMES if getattr(self, name).enabled]

    def inactive_names(self) -> list[str]:
        return [name for name in CANONICAL_LAYER_NAMES if not getattr(self, name).enabled]


class RankingProfileSpec(BaseModel):
    """Declarative weighted ranking profile and candidate eligibility criteria."""
    model_config = ConfigDict(extra="forbid")
    key: str = Field(pattern=r"^[a-z0-9][a-z0-9_-]{0,31}$")
    title: str = Field(min_length=2)
    description: str = ""
    weights: dict[str, float]
    require_undrugged: bool = False
    require_clinical_drug: bool = False
    require_genetic_support: bool = False
    min_score: float = Field(default=0.40, ge=0.0, le=1.0)
    min_abs_log2fc: float = Field(default=0.5, ge=0.0)
    max_padj: float = Field(default=0.05, gt=0.0, le=1.0)
    min_cohorts_sig: int = Field(default=1, ge=0)

    @model_validator(mode="after")
    def _validate_weights(self) -> "RankingProfileSpec":
        if not self.weights:
            raise ValueError(f"Profile {self.key!r}: weights must not be empty")
        unknown = sorted(set(self.weights) - ALLOWED_RANKING_STREAMS)
        if unknown:
            raise ValueError(
                f"Profile {self.key!r}: unsupported weight streams {unknown}; allowed={sorted(ALLOWED_RANKING_STREAMS)}"
            )
        if any(v < 0 for v in self.weights.values()):
            raise ValueError(f"Profile {self.key!r}: all weights must be >= 0")
        if sum(self.weights.values()) <= 0:
            raise ValueError(f"Profile {self.key!r}: sum of weights must be > 0")
        if self.require_undrugged and self.require_clinical_drug:
            raise ValueError(f"Profile {self.key!r}: cannot set both require_undrugged and require_clinical_drug")
        return self

    def normalized_weights(self) -> dict[str, float]:
        total = float(sum(self.weights.values()))
        return {k: v / total for k, v in self.weights.items()}


def default_ranking_profiles() -> list[RankingProfileSpec]:
    return [
        RankingProfileSpec(
            key="target",
            title="Convergence target ranking",
            description="Balanced multi-stream convergence across pooled expression, cross-cohort replication, human genetics, and Open Targets association.",
            weights={"expression": 0.40, "replication": 0.25, "genetics": 0.20, "open_targets": 0.15},
            min_score=0.45,
            min_abs_log2fc=0.5,
            max_padj=0.05,
            min_cohorts_sig=1,
        ),
        RankingProfileSpec(
            key="novel",
            title="First-in-class candidates (no disease drug)",
            description="Strong, replicated transcriptional changes without a recorded clinical drug for this disease in Open Targets.",
            weights={"expression": 0.45, "replication": 0.30, "genetics": 0.15, "novelty": 0.10},
            require_undrugged=True,
            min_score=0.50,
            min_abs_log2fc=0.75,
            max_padj=0.05,
            min_cohorts_sig=2,
        ),
        RankingProfileSpec(
            key="repurposing",
            title="Clinical precedence and drugged targets",
            description="Disease-dysregulated genes that already have clinical drug precedence recorded in Open Targets.",
            weights={"expression": 0.35, "replication": 0.20, "open_targets": 0.25, "clinical_precedence": 0.20},
            require_clinical_drug=True,
            min_score=0.45,
            min_abs_log2fc=0.5,
            max_padj=0.05,
            min_cohorts_sig=1,
        ),
        RankingProfileSpec(
            key="biomarker",
            title="Biomarker consistency profile",
            description="Genes with the largest, most reproducible effect sizes across human cohorts regardless of druggability.",
            weights={"expression": 0.55, "replication": 0.45},
            min_score=0.55,
            min_abs_log2fc=1.0,
            max_padj=0.05,
            min_cohorts_sig=2,
        ),
    ]


class RankingConfig(BaseModel):
    """Multi-profile ranking configuration (mirrors the modular multi-list design of the colitis atlas)."""
    model_config = ConfigDict(extra="forbid")
    default_profile: str = "target"
    profiles: list[RankingProfileSpec] = Field(default_factory=default_ranking_profiles, min_length=1)

    @model_validator(mode="after")
    def _validate_profiles(self) -> "RankingConfig":
        keys = [p.key for p in self.profiles]
        if len(set(keys)) != len(keys):
            raise ValueError(f"Duplicate ranking profile keys: {keys}")
        if self.default_profile not in keys:
            raise ValueError(f"default_profile {self.default_profile!r} must be one of {keys}")
        return self

    def get_profile(self, key: str) -> RankingProfileSpec:
        for p in self.profiles:
            if p.key == key:
                return p
        raise KeyError(f"Unknown ranking profile: {key}")


class SelectionConfig(BaseModel):
    """Calibrated target-selection policy (0..max_per_list with explicit insufficient_evidence abstentions)."""
    model_config = ConfigDict(extra="forbid")
    min_per_list: int = Field(default=0, ge=0, le=10)
    max_per_list: int = Field(default=4, ge=1, le=12)
    allow_abstention: bool = True
    deduplicate_across_lists: bool = True
    decision_lists: list[str] | None = None

    @model_validator(mode="after")
    def _validate_bounds(self) -> "SelectionConfig":
        if self.min_per_list > self.max_per_list:
            raise ValueError(f"min_per_list ({self.min_per_list}) cannot exceed max_per_list ({self.max_per_list})")
        return self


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
    layers: AtlasLayersConfig = Field(default_factory=AtlasLayersConfig)
    ranking: RankingConfig = Field(default_factory=RankingConfig)
    selection: SelectionConfig = Field(default_factory=SelectionConfig)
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

    @model_validator(mode="after")
    def _validate_cross_fields(self) -> "AtlasFactoryConfig":
        profile_keys = {p.key for p in self.ranking.profiles}
        if self.selection.decision_lists is not None:
            unknown = [k for k in self.selection.decision_lists if k not in profile_keys]
            if unknown:
                raise ValueError(f"selection.decision_lists contains unknown profiles {unknown}; defined={sorted(profile_keys)}")
        return self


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
    layers: dict[str, Any] | None = None,
    ranking: dict[str, Any] | None = None,
    selection: dict[str, Any] | None = None,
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
    if layers is not None:
        payload["layers"] = layers
    if ranking is not None:
        payload["ranking"] = ranking
    if selection is not None:
        payload["selection"] = selection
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

    if not cfg.layers.bulk_expression.enabled:
        add("error", "bulk_expression_disabled", "layers.bulk_expression.enabled must be true for GEO cohort builds")

    if cfg.redistributable and "UNLICENSED" in cfg.license.upper():
        add("error", "unlicensed_redistributable", "redistributable=true is invalid when license is UNLICENSED")

    if not cfg.approved or not (cfg.approved_by and cfg.approved_by.strip()):
        add(
            "warning",
            "awaiting_human_approval",
            "Human approval gate not yet signed (set approved=true and approved_by='<name>' after reviewing cohorts, layers, ranking weights, and selection policy).",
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
        "active_layers": cfg.layers.active_names(),
        "inactive_layers": cfg.layers.inactive_names(),
        "ranking_profiles": [prof.key for prof in cfg.ranking.profiles],
        "selection_policy": {
            "min_per_list": cfg.selection.min_per_list,
            "max_per_list": cfg.selection.max_per_list,
            "allow_abstention": cfg.selection.allow_abstention,
            "deduplicate_across_lists": cfg.selection.deduplicate_across_lists,
        },
        "approved": cfg.approved,
        "approved_by": cfg.approved_by,
        "issues": issues,
    }
