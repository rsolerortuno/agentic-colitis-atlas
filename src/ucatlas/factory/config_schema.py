"""Strict Pydantic v2 schema and conversational YAML drafter/validator for Universal Atlas Core configs.

Supports schema_version "1.0" (Block 7 legacy compatibility) and "2.0" (Universal Atlas Core with
6-state layer lifecycle, HGNC protein-coding controls, Dirichlet sensitivity settings, optional
reviewed parquet connectors, and content-hash-linked human approval).
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

from .contracts import IMPLEMENTED_CORE_LAYERS, SCIENTIFIC_LAYER_ORDER

SUPPORTED_CONFIG_SCHEMA_VERSIONS = ("1.0", "2.0")
CURRENT_CONFIG_SCHEMA_VERSION = "2.0"

ALLOWED_RANKING_STREAMS = frozenset({
    "expression",
    "replication",
    "genetics",
    "open_targets",
    "clinical_precedence",
    "tractability",
    "novelty",
})

CANONICAL_LAYER_NAMES = SCIENTIFIC_LAYER_ORDER

OPTIONAL_CONNECTOR_KEYS = (
    "sc_summary",
    "spatial_summary",
    "proteomics_de",
    "mr_results",
    "treatment_response",
    "tf_activity",
    "dart_scores",
)


class SecondaryContrastSpec(BaseModel):
    """Additional within-cohort contrast kept strictly separate from the primary meta-analysis."""
    model_config = ConfigDict(extra="forbid")
    key: str = Field(pattern=r"^[a-z0-9][a-z0-9_-]{0,47}$")
    label: str = Field(min_length=3)
    case_pattern: str = Field(min_length=1)
    control_pattern: str = Field(min_length=1)
    control_type: Literal["healthy", "disease_control", "stage_comparison", "other"] = "other"
    min_samples_per_group: int = Field(default=3, ge=2)
    notes: str = ""


class CohortSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    gse_id: str = Field(pattern=r"^GSE\d+$")
    title: str = ""
    platform: str = ""
    role: Literal["discovery", "replication", "cohort"] = "cohort"
    contrast: str = "disease_vs_control"
    case_pattern: str = Field(min_length=1)
    control_pattern: str = Field(min_length=1)
    min_samples_per_group: int = Field(default=3, ge=2)
    count_matrix_url: str | None = None
    count_matrix_format: Literal["auto", "counts", "log2"] = "auto"
    secondary_contrasts: list[SecondaryContrastSpec] = Field(default_factory=list)
    notes: str = ""


class LayerSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: bool = False
    required: bool = False
    reviewed: bool = False
    redistributable: bool = True
    notes: str = ""


class AtlasLayersConfig(BaseModel):
    """Explicit scientific layer request map (never conflated with presentation widgets)."""
    model_config = ConfigDict(extra="forbid")
    bulk_expression: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=True,
            required=True,
            notes="GEO case-vs-control bulk expression cohorts and DerSimonian-Laird random-effects meta-analysis.",
        )
    )
    open_targets: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=True,
            notes="Open Targets disease associations, tractability (SM/AB/PROTAC), safety liabilities, and clinical drugs.",
        )
    )
    pathways: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=False,
            notes="Versioned Reactome/Hallmark over-representation analysis (separate from TF activity inference).",
        )
    )
    safety: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=False,
            notes="Public target safety annotations (gnomAD LOEUF constraint and Open Targets safety liabilities).",
        )
    )
    uniprot: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=True,
            notes="UniProtKB/Swiss-Prot reviewed human protein annotations.",
        )
    )
    string_network: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=False,
            notes="STRING functional/physical protein association network (CC BY 4.0) with internal atlas fallback.",
        )
    )
    alphafold_structures: LayerSpec = Field(
        default_factory=lambda: LayerSpec(
            enabled=False,
            notes="AlphaFold DB predicted monomer structures cached by UniProt accession (CC BY 4.0).",
        )
    )
    proteomics: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Optional reviewed proteomics_de.parquet connector.")
    )
    single_cell: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Optional reviewed sc_summary.parquet connector.")
    )
    spatial: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Optional reviewed spatial_summary.parquet connector.")
    )
    genetics_mr: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Optional reviewed mr_results.parquet connector.")
    )
    treatment_response: LayerSpec = Field(
        default_factory=lambda: LayerSpec(enabled=False, notes="Optional reviewed treatment_response.parquet connector.")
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


class OptionalParquetSpec(BaseModel):
    """Declarative optional reviewed parquet connector entry (strictly relative paths)."""
    model_config = ConfigDict(extra="forbid")
    path: str = Field(min_length=1)
    enabled: bool = True
    required: bool = False
    adapter_version: str = "1.0"
    expected_sha256: str | None = None
    source: str = ""
    species: str = "Homo sapiens"
    disease: str = ""
    organ: str = ""
    license: str = "unspecified"
    redistributable: bool = False
    reviewed: bool = False
    reviewed_by: str | None = None
    notes: str = ""

    @model_validator(mode="after")
    def _reject_absolute_paths(self) -> "OptionalParquetSpec":
        p = Path(self.path)
        if p.is_absolute() or (len(self.path) >= 2 and self.path[1] == ":"):
            raise ValueError(f"optional_parquets path must be relative to config directory, got absolute path: {self.path!r}")
        return self


class GeneUniverseConfig(BaseModel):
    """HGNC symbol resolution and protein-coding filter policy."""
    model_config = ConfigDict(extra="forbid")
    protein_coding_only_for_targets: bool = True
    keep_full_universe_for_audit: bool = True
    hgnc_release: str = "latest_cached"
    allow_previous_symbols: bool = True
    allow_alias_symbols: bool = False  # strict by default; aliases never silently override approved symbols


class SensitivityConfig(BaseModel):
    """Reproducible Dirichlet weight-sensitivity analysis settings (90% central rank interval)."""
    model_config = ConfigDict(extra="forbid")
    method: Literal["dirichlet"] = "dirichlet"
    n_replicates: int = Field(default=1000, ge=50, le=5000)
    seed: int = 42
    concentration: float = Field(default=20.0, gt=0.0, le=500.0)
    tie_policy: Literal["average", "min", "max"] = "average"
    top_k: int = Field(default=25, ge=5, le=100)
    rationale: str = (
        "Dirichlet(concentration * reference_weights) preserves the unit simplex centered on pre-specified "
        "profile weights while testing rank sensitivity across 1,000 reproducible weight draws."
    )


class RankingProfileSpec(BaseModel):
    """Declarative weighted ranking profile and candidate eligibility criteria."""
    model_config = ConfigDict(extra="forbid")
    key: str = Field(pattern=r"^[a-z0-9][a-z0-9_-]{0,31}$")
    title: str = Field(min_length=2)
    description: str = ""
    weights: dict[str, float]
    require_undrugged: bool = False
    require_clinical_drug: bool = False
    require_other_disease_drug: bool = False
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
        if self.require_undrugged and (self.require_clinical_drug or self.require_other_disease_drug):
            raise ValueError(f"Profile {self.key!r}: cannot combine require_undrugged with drug requirement")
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
            title="First-in-class candidates (no clinical drug in Open Targets)",
            description="Strong, replicated transcriptional changes without a recorded clinical drug in Open Targets (disease or other indications).",
            weights={"expression": 0.45, "replication": 0.30, "genetics": 0.15, "novelty": 0.10},
            require_undrugged=True,
            min_score=0.50,
            min_abs_log2fc=0.75,
            max_padj=0.05,
            min_cohorts_sig=2,
        ),
        RankingProfileSpec(
            key="repurposing",
            title="Repurposing leads (clinical drug in other indications)",
            description="Disease-dysregulated genes with clinical compounds recorded outside the index disease in Open Targets (documentary context only).",
            weights={"expression": 0.35, "replication": 0.20, "open_targets": 0.25, "clinical_precedence": 0.20},
            require_other_disease_drug=True,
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
    """Multi-profile ranking configuration."""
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
    """Target-selection policy (0..max_per_list with explicit insufficient_evidence abstentions)."""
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
    """Declarative, content-hashed recipe for building a verified documentary multi-omics atlas."""
    model_config = ConfigDict(extra="forbid")
    schema_version: Literal["1.0", "2.0"] = "1.0"
    atlas_id: str = Field(pattern=r"^[a-z0-9][a-z0-9_-]{0,63}$")
    version: str = Field(default="0.1.0", min_length=1)
    disease: str = Field(min_length=2)
    mondo_id: str = Field(pattern=r"^(MONDO|EFO)[:_]\d+$")
    open_targets_id: str | None = None
    template_type: Literal["inflammatory", "oncology", "general"] = "inflammatory"
    contrast_label: str = Field(default="in disease vs control", min_length=3)
    cohorts: list[CohortSpec] = Field(min_length=1)
    gene_universe: GeneUniverseConfig = Field(default_factory=GeneUniverseConfig)
    layers: AtlasLayersConfig = Field(default_factory=AtlasLayersConfig)
    optional_parquets: dict[str, OptionalParquetSpec] = Field(default_factory=dict)
    ranking: RankingConfig = Field(default_factory=RankingConfig)
    sensitivity: SensitivityConfig = Field(default_factory=SensitivityConfig)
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
    approved_config_sha256: str | None = None

    @model_validator(mode="after")
    def _validate_cross_fields(self) -> "AtlasFactoryConfig":
        profile_keys = {p.key for p in self.ranking.profiles}
        if self.selection.decision_lists is not None:
            unknown = [k for k in self.selection.decision_lists if k not in profile_keys]
            if unknown:
                raise ValueError(f"selection.decision_lists contains unknown profiles {unknown}; defined={sorted(profile_keys)}")
        bad_connectors = sorted(set(self.optional_parquets) - set(OPTIONAL_CONNECTOR_KEYS))
        if bad_connectors:
            raise ValueError(
                f"optional_parquets contains unsupported keys {bad_connectors}; allowed={list(OPTIONAL_CONNECTOR_KEYS)}"
            )
        return self


_APPROVAL_FIELDS = frozenset({"approved", "approved_by", "approved_utc", "approved_config_sha256"})


def compute_config_content_sha256(cfg: AtlasFactoryConfig) -> str:
    """Deterministic SHA-256 over all scientific/configuration fields, excluding approval signature metadata."""
    data = cfg.model_dump(mode="json")
    for k in _APPROVAL_FIELDS:
        data.pop(k, None)
    canonical = json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest()


def draft_atlas_config(
    dest_dir: Path | str,
    *,
    atlas_id: str,
    disease: str,
    mondo_id: str,
    cohorts: list[dict[str, Any]],
    template_type: Literal["inflammatory", "oncology", "general"] = "inflammatory",
    contrast_label: str = "in disease vs control",
    version: str = "0.1.0",
    schema_version: Literal["1.0", "2.0"] = CURRENT_CONFIG_SCHEMA_VERSION,
    open_targets_id: str | None = None,
    gene_universe: dict[str, Any] | None = None,
    layers: dict[str, Any] | None = None,
    optional_parquets: dict[str, Any] | None = None,
    ranking: dict[str, Any] | None = None,
    sensitivity: dict[str, Any] | None = None,
    selection: dict[str, Any] | None = None,
    license_str: str = "CC BY 4.0 (original structured outputs; third-party datasets retain provider terms)",
    redistributable: bool = True,
    exclusions: list[str] | None = None,
    maintainers: list[str] | None = None,
    approved: bool = False,
    approved_by: str | None = None,
) -> dict[str, Any]:
    """Create or iteratively update `config.yaml` during a guided conversation, binding approval to content SHA-256."""
    approved_utc = datetime.now(timezone.utc).isoformat() if (approved and approved_by) else None
    payload: dict[str, Any] = {
        "schema_version": schema_version,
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
    if gene_universe is not None:
        payload["gene_universe"] = gene_universe
    if layers is not None:
        payload["layers"] = layers
    if optional_parquets is not None:
        payload["optional_parquets"] = optional_parquets
    if ranking is not None:
        payload["ranking"] = ranking
    if sensitivity is not None:
        payload["sensitivity"] = sensitivity
    if selection is not None:
        payload["selection"] = selection
    if exclusions is not None:
        payload["exclusions"] = exclusions

    cfg = AtlasFactoryConfig.model_validate(payload)
    content_hash = compute_config_content_sha256(cfg)
    if cfg.approved and cfg.approved_by:
        cfg = cfg.model_copy(update={"approved_config_sha256": content_hash})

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
        "schema_version": cfg.schema_version,
        "config_content_sha256": content_hash,
        "approved": cfg.approved,
        "ready_to_build": validation["ready_to_build"],
        "validation": validation,
    }


def validate_atlas_config(config_path: Path | str) -> dict[str, Any]:
    """Validate an Atlas Factory `config.yaml` and enforce the content-bound human-approval build gate."""
    p = Path(config_path).resolve()
    issues: list[dict[str, str]] = []
    migrations: list[str] = []

    def add(severity: str, code: str, message: str) -> None:
        issues.append({"severity": severity, "code": code, "message": message})

    if not p.exists():
        add("error", "missing_config", f"Config file not found: {p}")
        return {"valid_schema": False, "ready_to_build": False, "issues": issues, "migrations": migrations}

    try:
        raw = yaml.safe_load(p.read_text(encoding="utf-8"))
        if isinstance(raw, dict) and "schema_version" not in raw:
            migrations.append(
                "Legacy config without schema_version loaded under v1.0 compatibility; add `schema_version: '2.0'` "
                "and `approved_config_sha256` when migrating."
            )
        cfg = AtlasFactoryConfig.model_validate(raw)
    except Exception as exc:
        add("error", "invalid_schema", f"Config schema error: {exc}")
        return {"valid_schema": False, "ready_to_build": False, "issues": issues, "migrations": migrations}

    content_hash = compute_config_content_sha256(cfg)

    # Duplicate GSE check
    gse_ids = [c.gse_id for c in cfg.cohorts]
    if len(set(gse_ids)) != len(gse_ids):
        add("error", "duplicate_cohort", f"Duplicate GSE IDs in cohorts: {gse_ids}")

    if not cfg.layers.bulk_expression.enabled:
        add("error", "bulk_expression_disabled", "layers.bulk_expression.enabled must be true for GEO cohort builds")

    # Flag requested layers that lack an implemented adapter
    for layer_name in cfg.layers.active_names():
        spec = getattr(cfg.layers, layer_name)
        if layer_name not in IMPLEMENTED_CORE_LAYERS:
            sev = "error" if spec.required else "warning"
            add(
                sev,
                "layer_not_implemented",
                f"Requested layer {layer_name!r} has no implemented offline/core adapter; it will NOT be marked active.",
            )

    if cfg.redistributable and "UNLICENSED" in cfg.license.upper():
        add("error", "unlicensed_redistributable", "redistributable=true is invalid when license is UNLICENSED")

    # Human approval + content hash binding
    approval_ok = False
    if not cfg.approved or not (cfg.approved_by and cfg.approved_by.strip()):
        add(
            "warning",
            "awaiting_human_approval",
            "Human approval gate not yet signed (set approved=true, approved_by='<name>', and approved_config_sha256). "
            "Use --draft-preview for an explicitly watermarked technical preview.",
        )
    elif cfg.approved_config_sha256 and cfg.approved_config_sha256 != content_hash:
        add(
            "error",
            "stale_human_approval",
            f"Config content changed after approval (recorded sha256={cfg.approved_config_sha256[:12]}..., "
            f"current={content_hash[:12]}...). Re-review and re-sign approval for the updated content.",
        )
    elif cfg.schema_version == "2.0" and not cfg.approved_config_sha256:
        add(
            "error",
            "unbound_approval_hash",
            f"schema_version 2.0 requires approved_config_sha256 matching current content ({content_hash}).",
        )
    else:
        approval_ok = True

    errors = [i for i in issues if i["severity"] == "error"]
    ready = len(errors) == 0 and approval_ok
    return {
        "valid_schema": len(errors) == 0,
        "ready_to_build": ready,
        "draft_preview_allowed": len([i for i in errors if i["code"] not in ("stale_human_approval", "unbound_approval_hash")]) == 0,
        "schema_version": cfg.schema_version,
        "config_content_sha256": content_hash,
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
        "approval_verified": approval_ok,
        "migrations": migrations,
        "issues": issues,
    }
