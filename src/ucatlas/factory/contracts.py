"""Common data contracts for Universal Atlas Core: provenance, 6-state layer lifecycle, coverage, and traffic lights.

Strictly separates scientific evidence layers from presentation modules and prevents missing data from being
silently coerced into zeros or favorable evidence.
"""
from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

TrafficLightState = Literal[
    "green",     # meets pre-specified threshold
    "amber",     # partially meets or mixed evidence
    "red",       # fails criterion or opposing/safety flag
    "grey",      # not measured / data unavailable
    "blue",      # pending human specialist review
    "na",        # not applicable (rendered as dash)
    "error",     # technical failure / validation error
]

SCIENTIFIC_LAYER_ORDER = (
    "bulk_expression",
    "open_targets",
    "pathways",
    "safety",
    "uniprot",
    "string_network",
    "alphafold_structures",
    "proteomics",
    "single_cell",
    "spatial",
    "genetics_mr",
    "treatment_response",
    "literature",
)

IMPLEMENTED_CORE_LAYERS = frozenset({
    "bulk_expression",
    "open_targets",
    "pathways",
    "safety",
    "uniprot",
    "string_network",
    "alphafold_structures",
    "proteomics",
    "single_cell",
    "spatial",
    "genetics_mr",
    "treatment_response",
})

PRESENTATION_MODULES = (
    "traffic_lights",
    "dirichlet_stability_charts",
    "forest_plot",
    "component_heatmap",
    "cytoscape_network_view",
    "protein_3d_viewer",
    "evidence_modal",
)


class LayerProvenance(BaseModel):
    """Source-level metadata attached to every processed scientific layer."""
    model_config = ConfigDict(extra="forbid")
    source: str
    version: str = "unspecified"
    queried_utc: str = ""
    stable_id: str = ""
    unit: str = ""
    population: str = ""
    method: str = ""
    coverage_count: int = 0
    coverage_universe: int | None = None
    limitations: str = ""
    license: str = ""
    sha256: str = ""


class LayerLifecycleRecord(BaseModel):
    """Six-state lifecycle separating technical execution status from scientific review and redistribution rights."""
    model_config = ConfigDict(extra="forbid")
    key: str
    kind: Literal["scientific_layer"] = "scientific_layer"
    requested: bool = False
    implemented: bool = False
    available: bool = False
    processed: bool = False
    reviewed: bool = False
    redistributable: bool = False
    required: bool = False
    status_code: Literal[
        "functional_real",
        "fixture_only",
        "unavailable_data",
        "blocked_permissions",
        "pending_review",
        "not_implemented",
        "not_requested",
        "validation_failed",
    ] = "not_requested"
    status_reason: str = ""
    notes: str = ""
    provenance: LayerProvenance | None = None


class PresentationModuleRecord(BaseModel):
    """Presentation widget metadata (explicitly separate from scientific omics layers)."""
    model_config = ConfigDict(extra="forbid")
    key: str
    kind: Literal["presentation_module"] = "presentation_module"
    enabled: bool = False
    offline_capable: bool = True
    fallback_available: bool = True
    depends_on_layers: list[str] = Field(default_factory=list)
    notes: str = ""


class TrafficLight(BaseModel):
    """Accessible indicator combining icon, text label, semantic state, explicit criterion, and source EV link."""
    model_config = ConfigDict(extra="forbid")
    criterion: str
    state: TrafficLightState
    label: str
    explanation: str
    source: str = ""
    evidence_ids: list[str] = Field(default_factory=list)


class CoverageSummary(BaseModel):
    """Machine-readable coverage and build-status summary saved to coverage.json."""
    model_config = ConfigDict(extra="forbid")
    schema_version: str = "2.0"
    atlas_id: str
    version: str
    disease: str
    mondo_id: str
    build_mode: Literal["approved_production", "draft_preview"] = "approved_production"
    config_content_sha256: str
    approval_verified: bool = False
    approved_by: str | None = None
    generated_utc: str
    missing_data_policy: str = "explicit_missing_no_redistribution"
    gene_universe: dict[str, Any] = Field(default_factory=dict)
    layers: list[LayerLifecycleRecord] = Field(default_factory=list)
    presentation_modules: list[PresentationModuleRecord] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    errors: list[str] = Field(default_factory=list)
