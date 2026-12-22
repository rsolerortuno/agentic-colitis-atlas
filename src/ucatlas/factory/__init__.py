"""Conversational Atlas Factory: disease dataset discovery, config drafting, deterministic build, and unified HTML report."""
from .config_schema import (
    ALLOWED_RANKING_STREAMS,
    CANONICAL_LAYER_NAMES,
    AtlasFactoryConfig,
    AtlasLayersConfig,
    CohortSpec,
    LayerSpec,
    RankingConfig,
    RankingProfileSpec,
    SelectionConfig,
    draft_atlas_config,
    validate_atlas_config,
)
from .discover import discover_disease_datasets, resolve_open_targets_disease, search_geo_cohorts
from .pipeline import build_atlas_from_config
from .render_modular import render_modular_report

__all__ = [
    "ALLOWED_RANKING_STREAMS",
    "CANONICAL_LAYER_NAMES",
    "AtlasFactoryConfig",
    "AtlasLayersConfig",
    "CohortSpec",
    "LayerSpec",
    "RankingConfig",
    "RankingProfileSpec",
    "SelectionConfig",
    "build_atlas_from_config",
    "discover_disease_datasets",
    "draft_atlas_config",
    "render_modular_report",
    "resolve_open_targets_disease",
    "search_geo_cohorts",
    "validate_atlas_config",
]
