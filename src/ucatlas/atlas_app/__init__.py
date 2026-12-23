"""Ask the Atlas local package manager, read-only explorer, MCP server, Atlas Builder, LangGraph flow, and CLI."""
from __future__ import annotations

from typing import Any

from .adapters_registry import ATLAS_PROFILES, AtlasProfile, get_profile
from .builder import init_atlas_project, preview_atlas_dir, validate_atlas_dir
from .contracts import (
    AbstentionDetail,
    AnswerResponse,
    AtlasManifest,
    AtlasRef,
    CitationRef,
    ClaimVerification,
    QueryTrace,
    QuestionRequest,
    RetrievedEvidence,
)
from .packages import (
    PackageError,
    PackageManager,
    atlas_home,
    build_ccrcc_package,
    build_colitis_package,
    build_demo_package,
    export_kg_package,
)
from .store import ReadOnlyAtlasStore
from .traces import PRIVACY_NOTICE, TraceStore
from .verification import verify_claims_against_store

__all__ = [
    "ATLAS_PROFILES",
    "AbstentionDetail",
    "AnswerResponse",
    "AtlasMCPService",
    "AtlasManifest",
    "AtlasProfile",
    "AtlasRef",
    "CitationRef",
    "ClaimVerification",
    "PackageError",
    "PackageManager",
    "PRIVACY_NOTICE",
    "QueryTrace",
    "QuestionRequest",
    "ReadOnlyAtlasStore",
    "RetrievedEvidence",
    "TraceStore",
    "ask_atlas",
    "atlas_home",
    "build_ccrcc_package",
    "build_colitis_package",
    "build_demo_package",
    "build_mcp_server",
    "export_kg_package",
    "get_profile",
    "init_atlas_project",
    "preview_atlas_dir",
    "render_mcp_config",
    "validate_atlas_dir",
    "verify_claims_against_store",
]


def __getattr__(name: str) -> Any:
    """Lazy-load LangGraph (`ask_atlas`) and FastMCP (`mcp_server`) so `atlas mcp` boots fast without warnings."""
    if name == "ask_atlas":
        from .graph_flow import ask_atlas
        return ask_atlas
    if name in ("AtlasMCPService", "build_mcp_server", "render_mcp_config"):
        from . import mcp_server
        return getattr(mcp_server, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
