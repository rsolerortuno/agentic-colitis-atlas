"""Shared Pydantic v2 contracts for Ask the Atlas (CLI, MCP, and future API)."""
from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field


SUPPORTED_SCHEMA_VERSION = "1.0"
PROMPT_VERSION = "ask_atlas_prompt_v1"
GRAPH_FLOW_VERSION = "ask_atlas_langgraph_v1"
VERIFIER_VERSION = "ucatlas_verify_semantic_v2"


class AtlasFileEntry(BaseModel):
    model_config = ConfigDict(extra="forbid")
    filename: str
    sha256: str = Field(min_length=64, max_length=64)
    bytes: int = Field(ge=0)


class AtlasManifest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    atlas_id: str = Field(pattern=r"^[a-z0-9][a-z0-9_-]{0,63}$")
    version: str = Field(min_length=1)
    schema_version: str = SUPPORTED_SCHEMA_VERSION
    title: str
    disease: str
    contrast_label: str = "in disease vs control"
    provenance: str
    license: str
    redistributable: bool = True
    exclusions: list[str] = Field(default_factory=list)
    maintainers: list[str] = Field(default_factory=list)
    language: str = "en"
    report_url: str | None = None
    created_utc: str
    is_synthetic: bool = False
    total_bytes: int = Field(ge=0)
    files: list[AtlasFileEntry] = Field(min_length=1)
    optional_assets: list[AtlasFileEntry] = Field(default_factory=list)


class AtlasRef(BaseModel):
    model_config = ConfigDict(extra="forbid")
    atlas_id: str
    version: str
    schema_version: str
    disease: str = ""
    contrast_label: str = "in disease vs control"
    is_synthetic: bool = False
    redistributable: bool = True
    manifest_sha256: str | None = None


class QuestionRequest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    question: str = Field(min_length=1, max_length=2000)
    atlas_id: str = Field(default="demo", pattern=r"^[a-z0-9][a-z0-9_-]{0,63}$")
    version: str | None = None
    max_evidence: int = Field(default=12, ge=1, le=50)
    provider: Literal["mock", "api"] = "mock"
    allow_remote: bool = False
    model: str | None = None
    mock_mode: Literal["normal", "fix_on_retry", "always_bad", "malformed", "provider_down"] = "normal"


class RetrievedEvidence(BaseModel):
    model_config = ConfigDict(extra="forbid")
    evidence_id: str
    atlas_id: str
    atlas_version: str
    type: str
    source: str
    gene: str | None = None
    date: str | None = None
    excerpt: str
    props: dict[str, Any] = Field(default_factory=dict)


class CitationRef(BaseModel):
    model_config = ConfigDict(extra="forbid")
    evidence_id: str
    atlas_id: str
    atlas_version: str
    source: str
    type: str
    verified_in_package: bool = True
    excerpt: str


class ClaimVerification(BaseModel):
    model_config = ConfigDict(extra="forbid")
    statement: str
    gene: str | None = None
    evidence_ids: list[str] = Field(default_factory=list)
    citations_verified: bool = False
    numbers_checked: bool = False
    direction_checked: bool = False
    interpretation_pending_review: bool = True
    errors: list[str] = Field(default_factory=list)


class AbstentionDetail(BaseModel):
    model_config = ConfigDict(extra="forbid")
    status: Literal["insufficient_evidence", "verification_failed", "provider_error"]
    reason: str
    missing_evidence: list[str] = Field(default_factory=list)
    atlas_id: str
    atlas_version: str


class StageTiming(BaseModel):
    model_config = ConfigDict(extra="forbid")
    stage: str
    duration_ms: float = Field(ge=0.0)
    status: Literal["ok", "abstained", "failed", "retried"] = "ok"
    detail: str | None = None


class QueryTrace(BaseModel):
    """Privacy-first execution trace: never stores raw question, answer, full evidence text, or secrets."""
    model_config = ConfigDict(extra="forbid")
    query_id: str
    timestamp_utc: str
    atlas_id: str
    atlas_version: str
    provider: str
    model: str
    graph_version: str = GRAPH_FLOW_VERSION
    prompt_version: str = PROMPT_VERSION
    verifier_version: str = VERIFIER_VERSION
    final_status: Literal["answered", "abstained", "error"]
    revisions_used: int = Field(ge=0, le=1)
    retrieved_count: int = Field(ge=0)
    verified_citations_count: int = Field(ge=0)
    total_ms: float = Field(ge=0.0)
    stages: list[StageTiming] = Field(default_factory=list)
    tokens_in: int | None = None
    tokens_out: int | None = None
    error_code: str | None = None
    privacy_mode: Literal["redacted_default"] = "redacted_default"


class AnswerResponse(BaseModel):
    model_config = ConfigDict(extra="forbid")
    query_id: str
    status: Literal["answered", "abstained", "error"]
    atlas: AtlasRef
    answer: str | None = None
    claims: list[ClaimVerification] = Field(default_factory=list)
    citations: list[CitationRef] = Field(default_factory=list)
    abstention: AbstentionDetail | None = None
    limitations: list[str] = Field(default_factory=list)
    remote_disclosure: str | None = None
    trace: QueryTrace


class FeedbackRequest(BaseModel):
    """Voluntary structured rating linked to query_id (no free-text storage by default)."""
    model_config = ConfigDict(extra="forbid")
    query_id: str = Field(min_length=6, max_length=64)
    rating: Literal["up", "down"]
    category: Literal["citation_quality", "accuracy", "abstention", "chart", "other"] = "citation_quality"


class FeedbackResponse(BaseModel):
    model_config = ConfigDict(extra="forbid")
    recorded: bool
    query_id: str
    rating: Literal["up", "down"]
    category: str
