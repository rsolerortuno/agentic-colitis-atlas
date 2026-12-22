"""Explicit LangGraph state machine for Ask the Atlas with deterministic verification and max-1 revision."""
from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import time
from typing import Any, TypedDict
import uuid

from langgraph.graph import END, START, StateGraph

from .. import semantic, verify as uc_verify
from .adapters import (
    DraftClaim,
    DraftOutput,
    MalformedModelOutputError,
    MockLLMClient,
    ModelAdapter,
    ProviderUnavailableError,
    RemoteAPIAdapter,
    RemoteAccessDeniedError,
    build_remote_disclosure,
)
from .contracts import (
    AbstentionDetail,
    AnswerResponse,
    AtlasRef,
    CitationRef,
    ClaimVerification,
    GRAPH_FLOW_VERSION,
    PROMPT_VERSION,
    QueryTrace,
    QuestionRequest,
    RetrievedEvidence,
    StageTiming,
    VERIFIER_VERSION,
)
from .packages import PackageError, PackageManager
from .store import ReadOnlyAtlasStore
from .traces import TraceStore


MAX_REVISIONS = 1


class AtlasGraphState(TypedDict, total=False):
    request: QuestionRequest
    query_id: str
    started_perf: float
    atlas_ref: AtlasRef
    retrieved: list[RetrievedEvidence]
    remote_disclosure: str | None
    draft: DraftOutput | None
    verified_claims: list[ClaimVerification]
    verified_citations: list[CitationRef]
    verification_errors: list[str]
    revisions_used: int
    tokens_in: int
    tokens_out: int
    stages: list[StageTiming]
    final_status: str
    abstention: AbstentionDetail | None
    error_code: str | None
    response: AnswerResponse


def verify_claims_against_store(
    claims: list[DraftClaim],
    store: ReadOnlyAtlasStore,
    retrieved: list[RetrievedEvidence] | None = None,
) -> tuple[list[ClaimVerification], list[CitationRef], list[str]]:
    """Verify claims deterministically against the active read-only package (shared by LangGraph & MCP)."""
    retrieved_map = {e.evidence_id: e for e in retrieved} if retrieved is not None else None
    verifier = uc_verify.Verifier(store=store, semantic_check=True)  # type: ignore[arg-type]
    orig_resolve = uc_verify.resolve_gene

    claims_out: list[ClaimVerification] = []
    citations_map: dict[str, CitationRef] = {}
    errors_all: list[str] = []

    for idx, claim in enumerate(claims):
        c_errors: list[str] = []
        if retrieved_map is not None:
            missing_in_pkg = [eid for eid in claim.evidence_ids if eid not in retrieved_map]
            if missing_in_pkg:
                chk = store.check_evidence_ids(missing_in_pkg)
                if chk["invalid"]:
                    c_errors.append(
                        f"claim[{idx}]: nonexistent evidence_ids in {store.manifest.atlas_id}@{store.manifest.version}: {chk['invalid']}"
                    )
                else:
                    c_errors.append(f"claim[{idx}]: evidence_ids not in retrieved context: {missing_in_pkg}")
            valid_ids = [eid for eid in claim.evidence_ids if eid in retrieved_map]
        else:
            chk = store.check_evidence_ids(claim.evidence_ids)
            missing_in_pkg = chk["invalid"]
            if missing_in_pkg:
                c_errors.append(
                    f"claim[{idx}]: nonexistent evidence_ids in {store.manifest.atlas_id}@{store.manifest.version}: {missing_in_pkg}"
                )
            valid_ids = chk["valid"]

        stmt_dict = {"gene": claim.gene, "statement": claim.statement, "evidence_ids": valid_ids}
        if claim.gene and store.resolve(claim.gene):
            uc_verify.resolve_gene = lambda g: g  # type: ignore[assignment]
        try:
            ok, log = verifier.check_statement(stmt_dict)
        finally:
            uc_verify.resolve_gene = orig_resolve

        if log.get("nonexistent"):
            c_errors.append(f"claim[{idx}]: nonexistent ids {log['nonexistent']}")
        if log.get("not_linked_to_gene"):
            c_errors.append(f"claim[{idx}]: evidence not linked to gene {claim.gene}: {log['not_linked_to_gene']}")
        if log.get("unmatched_numbers"):
            c_errors.append(f"claim[{idx}]: unmatched numbers {log['unmatched_numbers']}")
        if log.get("direction_contradiction"):
            c_errors.append(f"claim[{idx}]: direction contradiction ({log['direction_contradiction']})")
        if log.get("numeric_binding_errors"):
            c_errors.append(f"claim[{idx}]: numeric binding errors {log['numeric_binding_errors']}")
        if log.get("uncited_drugs"):
            c_errors.append(f"claim[{idx}]: uncited drugs {log['uncited_drugs']}")
        if ok is None and not c_errors:
            c_errors.append(f"claim[{idx}]: rejected by deterministic verifier")

        citations_ok = bool(valid_ids) and not missing_in_pkg and not log.get("nonexistent") and not log.get("not_linked_to_gene")
        numbers_ok = not log.get("unmatched_numbers") and not log.get("numeric_binding_errors")
        direction_ok = not log.get("direction_contradiction")

        claims_out.append(
            ClaimVerification(
                statement=claim.statement,
                gene=claim.gene,
                evidence_ids=valid_ids if citations_ok else [],
                citations_verified=citations_ok,
                numbers_checked=numbers_ok,
                direction_checked=direction_ok,
                interpretation_pending_review=True,
                errors=c_errors,
            )
        )
        errors_all.extend(c_errors)
        if citations_ok and not c_errors:
            ev_lookup = retrieved_map if retrieved_map is not None else {
                r["evidence_id"]: store.to_retrieved(r) for r in store.get_evidence(valid_ids)
            }
            for eid in valid_ids:
                ev = ev_lookup[eid]
                citations_map.setdefault(
                    eid,
                    CitationRef(
                        evidence_id=eid,
                        atlas_id=store.manifest.atlas_id,
                        atlas_version=store.manifest.version,
                        source=ev.source,
                        type=ev.type,
                        verified_in_package=True,
                        excerpt=ev.excerpt,
                    ),
                )
    return claims_out, list(citations_map.values()), errors_all


def _verify_draft_against_store(
    draft: DraftOutput,
    store: ReadOnlyAtlasStore,
    retrieved: list[RetrievedEvidence],
) -> tuple[list[ClaimVerification], list[CitationRef], list[str]]:
    """Verify every claim in the draft against the active read-only package using ucatlas.verify + semantic."""
    claims_out, citations_out, errors_all = verify_claims_against_store(draft.claims, store, retrieved=retrieved)
    if not claims_out and not draft.abstain:
        errors_all.append("Draft contained zero claims without explicit abstention")
    return claims_out, citations_out, errors_all


def _build_adapter(req: QuestionRequest) -> ModelAdapter:
    if req.provider == "mock":
        return MockLLMClient(mode=req.mock_mode, model_id=req.model or "mock-deterministic-v1")
    return RemoteAPIAdapter(allow_remote=req.allow_remote, model_id=req.model)


def ask_atlas(
    request: QuestionRequest,
    home: Path | None = None,
    adapter: ModelAdapter | None = None,
) -> AnswerResponse:
    """Execute a verified conversational query over an installed read-only atlas via LangGraph."""
    pm = PackageManager(home=home)
    traces = TraceStore(home=home)
    query_id = uuid.uuid4().hex[:16]
    started_perf = time.perf_counter()

    # Resolve package first so read-only store stays open cleanly in a context manager
    try:
        pkg_dir = pm.resolve_package_dir(request.atlas_id, request.version)
    except PackageError as exc:
        elapsed = round((time.perf_counter() - started_perf) * 1000.0, 2)
        ref = AtlasRef(atlas_id=request.atlas_id, version=request.version or "unknown", schema_version="1.0")
        trace = QueryTrace(
            query_id=query_id,
            timestamp_utc=datetime.now(timezone.utc).isoformat(),
            atlas_id=ref.atlas_id,
            atlas_version=ref.version,
            provider=request.provider,
            model=request.model or request.provider,
            final_status="error",
            revisions_used=0,
            retrieved_count=0,
            verified_citations_count=0,
            total_ms=elapsed,
            stages=[StageTiming(stage="select_atlas", duration_ms=elapsed, status="failed", detail="package_not_found")],
            error_code="package_not_found",
        )
        traces.record(trace)
        return AnswerResponse(
            query_id=query_id,
            status="error",
            atlas=ref,
            abstention=AbstentionDetail(
                status="provider_error",
                reason=str(exc),
                missing_evidence=[f"Install atlas package first (`atlas install {request.atlas_id}`)."],
                atlas_id=ref.atlas_id,
                atlas_version=ref.version,
            ),
            limitations=["Selected atlas package or version is not installed locally."],
            trace=trace,
        )

    with ReadOnlyAtlasStore(pkg_dir) as store:
        # Build or use injected adapter
        try:
            llm = adapter or _build_adapter(request)
        except RemoteAccessDeniedError as exc:
            elapsed = round((time.perf_counter() - started_perf) * 1000.0, 2)
            trace = QueryTrace(
                query_id=query_id,
                timestamp_utc=datetime.now(timezone.utc).isoformat(),
                atlas_id=store.manifest.atlas_id,
                atlas_version=store.manifest.version,
                provider=request.provider,
                model=request.model or "unconfigured",
                final_status="error",
                revisions_used=0,
                retrieved_count=0,
                verified_citations_count=0,
                total_ms=elapsed,
                stages=[StageTiming(stage="select_adapter", duration_ms=elapsed, status="failed", detail="remote_denied")],
                error_code="remote_access_denied",
            )
            traces.record(trace)
            return AnswerResponse(
                query_id=query_id,
                status="error",
                atlas=store.ref,
                abstention=AbstentionDetail(
                    status="provider_error",
                    reason=str(exc),
                    missing_evidence=["Explicit --allow-remote consent and API key required for remote mode."],
                    atlas_id=store.manifest.atlas_id,
                    atlas_version=store.manifest.version,
                ),
                limitations=["Remote model calls are disabled unless explicitly authorized."],
                trace=trace,
            )

        def node_select_atlas(state: AtlasGraphState) -> AtlasGraphState:
            t0 = time.perf_counter()
            stages = list(state.get("stages", []))
            stages.append(StageTiming(stage="select_atlas", duration_ms=round((time.perf_counter() - t0) * 1000.0, 3), status="ok"))
            return {"atlas_ref": store.ref, "stages": stages, "revisions_used": 0, "tokens_in": 0, "tokens_out": 0}

        def node_retrieve(state: AtlasGraphState) -> AtlasGraphState:
            t0 = time.perf_counter()
            req = state["request"]
            evs = store.retrieve(req.question, limit=req.max_evidence)
            disclosure = build_remote_disclosure(evs, f"{llm.name}:{llm.model_id}") if llm.is_remote else None
            stages = list(state.get("stages", []))
            stages.append(StageTiming(
                stage="retrieve",
                duration_ms=round((time.perf_counter() - t0) * 1000.0, 3),
                status="ok" if evs else "abstained",
                detail=f"retrieved={len(evs)}",
            ))
            return {"retrieved": evs, "remote_disclosure": disclosure, "stages": stages}

        def route_after_retrieve(state: AtlasGraphState) -> str:
            return "draft" if state.get("retrieved") else "abstain"

        def node_draft(state: AtlasGraphState) -> AtlasGraphState:
            t0 = time.perf_counter()
            stages = list(state.get("stages", []))
            try:
                out = llm.generate(
                    state["request"].question,
                    state["retrieved"],
                    revision_feedback=None,
                    atlas_ref=store.ref,
                )
                stages.append(StageTiming(stage="generate", duration_ms=round((time.perf_counter() - t0) * 1000.0, 3), status="ok"))
                return {
                    "draft": out,
                    "tokens_in": (state.get("tokens_in") or 0) + (out.tokens_in or 0),
                    "tokens_out": (state.get("tokens_out") or 0) + (out.tokens_out or 0),
                    "stages": stages,
                    "error_code": None,
                }
            except ProviderUnavailableError as exc:
                stages.append(StageTiming(stage="generate", duration_ms=round((time.perf_counter() - t0) * 1000.0, 3), status="failed", detail="provider_unavailable"))
                return {
                    "draft": None,
                    "final_status": "error",
                    "error_code": "provider_unavailable",
                    "abstention": AbstentionDetail(
                        status="provider_error",
                        reason=str(exc),
                        missing_evidence=["Model provider unreachable; offline `atlas explore` remains available."],
                        atlas_id=store.manifest.atlas_id,
                        atlas_version=store.manifest.version,
                    ),
                    "stages": stages,
                }
            except MalformedModelOutputError as exc:
                stages.append(StageTiming(stage="generate", duration_ms=round((time.perf_counter() - t0) * 1000.0, 3), status="failed", detail="malformed_output"))
                return {
                    "draft": None,
                    "final_status": "abstained",
                    "error_code": "malformed_model_output",
                    "abstention": AbstentionDetail(
                        status="verification_failed",
                        reason=str(exc),
                        missing_evidence=["Model returned malformed output; abstained rather than showing unverified text."],
                        atlas_id=store.manifest.atlas_id,
                        atlas_version=store.manifest.version,
                    ),
                    "stages": stages,
                }

        def route_after_draft(state: AtlasGraphState) -> str:
            if state.get("error_code") is not None or state.get("draft") is None:
                return "finalize"
            if state["draft"].abstain:
                return "abstain"
            return "verify"

        def node_verify(state: AtlasGraphState) -> AtlasGraphState:
            t0 = time.perf_counter()
            stages = list(state.get("stages", []))
            claims, citations, errors = _verify_draft_against_store(state["draft"], store, state["retrieved"])
            status = "ok" if not errors else "failed"
            stages.append(StageTiming(
                stage="verify",
                duration_ms=round((time.perf_counter() - t0) * 1000.0, 3),
                status=status,
                detail=f"claims={len(claims)},errors={len(errors)}",
            ))
            return {
                "verified_claims": claims,
                "verified_citations": citations,
                "verification_errors": errors,
                "stages": stages,
            }

        def route_after_verify(state: AtlasGraphState) -> str:
            if not state.get("verification_errors"):
                return "finalize"
            if (state.get("revisions_used") or 0) < MAX_REVISIONS:
                return "revise"
            return "abstain"

        def node_revise(state: AtlasGraphState) -> AtlasGraphState:
            t0 = time.perf_counter()
            stages = list(state.get("stages", []))
            revisions = (state.get("revisions_used") or 0) + 1
            try:
                out = llm.generate(
                    state["request"].question,
                    state["retrieved"],
                    revision_feedback=state.get("verification_errors", []),
                    atlas_ref=store.ref,
                )
                stages.append(StageTiming(stage="revise", duration_ms=round((time.perf_counter() - t0) * 1000.0, 3), status="retried"))
                return {
                    "draft": out,
                    "revisions_used": revisions,
                    "tokens_in": (state.get("tokens_in") or 0) + (out.tokens_in or 0),
                    "tokens_out": (state.get("tokens_out") or 0) + (out.tokens_out or 0),
                    "stages": stages,
                }
            except (ProviderUnavailableError, MalformedModelOutputError) as exc:
                code = "provider_unavailable" if isinstance(exc, ProviderUnavailableError) else "malformed_model_output"
                stages.append(StageTiming(stage="revise", duration_ms=round((time.perf_counter() - t0) * 1000.0, 3), status="failed", detail=code))
                return {
                    "draft": None,
                    "revisions_used": revisions,
                    "final_status": "error" if code == "provider_unavailable" else "abstained",
                    "error_code": code,
                    "abstention": AbstentionDetail(
                        status="provider_error" if code == "provider_unavailable" else "verification_failed",
                        reason=str(exc),
                        missing_evidence=["Revision failed; abstained without fabricating an answer."],
                        atlas_id=store.manifest.atlas_id,
                        atlas_version=store.manifest.version,
                    ),
                    "stages": stages,
                }

        def route_after_revise(state: AtlasGraphState) -> str:
            if state.get("error_code") is not None or state.get("draft") is None:
                return "finalize"
            if state["draft"].abstain:
                return "abstain"
            return "verify"

        def node_abstain(state: AtlasGraphState) -> AtlasGraphState:
            draft = state.get("draft")
            if not state.get("retrieved"):
                ab = AbstentionDetail(
                    status="insufficient_evidence",
                    reason=f"No matching evidence found in {store.manifest.atlas_id}@{store.manifest.version} for this query.",
                    missing_evidence=[
                        "Entity, cohort, or evidence ID absent from this atlas version.",
                        "Verify spelling or inspect available records with `atlas explore`.",
                    ],
                    atlas_id=store.manifest.atlas_id,
                    atlas_version=store.manifest.version,
                )
            elif draft and draft.abstain:
                ab = AbstentionDetail(
                    status="insufficient_evidence",
                    reason=draft.abstention_reason or "Evidence retrieved is insufficient to answer the question.",
                    missing_evidence=draft.missing_evidence or ["Additional supporting evidence absent from active atlas."],
                    atlas_id=store.manifest.atlas_id,
                    atlas_version=store.manifest.version,
                )
            else:
                ab = AbstentionDetail(
                    status="verification_failed",
                    reason="Draft failed deterministic verification after maximum allowed revision (1); refusing to return unverified claims.",
                    missing_evidence=state.get("verification_errors", [])[:5],
                    atlas_id=store.manifest.atlas_id,
                    atlas_version=store.manifest.version,
                )
            return {
                "final_status": "abstained",
                "abstention": ab,
                "verified_claims": [],
                "verified_citations": [],
            }

        def node_finalize(state: AtlasGraphState) -> AtlasGraphState:
            status = state.get("final_status")
            if status not in ("abstained", "error"):
                status = "answered"
            claims = state.get("verified_claims", []) if status == "answered" else []
            citations = state.get("verified_citations", []) if status == "answered" else []
            answer_text = " ".join(c.statement for c in claims) if status == "answered" else None
            total_ms = round((time.perf_counter() - started_perf) * 1000.0, 2)
            trace = QueryTrace(
                query_id=query_id,
                timestamp_utc=datetime.now(timezone.utc).isoformat(),
                atlas_id=store.manifest.atlas_id,
                atlas_version=store.manifest.version,
                provider=llm.name,
                model=llm.model_id,
                graph_version=GRAPH_FLOW_VERSION,
                prompt_version=PROMPT_VERSION,
                verifier_version=VERIFIER_VERSION,
                final_status=status,  # type: ignore[arg-type]
                revisions_used=state.get("revisions_used") or 0,
                retrieved_count=len(state.get("retrieved", [])),
                verified_citations_count=len(citations),
                total_ms=total_ms,
                stages=state.get("stages", []),
                tokens_in=state.get("tokens_in") or None,
                tokens_out=state.get("tokens_out") or None,
                error_code=state.get("error_code"),
            )
            traces.record(trace)
            limitations = [
                f"Grounded in {store.manifest.atlas_id}@{store.manifest.version} ({'synthetic demo' if store.manifest.is_synthetic else 'public data; no laboratory or clinical validation'}).",
                "Deterministic verification checks citation existence, active package/version membership, numeric agreement and limited direction rules; scientific interpretation remains subject to human review.",
            ]
            if llm.is_remote:
                limitations.append("Generated via remote LLM API (not offline).")
            resp = AnswerResponse(
                query_id=query_id,
                status=status,  # type: ignore[arg-type]
                atlas=store.ref,
                answer=answer_text,
                claims=claims,
                citations=citations,
                abstention=state.get("abstention"),
                limitations=limitations,
                remote_disclosure=state.get("remote_disclosure"),
                trace=trace,
            )
            return {"response": resp}

        builder = StateGraph(AtlasGraphState)
        builder.add_node("select_atlas", node_select_atlas)
        builder.add_node("retrieve", node_retrieve)
        builder.add_node("draft", node_draft)
        builder.add_node("verify", node_verify)
        builder.add_node("revise", node_revise)
        builder.add_node("abstain", node_abstain)
        builder.add_node("finalize", node_finalize)

        builder.add_edge(START, "select_atlas")
        builder.add_edge("select_atlas", "retrieve")
        builder.add_conditional_edges("retrieve", route_after_retrieve, {"draft": "draft", "abstain": "abstain"})
        builder.add_conditional_edges("draft", route_after_draft, {"verify": "verify", "abstain": "abstain", "finalize": "finalize"})
        builder.add_conditional_edges("verify", route_after_verify, {"finalize": "finalize", "revise": "revise", "abstain": "abstain"})
        builder.add_conditional_edges("revise", route_after_revise, {"verify": "verify", "abstain": "abstain", "finalize": "finalize"})
        builder.add_edge("abstain", "finalize")
        builder.add_edge("finalize", END)

        graph = builder.compile()
        final_state = graph.invoke({"request": request, "query_id": query_id, "started_perf": started_perf})
        return final_state["response"]
