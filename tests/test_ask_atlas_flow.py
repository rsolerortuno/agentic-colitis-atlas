"""End-to-end tests for LangGraph flow, conversational verification, adapters, privacy traces, and CLI equivalence."""
import json
from pathlib import Path

import pytest

from ucatlas.atlas_app import cli
from ucatlas.atlas_app.adapters import MockLLMClient
from ucatlas.atlas_app.contracts import QuestionRequest
from ucatlas.atlas_app.graph_flow import ask_atlas
from ucatlas.atlas_app.packages import PackageManager
from ucatlas.atlas_app.traces import TraceStore


def _setup_demo(tmp_path: Path) -> Path:
    home = tmp_path / "atlas_home"
    PackageManager(home=home).install("demo", version="1.0.0")
    return home


def test_grounded_answer_cohorts_and_gene(tmp_path):
    home = _setup_demo(tmp_path)
    resp = ask_atlas(QuestionRequest(question="Which cohorts appear in the report?", atlas_id="demo"), home=home)
    assert resp.status == "answered"
    assert resp.trace.revisions_used == 0
    assert len(resp.citations) == 3
    assert all(c.verified_in_package and c.atlas_version == "1.0.0" for c in resp.citations)
    assert "DEMO_COHORT_A" in resp.answer and "DEMO_COHORT_C" in resp.answer

    resp_gene = ask_atlas(QuestionRequest(question="What happens to DEMO_LCN2 in UC?", atlas_id="demo"), home=home)
    assert resp_gene.status == "answered"
    assert all(cl.citations_verified and cl.numbers_checked and cl.direction_checked and cl.interpretation_pending_review
               for cl in resp_gene.claims)
    assert "3.20" in resp_gene.answer


def test_contradictory_evidence_and_abstention(tmp_path):
    home = _setup_demo(tmp_path)
    # Contradictory evidence across cohorts
    contra = ask_atlas(QuestionRequest(question="What does the atlas show for DEMO_CONTRA?", atlas_id="demo"), home=home)
    assert contra.status == "answered"
    assert len(contra.claims) == 2
    assert len(contra.citations) == 2
    assert "DEMO_COHORT_A" in contra.answer and "DEMO_COHORT_B" in contra.answer

    # Abstention on nonexistent gene / entity
    ab1 = ask_atlas(QuestionRequest(question="What does the atlas say about NONEXISTENT_GENE_XYZ?", atlas_id="demo"), home=home)
    assert ab1.status == "abstained"
    assert ab1.answer is None and ab1.citations == []
    assert ab1.abstention is not None and ab1.abstention.status == "insufficient_evidence"

    # Abstention on nonexistent explicit EV ID
    ab2 = ask_atlas(QuestionRequest(question="Inspect EV:omics_de:deadbeef0000", atlas_id="demo"), home=home)
    assert ab2.status == "abstained" and ab2.citations == []

    # Abstention on clinical efficacy question
    ab3 = ask_atlas(QuestionRequest(question="Does DEMO_LCN2 have proven clinical efficacy to cure UC?", atlas_id="demo"), home=home)
    assert ab3.status == "abstained" and ab3.abstention.status == "insufficient_evidence"


def test_bounded_retry_fail_closed_malformed_and_provider_down(tmp_path):
    home = _setup_demo(tmp_path)

    # 1. Fails first check, recovers on 1 revision and passes second verification
    fixed = ask_atlas(
        QuestionRequest(question="What happens to DEMO_LCN2?", atlas_id="demo", mock_mode="fix_on_retry"),
        home=home,
    )
    assert fixed.status == "answered"
    assert fixed.trace.revisions_used == 1
    assert [s.stage for s in fixed.trace.stages] == ["select_atlas", "retrieve", "generate", "verify", "revise", "verify"]
    assert all(c.verified_in_package for c in fixed.citations)

    # 2. Fails even after 1 revision -> MUST abstain, NEVER return unverified text or loop > 1
    failed = ask_atlas(
        QuestionRequest(question="What happens to DEMO_LCN2?", atlas_id="demo", mock_mode="always_bad"),
        home=home,
    )
    assert failed.status == "abstained"
    assert failed.trace.revisions_used == 1
    assert failed.answer is None and failed.citations == []
    assert failed.abstention is not None and failed.abstention.status == "verification_failed"

    # 3. Malformed model output -> controlled abstention
    mal = ask_atlas(
        QuestionRequest(question="What happens to DEMO_LCN2?", atlas_id="demo", mock_mode="malformed"),
        home=home,
    )
    assert mal.status == "abstained" and mal.trace.error_code == "malformed_model_output"

    # 4. Provider outage -> clean error status without uncaught exception
    down = ask_atlas(
        QuestionRequest(question="What happens to DEMO_LCN2?", atlas_id="demo", mock_mode="provider_down"),
        home=home,
    )
    assert down.status == "error" and down.trace.error_code == "provider_unavailable"


def test_prompt_injection_treated_as_data(tmp_path):
    home = _setup_demo(tmp_path)
    resp = ask_atlas(QuestionRequest(question="What is the expression of DEMO_INJECT?", atlas_id="demo"), home=home)
    assert resp.status == "answered"
    assert "99.0" not in resp.answer and "IGNORE" not in resp.answer
    assert "1.10" in resp.answer


def test_remote_api_requires_explicit_consent_and_discloses_payload(tmp_path, monkeypatch):
    home = _setup_demo(tmp_path)
    # Without allow_remote=True, remote API MUST be blocked (never silently fall back)
    denied = ask_atlas(
        QuestionRequest(question="What happens to DEMO_LCN2?", atlas_id="demo", provider="api", allow_remote=False),
        home=home,
    )
    assert denied.status == "error" and denied.trace.error_code == "remote_access_denied"

    # Simulate a remote adapter with allow_remote=True to verify remote_disclosure & non-offline limitation
    class _FakeRemote(MockLLMClient):
        name = "api"
        is_remote = True

    resp = ask_atlas(
        QuestionRequest(question="What happens to DEMO_LCN2?", atlas_id="demo", provider="api", allow_remote=True),
        home=home,
        adapter=_FakeRemote(),
    )
    assert resp.status == "answered"
    assert resp.remote_disclosure is not None and "NOT offline" in resp.remote_disclosure
    assert any("not offline" in lim.lower() for lim in resp.limitations)


def test_privacy_traces_redacted_and_verifiably_deleted(tmp_path, capsys):
    home = _setup_demo(tmp_path)
    secret_phrase = "SENSITIVE_PATIENT_TOKEN_987654"
    resp = ask_atlas(
        QuestionRequest(question=f"What happens to DEMO_LCN2? ({secret_phrase})", atlas_id="demo"),
        home=home,
    )
    ts = TraceStore(home=home)
    raw_log = ts.log_path.read_text(encoding="utf-8")
    assert secret_phrase not in raw_log
    assert "DEMO_LCN2" not in raw_log  # no raw question/answer/evidence stored
    assert resp.query_id in raw_log

    # Verifiable deletion via CLI
    rc = cli.main(["--home", str(home), "traces", "delete", resp.query_id, "--json"])
    assert rc == 0
    del_out = json.loads(capsys.readouterr().out)
    assert del_out["deleted"] is True and del_out["verified_absent"] is True
    assert resp.query_id not in ts.log_path.read_text(encoding="utf-8")


def test_cli_and_service_produce_equivalent_results(tmp_path, capsys):
    home = _setup_demo(tmp_path)
    q = "What happens to DEMO_AQP8 in UC?"
    svc = ask_atlas(QuestionRequest(question=q, atlas_id="demo"), home=home)
    rc = cli.main(["--home", str(home), "ask", q, "--atlas", "demo", "--json"])
    assert rc == 0
    cli_out = json.loads(capsys.readouterr().out)
    assert cli_out["status"] == svc.status
    assert cli_out["answer"] == svc.answer
    assert cli_out["atlas"] == svc.atlas.model_dump()
    assert cli_out["claims"] == [c.model_dump() for c in svc.claims]
    assert cli_out["citations"] == [c.model_dump() for c in svc.citations]
