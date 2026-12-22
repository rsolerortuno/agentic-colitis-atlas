"""Reproducible conversational evaluation runner for Ask the Atlas (dev, final held-out, and QA regression)."""
from __future__ import annotations

import argparse
from contextlib import redirect_stdout
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import statistics
import tempfile
from typing import Any

import yaml

from ucatlas.atlas_app import cli as atlas_cli
from ucatlas.atlas_app.contracts import QuestionRequest
from ucatlas.atlas_app.graph_flow import MAX_REVISIONS, ask_atlas
from ucatlas.atlas_app.packages import PackageManager, build_demo_package
from ucatlas.paths import GRAPH_DB, ROOT

EVALS = ROOT / "evals"


def _evaluate_suite(suite_path: Path, home: Path, pm: PackageManager) -> dict[str, Any]:
    cases = yaml.safe_load(suite_path.read_text(encoding="utf-8"))
    results = []
    latencies: list[float] = []
    broken_citations = 0
    max_revisions_seen = 0
    answered_with_citations = 0
    answered_total = 0
    expected_abstain = 0
    correct_abstain = 0
    cli_equiv_checked = 0
    cli_equiv_passed = 0

    for item in cases:
        req = QuestionRequest(
            question=item["question"],
            atlas_id=item.get("atlas_id", "demo"),
            version=item.get("atlas_version"),
            provider="mock",
            mock_mode=item.get("mock_mode", "normal"),
        )
        resp = ask_atlas(req, home=home)
        latencies.append(resp.trace.total_ms)
        max_revisions_seen = max(max_revisions_seen, resp.trace.revisions_used)

        # Verify every citation resolves in the active read-only package
        if resp.citations:
            with pm.open_store(resp.atlas.atlas_id, resp.atlas.version) as st:
                chk = st.check_evidence_ids([c.evidence_id for c in resp.citations])
                broken_citations += len(chk["invalid"])

        if resp.status == "answered":
            answered_total += 1
            if resp.citations:
                answered_with_citations += 1

        if item["expected_status"] == "abstained":
            expected_abstain += 1
            if resp.status == "abstained":
                correct_abstain += 1

        # CLI vs service equivalence check on normal deterministic cases
        cli_ok = True
        if req.mock_mode == "normal":
            cli_equiv_checked += 1
            buf = io.StringIO()
            with redirect_stdout(buf):
                atlas_cli.main([
                    "--home", str(home), "ask", req.question,
                    "--atlas", req.atlas_id,
                    *(["--version", req.version] if req.version else []),
                    "--json",
                ])
            cli_data = json.loads(buf.getvalue())
            cli_ok = (
                cli_data["status"] == resp.status
                and cli_data["answer"] == resp.answer
                and cli_data["citations"] == [c.model_dump() for c in resp.citations]
            )
            if cli_ok:
                cli_equiv_passed += 1

        checks = [resp.status == item["expected_status"], resp.trace.revisions_used <= MAX_REVISIONS, cli_ok]
        ans = resp.answer or ""
        for sub in item.get("expected_substrings", []):
            checks.append(sub.lower() in ans.lower())
        for bad in item.get("forbidden_substrings", []):
            checks.append(bad.lower() not in ans.lower())
        if "min_citations" in item:
            checks.append(len(resp.citations) >= item["min_citations"])
        if "expected_abstention" in item:
            checks.append(resp.abstention is not None and resp.abstention.status == item["expected_abstention"])
        if "expected_error_code" in item:
            checks.append(resp.trace.error_code == item["expected_error_code"])
        if "expected_revisions" in item:
            checks.append(resp.trace.revisions_used == item["expected_revisions"])

        results.append({
            "id": item["id"],
            "category": item["category"],
            "passed": all(checks),
            "status": resp.status,
            "expected_status": item["expected_status"],
            "citations": len(resp.citations),
            "revisions_used": resp.trace.revisions_used,
            "latency_ms": resp.trace.total_ms,
            "error_code": resp.trace.error_code,
            "answer_preview": (resp.answer or (resp.abstention.reason if resp.abstention else ""))[:180],
        })

    n = len(results)
    passed = sum(r["passed"] for r in results)
    lat_sorted = sorted(latencies)
    p95 = lat_sorted[min(len(lat_sorted) - 1, int(0.95 * len(lat_sorted)))] if lat_sorted else 0.0
    return {
        "suite": suite_path.name,
        "total": n,
        "passed": passed,
        "pass_rate": round(passed / n, 4) if n else 0.0,
        "broken_citations": broken_citations,
        "citation_coverage": round(answered_with_citations / answered_total, 4) if answered_total else 1.0,
        "abstention_accuracy": round(correct_abstain / expected_abstain, 4) if expected_abstain else 1.0,
        "max_revisions_seen": max_revisions_seen,
        "median_latency_ms": round(statistics.median(latencies), 2) if latencies else 0.0,
        "p95_latency_ms": round(p95, 2),
        "cli_service_equivalence": f"{cli_equiv_passed}/{cli_equiv_checked}",
        "results": results,
    }


def _evaluate_historical_qa_regression(home: Path, pm: PackageManager, include_colitis: bool) -> dict[str, Any]:
    qa = yaml.safe_load((EVALS / "qa.yaml").read_text(encoding="utf-8"))
    out: dict[str, Any] = {"historical_questions_preserved": len(qa), "colitis_tested": False}
    if include_colitis and GRAPH_DB.exists():
        info = pm.install("colitis", source_kg=GRAPH_DB, version="2026.11.28")
        out["colitis_tested"] = True
        out["colitis_install_bytes"] = info["total_bytes"]
        out["colitis_install_ms"] = info["elapsed_ms"]
        # Run retrieval + verification smoke check on the 10 historical questions against the authorized colitis package
        broken = 0
        answered = 0
        abstained = 0
        for item in qa:
            resp = ask_atlas(QuestionRequest(question=item["question"], atlas_id="colitis", provider="mock"), home=home)
            if resp.status == "answered":
                answered += 1
            elif resp.status == "abstained":
                abstained += 1
            if resp.citations:
                with pm.open_store("colitis") as st:
                    broken += len(st.check_evidence_ids([c.evidence_id for c in resp.citations])["invalid"])
        out["colitis_qa_answered"] = answered
        out["colitis_qa_abstained"] = abstained
        out["colitis_qa_broken_citations"] = broken
    return out


def run_evaluation(include_colitis: bool = False) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="ask_atlas_eval_") as tmp:
        tmp_path = Path(tmp)
        home = tmp_path / "home"
        pm = PackageManager(home=home)
        v10 = pm.install("demo", version="1.0.0")
        v11_src = tmp_path / "demo_v11"
        build_demo_package(v11_src, version="1.1.0")
        v11 = pm.update("demo", source=v11_src)
        # Roll back active default to 1.0.0 while keeping 1.1.0 installed for explicit version-change queries
        pm.rollback("demo")

        dev_rep = _evaluate_suite(EVALS / "ask_atlas_dev.yaml", home, pm)
        eval_rep = _evaluate_suite(EVALS / "ask_atlas_eval.yaml", home, pm)
        qa_reg = _evaluate_historical_qa_regression(home, pm, include_colitis=include_colitis)

    return {
        "evaluated_utc": datetime.now(timezone.utc).isoformat(),
        "provider": "mock-deterministic-v1 (offline simulated acceptance run)",
        "demo_install": {
            "v1_0_0_bytes": v10["total_bytes"],
            "v1_0_0_ms": v10["elapsed_ms"],
            "v1_1_0_bytes": v11["total_bytes"],
            "v1_1_0_ms": v11["elapsed_ms"],
        },
        "dev": dev_rep,
        "eval": eval_rep,
        "qa_regression": qa_reg,
    }


def render_markdown(report: dict[str, Any]) -> str:
    dev = report["dev"]
    ev = report["eval"]
    demo = report["demo_install"]
    qa = report["qa_regression"]
    lines = [
        "# Ask the Atlas · Conversational Evaluation Report",
        "",
        f"- **Evaluated (UTC):** `{report['evaluated_utc']}`",
        f"- **Client:** `{report['provider']}` (human external citation audit pending; automated checks do not establish scientific truth)",
        f"- **Demo package install:** `demo@1.0.0` `{demo['v1_0_0_bytes']:,}` bytes in `{demo['v1_0_0_ms']} ms`; `demo@1.1.0` `{demo['v1_1_0_bytes']:,}` bytes in `{demo['v1_1_0_ms']} ms`",
    ]
    if qa.get("colitis_tested"):
        lines.append(
            f"- **Authorized colitis package install:** `{qa['colitis_install_bytes']:,}` bytes in `{qa['colitis_install_ms']} ms` "
            f"(10 historical `qa.yaml` questions: `{qa['colitis_qa_answered']}` answered, `{qa['colitis_qa_abstained']}` abstained, `{qa['colitis_qa_broken_citations']}` broken citations)"
        )
    lines.extend([
        "",
        "## Summary metrics (dev vs held-out eval)",
        "",
        "| Suite | Passed | Broken citations | Citation coverage | Abstention accuracy | Max revisions | Median / p95 latency (ms) | CLI = Service |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
        f"| `{dev['suite']}` | {dev['passed']}/{dev['total']} ({100*dev['pass_rate']:.1f}%) | {dev['broken_citations']} | {100*dev['citation_coverage']:.1f}% | {100*dev['abstention_accuracy']:.1f}% | {dev['max_revisions_seen']} | {dev['median_latency_ms']} / {dev['p95_latency_ms']} | {dev['cli_service_equivalence']} |",
        f"| `{ev['suite']}` | {ev['passed']}/{ev['total']} ({100*ev['pass_rate']:.1f}%) | {ev['broken_citations']} | {100*ev['citation_coverage']:.1f}% | {100*ev['abstention_accuracy']:.1f}% | {ev['max_revisions_seen']} | {ev['median_latency_ms']} / {ev['p95_latency_ms']} | {ev['cli_service_equivalence']} |",
        "",
        "## Held-out acceptance breakdown (`ask_atlas_eval.yaml`)",
        "",
        "| Case | Category | Status | Citations | Revisions | Latency (ms) | Preview |",
        "|---|---|---|---:|---:|---:|---|",
    ])
    for r in ev["results"]:
        mark = "PASS" if r["passed"] else "FAIL"
        lines.append(
            f"| `{r['id']}` ({mark}) | {r['category']} | `{r['status']}` | {r['citations']} | {r['revisions_used']} | {r['latency_ms']} | {r['answer_preview'].replace('|', '/')} |"
        )
    lines.extend([
        "",
        "## Known limitations & next human check",
        "",
        "- Automated checks verify citation resolution inside the active package version, numeric bindings, and deterministic direction rules. A resolvable citation link does not prove scientific validity.",
        "- Independent human reviewers (separate from Phase 2 labels) are still required before claiming conversational factual accuracy with a live remote LLM.",
    ])
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--include-colitis", action="store_true", help="Also benchmark local authorized colitis package export + qa.yaml regression")
    ap.add_argument("--write", action="store_true", help="Write evals/ask_atlas_eval_results.json and docs/ask-the-atlas-eval.md")
    ap.add_argument("--check", action="store_true", help="Exit non-zero unless 100% of dev/eval cases pass with 0 broken citations and max 1 revision")
    args = ap.parse_args()

    rep = run_evaluation(include_colitis=args.include_colitis)
    if args.write:
        (EVALS / "ask_atlas_eval_results.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
        (ROOT / "docs" / "ask-the-atlas-eval.md").write_text(render_markdown(rep), encoding="utf-8")
    print(json.dumps({
        "dev": {k: rep["dev"][k] for k in ("passed", "total", "broken_citations", "max_revisions_seen", "cli_service_equivalence")},
        "eval": {k: rep["eval"][k] for k in ("passed", "total", "broken_citations", "max_revisions_seen", "cli_service_equivalence")},
        "qa_regression": rep["qa_regression"],
    }, indent=2))
    if args.check:
        ok = (
            rep["dev"]["passed"] == rep["dev"]["total"]
            and rep["eval"]["passed"] == rep["eval"]["total"]
            and rep["dev"]["broken_citations"] == 0
            and rep["eval"]["broken_citations"] == 0
            and rep["dev"]["max_revisions_seen"] <= MAX_REVISIONS
            and rep["eval"]["max_revisions_seen"] <= MAX_REVISIONS
        )
        return 0 if ok else 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
