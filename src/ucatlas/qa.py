"""M8 (c): known-answer questions (evals/qa.yaml) answered by Claude Code headless (`claude -p`) with the project
MCP servers, graded by regex. Results in evals/qa_answers.json."""
from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path

import yaml

from .paths import ROOT

EVALS = ROOT / "evals"


def find_claude() -> str | None:
    exe = shutil.which("claude")
    if exe:
        return exe
    import os
    base = Path(os.environ.get("LOCALAPPDATA", "")) / "Claude-Data"
    found = sorted(base.glob("*/claude-code/*/*/claude.exe"), key=lambda p: p.stat().st_mtime, reverse=True)
    return str(found[0]) if found else None


QA_PROMPT = ("You are answering a factual question about this project's ulcerative colitis analysis. Use ONLY the MCP tools "
             "(omics-mcp, kg-mcp, external-mcp) to look it up; do not answer from memory. "
             "Reply with one short sentence.\nQuestion: {q}")


def run_qa(model: str = "claude-sonnet-5-5", timeout: int = 300) -> dict:
    qa = yaml.safe_load((EVALS / "qa.yaml").read_text(encoding="utf-8"))
    claude = find_claude()
    allowed = "mcp__omics-mcp,mcp__kg-mcp,mcp__external-mcp"
    results = []
    for item in qa:
        answer, error = "", None
        if not claude:
            error = "claude CLI not found"
        else:
            try:
                p = subprocess.run([claude, "-p", QA_PROMPT.format(q=item["question"]), "--model", model,
                                    "--mcp-config", str(ROOT / ".mcp.json"), "--allowedTools", allowed],
                                   capture_output=True, text=True, timeout=timeout, cwd=ROOT, encoding="utf-8")
                answer = (p.stdout or "").strip()
                if p.returncode != 0 or "Not logged in" in answer:
                    error = answer[:200] or p.stderr[:200]
            except subprocess.TimeoutExpired:
                error = "timeout"
        correct = bool(not error and re.search(item["pattern"], answer, re.I))
        results.append({"id": item["id"], "question": item["question"], "expected": item["expected"],
                        "answer": answer[:500], "correct": correct, "error": error})
    return {"model": model, "correct": sum(r["correct"] for r in results), "total": len(results), "results": results}


def grade_answers(path: Path, model: str) -> dict:
    """Grade a saved answers file ([{"id", "answer"}]) with the same regexes as run_qa."""
    qa = {q["id"]: q for q in yaml.safe_load((EVALS / "qa.yaml").read_text(encoding="utf-8"))}
    answers = {a["id"]: a["answer"] for a in json.loads(Path(path).read_text(encoding="utf-8"))}
    results = []
    for qid, item in qa.items():
        ans = answers.get(qid, "")
        results.append({"id": qid, "question": item["question"], "expected": item["expected"], "answer": ans[:500],
                        "correct": bool(re.search(item["pattern"], ans, re.I)), "error": None if ans else "no answer"})
    return {"model": model, "correct": sum(r["correct"] for r in results), "total": len(results), "results": results}


_UP_RE = re.compile(r"\b(increas\w*|up-?regulat\w*|higher|elevat\w*|overexpress\w*|ris\w*)\b", re.I)
_DOWN_RE = re.compile(r"\b(decreas\w*|down-?regulat\w*|lower\w*|reduc\w*|underexpress\w*|deplet\w*)\b", re.I)
_NEG_BEFORE_RE = re.compile(r"\b(?:not|no|never|neither|nor)\s+(?:\w+\s+){0,2}", re.I)
_LOG2FC_RE = re.compile(r"log2\s*fc\s*(?:=|of|:|≈|~|is)?\s*([+-]?\d+(?:\.\d+)?)", re.I)


def grade_answer_structured(answer: str, spec: dict) -> dict:
    """Contradiction-aware QA grader (v2, separate from the preserved historical regex grader).

    Rejects answers that contain negated/contradictory direction statements (e.g. 'decreased, not increased'),
    conflicting entity rankings (e.g. 'EGFR ranks first, not CXCR2'), or sign/value mismatches against an
    expected numeric target (e.g. 'AQP8 decreased, log2FC = +9.0'), while accepting exact concise answers
    such as 'No' when expected_boolean is False.
    """
    text = (answer or "").strip()
    reasons: list[str] = []
    if not text:
        return {"correct": False, "reasons": ["empty answer"]}

    if spec.get("expected_boolean") is False:
        if re.fullmatch(r"(?:no|not measured|not present|absent|missing)\.?", text, re.I):
            return {"correct": True, "reasons": []}

    pat = spec.get("pattern")
    if pat and not re.search(pat, text, re.I):
        reasons.append("required pattern not matched")

    for fpat in spec.get("forbidden_patterns", []):
        if re.search(fpat, text, re.I):
            reasons.append(f"forbidden pattern matched: {fpat}")

    exp_gene = spec.get("expected_top_gene")
    if exp_gene:
        if re.search(rf"\bnot\s+{re.escape(exp_gene)}\b", text, re.I):
            reasons.append(f"negates expected top gene {exp_gene}")
        m_first = re.search(r"\b([A-Z0-9][A-Z0-9-]{1,14})\s+ranks?\s+(?:first|#?1)\b", text)
        if m_first and m_first.group(1).upper() != exp_gene.upper():
            reasons.append(f"names {m_first.group(1)} as first instead of {exp_gene}")

    exp_dir = spec.get("expected_direction")
    if exp_dir in ("up", "down"):
        opposite_re = _DOWN_RE if exp_dir == "up" else _UP_RE
        target_re = _UP_RE if exp_dir == "up" else _DOWN_RE
        if re.search(rf"\b(?:not|no|never)\s+(?:\w+\s+){{0,2}}(?:{target_re.pattern})", text, re.I):
            reasons.append(f"negates expected direction '{exp_dir}'")
        # Unnegated opposite direction claim contradicts expected direction
        for m in opposite_re.finditer(text):
            prefix = text[max(0, m.start() - 24):m.start()]
            if not re.search(r"\b(?:not|no|never|rather than|instead of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
                reasons.append(f"states opposite direction '{m.group(0)}' for expected '{exp_dir}'")
                break

    exp_num = spec.get("expected_numeric")
    log2_matches = [float(x) for x in _LOG2FC_RE.findall(text)]
    if exp_dir in ("up", "down") and log2_matches:
        for val in log2_matches:
            if (exp_dir == "up" and val < 0) or (exp_dir == "down" and val > 0):
                reasons.append(f"log2FC sign ({val:+g}) contradicts expected direction '{exp_dir}'")
    if exp_num is not None:
        target_val = float(exp_num["value"])
        tol = float(exp_num.get("tol", 0.25))
        if not log2_matches:
            reasons.append("expected numeric log2FC missing")
        elif not any(abs(v - target_val) <= tol for v in log2_matches):
            reasons.append(f"numeric log2FC {log2_matches} outside {target_val} +/- {tol}")

    return {"correct": not reasons, "reasons": reasons}


def v4_reference_checks() -> dict:
    """Version-bound 8-cohort UC v4 reference values (separate from the historical 5-cohort qa.yaml snapshot)."""
    import pandas as pd
    from .paths import PROCESSED, RUNS

    meta = pd.read_parquet(PROCESSED / "meta.parquet").set_index("gene")
    conv_path = RUNS / "2026-11-28" / "convergence.json"
    conv = json.loads(conv_path.read_text(encoding="utf-8")) if conv_path.exists() else {}
    top1 = conv.get("ranking", [{}])[0] if conv.get("ranking") else {}
    return {
        "snapshot": "colitis_v4_8cohorts",
        "historical_snapshot": "colitis_m8_5cohorts (evals/qa.yaml, preserved untouched)",
        "LCN2": {
            "n_cohorts": int(meta.loc["LCN2", "k"]),
            "n_sig_up": int(meta.loc["LCN2", "n_sig_up"]),
            "meta_log2fc": round(float(meta.loc["LCN2", "meta_log2fc"]), 4),
        },
        "AQP8": {
            "n_cohorts": int(meta.loc["AQP8", "k"]),
            "n_sig_down": int(meta.loc["AQP8", "n_sig_down"]),
            "meta_log2fc": round(float(meta.loc["AQP8", "meta_log2fc"]), 4),
            "historical_5cohort_log2fc": -4.31,
        },
        "HMGCS2": {
            "n_cohorts": int(meta.loc["HMGCS2", "k"]),
            "n_sig_down": int(meta.loc["HMGCS2", "n_sig_down"]),
            "meta_log2fc": round(float(meta.loc["HMGCS2", "meta_log2fc"]), 4),
            "historical_5cohort_log2fc": -3.58,
        },
        "convergence_rank1": {
            "gene": top1.get("gene"),
            "score": round(float(top1["score"]), 4) if "score" in top1 else None,
            "historical_5cohort_score": 6.2125,
        },
    }


if __name__ == "__main__":
    r = run_qa()
    (EVALS / "qa_answers.json").write_text(json.dumps(r, indent=1), encoding="utf-8")
    print(r["correct"], "/", r["total"])
