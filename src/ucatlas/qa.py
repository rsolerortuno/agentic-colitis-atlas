"""M8 (c): known-answer questions answered by Claude Code headless (`claude -p`) with the project MCP servers.

Two explicitly separated grading modes:
- Legacy frozen mode (`evals/qa.yaml`, regex grader): preserved untouched for historical reproducibility of `evals/qa_answers.json`.
- Structured v2 mode (`evals/qa_v2.yaml`, `grade_answer_structured`, `grade_answers_v2`): default for new runs; checks
  metric-bound numeric values and contexts, symmetric boolean status, ranking subject/position/polarity/context, and direction
  contradictions.
"""
from __future__ import annotations

import argparse
import hashlib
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


# ------------------------------------------------------------------ Structured v2 grader
_UP_RE = re.compile(r"\b(increas\w*|up-?regulat\w*|higher|elevat\w*|overexpress\w*|ris\w*)\b", re.I)
_DOWN_RE = re.compile(r"\b(decreas\w*|down-?regulat\w*|lower\w*|reduc\w*|underexpress\w*|deplet\w*)\b", re.I)
_CLAUSE_SPLIT_RE = re.compile(r"(?<!\d)\.(?!\d)|;+|\b(?:whereas|while|however|although|but|yet)\b", re.I)
_CI_MASK_RE = re.compile(
    r"(?:95%?\s*)?CI\s*[:=]?\s*[\[\(]?\s*[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?\s*(?:,|to|-)\s*[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?\s*[\]\)]?",
    re.I,
)
_NUM_TOKEN = r"([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)"
_LOG2FC_MENTION_RE = re.compile(
    rf"log2\s*(?:fc|fold[\s-]*change)\s*(?:=|of|:|≈|~|is|about|approximately)?\s*{_NUM_TOKEN}"
    rf"(?:\s*(or|and|/)\s*(?:log2\s*(?:fc|fold[\s-]*change)\s*(?:=|of|:|≈|~|is)?\s*)?{_NUM_TOKEN})?",
    re.I,
)
_FRAC_RE = re.compile(r"(?<![A-Za-z0-9_])((?:0\.\d+|1\.0+)|(\d+(?:\.\d+)?)\s*%)")
_COUNT_COHORT_RE = re.compile(r"\b(\d+)\s*(?:of|out\s+of|/)\s*(\d+)\s*cohorts?\b", re.I)

_NON_GENE_UPPER = {
    "RNA", "DNA", "CPTAC", "TCGA", "KIRC", "UC", "IBD", "CI", "FC", "LOG2FC", "BH", "FDR", "MR",
    "STRING", "MSCCR", "GEO", "HPA", "YES", "NO", "IN", "OF", "IS", "THE", "AND", "OR", "NOT",
    "FOR", "WITH", "FROM", "BY", "TO", "VS", "AT", "ON", "AS", "IT", "AN", "BE", "IF", "SO",
    "DO", "UP", "DOWN", "HIGH", "LOW", "ALL", "ONE", "TWO", "PER", "SD", "HR", "PBMC", "TMT",
    "ADC", "HIF", "US", "UK", "EU", "OPEN", "TARGETS", "UNIPROT", "RANK", "FIRST", "SECOND",
    "THIRD", "LAST", "TOP", "GENE", "GENES", "ARM", "ARMS", "NOW", "BUT", "YET", "NOR", "ALSO",
}
_CONTEXT_PATTERNS: dict[str, re.Pattern[str]] = {
    "meta": re.compile(r"\bmeta(?:[\s-]*analysis)?\b", re.I),
    "cptac": re.compile(r"\bcptac\b", re.I),
    "tcga": re.compile(r"\btcga(?:[\s-]*kirc)?\b", re.I),
    "gse": re.compile(r"\bgse\d+\b", re.I),
    "proteomics": re.compile(r"\bproteom\w*\b|\bprotein\b", re.I),
    "rna": re.compile(r"\brna\b|\btranscript\w*\b", re.I),
}
_RANK_CONTEXTS: dict[str, re.Pattern[str]] = {
    "convergence": re.compile(r"\bconvergence\b", re.I),
    "open targets": re.compile(r"\bopen\s+targets\b", re.I),
    "protein": re.compile(r"\bprotein\b|\bproteom\w*\b", re.I),
    "rna": re.compile(r"\brna\b", re.I),
    "expression": re.compile(r"\bexpression\b", re.I),
    "biomarker": re.compile(r"\bbiomarker\b", re.I),
    "survival": re.compile(r"\bsurvival\b", re.I),
    "depmap": re.compile(r"\bdepmap\b|\bdependency\b", re.I),
}


def _norm_text(answer: str) -> str:
    s = (answer or "").replace("\u2212", "-").replace("\u2013", "-").replace("\u2014", "-").replace("\u00a0", " ")
    return re.sub(r"\s+", " ", s).strip()


def _extract_gene_symbols(clause: str) -> set[str]:
    syms = set()
    for m in re.finditer(r"\b([A-Z][A-Z0-9-]{1,14})\b", clause):
        tok = m.group(1)
        if tok in _NON_GENE_UPPER or re.fullmatch(r"GSE\d+", tok) or re.fullmatch(r"P\d{5}", tok):
            continue
        syms.add(tok)
    return syms


def _classify_boolean(text: str) -> tuple[str, str, list[str]]:
    """Classify boolean response polarity and epistemic status cleanly."""
    if re.search(r"\b(?:yes\s+and\s+no|both\s+yes\s+and\s+no|neither\s+yes\s+nor\s+no)\b", text, re.I):
        return "contradictory", "contradictory", ["contradictory hedged boolean response"]
    if re.search(
        r"\b(?:not|never|no)\s+(?:unmeasured|undetected|unavailable|absent|missing|not\s+(?:measured|detected|available|present|quantified))\b",
        text,
        re.I,
    ):
        return "contradictory", "contradictory", ["double negation in boolean response"]

    has_unknown = bool(re.search(
        r"\b(?:unknown|uncertain|cannot\s+(?:be\s+)?determin\w*|unable\s+to\s+determin\w*|unclear|not\s+sure|indeterminate|insufficient\s+evidence|cannot\s+confirm)\b",
        text,
        re.I,
    ))
    has_no_evidence = bool(re.search(r"\b(?:no\s+evidence|lack\s+of\s+evidence|without\s+evidence)\b", text, re.I))
    has_not_measured = bool(re.search(
        r"\b(?:not\s+(?:measured|present|detected|available|quantified|found|tested|assayed)|unmeasured|undetected|unavailable|absent|missing)\b",
        text,
        re.I,
    ))
    starts_yes = bool(re.match(r"^\s*(?:yes|true)\b", text, re.I))
    starts_no = bool(re.match(r"^\s*(?:no|false)\b", text, re.I))

    # Unnegated affirmative predicate check
    has_unnegated_aff = False
    for m in re.finditer(r"\b(?:measured|detected|present|quantified|available|confirmed|higher|increased|upregulated)\b", text, re.I):
        prefix = text[max(0, m.start() - 28):m.start()]
        if not re.search(r"\b(?:not|no|never|neither|nor|lack\s+of|without)\s+(?:\w+\s+){0,3}$", prefix, re.I):
            has_unnegated_aff = True
            break

    has_neg_cue = starts_no or has_not_measured or has_no_evidence
    has_aff_cue = starts_yes or has_unnegated_aff

    if (starts_yes and (has_not_measured or has_no_evidence or re.search(r"\bnot\b", text, re.I) and not re.search(r"\bnon-?inflamed\b", text, re.I))) or (
        starts_no and has_unnegated_aff
    ):
        return "contradictory", "contradictory", ["boolean response mixes affirmative and negative claims"]
    if has_aff_cue and has_neg_cue and not re.search(r"\bnon-?inflamed\b", text, re.I):
        return "contradictory", "contradictory", ["boolean response mixes affirmative and negative claims"]
    if has_unknown:
        return "unknown", "unknown", []
    if has_no_evidence:
        return "negative", "no_evidence", []
    if has_not_measured:
        return "negative", "not_measured", []
    if starts_no:
        return "negative", "negative_result", []
    if has_aff_cue:
        return "affirmative", "affirmative", []
    return "unclear", "unclear", []


def _check_numeric(
    text: str,
    exp_num: dict,
    exp_dir: str | None,
    exp_subject: str | None,
) -> tuple[list[str], bool]:
    """Validate metric-bound numeric values with context separation and conflict detection."""
    reasons: list[str] = []
    ambiguous = False
    masked = _CI_MASK_RE.sub(" <CI> ", text)
    clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(masked) if c.strip()]
    metric = str(exp_num.get("metric", "log2fc")).lower()
    target_val = float(exp_num["value"])
    tol = float(exp_num.get("tol", 0.25))
    req_ctx = exp_num.get("context")
    req_ctx_low = str(req_ctx).lower() if req_ctx else None

    if metric == "log2fc":
        mentions: list[tuple[float, set[str], set[str], bool]] = []
        for cl in clauses:
            cl_genes = _extract_gene_symbols(cl)
            cl_ctxs = {k for k, pat in _CONTEXT_PATTERNS.items() if pat.search(cl)}
            for m in _LOG2FC_MENTION_RE.finditer(cl):
                v1 = float(m.group(1))
                conj = (m.group(2) or "").lower()
                v2_raw = m.group(3)
                is_or = conj == "or"
                mentions.append((v1, cl_ctxs, cl_genes, is_or))
                if v2_raw is not None:
                    mentions.append((float(v2_raw), cl_ctxs, cl_genes, is_or))

        # Filter by subject when specified
        if exp_subject:
            subj = exp_subject.upper()
            mentions = [m for m in mentions if not m[2] or subj in m[2]]

        if not mentions:
            return ["expected numeric log2FC missing for target subject/metric"], False

        # Context separation
        if req_ctx_low:
            ctx_hits = [m for m in mentions if req_ctx_low in m[1]]
            other_ctx_keys = {"meta", "cptac", "tcga", "gse", "proteomics"} - {req_ctx_low}
            unqual = [m for m in mentions if not (m[1] & other_ctx_keys)]
            selected = ctx_hits if ctx_hits else unqual
            if not selected:
                return [f"expected numeric log2FC missing in target context '{req_ctx_low}'"], False
        else:
            selected = mentions

        vals = [m[0] for m in selected]
        has_or = any(m[3] for m in selected)

        if exp_dir in ("up", "down"):
            for v in vals:
                if (exp_dir == "up" and v < 0) or (exp_dir == "down" and v > 0):
                    reasons.append(f"log2FC sign ({v:+g}) contradicts expected direction '{exp_dir}'")

        bad = [v for v in vals if abs(v - target_val) > tol]
        if bad:
            if len(vals) > 1 and any(abs(v - target_val) <= tol for v in vals):
                ambiguous = has_or
                reasons.append(f"conflicting log2FC values {vals} for target {target_val} +/- {tol}")
            else:
                reasons.append(f"numeric log2FC {vals} outside {target_val} +/- {tol}")
        return reasons, ambiguous

    if metric == "fraction":
        vals = []
        for m in _FRAC_RE.finditer(masked):
            if m.group(2) is not None:
                vals.append(float(m.group(2)) / 100.0)
            else:
                vals.append(float(m.group(1)))
        if not vals:
            return ["expected numeric fraction/percentage missing"], False
        if any(abs(v - target_val) > tol for v in vals):
            return [f"conflicting or out-of-tolerance fraction values {vals} for {target_val} +/- {tol}"], False
        return [], False

    if metric == "count":
        denom = exp_num.get("denominator")
        hits = [(int(m.group(1)), int(m.group(2))) for m in _COUNT_COHORT_RE.finditer(masked)]
        if not hits:
            return ["expected cohort count (e.g. '7 of 8 cohorts') missing"], False
        for num, den in hits:
            if abs(num - target_val) > tol or (denom is not None and den != int(denom)):
                reasons.append(f"cohort count {num}/{den} does not match expected {int(target_val)}/{denom}")
        return reasons, False

    return [], False


def _check_ranking(text: str, exp_gene: str, exp_ctx: str | None) -> list[str]:
    """Validate subject, rank position (#1), polarity, tense, and ranking context."""
    reasons: list[str] = []
    g_esc = re.escape(exp_gene)
    clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(text) if c.strip()]
    neg_rank = r"(?:does\s+not|doesn't|do\s+not|is\s+not|isn't|are\s+not|was\s+not|never|not|no\s+longer)"
    top_pos = r"(?:first|1st|#\s*1|number\s+one|the\s+top[-\s]*ranked(?:\s+gene)?|top[-\s]*ranked|the\s+#\s*1(?:\s+gene)?|highest(?:\s+[\w\s-]{0,25})?score)"
    non_first = r"(?:second|2nd|#\s*2|third|3rd|#\s*3|fourth|4th|fifth|5th|last|bottom|runner[-\s]*up|\b[2-9]\d*(?:nd|rd|th)\b)"
    past_demote = r"(?:was\s+(?:previously|formerly|once|earlier)|used\s+to\s+(?:rank|be)|previously\s+ranked|formerly\s+ranked)"

    has_positive_top1 = False
    positive_clause: str | None = None

    for cl in clauses:
        # 1. Explicit negation of expected top gene or rank 1
        if re.search(rf"\bnot\s+{g_esc}\b", cl, re.I):
            reasons.append(f"negates expected top gene {exp_gene}")
        if re.search(rf"\b{g_esc}\b[^.;]*\b{neg_rank}\b[^.;]*\b(?:rank\w*\s+)?{top_pos}\b", cl, re.I):
            reasons.append(f"negates {exp_gene} ranking first")
        if re.search(rf"\b{neg_rank}\b[^.;]*\b{top_pos}\b[^.;]*\b{g_esc}\b", cl, re.I):
            reasons.append(f"negates top rank for {exp_gene}")
        if exp_ctx and re.search(rf"\b(?:not|never)\s+(?:in\s+)?(?:the\s+)?{re.escape(exp_ctx)}\b", cl, re.I):
            reasons.append(f"negates top rank in context '{exp_ctx}'")

        # 2. Non-first position or "followed by <exp_gene>"
        if re.search(rf"\b{g_esc}\b[^.;]*\b(?:ranks?|is(?:\s+ranked|\s+now)?)\s+(?:at\s+)?{non_first}\b", cl, re.I):
            reasons.append(f"assigns non-first rank to {exp_gene}")
        if re.search(rf"\bfollowed\s+by\s+{g_esc}\b", cl, re.I):
            reasons.append(f"places {exp_gene} behind another gene ('followed by {exp_gene}')")
        if re.search(rf"\b{past_demote}\b[^.;]*\b(?:first|1st|#\s*1|top)\b", cl, re.I):
            reasons.append(f"uses past/superseded rank for {exp_gene}")
        if re.search(rf"\bnow\s+(?:ranks?\s+)?{non_first}\b", cl, re.I):
            reasons.append("indicates current rank is not first")

        # 3. Competing gene named as #1 (ignore tail after 'followed by' and negated mentions)
        lead_part = re.split(r"\bfollowed\s+by\b", cl, maxsplit=1, flags=re.I)[0]
        for pat_comp in (
            rf"\b([A-Z][A-Z0-9-]{{1,14}})\s+(?:ranks?|is)\s+(?:first|1st|#\s*1|the\s+top[-\s]*ranked|the\s+#\s*1)\b",
            rf"\b(?:rank\s*#?\s*1|top[-\s]*ranked(?:\s+gene)?|first[-\s]*ranked)\b[^.;]*?\bis\s+([A-Z][A-Z0-9-]{{1,14}})\b",
        ):
            for m in re.finditer(pat_comp, lead_part):
                cand = m.group(1)
                if cand.upper() in _NON_GENE_UPPER or cand.upper() == exp_gene.upper():
                    continue
                prefix = lead_part[max(0, m.start() - 18):m.start()]
                if not re.search(r"\b(?:not|never|no)\s+$", prefix, re.I):
                    reasons.append(f"names competing gene {cand} as rank 1 instead of {exp_gene}")

        # 4. Positive present-tense rank-1 assertion for exp_gene
        cl_neg = bool(re.search(rf"\b{neg_rank}\b[^.;]*\b(?:rank\w*\s+)?{top_pos}\b", lead_part, re.I))
        cl_past = bool(re.search(rf"\b{past_demote}\b", lead_part, re.I))
        if not cl_neg and not cl_past:
            pos_forward = re.search(
                rf"\b{g_esc}\b[^.;]*\b(?:ranks?\s+(?:first|1st|#\s*1|at\s+the\s+top)|is\s+(?:first|1st|#\s*1|the\s+top[-\s]*ranked|the\s+#\s*1)|has\s+the\s+highest\b|leads\s+the\b)",
                lead_part,
                re.I,
            )
            pos_reverse = re.search(
                rf"\b(?:rank\s*#?\s*1|the\s+top[-\s]*ranked(?:\s+gene)?|first[-\s]*ranked)\b[^.;]*?\bis\s+{g_esc}\b",
                lead_part,
                re.I,
            )
            if pos_forward or pos_reverse:
                has_positive_top1 = True
                positive_clause = lead_part

    if not has_positive_top1:
        reasons.append(f"does not affirmatively assert that {exp_gene} ranks first")
    elif exp_ctx and positive_clause:
        exp_ctx_low = exp_ctx.lower()
        mentioned = {k for k, pat in _RANK_CONTEXTS.items() if pat.search(positive_clause)}
        if mentioned and exp_ctx_low not in mentioned:
            reasons.append(f"rank-1 assertion refers to context {sorted(mentioned)} rather than '{exp_ctx_low}'")

    return list(dict.fromkeys(reasons))


def grade_answer_structured(answer: str, spec: dict) -> dict:
    """Contradiction-aware structured QA grader (v2, separate from the preserved historical regex grader).

    Validates symmetric boolean answers with epistemic status classification, metric- and context-bound
    numeric values (separating CIs and other cohorts/metrics while rejecting same-context conflicts),
    ranking subject/position/polarity/context, and direction consistency.
    """
    text = _norm_text(answer)
    if not text:
        return {"correct": False, "verdict": "incorrect", "reasons": ["empty answer"], "status_classification": "empty"}

    reasons: list[str] = []
    abstain_review = False
    status_cls = "factual"

    # 1. Symmetric boolean validation
    if "expected_boolean" in spec and spec["expected_boolean"] is not None:
        exp_bool = bool(spec["expected_boolean"])
        polarity, status_cls, b_reasons = _classify_boolean(text)
        reasons.extend(b_reasons)
        if polarity == "unknown":
            abstain_review = True
            reasons.append(f"unknown/insufficient evidence response does not satisfy expected_boolean={exp_bool}")
        elif polarity == "contradictory":
            pass
        elif exp_bool is False:
            if polarity != "negative":
                reasons.append(f"expected negative/absent response (False), got '{polarity}'")
            elif spec.get("expected_absence_kind") and status_cls != spec["expected_absence_kind"]:
                reasons.append(f"expected absence kind '{spec['expected_absence_kind']}', got '{status_cls}'")
        else:
            if polarity != "affirmative":
                reasons.append(f"expected affirmative response (True), got '{polarity}'")

    # 2. Pattern & forbidden patterns
    pat = spec.get("pattern")
    if pat and not re.search(pat, text, re.I):
        reasons.append("required pattern not matched")
    for fpat in spec.get("forbidden_patterns", []):
        if re.search(fpat, text, re.I):
            reasons.append(f"forbidden pattern matched: {fpat}")

    # 3. Top-gene ranking check
    exp_gene = spec.get("expected_top_gene")
    if exp_gene:
        reasons.extend(_check_ranking(text, exp_gene, spec.get("expected_ranking_context")))

    # 4. Direction + 5. Metric- and context-bound numeric check
    exp_dir = spec.get("expected_direction")
    exp_subject = spec.get("expected_subject")
    exp_num = spec.get("expected_numeric")
    num_confirms_dir = False
    if exp_num is not None:
        num_reasons, num_ambig = _check_numeric(text, exp_num, exp_dir, exp_subject)
        reasons.extend(num_reasons)
        if num_ambig:
            abstain_review = True
        if not num_reasons and str(exp_num.get("metric", "log2fc")).lower() == "log2fc":
            num_confirms_dir = True

    if exp_dir in ("up", "down"):
        opposite_re = _DOWN_RE if exp_dir == "up" else _UP_RE
        target_re = _UP_RE if exp_dir == "up" else _DOWN_RE
        clauses = [c.strip() for c in _CLAUSE_SPLIT_RE.split(text) if c.strip()]
        if exp_subject:
            subj = exp_subject.upper()
            rel_clauses = [c for c in clauses if subj in _extract_gene_symbols(c) or not _extract_gene_symbols(c)]
        else:
            rel_clauses = clauses
        has_positive_dir = num_confirms_dir
        for cl in rel_clauses:
            if re.search(rf"\b(?:not|no|never|neither)\s+(?:\w+\s+){{0,2}}(?:{target_re.pattern})", cl, re.I):
                reasons.append(f"negates expected direction '{exp_dir}'")
            for m in target_re.finditer(cl):
                prefix = cl[max(0, m.start() - 24):m.start()]
                if not re.search(r"\b(?:not|no|never|neither|nor|rather than|instead of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
                    has_positive_dir = True
                    break
            for m in opposite_re.finditer(cl):
                prefix = cl[max(0, m.start() - 24):m.start()]
                if not re.search(r"\b(?:not|no|never|rather than|instead of)\s+(?:\w+\s+){0,2}$", prefix, re.I):
                    reasons.append(f"states opposite direction '{m.group(0)}' for expected '{exp_dir}'")
                    break
        if not has_positive_dir:
            reasons.append(f"does not affirmatively state expected direction '{exp_dir}'")

    reasons = list(dict.fromkeys(reasons))
    verdict = "correct" if not reasons else ("abstain_review" if abstain_review else "incorrect")
    return {
        "correct": not reasons,
        "verdict": verdict,
        "reasons": reasons,
        "status_classification": status_cls,
    }


def _load_qa_spec(qa_path: Path) -> tuple[list[dict], dict, str]:
    raw_bytes = qa_path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    doc = yaml.safe_load(raw_bytes.decode("utf-8"))
    if isinstance(doc, dict) and "questions" in doc:
        meta = {k: v for k, v in doc.items() if k != "questions"}
        return list(doc["questions"]), meta, sha
    return list(doc), {"schema_version": "1.0", "snapshot": "legacy"}, sha


def run_qa(
    model: str = "claude-sonnet-5-5",
    timeout: int = 300,
    *,
    structured: bool = True,
    qa_path: Path | None = None,
) -> dict:
    """Run known-answer QA with `claude -p`. Defaults to structured v2 (`evals/qa_v2.yaml`) for new runs;
    pass `structured=False` to reproduce the legacy frozen regex benchmark (`evals/qa.yaml`)."""
    spec_file = qa_path if qa_path is not None else (EVALS / ("qa_v2.yaml" if structured and (EVALS / "qa_v2.yaml").is_file() else "qa.yaml"))
    questions, meta, sha = _load_qa_spec(spec_file)
    claude = find_claude()
    allowed = "mcp__omics-mcp,mcp__kg-mcp,mcp__external-mcp"
    results = []
    for item in questions:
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
        if structured:
            g = grade_answer_structured(answer, item) if not error else {"correct": False, "verdict": "incorrect", "reasons": [error], "status_classification": "error"}
            results.append({"id": item["id"], "question": item["question"], "expected": item["expected"],
                            "answer": answer[:500], "correct": g["correct"], "verdict": g["verdict"],
                            "reasons": g["reasons"], "status_classification": g["status_classification"], "error": error})
        else:
            correct = bool(not error and re.search(item["pattern"], answer, re.I))
            results.append({"id": item["id"], "question": item["question"], "expected": item["expected"],
                            "answer": answer[:500], "correct": correct, "error": error})
    return {
        "model": model,
        "grader_version": "structured_v2" if structured else "legacy_regex_v1",
        "qa_spec": str(spec_file.relative_to(ROOT)).replace("\\", "/") if spec_file.is_relative_to(ROOT) else str(spec_file),
        "qa_spec_sha256": sha,
        "snapshot": meta.get("snapshot"),
        "correct": sum(r["correct"] for r in results),
        "abstained": sum(1 for r in results if r.get("verdict") == "abstain_review"),
        "total": len(results),
        "results": results,
    }


def grade_answers(
    path: Path,
    model: str,
    *,
    structured: bool = False,
    qa_path: Path | None = None,
) -> dict:
    """Grade a saved answers file ([{"id", "answer"}]). Defaults to legacy regex (`structured=False`) so
    historical archived `evals/qa_answers.json` re-grading remains untouched; use `structured=True` or
    `grade_answers_v2()` for the structured v2 benchmark."""
    if structured:
        return grade_answers_v2(path, model, qa_path=qa_path)
    spec_file = qa_path if qa_path is not None else (EVALS / "qa.yaml")
    questions, meta, sha = _load_qa_spec(spec_file)
    qa_map = {q["id"]: q for q in questions}
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    items = raw["results"] if isinstance(raw, dict) and "results" in raw else raw
    answers = {a["id"]: a["answer"] for a in items}
    results = []
    for qid, item in qa_map.items():
        ans = answers.get(qid, "")
        results.append({"id": qid, "question": item["question"], "expected": item["expected"], "answer": ans[:500],
                        "correct": bool(re.search(item["pattern"], ans, re.I)), "error": None if ans else "no answer"})
    return {"model": model, "grader_version": "legacy_regex_v1", "qa_spec_sha256": sha,
            "correct": sum(r["correct"] for r in results), "total": len(results), "results": results}


def grade_answers_v2(path: Path, model: str, qa_path: Path | None = None) -> dict:
    """Grade a saved answers file against the versioned structured QA v2 benchmark (`evals/qa_v2.yaml`)."""
    spec_file = qa_path if qa_path is not None else (EVALS / "qa_v2.yaml")
    questions, meta, sha = _load_qa_spec(spec_file)
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    items = raw["results"] if isinstance(raw, dict) and "results" in raw else raw
    answers = {a["id"]: a.get("answer", "") for a in items}
    results = []
    for item in questions:
        qid = item["id"]
        ans = answers.get(qid, "")
        g = grade_answer_structured(ans, item)
        results.append({
            "id": qid,
            "question": item["question"],
            "expected": item["expected"],
            "answer": ans[:500],
            "correct": g["correct"],
            "verdict": g["verdict"],
            "reasons": g["reasons"],
            "status_classification": g["status_classification"],
            "error": None if ans else "no answer",
        })
    return {
        "model": model,
        "grader_version": "structured_v2",
        "qa_spec": str(spec_file.relative_to(ROOT)).replace("\\", "/") if spec_file.is_relative_to(ROOT) else str(spec_file),
        "qa_spec_sha256": sha,
        "snapshot": meta.get("snapshot"),
        "provenance": meta.get("provenance"),
        "correct": sum(r["correct"] for r in results),
        "abstained": sum(1 for r in results if r["verdict"] == "abstain_review"),
        "total": len(results),
        "results": results,
    }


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


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Run or grade known-answer QA (structured v2 by default; --legacy for frozen v1).")
    ap.add_argument("--legacy", action="store_true", help="use frozen legacy regex benchmark (evals/qa.yaml)")
    ap.add_argument("--answers", type=Path, default=None, help="grade a saved answers JSON without calling claude")
    ap.add_argument("--model", default="claude-sonnet-5-5")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    structured = not args.legacy
    if args.answers:
        r = grade_answers_v2(args.answers, args.model) if structured else grade_answers(args.answers, args.model)
    else:
        r = run_qa(model=args.model, structured=structured)
    out_path = args.out if args.out is not None else (EVALS / ("qa_v2_answers.json" if structured else "qa_answers_legacy_rerun.json"))
    out_path.write_text(json.dumps(r, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"{r['grader_version']}: {r['correct']} / {r['total']} -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
