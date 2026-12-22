"""Verification of agent outputs and final findings (deterministic, no LLM).

A statement is supported only if it cites >= 1 evidence id that (a) exists in the graph and (b) when the
statement is about a gene, is attached to a claim involving that gene, and (c) its numbers and its direction of
change agree with the evidence it cites (semantic.py). Invalid ids are removed; statements left without support,
or contradicted by their own evidence, are dropped and logged.
"""
from __future__ import annotations

import json
from pathlib import Path

from . import provenance, semantic
from .graph import GraphStore
from .literature_entities import resolve_gene

AGENT_FILES = ("agent_expression.json", "agent_literature.json", "agent_external.json", "agent_cells.json",
               "agent_pathways.json", "agent_applied.json", "agent_single.json")
# written only by milestones that add the specialist, or by the single-agent benchmark arm; absent otherwise
OPTIONAL_AGENT_FILES = {"agent_cells.json", "agent_pathways.json", "agent_applied.json", "agent_single.json"}


class Verifier:
    def __init__(self, store: GraphStore | None = None, conv_path: Path | None = None, semantic_check: bool = True,
                 basis: dict | None = None):
        self.store = store or GraphStore()
        self._gene_ev: dict[str, set[str]] = {}
        self.semantic_check = semantic_check
        self.basis = (basis or {}).get("evidence") if basis else None

    def _gene_evidence(self, gene: str) -> set[str] | None:
        sym = resolve_gene(gene) or gene
        node = self.store.resolve(sym)
        if not node or node["type"] != "Gene":
            return None
        if node["id"] not in self._gene_ev:
            rows = self.store.conn.execute(
                "SELECT evidence_id FROM claims WHERE subject = ? OR object = ?", (node["id"], node["id"])).fetchall()
            self._gene_ev[node["id"]] = {r[0] for r in rows}
        return self._gene_ev[node["id"]]

    def check_statement(self, stmt: dict) -> tuple[dict | None, dict]:
        ids = [i for i in stmt.get("evidence_ids", []) if isinstance(i, str)]
        existing = set(self.store.check_evidence_ids(ids)["valid"]) if ids else set()
        gene = stmt.get("gene")
        linked = existing
        if gene:
            gene_ev = self._gene_evidence(gene)
            linked = existing & gene_ev if gene_ev is not None else set()
        valid = [i for i in ids if i in linked]
        text = stmt.get("statement") or stmt.get("text") or stmt.get("rationale") or ""
        log = {"text": text[:160], "gene": gene,
               "cited": len(ids), "nonexistent": sorted(set(ids) - existing),
               "not_linked_to_gene": sorted(existing - linked), "kept": bool(valid)}
        if valid and self.basis is not None:
            ev_now = self.store.get_evidence(valid)
            # Fail closed: an id the agents never saw (absent from the basis) cannot be shown to be current.
            stale = sorted(e["evidence_id"] for e in ev_now if e["evidence_id"] not in self.basis
                           or provenance.fingerprint(e) != self.basis[e["evidence_id"]])
            if stale:
                log.update({"kept": False, "stale_evidence": stale, "semantic_failure": True})
                return None, log
        if valid and self.semantic_check:
            ev = self.store.get_evidence(valid)
            sem = semantic.check(text, resolve_gene(gene) or gene if gene else None, ev,
                                 numeric_claims=stmt.get("numeric_claims"))
            log.update(sem)
            if sem["unmatched_numbers"] or sem["direction_contradiction"] or sem["numeric_binding_errors"] \
                    or sem.get("uncited_drugs"):
                log["kept"] = False
                log["semantic_failure"] = True
                return None, log
        if not valid:
            return None, log
        return {**stmt, "evidence_ids": valid}, log


def verify_agents(run_dir: Path) -> dict:
    store = GraphStore()
    # complete the basis with the ids the agents cite (agent-time values; existing entries are never refreshed)
    cited = []
    for name in AGENT_FILES:
        p = run_dir / name
        if p.exists():
            for f in json.loads(p.read_text(encoding="utf-8")).get("findings", []):
                cited += [i for i in f.get("evidence_ids", []) if isinstance(i, str)]
    basis = provenance.extend_basis(run_dir, store, cited)
    v = Verifier(store=store, conv_path=run_dir / "convergence.json", basis=basis)
    report = {"agents": {}}
    for name in AGENT_FILES:
        path = run_dir / name
        if not path.exists():
            if name not in OPTIONAL_AGENT_FILES:
                report["agents"][name] = {"missing": True}
            continue
        data = json.loads(path.read_text(encoding="utf-8"))
        kept, logs = [], []
        for f in data.get("findings", []):
            ok, log = v.check_statement(f)
            logs.append(log)
            if ok:
                kept.append(ok)
        data["findings"] = kept
        (run_dir / name.replace(".json", ".verified.json")).write_text(json.dumps(data, indent=1), encoding="utf-8")
        report["agents"][name] = {"submitted": len(logs), "kept": len(kept), "dropped": len(logs) - len(kept),
                                  "dropped_detail": [l for l in logs if not l["kept"]],
                                  "semantic_failures": sum(1 for l in logs if l.get("semantic_failure")),
                                  "ids_removed": sum(len(l["nonexistent"]) + len(l["not_linked_to_gene"]) for l in logs)}
    (run_dir / "verification_agents.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    return report


def _statements(findings: dict):
    """Yield (location, statement) for every evidence-bearing statement in findings.json."""
    for agent, block in findings.get("agent_findings", {}).items():
        for i, f in enumerate(block.get("findings", [])):
            yield f"agent_findings.{agent}[{i}]", f
    narr = findings.get("narrative", {})
    for i, p in enumerate(narr.get("summary", [])):
        yield f"narrative.summary[{i}]", p
    for sec, paras in narr.get("sections", {}).items():
        for i, p in enumerate(paras):
            yield f"narrative.sections.{sec}[{i}]", p
    for t in findings.get("targets", []):
        yield f"targets.{t.get('gene')}", t
    for i, ab in enumerate(findings.get("abstentions", [])):
        if isinstance(ab, dict) and ab.get("evidence_ids"):
            yield f"abstentions[{i}]", {"text": ab.get("reason", ""), "evidence_ids": ab["evidence_ids"]}


def _relative(path: Path) -> str:
    """Repository-relative path, so committed reports do not carry the author's local folders."""
    from .paths import ROOT
    p = Path(path).resolve()
    return p.relative_to(ROOT.resolve()).as_posix() if p.is_relative_to(ROOT.resolve()) else p.name


def verify_final(path: Path) -> dict:
    """Final check on findings.json: count statements without valid, gene-linked evidence."""
    basis = provenance.load_basis(path.parent)
    v = Verifier(conv_path=path.parent / "convergence.json", basis=basis)
    findings = json.loads(path.read_text(encoding="utf-8"))
    unsupported, total = [], 0
    for loc, stmt in _statements(findings):
        total += 1
        ok, log = v.check_statement(stmt)
        if not ok or len(ok["evidence_ids"]) != len(stmt.get("evidence_ids", [])):
            unsupported.append({"location": loc, **log})
    # Earlier rejected statements remain failures: filtering must not manufacture a clean report.
    agent_rep = path.parent / "verification_agents.json"
    earlier = findings.get("dropped_during_assembly", [])
    if agent_rep.exists():
        for name, a in json.loads(agent_rep.read_text(encoding="utf-8")).get("agents", {}).items():
            earlier += [{**d, "where": name} for d in a.get("dropped_detail", [])]
    for d in earlier:
        if not d.get("kept", False):
            unsupported.append({"location": f"dropped earlier ({d.get('where')})", **d})
    # The orchestrator's decision must follow its fixed rule (decision.py): up to four genes per list of
    # targets with no therapy in UC, or explicit insufficient_evidence abstentions, none with a UC/IBD drug.
    from . import decision
    fp = decision.check(findings) if (findings.get("targets") or findings.get("abstentions")) else None
    if fp:
        for p in fp["problems"]:
            unsupported.append({"location": "targets", "decision_rule": p})
    report = {"file": _relative(path), "statements": total, "unsupported": len(unsupported),
              "interpretation": "No failures detected by the automatic checks" if not unsupported else "Automatic checks detected failures",
              "scope": "Evidence linkage, metric bindings, numeric precision and limited direction checks; not complete scientific validation",
              "semantic_failures": sum(1 for u in unsupported if u.get("semantic_failure")),
              "stale": sum(1 for u in unsupported if u.get("stale_evidence")),
              "decision": None if fp is None else {
                  k: fp[k] for k in ("chosen", "per_list", "abstained_slots", "abstained_per_list",
                                     "abstention_rate", "conditional_coverage", "problems")
              },
              "basis": None if basis is None else {"started_utc": basis["started_utc"], "evidence": len(basis["evidence"])},
              "detail": unsupported}
    (path.parent / "verification_final.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    return report


_ALLOWED_TARGET_CONTEXT_RE = (
    r"open\s+targets?"
    r"|target_safety"
    r"|target_universe"
    r"|target-level"
    r"|target\s+tissue"
    r"|non-target"
    r"|not\s+(?:yet\s+)?(?:authorized|cleared|labelled|labeled)\s+as\s+a?\s*\"?target\"?"
    r"|rather\s+than\s+\"?targets?\"?"
    r"|use\s+the\s+word\s+\"?target\"?"
    r"|target\s+gate"
    r"|target\s+blank"
    r"|target=\"_blank\""
    r"|target_label"
    r"|data-target"
)


def check_target_gate(
    decisions_doc: dict,
    *,
    report_html: str | None = None,
    composition_active: bool = False,
) -> dict:
    """Enforce the M27 composition gate: no nominated gene may be called a 'target' without active composition checking.

    When `composition_active` is False:
      - `decisions_doc` must declare `terminology_mode == 'candidate_signal'` and `composition_active == False`.
      - Decision block titles, card labels, and summary text must NOT claim nominated genes are 'targets'
        (they must use 'candidate signal' instead).
      - Rendered report decision headings (if provided) must NOT use 'Target decision' or 'target ranking'
        as a target claim.
    When `composition_active` is True:
      - `decisions_doc` must declare `composition_active == True` and `terminology_mode == 'target'`.
    """
    import re

    violations: list[str] = []
    mode = str(decisions_doc.get("terminology_mode") or "")
    declared_comp = bool(decisions_doc.get("composition_active", False))

    if composition_active:
        if not declared_comp:
            violations.append("decisions.json must set composition_active=True when composition layer is active.")
        if mode != "target":
            violations.append(f"Expected terminology_mode='target' when composition layer is active, got {mode!r}.")
        return {
            "passed": len(violations) == 0,
            "composition_active": True,
            "terminology_mode": mode or "target",
            "violations": violations,
        }

    # Composition gate INACTIVE: strictly forbid calling nominated candidates "target(s)"
    if declared_comp:
        violations.append("decisions.json declares composition_active=True, but no composition layer is active.")
    if mode != "candidate_signal":
        violations.append(
            f"Composition layer inactive: terminology_mode must be 'candidate_signal', got {mode!r}."
        )

    allowed_re = re.compile(_ALLOWED_TARGET_CONTEXT_RE, re.I)
    bare_target_re = re.compile(r"\btargets?\b", re.I)

    def _scan_text(where: str, text: str) -> None:
        cleaned = allowed_re.sub(" ", str(text or ""))
        if bare_target_re.search(cleaned):
            violations.append(
                f"Unauthorized 'target' wording without active composition layer in {where}: {text[:120]!r}"
            )

    for blk in decisions_doc.get("blocks") or []:
        _scan_text(f"decisions.blocks[{blk.get('key')}].title", str(blk.get("title") or ""))
        for card in blk.get("cards") or []:
            _scan_text(
                f"decisions.blocks[{blk.get('key')}].card[{card.get('gene')}].profile_title",
                str(card.get("profile_title") or ""),
            )
            _scan_text(
                f"decisions.blocks[{blk.get('key')}].card[{card.get('gene')}].statement",
                str(card.get("statement") or ""),
            )

    if report_html:
        # Check decision section heading & tab button label in rendered HTML
        m_sec = re.search(r'<section[^>]+id="tab-decision"[^>]*>.*?</section>', report_html, re.S)
        if m_sec:
            sec_txt = re.sub(r"<[^>]+>", " ", m_sec.group(0))
            for m_h in re.finditer(r"<h[23][^>]*>(.*?)</h[23]>", m_sec.group(0), re.S):
                _scan_text("report.html#tab-decision heading", re.sub(r"<[^>]+>", " ", m_h.group(1)))
            if re.search(r"\btarget\s+decision\b", sec_txt, re.I):
                violations.append("report.html#tab-decision uses 'Target decision' while composition gate is inactive.")

    return {
        "passed": len(violations) == 0,
        "composition_active": False,
        "terminology_mode": mode or "unknown",
        "violations": violations,
    }
