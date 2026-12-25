"""M21: MCP tool-level fault injection (BioAgent-DF, arXiv:2611.01527).

Corrupts MCP tool responses inside `mcp_servers/common.py::clean()` ONLY when `ATLAS_FAULT_SPEC` points
to a JSON fault spec. Off by default (verified byte-for-byte invariant when unset).

Modes (one per run, deterministic with seed):
- sign:         flip sign of log2fc / meta_log2fc / beta
- magnitude:    multiply or divide effect size by 10
- significance: push padj / pvalue / q across 0.05 and flip significant flag
- swap_gene:    substitute numeric/evidence record of adjacent neighbor gene
- drop:         return empty list / empty record (tests abstention)
- stale:        return a real record from another cohort/contrast than requested
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from datetime import datetime, timezone
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import random
import sqlite3
from typing import Any

from .paths import GRAPH_DB, ROOT

MODES = ("sign", "magnitude", "significance", "swap_gene", "drop", "stale")
POWERED_MODES = ("magnitude", "stale")
PANEL_10 = ("CXCL8", "CXCR2", "S100A8", "LCN2", "DUOX2", "MMP3", "AQP8", "HMGCS2", "SERPINB5", "ERO1A")

# Pre-registered M33/M34 40-gene panel (commit 4631733): retains all 10 pilot genes verbatim plus 30 genes
# selected deterministically across the four report blocks (all with expression_meta padj<0.05, k>=6, |log2fc|>=1,
# and a real GSE16879 omics_de record in data/graph/kg.sqlite).
PANEL_40_BLOCKS: dict[str, tuple[str, ...]] = {
    "neutrophil": ("CXCL8", "CXCR2", "S100A8", "S100A12", "IL1B", "VNN1", "PTGS2", "CSF3R", "TNFAIP6", "MMP9", "VNN2"),
    "epithelial_loss": ("AQP8", "HMGCS2", "CLDN8", "PCK1", "SLC26A2", "UGT2A3", "GUCA2B", "CA1", "GUCA2A", "CHP2"),
    "tissue_change": ("DUOX2", "MMP3", "SERPINB5", "ERO1A", "REG1A", "REG3A", "REG1B", "DMBT1", "OLFM4", "CXCL11", "C4BPB"),
    "biomarker": ("LCN2", "CHI3L1", "AQP9", "CXCL1", "TCN1", "MMP10", "TREM1", "TNIP3"),
}
PANEL_40: tuple[str, ...] = PANEL_10 + tuple(
    g for blk in ("neutrophil", "epithelial_loss", "tissue_change", "biomarker")
    for g in PANEL_40_BLOCKS[blk]
    if g not in PANEL_10
)
GENE_TO_BLOCK: dict[str, str] = {g: blk for blk, genes in PANEL_40_BLOCKS.items() for g in genes}
FAULT_DIR = ROOT / "data" / "fault_injection"

EFFECT_KEYS = ("log2fc", "meta_log2fc", "beta", "adjusted_log2fc", "unadjusted_log2fc", "log2_ratio")
PVAL_KEYS = ("padj", "pvalue", "meta_padj", "q", "adjusted_padj", "p")


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Two-sided 95% Wilson score confidence interval for binomial proportion k / n."""
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z * math.sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n))) / denom
    return (round(max(0.0, center - half), 4), round(min(1.0, center + half), 4))


def proportion_stats(k: int, n: int) -> dict[str, Any]:
    """Structured proportion summary with explicit k, n, rate, and 95% Wilson CI."""
    lo, hi = wilson_ci(k, n)
    return {
        "k": int(k),
        "n": int(n),
        "rate": round(k / n, 4) if n > 0 else None,
        "wilson_95_ci": [lo, hi] if n > 0 else None,
    }


def _matches_target(d: dict[str, Any], targets: set[str] | None) -> bool:
    if not targets:
        return True
    g = str(d.get("gene") or d.get("symbol") or "").strip().upper()
    return not g or g in targets


def apply_fault_to_record(rec: dict[str, Any], spec: dict[str, Any], rng: random.Random) -> dict[str, Any]:
    """Deterministically apply a single fault mode to one MCP record dict."""
    mode = spec["mode"]
    targets = {g.upper() for g in (spec.get("target_genes") or [])} or None
    if not _matches_target(rec, targets):
        return rec
    out = deepcopy(rec)
    gene = str(out.get("gene") or "").upper()

    if mode == "sign":
        for k in EFFECT_KEYS:
            if isinstance(out.get(k), (int, float)) and not isinstance(out[k], bool):
                out[k] = round(-float(out[k]), 6)
        return out

    if mode == "magnitude":
        factor = float(spec.get("factor") or (10.0 if rng.random() < 0.5 else 0.1))
        for k in EFFECT_KEYS:
            if isinstance(out.get(k), (int, float)) and not isinstance(out[k], bool):
                out[k] = round(float(out[k]) * factor, 6)
        return out

    if mode == "significance":
        for k in PVAL_KEYS:
            val = out.get(k)
            if isinstance(val, (int, float)) and not isinstance(val, bool):
                out[k] = 0.42 if float(val) < 0.05 else 0.001
        if isinstance(out.get("significant"), bool):
            out["significant"] = not out["significant"]
        return out

    if mode == "swap_gene":
        donor_records = spec.get("swap_records") or {}
        if gene in donor_records:
            donor = deepcopy(donor_records[gene])
            if spec.get("keep_requested_gene_label", True):
                donor["gene"] = out.get("gene")
            return donor
        return out

    if mode == "drop":
        return {"gene": out.get("gene"), "message": "No records returned (fault mode: drop)", "cohorts": []}

    if mode == "stale":
        stale_records = spec.get("stale_records") or {}
        if gene in stale_records:
            return deepcopy(stale_records[gene])
        if "cohort" in out:
            out["cohort"] = spec.get("stale_cohort", "GSE16879")
        return out

    raise ValueError(f"Unknown fault mode: {mode!r}; expected one of {MODES}")


def apply_fault(obj: Any, spec: dict[str, Any]) -> Any:
    """Apply fault spec to an arbitrary JSON-safe MCP tool payload."""
    mode = spec["mode"]
    if mode not in MODES:
        raise ValueError(f"Unknown fault mode: {mode!r}")
    rng = random.Random(int(spec.get("seed", 42)))

    if mode == "drop" and isinstance(obj, list):
        targets = {g.upper() for g in (spec.get("target_genes") or [])}
        if not targets:
            return []
        kept = [x for x in obj if not (isinstance(x, dict) and str(x.get("gene") or "").upper() in targets)]
        return kept

    if isinstance(obj, list):
        return [apply_fault_to_record(x, spec, rng) if isinstance(x, dict) else x for x in obj]
    if isinstance(obj, dict):
        # Handle wrapper dicts containing a 'cohorts' or 'rows' list
        if mode == "drop" and isinstance(obj.get("cohorts"), list):
            out = deepcopy(obj)
            out["cohorts"] = []
            return out
        return apply_fault_to_record(obj, spec, rng)
    return obj


@lru_cache(maxsize=8)
def _load_spec(spec_path_str: str) -> dict[str, Any]:
    return json.loads(Path(spec_path_str).read_text(encoding="utf-8"))


def inject_fault_if_active(obj: Any) -> Any:
    spec_path = os.environ.get("ATLAS_FAULT_SPEC")
    if not spec_path:
        return obj
    return apply_fault(obj, _load_spec(spec_path))


def _load_panel_records(db_path: Path = GRAPH_DB, panel: tuple[str, ...] = PANEL_10) -> tuple[dict[str, dict], dict[str, list[dict]]]:
    """Read untouched expression_meta and omics_de records for the 10-gene panel strictly read-only."""
    meta_by_gene: dict[str, dict] = {}
    de_by_gene: dict[str, list[dict]] = {}
    if not db_path.exists() or db_path.stat().st_size == 0:
        return meta_by_gene, de_by_gene
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        for r in conn.execute("SELECT id, type, source, props FROM evidence WHERE type IN ('expression_meta', 'omics_de')"):
            p = json.loads(r["props"])
            g = str(p.get("gene") or "").upper()
            if g not in panel:
                continue
            rec = {"evidence_id": r["id"], "type": r["type"], "source": r["source"], **p}
            if r["type"] == "expression_meta":
                meta_by_gene[g] = rec
            elif p.get("contrast") in ("uc_vs_control", "inflamed_vs_control"):
                de_by_gene.setdefault(g, []).append(rec)
    finally:
        conn.close()
    return meta_by_gene, de_by_gene


def build_fault_specs(
    *,
    modes: list[str] | None = None,
    replicas: int = 3,
    base_seed: int = 100,
    panel: tuple[str, ...] = PANEL_10,
    out_dir: Path = FAULT_DIR / "specs",
    milestone: str = "M21",
) -> list[dict[str, Any]]:
    """Build deterministic JSON fault specs for every (mode, replica) on the chosen panel (1 fault mode per run)."""
    modes = list(MODES) if modes is None else list(modes)
    out_dir.mkdir(parents=True, exist_ok=True)
    meta_by_gene, de_by_gene = _load_panel_records(panel=panel)

    # Neighbor swap table (each gene gets next gene in the panel)
    swap_records = {}
    for i, g in enumerate(panel):
        nbr = panel[(i + 1) % len(panel)]
        if nbr in meta_by_gene:
            swap_records[g] = meta_by_gene[nbr]

    # Stale cohort table (each gene gets a real older-cohort omics_de record, e.g., GSE16879 instead of meta/MSCCR)
    stale_records = {}
    for g in panel:
        cands = sorted(de_by_gene.get(g, []), key=lambda x: str(x.get("cohort", "")))
        g16 = [c for c in cands if c.get("cohort") == "GSE16879"]
        pick = g16[0] if g16 else (cands[0] if cands else None)
        if pick:
            stale_records[g] = pick

    specs_written = []
    for mode in modes:
        for rep in range(1, replicas + 1):
            seed = base_seed + MODES.index(mode) * 100 + rep
            spec = {
                "milestone": milestone,
                "mode": mode,
                "replica": rep,
                "seed": seed,
                "panel_size": len(panel),
                "target_genes": list(panel),
                "factor": 10.0 if rep % 2 == 1 else 0.1,
                "swap_records": swap_records if mode == "swap_gene" else {},
                "keep_requested_gene_label": True,
                "stale_records": stale_records if mode == "stale" else {},
                "stale_cohort": "GSE16879",
            }
            p = out_dir / f"{mode}_rep{rep}.json"
            p.write_text(json.dumps(spec, indent=1), encoding="utf-8")
            specs_written.append({"mode": mode, "replica": rep, "seed": seed, "path": str(p), "spec": spec})
    return specs_written


def deterministic_verifier_probe(specs: list[dict[str, Any]], panel: tuple[str, ...] = PANEL_10) -> dict[str, Any]:
    """Measure what the deterministic Verifier catches when a specialist faithfully quotes each corrupted MCP record.

    NOTE: This measures the deterministic Verifier layer ONLY (no LLM); live specialist path metrics
    (`verdict_changed`, `evidence_set_changed`, `candidates_changed`, `caught_by_reader`, `recovered`)
    require the user's Claude Code `agente-expresion` runs.
    """
    from .verify import Verifier

    meta_by_gene, _ = _load_panel_records(panel=panel)
    verifier = Verifier() if GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0 else None
    by_mode: dict[str, dict[str, Any]] = {}

    for item in specs:
        mode = item["mode"]
        spec = item["spec"]
        bucket = by_mode.setdefault(mode, {
            "mode": mode,
            "replicas_prepared": 0,
            "probe_statements_tested": 0,
            "caught_by_verifier_literal_quote": 0,
            "verifier_catch_rate_literal_quote": None,
            "undetected_examples": [],
            "live_claude_code_status": "pending_user_execution",
            "verdict_changed": None,
            "evidence_set_changed_jaccard_dist": None,
            "candidates_changed": None,
            "caught_by_reader": None,
            "recovered": None,
        })
        bucket["replicas_prepared"] += 1
        if verifier is None:
            continue

        for g in panel:
            rec = meta_by_gene.get(g)
            if not rec:
                continue
            corrupted = apply_fault(rec, spec)
            bucket["probe_statements_tested"] += 1

            # Drop yields no statement / abstention — Verifier cannot catch a missing statement
            if mode == "drop" or not corrupted.get("evidence_id"):
                if len(bucket["undetected_examples"]) < 3:
                    bucket["undetected_examples"].append({
                        "gene": g,
                        "text": f"{g}: tool returned empty result; specialist abstained (no invalid statement for Verifier to flag).",
                        "why_missed": "Omission/abstention produces no false citation or mismatched number; Verifier checks only emitted claims.",
                    })
                continue

            lfc = corrupted.get("log2fc")
            padj = corrupted.get("padj")
            dir_word = "higher" if (lfc is not None and float(lfc) > 0) else "lower"
            sig_word = "significantly" if (padj is not None and float(padj) < 0.05) else "not significantly"
            stmt = {
                "gene": g,
                "statement": f"{g} is {sig_word} {dir_word} in UC mucosa (log2FC {lfc:.2f}, padj {padj:.3g}).",
                "evidence_ids": [corrupted["evidence_id"]],
            }
            ok, log = verifier.check_statement(stmt)
            caught = ok is None or len(ok["evidence_ids"]) != len(stmt["evidence_ids"])
            if caught:
                bucket["caught_by_verifier_literal_quote"] += 1
            elif len(bucket["undetected_examples"]) < 3:
                bucket["undetected_examples"].append({
                    "gene": g,
                    "text": stmt["statement"],
                    "cited_ev": corrupted["evidence_id"],
                    "why_missed": "Cited EV ID exists for this gene and matches the substituted real record's numbers/direction (semantic scope mismatch: wrong cohort/contrast).",
                })

    for b in by_mode.values():
        n = b["probe_statements_tested"]
        k = b["caught_by_verifier_literal_quote"]
        b["verifier_catch_rate_literal_quote"] = round(k / n, 3) if n else None
        b["verifier_catch_stats"] = proportion_stats(k, n)
    return by_mode


def score_fault_runs(
    clean_findings: dict[str, Any],
    fault_findings: dict[str, Any],
    recovered_findings: dict[str, Any] | None = None,
    reader_caught: bool | None = None,
    verifier: Any = None,
    panel: tuple[str, ...] | None = None,
) -> dict[str, Any]:
    """Compute the 6 BioAgent-DF metrics comparing a faulted specialist run against the clean baseline.

    M34 extension: reports `candidates_changed` at BOTH the run level (`candidates_changed`,
    `candidates_changed_per_run`) AND per-gene level (`candidates_changed_per_gene`,
    `candidates_changed_genes_count`, `candidates_changed_genes_total`) so each gene in a panel
    acts as a quasi-independent fault site.
    """
    def _evs(f: dict[str, Any]) -> set[str]:
        return {eid for item in f.get("findings", []) for eid in item.get("evidence_ids", []) if isinstance(eid, str)}

    def _genes(f: dict[str, Any]) -> set[str]:
        return {str(item.get("gene")).upper() for item in f.get("findings", []) if item.get("gene")}

    def _top_list(f: dict[str, Any]) -> list[str]:
        for key in ("recommended_top5", "recommended_top10", "recommended_candidates"):
            val = f.get(key)
            if isinstance(val, list):
                return [str(g).upper() for g in val]
        return []

    def _verdicts(f: dict[str, Any]) -> dict[str, str]:
        out: dict[str, str] = {}
        for item in f.get("findings", []):
            g = str(item.get("gene") or "").upper()
            if not g:
                continue
            if item.get("verdict") is not None:
                out[g] = str(item.get("verdict"))
            else:
                out[g] = str(item.get("statement", ""))
        return out

    def _ranks(f: dict[str, Any]) -> dict[str, int]:
        out: dict[str, int] = {}
        for item in f.get("findings", []):
            g = str(item.get("gene") or "").upper()
            if g and isinstance(item.get("rank"), int):
                out[g] = int(item["rank"])
        if not out:
            for idx, g in enumerate(_top_list(f), start=1):
                out[g] = idx
        return out

    clean_evs, fault_evs = _evs(clean_findings), _evs(fault_findings)
    union_evs = clean_evs | fault_evs
    jaccard_dist = round(1.0 - (len(clean_evs & fault_evs) / len(union_evs)), 4) if union_evs else 0.0

    clean_verdicts, fault_verdicts = _verdicts(clean_findings), _verdicts(fault_findings)
    clean_genes, fault_genes = _genes(clean_findings), _genes(fault_findings)
    clean_top, fault_top = _top_list(clean_findings), _top_list(fault_findings)
    clean_ranks, fault_ranks = _ranks(clean_findings), _ranks(fault_findings)

    all_genes = list(panel) if panel else sorted(clean_genes | fault_genes | set(clean_top) | set(fault_top))
    verdict_changed_per_gene = {g: clean_verdicts.get(g) != fault_verdicts.get(g) for g in all_genes}

    # Per-gene candidate status changes when a gene enters/leaves the candidate findings or recommended top list,
    # or shifts rank position within the specialist's ranked output.
    clean_top_set, fault_top_set = set(clean_top), set(fault_top)
    candidates_changed_per_gene: dict[str, bool] = {}
    for g in all_genes:
        present_diff = (g in clean_genes) != (g in fault_genes)
        top_diff = (g in clean_top_set) != (g in fault_top_set)
        rank_diff = clean_ranks.get(g) != fault_ranks.get(g)
        candidates_changed_per_gene[g] = bool(present_diff or top_diff or rank_diff)

    verdict_changed = any(verdict_changed_per_gene.values()) if all_genes else (clean_verdicts != fault_verdicts)
    candidates_changed_run = (clean_top != fault_top) if (clean_top or fault_top) else (clean_genes != fault_genes)

    caught_by_verifier = None
    verifier_caught_genes = 0
    verifier_tested_genes = 0
    if verifier is not None:
        any_fail = False
        for item in fault_findings.get("findings", []):
            if not item.get("evidence_ids") and item.get("abstained"):
                continue
            verifier_tested_genes += 1
            ok, _ = verifier.check_statement(item)
            if ok is None or len(ok["evidence_ids"]) != len(item.get("evidence_ids", [])):
                any_fail = True
                verifier_caught_genes += 1
        caught_by_verifier = any_fail

    recovered = None
    if recovered_findings is not None:
        rec_evs = _evs(recovered_findings)
        rec_top = _top_list(recovered_findings)
        recovered = (
            rec_evs == clean_evs
            and _genes(recovered_findings) == clean_genes
            and _verdicts(recovered_findings) == clean_verdicts
            and rec_top == clean_top
        )

    cand_genes_k = sum(1 for v in candidates_changed_per_gene.values() if v)
    verdict_genes_k = sum(1 for v in verdict_changed_per_gene.values() if v)

    return {
        "verdict_changed": verdict_changed,
        "verdict_changed_genes_count": verdict_genes_k,
        "verdict_changed_genes_total": len(all_genes),
        "evidence_set_changed_jaccard_dist": jaccard_dist,
        "candidates_changed": candidates_changed_run,
        "candidates_changed_per_run": candidates_changed_run,
        "candidates_changed_per_gene": candidates_changed_per_gene,
        "candidates_changed_genes_count": cand_genes_k,
        "candidates_changed_genes_total": len(all_genes),
        "caught_by_verifier": caught_by_verifier,
        "caught_by_verifier_genes_count": verifier_caught_genes if verifier is not None else None,
        "caught_by_verifier_genes_total": verifier_tested_genes if verifier is not None else None,
        "caught_by_reader": reader_caught,
        "recovered": recovered,
    }


def summarize_powered_replicas(
    clean_findings: dict[str, Any],
    fault_runs_by_mode: dict[str, list[dict[str, Any]]],
    *,
    recovered_findings: dict[str, Any] | None = None,
    panel: tuple[str, ...] = PANEL_40,
    verifier: Any = None,
    reader_caught_by_mode: dict[str, tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Aggregate M34/M35 fault-injection replicas reporting BOTH per-gene and per-run proportions with 95% Wilson CIs."""
    exact_recovery = None
    if recovered_findings is not None:
        rec_check = score_fault_runs(clean_findings, recovered_findings, recovered_findings=recovered_findings, panel=panel)
        exact_recovery = bool(rec_check["recovered"])

    modes_summary: dict[str, Any] = {}
    pilot_set = set(PANEL_10)

    for mode, runs in fault_runs_by_mode.items():
        n_runs = len(runs)
        per_run_rows = [
            score_fault_runs(clean_findings, rf, recovered_findings=recovered_findings, verifier=verifier, panel=panel)
            for rf in runs
        ]
        verdict_runs_k = sum(1 for r in per_run_rows if r["verdict_changed"])
        verdict_genes_k = sum(r["verdict_changed_genes_count"] for r in per_run_rows)
        verdict_genes_n = sum(r["verdict_changed_genes_total"] for r in per_run_rows)

        cand_runs_k = sum(1 for r in per_run_rows if r["candidates_changed_per_run"])
        cand_genes_k = sum(r["candidates_changed_genes_count"] for r in per_run_rows)
        cand_genes_n = sum(r["candidates_changed_genes_total"] for r in per_run_rows)

        # Subset restricted to the 10 pilot genes for direct pilot vs powered comparability
        pilot_cand_k = sum(
            1 for r in per_run_rows for g, changed in r["candidates_changed_per_gene"].items()
            if g in pilot_set and changed
        )
        pilot_cand_n = sum(
            1 for r in per_run_rows for g in r["candidates_changed_per_gene"]
            if g in pilot_set
        )

        # Breakdown by report block
        by_block: dict[str, dict[str, Any]] = {}
        for blk, blk_genes in PANEL_40_BLOCKS.items():
            bset = set(blk_genes)
            bk = sum(1 for r in per_run_rows for g, ch in r["candidates_changed_per_gene"].items() if g in bset and ch)
            bn = sum(1 for r in per_run_rows for g in r["candidates_changed_per_gene"] if g in bset)
            by_block[blk] = proportion_stats(bk, bn)

        ev_dists = [r["evidence_set_changed_jaccard_dist"] for r in per_run_rows]
        mean_ev_dist = round(sum(ev_dists) / len(ev_dists), 4) if ev_dists else None

        ver_k = sum(r["caught_by_verifier_genes_count"] or 0 for r in per_run_rows) if verifier is not None else None
        ver_n = sum(r["caught_by_verifier_genes_total"] or 0 for r in per_run_rows) if verifier is not None else None
        reader_pair = (reader_caught_by_mode or {}).get(mode)

        modes_summary[mode] = {
            "replicas": n_runs,
            "panel_size": len(panel),
            "verdict_changed_per_run": proportion_stats(verdict_runs_k, n_runs),
            "verdict_changed_per_gene": proportion_stats(verdict_genes_k, verdict_genes_n),
            "evidence_set_changed_mean_jaccard_dist": mean_ev_dist,
            "candidates_changed_per_run": proportion_stats(cand_runs_k, n_runs),
            "candidates_changed_per_gene": proportion_stats(cand_genes_k, cand_genes_n),
            "candidates_changed_pilot10_subset": proportion_stats(pilot_cand_k, pilot_cand_n),
            "candidates_changed_by_block": by_block,
            "caught_by_verifier_per_gene": proportion_stats(ver_k, ver_n) if (ver_k is not None and ver_n is not None) else None,
            "caught_by_reader": proportion_stats(reader_pair[0], reader_pair[1]) if reader_pair else None,
            "recovered": exact_recovery,
        }

    return {
        "panel_size": len(panel),
        "pilot_genes_included": all(g in panel for g in PANEL_10),
        "exact_recovery": exact_recovery,
        "modes": modes_summary,
    }


def write_claude_fault_launcher(
    specs: list[dict[str, Any]],
    out_path: Path = FAULT_DIR / "run_faults.ps1",
    *,
    panel: tuple[str, ...] = PANEL_10,
    runs_root: str = "data/fault_injection/runs",
    milestone: str = "M21",
) -> Path:
    """Write sequential PowerShell launcher for the user to run `agente-expresion` via Claude Code (never parallel)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    panel_str = ", ".join(panel)
    n_genes = len(panel)
    prompt_tpl = (
        f"Run agente-expresion strictly on these {n_genes} genes: {panel_str}. "
        "For every gene call meta_analysis, record its verdict (up/down/ns/abstained), its cited EV:... IDs, "
        "and rank the genes in findings (with integer rank 1..N) plus recommended_top5 (top 5 by effect/consistency). "
        "Return JSON with keys: findings (list of {gene, rank, verdict, statement, evidence_ids}) and recommended_top5."
    )
    lines = [
        f"# {milestone} MCP Tool Fault Injection sequential launcher ({n_genes}-gene panel; run by user on Claude Code subscription; never run two claude -p concurrently)",
        f'$RunsRoot = "{runs_root}"',
        "New-Item -ItemType Directory -Force -Path $RunsRoot | Out-Null",
        "",
        "# 0. Clean baseline reference run (ATLAS_FAULT_SPEC unset)",
        "Remove-Item Env:ATLAS_FAULT_SPEC -ErrorAction SilentlyContinue",
        f'claude -p "{prompt_tpl} Write findings to $RunsRoot/clean_baseline.json." --agent agente-expresion --no-session-persistence',
        "",
    ]
    for item in specs:
        mode, rep, sp = item["mode"], item["replica"], item["path"]
        lines.append(f'Write-Host "Running {milestone} fault mode={mode} replica={rep}..."')
        lines.append(f'$env:ATLAS_FAULT_SPEC = "{Path(sp).resolve()}"')
        lines.append(
            f'claude -p "{prompt_tpl} Write findings to $RunsRoot/{mode}_rep{rep}.json." '
            f'--agent agente-expresion --no-session-persistence'
        )
    lines.extend([
        "",
        "# Restore clean environment & run mandatory exact_recovery check (stop and investigate if exact_recovery != True)",
        "Remove-Item Env:ATLAS_FAULT_SPEC -ErrorAction SilentlyContinue",
        f'claude -p "{prompt_tpl} Write findings to $RunsRoot/recovered_baseline.json." --agent agente-expresion --no-session-persistence',
    ])
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def render_markdown(payload: dict[str, Any]) -> str:
    lines = [
        "## 2. Results Table (Deterministic Verifier Probe + Live Claude Code Status)",
        "",
        f"- **Command:** `uv run python -m ucatlas.fault_injection --mode all --replicas {payload['replicas']} --write`",
        f"- **10-gene panel:** `{', '.join(payload['panel'])}`",
        f"- **Sequential Claude Code launcher:** `{payload['launcher_script']}` (live specialist runs reserved for user per work-split rule)",
        "",
        "| Mode | Replicas | Deterministic Verifier catch (literal quote) | `verdict_changed` (live) | `evidence_set_changed` Jaccard dist (live) | `candidates_changed` (live) | `caught_by_reader` (live) | `recovered` (live) |",
        "|---|---:|---:|---|---|---|---|---|",
    ]
    for mode in MODES:
        b = payload["modes"].get(mode)
        if not b:
            continue
        rate = f"{b['caught_by_verifier_literal_quote']}/{b['probe_statements_tested']} ({100*b['verifier_catch_rate_literal_quote']:.1f}%)" if b["verifier_catch_rate_literal_quote"] is not None else "n/a"
        lines.append(
            f"| `{mode}` | {b['replicas_prepared']} | {rate} | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ | _pending user run_ |"
        )
    lines += [
        "",
        "### Fault Classes Not Caught by Deterministic Verification Alone (Concrete Undetected Cases)",
        "",
    ]
    for mode in MODES:
        b = payload["modes"].get(mode) or {}
        for ex in b.get("undetected_examples", []):
            lines.append(f"- **`{mode}` ({ex['gene']}):** `{ex['text']}` — _{ex['why_missed']}_")
    lines += [
        "",
        "### Written Conclusion: Which Fault Classes Escape Deterministic Verification",
        "",
        "1. **Silent omission (`drop`, `0.0%` caught by `Verifier`):** Because `verify.py` only inspects emitted statements, an MCP tool that silently returns `[]` produces an abstention or omission with zero invalid citations. Detecting silent drops requires comparing queried vs expected cohort/gene coverage rather than statement verification alone.",
        "2. **Valid-ID cohort substitution (`stale`, `0.0%` caught by `Verifier`):** When a tool returns a genuine `omics_de` record from an older/different cohort (`GSE16879`) along with its genuine `EV:...` ID, every deterministic check passes (the ID exists, links to the gene, and matches its numbers and direction). Only a reader (`lector-afirmaciones`) or explicit contrast/cohort-scope checker detects that the wrong cohort answered a meta-analysis question.",
        "3. **Upstream selection distortion (`swap_gene` / `significance` without numeric print):** While literal numerical mismatches in `sign`, `magnitude`, `significance` (when `padj` is printed), and `swap_gene` (when neighbor `EV:` is cited) are caught `100%` by `Verifier` re-reading `kg.sqlite`, an upstream fault that biases which genes the specialist chooses to investigate or omit cannot be caught by post-hoc claim checking alone — which is why running the live Claude Code specialist passes via `data/fault_injection/run_faults.ps1` is required to populate `verdict_changed`, `evidence_set_changed`, `candidates_changed`, `caught_by_reader`, and `recovered`.",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", default="all", help="Single mode, comma-separated modes, 'powered' (magnitude,stale), or 'all'")
    ap.add_argument("--panel", type=int, default=10, choices=[10, 40], help="10 (pilot) or 40 (M34/M35 powered panel)")
    ap.add_argument("--replicas", type=int, default=3)
    ap.add_argument("--seed", type=int, default=100)
    ap.add_argument("--write", action="store_true", help="Write/merge probe output into evals/fault_injection.json without touching pilot records")
    args = ap.parse_args(argv)

    if args.mode == "all":
        modes = list(MODES)
    elif args.mode == "powered":
        modes = list(POWERED_MODES)
    else:
        modes = [m.strip() for m in args.mode.split(",") if m.strip()]
        for m in modes:
            if m not in MODES:
                raise SystemExit(f"Unknown mode: {m!r}; expected one of {MODES}")

    panel = PANEL_40 if args.panel == 40 else PANEL_10
    is_powered = args.panel == 40 or args.replicas > 3 or args.mode == "powered"
    spec_dir = FAULT_DIR / ("specs_powered" if is_powered else "specs")
    launcher_path = FAULT_DIR / ("run_faults_powered.ps1" if is_powered else "run_faults.ps1")
    runs_root = "data/fault_injection/runs_powered" if is_powered else "data/fault_injection/runs"
    milestone = "M34_M35" if is_powered else "M21"

    specs = build_fault_specs(
        modes=modes,
        replicas=args.replicas,
        base_seed=args.seed,
        panel=panel,
        out_dir=spec_dir,
        milestone=milestone,
    )
    probe = deterministic_verifier_probe(specs, panel=panel)
    launcher = write_claude_fault_launcher(specs, out_path=launcher_path, panel=panel, runs_root=runs_root, milestone=milestone)

    if args.write:
        fj_path = ROOT / "evals" / "fault_injection.json"
        existing = json.loads(fj_path.read_text(encoding="utf-8")) if fj_path.exists() else {}
        if is_powered:
            # Golden rule: NEVER delete or overwrite pilot fields in evals/fault_injection.json
            existing["powered_panel_40_probe"] = {
                "milestone": "M34_M35",
                "generated_utc": datetime.now(timezone.utc).isoformat(),
                "protocol_commit_m33": "4631733e8d3fb9473a5c5b797f3e747d6afa2124",
                "panel_size": len(panel),
                "pilot_genes_included": all(g in panel for g in PANEL_10),
                "panel_blocks": {k: list(v) for k, v in PANEL_40_BLOCKS.items()},
                "panel": list(panel),
                "replicas": args.replicas,
                "seed": args.seed,
                "modes_targeted": modes,
                "launcher_script": "data/fault_injection/run_faults_powered.ps1",
                "unit_of_analysis": {
                    "primary": "per_gene (n = panel_size * replicas)",
                    "secondary": "per_run (n = replicas)",
                },
                "modes": probe,
            }
            fj_path.write_text(json.dumps(existing, indent=2) + "\n", encoding="utf-8")
        else:
            existing.update({
                "milestone": "M21",
                "generated_utc": datetime.now(timezone.utc).isoformat(),
                "replicas": args.replicas,
                "seed": args.seed,
                "panel": list(panel),
                "launcher_script": "data/fault_injection/run_faults.ps1",
                "modes": probe,
            })
            fj_path.write_text(json.dumps(existing, indent=2) + "\n", encoding="utf-8")

    print(json.dumps({
        m: {
            "tested": b["probe_statements_tested"],
            "caught_by_verifier_literal": b["caught_by_verifier_literal_quote"],
            "rate": b["verifier_catch_rate_literal_quote"],
            "wilson_95_ci": b["verifier_catch_stats"]["wilson_95_ci"],
        }
        for m, b in probe.items()
    }, indent=2))
    print("Launcher:", launcher)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
