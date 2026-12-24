"""Resumable live experiment runner for Block 12 (B12-M50, B12-M51, B12-M52, B12-M53, B12-M54).

Runs strictly sequentially per provider (never two concurrent claude -p calls). All completed calls
are cached per (experiment, disease, condition, model, map_id, item_key) and logged in
`data/block12/execution_log.jsonl`. Interruptions or quota limits leave a clean resumable state.
"""
from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ucatlas.block12.audit_m36_m50 import NEW_MAP_SEEDS
from ucatlas.block12.decision_matrix_m50_m54 import (
    MODELS_MATRIX,
    run_single_selection,
    summarize_decision_matrix,
)
from ucatlas.block12.panel_m51 import run_paired_auditor_for_panel
from ucatlas.block12.registry import ExecutionRegistry
from ucatlas.paths import ROOT as UC_ROOT


def run_m51_reid(registry: ExecutionRegistry, providers: set[str]) -> dict[str, Any]:
    out_art = UC_ROOT / "docs" / "block-12" / "artifacts" / "m51_m52_reid_results.json"
    results: dict[str, Any] = {
        "milestone": "B12-M51/M52/M53",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "status_by_cell": {},
        "cells": {},
    }
    for dis in ("uc", "ccrcc"):
        panel = json.loads((UC_ROOT / "data" / "block12" / "panels" / f"m51_panel_{dis}.json").read_text(encoding="utf-8"))
        for prov, model in MODELS_MATRIX:
            if prov not in providers:
                continue
            cell = f"{dis}__{model}"
            print(f"[M51/M52 RE-ID] Running {cell} (n={panel['n_total']} pairs)...", flush=True)
            try:
                res = run_paired_auditor_for_panel(panel, prov, model, registry, batch_size=10)
                results["cells"][cell] = res
                results["status_by_cell"][cell] = "executed_real"
                ov = res["overall"]
                dr = res["by_stratum"]["documented_clinical_drug"]
                nd = res["by_stratum"]["no_clinical_drug_all"]
                print(
                    f"  -> {cell}: overall vis={ov['visible_correct']}/{ov['n_pairs']} vs bld={ov['blinded_correct']}/{ov['n_pairs']} (McNemar p={ov['mcnemar_exact_p_two_sided']}) | "
                    f"drugged vis={dr['visible_correct']}/{dr['n_pairs']} vs bld={dr['blinded_correct']}/{dr['n_pairs']} (p={dr['mcnemar_exact_p_two_sided']}) | "
                    f"no-drug vis={nd['visible_correct']}/{nd['n_pairs']} vs bld={nd['blinded_correct']}/{nd['n_pairs']}",
                    flush=True,
                )
            except Exception as exc:
                results["status_by_cell"][cell] = f"blocked_or_partial: {str(exc)[:200]}"
                print(f"  !! {cell} paused/failed: {exc}", flush=True)
            out_art.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    return results


def run_m50_m54_decisions(registry: ExecutionRegistry, providers: set[str]) -> dict[str, Any]:
    out_art = UC_ROOT / "docs" / "block-12" / "artifacts" / "m50_m54_decision_results.json"
    runs: list[dict[str, Any]] = []
    errors: list[dict[str, Any]] = []
    pools = {
        dis: json.loads((UC_ROOT / "data" / "block12" / "pools" / f"{dis}_pool30.json").read_text(encoding="utf-8"))
        for dis in ("uc", "ccrcc")
    }

    # Plan: 12 normal + 60 blinded_genes_and_drugs + 20 blinded_genes_only + 12 blinded_genes_with_family = 104 runs
    schedule: list[tuple[str, str, str, str, int | None, int]] = []
    for dis in ("uc", "ccrcc"):
        for prov, model in MODELS_MATRIX:
            if prov not in providers:
                continue
            for rep in (1, 2, 3):
                schedule.append((dis, "normal", prov, model, None, rep))
            for sd in NEW_MAP_SEEDS:
                for rep in (1, 2, 3):
                    schedule.append((dis, "blinded_genes_and_drugs", prov, model, sd, rep))
            for sd in NEW_MAP_SEEDS:
                schedule.append((dis, "blinded_genes_only", prov, model, sd, 1))
            for sd in NEW_MAP_SEEDS[:3]:
                schedule.append((dis, "blinded_genes_with_family", prov, model, sd, 1))

    blocked_providers: set[str] = set()
    total = len(schedule)
    for idx, (dis, cond, prov, model, sd, rep) in enumerate(schedule, start=1):
        if prov in blocked_providers:
            continue
        map_id = f"seed_{sd}" if sd is not None else "unblinded"
        map_path = (UC_ROOT / "data" / "block12" / "maps" / dis / map_id / "map.json") if sd is not None else None
        try:
            r = run_single_selection(
                pools[dis],
                condition=cond,
                provider=prov,
                model=model,
                map_id=map_id,
                map_seed=sd,
                map_path=map_path,
                rep=rep,
                registry=registry,
                k_select=10,
            )
            runs.append(r)
            if idx % 5 == 0 or idx == total:
                print(f"[M50-M54 DECISION] {idx}/{total} done ({dis}/{cond}/{model}/{map_id}/rep{rep} -> k={r['k_returned']})", flush=True)
                out_art.write_text(json.dumps({
                    "milestone": "B12-M50/M53/M54",
                    "generated_utc": datetime.now(timezone.utc).isoformat(),
                    "planned_runs_this_invocation": total,
                    "planned_runs_full_two_model_protocol": 104,
                    "completed_runs": len(runs),
                    "failed_runs": len(errors),
                    "blocked_providers": sorted(blocked_providers),
                    "summary": summarize_decision_matrix(runs),
                    "runs": runs,
                    "errors": errors,
                }, indent=2) + "\n", encoding="utf-8")
        except Exception as exc:
            err_msg = str(exc)
            errors.append({"disease": dis, "condition": cond, "provider": prov, "model": model, "map_id": map_id, "rep": rep, "error": err_msg[:300]})
            print(f"  !! [{idx}/{total}] {dis}/{cond}/{model}/{map_id}/rep{rep} failed: {err_msg[:200]}", flush=True)
            if "limit" in err_msg.lower() or "quota" in err_msg.lower() or "credit" in err_msg.lower():
                blocked_providers.add(prov)

    summary = summarize_decision_matrix(runs)
    payload = {
        "milestone": "B12-M50/M53/M54",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "providers_requested": sorted(providers),
        "planned_runs_this_invocation": total,
        "planned_runs_full_two_model_protocol": 104,
        "completed_runs": len(runs),
        "failed_runs": len(errors),
        "blocked_providers": sorted(blocked_providers),
        "summary": summary,
        "runs": runs,
        "errors": errors,
    }
    out_art.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[M50-M54 DECISION] Completed {len(runs)}/{total} runs (errors={len(errors)}).", flush=True)
    return payload


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phase", choices=["reid", "decision", "all"], default="all")
    ap.add_argument("--provider", choices=["anthropic_claude", "openai_codex", "all"], default="all")
    args = ap.parse_args(argv)
    providers = {"anthropic_claude", "openai_codex"} if args.provider == "all" else {args.provider}
    reg = ExecutionRegistry()
    if args.phase in ("reid", "all"):
        run_m51_reid(reg, providers)
    if args.phase in ("decision", "all"):
        run_m50_m54_decisions(reg, providers)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
