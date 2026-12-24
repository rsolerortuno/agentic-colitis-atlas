"""B12-M55: Incremental value of agents — Arm A (deterministic without LLM) vs Arm B (single agent) vs Arm C (multi-agent team).

Evaluates frozen packages on identical universes & k across UC and ccRCC, strictly separating
full-ranking Average Precision (AP) from short-list metrics (Recall@k, fold enrichment, stability,
evidence/citation coverage, composition/purity confounding rate, abstentions, cost, latency, and
exact gene-level additions/removals). Audits whether top-500 grounding is an input restriction or empirical.
"""
from __future__ import annotations

import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ucatlas.block12.audit_m36_m50 import exact_jaccard_detail
from ucatlas.evaluate import build_score_table as uc_build_score_table, clinical_targets as uc_clinical_targets
from ucatlas.fault_injection import proportion_stats
from ucatlas.paths import PROCESSED as UC_PROCESSED, ROOT as UC_ROOT

# the ccRCC repository and its Block 12 worktree are sibling folders of this repository; CCRCC_DATA, CCRCC_CODE and CCRCC_ROOT name other locations
CCRCC_DATA_DEFAULT = Path(os.environ.get("CCRCC_DATA", UC_ROOT.parent / "ccrcc-graphrag" / "data"))
CCRCC_CODE_DEFAULT = Path(os.environ.get("CCRCC_CODE", UC_ROOT.parent / "ccrcc-graphrag-b12"))


def _shortlist_metrics(
    genes: list[str],
    *,
    universe_size: int,
    clinical_set: set[str],
    top500_set: set[str],
    confounded_set: set[str],
) -> dict[str, Any]:
    uniq = list(dict.fromkeys(g.upper() for g in genes))
    k = len(uniq)
    gset = set(uniq)
    clin_hits = sorted(gset & clinical_set)
    t500_hits = sorted(gset & top500_set)
    conf_hits = sorted(gset & confounded_set)
    rec_k = len(clin_hits) / len(clinical_set) if clinical_set else 0.0
    exp_rand = k / universe_size if universe_size else 0.0
    enr = (rec_k / exp_rand) if exp_rand > 0 else None
    return {
        "k": k,
        "genes": uniq,
        "clinical_hits": proportion_stats(len(clin_hits), k),
        "clinical_recall_at_k": round(rec_k, 4),
        "clinical_fold_enrichment_at_k": round(enr, 1) if enr is not None else None,
        "clinical_genes_hit": clin_hits,
        "data_only_top500": proportion_stats(len(t500_hits), k),
        "confounded_by_composition_or_purity": proportion_stats(len(conf_hits), k),
        "confounded_genes": conf_hits,
    }


def evaluate_uc_arms() -> dict[str, Any]:
    t, _ = uc_build_score_table()
    clin = set(uc_clinical_targets()["gene"])
    universe = len(t)
    top500 = set(t.nlargest(500, "score_target")["gene"]) | set(t.nlargest(500, "score_biomarker")["gene"])

    # Composition-confounded set: retained < 0.50 in composition_effect.parquet
    comp_p = UC_PROCESSED / "composition_effect.parquet"
    comp = pd.read_parquet(comp_p)
    col_ret = "retained_fraction" if "retained_fraction" in comp.columns else "retained"
    confounded = set(comp.loc[comp[col_ret] < 0.50, "gene"].str.upper())

    # Archived agent benchmark runs (2026-11-10: 3 team runs + 1 single-agent run, k=14)
    ab = json.loads((UC_ROOT / "evals" / "agent_benchmark.json").read_text(encoding="utf-8"))
    eb = json.loads((UC_ROOT / "evals" / "epistemic_blinding.json").read_text(encoding="utf-8"))
    team_lists = [
        eb["vs_2026_11_10_same_data_runs"][k]["targets"]
        for k in ("2026-11-10", "2026-11-10_rep1", "2026-11-10_rep2")
    ]
    single_list = eb["vs_2026_11_10_same_data_runs"]["2026-11-10_single"]["targets"]
    k_ref = len(team_lists[0])  # 14

    # Arm A: Deterministic rules without LLM (identical universe & k=14)
    det_target_m14 = t.sort_values(["score_target", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()
    det_target_nolig = t.sort_values(["score_target_no_ligand", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()
    det_conv_v1 = t.sort_values(["score", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()
    det_conv_data = t.sort_values(["score_data_only", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()
    det_expr = t.sort_values(["only_expression", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()

    # Published deterministic no-agent validation shortlist (group A first-in-class, n=12-13)
    sl_p = UC_PROCESSED / "validation_shortlist.parquet"
    sl_group_a = pd.read_parquet(sl_p).query("group == 'A'")["gene"].tolist() if sl_p.exists() else []

    arm_a = {
        "deterministic_target_profile_M14_top14": {
            **_shortlist_metrics(det_target_m14, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
        "deterministic_target_profile_no_ligand_top14": {
            **_shortlist_metrics(det_target_nolig, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
        "deterministic_convergence_v1_top14": {
            **_shortlist_metrics(det_conv_v1, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
        "deterministic_convergence_data_only_top14": {
            **_shortlist_metrics(det_conv_data, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
        "deterministic_expression_alone_top14": {
            **_shortlist_metrics(det_expr, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
        "published_no_agent_shortlist_groupA": {
            **_shortlist_metrics(sl_group_a, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
            "note": "Excludes all clinical/drugged UC targets by design (first-in-class screen).",
        },
    }

    s_meta = ab["single"][0] if isinstance(ab["single"], list) else ab["single"]
    arm_b = {
        "run": "2026-11-10_single",
        **_shortlist_metrics(single_list, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
        "statements_checked": s_meta["statements"],
        "unsupported": s_meta["unsupported"],
        "evidence_cited_share": s_meta.get("evidence_cited_share") or s_meta.get("evidence_cited"),
        "checklist": s_meta.get("checklist"),
        "cost_usd": s_meta["cost_usd"],
        "minutes": s_meta["minutes"],
        "delta_vs_det_conv_v1": exact_jaccard_detail(single_list, det_conv_v1),
        "delta_vs_det_target_m14": exact_jaccard_detail(single_list, det_target_m14),
    }

    team_runs_detail = []
    for meta, tlist in zip(ab["team"], team_lists):
        team_runs_detail.append({
            "run": meta["run"],
            **_shortlist_metrics(tlist, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "statements_checked": meta["statements"],
            "unsupported": meta["unsupported"],
            "evidence_cited_share": meta.get("evidence_cited_share") or meta.get("evidence_cited"),
            "checklist": meta.get("checklist"),
            "cost_usd": meta["cost_usd"],
            "minutes": meta["minutes"],
            "delta_vs_det_conv_v1": exact_jaccard_detail(tlist, det_conv_v1),
            "delta_vs_det_target_m14": exact_jaccard_detail(tlist, det_target_m14),
        })

    team_pair_j = [
        exact_jaccard_detail(team_lists[i], team_lists[j])["jaccard_exact"]
        for i in range(len(team_lists)) for j in range(i + 1, len(team_lists))
    ]
    arm_c = {
        "n_runs": len(team_runs_detail),
        "runs": team_runs_detail,
        "mean_cost_usd": round(float(np.mean([r["cost_usd"] for r in team_runs_detail])), 2),
        "mean_minutes": round(float(np.mean([r["minutes"] for r in team_runs_detail])), 2),
        "internal_pairwise_jaccard_mean": round(float(np.mean(team_pair_j)), 4),
        "internal_pairwise_jaccard_range": [round(min(team_pair_j), 4), round(max(team_pair_j), 4)],
        "mean_clinical_hits_at_14": round(float(np.mean([r["clinical_hits"]["k"] for r in team_runs_detail])), 2),
        "mean_confounded_at_14": round(float(np.mean([r["confounded_by_composition_or_purity"]["k"] for r in team_runs_detail])), 2),
    }

    return {
        "disease": "ulcerative_colitis",
        "universe": universe,
        "n_clinical_gold": len(clin),
        "k_evaluated": k_ref,
        "top500_restriction_audit": (
            "In archived full-MCP UC runs (Arm B and Arm C), agents queried convergence_ranking(n=25-40) and top_genes; "
            "all 26,551 genes were queryable via gene-specific tools, so top-500 grounding (100%) is empirically observed "
            "under ranking-seeded exploration (NOT a hard filter on closed-book LLM, which scored 50-60%)."
        ),
        "full_ranking_vs_shortlist_note": "Full-ranking AP is evaluated exclusively in B12-M49 over all 26,551 genes; Arm A/B/C here compare strictly short-list metrics at k=14.",
        "arm_A_deterministic": arm_a,
        "arm_B_single_agent": arm_b,
        "arm_C_multi_agent_team": arm_c,
    }


def evaluate_ccrcc_arms(
    ccrcc_data_root: Path = CCRCC_DATA_DEFAULT,
    ccrcc_code_root: Path = CCRCC_CODE_DEFAULT,
) -> dict[str, Any]:
    src_path = str((ccrcc_code_root / "src").resolve())
    if src_path not in sys.path:
        sys.path.insert(0, src_path)
    import ccrcc.config as c_cfg
    import ccrcc.integrate as c_int
    import ccrcc.layers as c_layers
    import ccrcc.literature_entities as c_lit
    import ccrcc.outcomes as c_out
    import ccrcc.paths as c_paths
    import ccrcc.scores as c_scores

    for mod in (c_paths, c_int, c_out, c_lit, c_scores, c_layers):
        if hasattr(mod, "DATA"): mod.DATA = ccrcc_data_root
        if hasattr(mod, "RAW"): mod.RAW = ccrcc_data_root / "raw"
        if hasattr(mod, "PROCESSED"): mod.PROCESSED = ccrcc_data_root / "processed"
        if hasattr(mod, "LITERATURE"): mod.LITERATURE = ccrcc_data_root / "literature"
        if hasattr(mod, "EXTRA"): mod.EXTRA = ccrcc_data_root / "raw" / "extra"
    c_cfg.CONFIG = ccrcc_code_root / "config.yaml"

    t = c_int.compute()
    sw = c_cfg.load()["convergence"]["stream_weights"]
    t["score_data_only"] = t["score"] - sw.get("literature", 1.0) * t["c_literature"] - sw.get("tractability", 0.5) * t["c_tractability"]
    clin = set(c_out.clinical_targets()["gene"])
    universe = len(t)
    top500 = set(t.nlargest(500, "score_target")["gene"]) | set(t.nlargest(500, "score_biomarker")["gene"])

    # Purity-confounded set in ccRCC: rna_purity_rho < -0.3 (stromal/immune dilution)
    confounded = set(t.loc[t["rna_purity_rho"].fillna(0) < -0.30, "gene"].str.upper()) if "rna_purity_rho" in t.columns else set()

    pub = json.loads((ccrcc_code_root / "evals" / "results.json").read_text(encoding="utf-8"))
    pl = pub["baselines"]["pipeline"]
    team_lists = pl["targets"]
    k_ref = 12  # archived ccRCC pipeline lists have k=11-12

    det_target = t.sort_values(["score_target", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()
    det_conv = t.sort_values(["score", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()
    det_data = t.sort_values(["score_data_only", "gene"], ascending=[False, True])["gene"].head(k_ref).tolist()

    arm_a = {
        "deterministic_target_profile_top12": {
            **_shortlist_metrics(det_target, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
        "deterministic_convergence_v3_top12": {
            **_shortlist_metrics(det_conv, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
        "deterministic_convergence_data_only_top12": {
            **_shortlist_metrics(det_data, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "cost_usd": 0.0, "minutes": 0.0, "numeric_errors": 0, "prose_generated": False,
        },
    }

    team_runs_detail = []
    for rname, tlist in zip(pl["runs"], team_lists):
        team_runs_detail.append({
            "run": rname,
            **_shortlist_metrics(tlist, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded),
            "delta_vs_det_conv_v3": exact_jaccard_detail(tlist, det_conv),
            "delta_vs_det_target": exact_jaccard_detail(tlist, det_target),
        })

    return {
        "disease": "clear_cell_renal_cell_carcinoma",
        "universe": universe,
        "n_clinical_gold": len(clin),
        "k_evaluated": k_ref,
        "arm_A_deterministic": arm_a,
        "arm_B_single_agent": {
            "status": "not_archived_in_ccrcc",
            "note": "ccRCC repo archived 3 multi-agent pipeline runs and 3 closed-book baselines, with no separate single-agent MCP arm.",
        },
        "arm_C_multi_agent_team": {
            "n_runs": len(team_runs_detail),
            "statements_checked": pl.get("statements_checked"),
            "unsupported": pl.get("unsupported"),
            "mean_pairwise_jaccard": pl.get("mean_pairwise_jaccard"),
            "runs": team_runs_detail,
        },
    }


def main() -> None:
    out_dir = UC_ROOT / "docs" / "block-12" / "artifacts"
    out_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "milestone": "B12-M55",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "uc": evaluate_uc_arms(),
        "ccrcc": evaluate_ccrcc_arms(),
        "synthesis_note": (
            "Separates predictive value (short-list Recall@k & enrichment vs deterministic target/convergence profiles), "
            "interpretive value (synthesized multi-layer explanations + composition/safety filtering with 0 unsupported verified claims), "
            "and operational value (multi-agent team cheaper/faster than single agent in UC, while deterministic Arm A costs $0 and 0 min). "
            "Lower operational cost of multi-agent over single-agent is NOT equated to scientific superiority."
        ),
    }
    (out_dir / "m55_agent_arms_comparison.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    uc_a = payload["uc"]["arm_A_deterministic"]["deterministic_target_profile_M14_top14"]
    uc_c = payload["uc"]["arm_C_multi_agent_team"]
    print(f"UC Arm A (target M14 top14): clin={uc_a['clinical_hits']['k']}/14 conf={uc_a['confounded_by_composition_or_purity']['k']}/14")
    print(f"UC Arm C (team mean): clin={uc_c['mean_clinical_hits_at_14']}/14 conf={uc_c['mean_confounded_at_14']}/14 J_int={uc_c['internal_pairwise_jaccard_mean']} cost=${uc_c['mean_cost_usd']}")
    cc_a = payload["ccrcc"]["arm_A_deterministic"]["deterministic_target_profile_top12"]
    print(f"ccRCC Arm A (target top12): clin={cc_a['clinical_hits']['k']}/12 conf={cc_a['confounded_by_composition_or_purity']['k']}/12")


if __name__ == "__main__":
    main()
