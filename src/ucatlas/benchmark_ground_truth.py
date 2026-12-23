"""Phase C.1: Ground-truth clinical target recovery benchmark (deterministic, no LLM).

Evaluates deterministic multi-omic ranking profiles and archived agent nomination runs against
explicit, auditable UC and UC/IBD clinical reference sets (approved and Phase 2+ trialed targets)
under both full-genome unlabeled negatives and Medea-style strict negatives (no clinical trials
and no Open Targets genetic association).

All primary metrics reuse the Phase 2 tie-aware step-function Average Precision (AP), midrank
AUROC, tie-bounded Recall@k, and stratified paired bootstrap 95% CI from `ucatlas.evaluate`.
"""
from __future__ import annotations

import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from .evaluate import (
    ADVANCED,
    CIRCULARITY_NOTES,
    DEFAULT_BOOTSTRAP_REPLICATES,
    DEFAULT_SEED,
    MAX_TARGETS_PER_DRUG,
    UC,
    average_precision,
    auroc,
    build_score_table,
    clinical_targets,
    evaluate_group,
    recall_at_k,
)
from .paths import RAW, ROOT, RUNS

EVALS = ROOT / "evals"

IBD_RE = re.compile(r"ulcerative colitis|inflammatory bowel|crohn", re.I)

GROUND_TRUTH_COMPARATORS: list[tuple[str, str, str]] = [
    ("target profile (M14)", "expression alone", "Multi-modal target profile vs bulk RNA expression alone"),
    ("target profile (M14)", "genetics alone", "Multi-modal target profile vs genetics/MR alone"),
    ("target profile without tractability", "expression alone", "Strictly non-circular omics+cell+genetics target profile vs expression alone"),
    ("target profile without tractability", "genetics alone", "Strictly non-circular omics+cell+genetics target profile vs genetics alone"),
    ("target profile, tractability without ligand history", "expression alone", "Ligand-stripped target profile vs expression alone"),
    ("convergence v1 (incl. literature + drugs)", "target profile (M14)", "Circularity check: convergence v1 vs target profile without UC drug history"),
]


def build_reference_sets(score_df: pd.DataFrame) -> dict[str, dict[str, Any]]:
    """Construct explicit, auditable positive and negative label sets from Open Targets clinical precedence."""
    cp = pd.read_parquet(
        RAW / "extra" / "ot_clinical_precedence.parquet",
        columns=["targetId", "drugId", "clinicalReportId", "clinicalStage", "studyStartDate", "diseaseFromSource"],
    )
    hg = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    symbols = dict(zip(hg["ensembl_gene_id"], hg["symbol"]))
    n_targets = cp.groupby("drugId")["targetId"].nunique()

    universe = set(score_df["gene"].astype(str))
    genetic_genes = set(score_df.loc[score_df["ot_genetic"].fillna(0) > 0, "gene"].astype(str))

    # Strict UC reference sets (exact evaluate.py clinical_targets() criteria)
    ct_uc = clinical_targets()
    uc_clinical = set(ct_uc["gene"]) & universe
    uc_approved = set(ct_uc.loc[ct_uc["approved"], "gene"]) & universe

    # Broader UC/IBD reference sets (same <=5 targets/drug and >=2 trials or approved rule across IBD)
    r_ibd = cp[cp["diseaseFromSource"].fillna("").str.contains(IBD_RE)].copy()
    r_ibd["gene"] = r_ibd["targetId"].map(symbols)
    all_ibd_any_trial = set(r_ibd["gene"].dropna()) & universe
    elig_ibd = r_ibd[r_ibd["clinicalStage"].isin(ADVANCED) & (r_ibd["drugId"].map(n_targets) <= MAX_TARGETS_PER_DRUG)]
    g_ibd = elig_ibd.dropna(subset=["gene"]).groupby("gene").agg(
        trials=("clinicalReportId", "nunique"),
        approved=("clinicalStage", lambda s: "APPROVAL" in set(s)),
    )
    g_ibd = g_ibd[(g_ibd["trials"] >= 2) | g_ibd["approved"]]
    ibd_clinical = set(g_ibd.index) & universe
    ibd_approved = set(g_ibd.loc[g_ibd["approved"]].index) & universe

    # Medea-style strict negatives: scored genes with zero UC/IBD clinical trials AND zero OT genetic support
    ambiguous_non_negatives = all_ibd_any_trial | genetic_genes

    return {
        "uc_approved_full_universe": {
            "description": "Approved UC drug targets (Open Targets clinical precedence, <=5 targets/drug) vs all other scored genes",
            "positives": sorted(uc_approved),
            "exclude": [],
        },
        "uc_approved_strict_negatives": {
            "description": "Approved UC drug targets vs strict negatives (no UC/IBD trials and ot_genetic == 0)",
            "positives": sorted(uc_approved),
            "exclude": sorted(ambiguous_non_negatives - uc_approved),
        },
        "uc_clinical_full_universe": {
            "description": "UC Phase 2+ (>=2 trials or approved, <=5 targets/drug) targets vs all other scored genes",
            "positives": sorted(uc_clinical),
            "exclude": [],
        },
        "uc_clinical_strict_negatives": {
            "description": "UC Phase 2+ (>=2 trials or approved) targets vs strict negatives (no UC/IBD trials and ot_genetic == 0)",
            "positives": sorted(uc_clinical),
            "exclude": sorted(ambiguous_non_negatives - uc_clinical),
        },
        "uc_ibd_approved_full_universe": {
            "description": "Approved UC/IBD drug targets (<=5 targets/drug) vs all other scored genes",
            "positives": sorted(ibd_approved),
            "exclude": [],
        },
        "uc_ibd_clinical_full_universe": {
            "description": "UC/IBD Phase 2+ (>=2 trials or approved, <=5 targets/drug) targets vs all other scored genes",
            "positives": sorted(ibd_clinical),
            "exclude": [],
        },
    }


def evaluate_nomination_set(
    nominated: set[str],
    positives: set[str],
    universe: set[str],
) -> dict[str, Any]:
    """Evaluate a discrete gene nomination list (e.g. an archived agent run) with exact Fisher test."""
    nom_u = nominated & universe
    pos_u = positives & universe
    n_u = len(universe)
    k = len(nom_u)
    p = len(pos_u)
    hits = sorted(nom_u & pos_u)
    tp = len(hits)
    fp = k - tp
    fn = p - tp
    tn = max(0, n_u - tp - fp - fn)
    precision = tp / k if k else 0.0
    recall = tp / p if p else 0.0
    expected_random = (k * p / n_u) if n_u else 0.0
    enrichment = (tp / expected_random) if expected_random > 0 else 0.0
    _, pval = fisher_exact([[tp, fp], [fn, tn]], alternative="greater") if (k > 0 and p > 0) else (1.0, 1.0)
    return {
        "k_nominated": k,
        "n_positives": p,
        "universe": n_u,
        "hits": hits,
        "tp": tp,
        "precision_at_k": round(precision, 4),
        "recall_at_k": round(recall, 4),
        "expected_random_hits": round(expected_random, 4),
        "fold_enrichment": round(enrichment, 2),
        "fisher_p_greater": round(float(pval), 6),
    }


def mcnemar_exact_two_sided(b: int, c: int) -> float:
    """Exact two-sided McNemar binomial p-value for discordant paired counts (b, c)."""
    from scipy.stats import binomtest

    n = b + c
    if n == 0:
        return 1.0
    return float(binomtest(min(b, c), n=n, p=0.5, alternative="two-sided").pvalue)


def evaluate_archived_agent_runs(
    positives_approved: set[str],
    positives_clinical: set[str],
    universe: set[str],
) -> dict[str, Any]:
    """Compare archived multi-agent team runs vs single-agent run on ground-truth target recovery."""
    run_specs = [
        ("2026-11-10", "multi_agent_team_rep0"),
        ("2026-11-10_rep1", "multi_agent_team_rep1"),
        ("2026-11-10_rep2", "multi_agent_team_rep2"),
        ("2026-11-10_single", "single_agent"),
        ("2026-11-28", "final_2026_11_28_excludes_approved_uc_by_design"),
    ]
    per_run: dict[str, Any] = {}
    team_sets: list[set[str]] = []
    single_set: set[str] = set()

    for dirname, label in run_specs:
        fp = RUNS / dirname / "findings.json"
        if not fp.exists():
            continue
        data = json.loads(fp.read_text(encoding="utf-8"))
        genes = {str(t["gene"]).upper() for t in (data.get("targets") or []) if isinstance(t, dict) and t.get("gene")}
        if label.startswith("multi_agent_team"):
            team_sets.append(genes)
        elif label == "single_agent":
            single_set = genes
        per_run[label] = {
            "run_dir": dirname,
            "nominated_genes": sorted(genes),
            "uc_approved": evaluate_nomination_set(genes, positives_approved, universe),
            "uc_clinical": evaluate_nomination_set(genes, positives_clinical, universe),
        }

    # Paired McNemar comparison: multi-agent consensus (>=2/3 reps) vs single-agent on UC clinical targets
    team_consensus = (
        {g for g in set().union(*team_sets) if sum(g in s for s in team_sets) >= 2}
        if team_sets else set()
    )
    consensus_eval = {
        "nominated_genes": sorted(team_consensus),
        "uc_approved": evaluate_nomination_set(team_consensus, positives_approved, universe),
        "uc_clinical": evaluate_nomination_set(team_consensus, positives_clinical, universe),
    }

    # Discordant positives between team consensus and single agent
    b_only_team = len((team_consensus - single_set) & positives_clinical)
    c_only_single = len((single_set - team_consensus) & positives_clinical)
    mcnemar_p = mcnemar_exact_two_sided(b_only_team, c_only_single)

    return {
        "per_run": per_run,
        "team_consensus_2of3": consensus_eval,
        "team_consensus_vs_single_mcnemar_uc_clinical": {
            "team_only_hits": sorted((team_consensus - single_set) & positives_clinical),
            "single_only_hits": sorted((single_set - team_consensus) & positives_clinical),
            "b_team_only": b_only_team,
            "c_single_only": c_only_single,
            "mcnemar_p_two_sided": round(mcnemar_p, 4),
            "statistical_power_note": (
                "Archived architecture ablation has n=3 multi-agent runs vs n=1 single-agent run; "
                "underpowered to claim superior biological accuracy, supporting only cost/runtime efficiency "
                "at comparable verification quality."
            ),
        },
    }


def run_ground_truth_benchmark(
    *,
    n_boot: int = DEFAULT_BOOTSTRAP_REPLICATES,
    seed: int = DEFAULT_SEED,
    write: bool = False,
) -> dict[str, Any]:
    """Execute the full deterministic ground-truth recovery benchmark."""
    df, scores = build_score_table()
    ref_sets = build_reference_sets(df)

    group_outputs: dict[str, Any] = {}
    for gname, spec in ref_sets.items():
        pos = set(spec["positives"])
        excl = set(spec["exclude"])
        res, paired = evaluate_group(
            df,
            scores,
            gold=pos,
            exclude=excl,
            n_boot=n_boot,
            seed=seed,
            comparators=GROUND_TRUTH_COMPARATORS,
            stratified=True,
        )
        # Add Recall@25 with tie bounds to every profile
        d_sub = df[~df["gene"].isin(excl)].sort_values("gene", kind="mergesort").reset_index(drop=True)
        g_vec = d_sub["gene"].isin(pos).to_numpy()
        for label, col in scores.items():
            r25 = recall_at_k(d_sub[col].to_numpy(float), g_vec, 25)
            res[label]["recall_at_25"] = round(r25["expected"], 4) if math.isfinite(r25["expected"]) else None
            res[label]["recall_at_25_detail"] = r25
            res[label]["circularity"] = CIRCULARITY_NOTES.get(label, {}).get("circularity", "unspecified")

        # Theoretical random baseline
        n_pos = int(g_vec.sum())
        n_tot = int(len(d_sub))
        prev = n_pos / n_tot if n_tot else float("nan")
        group_outputs[gname] = {
            "description": spec["description"],
            "n_positives": n_pos,
            "universe": n_tot,
            "n_excluded_ambiguous": len(excl),
            "random_baseline": {
                "ap": round(prev, 6),
                "auroc": 0.5,
                "recall_at_25": round(min(1.0, 25 / n_tot), 6) if n_tot else None,
                "recall_at_100": round(min(1.0, 100 / n_tot), 6) if n_tot else None,
            },
            "profiles": res,
            "paired_comparisons": paired,
        }

    universe = set(df["gene"].astype(str))
    agent_runs = evaluate_archived_agent_runs(
        positives_approved=set(ref_sets["uc_approved_full_universe"]["positives"]),
        positives_clinical=set(ref_sets["uc_clinical_full_universe"]["positives"]),
        universe=universe,
    )

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "method": "ground_truth_recovery_v1 (tie-aware step AP + midrank AUROC + paired stratified bootstrap + Fisher/McNemar)",
        "bootstrap_replicates": n_boot,
        "seed": seed,
        "fev_framing": {
            "framework": "FEV (Function, Evidence, Validation — Pham & Hy 2026, arXiv:2607.27556)",
            "Function": "Multi-omic ranking + LangGraph/MCP query & verification architecture; calibrated slot abstention.",
            "Evidence": "Strongest axis: SHA-256 provenance, stale-evidence invalidation, deterministic claim/number/direction checks (37/48 direction sabotage, 0 FP on 140 statements).",
            "Validation": "Retrospective clinical target recovery (this benchmark) + cross-cohort replication (PROTECT/RISK) + second indication software portability (ccRCC); prospective wet-lab and clinical validation remain absent.",
        },
        "references_2026": [
            "Sui et al. 2026 (Medea, bioRxiv 10.64898/2026.01.16.696667): multi-step omics agent benchmarked with positive/negative targets and calibrated abstention.",
            "Rajdeo et al. 2026 (LungChat, bioRxiv 10.64898/2026.08.08.743577): hierarchical supervisor ablation and DART cell-type perturbation directionality.",
            "Pham & Hy 2026 (arXiv:2607.27556): survey of 109 agentic systems proposing the FEV (Function, Evidence, Validation) evaluation framework.",
        ],
        "reference_sets_summary": {
            k: {
                "n_positives": v["n_positives"],
                "universe": v["universe"],
                "n_excluded_ambiguous": v["n_excluded_ambiguous"],
                "prevalence": v["random_baseline"]["ap"],
            }
            for k, v in group_outputs.items()
        },
        "groups": group_outputs,
        "archived_agent_runs": agent_runs,
    }

    if write:
        EVALS.mkdir(parents=True, exist_ok=True)
        (EVALS / "ground_truth_benchmark.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        (ROOT / "docs" / "ground-truth-benchmark.md").write_text(render_markdown(payload), encoding="utf-8")
    return payload


def render_markdown(payload: dict[str, Any]) -> str:
    lines = [
        "# Ground-Truth Target Recovery Benchmark (UC & UC/IBD)",
        "",
        f"- **Generated (UTC):** `{payload['generated_utc']}`",
        f"- **Method:** `{payload['method']}` (`B={payload['bootstrap_replicates']}`, `seed={payload['seed']}`)",
        "- **Non-circularity note:** Profiles containing literature or clinical drug history (`convergence v1`, `tractability alone`) are flagged as **partly circular**; primary methodological evaluation uses **`target profile without tractability`**, **`target profile, tractability without ligand history`**, and **`target profile (M14)`** compared against **`expression alone`**, **`genetics alone`**, and the random baseline.",
        "",
        "## 1. FEV Framing (Pham & Hy 2026)",
        "",
        f"- **Function:** {payload['fev_framing']['Function']}",
        f"- **Evidence:** {payload['fev_framing']['Evidence']}",
        f"- **Validation:** {payload['fev_framing']['Validation']}",
        "",
        "## 2. Explicit Ground-Truth Reference Sets",
        "",
        "| Reference set | Positives | Universe (`N`) | Excluded ambiguous | Random baseline AP |",
        "|---|---:|---:|---:|---:|",
    ]
    for name, s in payload["reference_sets_summary"].items():
        lines.append(
            f"| `{name}` | {s['n_positives']} | {s['universe']:,} | {s['n_excluded_ambiguous']:,} | {s['prevalence']:.6f} |"
        )

    for gkey, title in [
        ("uc_approved_full_universe", "3. UC Approved Targets — Full Scored Genome (`n=19`)"),
        ("uc_approved_strict_negatives", "4. UC Approved Targets — Medea-Style Strict Negatives (`n=19`)"),
        ("uc_clinical_full_universe", "5. UC Phase 2+ Clinical Targets — Full Scored Genome (`n=59`)"),
        ("uc_ibd_approved_full_universe", "6. UC/IBD Approved Targets — Full Scored Genome"),
        ("uc_ibd_clinical_full_universe", "7. UC/IBD Phase 2+ Clinical Targets — Full Scored Genome"),
    ]:
        grp = payload["groups"][gkey]
        lines += [
            "",
            f"## {title}",
            "",
            f"_{grp['description']}_ (`N={grp['universe']:,}`, positives=`{grp['n_positives']}`, random AP=`{grp['random_baseline']['ap']:.6f}`).",
            "",
            "| Profile | Circularity | AP (95% CI) | AUROC (95% CI) | Recall@25 | Recall@100 | Median rank |",
            "|---|---|---:|---:|---:|---:|---:|",
        ]
        for label, m in grp["profiles"].items():
            ap_ci = f"[{m['ap_ci95'][0]:.4f}, {m['ap_ci95'][1]:.4f}]" if m.get("ap_ci95") else "n/a"
            auc_ci = f"[{m['auroc_ci95'][0]:.3f}, {m['auroc_ci95'][1]:.3f}]" if m.get("auroc_ci95") else "n/a"
            lines.append(
                f"| {label} | {m.get('circularity', '')} | {m['ap']:.4f} {ap_ci} | {m['auroc']:.3f} {auc_ci} | "
                f"{m['recall_at_25']:.3f} | {m['recall_at_100']:.3f} | {m['median_rank']} |"
            )
        if grp["paired_comparisons"]:
            lines += [
                "",
                "**Paired bootstrap ΔAP comparisons:**",
                "",
                "| Score A vs Score B | ΔAP (95% CI) | Two-sided bootstrap p |",
                "|---|---:|---:|",
            ]
            for pc in grp["paired_comparisons"]:
                ci = f"[{pc['delta_ap_ci95'][0]:+.4f}, {pc['delta_ap_ci95'][1]:+.4f}]" if pc.get("delta_ap_ci95") else "n/a"
                lines.append(
                    f"| `{pc['score_a']}` vs `{pc['score_b']}` | {pc['delta_ap']:+.4f} {ci} | {pc['bootstrap_p_two_sided']:.4f} |"
                )

    ar = payload["archived_agent_runs"]
    lines += [
        "",
        "## 8. Archived Agent Runs (Multi-Agent Team vs Single-Agent Ablation)",
        "",
        "| Run | k nominated | UC Approved hits (P@k / R@k, Fisher p) | UC Clinical hits (P@k / R@k, Fisher p) |",
        "|---|---:|---|---|",
    ]
    for label, row in ar["per_run"].items():
        ua, uc = row["uc_approved"], row["uc_clinical"]
        lines.append(
            f"| `{label}` (`{row['run_dir']}`) | {ua['k_nominated']} | "
            f"{ua['tp']} ({ua['precision_at_k']:.2f} / {ua['recall_at_k']:.3f}, p={ua['fisher_p_greater']:.4g}) | "
            f"{uc['tp']} ({uc['precision_at_k']:.2f} / {uc['recall_at_k']:.3f}, p={uc['fisher_p_greater']:.4g}) |"
        )
    tc = ar["team_consensus_2of3"]
    mc = ar["team_consensus_vs_single_mcnemar_uc_clinical"]
    lines += [
        f"| `team_consensus (>=2/3 reps)` | {tc['uc_approved']['k_nominated']} | "
        f"{tc['uc_approved']['tp']} ({tc['uc_approved']['precision_at_k']:.2f} / {tc['uc_approved']['recall_at_k']:.3f}, p={tc['uc_approved']['fisher_p_greater']:.4g}) | "
        f"{tc['uc_clinical']['tp']} ({tc['uc_clinical']['precision_at_k']:.2f} / {tc['uc_clinical']['recall_at_k']:.3f}, p={tc['uc_clinical']['fisher_p_greater']:.4g}) |",
        "",
        f"- **Paired McNemar (team consensus vs single-agent on UC clinical targets):** "
        f"team-only hits={mc['team_only_hits']} (`b={mc['b_team_only']}`), "
        f"single-only hits={mc['single_only_hits']} (`c={mc['c_single_only']}`), "
        f"exact two-sided `p={mc['mcnemar_p_two_sided']}`.",
        f"- **Statistical honesty note:** {mc['statistical_power_note']}",
        "- **Why `2026-11-28` has 0 approved UC targets:** The final 4-list decision protocol explicitly excludes already-approved UC drug targets (`first_in_class`, `known`, `repurposing`, `genetic`).",
        "",
        "## 9. 2026 Literature Context",
        "",
        *[f"- {ref}" for ref in payload["references_2026"]],
        "",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    out = run_ground_truth_benchmark(write=True)
    print(json.dumps(out["reference_sets_summary"], indent=2))
