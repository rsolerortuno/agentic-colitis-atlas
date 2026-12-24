"""B12-M56: Independent human validation pack generator + blinded agreement statistics scorer.

Prepares a complete reproducible evaluation bundle for >= 2 independent biomedical specialists:
  - Randomized, blinded cases (author/system/condition hidden) sampled with fixed seed from UC & ccRCC,
    explicitly separating prevalence-estimation sample from known-error enrichment sample.
  - Separate private answer key stored strictly outside the evaluator-facing folder.
  - Structured rubric covering 4 distinct dimensions: biological utility, claim support, numeric accuracy,
    and cohort scope.
  - Reproducible agreement statistics (raw agreement, Cohen's kappa, Gwet's AC1, Krippendorff's alpha +
    bootstrap 95% CIs) tested ONLY on isolated synthetic fixture ratings.

NEVER fabricates real human ratings, signatures, or consents. Status remains explicitly:
"paquete preparado, evaluación humana pendiente".
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import random
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from ucatlas.paths import ROOT as UC_ROOT

# the ccRCC Block 12 worktree is a sibling folder of this repository; CCRCC_CODE names another location
CCRCC_WORKTREE = Path(os.environ.get("CCRCC_CODE", UC_ROOT.parent / "ccrcc-graphrag-b12"))


def cohens_kappa(y1: list[str], y2: list[str]) -> float:
    assert len(y1) == len(y2) and len(y1) > 0
    n = len(y1)
    cats = sorted(set(y1) | set(y2))
    po = sum(1 for a, b in zip(y1, y2) if a == b) / n
    pe = sum((y1.count(c) / n) * (y2.count(c) / n) for c in cats)
    if abs(1.0 - pe) < 1e-12:
        return 1.0 if po == 1.0 else 0.0
    return (po - pe) / (1.0 - pe)


def gwets_ac1(y1: list[str], y2: list[str]) -> float:
    """Gwet's AC1 (resistant to prevalence paradox under high class imbalance)."""
    assert len(y1) == len(y2) and len(y1) > 0
    n = len(y1)
    cats = sorted(set(y1) | set(y2))
    q = len(cats)
    if q <= 1:
        return 1.0
    po = sum(1 for a, b in zip(y1, y2) if a == b) / n
    pis = [((y1.count(c) + y2.count(c)) / (2.0 * n)) for c in cats]
    pe = sum(pi * (1.0 - pi) for pi in pis) / (q - 1.0)
    if abs(1.0 - pe) < 1e-12:
        return 1.0 if po == 1.0 else 0.0
    return (po - pe) / (1.0 - pe)


def krippendorff_alpha_nominal(ratings: list[list[str | None]]) -> float:
    """Nominal Krippendorff's alpha for >= 2 raters (rows=raters, cols=items, None=missing)."""
    n_items = len(ratings[0])
    # Collect pairwise disagreements within each item
    d_o_num = 0.0
    n_total = 0
    val_counts: dict[str, int] = {}
    for j in range(n_items):
        vals = [r[j] for r in ratings if r[j] is not None]
        m = len(vals)
        if m < 2:
            continue
        n_total += m
        for v in vals:
            val_counts[v] = val_counts.get(v, 0) + 1
        dis = sum(1 for a in range(m) for b in range(m) if a != b and vals[a] != vals[b])
        d_o_num += dis / (m - 1.0)
    if n_total < 2:
        return float("nan")
    d_o = d_o_num / n_total
    d_e = sum(c * (n_total - c) for c in val_counts.values()) / (n_total * (n_total - 1.0))
    if d_e == 0.0:
        return 1.0
    return 1.0 - d_o / d_e


def score_human_ratings(
    r1_rows: list[dict[str, Any]],
    r2_rows: list[dict[str, Any]],
    *,
    n_boot: int = 1000,
    seed: int = 42,
) -> dict[str, Any]:
    """Compute raw agreement, Cohen's kappa, Gwet's AC1, Krippendorff's alpha + bootstrap 95% CIs."""
    m1 = {r["case_id"]: r for r in r1_rows}
    m2 = {r["case_id"]: r for r in r2_rows}
    shared = sorted(set(m1) & set(m2))
    dims = ("claim_support", "numeric_accuracy", "cohort_scope", "biological_utility")
    rng = np.random.default_rng(seed)
    out: dict[str, Any] = {"n_shared_cases": len(shared), "dimensions": {}}
    for dim in dims:
        y1 = [str(m1[c][dim]) for c in shared]
        y2 = [str(m2[c][dim]) for c in shared]
        raw_ag = sum(1 for a, b in zip(y1, y2) if a == b) / len(shared) if shared else float("nan")
        kap = cohens_kappa(y1, y2) if shared else float("nan")
        ac1 = gwets_ac1(y1, y2) if shared else float("nan")
        alp = krippendorff_alpha_nominal([y1, y2]) if shared else float("nan")
        # Paired bootstrap CIs over cases
        k_boots, a_boots = [], []
        idx = np.arange(len(shared))
        for _ in range(n_boot):
            samp = rng.choice(idx, size=len(shared), replace=True)
            s1 = [y1[i] for i in samp]
            s2 = [y2[i] for i in samp]
            k_boots.append(cohens_kappa(s1, s2))
            a_boots.append(gwets_ac1(s1, s2))
        out["dimensions"][dim] = {
            "raw_agreement": round(float(raw_ag), 4),
            "cohens_kappa": round(float(kap), 4),
            "cohens_kappa_ci95": [round(float(np.percentile(k_boots, 2.5)), 4), round(float(np.percentile(k_boots, 97.5)), 4)],
            "gwets_ac1": round(float(ac1), 4),
            "gwets_ac1_ci95": [round(float(np.percentile(a_boots, 2.5)), 4), round(float(np.percentile(a_boots, 97.5)), 4)],
            "krippendorff_alpha": round(float(alp), 4),
        }
    return out


def build_human_validation_pack(
    out_dir: Path | None = None,
    key_dir: Path | None = None,
    *,
    n_prevalence_uc: int = 24,
    n_prevalence_ccrcc: int = 16,
    seed: int = 20261223,
) -> dict[str, Any]:
    """Generate randomized blinded human validation pack + separate key (zero real human scores fabricated)."""
    pack_dir = out_dir or (UC_ROOT / "docs" / "block-12" / "human_validation_pack")
    priv_dir = key_dir or (UC_ROOT / "data" / "block12" / "human_validation_private")
    pack_dir.mkdir(parents=True, exist_ok=True)
    priv_dir.mkdir(parents=True, exist_ok=True)

    # Sample representative statements from UC runs/2026-11-28/findings.json and ccRCC runs/2026-11-01/findings.json
    uc_f = json.loads((UC_ROOT / "runs" / "2026-11-28" / "findings.json").read_text(encoding="utf-8"))
    cc_f = json.loads((CCRCC_WORKTREE / "runs" / "2026-11-01" / "findings.json").read_text(encoding="utf-8"))

    # Exclude the 6 historical flagged claim_check sentences from prevalence estimation; place them in separate enrichment set!
    cc_hist_p = UC_ROOT / "evals" / "claim_check.json"
    flagged_texts: set[str] = set()
    if cc_hist_p.exists():
        cch = json.loads(cc_hist_p.read_text(encoding="utf-8"))
        for item in cch.get("flagged", []):
            if isinstance(item, dict) and (item.get("statement") or item.get("text")):
                flagged_texts.add(str(item.get("statement") or item.get("text"))[:80])
            elif isinstance(item, str) and item.strip():
                flagged_texts.add(item.strip()[:80])

    uc_pool = []
    for agent_name, block in uc_f.get("agent_findings", {}).items():
        for x in block.get("findings", []):
            txt = x.get("statement") or x.get("text") or ""
            if txt and txt[:80] not in flagged_texts:
                uc_pool.append({"disease": "uc", "source_condition": f"uc_agent_{agent_name}", "gene": x.get("gene"), "statement": txt, "evidence_ids": x.get("evidence_ids", []), "set_type": "prevalence_estimation"})

    cc_pool = []
    for agent_name, block in cc_f.get("agent_findings", {}).items():
        for x in block.get("findings", []):
            txt = x.get("statement") or x.get("text") or ""
            if txt:
                cc_pool.append({"disease": "ccrcc", "source_condition": f"ccrcc_agent_{agent_name}", "gene": x.get("gene"), "statement": txt, "evidence_ids": x.get("evidence_ids", []), "set_type": "prevalence_estimation"})

    rng = random.Random(seed)
    samp_uc = rng.sample(uc_pool, min(n_prevalence_uc, len(uc_pool)))
    samp_cc = rng.sample(cc_pool, min(n_prevalence_ccrcc, len(cc_pool)))

    # Separate known-error enrichment set (kept strictly distinct from prevalence estimation!)
    enrichment = []
    for idx, t_snip in enumerate(sorted(flagged_texts)[:6], start=1):
        enrichment.append({"disease": "uc", "source_condition": "uc_historical_flagged_enrichment", "gene": None, "statement": t_snip, "evidence_ids": [], "set_type": "known_error_enrichment_separate"})

    all_items = samp_uc + samp_cc + enrichment
    rng.shuffle(all_items)

    blinded_cases = []
    private_key = []
    for i, item in enumerate(all_items, start=1):
        cid = f"HV_{i:03d}"
        blinded_cases.append({
            "case_id": cid,
            "disease_domain": "Ulcerative colitis" if item["disease"] == "uc" else "Clear cell renal cell carcinoma",
            "gene": item["gene"],
            "statement": item["statement"],
            "cited_evidence_ids": item["evidence_ids"],
        })
        private_key.append({
            "case_id": cid,
            "disease": item["disease"],
            "source_condition": item["source_condition"],
            "set_type": item["set_type"],
        })

    # Write evaluator-facing blinded JSON + CSV scoring sheet
    (pack_dir / "blinded_cases.json").write_text(json.dumps(blinded_cases, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    with (pack_dir / "scoring_form_template.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["case_id", "evaluator_id", "claim_support", "numeric_accuracy", "cohort_scope", "biological_utility", "notes"])
        for c in blinded_cases:
            w.writerow([c["case_id"], "", "", "", "", "", ""])

    # Write private key outside evaluator folder
    (priv_dir / "blinded_key_DO_NOT_SHARE_WITH_RATERS.json").write_text(json.dumps(private_key, indent=2) + "\n", encoding="utf-8")

    # Smoke-test agreement calculation on isolated synthetic fixture ratings (clearly labeled synthetic!)
    synth_r1, synth_r2 = [], []
    srng = random.Random(99)
    for c in blinded_cases:
        sup = srng.choice(["supported", "supported", "supported", "not_in_evidence", "contradicted"])
        synth_r1.append({"case_id": c["case_id"], "claim_support": sup, "numeric_accuracy": "exact", "cohort_scope": "accurate", "biological_utility": srng.choice(["high", "medium", "low"])})
        synth_r2.append({"case_id": c["case_id"], "claim_support": sup if srng.random() > 0.1 else "not_in_evidence", "numeric_accuracy": "exact", "cohort_scope": "accurate", "biological_utility": srng.choice(["high", "medium", "low"])})
    synth_check = score_human_ratings(synth_r1, synth_r2, n_boot=500, seed=42)

    manifest = {
        "milestone": "B12-M56",
        "status": "paquete preparado, evaluacion humana pendiente",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "real_human_reviews_received": 0,
        "historical_context_preserved": {
            "deterministic_verifier_2026_11_28": "0/140 automated rule failures",
            "llm_assisted_reader_2026_11_28": "6/677 atomic claims flagged as absent from cited evidence",
            "note": "Neither automated check substitutes for independent human specialist review.",
        },
        "n_prevalence_cases_uc": len(samp_uc),
        "n_prevalence_cases_ccrcc": len(samp_cc),
        "n_enrichment_cases_separate": len(enrichment),
        "total_blinded_cases": len(blinded_cases),
        "blinded_cases_sha256": hashlib.sha256((pack_dir / "blinded_cases.json").read_bytes()).hexdigest(),
        "synthetic_pipeline_smoke_test_ONLY": synth_check,
        "import_and_score_command": "uv run python -m ucatlas.block12.human_pack_m56 --score-csv rater1.csv rater2.csv",
    }
    (UC_ROOT / "docs" / "block-12" / "artifacts" / "m56_human_pack_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--score-csv", nargs=2, metavar=("RATER1_CSV", "RATER2_CSV"))
    args = ap.parse_args()
    if args.score_csv:
        r1 = list(csv.DictReader(Path(args.score_csv[0]).open(encoding="utf-8")))
        r2 = list(csv.DictReader(Path(args.score_csv[1]).open(encoding="utf-8")))
        print(json.dumps(score_human_ratings(r1, r2), indent=2))
    else:
        m = build_human_validation_pack()
        print("M56 status:", m["status"], "| total cases:", m["total_blinded_cases"], "| synth kappa:", m["synthetic_pipeline_smoke_test_ONLY"]["dimensions"]["claim_support"]["cohens_kappa"])
