"""M20: Dated temporal holdout evaluation (strictly frozen pre-cutoff inputs, no weight changes).

Queries only evidence records from the M19 schema v2 graph (`data/graph/kg_dated.sqlite`) satisfying:
    source_date IS NOT NULL AND source_date < '<cutoff>-01-01' AND source_date_kind != 'unknown'

DerSimonian-Laird random-effects meta-analysis is recomputed solely from the frozen pre-cutoff `omics_de`
cohorts (matching `expression.py`: BH FDR over genes with k >= 2 cohorts). Non-freezable layers
(Open Targets 26.09 tractability/drugs/genetics, MSCCR 2022, Gubatan 2026) are honestly ablated and
declared explicitly rather than leaked across cutoffs.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sqlite3
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from .config import load
from .evaluate import (
    ADVANCED,
    DEFAULT_BOOTSTRAP_REPLICATES,
    DEFAULT_SEED,
    MAX_TARGETS_PER_DRUG,
    UC,
    evaluate_group,
)
from .paths import RAW, ROOT
from .source_dates import DATED_GRAPH_DB

NON_DATABLE_PROFILES = (
    "convergence v1 (incl. literature + drugs) — requires Open Targets 26.09 drugs & literature snapshot",
    "target profile (M14) — requires Open Targets 26.09 predicted tractability & germline association snapshot",
    "target profile, tractability without ligand history — requires Open Targets 26.09 tractability snapshot",
    "tractability alone / predicted tractability alone — requires Open Targets 26.09 snapshot",
    "genetics alone (Open Targets 26.09) — single 2026 snapshot without historical GWAS freeze",
)


def dated_clinical_labels(cutoff_year: int) -> tuple[set[str], set[str], dict[str, str]]:
    """Return (post_cutoff_positives, pre_cutoff_or_incomplete_to_exclude, first_trial_iso_by_gene).

    Positives: UC Phase 2+ targets (<=5 targets/drug) whose earliest UC trial of any phase has a
    complete `studyStartDate >= <cutoff_year>-01-01` (by `trial_start`, never approval date).
    """
    cutoff_ts = pd.Timestamp(f"{cutoff_year:04d}-01-01")
    cp = pd.read_parquet(
        RAW / "extra" / "ot_clinical_precedence.parquet",
        columns=["targetId", "drugId", "clinicalStage", "studyStartDate", "diseaseFromSource"],
    )
    hg = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    n_targets = cp.groupby("drugId")["targetId"].nunique()
    r = cp[cp["diseaseFromSource"].fillna("").str.contains(UC) & (cp["drugId"].map(n_targets) <= MAX_TARGETS_PER_DRUG)].copy()
    r["gene"] = r["targetId"].map(dict(zip(hg["ensembl_gene_id"], hg["symbol"])))
    r = r.dropna(subset=["gene"])
    r["start"] = pd.to_datetime(r["studyStartDate"], errors="coerce")
    first = r.groupby("gene")["start"].min()
    incomplete = r.groupby("gene")["start"].apply(lambda s: s.isna().any())
    advanced = set(r.loc[r["clinicalStage"].isin(ADVANCED), "gene"])
    positives = {g for g in advanced if not incomplete[g] and first[g] >= cutoff_ts}
    exclude = set(r["gene"]) - positives
    first_iso = {g: first[g].strftime("%Y-%m-%d") for g in positives}
    return positives, exclude, first_iso


def _dersimonian_laird(effects: np.ndarray, ses: np.ndarray) -> tuple[float, float, float]:
    """DerSimonian-Laird random-effects pooled estimate (log2fc, se, two-sided p)."""
    v = np.maximum(ses ** 2, 1e-12)
    w = 1.0 / v
    mu_fe = float(np.sum(w * effects) / np.sum(w))
    k = len(effects)
    if k == 1:
        se = float(np.sqrt(v[0]))
        z = mu_fe / se if se > 0 else 0.0
        return mu_fe, se, float(2.0 * stats.norm.sf(abs(z)))
    q = float(np.sum(w * (effects - mu_fe) ** 2))
    c_denom = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (q - (k - 1)) / c_denom) if c_denom > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    mu_re = float(np.sum(w_re * effects) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    z = mu_re / se_re if se_re > 0 else 0.0
    return mu_re, se_re, float(2.0 * stats.norm.sf(abs(z)))


def build_dated_score_table(db_path: Path, cutoff_year: int) -> tuple[pd.DataFrame, dict[str, str], dict[str, Any]]:
    """Build strictly frozen gene-level scores using ONLY evidence with source_date < <cutoff_year>-01-01."""
    cutoff_iso = f"{cutoff_year:04d}-01-01"
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        # Strict SQL filter: non-null, strictly before cutoff, never 'unknown'
        de_rows = conn.execute(
            "SELECT id, source, source_date, source_date_kind, props FROM evidence "
            "WHERE type = 'omics_de' AND source_date IS NOT NULL AND source_date < ? AND source_date_kind != 'unknown'",
            (cutoff_iso,),
        ).fetchall()
        act_rows = conn.execute(
            "SELECT id, source, source_date, source_date_kind, props FROM evidence "
            "WHERE type = 'disease_activity' AND source_date IS NOT NULL AND source_date < ? AND source_date_kind != 'unknown'",
            (cutoff_iso,),
        ).fetchall()
        # Verify count of excluded/unknown rows for transparency
        n_unknown = conn.execute(
            "SELECT count(*) FROM evidence WHERE source_date IS NULL OR source_date_kind = 'unknown'"
        ).fetchone()[0]
    finally:
        conn.close()

    # Guardrail: zero leakage allowed
    used_dates: list[str] = []
    cohorts_used: set[str] = set()
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for r in de_rows:
        sd = r["source_date"]
        assert sd is not None and sd < cutoff_iso and r["source_date_kind"] != "unknown", f"Leakage detected: {r['id']} {sd}"
        p = json.loads(r["props"])
        contrast = str(p.get("contrast") or "")
        # Primary UC vs control contrasts only (same contrasts that feed meta.parquet)
        if contrast not in ("uc_vs_control", "inflamed_vs_control"):
            continue
        gene = str(p.get("gene") or "").upper()
        lfc = p.get("log2fc")
        padj = p.get("padj")
        pval = p.get("pvalue")
        if not gene or lfc is None or not np.isfinite(float(lfc)):
            continue
        lfc_f = float(lfc)
        # Recover SE from two-sided p-value (exact z = Phi^-1(1 - p/2)) when se is not stored on omics_de
        se_val = p.get("se")
        if se_val is not None and np.isfinite(float(se_val)) and float(se_val) > 0:
            se_f = float(se_val)
        elif pval is not None and np.isfinite(float(pval)) and 0.0 < float(pval) < 1.0 and abs(lfc_f) > 1e-8:
            z_abs = float(stats.norm.isf(max(float(pval), 1e-300) / 2.0))
            se_f = abs(lfc_f) / max(z_abs, 1e-6)
        else:
            se_f = max(abs(lfc_f), 0.5)
        used_dates.append(sd)
        coh = str(p.get("cohort") or r["source"].replace("DATASET:", "")).upper()
        cohorts_used.add(coh)
        by_gene.setdefault(gene, []).append({
            "cohort": coh,
            "log2fc": lfc_f,
            "se": se_f,
            "sig_up": bool(padj is not None and float(padj) < 0.05 and lfc_f > 0),
            "sig_down": bool(padj is not None and float(padj) < 0.05 and lfc_f < 0),
        })

    act_by_gene: dict[str, float] = {}
    act_cohorts: set[str] = set()
    for r in act_rows:
        sd = r["source_date"]
        assert sd is not None and sd < cutoff_iso and r["source_date_kind"] != "unknown", f"Leakage detected: {r['id']} {sd}"
        p = json.loads(r["props"])
        gene = str(p.get("gene") or "").upper()
        padj = p.get("padj")
        rho = p.get("spearman_rho")
        used_dates.append(sd)
        act_cohorts.add(str(p.get("cohort") or r["source"].replace("DATASET:", "")).upper())
        if gene and padj is not None and rho is not None and float(padj) < 0.05:
            act_by_gene[gene] = max(act_by_gene.get(gene, 0.0), abs(float(rho)))

    # Recompute DerSimonian-Laird meta-analysis strictly from frozen cohorts
    rows = []
    for gene in sorted(by_gene):
        entries = by_gene[gene]
        eff = np.array([e["log2fc"] for e in entries], dtype=float)
        ses = np.array([e["se"] for e in entries], dtype=float)
        mu, se, pval = _dersimonian_laird(eff, ses)
        n_up = sum(1 for e in entries if e["sig_up"])
        n_dn = sum(1 for e in entries if e["sig_down"])
        rows.append({
            "gene": gene,
            "k_cohorts": len(entries),
            "meta_log2fc": mu,
            "meta_se": se,
            "meta_pvalue": pval,
            "n_sig_up": n_up,
            "n_sig_down": n_dn,
        })
    t = pd.DataFrame(rows)
    if t.empty:
        raise RuntimeError(f"No frozen omics_de evidence found before {cutoff_iso}")

    # BH FDR over genes with k >= 2 cohorts (identical rule to expression.py; k=1 keeps estimate without pooled padj)
    t["meta_padj"] = np.nan
    k2 = t["k_cohorts"] >= 2
    if k2.any():
        t.loc[k2, "meta_padj"] = multipletests(t.loc[k2, "meta_pvalue"].to_numpy(float), method="fdr_bh")[1]

    # Exact unchanged weights from config.yaml (zero tuning)
    cfg = load()
    ccfg = cfg["convergence"]
    sw = ccfg["stream_weights"]
    prof = cfg.get("profiles") or {}
    n_frozen_cohorts = max(len(cohorts_used), 1)

    sig = (t["meta_padj"] < 0.05).fillna(False)
    t["c_expression"] = np.where(sig, (t["meta_log2fc"].abs() / ccfg["expression_cap"]).clip(upper=1.0), 0.0)
    t["c_expression_up"] = np.where(t["meta_log2fc"] > 0, t["c_expression"], 0.0)
    t["c_expression_any"] = t["c_expression"]
    same_dir = np.where(t["meta_log2fc"] > 0, t["n_sig_up"], t["n_sig_down"])
    t["c_replication"] = np.where(sig, same_dir / float(n_frozen_cohorts), 0.0)
    t["c_inflammation"] = 0.0  # MSCCR GSE193677 (2022) excluded before 2016 and 2020
    t["c_tissue_change"] = 0.0  # MSCCR + Gubatan 2026 excluded before 2016 and 2020
    t["c_genetics"] = 0.0       # Open Targets 26.09 non-freezable (ablated)
    t["c_activity"] = (t["gene"].map(act_by_gene).fillna(0.0) / 0.5).clip(upper=1.0)

    # Exact unchanged linear combinations
    t["only_expression"] = t["c_expression"]
    t["score_data_only"] = (
        sw["expression"] * t["c_expression"]
        + sw["replication"] * t["c_replication"]
        + sw["inflammation"] * t["c_inflammation"]
        + sw["genetics"] * t["c_genetics"]
    )
    tw = prof.get("target") or {"expression_up": 2.0, "tissue_change": 1.0, "genetics": 2.0, "tractability_predicted": 0.5}
    t["score_target_no_tractability"] = (
        tw.get("expression_up", 2.0) * t["c_expression_up"]
        + tw.get("tissue_change", 1.0) * t["c_tissue_change"]
        + tw.get("genetics", 2.0) * t["c_genetics"]
    )
    bw = prof.get("biomarker") or {"expression_any": 2.0, "replication": 1.0, "activity": 1.0, "inflammation": 1.0}
    t["score_biomarker"] = (
        bw.get("expression_any", 2.0) * t["c_expression_any"]
        + bw.get("replication", 1.0) * t["c_replication"]
        + bw.get("activity", 1.0) * t["c_activity"]
        + bw.get("inflammation", 1.0) * t["c_inflammation"]
    )

    scores = {
        "convergence without literature/tractability": "score_data_only",
        "expression alone": "only_expression",
        "target profile without tractability": "score_target_no_tractability",
        "biomarker profile (M14)": "score_biomarker",
    }
    meta = {
        "cutoff_year": cutoff_year,
        "cutoff_iso": cutoff_iso,
        "included_cohorts": sorted(cohorts_used),
        "n_included_cohorts": len(cohorts_used),
        "included_activity_cohorts": sorted(act_cohorts),
        "max_source_date_used": max(used_dates) if used_dates else None,
        "min_source_date_used": min(used_dates) if used_dates else None,
        "total_genes_measured_frozen": int(len(t)),
        "genes_with_k_ge_2_cohorts": int(k2.sum()),
        "unknown_evidence_excluded_globally": int(n_unknown),
    }
    assert meta["max_source_date_used"] is None or meta["max_source_date_used"] < cutoff_iso
    return t, scores, meta


def run_temporal_holdout(
    *,
    cutoffs: list[int] | None = None,
    db_path: Path = DATED_GRAPH_DB,
    n_boot: int = DEFAULT_BOOTSTRAP_REPLICATES,
    seed: int = DEFAULT_SEED,
    write: bool = False,
) -> dict[str, Any]:
    """Run strictly dated temporal holdouts for the requested cutoff years (default 2016 and 2020)."""
    cutoffs = [2016, 2020] if cutoffs is None else list(cutoffs)
    retro_path = ROOT / "evals" / "results.json"
    retro = json.loads(retro_path.read_text(encoding="utf-8")) if retro_path.exists() else {}

    out_cutoffs: dict[str, Any] = {}
    for yr in cutoffs:
        t, scores, meta = build_dated_score_table(db_path, yr)
        positives, exclude, first_iso = dated_clinical_labels(yr)
        res, paired = evaluate_group(
            t,
            scores,
            gold=positives,
            exclude=exclude,
            n_boot=n_boot,
            seed=seed,
            comparators=[
                ("target profile without tractability", "expression alone", "Frozen target profile (no tractability) vs frozen expression alone"),
                ("convergence without literature/tractability", "expression alone", "Frozen convergence (no lit/tract) vs frozen expression alone"),
            ],
            stratified=True,
        )
        # Match against retrospective evals/results.json where applicable
        retro_ref = retro.get("temporal_wide", {}) if yr == 2016 else {}
        comparison = {}
        for name, m in res.items():
            rm = retro_ref.get(name)
            comparison[name] = {
                "dated_ap": m["ap"],
                "dated_auroc": m["auroc"],
                "retrospective_ap": rm.get("ap") if rm else None,
                "retrospective_auroc": rm.get("auroc") if rm else None,
                "delta_ap_dated_minus_retro": round(m["ap"] - rm["ap"], 6) if (rm and m["ap"] is not None and rm.get("ap") is not None) else None,
                "delta_auroc_dated_minus_retro": round(m["auroc"] - rm["auroc"], 3) if (rm and m["auroc"] is not None and rm.get("auroc") is not None) else None,
            }
        pos_in_universe = sorted(positives & (set(t["gene"]) - exclude))
        n_u = int(len(t[~t["gene"].isin(exclude)]))
        out_cutoffs[str(yr)] = {
            "meta": meta,
            "n_positives_total_clinical": len(positives),
            "n_positives_in_frozen_universe": len(pos_in_universe),
            "positives_in_frozen_universe": pos_in_universe,
            "positives_first_trial_dates": {g: first_iso[g] for g in pos_in_universe},
            "universe": n_u,
            "random_baseline_ap": round(len(pos_in_universe) / n_u, 6) if n_u else None,
            "profiles": res,
            "paired_comparisons": paired,
            "vs_retrospective_2016": comparison if yr == 2016 else None,
        }

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "seed": seed,
        "bootstrap_replicates": n_boot,
        "db_used": db_path.name,
        "non_datable_profiles": list(NON_DATABLE_PROFILES),
        "cutoffs": out_cutoffs,
    }
    if write:
        (ROOT / "evals" / "temporal_holdout.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        doc_path = ROOT / "docs" / "temporal-holdout.md"
        txt = doc_path.read_text(encoding="utf-8")
        marker = "## 3. Results & Comparison Against Retrospective Benchmarks"
        idx = txt.find(marker)
        prefix = txt[:idx].rstrip() + "\n\n" if idx != -1 else txt.rstrip() + "\n\n"
        doc_path.write_text(prefix + render_markdown(payload), encoding="utf-8")
    return payload


def render_markdown(payload: dict[str, Any]) -> str:
    lines = [
        "## 3. Results & Comparison Against Retrospective Benchmarks",
        "",
        f"- **Command:** `uv run python -m ucatlas.temporal_holdout --cutoff 2016 --cutoff 2020 --write` (`seed={payload['seed']}`, `B={payload['bootstrap_replicates']}`)",
        f"- **Dated graph used:** `{payload['db_used']}` (strictly `source_date IS NOT NULL AND source_date < cutoff AND source_date_kind != 'unknown'`)",
        "",
        "### Non-Datable Profiles (Declared Honest Ablation)",
        "",
        *[f"- {p}" for p in payload["non_datable_profiles"]],
        "",
    ]
    for yr, c in payload["cutoffs"].items():
        m = c["meta"]
        lines += [
            f"### Cutoff `{yr}` (`source_date < {m['cutoff_iso']}`)",
            "",
            f"- **Frozen cohorts included ({m['n_included_cohorts']}):** `{', '.join(m['included_cohorts'])}` (activity: `{', '.join(m['included_activity_cohorts']) or 'none'}`)",
            f"- **Max `source_date` entering ranking:** `{m['max_source_date_used']}` (strictly `< {m['cutoff_iso']}`; `0` post-cutoff or `unknown` records)",
            f"- **Frozen universe:** `{c['universe']:,}` measurable genes (`{m['genes_with_k_ge_2_cohorts']:,}` with `k >= 2` cohorts; retrospective universe was `26,460`)",
            f"- **Positives (`trial_start >= {m['cutoff_iso']}`, Phase 2+ UC, in frozen universe):** `{c['n_positives_in_frozen_universe']}` of `{c['n_positives_total_clinical']}` clinical targets (`{', '.join(c['positives_in_frozen_universe'])}`)",
            f"- **Random AP baseline (prevalence):** `{c['random_baseline_ap']:.6f}`",
            "",
            "| Dated profile (unchanged `config.yaml` weights) | Universe | Positives | Random AP | Dated AP (95% CI) | Dated AUROC (95% CI) | Recall@100 | Median rank |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for name, r in c["profiles"].items():
            ap_ci = f"[{r['ap_ci95'][0]:.4f}, {r['ap_ci95'][1]:.4f}]" if r.get("ap_ci95") else "n/a"
            auc_ci = f"[{r['auroc_ci95'][0]:.3f}, {r['auroc_ci95'][1]:.3f}]" if r.get("auroc_ci95") else "n/a"
            d100 = r["recall_at_100_detail"]
            r100 = f"{d100['min_hits']}/{d100['n_gold']}" if not d100["tie_at_cutoff"] else f"{d100['min_hits']}-{d100['max_hits']}/{d100['n_gold']} (exp {d100['expected_hits']:.1f})"
            lines.append(
                f"| {name} | {r['universe']:,} | {r['n_gold']} | {r['prevalence']:.6f} | "
                f"{r['ap']:.4f} {ap_ci} | {r['auroc']:.3f} {auc_ci} | {r100} | {r['median_rank']} |"
            )

        if c.get("vs_retrospective_2016"):
            lines += [
                "",
                "#### Explicit Comparison: Strictly Dated `2016` Holdout vs Retrospective `>= 2016` (`evals/results.md`)",
                "",
                "| Profile | Dated 2016 AP | Retro ≥ 2016 AP | ΔAP (Dated − Retro) | Dated 2016 AUROC | Retro ≥ 2016 AUROC | ΔAUROC |",
                "|---|---:|---:|---:|---:|---:|---:|",
            ]
            for name, cmp in c["vs_retrospective_2016"].items():
                dap = f"{cmp['delta_ap_dated_minus_retro']:+.4f}" if cmp["delta_ap_dated_minus_retro"] is not None else "n/a"
                dauc = f"{cmp['delta_auroc_dated_minus_retro']:+.3f}" if cmp["delta_auroc_dated_minus_retro"] is not None else "n/a"
                rap = f"{cmp['retrospective_ap']:.4f}" if cmp["retrospective_ap"] is not None else "n/a"
                rauc = f"{cmp['retrospective_auroc']:.3f}" if cmp["retrospective_auroc"] is not None else "n/a"
                lines.append(
                    f"| {name} | {cmp['dated_ap']:.4f} | {rap} | {dap} | {cmp['dated_auroc']:.3f} | {rauc} | {dauc} |"
                )
        lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cutoff", type=int, action="append", dest="cutoffs", help="Cutoff year (repeatable, default: 2016 and 2020)")
    ap.add_argument("--db", type=Path, default=DATED_GRAPH_DB, help="Path to M19 schema v2 dated graph SQLite")
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED)
    ap.add_argument("--n-boot", type=int, default=DEFAULT_BOOTSTRAP_REPLICATES)
    ap.add_argument("--write", action="store_true", help="Write evals/temporal_holdout.json and update docs/temporal-holdout.md")
    args = ap.parse_args(argv)

    cutoffs = args.cutoffs or [2016, 2020]
    res = run_temporal_holdout(cutoffs=cutoffs, db_path=args.db, n_boot=args.n_boot, seed=args.seed, write=args.write)
    for yr, c in res["cutoffs"].items():
        print(f"=== Cutoff {yr} (cohorts={c['meta']['included_cohorts']}, max_date={c['meta']['max_source_date_used']}, "
              f"universe={c['universe']}, positives={c['n_positives_in_frozen_universe']}, random_ap={c['random_baseline_ap']}) ===")
        for name, m in c["profiles"].items():
            print(f"  {name:44s} AP={m['ap']:.4f} {m['ap_ci95']} | AUROC={m['auroc']:.3f} {m['auroc_ci95']} | med={m['median_rank']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
