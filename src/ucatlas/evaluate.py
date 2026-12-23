"""M8 / Phase 2: retrospective ranking evaluation against clinical references (deterministic, no LLM).

Primary metric: tie-aware step-function Average Precision (AP) with stratified paired bootstrap 95% CI.
Secondary metrics: midrank AUROC (95% CI), tie-aware Recall@100 / Recall@500 (exact counts, with [min, max]
and proportional expected hits when a tie straddles the cutoff), and midrank median rank.

Notes on interpretation:
- Genes without a UC clinical label are unlabeled (untested), not confirmed negatives.
- Prevalence (n_gold / universe) is the random-ranking AP baseline and is reported for every reference set.
- Step-function AP groups tied scores at each threshold and differs from trapezoidal PR-AUC (which linearly
  interpolates across tied/sparse thresholds and can overestimate performance).
- Temporal subsets are retrospective (features were not frozen at the cutoff): the 2018 subset (n = 4) is
  purely descriptive and the 2016 expansion (n = 20) is exploratory retrospective.
"""
from __future__ import annotations

import json
import re

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from .config import load
from .paths import PROCESSED, RAW

UC = re.compile(r"ulcerative colitis", re.I)
ADVANCED = {"PHASE_2", "PHASE_2_3", "PHASE_3", "PHASE_4", "APPROVAL"}
CUTOFF = "2018-01-01"
CUTOFF_WIDE = "2016-01-01"
MAX_TARGETS_PER_DRUG = 5
METHOD_VERSION = "phase2_tie_aware_ap_v1"
DEFAULT_BOOTSTRAP_REPLICATES = 2000
DEFAULT_SEED = 42

# Pre-specified paired ΔAP comparators (defined before recomputation).
PAIRED_COMPARATORS: list[tuple[str, str, str]] = [
    ("target profile (M14)", "expression alone",
     "Multi-modal target profile (no direct drug history) vs expression alone"),
    ("target profile (M14)", "predicted tractability alone",
     "Multi-modal target profile vs predicted tractability alone"),
    ("target profile (M14)", "target profile without tractability",
     "Incremental effect of predicted tractability inside target profile"),
    ("target profile, tractability without ligand history",
     "predicted tractability without ligand history, alone",
     "Multi-modal target profile vs predicted tractability after removing ligand history"),
    ("convergence v1 (incl. literature + drugs)", "convergence without literature/tractability",
     "Circularity check: literature + drug history added to convergence v1"),
    ("convergence v1 (incl. literature + drugs)", "target profile (M14)",
     "Circular convergence v1 vs target profile without direct clinical drug history"),
]

# Source dependence and circularity metadata for each evaluated score.
CIRCULARITY_NOTES: dict[str, dict[str, str]] = {
    "convergence v1 (incl. literature + drugs)": {
        "uses_drug_history": "yes (direct Open Targets clinical precedence + tractability)",
        "uses_literature": "yes (UC PubMed/PubTator literature stream)",
        "circularity": "high (partly circular against UC clinical targets)",
    },
    "convergence without literature/tractability": {
        "uses_drug_history": "no",
        "uses_literature": "no",
        "circularity": "low (omics + genetics only; retrospective data)",
    },
    "expression alone": {
        "uses_drug_history": "no",
        "uses_literature": "no",
        "circularity": "low (8 bulk UC biopsy cohorts)",
    },
    "genetics alone": {
        "uses_drug_history": "no",
        "uses_literature": "no",
        "circularity": "low (UC GWAS / eQTL / pQTL MR; retrospective)",
    },
    "tractability alone": {
        "uses_drug_history": "yes (direct clinical drug/ligand tractability)",
        "uses_literature": "indirect (curated druggability)",
        "circularity": "high (clinical targets are druggable by construction)",
    },
    "target profile (M14)": {
        "uses_drug_history": "no direct UC drug history; predicted tractability includes ligand history",
        "uses_literature": "no",
        "circularity": "moderate (indirect ligand-history leakage via predicted tractability)",
    },
    "target profile without tractability": {
        "uses_drug_history": "no",
        "uses_literature": "no",
        "circularity": "low (omics + cell/spatial + genetics only)",
    },
    "predicted tractability alone": {
        "uses_drug_history": "indirect (predicted small-molecule/antibody buckets include ligand history)",
        "uses_literature": "indirect",
        "circularity": "moderate (druggability confounding; discrete tied buckets)",
    },
    "biomarker profile (M14)": {
        "uses_drug_history": "no",
        "uses_literature": "no",
        "circularity": "low (expression/cell/activity features; not designed for target druggability)",
    },
    "target profile, tractability without ligand history": {
        "uses_drug_history": "no (ligand history stripped from predicted tractability)",
        "uses_literature": "no",
        "circularity": "low-to-moderate (structural/sequence tractability only)",
    },
    "predicted tractability without ligand history, alone": {
        "uses_drug_history": "no (ligand history stripped)",
        "uses_literature": "no",
        "circularity": "low-to-moderate (discrete tied buckets; druggability confounding remains)",
    },
}


def clinical_targets() -> pd.DataFrame:
    cp = pd.read_parquet(RAW / "extra" / "ot_clinical_precedence.parquet",
                         columns=["targetId", "drugId", "clinicalReportId", "clinicalStage", "studyStartDate",
                                  "diseaseFromSource"])
    hg = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    symbols = dict(zip(hg["ensembl_gene_id"], hg["symbol"]))
    n_targets = cp.groupby("drugId")["targetId"].nunique()
    r = cp[cp["diseaseFromSource"].fillna("").str.contains(UC)].copy()
    r["gene"] = r["targetId"].map(symbols)
    r["start"] = pd.to_datetime(r["studyStartDate"], errors="coerce")
    dates = r.dropna(subset=["gene"]).groupby("gene").agg(first_trial=("start", "min"),
                                                          date_incomplete=("start", lambda s: s.isna().any()))
    eligible = r[r["clinicalStage"].isin(ADVANCED) & (r["drugId"].map(n_targets) <= MAX_TARGETS_PER_DRUG)]
    g = eligible.dropna(subset=["gene"]).groupby("gene").agg(
        trials=("clinicalReportId", "nunique"), drugs=("drugId", "nunique"),
        approved=("clinicalStage", lambda s: "APPROVAL" in set(s)))
    g = g[(g["trials"] >= 2) | g["approved"]].join(dates)
    g["holdout"] = (g["first_trial"] >= pd.Timestamp(CUTOFF)) & ~g["date_incomplete"]
    return g.reset_index()


def temporal_targets() -> tuple[set[str], set[str]]:
    """Wider temporal set: (new targets with first UC trial >= CUTOFF_WIDE, earlier UC targets to exclude)."""
    cp = pd.read_parquet(RAW / "extra" / "ot_clinical_precedence.parquet",
                         columns=["targetId", "drugId", "clinicalStage", "studyStartDate", "diseaseFromSource"])
    hg = pd.read_csv(RAW / "hgnc_complete_set.txt", sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    n_targets = cp.groupby("drugId")["targetId"].nunique()
    r = cp[cp["diseaseFromSource"].fillna("").str.contains(UC) & (cp["drugId"].map(n_targets) <= MAX_TARGETS_PER_DRUG)].copy()
    r["gene"] = r["targetId"].map(dict(zip(hg["ensembl_gene_id"], hg["symbol"])))
    r = r.dropna(subset=["gene"])
    r["start"] = pd.to_datetime(r["studyStartDate"], errors="coerce")
    first = r.groupby("gene")["start"].min()
    incomplete = r.groupby("gene")["start"].apply(lambda x: x.isna().any())
    advanced = set(r.loc[r["clinicalStage"].isin(ADVANCED), "gene"])
    new = {g for g in advanced if not incomplete[g] and first[g] >= pd.Timestamp(CUTOFF_WIDE)}
    earlier = set(r["gene"]) - new
    return new, earlier


def _group_by_score_desc(score: np.ndarray) -> tuple[np.ndarray, int]:
    """Map scores to descending distinct threshold indices 0..m-1 (permutation-invariant)."""
    s = np.asarray(score, dtype=float)
    uniq, inv = np.unique(-s, return_inverse=True)
    return inv, len(uniq)


def _ap_and_auroc_from_group_counts(p: np.ndarray, u: np.ndarray) -> tuple[float, float]:
    """Compute exact step-function AP and midrank AUROC from per-threshold positive/unlabeled counts."""
    total_p = float(p.sum())
    total_u = float(u.sum())
    if total_p <= 0:
        return float("nan"), float("nan")
    tp = np.cumsum(p)
    tot = np.cumsum(p + u)
    active = tot > 0
    ap = float(np.sum(p[active] * (tp[active] / tot[active])) / total_p)
    if total_u <= 0:
        return ap, float("nan")
    # Unlabeled strictly below each threshold j = total_u - cumsum(u)[j]
    u_below = total_u - np.cumsum(u)
    auc = float(np.sum(p * (u_below + 0.5 * u)) / (total_p * total_u))
    return ap, auc


def average_precision(score: np.ndarray, gold: np.ndarray) -> float:
    """Exact tie-aware step-function Average Precision (matches sklearn.metrics.average_precision_score).

    Groups identical scores at each threshold: AP = sum_j (R_j - R_{j-1}) * P_j.
    Returns NaN when there are no positive labels. Invariant to row permutation.
    """
    s = np.asarray(score, dtype=float)
    g = np.asarray(gold, dtype=bool)
    if s.size == 0 or not np.any(g):
        return float("nan")
    inv, m = _group_by_score_desc(s)
    p = np.bincount(inv, weights=g.astype(float), minlength=m)
    u = np.bincount(inv, weights=(~g).astype(float), minlength=m)
    ap, _ = _ap_and_auroc_from_group_counts(p, u)
    return ap


def pr_auc_trapezoid(score: np.ndarray, gold: np.ndarray) -> float:
    """Trapezoidal area under the grouped precision-recall curve (diagnostic only; not primary AP).

    Linearly interpolates between adjacent threshold recall points, which overestimates precision
    across tied/sparse thresholds compared to step-function AP.
    """
    s = np.asarray(score, dtype=float)
    g = np.asarray(gold, dtype=bool)
    total_p = int(g.sum())
    if s.size == 0 or total_p == 0:
        return float("nan")
    inv, m = _group_by_score_desc(s)
    p = np.bincount(inv, weights=g.astype(float), minlength=m)
    tot = np.bincount(inv, minlength=m).astype(float)
    tp = np.cumsum(p)
    k = np.cumsum(tot)
    recall = np.concatenate(([0.0], tp / total_p))
    precision = np.concatenate(([1.0], tp / k))
    return float(np.trapezoid(precision, recall))


def auroc(score: np.ndarray, gold: np.ndarray) -> float:
    """Exact tie-aware AUROC using midranks (Mann-Whitney U). Invariant to row permutation."""
    s = np.asarray(score, dtype=float)
    g = np.asarray(gold, dtype=bool)
    n_pos = int(g.sum())
    n_neg = int((~g).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(s, method="average")
    return float((ranks[g].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def midranks_desc(score: np.ndarray) -> np.ndarray:
    """1-based descending midranks (highest score = 1; tied scores share average rank)."""
    s = np.asarray(score, dtype=float)
    return s.size + 1.0 - rankdata(s, method="average")


def recall_at_k(score: np.ndarray, gold: np.ndarray, k: int) -> dict:
    """Tie-aware Recall@k returning exact hits and [min, max, expected] when a tie straddles k.

    Invariant to row permutation. When no tie straddles cutoff k, min == max == expected.
    """
    s = np.asarray(score, dtype=float)
    g = np.asarray(gold, dtype=bool)
    n_gold = int(g.sum())
    n_total = int(s.size)
    if n_gold == 0 or n_total == 0 or k <= 0:
        return {
            "k": k, "n_gold": n_gold, "tie_at_cutoff": False, "tie_group_size": 0,
            "strict_hits": 0, "min_hits": 0, "max_hits": 0, "expected_hits": float("nan"),
            "min": float("nan"), "max": float("nan"), "expected": float("nan"),
        }
    k_eff = min(k, n_total)
    inv, m = _group_by_score_desc(s)
    p = np.bincount(inv, weights=g.astype(int), minlength=m).astype(int)
    c = np.bincount(inv, minlength=m).astype(int)
    cum_c = np.cumsum(c)
    # First threshold group whose cumulative count reaches or exceeds k_eff
    idx = int(np.searchsorted(cum_c, k_eff, side="left"))
    p_above = int(p[:idx].sum())
    c_above = int(cum_c[idx - 1]) if idx > 0 else 0
    rem = k_eff - c_above
    c_tie = int(c[idx])
    p_tie = int(p[idx])
    u_tie = c_tie - p_tie
    if rem == c_tie:
        tie_at_cutoff = False
        min_hits = max_hits = p_above + p_tie
        exp_hits = float(min_hits)
        tie_size = 0
    else:
        tie_at_cutoff = True
        min_hits = p_above + max(0, rem - u_tie)
        max_hits = p_above + min(rem, p_tie)
        exp_hits = float(p_above + p_tie * (rem / c_tie))
        tie_size = c_tie
    return {
        "k": k,
        "n_gold": n_gold,
        "tie_at_cutoff": tie_at_cutoff,
        "tie_group_size": tie_size,
        "strict_hits": p_above if tie_at_cutoff else min_hits,
        "min_hits": int(min_hits),
        "max_hits": int(max_hits),
        "expected_hits": round(exp_hits, 4),
        "min": round(min_hits / n_gold, 6),
        "max": round(max_hits / n_gold, 6),
        "expected": round(exp_hits / n_gold, 6),
    }


def _bootstrap_weights(n_pos: int, n_neg: int, n_boot: int, seed: int, stratified: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Generate shared bootstrap multiplicity matrices (n_boot x n_pos, n_boot x n_neg) for paired resampling."""
    rng = np.random.default_rng(seed)
    if stratified:
        w_pos = rng.multinomial(n_pos, np.full(n_pos, 1.0 / n_pos), size=n_boot).astype(float) if n_pos > 0 else np.zeros((n_boot, 0))
        w_neg = rng.multinomial(n_neg, np.full(n_neg, 1.0 / n_neg), size=n_boot).astype(float) if n_neg > 0 else np.zeros((n_boot, 0))
        return w_pos, w_neg
    n_tot = n_pos + n_neg
    w_all = rng.multinomial(n_tot, np.full(n_tot, 1.0 / n_tot), size=n_boot).astype(float) if n_tot > 0 else np.zeros((n_boot, 0))
    return w_all[:, :n_pos], w_all[:, n_pos:]


def _bootstrap_distributions(
    score: np.ndarray,
    gold: np.ndarray,
    w_pos: np.ndarray,
    w_neg: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Fast exact weighted-group bootstrap of AP and midrank AUROC (identical to full resampling)."""
    s = np.asarray(score, dtype=float)
    g = np.asarray(gold, dtype=bool)
    n_boot = w_pos.shape[0]
    if not np.any(g) or not np.any(~g):
        return np.full(n_boot, np.nan), np.full(n_boot, np.nan)
    inv, m = _group_by_score_desc(s)
    inv_pos = inv[g]
    inv_neg = inv[~g]
    ap_dist = np.empty(n_boot, dtype=float)
    auc_dist = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        p = np.bincount(inv_pos, weights=w_pos[b], minlength=m)
        u = np.bincount(inv_neg, weights=w_neg[b], minlength=m)
        ap_b, auc_b = _ap_and_auroc_from_group_counts(p, u)
        ap_dist[b] = ap_b
        auc_dist[b] = auc_b
    return ap_dist, auc_dist


def _ci95(arr: np.ndarray, digits: int = 6) -> list[float] | None:
    valid = arr[np.isfinite(arr)]
    if valid.size == 0:
        return None
    return [round(float(np.percentile(valid, 2.5)), digits), round(float(np.percentile(valid, 97.5)), digits)]


def evaluate_group(
    t: pd.DataFrame,
    scores: dict[str, str],
    gold: set[str],
    exclude: set[str] | None = None,
    n_boot: int = DEFAULT_BOOTSTRAP_REPLICATES,
    seed: int = DEFAULT_SEED,
    comparators: list[tuple[str, str, str]] | None = None,
    stratified: bool = True,
) -> tuple[dict[str, dict], list[dict]]:
    """Evaluate all scores on a shared gene universe using paired bootstrap replicates."""
    d = t[~t["gene"].isin(exclude or set())].sort_values("gene", kind="mergesort").reset_index(drop=True)
    genes = d["gene"].to_numpy()
    g = d["gene"].isin(gold).to_numpy()
    n_pos = int(g.sum())
    n_neg = int((~g).sum())
    n_tot = int(len(d))
    prevalence = round(n_pos / n_tot, 6) if n_tot else float("nan")
    w_pos, w_neg = _bootstrap_weights(n_pos, n_neg, n_boot=n_boot, seed=seed, stratified=stratified)

    results: dict[str, dict] = {}
    ap_boots: dict[str, np.ndarray] = {}
    for label, col in scores.items():
        s = d[col].to_numpy(float)
        ap_val = average_precision(s, g)
        ap_trap = pr_auc_trapezoid(s, g)
        auc_val = auroc(s, g)
        ap_dist, auc_dist = _bootstrap_distributions(s, g, w_pos, w_neg)
        ap_boots[label] = ap_dist

        r100 = recall_at_k(s, g, 100)
        r500 = recall_at_k(s, g, 500)
        ranks = midranks_desc(s)
        med_rank = round(float(np.median(ranks[g])), 1) if n_pos else None
        if med_rank is not None and med_rank.is_integer():
            med_rank = int(med_rank)

        # Deterministic top_hits strictly within top 100 (ties ordered alphabetically by gene for reproducibility).
        order = np.lexsort((genes, -s))
        strict_cutoff = s[order[min(99, n_tot - 1)]] if n_tot else float("nan")
        strict_hits_genes = sorted(genes[g & (s > strict_cutoff)].tolist())
        top_hits = [str(genes[i]) for i in order[:100] if g[i]][:15]
        # Count distinct score groups to expose heavy discretization/ties transparently
        n_unique = int(np.unique(s).size)

        results[label] = {
            "n_gold": n_pos,
            "universe": n_tot,
            "prevalence": prevalence,
            "n_unique_scores": n_unique,
            "ap": round(ap_val, 6) if np.isfinite(ap_val) else None,
            "ap_ci95": _ci95(ap_dist, 6),
            "ap_fold_over_prevalence": round(ap_val / prevalence, 2) if (np.isfinite(ap_val) and prevalence > 0) else None,
            "pr_auc_trapezoid": round(ap_trap, 6) if np.isfinite(ap_trap) else None,
            "auroc": round(auc_val, 3) if np.isfinite(auc_val) else None,
            "auroc_unrounded": round(auc_val, 6) if np.isfinite(auc_val) else None,
            "auroc_ci95": _ci95(auc_dist, 3),
            "auroc_ci95_unrounded": _ci95(auc_dist, 6),
            "recall_at_100": round(r100["expected"], 3) if np.isfinite(r100["expected"]) else None,
            "recall_at_100_detail": r100,
            "recall_at_500": round(r500["expected"], 3) if np.isfinite(r500["expected"]) else None,
            "recall_at_500_detail": r500,
            "median_rank": med_rank,
            "fold_enrichment_at_100": round(r100["expected"] / (100 / n_tot), 1) if (n_pos and n_tot and np.isfinite(r100["expected"])) else None,
            "top_hits": top_hits,
            "strict_top100_hits_count": len(strict_hits_genes),
        }

    paired: list[dict] = []
    for a, b, note in (comparators or []):
        if a in results and b in results and results[a]["ap"] is not None and results[b]["ap"] is not None:
            diff_pt = float(results[a]["ap"] - results[b]["ap"])
            diff_dist = ap_boots[a] - ap_boots[b]
            valid = diff_dist[np.isfinite(diff_dist)]
            p_two = float(2.0 * min(np.mean(valid <= 0.0), np.mean(valid >= 0.0))) if valid.size else float("nan")
            paired.append({
                "score_a": a,
                "score_b": b,
                "description": note,
                "ap_a": results[a]["ap"],
                "ap_b": results[b]["ap"],
                "delta_ap": round(diff_pt, 6),
                "delta_ap_ci95": _ci95(diff_dist, 6),
                "prob_a_gt_b": round(float(np.mean(valid > 0.0)), 4) if valid.size else None,
                "bootstrap_p_two_sided": round(min(1.0, p_two), 4) if np.isfinite(p_two) else None,
            })
    return results, paired


def metrics(
    t: pd.DataFrame,
    col: str,
    gold: set[str],
    exclude: set[str] | None = None,
    seed: int = DEFAULT_SEED,
    n_boot: int = DEFAULT_BOOTSTRAP_REPLICATES,
) -> dict:
    """Single-score convenience wrapper around evaluate_group (tie-aware, permutation-invariant)."""
    res, _ = evaluate_group(t, {col: col}, gold, exclude=exclude, n_boot=n_boot, seed=seed)
    return res[col]


def build_score_table() -> tuple[pd.DataFrame, dict[str, str]]:
    """Build the gene-level deterministic score table with NO random tie-breaking noise."""
    from .integrate import compute
    t = compute()
    sw = load()["convergence"]["stream_weights"]
    t["score_data_only"] = t["score"] - sw["literature"] * t["c_literature"] - sw["tractability"] * t["c_tractability"]
    # No tie-breaking noise added to single-stream scores.
    for k in ("expression", "genetics", "tractability"):
        t[f"only_{k}"] = t[f"c_{k}"]
    if load().get("profiles") and (PROCESSED / "activity.parquet").exists():
        from .profiles import components
        t = components(t)
        prof = load()["profiles"]
        for name, w in prof.items():
            t[f"score_{name}"] = sum(wt * t[f"c_{k}"] for k, wt in w.items())
        tw = dict(prof["target"])
        t["score_target_no_tractability"] = t["score_target"] - tw.get("tractability_predicted", 0) * t["c_tractability_predicted"]
        t["only_tractability_predicted"] = t["c_tractability_predicted"]
        t["only_tractability_no_ligand"] = t["c_tractability_predicted_no_ligand"]
        t["score_target_no_ligand"] = (
            t["score_target"]
            - tw.get("tractability_predicted", 0) * t["c_tractability_predicted"]
            + tw.get("tractability_predicted", 0) * t["c_tractability_predicted_no_ligand"]
        )
    scores = {
        "convergence v1 (incl. literature + drugs)": "score",
        "convergence without literature/tractability": "score_data_only",
        "expression alone": "only_expression",
        "genetics alone": "only_genetics",
        "tractability alone": "only_tractability",
    }
    if "score_target" in t:
        scores.update({
            "target profile (M14)": "score_target",
            "target profile without tractability": "score_target_no_tractability",
            "predicted tractability alone": "only_tractability_predicted",
            "biomarker profile (M14)": "score_biomarker",
            "target profile, tractability without ligand history": "score_target_no_ligand",
            "predicted tractability without ligand history, alone": "only_tractability_no_ligand",
        })
    return t, scores


def _legacy_noise_vs_lexsort_audit(t: pd.DataFrame, scores: dict[str, str], gold: set[str], exclude: set[str] | None = None) -> list[dict]:
    """Measure the two legacy bugs separately: (A) 1e-9 noise on only_* columns, (B) random lexsort tie-breaking."""
    d = t[~t["gene"].isin(exclude or set())].copy()
    g = d["gene"].isin(gold).to_numpy()
    noise = np.random.default_rng(0).random(len(t)) * 1e-9
    t_idx = d.index.to_numpy()
    rows = []
    noisy_cols = {"only_expression", "only_genetics", "only_tractability",
                  "only_tractability_predicted", "only_tractability_no_ligand"}
    for label, col in scores.items():
        s_clean = d[col].to_numpy(float)
        has_legacy_noise = col in noisy_cols
        s_noisy = s_clean + noise[t_idx] if has_legacy_noise else s_clean

        ap_clean = average_precision(s_clean, g)
        ap_noisy = average_precision(s_noisy, g)
        auc_clean = auroc(s_clean, g)
        auc_noisy = auroc(s_noisy, g)

        r100_clean = recall_at_k(s_clean, g, 100)
        # Legacy single-draw random lexsort on noisy scores (seed=3 -> seed+1=4 as in af36c9c)
        order_legacy = np.lexsort((np.random.default_rng(4).random(len(s_noisy)), -s_noisy))
        rank_legacy = np.empty(len(s_noisy), int)
        rank_legacy[order_legacy] = np.arange(1, len(s_noisy) + 1)
        legacy_hits = int((rank_legacy[g] <= 100).sum())
        # Legacy single-draw random lexsort on CLEAN scores (isolates lexsort effect alone)
        order_clean_lex = np.lexsort((np.random.default_rng(4).random(len(s_clean)), -s_clean))
        rank_clean_lex = np.empty(len(s_clean), int)
        rank_clean_lex[order_clean_lex] = np.arange(1, len(s_clean) + 1)
        clean_lex_hits = int((rank_clean_lex[g] <= 100).sum())

        rows.append({
            "score": label,
            "had_legacy_noise": has_legacy_noise,
            "ap_clean": round(ap_clean, 6),
            "ap_with_legacy_noise": round(ap_noisy, 6),
            "ap_noise_delta": round(ap_clean - ap_noisy, 6),
            "auroc_clean": round(auc_clean, 6),
            "auroc_with_legacy_noise": round(auc_noisy, 6),
            "auroc_noise_delta": round(auc_clean - auc_noisy, 6),
            "tie_at_100": r100_clean["tie_at_cutoff"],
            "tie_group_size_at_100": r100_clean["tie_group_size"],
            "hits100_legacy_noise_and_lexsort": legacy_hits,
            "hits100_clean_with_lexsort_seed4": clean_lex_hits,
            "hits100_min": r100_clean["min_hits"],
            "hits100_expected": r100_clean["expected_hits"],
            "hits100_max": r100_clean["max_hits"],
        })
    return rows


def run(n_boot: int = DEFAULT_BOOTSTRAP_REPLICATES, seed: int = DEFAULT_SEED) -> dict:
    t, scores = build_score_table()
    clin = clinical_targets()
    allc, hold = set(clin["gene"]), set(clin.loc[clin["holdout"], "gene"])
    pre = allc - hold
    wide, earlier = temporal_targets()

    clin_res, clin_paired = evaluate_group(t, scores, allc, exclude=None, n_boot=n_boot, seed=seed,
                                           comparators=PAIRED_COMPARATORS, stratified=True)
    hold_res, hold_paired = evaluate_group(t, scores, hold, exclude=pre, n_boot=n_boot, seed=seed,
                                           comparators=PAIRED_COMPARATORS, stratified=True)
    wide_res, wide_paired = evaluate_group(t, scores, wide, exclude=earlier | (allc - wide), n_boot=n_boot, seed=seed,
                                           comparators=PAIRED_COMPARATORS, stratified=True)

    # Sensitivity check on primary clinical_targets: unstratified bootstrap & alternate seed
    sens_unstrat, sens_unstrat_paired = evaluate_group(t, scores, allc, exclude=None, n_boot=n_boot, seed=seed,
                                                       comparators=PAIRED_COMPARATORS[:2], stratified=False)
    sens_seed, _ = evaluate_group(t, scores, allc, exclude=None, n_boot=n_boot, seed=seed + 100,
                                  comparators=None, stratified=True)

    out = {
        "methodology": {
            "version": METHOD_VERSION,
            "primary_metric": "tie-aware step-function Average Precision (AP)",
            "secondary_metrics": ["midrank AUROC", "tie-aware Recall@100 (min/expected/max)", "midrank median rank"],
            "ap_vs_trapezoid_note": "Step-function AP groups tied scores at each threshold (matching sklearn average_precision_score) and avoids trapezoidal linear-interpolation overestimation across tied/sparse thresholds.",
            "bootstrap": {
                "type": "stratified paired bootstrap over identical resampled gene units (preserving exact positive/unlabeled counts and prevalence)",
                "replicates": n_boot,
                "seed": seed,
                "unit_of_resampling": "gene (with shared indices across all evaluated scores per replicate)",
                "independence_caveat": "Genes in shared pathways/cohorts are not fully independent; genes without a UC clinical label are unlabeled (untested), not confirmed negatives.",
                "sensitivity": {
                    "unstratified_full_universe_target_profile_ap_ci95": sens_unstrat["target profile (M14)"]["ap_ci95"],
                    "unstratified_delta_target_vs_expr_ci95": sens_unstrat_paired[0]["delta_ap_ci95"],
                    "alt_seed_142_target_profile_ap_ci95": sens_seed["target profile (M14)"]["ap_ci95"],
                },
            },
            "temporal_status": {
                "temporal_holdout": "descriptive only (n = 4, first UC trial >= 2018; retrospective, inputs not frozen at cutoff)",
                "temporal_wide": "exploratory retrospective (n = 20, first UC trial >= 2016; retrospective, inputs not frozen at cutoff)",
            },
            "circularity": CIRCULARITY_NOTES,
        },
        "gold_sets": {
            "uc_clinical_targets": sorted(allc),
            "temporal_holdout_targets": sorted(hold),
            "cutoff": CUTOFF,
            "temporal_wide_targets": sorted(wide),
            "cutoff_wide": CUTOFF_WIDE,
        },
        "clinical_targets": clin_res,
        "temporal_holdout": hold_res,
        "temporal_wide": wide_res,
        "paired_comparisons": {
            "clinical_targets": clin_paired,
            "temporal_holdout": hold_paired,
            "temporal_wide": wide_paired,
        },
        "legacy_audit": {
            "clinical_targets": _legacy_noise_vs_lexsort_audit(t, scores, allc),
            "temporal_wide": _legacy_noise_vs_lexsort_audit(t, scores, wide, exclude=earlier | (allc - wide)),
        },
        "clinical_table": json.loads(clin.assign(first_trial=clin["first_trial"].dt.strftime("%Y-%m-%d")).to_json(orient="records")),
    }
    (PROCESSED.parents[1] / "evals").mkdir(exist_ok=True)
    (PROCESSED.parents[1] / "evals" / "results.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    return out


if __name__ == "__main__":
    r = run()
    print(len(r["gold_sets"]["uc_clinical_targets"]), "clinical targets;",
          len(r["gold_sets"]["temporal_holdout_targets"]), "after", CUTOFF)
    print(len(r["gold_sets"]["temporal_wide_targets"]), "after", CUTOFF_WIDE, "(wide):",
          r["gold_sets"]["temporal_wide_targets"])
    for key in ("clinical_targets", "temporal_holdout", "temporal_wide"):
        print(key)
        for k, v in r[key].items():
            d100 = v["recall_at_100_detail"]
            r100_str = (f"{d100['min_hits']}–{d100['max_hits']}/{d100['n_gold']} (exp {d100['expected_hits']:.1f})"
                        if d100["tie_at_cutoff"] else f"{d100['min_hits']}/{d100['n_gold']}")
            print(f"  {k}: AP {v['ap']:.4f} {v['ap_ci95']} | AUROC {v['auroc']} {v['auroc_ci95']} | R@100 {r100_str} | med {v['median_rank']}")
