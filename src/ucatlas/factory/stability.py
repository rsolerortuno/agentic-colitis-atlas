"""Reproducible Dirichlet weight-sensitivity analysis and score-decomposition reconciliation.

Strictly separates weight sensitivity (90% central rank interval across 1,000 Dirichlet weight draws)
from biological confidence intervals, cohort sampling uncertainty, and tie-group variation.
Missing stream components are tracked explicitly without silent weight redistribution.
"""
from __future__ import annotations

import math
from typing import Any, Literal

import numpy as np
from scipy.stats import rankdata

SCORE_RECONCILIATION_TOL = 1e-6


def score_and_check_reconciliation(
    rows: list[dict[str, Any]],
    weights: dict[str, float],
    *,
    tolerance: float = SCORE_RECONCILIATION_TOL,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Compute reference weighted scores without silently redistributing weights over missing streams.

    Each input row must provide `gene` and `components` (mapping stream -> float | None).
    Missing components (`None` or `NaN`) are recorded in `missing_streams` and contribute 0 to the
    additive score while `effective_weight_sum` records the fraction of profile weight actually observed.
    """
    if not weights or any(v < 0 for v in weights.values()) or sum(weights.values()) <= 0:
        raise ValueError(f"Invalid weights for scoring: {weights}")

    w_total = float(sum(weights.values()))
    norm_w = {k: float(v) / w_total for k, v in weights.items()}
    zero_weight_streams = sorted(k for k, v in norm_w.items() if v == 0.0)
    positive_streams = [k for k, v in norm_w.items() if v > 0.0]

    scored: list[dict[str, Any]] = []
    max_reconcile_err = 0.0
    incomplete_count = 0

    for row in rows:
        comps = row.get("components") or {}
        weighted: dict[str, float] = {}
        missing_streams: list[str] = []
        observed_weight = 0.0
        total_score = 0.0

        for stream, wk in norm_w.items():
            val = comps.get(stream)
            if val is None or (isinstance(val, float) and not math.isfinite(val)):
                if wk > 0:
                    missing_streams.append(stream)
                weighted[stream] = 0.0
            else:
                fv = float(val)
                if wk > 0:
                    observed_weight += wk
                contrib = wk * fv
                weighted[stream] = contrib
                total_score += contrib

        reconstructed = sum(weighted.values())
        err = abs(total_score - reconstructed)
        if err > max_reconcile_err:
            max_reconcile_err = err
        if err > tolerance:
            raise AssertionError(f"Score reconciliation error {err} > {tolerance} for gene {row.get('gene')}")

        incomplete = bool(missing_streams)
        if incomplete:
            incomplete_count += 1

        scored.append({
            **row,
            "score": round(total_score, 6),
            "weighted_components": {k: round(v, 6) for k, v in weighted.items()},
            "missing_streams": missing_streams,
            "effective_weight_sum": round(observed_weight, 4),
            "incomplete_coverage": incomplete,
        })

    scored.sort(key=lambda r: (-r["score"], float(r.get("meta_padj", 1.0)), str(r["gene"])))
    meta = {
        "reference_weights_normalized": {k: round(v, 6) for k, v in norm_w.items()},
        "positive_weight_streams": positive_streams,
        "zero_weight_streams": zero_weight_streams,
        "universe_size": len(scored),
        "genes_with_incomplete_coverage": incomplete_count,
        "missing_data_policy": "explicit_missing_no_redistribution",
        "reconciliation_tolerance": tolerance,
        "max_reconciliation_error": max_reconcile_err,
        "reconciliation_passed": max_reconcile_err <= tolerance,
    }
    return scored, meta


def run_dirichlet_sensitivity(
    scored_rows: list[dict[str, Any]],
    weights: dict[str, float],
    *,
    n_replicates: int = 1000,
    seed: int = 42,
    concentration: float = 20.0,
    tie_policy: Literal["average", "min", "max"] = "average",
    top_k: int = 25,
    max_genes_tracked: int = 200,
) -> dict[str, Any]:
    """Run reproducible Dirichlet(concentration * w0) weight perturbations over the fixed scored universe."""
    if n_replicates < 10:
        raise ValueError(f"n_replicates must be >= 10, got {n_replicates}")
    if concentration <= 0:
        raise ValueError(f"concentration must be > 0, got {concentration}")
    if not weights or any(v < 0 for v in weights.values()) or sum(weights.values()) <= 0:
        raise ValueError(f"Invalid weights: {weights}")

    w_total = float(sum(weights.values()))
    norm_w = {k: float(v) / w_total for k, v in weights.items()}
    active_keys = [k for k, v in norm_w.items() if v > 0.0]
    zero_keys = [k for k, v in norm_w.items() if v == 0.0]
    n_genes = len(scored_rows)

    if n_genes == 0:
        return {
            "method": "dirichlet",
            "n_replicates": n_replicates,
            "seed": seed,
            "concentration": concentration,
            "tie_policy": tie_policy,
            "top_k": top_k,
            "universe_size": 0,
            "reference_weights": norm_w,
            "zero_weight_streams": zero_keys,
            "interpretation_note": (
                "90% central weight-sensitivity interval (p05-p95 across Dirichlet weight perturbations); "
                "NOT a biological confidence interval, probability of success, or external validation."
            ),
            "genes": {},
        }

    # Build dense component matrix (missing values stay 0.0 in linear score; flagged explicitly per gene)
    C = np.zeros((n_genes, len(active_keys)), dtype=float)
    genes = [str(r["gene"]) for r in scored_rows]
    for i, r in enumerate(scored_rows):
        comps = r.get("components") or {}
        for j, k in enumerate(active_keys):
            v = comps.get(k)
            if v is not None and math.isfinite(float(v)):
                C[i, j] = float(v)

    w0 = np.array([norm_w[k] for k in active_keys], dtype=float)
    ref_scores = C @ w0
    ref_ranks = rankdata(-ref_scores, method=tie_policy)

    # Track top_n by reference rank (deterministic tie-break by gene index)
    order_ref = np.argsort(-ref_scores, kind="mergesort")
    track_n = min(n_genes, max(max_genes_tracked, top_k))
    tracked_idx = order_ref[:track_n]

    # Count reference tie-group size per tracked gene
    rounded_ref = np.round(ref_scores, 10)
    unique_vals, counts = np.unique(rounded_ref, return_counts=True)
    tie_count_map = dict(zip(unique_vals.tolist(), counts.tolist()))

    rng = np.random.default_rng(seed)
    ranks_mat = np.empty((n_replicates, track_n), dtype=float)

    if len(active_keys) == 1:
        # Single active stream: Dirichlet simplex is degenerate at [1.0]; ranks are invariant
        ranks_mat[:] = ref_ranks[tracked_idx]
    else:
        alpha = concentration * w0
        draws = rng.dirichlet(alpha, size=n_replicates)  # shape (n_replicates, n_active)
        for rep in range(n_replicates):
            s = C @ draws[rep]
            r = rankdata(-s, method=tie_policy)
            ranks_mat[rep] = r[tracked_idx]

    p05 = np.percentile(ranks_mat, 5, axis=0)
    med = np.median(ranks_mat, axis=0)
    p95 = np.percentile(ranks_mat, 95, axis=0)
    freq_10 = np.mean(ranks_mat <= 10, axis=0)
    freq_25 = np.mean(ranks_mat <= top_k, axis=0)

    gene_stats: dict[str, dict[str, Any]] = {}
    for pos, g_idx in enumerate(tracked_idx):
        g = genes[g_idx]
        row = scored_rows[g_idx]
        tie_sz = int(tie_count_map.get(float(rounded_ref[g_idx]), 1))
        gene_stats[g] = {
            "gene": g,
            "reference_rank": round(float(ref_ranks[g_idx]), 2),
            "reference_score": round(float(ref_scores[g_idx]), 6),
            "rank_median": round(float(med[pos]), 2),
            "rank_p05": round(float(p05[pos]), 2),
            "rank_p95": round(float(p95[pos]), 2),
            "rank_span_90": round(float(p95[pos] - p05[pos]), 2),
            "freq_top10": round(float(freq_10[pos]), 4),
            "freq_top25": round(float(freq_25[pos]), 4),
            "tie_group_size_at_ref": tie_sz,
            "incomplete_coverage": bool(row.get("incomplete_coverage", False)),
            "missing_streams": list(row.get("missing_streams") or []),
            "effective_weight_sum": float(row.get("effective_weight_sum", 1.0)),
        }

    return {
        "method": "dirichlet",
        "n_replicates": n_replicates,
        "seed": seed,
        "concentration": concentration,
        "tie_policy": tie_policy,
        "top_k": top_k,
        "universe_size": n_genes,
        "tracked_genes": track_n,
        "reference_weights": {k: round(v, 6) for k, v in norm_w.items()},
        "active_weight_streams": active_keys,
        "zero_weight_streams": zero_keys,
        "interpretation_note": (
            "90% central weight-sensitivity interval (p05-p95 across 1,000 Dirichlet weight perturbations); "
            "NOT a biological confidence interval, probability of success, or external validation."
        ),
        "variation_scope": (
            "Measures sensitivity to profile weight changes on a fixed universe; distinct from cohort sampling "
            "uncertainty (meta-analysis SE/I2) and tie-group variation."
        ),
        "genes": gene_stats,
    }
