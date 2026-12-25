"""B16: the expression meta-analysis of colitis with the Hartung-Knapp small-number-of-cohorts adjustment (post hoc sensitivity).

Pre-registered in evals/history.md ("B16 pre-registration: the expression meta-analysis with the small-number-of-cohorts adjustment of Hartung and Knapp") before it was
computed. The scoring code is pinned (the held-out validation), so nothing is changed: the pinned modules are imported, the per-cohort table is read, and what is
measured is how far the published expression stream, the target profile and the convergence lists depend on the choice of the test. Nothing here changes a score, a
list or the graph.
Output: the tracked summary evals/block13/b16_meta_hksj_colitis.json.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from . import evaluate
from .config import load
from .expression import COHORTS, random_effects
from .paths import PROCESSED, ROOT

SUMMARY = ROOT / "evals" / "block13" / "b16_meta_hksj_colitis.json"
PREREGISTERED = "evals/history.md (this repository), commit 3f6062e, before it was computed"
CONTRASTS = ("inflamed_vs_control", "uc_vs_control")
LABEL = "post hoc sensitivity of the published lists to the test of the pooled estimate; the pinned scores are not changed"


def hksj(fc: np.ndarray, se: np.ndarray) -> tuple[float, float, float, int]:
    """DerSimonian-Laird estimate with the Hartung-Knapp-Sidik-Jonkman variance (not narrower than the DL one) and a t distribution on k - 1 degrees of freedom: (estimate, se, p, k)."""
    fc, se = np.asarray(fc, float), np.asarray(se, float)
    ok = np.isfinite(fc) & np.isfinite(se) & (se > 0)
    fc, se = fc[ok], se[ok]
    k = len(fc)
    if k < 2:
        return (float(fc[0]) if k else np.nan), np.nan, np.nan, k
    w = 1 / se ** 2
    fixed = np.sum(w * fc) / np.sum(w)
    q = np.sum(w * (fc - fixed) ** 2)
    tau2 = max(0.0, (q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))
    ws = 1 / (se ** 2 + tau2)
    est = np.sum(ws * fc) / np.sum(ws)
    var = max(np.sum(ws * (fc - est) ** 2) / ((k - 1) * np.sum(ws)), 1 / np.sum(ws))
    s = float(np.sqrt(var))
    return float(est), s, float(2 * stats.t.sf(abs(est / s), k - 1)), k


def meta_table(de: pd.DataFrame) -> pd.DataFrame:
    """One row per gene: the pinned DL estimate and p, the HKSJ p, and the BH q of both over the genes with at least two cohorts."""
    use = de[de["contrast"].isin(CONTRASTS)]
    rows = []
    for gene, g in use.groupby("gene"):
        e, s, p, _, k = random_effects(g["log2fc"].values, g["se"].values)
        _, s2, p2, _ = hksj(g["log2fc"].values, g["se"].values)
        rows.append({"gene": gene, "k": k, "est": e, "se_dl": s, "p_dl": p, "se_hk": s2, "p_hk": p2})
    m = pd.DataFrame(rows)
    for c in ("dl", "hk"):
        m[f"q_{c}"] = np.nan
        multi = m["k"] >= 2
        m.loc[multi, f"q_{c}"] = multipletests(m.loc[multi, f"p_{c}"], method="fdr_bh")[1]
    return m


def _top(score: pd.Series, genes: pd.Series, n: int) -> list[str]:
    order = np.lexsort((genes.to_numpy(), -score.to_numpy(float)))                         # ties alphabetically, as the evaluation does
    return genes.to_numpy()[order[:n]].tolist()


def recompute(t: pd.DataFrame, meta: pd.DataFrame) -> dict[str, pd.Series]:
    """The pinned formulas of integrate.compute and of the profiles with the significance of the pooled estimate taken from HKSJ instead of DL."""
    cfg, sw, prof = load()["convergence"], load()["convergence"]["stream_weights"], load()["profiles"]
    sig_hk = t["gene"].map(meta.set_index("gene")["q_hk"]).lt(0.05).fillna(False).to_numpy()
    c_expr = np.where(sig_hk, (t["meta_log2fc"].abs() / cfg["expression_cap"]).clip(upper=1), 0.0)
    c_rep = np.where(sig_hk, t["n_cohorts_same_direction"] / len(COHORTS), 0.0)
    u = t.copy()
    u["c_expression"], u["c_replication"] = c_expr, c_rep
    u["c_expression_up"] = np.where(u["meta_log2fc"] > 0, c_expr, 0.0)
    u["c_expression_any"] = c_expr
    return {"convergence": sum(w * u[f"c_{k}"] for k, w in sw.items()), "target": sum(w * u[f"c_{k}"] for k, w in prof["target"].items()), "c_expression": pd.Series(c_expr, index=t.index)}


def run(write: bool = True) -> dict:
    de = pd.read_parquet(PROCESSED / "de_results.parquet")
    t, _ = evaluate.build_score_table()
    gold = set(evaluate.clinical_targets()["gene"])
    m = meta_table(de)
    st = pd.read_parquet(PROCESSED / "meta.parquet").set_index("gene").reindex(m["gene"])
    both = m["q_dl"].notna().to_numpy() & st["meta_padj"].notna().to_numpy()
    repro = {"genes": int(len(m)), "max_abs_estimate": float(np.max(np.abs(m["est"].to_numpy() - st["meta_log2fc"].to_numpy()))),
             "max_abs_p": float(np.max(np.abs(m["p_dl"].to_numpy() - st["meta_p"].to_numpy()))),
             "max_abs_q": float(np.max(np.abs(m["q_dl"].to_numpy()[both] - st["meta_padj"].to_numpy()[both]))), "significant_stored": int((st["meta_padj"] < 0.05).sum())}
    if max(repro["max_abs_estimate"], repro["max_abs_p"], repro["max_abs_q"]) > 1e-9:
        raise ValueError(f"the DerSimonian-Laird recomputation does not reproduce the stored meta-analysis: {repro}")
    multi = m[m["k"] >= 2]
    dl, hk = int((multi["q_dl"] < 0.05).sum()), int((multi["q_hk"] < 0.05).sum())
    lose = multi[(multi["q_dl"] < 0.05) & ~(multi["q_hk"] < 0.05)]["gene"]
    new = recompute(t, m)
    sw, prof = load()["convergence"]["stream_weights"], load()["profiles"]["target"]
    base = {"convergence": t["score"], "target": t["score_target"]}
    check = {k: float(np.max(np.abs(sum(w * t[f"c_{kk}"] for kk, w in (sw if k == "convergence" else prof).items()) - base[k]))) for k in base}
    lists = {}
    for name in ("target", "convergence"):
        for n in (20, 100):
            a, b = _top(base[name], t["gene"], n), _top(new[name], t["gene"], n)
            lists[f"{name}_top{n}"] = {"kept": len(set(a) & set(b)), "n": n, "left_the_list": sorted(set(a) - set(b)), "entered_the_list": sorted(set(b) - set(a)),
                                       "clinical_hits_before": len(set(a) & gold), "clinical_hits_after": len(set(b) & gold)}
    lost_gold = sorted(set(lose) & gold)
    summary = {"milestone": "B16", "date": date.today().isoformat(), "atlas": "colitis", "preregistered_in": PREREGISTERED, "label": LABEL,
               "dl_recomputation_equals_the_stored_meta_analysis": repro, "genes_with_two_or_more_cohorts": int(len(multi)), "cohorts_per_gene": {str(k): int(v) for k, v in multi["k"].value_counts().sort_index().items()},
               "significant_q05": {"dersimonian_laird_z": dl, "hartung_knapp_t": hk, "lose_the_stream": int(len(lose)), "share_lost": round(len(lose) / dl, 4) if dl else None},
               "spearman_c_expression": round(float(stats.spearmanr(t["c_expression"], new["c_expression"])[0]), 4),
               "recomputed_scores_equal_the_stored_ones_before_the_change": {k: v < 1e-9 for k, v in check.items()}, "max_abs_difference": check,
               "lists": lists, "clinical_targets_that_lose_the_stream": lost_gold,
               "reading": "reported whatever it is; the pinned scores, the lists and the graph are not changed"}
    if write:
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
