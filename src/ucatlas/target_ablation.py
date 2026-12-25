"""B16: leave-one-stream-out ablation of the target profile of colitis (post hoc).

Pre-registered in evals/history.md ("B16 pre-registration: leave-one-stream-out ablation of the target profile") before it was computed. For each stream of the profile the
score without it is the stored target score minus the weight times the component, nothing renormalised; the retrospective evaluation is `ucatlas.evaluate`, imported and
not changed. A stream carries the result if the 95% interval of the paired difference of average precision (full profile minus profile without the stream) excludes 0.
Nothing here changes a score, a list or the graph.
Output: the tracked summary evals/block13/b16_ablation_colitis.json.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np

from . import evaluate
from .config import load
from .paths import ROOT

SUMMARY = ROOT / "evals" / "block13" / "b16_ablation_colitis.json"
PREREGISTERED = "evals/history.md (this repository), commit 3f6062e, before it was computed"
FULL = "target profile (M14)"
LABEL = "post hoc ablation: which stream carries the retrospective result; nothing here changes a score"


def reading(delta_ci: list[float]) -> str:
    """The rule fixed before the computation: the interval of full minus without the stream, 0 excluded or not."""
    lo, hi = delta_ci
    return "carries the result" if lo > 0 else ("removing it raises the average precision" if hi < 0 else "not detectable")


def run(write: bool = True) -> dict:
    t, _ = evaluate.build_score_table()
    gold = set(evaluate.clinical_targets()["gene"])
    w = load()["profiles"]["target"]
    rebuilt = sum(wk * t[f"c_{k}"] for k, wk in w.items())
    diff = float(np.max(np.abs(rebuilt - t["score_target"])))
    if diff > 1e-9:
        raise ValueError(f"the stored target score is not the weighted sum of its streams (maximum difference {diff})")
    scores = {FULL: "score_target"}
    for k, wk in w.items():
        t[f"ablate_{k}"] = t["score_target"] - wk * t[f"c_{k}"]
        scores[f"without {k}"] = f"ablate_{k}"
    res, paired = evaluate.evaluate_group(t, scores, gold, exclude=None, n_boot=evaluate.DEFAULT_BOOTSTRAP_REPLICATES, seed=evaluate.DEFAULT_SEED,
                                          comparators=[(FULL, f"without {k}", f"full profile minus profile without {k}") for k in w])
    d = t.sort_values("gene", kind="mergesort").reset_index(drop=True)
    g = d["gene"].isin(gold).to_numpy()
    rows = {}
    for label, col in scores.items():
        r = res[label]
        rows[label] = {"weight": w.get(label.replace("without ", ""), None) if label != FULL else None, "ap": r["ap"], "ap_ci95": r["ap_ci95"], "auroc": r["auroc"], "auroc_ci95": r["auroc_ci95"],
                       "recall_at_20": evaluate.recall_at_k(d[col].to_numpy(float), g, 20), "recall_at_100": r["recall_at_100_detail"]}
    for p in paired:
        rows[p["score_b"]].update(delta_ap_full_minus_without=p["delta_ap"], delta_ap_ci95=p["delta_ap_ci95"], bootstrap_p_two_sided=p["bootstrap_p_two_sided"], reading=reading(p["delta_ap_ci95"]))
    summary = {"milestone": "B16", "date": date.today().isoformat(), "atlas": "colitis", "preregistered_in": PREREGISTERED, "label": LABEL, "n_gold": int(g.sum()), "universe": int(len(d)),
               "weights": w, "stored_score_equals_the_weighted_sum": True, "max_abs_difference": diff, "bootstrap": {"replicates": evaluate.DEFAULT_BOOTSTRAP_REPLICATES, "seed": evaluate.DEFAULT_SEED},
               "profiles": rows, "reading": "reported whatever it is; nothing here changes a score, a list or the graph"}
    if write:
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
