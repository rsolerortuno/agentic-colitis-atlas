"""B16: Open Targets association as a comparator of the target profile of colitis (post hoc).

Pre-registered in evals/history.md ("B16 pre-registration: Open Targets association as a comparator of the target profile") before it was computed. The comparators are
the columns of the table that feeds the engine (`external_ot_associations.parquet`: the overall association score and the genetic_association datatype score), so the
genetics comparator IS the genetics stream of the convergence scores ("genetics alone" of the evaluation) and the overall score is circular by construction (it contains
the known-drug datatype, which comes from the clinical-precedence records that define the clinical target labels). The evaluation code is `ucatlas.evaluate`, imported
and not changed. Nothing here changes a score, a list or the graph.
Output: the tracked summary evals/block13/b16_open_targets_comparator_colitis.json.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np

from . import evaluate
from .paths import ROOT

SUMMARY = ROOT / "evals" / "block13" / "b16_open_targets_comparator_colitis.json"
PREREGISTERED = "evals/history.md (this repository), commit 05838a09529c, before the comparators were computed"
TARGET, TARGET_NL = "target profile (M14)", "target profile, tractability without ligand history"
C1, C2 = "Open Targets overall association (c1, circular: contains known drugs)", "Open Targets genetic association alone (c2)"
SCORES = {TARGET: "score_target", TARGET_NL: "score_target_no_ligand", C1: "ot_score", C2: "ot_genetic"}
LABEL = "post hoc comparator asked for by the reviewer simulation; c2 is the genetics stream of the profiles, not an independent resource"


def describe(values) -> dict:
    """How many genes carry a record and how many distinct scores there are (a block of ties at 0 is expected for the genes without a record)."""
    v = np.asarray(values, float)
    return {"genes_with_a_record": int((v > 0).sum()), "distinct_scores": int(np.unique(v).size), "genes": int(v.size)}


def run(write: bool = True) -> dict:
    t, _ = evaluate.build_score_table()
    gold = set(evaluate.clinical_targets()["gene"])
    comparators = [(a, b, f"{a} minus {b}") for a in (TARGET, TARGET_NL) for b in (C1, C2)]
    res, paired = evaluate.evaluate_group(t, SCORES, gold, exclude=None, n_boot=evaluate.DEFAULT_BOOTSTRAP_REPLICATES, seed=evaluate.DEFAULT_SEED, comparators=comparators)
    d = t.sort_values("gene", kind="mergesort").reset_index(drop=True)
    g = d["gene"].isin(gold).to_numpy()
    scores = {}
    for label, col in SCORES.items():
        s = d[col].to_numpy(float)
        r = res[label]
        scores[label] = {"column": col, "ap": r["ap"], "ap_ci95": r["ap_ci95"], "auroc": r["auroc"], "auroc_ci95": r["auroc_ci95"],
                         "recall_at_20": evaluate.recall_at_k(s, g, 20), "recall_at_100": r["recall_at_100_detail"], **describe(s)}
    genetics_existing = evaluate.metrics(t, "only_genetics", gold)
    summary = {"milestone": "B16", "date": date.today().isoformat(), "atlas": "colitis", "preregistered_in": PREREGISTERED, "label": LABEL,
               "n_gold": int(g.sum()), "universe": int(len(d)), "bootstrap": {"replicates": evaluate.DEFAULT_BOOTSTRAP_REPLICATES, "seed": evaluate.DEFAULT_SEED},
               "source": "data/processed/external_ot_associations.parquet, the table that feeds the engine",
               "scores": scores, "paired_ap_differences": paired,
               "c2_equals_the_existing_genetics_alone_row": bool(abs(genetics_existing["ap"] - res[C2]["ap"]) < 1e-9 and genetics_existing["auroc"] == res[C2]["auroc"]),
               "reading": "reported whatever it is; nothing here changes a score, a list or the graph"}
    if write:
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
