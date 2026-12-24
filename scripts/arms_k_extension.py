"""B13-M55 extension: the deterministic arm of colitis at k = 20 (and a dose-response over k), declared after the k = 14 result (evals/history.md).

The Block 12 artifact (k = 14) must be reproduced exactly first; if it is not, nothing else is written. The archived agent arms have 14 genes and are not extended here: B15 made four new runs with 20 targets (evals/block13/b15_agent_arms_k20_uc.json).
  uv run python scripts/arms_k_extension.py
"""
import json
from datetime import date

import pandas as pd

from ucatlas.block12.arms_m55 import _shortlist_metrics
from ucatlas.evaluate import build_score_table, clinical_targets
from ucatlas.paths import PROCESSED, ROOT

LISTS = {"deterministic_target_profile_M14": ("score_target", "deterministic_target_profile_M14_top14"),
         "deterministic_target_profile_no_ligand": ("score_target_no_ligand", "deterministic_target_profile_no_ligand_top14"),
         "deterministic_convergence_v1": ("score", "deterministic_convergence_v1_top14"),
         "deterministic_convergence_data_only": ("score_data_only", "deterministic_convergence_data_only_top14"),
         "deterministic_expression_alone": ("only_expression", "deterministic_expression_alone_top14")}


def main() -> dict:
    t, _ = build_score_table()
    clin = set(clinical_targets()["gene"])
    universe = len(t)
    top500 = set(t.nlargest(500, "score_target")["gene"]) | set(t.nlargest(500, "score_biomarker")["gene"])
    comp = pd.read_parquet(PROCESSED / "composition_effect.parquet")
    col = "retained_fraction" if "retained_fraction" in comp.columns else "retained"
    confounded = set(comp.loc[comp[col] < 0.50, "gene"].str.upper())
    ref = json.loads((ROOT / "docs" / "block-12" / "artifacts" / "m55_agent_arms_comparison.json").read_text(encoding="utf-8"))["uc"]["arm_A_deterministic"]

    def top(col_, k):
        return t.sort_values([col_, "gene"], ascending=[False, True])["gene"].head(k).tolist()

    def metrics(genes):
        return _shortlist_metrics(genes, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded)

    repro = {name: metrics(top(col_, 14))["genes"] == ref[key]["genes"] and metrics(top(col_, 14))["clinical_hits"] == ref[key]["clinical_hits"]
             for name, (col_, key) in LISTS.items()}
    out = {"milestone": "B13-M55-extension", "date": date.today().isoformat(), "atlas": "colitis", "n_clinical_gold": len(clin), "universe": universe,
           "preregistered_in": "evals/history.md (this repository), the k = 14 to 20 entry, written before this was computed",
           "k14_reproduces_block12_exactly": repro}
    if not all(repro.values()):
        out["stopped"] = "the k = 14 lists do not reproduce the Block 12 artifact; no k = 20 figure is reported"
    else:
        out["k20"] = {name: {k: v for k, v in metrics(top(col_, 20)).items() if k != "confounded_genes"} for name, (col_, _) in LISTS.items()}
        out["k14_for_comparison"] = {name: {k: v for k, v in metrics(top(col_, 14)).items() if k != "confounded_genes"} for name, (col_, _) in LISTS.items()}
        out["recovery_by_k"] = {name: {str(k): len(set(top(col_, k)) & clin) for k in (10, 14, 16, 20, 25, 30)} for name, (col_, _) in LISTS.items()}
        out["agent_arms"] = {"status": "extended in B15 by four new runs with 20 targets (one single agent, three teams), not by this script",
                             "see": "evals/block13/b15_agent_arms_k20_uc.json and the pre-registration of B15 in evals/history.md",
                             "note": "the plan of five genes per list was withdrawn there: the decision rule leaves out the clinical genes that this benchmark counts",
                             "archived_agent_clinical_hits_at_14": {"single_agent": 5, "team_mean": 4.0}}
    p = ROOT / "evals" / "block13" / "m55_k_extension_uc.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    r = main()
    print("k=14 reproduces Block 12:", r["k14_reproduces_block12_exactly"])
    if "k20" in r:
        for name in LISTS:
            a, b = r["k14_for_comparison"][name]["clinical_hits"], r["k20"][name]["clinical_hits"]
            print(f"{name:42s} k=14: {a['k']}/{a['n']}  k=20: {b['k']}/{b['n']}  recovery by k {r['recovery_by_k'][name]}")
