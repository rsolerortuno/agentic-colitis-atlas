"""B15: the agent arms of colitis at k = 20, evaluated as in B12-M55 (evals/history.md, "B15 pre-registration: the agent arms of colitis at k = 20").

For each run folder of the pre-registration that exists: its targets (findings.json, else narrative.json), the B12-M55 metrics of that list against the same clinical gold,
top-500 set and composition-confounded set as the deterministic arms of `arms_k_extension.py`, its overlap with each deterministic list at k = 20, the pairwise overlap among the
team runs, and the cost, minutes and turns of its `session.json`. Whether a run beats a deterministic arm is decided only by the rule written beforehand: the 95 % Wilson
intervals must not overlap.
  uv run python scripts/arms_k20_agents.py            # the four runs of the pre-registration
"""
import json
import sys
from datetime import date
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from arms_k_extension import LISTS                                   # noqa: E402  the five deterministic lists of B13
from ucatlas.block12.arms_m55 import _shortlist_metrics              # noqa: E402
from ucatlas.block12.audit_m36_m50 import exact_jaccard_detail       # noqa: E402
from ucatlas.evaluate import build_score_table, clinical_targets     # noqa: E402
from ucatlas.paths import PROCESSED, ROOT                            # noqa: E402

RUNS = {"team": ["2026-12-24_k20team1", "2026-12-24_k20team2", "2026-12-24_k20team3"], "single": ["2026-12-24_k20single"]}
OUT = ROOT / "evals" / "block13" / "b15_agent_arms_k20_uc.json"
PREREGISTERED = "evals/history.md (this repository), commit 7798302, before any run was launched"


def targets_of(run: Path) -> list[str]:
    """The genes of the run's front page, in its order: the assembled findings, else the narrative."""
    for name in ("findings.json", "narrative.json"):
        p = run / name
        if p.exists():
            t = json.loads(p.read_text(encoding="utf-8")).get("targets") or []
            if t:
                return [x["gene"] for x in t if x.get("gene")]
    return []


def session_of(run: Path) -> dict:
    """Cost, minutes and turns of the headless session (the file starts with a byte-order mark)."""
    p = run / "session.json"
    if not p.exists():
        return {"status": "no session.json"}
    try:
        d = json.loads(p.read_text(encoding="utf-8-sig"))
    except ValueError as e:
        return {"status": f"unreadable session.json: {e}"}
    return {"status": "ok", "cost_usd": round(float(d.get("total_cost_usd", 0)), 2), "api_minutes": round(d.get("duration_api_ms", 0) / 60000, 1),
            "wall_minutes": round(d.get("duration_ms", 0) / 60000, 1), "turns": d.get("num_turns"), "stop_reason": d.get("stop_reason"), "is_error": d.get("is_error"),
            "models": {k: round(v.get("costUSD", 0), 2) for k, v in (d.get("modelUsage") or {}).items()}}


def verification_of(run: Path) -> dict:
    p = run / "verification_final.json"
    if not p.exists():
        return {"status": "no verification_final.json"}
    d = json.loads(p.read_text(encoding="utf-8"))
    return {"status": "ok", "statements": d.get("statements"), "unsupported": d.get("unsupported")}


def detectable(a: dict, b: dict) -> bool:
    """The pre-registered rule: a difference is detectable only if the 95 % Wilson intervals of the two proportions do not overlap."""
    (alo, ahi), (blo, bhi) = a["wilson_95_ci"], b["wilson_95_ci"]
    return bool(alo > bhi or blo > ahi)


def main() -> dict:
    t, _ = build_score_table()
    clin = set(clinical_targets()["gene"])
    universe = len(t)
    top500 = set(t.nlargest(500, "score_target")["gene"]) | set(t.nlargest(500, "score_biomarker")["gene"])
    comp = pd.read_parquet(PROCESSED / "composition_effect.parquet")
    col = "retained_fraction" if "retained_fraction" in comp.columns else "retained"
    confounded = set(comp.loc[comp[col] < 0.50, "gene"].str.upper())
    metrics = lambda genes: _shortlist_metrics(genes, universe_size=universe, clinical_set=clin, top500_set=top500, confounded_set=confounded)
    det_lists = {name: t.sort_values([c, "gene"], ascending=[False, True])["gene"].head(20).tolist() for name, (c, _) in LISTS.items()}
    det = {name: {k: v for k, v in metrics(g).items() if k != "confounded_genes"} for name, g in det_lists.items()}
    out = {"milestone": "B15-agent-arms-k20", "date": date.today().isoformat(), "atlas": "colitis", "preregistered_in": PREREGISTERED, "n_clinical_gold": len(clin), "universe": universe,
           "deterministic_k20": {n: {"clinical_hits": d["clinical_hits"], "confounded": d["confounded_by_composition_or_purity"]} for n, d in det.items()}, "runs": {}}
    lists = {}
    for arm, names in RUNS.items():
        for name in names:
            run = ROOT / "runs" / name
            if not run.exists():
                out["runs"][name] = {"arm": arm, "status": "not run"}
                continue
            genes = targets_of(run)
            e = {"arm": arm, "status": "evaluated" if genes else "no targets", "session": session_of(run), "verification": verification_of(run)}
            if genes:
                m = metrics(genes)
                lists[name] = m["genes"]
                e.update({k: v for k, v in m.items() if k != "confounded_genes"})
                e["confounded_genes"] = m["confounded_genes"]
                e["versus_deterministic"] = {n: {"jaccard_exact": exact_jaccard_detail(m["genes"], det_lists[n])["jaccard_exact"],
                                                "clinical_hits_difference_detectable": detectable(m["clinical_hits"], det[n]["clinical_hits"])} for n in det_lists}
            out["runs"][name] = e
    team = [n for n in RUNS["team"] if n in lists]
    if len(team) >= 2:
        pj = [exact_jaccard_detail(lists[a], lists[b])["jaccard_exact"] for a, b in combinations(team, 2)]
        out["team_pairwise_jaccard"] = {"pairs": len(pj), "mean": round(float(np.mean(pj)), 4), "range": [round(min(pj), 4), round(max(pj), 4)]}
    if team:
        hits = [out["runs"][n]["clinical_hits"]["k"] for n in team]
        out["team_mean_clinical_hits"] = {"mean": round(float(np.mean(hits)), 2), "per_run": hits, "k": [out["runs"][n]["k"] for n in team]}
    costs = [r["session"]["cost_usd"] for r in out["runs"].values() if r.get("session", {}).get("status") == "ok"]
    out["total_cost_usd"] = round(float(sum(costs)), 2)
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    r = main()
    print("deterministic k=20 clinical hits:", {n: f"{v['clinical_hits']['k']}/{v['clinical_hits']['n']}" for n, v in r["deterministic_k20"].items()})
    for n, e in r["runs"].items():
        if e["status"] == "evaluated":
            print(f"{n:24s} k={e['k']:2d} clinical {e['clinical_hits']['k']:2d} {e['clinical_hits']['wilson_95_ci']}  confounded {e['confounded_by_composition_or_purity']['k']:2d}  cost {e['session'].get('cost_usd')}  unsupported {e['verification'].get('unsupported')}")
        else:
            print(f"{n:24s} {e['status']}")
    print("total cost:", r["total_cost_usd"])
