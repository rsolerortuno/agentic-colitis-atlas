"""B15: the agent arms of colitis at k = 20, evaluated as in B12-M55 (evals/history.md, "B15 pre-registration: the agent arms of colitis at k = 20").

For each run folder of the pre-registration that exists: its targets (findings.json, else narrative.json), the B12-M55 metrics of that list against the same clinical gold,
top-500 set and composition-confounded set as the deterministic arms of `arms_k_extension.py`, its overlap with each deterministic list at k = 20, the pairwise overlap among the
team runs, and the cost, minutes and turns of its `session.json`. Whether a run beats a deterministic arm is decided only by the rule written beforehand: the 95 % Wilson
intervals must not overlap.
  uv run python scripts/arms_k20_agents.py            # the four runs of the pre-registration of B15, into evals/block13/b15_agent_arms_k20_uc.json
  uv run python scripts/arms_k20_agents.py --team 2026-12-26_v2k20team1 2026-12-26_v2k20team2 --single 2026-12-26_v2k20single \
      --out evals/block13/b18v2_agent_arms_k20_uc.json --milestone B18v2-agent-arms-k20 --preregistered "evals/history.md, commit <sha>"
With no argument the output is that of B15 byte for byte (tests/test_arms_k20_agents.py). `context()` is what other scripts measure a list against.
"""
import argparse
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
MILESTONE = "B15-agent-arms-k20"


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
    if d.get("billing") == "subscription":
        return {"status": "subscription", "cost_usd": None, "calls": d["calls"],
                "is_error": not d["complete"], "strong": d["strong"], "weak": d["weak"]}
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


def context() -> dict:
    """What every list is measured against (B12-M55): the clinical gold, the data-only top-500 set, the composition-confounded set and the five deterministic lists at k = 20."""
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
    return {"clin": clin, "universe": universe, "metrics": metrics, "det_lists": det_lists, "det": det}


def main(runs: dict | None = None, out_path: Path | None = None, preregistered: str | None = None, milestone: str | None = None,
         today: str | None = None) -> dict:
    """The arguments are those of the command line; with none the result and the file are those of B15."""
    runs, out_path = runs or RUNS, out_path or OUT
    c = context()
    clin, universe, metrics, det_lists, det = c["clin"], c["universe"], c["metrics"], c["det_lists"], c["det"]
    out = {"milestone": milestone or MILESTONE, "date": today or date.today().isoformat(), "atlas": "colitis", "preregistered_in": preregistered or PREREGISTERED,
           "n_clinical_gold": len(clin), "universe": universe,
           "deterministic_k20": {n: {"clinical_hits": d["clinical_hits"], "confounded": d["confounded_by_composition_or_purity"]} for n, d in det.items()}, "runs": {}}
    lists = {}
    for arm, names in runs.items():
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
    team = [n for n in runs["team"] if n in lists]
    if len(team) >= 2:
        pj = [exact_jaccard_detail(lists[a], lists[b])["jaccard_exact"] for a, b in combinations(team, 2)]
        out["team_pairwise_jaccard"] = {"pairs": len(pj), "mean": round(float(np.mean(pj)), 4), "range": [round(min(pj), 4), round(max(pj), 4)]}
    if team:
        hits = [out["runs"][n]["clinical_hits"]["k"] for n in team]
        out["team_mean_clinical_hits"] = {"mean": round(float(np.mean(hits)), 2), "per_run": hits, "k": [out["runs"][n]["k"] for n in team]}
    for arm in runs:      # a team arm other than "team" (team_equal_power, docs/model-tiers.md): the same two summaries under its own names, never pooled with the team arm
        if arm in ("team", "single"):
            continue
        names = [n for n in runs[arm] if n in lists]
        if len(names) >= 2:
            pj = [exact_jaccard_detail(lists[a], lists[b])["jaccard_exact"] for a, b in combinations(names, 2)]
            out[f"{arm}_pairwise_jaccard"] = {"pairs": len(pj), "mean": round(float(np.mean(pj)), 4), "range": [round(min(pj), 4), round(max(pj), 4)]}
        if names:
            hits = [out["runs"][n]["clinical_hits"]["k"] for n in names]
            out[f"{arm}_mean_clinical_hits"] = {"mean": round(float(np.mean(hits)), 2), "per_run": hits, "k": [out["runs"][n]["k"] for n in names]}
    costs = [r["session"]["cost_usd"] for r in out["runs"].values() if r.get("session", {}).get("status") == "ok"]
    out["total_cost_usd"] = None if any(r.get("session", {}).get("status") == "subscription" for r in out["runs"].values()) else round(float(sum(costs)), 2)
    out_path.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\n")
    return out


def parse_args(argv: list[str] | None = None) -> dict:
    """The arguments of main(); an argument that is not given is None, which is B15."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--team", nargs="*", default=None, help="run folder names of the team arm, in runs/")
    ap.add_argument("--single", nargs="*", default=None, help="run folder names of the single-agent arm, in runs/")
    ap.add_argument("--team-equal-power", nargs="*", default=None, help="run folder names of the team arm whose subagents are as strong as the single agent, reported apart")
    ap.add_argument("--out", type=Path, default=None, help="the JSON file to write")
    ap.add_argument("--preregistered", default=None, help="where the design was written before the first run")
    ap.add_argument("--milestone", default=None)
    ap.add_argument("--date", default=None, help="the date written in the file (default: today)")
    a = ap.parse_args(argv)
    runs = None if a.team is None and a.single is None and a.team_equal_power is None else {"team": a.team or [], "single": a.single or []}
    if a.team_equal_power:
        runs["team_equal_power"] = a.team_equal_power
    out = a.out if a.out is None or a.out.is_absolute() else ROOT / a.out
    return {"runs": runs, "out_path": out, "preregistered": a.preregistered, "milestone": a.milestone, "today": a.date}


if __name__ == "__main__":
    r = main(**parse_args())
    print("deterministic k=20 clinical hits:", {n: f"{v['clinical_hits']['k']}/{v['clinical_hits']['n']}" for n, v in r["deterministic_k20"].items()})
    for n, e in r["runs"].items():
        if e["status"] == "evaluated":
            print(f"{n:24s} k={e['k']:2d} clinical {e['clinical_hits']['k']:2d} {e['clinical_hits']['wilson_95_ci']}  confounded {e['confounded_by_composition_or_purity']['k']:2d}  cost {e['session'].get('cost_usd')}  unsupported {e['verification'].get('unsupported')}")
        else:
            print(f"{n:24s} {e['status']}")
    print("total cost:", r["total_cost_usd"])
