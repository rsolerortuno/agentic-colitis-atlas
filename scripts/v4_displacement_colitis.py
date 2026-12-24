"""B13-M70, colitis: does v4 move anything? With the adopted default (no new convergence stream in colitis) it must not, and this proves it by recomputation.

Recomputes the deterministic convergence and the decision pool with the current code and data, and compares them with the published run (2026-11-28) and with the 16 targets of the
pre-registration (preregistration.json, sha256 44ecf2aa...). Also checks that every key of the published config.yaml (git main) is unchanged in the current one: only blocks were added.
  uv run python scripts/v4_displacement_colitis.py
"""
import hashlib
import json
import subprocess
from datetime import date

import yaml

from ucatlas import decision, integrate
from ucatlas.paths import ROOT

RUN = ROOT / "runs" / "2026-11-28"


def main() -> dict:
    old_cfg = yaml.safe_load(subprocess.run(["git", "show", "main:config.yaml"], capture_output=True, text=True, cwd=ROOT, check=True).stdout)
    new_cfg = yaml.safe_load((ROOT / "config.yaml").read_text(encoding="utf-8"))
    changed = sorted(k for k in old_cfg if old_cfg[k] != new_cfg.get(k))
    added = sorted(set(new_cfg) - set(old_cfg))

    pub = json.loads((RUN / "convergence.json").read_text(encoding="utf-8"))["ranking"]
    fresh = integrate.compute().head(len(pub))
    same_order = [r["gene"] for r in pub] == list(fresh["gene"])
    max_diff = max(abs(round(float(s), 4) - r["score"]) for s, r in zip(fresh["score"], pub))

    pool_pub = json.loads((RUN / "decision_pool.json").read_text(encoding="utf-8"))
    pool_now = decision.pool()
    lists_pub = {l["key"]: [g["gene"] for g in l.get("genes", l.get("pool", []))] for l in pool_pub["lists"]}
    lists_now = {k: [g["gene"] for g in v] for k, v in pool_now.items()}
    pool_same = {k: lists_pub[k] == lists_now.get(k) for k in lists_pub}

    pr = json.loads((ROOT / "preregistration.json").read_text(encoding="utf-8"))
    pre = [t["gene"] for t in pr["targets"]]
    in_pool = [g for g in pre if any(g in v for v in lists_now.values())]
    out = {"milestone": "B13-M70 (colitis)", "date": date.today().isoformat(), "rule": "option A adopted by default: no new convergence stream in colitis; v4 must equal v3",
           "preregistration_sha256": pr.get("content_sha256"), "config_keys_changed_since_publication": changed, "config_blocks_added": added,
           "top100_same_genes_same_order": same_order, "top100_max_abs_score_difference": round(max_diff, 6),
           "decision_pool_identical": pool_same, "preregistered_targets": len(pre), "preregistered_targets_still_in_the_pool": len(in_pool),
           "displacement_of_the_preregistered_16": len(pre) - len(in_pool),
           "v4_equals_v3": bool(not changed and same_order and max_diff < 1e-3 and all(pool_same.values()) and len(in_pool) == len(pre)),
           "kg_sha256": hashlib.sha256((ROOT / "data" / "graph" / "kg.sqlite").read_bytes()).hexdigest().upper()}
    p = ROOT / "evals" / "block13" / "m70_displacement_colitis.json"
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
