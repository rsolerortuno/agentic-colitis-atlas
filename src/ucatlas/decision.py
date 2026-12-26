"""The orchestrator's decision: five targets to test first from each list of targets with no therapy in UC (2026-11-28; four per list until 2026-12-26).

The atlas answers "which new targets should be tested first?". Four lists hold targets that no drug treats in UC: the
first-in-class shortlist (no drug for any disease), well known in UC with no drug, repurposing (an inhibitor exists
for another disease, never tried in UC) and genetics first (inherited risk variants). Each list sorts its genes into
groups A, B and C by how stable they are under several ways of scoring. The orchestrator chooses five genes from
group A of each list and explains each choice with fixed criteria (direction, cell, drug route, safety, first
experiment); a reviewer subagent then gives a cited verdict per candidate (expert_review.py).

The rule, checked by verify.py final:
- exactly PER_LIST genes per list, each from the list's pool (group A; group B only when group A has fewer than
  PER_LIST genes, marked);
- no gene that already has a drug tried or approved in UC or IBD (clinical_list.py);
- no gene twice; each choice cites evidence.

The pool and a dossier per gene (lights, values, cell, drugs, papers, proposed experiment, evidence ids) are written
to RUN/decision_pool.json for the specialists and the orchestrator. This replaces the front-page selection rule
(frontpage.py, 2026-11-27): positive controls (IL12B, JAK2) left the decision and stay as reference in the clinical
list, which marks every approved target.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from .graph import evidence_id
from .paths import PROCESSED

PER_LIST = 5                 # the rule since 2026-12-26, as in the ccRCC atlas, which has always had five; group A has five or more genes in every list
FROZEN_PER_LIST = 4          # the rule of the run of 2026-11-28 and of its pre-registration (preregistration.json). A run is checked against the rule it was made
                             # under, which it records in decision_pool.json ("per_list"): verify.py, render.py, expert_review.py and preregistration.py read it
PREVIOUS_RUN = "2026-11-27"   # the last run with the old selection, for "genes considered and not chosen"

# key, title, file, literature file, evidence types cited by the list's own table
LISTS = [
    ("first_in_class", "First-in-class shortlist", "validation_shortlist", "shortlist_literature",
     ["discovery_profile", "shortlist_literature"]),
    ("known", "Well known in UC, no drug yet", "validation_known", "known_literature",
     ["discovery_profile", "known_literature"]),
    ("repurposing", "Repurposing: an inhibitor for another disease", "validation_repurposing", "repurposing_literature",
     ["discovery_profile", "clinical_indications", "repurposing_literature"]),
    ("genetic", "Genetics first", "genetic_targets", None, ["genetic_target"]),
]
TITLE = {k: t for k, t, *_ in LISTS}
CRITERIA = ["direction", "cell", "drug route", "safety", "first experiment"]

ABSTENTION_STATUS = "insufficient_evidence"
MIN_ABSTENTION_REASON_LEN = 10

def rule_text(per_list: int = PER_LIST) -> str:
    """The rule as a run states it. With FROZEN_PER_LIST it is, character for character, the `selection_rule` of preregistration.json."""
    return (f"The orchestrator chooses up to {per_list} genes from group A of each list of targets with no therapy in UC "
            f"(first-in-class, well known with no drug, repurposing, genetics first): group A holds the genes that "
            f"stay among the list's first ten under every way of scoring. When evidence is insufficient to fill a "
            f"slot, the orchestrator may record an explicit '{ABSTENTION_STATUS}' abstention with a documented reason. "
            f"No chosen gene has a drug tried or approved in UC or IBD. Each choice is explained by its direction, "
            f"cell, drug route, safety and first experiment, and an LLM-assisted reviewer gives a verdict on each, "
            f"with PubMed citations for every fact it adds.")


RULE_TEXT = rule_text()


def _clinical_genes() -> set[str]:
    p = PROCESSED / "clinical_list.parquet"
    return set(pd.read_parquet(p).gene) if p.exists() else set()


def _papers(lit_file: str | None) -> dict[str, list[dict]]:
    if not lit_file or not (PROCESSED / f"{lit_file}.parquet").exists():
        return {}
    lit = pd.read_parquet(PROCESSED / f"{lit_file}.parquet").set_index("gene")
    return {g: json.loads(r.key_papers) for g, r in lit.iterrows()}


def _biomarker_papers() -> dict[str, list[str]]:
    """Genes with a biomarker result in an IBD setting in any of the literature reviews: gene -> PMIDs."""
    out: dict[str, list[str]] = {}
    for f in ("shortlist_literature", "known_literature", "repurposing_literature"):
        p = PROCESSED / f"{f}.parquet"
        if not p.exists():
            continue
        for g, r in pd.read_parquet(p).set_index("gene").iterrows():
            for x in json.loads(r.findings):
                if x.get("kind") == "biomarker" and x.get("ibd_setting") and x.get("pmid"):
                    out.setdefault(g, []).append(str(x["pmid"]))
    return out


def pool(per_list: int | None = None) -> dict[str, list[dict]]:
    """list key -> its pool, in the list's own order, each gene with its dossier. `per_list`: the rule the run was made under (default: the live rule)."""
    n = per_list or PER_LIST
    clin = _clinical_genes()
    bio = _biomarker_papers()
    out: dict[str, list[dict]] = {}
    for key, title, f, lit_f, ev_types in LISTS:
        p = PROCESSED / f"{f}.parquet"
        if not p.exists():
            out[key] = []
            continue
        d = pd.read_parquet(p).sort_values("rank")
        d = d[~d.gene.isin(clin)]
        a = d[d.group == "A"]
        take = a if len(a) >= n else pd.concat([a, d[d.group == "B"].head(n - len(a))])
        papers = _papers(lit_f)
        rows = []
        for r in take.itertuples():
            g = r.gene
            dossier = {"gene": g, "list": key, "group": r.group, "from_group_b": r.group != "A",
                       "evidence_ids": [evidence_id(t, g) for t in ev_types],
                       "biomarker_pmids": sorted(set(bio.get(g, [])))}
            if key == "genetic":
                dossier.update({
                    "direction": r.hypothesis, "risk_allele": r.risk_allele, "tier": r.tier,
                    "predicted_effect": r.contexts, "mendelian_randomisation": r.mr,
                    "biopsy_change": ("no change" if r.tissue_change == "no change" or pd.isna(r.meta_log2fc)
                                      else f"{r.meta_log2fc:+.2f} log2FC, {r.tissue_change}"),
                    "cell_in_single_cells": r.atlas_lineage if isinstance(r.atlas_lineage, str) else None,
                    "cell_matches_prediction": bool(r.cell_match) if pd.notna(r.cell_match) else None,
                    "drug": r.drug, "points": int(r.points)})
            else:
                crit = json.loads(r.criteria)
                dossier.update({
                    "direction": "inhibit (rises in UC)" if (r.meta_log2fc or 0) > 0 else "restore (falls in UC)",
                    "stability": f"in the top 10 in {int(r.stability)} of 6 scorings",
                    "cell_family": r.cell_family, "meta_log2fc": round(float(r.meta_log2fc), 2),
                    "uc_papers": int(r.uc_papers),
                    "lights": {k: {"light": v[0], "detail": v[1]} for k, v in crit.items()},
                    "proposed_experiment": r.experiment,
                    "key_papers": [{k: x.get(k) for k in ("pmid", "year", "kind", "direction", "summary")}
                                   for x in papers.get(g, [])]})
                if key == "repurposing":
                    dossier["inhibitor"] = {"stage": r.inhibitor_stage, "drugs": list(r.inhibitor_drugs),
                                            "made_for_cancer": bool(r.cancer_drug)}
            rows.append(dossier)
        out[key] = rows
    return out


def previous_selection() -> list[dict]:
    """Genes of the last run's selection that are not in the decision pool, and where each one is now."""
    from .paths import ROOT
    p = ROOT / "runs" / PREVIOUS_RUN / "findings.json"
    if not p.exists():
        return []
    prev = [t["gene"] for t in json.loads(p.read_text(encoding="utf-8")).get("targets", [])]
    pl = {g["gene"]: k for k, rows in pool().items() for g in rows}
    clin = pd.read_parquet(PROCESSED / "clinical_list.parquet").set_index("gene") \
        if (PROCESSED / "clinical_list.parquet").exists() else pd.DataFrame()
    where = {}
    for key, title, f, *_ in LISTS:
        fp = PROCESSED / f"{f}.parquet"
        if fp.exists():
            for r in pd.read_parquet(fp).itertuples():
                where.setdefault(r.gene, (key, r.group))
    out = []
    for g in prev:
        if g in pl:
            continue
        if g in clin.index:
            st = "approved" if bool(clin.at[g, "approved"]) else "tried"
            reason = (f"a drug acting on it is {st} in UC or IBD, so it is not a target without therapy; it stays in "
                      f"the clinical list as reference")
            place = "In clinical validation"
        elif g in where:
            k, grp = where[g]
            reason = f"group {grp} of its list: its lights do not keep it among the first ten under every scoring"
            place = f"{TITLE[k]}, group {grp}"
        else:
            reason = "in none of the target lists (the screens set it aside)"
            place = "none"
        out.append({"gene": g, "now_in": place, "reason": reason})
    return out


def check(findings: dict, per_list: int | None = None) -> dict:
    """Check nominations and explicit abstentions against the decision rule. `per_list` is the number of genes per list of the rule the run was made under
    (verify.py reads it from the run's decision_pool.json; the run of 2026-11-28 has four); by default the live rule."""
    n_rule = per_list or PER_LIST
    P = pool(n_rule)
    allowed = {k: {g["gene"] for g in rows} for k, rows in P.items()}
    clin = _clinical_genes()
    targets = findings.get("targets", [])
    abstentions = findings.get("abstentions", [])
    problems = []
    seen = set()
    per = {k: 0 for k in allowed}
    abstained_per = {k: 0 for k in allowed}
    valid_targets = 0
    for t in targets:
        g, k = t.get("gene"), t.get("list")
        if k not in allowed:
            problems.append(f"{g}: list {k!r} is not one of {sorted(allowed)}")
            continue
        per[k] += 1
        item_ok = True
        if g not in allowed[k]:
            problems.append(f"{g}: not in the pool of {k}")
            item_ok = False
        if g in clin:
            problems.append(f"{g}: has a drug tried or approved in UC or IBD")
            item_ok = False
        if g in seen:
            problems.append(f"{g}: chosen twice")
            item_ok = False
        seen.add(g)
        if not t.get("evidence_ids"):
            problems.append(f"{g}: cites no evidence")
            item_ok = False
        if item_ok:
            valid_targets += 1

    if not isinstance(abstentions, list):
        problems.append("abstentions must be a list")
        abstentions = []
    for i, ab in enumerate(abstentions):
        if not isinstance(ab, dict):
            problems.append(f"abstentions[{i}]: must be an object")
            continue
        k = ab.get("list")
        if k not in allowed:
            problems.append(f"abstentions[{i}]: list {k!r} is not one of {sorted(allowed)}")
            continue
        status = ab.get("status")
        if status != ABSTENTION_STATUS:
            problems.append(f"abstentions[{i}] ({k}): status must be {ABSTENTION_STATUS!r}, got {status!r}")
            continue
        reason = ab.get("reason")
        if not isinstance(reason, str) or len(reason.strip()) < MIN_ABSTENTION_REASON_LEN:
            problems.append(f"abstentions[{i}] ({k}): reason is missing or too short (min {MIN_ABSTENTION_REASON_LEN} chars)")
            continue
        slots = ab.get("slots", 1)
        if not isinstance(slots, int) or isinstance(slots, bool) or slots < 1:
            problems.append(f"abstentions[{i}] ({k}): slots must be a positive integer, got {slots!r}")
            continue
        abstained_per[k] += slots

    slots_total = 0
    for k, n in per.items():
        if not allowed[k]:
            continue
        req = min(n_rule, len(allowed[k]))
        slots_total += req
        ab_k = abstained_per[k]
        if n > req:
            problems.append(f"{k}: {n} genes chosen, maximum {req} allowed")
        elif n + ab_k != req:
            problems.append(
                f"{k}: {n} genes chosen + {ab_k} abstained = {n + ab_k}, {req} slots required"
            )

    abstained_slots = sum(abstained_per.values())
    non_abstained = max(slots_total - abstained_slots, 0)
    abstention_rate = round(abstained_slots / slots_total, 4) if slots_total else 0.0
    conditional_coverage = round(valid_targets / non_abstained, 4) if non_abstained > 0 else None
    return {
        "rule": rule_text(n_rule),
        "chosen": len(targets),
        "per_list": per,
        "abstained_slots": abstained_slots,
        "abstained_per_list": abstained_per,
        "slots_total": slots_total,
        "abstention_rate": abstention_rate,
        "conditional_coverage": conditional_coverage,
        "problems": problems,
    }


def write(run_dir: Path) -> Path:
    P = pool()
    out = run_dir / "decision_pool.json"
    out.write_text(json.dumps({
        "rule": RULE_TEXT, "per_list": PER_LIST, "criteria": CRITERIA,
        "lists": [{"key": k, "title": t, "pool": P.get(k, [])} for k, t, *_ in LISTS],
        "previous_selection_not_in_pool": previous_selection()}, indent=1, ensure_ascii=False), encoding="utf-8")
    return out


def view(findings: dict, verdicts: dict | None = None, per_list: int | None = None) -> dict:
    """The decision for the report: per list, the chosen genes with their dossier and the reviewer's verdict,
    explicit abstentions, and the pool genes not chosen. `per_list`: the rule the run was made under (default: the live rule)."""
    n = per_list or PER_LIST
    P = pool(n)
    verdicts = verdicts or {}
    chosen = {t["gene"]: t for t in findings.get("targets", []) if t.get("list")}
    abstentions = findings.get("abstentions", []) if isinstance(findings.get("abstentions"), list) else []
    blocks = []
    abstained_slots = 0
    for k, title, *_ in LISTS:
        rows = P.get(k, [])
        picks = [t for t in findings.get("targets", []) if t.get("list") == k]
        ab_k = [a for a in abstentions if isinstance(a, dict) and a.get("list") == k]
        abstained_slots += sum(a.get("slots", 1) for a in ab_k if isinstance(a.get("slots", 1), int))
        dos = {r["gene"]: r for r in rows}
        blocks.append({"key": k, "title": title,
                       "cards": [{**t, "dossier": dos.get(t["gene"], {}), "verdict": verdicts.get(t["gene"])}
                                 for t in picks],
                       "abstentions": ab_k,
                       "not_chosen": [r for r in rows if r["gene"] not in chosen]})
    slots_total = sum(min(n, len(v)) for v in P.values() if v)
    return {"rule": rule_text(n), "per_list": n, "blocks": blocks, "previous": previous_selection(),
            "n": len(chosen), "abstained": abstained_slots,
            "abstention_rate": round(abstained_slots / slots_total, 4) if slots_total else 0.0,
            "pool": sum(len(v) for v in P.values())}


def check_generic_selection(
    findings: dict,
    *,
    allowed_pools: dict[str, set[str]],
    max_per_list: int = PER_LIST,
    min_per_list: int = 0,
    deduplicate: bool = True,
    min_reason_len: int = MIN_ABSTENTION_REASON_LEN,
) -> dict:
    """Disease-agnostic calibrated selection checker (supports 0..max_per_list nominations with structured abstentions)."""
    targets = findings.get("targets", [])
    abstentions = findings.get("abstentions", [])
    problems: list[str] = []
    seen: set[str] = set()
    per: dict[str, int] = {k: 0 for k in allowed_pools}
    abstained_per: dict[str, int] = {k: 0 for k in allowed_pools}
    valid_targets = 0

    for t in targets:
        g, k = t.get("gene"), t.get("list")
        if k not in allowed_pools:
            problems.append(f"{g}: list {k!r} is not one of {sorted(allowed_pools)}")
            continue
        per[k] += 1
        item_ok = True
        if g not in allowed_pools[k]:
            problems.append(f"{g}: not in eligible pool of {k}")
            item_ok = False
        if deduplicate and g in seen:
            problems.append(f"{g}: chosen twice across lists")
            item_ok = False
        seen.add(str(g))
        if not t.get("evidence_ids"):
            problems.append(f"{g}: cites no evidence")
            item_ok = False
        if item_ok:
            valid_targets += 1

    if not isinstance(abstentions, list):
        problems.append("abstentions must be a list")
        abstentions = []
    for i, ab in enumerate(abstentions):
        if not isinstance(ab, dict):
            problems.append(f"abstentions[{i}]: must be an object")
            continue
        k = ab.get("list")
        if k not in allowed_pools:
            problems.append(f"abstentions[{i}]: list {k!r} is not one of {sorted(allowed_pools)}")
            continue
        status = ab.get("status")
        if status != ABSTENTION_STATUS:
            problems.append(f"abstentions[{i}] ({k}): status must be {ABSTENTION_STATUS!r}, got {status!r}")
            continue
        reason = ab.get("reason")
        if not isinstance(reason, str) or len(reason.strip()) < min_reason_len:
            problems.append(f"abstentions[{i}] ({k}): reason is missing or too short (min {min_reason_len} chars)")
            continue
        slots = ab.get("slots", 1)
        if not isinstance(slots, int) or isinstance(slots, bool) or slots < 1:
            problems.append(f"abstentions[{i}] ({k}): slots must be a positive integer, got {slots!r}")
            continue
        abstained_per[k] += slots

    slots_total = 0
    for k in allowed_pools:
        n = per[k]
        ab_k = abstained_per[k]
        slots_total += max_per_list
        if n > max_per_list:
            problems.append(f"{k}: {n} genes chosen, maximum {max_per_list} allowed")
        if n < min_per_list:
            problems.append(f"{k}: {n} genes chosen, minimum {min_per_list} required")
        if n + ab_k != max_per_list:
            problems.append(f"{k}: {n} chosen + {ab_k} abstained = {n + ab_k}, {max_per_list} total slots expected")

    abstained_slots = sum(abstained_per.values())
    non_abstained = max(slots_total - abstained_slots, 0)
    abstention_rate = round(abstained_slots / slots_total, 4) if slots_total else 0.0
    conditional_coverage = round(valid_targets / non_abstained, 4) if non_abstained > 0 else None
    return {
        "chosen": len(targets),
        "valid_targets": valid_targets,
        "per_list": per,
        "abstained_slots": abstained_slots,
        "abstained_per_list": abstained_per,
        "slots_total": slots_total,
        "min_per_list": min_per_list,
        "max_per_list": max_per_list,
        "abstention_rate": abstention_rate,
        "conditional_coverage": conditional_coverage,
        "problems": problems,
    }


if __name__ == "__main__":
    import sys
    from .runs import current_run, run_dir
    d = run_dir(sys.argv[1]) if len(sys.argv) > 1 else current_run()
    p = write(d)
    r = json.loads(p.read_text(encoding="utf-8"))
    print(f"{p}: " + ", ".join(f"{L['key']} {len(L['pool'])}" for L in r["lists"]) +
          f"; previous selection not in the pool: {len(r['previous_selection_not_in_pool'])}")
