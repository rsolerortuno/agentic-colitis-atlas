"""B15: the splicing rule moves nothing but the text of the genetics light (rule 3 of the B15 pre-registration in evals/history.md).

usage: python scripts/b15_splicing_light_check.py BEFORE_DIR
BEFORE_DIR holds copies of the tables built by the code of commit d2249bd (before B15): validation_{shortlist,known,repurposing,shortlist_calibration}.parquet
and validation_{shortlist,known,repurposing}_summary.json. The script compares them with data/processed, writes evals/block13/b15_splicing_light_colitis.json and
exits with 1 when the rule is broken: every column other than `criteria` identical (scores, ranks, groups, stability), every colour identical, every text identical
except the genetics light.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PROCESSED = ROOT / "data" / "processed"
OUT = ROOT / "evals" / "block13" / "b15_splicing_light_colitis.json"
TABLES = ("validation_shortlist", "validation_known", "validation_repurposing", "validation_shortlist_calibration")
SUMMARIES = ("validation_shortlist_summary", "validation_known_summary", "validation_repurposing_summary")
BEFORE_COMMIT = "d2249bd"


def _col(s: pd.Series) -> list[str]:
    return [json.dumps(v, default=str, sort_keys=True) for v in s.tolist()]


def compare(before: Path) -> dict:
    out, broken = {"before_commit": BEFORE_COMMIT, "tables": {}, "summaries": {}}, []
    for name in TABLES:
        a, b = pd.read_parquet(before / f"{name}.parquet"), pd.read_parquet(PROCESSED / f"{name}.parquet")
        e = {"rows": int(len(b))}
        if list(a.columns) != list(b.columns) or len(a) != len(b) or a.gene.tolist() != b.gene.tolist():
            broken.append(f"{name}: columns, length or gene order differ")
            out["tables"][name] = e
            continue
        other = [c for c in a.columns if c != "criteria" and _col(a[c]) != _col(b[c])]
        e["columns_other_than_criteria_that_differ"] = other
        if other:
            broken.append(f"{name}: {other} differ")
        colour, text, note = [], [], []
        for g, ca, cb in zip(a.gene, a.criteria, b.criteria):
            ca, cb = json.loads(ca), json.loads(cb)
            for k in ca:
                if ca[k][0] != cb[k][0]:
                    colour.append((g, k, ca[k][0], cb[k][0]))
                if ca[k][1] != cb[k][1]:
                    text.append((g, k))
                    if k == "genetics" and "splicing estimate" in cb[k][1]:
                        note.append({"gene": g, "colour": cb[k][0], "text": cb[k][1]})
        e["colour_changes"] = colour
        e["text_changes_outside_genetics"] = [t for t in text if t[1] != "genetics"]
        e["genetics_texts_changed"] = sum(1 for t in text if t[1] == "genetics")
        e["genes_with_a_splicing_sentence"] = note
        if colour:
            broken.append(f"{name}: colours changed {colour}")
        if e["text_changes_outside_genetics"]:
            broken.append(f"{name}: texts changed outside the genetics light")
        out["tables"][name] = e
    for name in SUMMARIES:
        same = json.loads((before / f"{name}.json").read_text(encoding="utf-8")) == json.loads((PROCESSED / f"{name}.json").read_text(encoding="utf-8"))
        out["summaries"][name] = {"identical": same}
        if not same:
            broken.append(f"{name}: differs")
    out["rule_holds"], out["broken"] = not broken, broken
    return out


if __name__ == "__main__":
    res = compare(Path(sys.argv[1]))
    OUT.write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({"rule_holds": res["rule_holds"], "broken": res["broken"],
                      "genes_with_a_splicing_sentence": {k: [x["gene"] for x in v["genes_with_a_splicing_sentence"]] for k, v in res["tables"].items()}}, indent=1))
    sys.exit(0 if res["rule_holds"] else 1)
