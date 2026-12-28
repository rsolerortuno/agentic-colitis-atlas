"""Reconstruct the six private review records without publishing third-party extracts."""
from pathlib import Path
import json
import re
import html
import argparse

ROOT = Path(__file__).resolve().parents[1]
ACTIONS = {
    "agent_findings.expression[5]": "Omit the eight-cohort count and comparative wording.",
    "agent_findings.external[0]": "Omit the unsupported ranking.",
    "agent_findings.literature[0]": "Omit both the replication and cross-gene comparisons.",
    "agent_findings.pathways[1]": "Omit the shared-receptor comparison and dependent inference.",
    "targets.TUFM": "Omit the unsupported description and dependent inference from the rationale.",
}


def archived_report(run, out):
    """The report of the archived run the review sheet is about (the published report is now the one of the run X6c): rendered again from that run."""
    import sys
    sys.path.insert(0, str(ROOT / "src"))
    from ucatlas.render import render
    return render(ROOT / "runs" / run / "findings.json", out=out).read_text(encoding="utf8")


def cases(tmp=None):
    import tempfile
    audit = json.loads((ROOT / "evals/claim_check.json").read_text(encoding="utf8"))
    out = Path(tmp) / "archived_report.html" if tmp else Path(tempfile.mkdtemp()) / "archived_report.html"
    report = archived_report(audit["run"], out)
    record = json.loads((ROOT / "runs" / audit["run"] / "findings.json").read_text(encoding="utf8"))
    appendix = {eid: (anchor, html.unescape(re.sub("<[^>]+>", "", body)).strip())
                for anchor, body, eid in re.findall(
                    r'<div class="ev" id="([^"]+)">([^<]*(?:(?!</div>).)*?)<code>(EV:[^<]+)</code></div>',
                    report, re.S)}
    for location, flags in audit["flagged"].items():
        if location.startswith("targets."):
            item = next(t for t in record["targets"] if t["gene"] == location.split(".")[1])
        else:
            name, idx = location.split(".")[1].rstrip("]").split("[")
            item = record["agent_findings"][name]["findings"][int(idx)]
        for flag in flags:
            cited = []
            for eid in item["evidence_ids"]:
                anchor, excerpt = appendix[eid]
                cited.append(dict(id=eid, anchor="#" + anchor, displayed_excerpt=excerpt))
            yield dict(run=audit["run"], location=location, flag=flag, statement=item.get("statement") or item["rationale"],
                       cited=cited, action=ACTIONS[location], human_review="pending", eligible_for_blind_test=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    records = list(cases())
    assert len(records) == 6 and all(r["cited"] for r in records)
    parser.parse_args().output.write_text(json.dumps(records, ensure_ascii=False, indent=2), encoding="utf8")
