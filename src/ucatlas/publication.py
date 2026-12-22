"""Publication views of the stored benchmark. No live graph or LLM required."""
from pathlib import Path
import json
import re
from html import escape

ROOT = Path(__file__).resolve().parents[2]
SETS = {"clinical_targets": "UC clinical targets", "temporal_holdout": "First UC trial ≥ 2018",
        "temporal_wide": "First UC trial ≥ 2016"}
HEAD = ["Reference", "Score", "Universe", "AUROC (95% CI)", "Recall@100", "Median rank"]
START = "<!-- benchmark:start -->"
END = "<!-- benchmark:end -->"
NOTE = ("Retrospective recovery of clinical references. The 59 labels are distinct from the 16 decision cards. "
        "Convergence v1 reuses literature and drug history. The target profile excludes direct clinical "
        "history but predicted tractability can include ligand history. Earlier trials were excluded from "
        "the temporal comparisons, but inputs were not frozen at the cutoffs. The 2018 set is small and the "
        "2016 expansion was exploratory. Tied scores can make single-run top-100 counts unstable.")
SCOPE = ("The automatic checks cover evidence links, numeric bindings, precision and limited direction rules. "
         "Sonnet reviewed an earlier draft. Codex reviewed the corrected text. Neither is a human review. "
         "The 12 seeded cases tested Sonnet only. In the archived run of 28 November, a model reader flagged "
         "6 of 677 atomic claims across 140 statements as absent from the cited evidence. "
         "The historical audit below retains the original wording.")


def rows(data, compact=False):
    for group, label in SETS.items():
        for name, result in data[group].items():
            if compact and name not in ("target profile (M14)", "predicted tractability alone",
                                         "expression alone", "convergence v1 (incl. literature + drugs)"):
                continue
            n = result["n_gold"]
            rate = result["recall_at_100"]
            # Stored recall has three decimals. Only recover a count when uniquely determined.
            hits, = [k for k in range(min(n, 100) + 1) if round(k / n, 3) == rate]
            lo, hi = result["auroc_ci95"]
            yield [label, name, f"{result['universe']:,}", f"{result['auroc']:.3f} ({lo:.3f}–{hi:.3f})",
                   f"{hits}/{n} ({100 * hits / n:.1f}%)", f"{result['median_rank']:,}"]


def markdown(data, compact=False):
    def line(values):
        return "| " + " | ".join(values) + " |"
    return "\n".join([START, NOTE, "", line(HEAD), line(["---"] * len(HEAD)),
                      *map(line, rows(data, compact)), END])


def html_table(data):
    def line(values, tag):
        return "<tr>" + "".join(f"<{tag}>{escape(x)}</{tag}>" for x in values) + "</tr>"
    return ('<div class="tw"><table><thead>' + line(HEAD, "th") + "</thead><tbody>" +
            "".join(line(row, "td") for row in rows(data)) + "</tbody></table></div>")


def regenerate(root=ROOT, check=False):
    data = json.loads((root / "evals/results.json").read_text(encoding="utf-8"))
    for rel in ["README.md", "evals/results.md", "docs/manuscript-table.md"]:
        path = root / rel
        text = path.read_text(encoding="utf-8")
        begin = text.index(START)
        end = text.index(END, begin) + len(END)
        new = text[:begin] + markdown(data, rel == "README.md") + text[end:]
        if new != text:
            if check:
                raise ValueError(f"Stale benchmark in {rel}")
            path.write_text(new, encoding="utf-8")
    report = root / "reports/uc_report.html"
    text = report.read_text(encoding="utf-8")
    if html_table(data) not in text:
        if check:
            raise ValueError("Stale benchmark in report")
        # A fresh render is needed to update the plot as well.
        raise ValueError("Render the report with updated evaluation data first")


if __name__ == "__main__":
    regenerate()


# Explicit display-only omissions for the five statements flagged in the November audit.
# The historical evidence appendix and the reader's verbatim objections remain unchanged.
EDITS = (
    ("CHI3L1 is among the largest and most reproducible increases (inflamed MSCCR log2FC ",
     "CHI3L1 increases in this comparison (inflamed MSCCR log2FC "),
    ("3.8187</span>, up in all eight cohorts)", "3.8187</span>)"),
    (", and its Open Targets association ranks outside the top 150 of the genes in the graph.", "."),
    ("SerpinB5 is the pool gene with the most direct pro-disease functional literature. ", ""),
    (" The evidence is two recent single studies with no independent replication.", ""),
    ("It shares its receptor with CXCL1, so the circuit data do not single CXCL3 out; bulk", "Bulk"),
    ("Drug route and safety: TUFM is a ubiquitous mitochondrial gene, so a drug would need to act in one cell type. ", ""),
    ("The expert review was made twice:", "The LLM-assisted review was made twice:"),
)


def editorial_view(text, run):
    if run != "2026-11-28":
        return text
    for old, new in EDITS:
        text = text.replace(old, new)
    heading = "<h3>Reading check</h3>"
    return text.replace(heading, heading + '<p class="small">' + SCOPE +
                        " Six flagged clauses were omitted or shortened for display. "
                        "These edits have not undergone a new human review.</p>")

