"""Publication views of the stored benchmark. No live graph or LLM required."""
from html import escape
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SETS = {
    "clinical_targets": "UC clinical targets",
    "temporal_holdout": "First UC trial ≥ 2018 (descriptive, n=4)",
    "temporal_wide": "First UC trial ≥ 2016 (exploratory, n=20)",
}
HEAD = ["Reference", "Score", "Universe (prevalence)", "AP (95% CI)", "AUROC (95% CI)", "Recall@100", "Median rank"]
START = "<!-- benchmark:start -->"
END = "<!-- benchmark:end -->"
NOTE = (
    "Retrospective recovery of clinical references (tie-aware step-function Average Precision [AP] as primary metric; "
    "midrank AUROC and tie-aware Recall@100 as secondary). Genes without a UC clinical label are unlabeled (untested), "
    "not confirmed negatives. Prevalence (n/universe) is the random-ranking AP baseline. Step-function AP groups tied "
    "scores by threshold and differs from trapezoidal PR-AUC. The 59 clinical references are distinct from the 16 "
    "decision cards (each reference = 1.69 pp of Recall@100). Convergence v1 reuses literature and drug history; the "
    "target profile excludes direct UC clinical drug history, while predicted tractability retains ligand history "
    "(tested separately without ligand history). The temporal rows below are retrospective (preserved for continuity): "
    "≥ 2018 (n = 4) is descriptive and ≥ 2016 (n = 20) is exploratory retrospective; strictly dated holdouts with "
    "inputs frozen before 2016-01-01 and 2020-01-01 (excluding post-cutoff/unknown-dated evidence and non-freezable "
    "Open Targets 26.09 snapshots) are reported alongside in docs/temporal-holdout.md and evals/temporal_holdout.json. "
    "Intervals use a stratified paired bootstrap (2,000 replicates, seed 42)."
)
SCOPE = (
    "The automatic checks cover evidence links, numeric bindings, precision and limited direction rules. "
    "Sonnet reviewed an earlier draft. Codex reviewed the corrected text. Neither is a human review. "
    "The 12 seeded cases tested Sonnet only. In the archived run of 28 November, a model reader flagged "
    "6 of 677 atomic claims across 140 statements as absent from the cited evidence. "
    "The historical audit below retains the original wording."
)


def _format_recall100(result: dict) -> str:
    n = result["n_gold"]
    det = result.get("recall_at_100_detail")
    if det is not None:
        if det["tie_at_cutoff"] and det["min_hits"] != det["max_hits"]:
            return (
                f"{det['min_hits']}–{det['max_hits']}/{n} "
                f"(exp {det['expected_hits']:.1f}, {100 * det['expected']:.1f}%)"
            )
        hits = det["min_hits"]
        return f"{hits}/{n} ({100 * hits / n:.1f}%)"
    rate = result["recall_at_100"]
    hits, = [k for k in range(min(n, 100) + 1) if round(k / n, 3) == rate]
    return f"{hits}/{n} ({100 * hits / n:.1f}%)"


def _format_rank(val) -> str:
    if val is None:
        return "—"
    if isinstance(val, float) and not val.is_integer():
        return f"{val:,.1f}"
    return f"{int(val):,}"


def rows(data, compact=False):
    compact_keep = (
        "target profile (M14)",
        "target profile, tractability without ligand history",
        "predicted tractability alone",
        "expression alone",
        "convergence v1 (incl. literature + drugs)",
    )
    for group, label in SETS.items():
        for name, result in data[group].items():
            if compact and name not in compact_keep:
                continue
            prev = result.get("prevalence", result["n_gold"] / result["universe"])
            ap = result.get("ap")
            ap_ci = result.get("ap_ci95")
            ap_cell = f"{ap:.4f} ({ap_ci[0]:.4f}–{ap_ci[1]:.4f})" if (ap is not None and ap_ci) else "—"
            lo, hi = result["auroc_ci95"]
            yield [
                label,
                name,
                f"{result['universe']:,} ({100 * prev:.2f}%)",
                ap_cell,
                f"{result['auroc']:.3f} ({lo:.3f}–{hi:.3f})",
                _format_recall100(result),
                _format_rank(result["median_rank"]),
            ]


def paired_markdown(data, group="clinical_targets") -> str:
    comps = data.get("paired_comparisons", {}).get(group, [])
    if not comps:
        return ""
    head = ["Comparator (A vs B)", "AP (A)", "AP (B)", "ΔAP (A − B)", "95% paired CI", "Two-sided p"]
    lines = [
        "| " + " | ".join(head) + " |",
        "| " + " | ".join(["---"] * len(head)) + " |",
    ]
    for r in comps:
        lo, hi = r["delta_ap_ci95"]
        p = "< 0.001" if r["bootstrap_p_two_sided"] == 0.0 else f"{r['bootstrap_p_two_sided']:.3f}"
        lines.append(
            f"| {r['score_a']} vs {r['score_b']} | {r['ap_a']:.4f} | {r['ap_b']:.4f} | "
            f"{r['delta_ap']:+.4f} | [{lo:+.4f}, {hi:+.4f}] | {p} |"
        )
    return "\n".join(lines)


def markdown(data, compact=False):
    def line(values):
        return "| " + " | ".join(values) + " |"
    parts = [START, NOTE, "", line(HEAD), line(["---"] * len(HEAD)), *map(line, rows(data, compact))]
    if not compact and data.get("paired_comparisons", {}).get("clinical_targets"):
        parts.extend([
            "",
            "### Pre-specified paired ΔAP comparisons (UC clinical targets, n = 59)",
            "",
            paired_markdown(data, "clinical_targets"),
        ])
    parts.append(END)
    return "\n".join(parts)


def html_table(data):
    def line(values, tag):
        return "<tr>" + "".join(f"<{tag}>{escape(x)}</{tag}>" for x in values) + "</tr>"
    return (
        '<div class="tw"><table><thead>'
        + line(HEAD, "th")
        + "</thead><tbody>"
        + "".join(line(row, "td") for row in rows(data))
        + "</tbody></table></div>"
    )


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
    return text.replace(
        heading,
        heading + '<p class="small">' + SCOPE +
        " Six flagged clauses were omitted or shortened for display. "
        "These edits have not undergone a new human review.</p>",
    )
