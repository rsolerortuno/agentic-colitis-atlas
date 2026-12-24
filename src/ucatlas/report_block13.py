"""B13-M71: the data behind the report tabs that Block 13 adds to the colitis atlas (surface and tissue safety; splicing genetics) and the parity document as HTML.

Everything shown is read from the tracked artifacts (`evals/block13/*.json`) or from the tables they came from; a table row cites an evidence record only if that record is in the graph
(the caller filters the ids). Nothing here changes a ranking or a score.
"""
from __future__ import annotations

import html
import json
import re

import pandas as pd

from .graph import evidence_id
from .paths import PROCESSED, ROOT

LAYER_LABEL = {"colon_sqtl": "Colon sQTL (splicing)", "colon_tuqtl": "Colon tuQTL (transcript usage)"}


def _json(rel: str) -> dict:
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def surface_view(pool: dict[str, list[dict]]) -> dict:
    """`pool` is decision.pool(): the four target lists of the orchestrator. Rows: surface call and normal-tissue proteome of each gene in them."""
    ev = _json("evals/block13/m63_surface_colitis.json")
    sg = pd.read_parquet(PROCESSED / "surface_genes.parquet").set_index("gene")
    npro = pd.read_parquet(PROCESSED / "normal_proteome.parquet").set_index("gene")
    organs = len(ev["parameters"]["vital_proteome"])
    rows, seen = [], set()
    for lst, items in pool.items():
        for it in items:
            g = it["gene"]
            if (lst, g) in seen:
                continue
            seen.add((lst, g))
            s = sg.loc[g] if g in sg.index else None
            p = npro.loc[g] if g in npro.index else None
            row = {"list": lst.replace("_", " "), "gene": g, "call": None if s is None else s["surface_call"], "basis": None if s is None else s["evidence"],
                   "organs": None if p is None else int(p["vital_protein_detected"]), "ts": None if p is None or pd.isna(p["vital_protein_ts_max"]) else round(float(p["vital_protein_ts_max"]), 2),
                   "tissue": None if p is None or pd.isna(p["vital_protein_ts_tissue"]) else p["vital_protein_ts_tissue"],
                   "enriched": None if p is None else bool(p["vital_protein_enriched"]), "evidence_ids": []}
            if s is not None and s["surface_call"] in ("surface", "internal"):
                row["evidence_ids"].append(evidence_id("surface_annotation", g))
            if p is not None:
                row["evidence_ids"].append(evidence_id("normal_tissue_proteome", g))
            rows.append(row)
    c1, c2 = ev["controls"]["1_surface_and_approved_drug_ITGA4_ITGB7"], ev["controls"]["2_gtex_layer_measures_what_it_claims"]
    c2v2 = corrected_control2()
    return {"surfaceome": ev["surfaceome"], "proteome": ev["normal_proteome"], "organs": organs, "agree": ev["agreement_with_biologics_surface_score"], "diff": ev["declared_differences_from_ccrcc"],
            "c1": c1, "c2": c2, "c2v2": c2v2, "post_hoc": ev["controls_post_hoc_context"], "rows": rows, "preregistered_in": ev["preregistered_in"]}


FRAGILE_LABEL = {"plasma_protein": "plasma", "colon_tissue": "colon"}       # the two layers whose estimates set the genetics light


def fragile_estimates() -> dict[tuple[str, str], float]:
    """(gene, layer) -> its q with a random-effects standard error, for the estimates flagged fragile to heterogeneity (B15, qtl_sensitivity.py); empty when it was not run."""
    out: dict = {}
    for f in sorted(PROCESSED.glob("mr_sensitivity_b15_*.parquet")):
        s = pd.read_parquet(f)
        for x in s[s["fragile_to_heterogeneity"].fillna(False).astype(bool)].itertuples():
            out[(x.gene, x.layer)] = float(x.q_random)
    return out


def flag_fragile(criteria: dict, gene: str, fragile: dict) -> dict:
    """B15: the text of a genetics light whose significant estimate was flagged fragile says so; the colour and the points do not change."""
    g = criteria.get("genetics")
    if not g:
        return criteria
    notes = [f"the {lab} estimate is fragile to heterogeneity between its instruments (q {q:.2f} with random effects)"
             for (gg, layer), q in sorted(fragile.items()) if gg == gene and (lab := FRAGILE_LABEL.get(layer)) and f"{lab} OR" in g[1]]
    return {**criteria, "genetics": [g[0], g[1] + "; " + "; ".join(notes)]} if notes else criteria


def k20_view() -> dict | None:
    """The agent arms at k = 20 (B15), from the tracked evaluation file; None when it does not exist."""
    p = ROOT / "evals" / "block13" / "b15_agent_arms_k20_uc.json"
    if not p.exists():
        return None
    d = json.loads(p.read_text(encoding="utf-8"))
    runs = [{"name": n.replace("2026-12-24_k20", ""), **e} for n, e in d["runs"].items()]
    det = [{"label": n.replace("deterministic_", "").replace("_", " "), **v} for n, v in d["deterministic_k20"].items()]
    return {"d": d, "runs": runs, "det": det, "evaluated": [r for r in runs if r["status"] == "evaluated"]}


def splicing_view() -> dict:
    s = _json("evals/block13/m64_qtl_colitis.json")
    loci = _json("evals/block13/m64_loci_context_colitis.json")
    pre = {t["gene"] for t in _json("preregistration.json")["targets"]}
    layers, rows, prereg_hits = [], [], []
    for name, l in s["layers"].items():
        layers.append({"name": name, "label": LAYER_LABEL.get(name, name), **{k: v for k, v in l.items() if k != "top"}, "loci": loci["layers"][name]})
        t = pd.read_parquet(PROCESSED / f"qtl_{name}.parquet")
        col = t[(t["q"] < 0.05) & (t["colocalises"] == True)].sort_values("q")      # noqa: E712 - NaN-safe comparison on an object column
        windows = {}
        for w in loci["layers"][name]["colocalising_largest_windows"]:
            for g in w["genes"]:
                windows[g] = (w["window"], w["n_genes"])
        for x in col.head(12).itertuples():
            rows.append({"layer": name, "label": LAYER_LABEL.get(name, name), "gene": x.gene, "or": round(float(x.or_per_sd), 3), "q": float(f"{x.q:.2g}"), "n": int(x.n_instruments),
                         "trait": x.coloc_trait, "h4": None if pd.isna(x.coloc_h4) else round(float(x.coloc_h4), 3), "window": windows.get(x.gene, (None, None))[0],
                         "evidence_ids": [evidence_id("mendelian_randomization_gut", f"{x.gene}|{name}")]})
        for x in col[col["gene"].isin(pre)].itertuples():
            w = windows.get(x.gene)
            prereg_hits.append({"gene": x.gene, "layer": LAYER_LABEL.get(name, name), "window": w[0] if w else None, "genes_in_window": w[1] if w else None,
                                "evidence_ids": [evidence_id("mendelian_randomization_gut", f"{x.gene}|{name}")]})
    p3, sens = "evals/block13/b15_mr_sensitivity_colitis.json", None             # B15: sensitivity to heterogeneity and pleiotropy, added after a review
    if (ROOT / p3).exists():
        m3 = _json(p3)
        sens = {"rows": [{"label": LAYER_LABEL.get(n, n), **v} for n, v in m3["layers"].items() if n in ("colon_sqtl", "colon_tuqtl")]}
    return {"layers": layers, "controls": s["controls"], "example": s["controls"]["splicing_only_example"], "loci": loci, "rows": rows, "prereg_hits": prereg_hits,
            "outcome": s["outcome"], "engine_sha256": s["engine_sha256"][:16], "v3": s["v3_reference"], "sensitivity": sens}


# ---- the parity document as HTML --------------------------------------------------------------------------------------------------------------------
def _inline(text: str) -> str:
    t = html.escape(text, quote=False)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<![\w*])\*([^*\n]+)\*(?![\w*])", r"<em>\1</em>", t)
    return t


def markdown_to_html(md: str) -> str:
    """The small subset the parity document uses: headings, paragraphs, pipe tables, bold, italic and code. Text is escaped."""
    out, para, lines, i = [], [], md.split("\n"), 0

    def flush():
        if para:
            out.append("<p>" + _inline(" ".join(para)) + "</p>")
            para.clear()

    while i < len(lines):
        ln = lines[i]
        if ln.startswith("|"):
            flush()
            block = []
            while i < len(lines) and lines[i].startswith("|"):
                block.append(lines[i])
                i += 1
            cells = lambda r: [c.strip() for c in r.strip().strip("|").split("|")]
            head, body = cells(block[0]), [cells(r) for r in block[2:]]
            out.append('<div class="tw"><table><thead><tr>' + "".join(f"<th>{_inline(c)}</th>" for c in head) + "</tr></thead><tbody>"
                       + "".join("<tr>" + "".join(f"<td>{_inline(c)}</td>" for c in r) + "</tr>" for r in body) + "</tbody></table></div>")
            continue
        m = re.match(r"^(#{1,3}) (.*)", ln)
        if m:
            flush()
            level = min(len(m.group(1)) + 1, 4)
            out.append(f"<h{level}>{_inline(m.group(2))}</h{level}>")
        elif ln.strip():
            para.append(ln.strip())
        else:
            flush()
        i += 1
    flush()
    return "\n".join(out)


def parity_html() -> str:
    md = (ROOT / "docs" / "universal-core-parity.md").read_text(encoding="utf-8")
    md = md.split("\n", 1)[1]                 # the first heading is replaced by the panel's own title
    return markdown_to_html(md)


CORRECTED_CONTROL2 = ("CPS1", "CYP2E1", "SFTPB", "TNNT2")      # liver, liver, lung, heart: pre-registered in evals/history.md (B14) after control 2 failed


def corrected_control2(required: int = 3) -> dict:
    """B14: the corrected control 2, designed after the failure of the original (plasma proteins as liver controls): at least `required` of four tissue-restricted, non-plasma proteins are tissue-enriched."""
    d = pd.read_parquet(PROCESSED / "normal_proteome.parquet").drop_duplicates("gene").set_index("gene")
    items = []
    for g in CORRECTED_CONTROL2:
        p = d.loc[g] if g in d.index else None
        items.append({"gene": g, "ts_max": None if p is None else round(float(p["vital_protein_ts_max"]), 2), "tissue": None if p is None else p["vital_protein_ts_tissue"],
                      "enriched": bool(p["vital_protein_enriched"]) if p is not None else False})
    n = sum(i["enriched"] for i in items)
    return {"items": items, "enriched": n, "required": required, "met": n >= required}
