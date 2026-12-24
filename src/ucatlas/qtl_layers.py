"""B13-M64: colon splicing (sQTL) and transcript-usage (tuQTL) Mendelian randomisation in the colitis atlas.

Runs the layers `colon_sqtl` and `colon_tuqtl` of config.yaml (`qtl_mr`) with the common engine (ucatlas.qtl_mr, byte-identical to the ccRCC one) and judges the structural
controls fixed in evals/history.md before any estimate existed: S1, overlap of the splicing layer with the v3 colon-tissue eQTL layer, and the rule that names the
splicing-only example gene. The v3 tables (mr_colon.parquet, mr_pqtl.parquet) are only read.
Outputs: data/processed/qtl_<layer>.parquet, qtl_<layer>_instruments.parquet and the tracked summary evals/block13/m64_qtl_colitis.json. `load()` writes the graph records
and is run only at B13-M70 (the graph is frozen until then).
"""
from __future__ import annotations

import hashlib
import json
from datetime import date

import pandas as pd

from . import qtl_controls, qtl_mr
from .paths import PROCESSED, RAW, ROOT

SUMMARY = ROOT / "evals" / "block13" / "m64_qtl_colitis.json"
LAYERS = ("colon_sqtl", "colon_tuqtl")
PREREGISTERED = "evals/history.md (this repository), commit 4e5c597, before any estimate existed"


def _donors(layer: str, c: dict) -> int | None:
    st = pd.read_parquet(RAW / "extra" / "ot_study.parquet", columns=["studyId", "nSamples"])
    ids = set(qtl_mr.select_studies(c["layers"][layer]["select"])["studyId"])
    v = st[st["studyId"].isin(ids)]["nSamples"].max()
    return None if pd.isna(v) else int(v)


def run(write: bool = True, layers: tuple[str, ...] = LAYERS) -> dict:
    c = qtl_mr.cfg()
    tables, out = {}, {}
    for name in layers:
        r = qtl_mr.run_layer(name, c)
        if r["status"] != "ok":
            out[name] = r
            continue
        t = r["genes"]
        tables[name] = t
        sig = t[t["q"] < c["q_coloc"]]
        out[name] = {"status": "ok", "exposure_kind": c["layers"][name]["exposure_kind"], "studies_selected": r["studies_selected"], "donors_max": _donors(name, c),
                     "credible_sets": r["credible_sets"], "instruments_used": int(len(r["instruments"])), "genes_tested": r["genes_tested"],
                     "significant_q05": int(len(sig)), "colocalising": int(t.get("colocalises", pd.Series(dtype=object)).fillna(False).astype(bool).sum()),
                     "lambda_inflation": None if qtl_mr.inflation(t) is None else round(qtl_mr.inflation(t), 3),
                     "top": [{"gene": x.gene, "or_per_sd": round(float(x.or_per_sd), 3), "p": float(f"{x.p:.3g}"), "q": float(f"{x.q:.3g}"), "n_instruments": int(x.n_instruments)}
                             for x in t.head(10).itertuples()]}
        if write:
            t.to_parquet(PROCESSED / f"qtl_{name}.parquet", index=False)
            r["instruments"].to_parquet(PROCESSED / f"qtl_{name}_instruments.parquet", index=False)
    v3 = pd.read_parquet(PROCESSED / "mr_colon.parquet")
    eqtl, plasma = v3[v3["layer"] == "colon_tissue"], pd.read_parquet(PROCESSED / "mr_pqtl.parquet")
    summary = {"milestone": "B13-M64", "date": date.today().isoformat(), "atlas": "colitis", "preregistered_in": PREREGISTERED,
               "engine_sha256": hashlib.sha256((ROOT / "src" / "ucatlas" / "qtl_mr.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest(),     # the same on every checkout, whatever its line endings "outcome": c["outcome"]["name"],
               "layers": out, "v3_reference": {"colon_tissue_genes": int(len(eqtl)), "plasma_proteins": int(len(plasma))}}
    if tables:
        summary["controls"] = {
            "S1_splicing_overlaps_expression": {n: qtl_controls.overlap_control(t, eqtl, c["q_coloc"], 5) for n, t in tables.items()},
            "splicing_only_example": qtl_controls.splicing_only_example(tables, [eqtl, plasma], c["q_coloc"])}
        judged = [v for v in summary["controls"]["S1_splicing_overlaps_expression"].values() if v.get("testable")]
        summary["controls"]["judged"] = len(judged)
        summary["controls"]["every_judged_control_met"] = all(v["met"] for v in judged) if judged else None
    if write:
        SUMMARY.parent.mkdir(parents=True, exist_ok=True)
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def load(store=None) -> int:
    """One mendelian_randomization_gut record per gene and splicing layer (same evidence type and id scheme as the v3 gut layers)."""
    from .graph import V4_BUILD_DATE, GraphStore, evidence_id
    store = store or GraphStore()
    n = 0
    with store.batch():
        store.add_node("DATASET:MR_COLON_SPLICING_UC", "Dataset", "Mendelian randomisation: colon sQTL and tuQTL (GTEx v10; Open Targets 26.09) on UC GWAS")
        for name in LAYERS:
            f = PROCESSED / f"qtl_{name}.parquet"
            if not f.exists():
                continue
            for x in pd.read_parquet(f).itertuples():
                node = store.resolve(x.gene)
                if not node or node["type"] != "Gene":
                    continue
                rec = {"gene": x.gene, "exposure": f"{x.exposure_kind}, per SD", "layer": name, "tissue_or_cell": x.label, "outcome": "ulcerative colitis", "method": x.method,
                       "n_instruments": int(x.n_instruments), "beta": round(float(x.beta), 4), "se": round(float(x.se), 4), "odds_ratio_per_sd": round(float(x.or_per_sd), 3),
                       "p": float(f"{x.p:.3g}"), "q": float(f"{x.q:.3g}"), "significant": bool(x.q < 0.05), "study": x.studyId,
                       "direction": "higher exposure raises UC risk" if x.beta > 0 else "higher exposure lowers UC risk"}
                if getattr(x, "colocalises", None) is not None and not pd.isna(x.colocalises):
                    rec["colocalises_with_ibd_gwas"] = bool(x.colocalises)
                ev = store.add_evidence(evidence_id("mendelian_randomization_gut", f"{x.gene}|{name}"), "mendelian_randomization_gut",
                                        "DATASET:MR_COLON_SPLICING_UC", V4_BUILD_DATE, **rec)
                store.add_claim(node["id"], "causal_estimate_for", "DATASET:MR_COLON_SPLICING_UC", ev)
                n += 1
    return n


if __name__ == "__main__":
    s = run()
    print(json.dumps({k: s[k] for k in ("layers", "controls") if k in s}, indent=1))
