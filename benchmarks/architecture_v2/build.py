"""Build the colitis four-option benchmark (Block 18 v2, X2): integrated, masked evidence dossiers with rubric-derived answers.

The design of the ccRCC benchmark of 2026-11-04 (benchmarks/architecture_v2 of the ccRCC repository), moved to the ulcerative colitis atlas: many heterogeneous records per case,
look-alike distractors from other entities, decisive details hidden among irrelevant ones, and one integrated verdict that depends on several layers. Every dossier is built
from the processed atlas tables (read-only). Gene names are replaced by ENTITY codes. Half of the dossiers are native; the other half are counterfactual copies of a native
dossier with one decisive record changed (recorded in provenance.json). Answers come from the rubric in PROTOCOL, which every arm also receives, so the task is integration of
supplied evidence under stated definitions, not guessing hidden criteria.

The rubric uses the definitions of the atlas wherever it has one: the significance level of the expression layer (BH padj < 0.05, config.yaml `expression.padj`); the composition
verdict (src/ucatlas/composition.py: intrinsic when the adjusted change stays significant in the same direction and keeps at least half of its size, partly composition when it stays
significant but loses more, composition otherwise); the vital-organ enrichment of the normal-tissue proteome (config.yaml `surface_safety`); the curated surface call
(`surface_genes`). The two thresholds that are the benchmark's own (a change is replicated when at least 4 of the 8 cohorts show it; Mendelian randomisation counts at q < 0.05)
are stated in the protocol that every arm receives. The twelve genes are drawn, not chosen: a seeded draw of three genes of each verdict class among the genes whose dossier is
complete, so that no gene was picked for its biology.
"""
from __future__ import annotations

import copy
import hashlib
import json
import random
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PROCESSED = ROOT / "data" / "processed"
HERE = Path(__file__).parent
FROZEN = HERE / "frozen"

QUESTIONS = ["up_in_inflamed", "replicated", "tissue_intrinsic", "surface_accessible", "vital_safety_concern", "genetic_support"]
VERDICTS = ["surface_target_candidate", "loss_biomarker", "influx_signal", "needs_more_data"]
COHORTS = [("GSE109142", "uc_vs_control"), ("GSE117993", "uc_vs_control"), ("GSE165512", "uc_vs_control"), ("GSE16879", "uc_vs_control"),
           ("GSE193677", "inflamed_vs_control"), ("GSE206285", "uc_vs_control"), ("GSE73661", "uc_vs_control"), ("GSE92415", "uc_vs_control")]
ARMS_SHOWN = ["infliximab", "golimumab", "vedolizumab", "ustekinumab"]
SEED = 20261227
PER_CLASS = 3          # genes drawn per verdict class
N_DISTRACTORS = 12

PROTOCOL = """Definitions (apply them to the records of the TARGET entity only; records of other entities are not evidence
about it). Each sub-question is answered yes, no or insufficient. Missing data are insufficient, never no.
1 up_in_inflamed: bulk_meta record (meta-analysis of eight cohorts of UC mucosa against control). yes if padj<0.05 and
  log2fc>0; no if padj<0.05 and log2fc<0; insufficient if padj>=0.05 or no bulk_meta record.
2 replicated: reference direction = the bulk_meta record, which must have padj<0.05 (otherwise insufficient). Independent
  evidence: the cohort_de records (one per cohort, up to eight). yes if at least 4 cohort_de records have padj<0.05 in the
  reference direction and none has padj<0.05 in the opposite direction; no if any cohort_de record has padj<0.05 in the
  opposite direction; insufficient otherwise.
3 tissue_intrinsic: composition_adjusted record (the change before and after adjusting the bulk expression for the cell
  composition of the biopsy). The adjusted change is significant when adjusted_padj<0.05 and it has the same sign as the
  unadjusted one. retained = adjusted_log2fc / unadjusted_log2fc, set to 0 if negative and to 1.5 if above 1.5.
  yes if the adjusted change is significant and retained>=0.5 (it keeps at least half of its size: a tissue change); no if
  it is not significant (the bulk change is cells arriving or leaving, or it reverses); insufficient if it is significant and
  retained<0.5 (only partly independent of the composition) or if there is no record.
  pct_expressing in single_cell_inflamed is the share of cells with any expression and is NOT the transcript share.
4 surface_accessible: surface_annotation record. yes if surface_call = surface; no if internal or secreted; insufficient if
  unknown or no record.
5 vital_safety_concern: normal_proteome record (protein in the vital organs of the normal-tissue proteome; the colon is not a
  vital organ here). yes if vital_protein_enriched is true; no if a record exists and vital_protein_enriched is false;
  insufficient if there is no record.
6 genetic_support: mr_plasma and mr_colon records (Mendelian randomisation of plasma protein and of colon expression
  against ulcerative colitis). yes if any of them has q<0.05; no if at least one exists and none has q<0.05; insufficient if
  there is none.
verdict (first rule that applies):
  surface_target_candidate: up_in_inflamed=yes, replicated=yes, tissue_intrinsic=yes, surface_accessible=yes and
    vital_safety_concern=no;
  loss_biomarker: up_in_inflamed=no and replicated=yes;
  influx_signal: tissue_intrinsic=no and up_in_inflamed is not no;
  needs_more_data: otherwise.
single_cell_inflamed, proteome_uc and drug_response records are context: none of the definitions uses them."""


def _f(x, nd=4):
    return None if x is None or pd.isna(x) else (float(f"{x:.3g}") if abs(x) < 1e-3 and x != 0 else round(float(x), nd))


def _by_gene(df: pd.DataFrame) -> dict:
    return {g: d for g, d in df.groupby("gene", sort=False)}


def tables() -> dict:
    """The processed tables, each indexed by gene (read-only)."""
    P = PROCESSED
    de = pd.read_parquet(P / "de_results.parquet", columns=["gene", "cohort", "contrast", "log2fc", "padj", "n1", "n2"])
    keep = pd.Series(False, index=de.index)
    for cohort, contrast in COHORTS:
        keep |= (de.cohort == cohort) & (de.contrast == contrast)
    sc = pd.read_parquet(P / "sc_celltype_share.parquet", columns=["gene", "health", "cluster", "compartment", "pct_expressing", "share"])
    sc = sc[sc.health == "inflamed"]
    resp = pd.read_parquet(P / "response_genes.parquet", columns=["gene", "arm", "cohort", "diff_nr_minus_r", "padj"])
    resp = resp[resp.arm.isin(ARMS_SHOWN)]
    mrc = pd.read_parquet(P / "mr_colon.parquet", columns=["gene", "layer", "label", "n_instruments", "method", "or_per_sd", "p", "q"])
    mrc = mrc.sort_values("q").groupby("gene", sort=False).head(3)
    return {
        "meta": _by_gene(pd.read_parquet(P / "meta.parquet")), "de": _by_gene(de[keep]),
        "comp": _by_gene(pd.read_parquet(P / "composition_effect.parquet")), "sc": _by_gene(sc), "prot": _by_gene(pd.read_parquet(P / "proteomics.parquet")),
        "surface": _by_gene(pd.read_parquet(P / "surface_genes.parquet")), "npr": _by_gene(pd.read_parquet(P / "normal_proteome.parquet")),
        "pqtl": _by_gene(pd.read_parquet(P / "mr_pqtl.parquet")), "mrc": _by_gene(mrc), "resp": _by_gene(resp)}


def records(gene: str, t: dict) -> list[dict]:
    """All dossier records for one gene (type + fields), without ids or entity codes."""
    out = []
    m = t["meta"].get(gene)
    if m is not None:
        for r in m.itertuples():
            out.append({"type": "bulk_meta", "log2fc": _f(r.meta_log2fc), "padj": _f(r.meta_padj), "n_cohorts": int(r.k), "cohorts_significant_up": int(r.n_sig_up),
                        "cohorts_significant_down": int(r.n_sig_down)})
    de = t["de"].get(gene)
    if de is not None:
        order = {c: i for i, (c, _) in enumerate(COHORTS)}
        for r in sorted(de.itertuples(), key=lambda r: order[r.cohort]):
            out.append({"type": "cohort_de", "cohort": r.cohort, "log2fc": _f(r.log2fc), "padj": _f(r.padj), "n_disease": int(r.n1), "n_control": int(r.n2)})
    ce = t["comp"].get(gene)
    if ce is not None:
        for r in ce.itertuples():
            out.append({"type": "composition_adjusted", "unadjusted_log2fc": _f(r.unadjusted_log2fc), "adjusted_log2fc": _f(r.adjusted_log2fc),
                        "adjusted_padj": _f(r.adjusted_padj)})
    sc = t["sc"].get(gene)
    if sc is not None and len(sc):
        top = sc.sort_values("share", ascending=False).head(5)
        out.append({"type": "single_cell_inflamed", "groups": [{"cell_group": r.cluster, "compartment": r.compartment, "share_of_transcripts": _f(r.share, 3),
                                                                  "pct_expressing": _f(r.pct_expressing, 1)} for r in top.itertuples()]})
    pr = t["prot"].get(gene)
    if pr is not None:
        for r in pr.itertuples():
            out.append({"type": "proteome_uc", "log2_ratio": _f(r.log2_ratio), "padj": _f(r.padj), "n_samples": int(r.n_samples)})
    su = t["surface"].get(gene)
    if su is not None:
        for r in su.itertuples():
            out.append({"type": "surface_annotation", "surface_call": r.surface_call, "evidence": r.evidence})
    npr = t["npr"].get(gene)
    if npr is not None:
        for r in npr.itertuples():
            out.append({"type": "normal_proteome", "vital_tissues_detected": int(r.vital_protein_detected), "vital_protein_ts_max": _f(r.vital_protein_ts_max, 2),
                        "vital_protein_ts_tissue": r.vital_protein_ts_tissue, "vital_protein_enriched": bool(r.vital_protein_enriched)})
    pq = t["pqtl"].get(gene)
    if pq is not None:
        for r in pq.itertuples():
            out.append({"type": "mr_plasma", "n_instruments": int(r.n_instruments), "method": r.method, "or_per_sd": _f(r.or_per_sd), "p": _f(r.p), "q": _f(r.q),
                        "colocalises": None if r.colocalises is None or pd.isna(r.colocalises) else bool(r.colocalises)})
    mc = t["mrc"].get(gene)
    if mc is not None:
        for r in mc.itertuples():
            out.append({"type": "mr_colon", "tissue_or_cell": r.label, "n_instruments": int(r.n_instruments), "method": r.method, "or_per_sd": _f(r.or_per_sd),
                        "p": _f(r.p), "q": _f(r.q)})
    rp = t["resp"].get(gene)
    if rp is not None:
        order = {a: i for i, a in enumerate(ARMS_SHOWN)}
        for r in sorted(rp.itertuples(), key=lambda r: order[r.arm]):
            out.append({"type": "drug_response", "arm": r.arm, "cohort": r.cohort, "diff_nonresponders_minus_responders": _f(r.diff_nr_minus_r), "padj": _f(r.padj)})
    return out


# ------------------------------------------------------------------ rubric
def _one(recs, typ, **kw):
    for r in recs:
        if r["type"] == typ and all(r.get(k) == v for k, v in kw.items()):
            return r
    return None


def gold(recs: list[dict]) -> dict:
    sig = lambda r: r is not None and r.get("padj") is not None and r["padj"] < 0.05
    meta = _one(recs, "bulk_meta")
    q1 = "insufficient" if not sig(meta) else ("yes" if meta["log2fc"] > 0 else "no")
    if not sig(meta):
        q2 = "insufficient"
    else:
        ref = 1 if meta["log2fc"] > 0 else -1
        signs = [1 if r["log2fc"] > 0 else -1 for r in recs if r["type"] == "cohort_de" and sig(r)]
        q2 = "no" if -ref in signs else "yes" if signs.count(ref) >= 4 else "insufficient"
    ce = _one(recs, "composition_adjusted")
    if ce is None or ce["unadjusted_log2fc"] in (None, 0) or ce["adjusted_log2fc"] is None or ce["adjusted_padj"] is None:
        q3 = "insufficient"
    else:
        retained = min(1.5, max(0.0, ce["adjusted_log2fc"] / ce["unadjusted_log2fc"]))
        significant = ce["adjusted_padj"] < 0.05 and ce["adjusted_log2fc"] * ce["unadjusted_log2fc"] > 0
        q3 = "no" if not significant else ("yes" if retained >= 0.5 else "insufficient")
    su = _one(recs, "surface_annotation")
    q4 = "insufficient" if su is None else {"surface": "yes", "internal": "no", "secreted": "no"}.get(su["surface_call"], "insufficient")
    npr = _one(recs, "normal_proteome")
    q5 = "insufficient" if npr is None else ("yes" if npr["vital_protein_enriched"] else "no")
    mr = [r for r in recs if r["type"] in ("mr_plasma", "mr_colon")]
    q6 = "insufficient" if not mr else ("yes" if any(r["q"] is not None and r["q"] < 0.05 for r in mr) else "no")
    a = dict(zip(QUESTIONS, [q1, q2, q3, q4, q5, q6]))
    a["verdict"] = verdict(a)
    return a


def verdict(a: dict) -> str:
    if (a.get("up_in_inflamed"), a.get("replicated"), a.get("tissue_intrinsic"), a.get("surface_accessible"),
            a.get("vital_safety_concern")) == ("yes", "yes", "yes", "yes", "no"):
        return "surface_target_candidate"
    if a.get("up_in_inflamed") == "no" and a.get("replicated") == "yes":
        return "loss_biomarker"
    if a.get("tissue_intrinsic") == "no" and a.get("up_in_inflamed") != "no":
        return "influx_signal"
    return "needs_more_data"


# ------------------------------------------------------------------ the draw of the genes
def complete(recs: list[dict]) -> bool:
    """A dossier is complete when it has every record type that a sub-question reads and at least six cohort records."""
    types = {r["type"] for r in recs}
    return ({"bulk_meta", "composition_adjusted", "single_cell_inflamed", "surface_annotation", "normal_proteome"} <= types
            and sum(r["type"] == "cohort_de" for r in recs) >= 6 and sum(r["type"] == "drug_response" for r in recs) >= 3)


def draw(t: dict, seed: int = SEED) -> dict:
    """Three genes of each verdict class and the distractor genes, drawn with the seed among the genes with a complete dossier (sorted, so the draw does not depend on the table order)."""
    pool = sorted(set(t["meta"]) & set(t["comp"]) & set(t["npr"]) & set(t["surface"]) & set(t["sc"]) & set(t["de"]) & set(t["resp"]))
    by_class = {v: [] for v in VERDICTS}
    full = {}
    for g in pool:
        rs = records(g, t)
        if complete(rs):
            full[g] = rs
            by_class[gold(rs)["verdict"]].append(g)
    rng = random.Random(seed)
    genes = []
    for v in VERDICTS:
        genes += sorted(rng.sample(by_class[v], PER_CLASS))
    rest = sorted(g for g in full if g not in genes)
    distractors = sorted(rng.sample(rest, N_DISTRACTORS))
    return {"genes": genes, "distractors": distractors, "class_sizes": {v: len(by_class[v]) for v in VERDICTS}, "complete_genes": len(full)}


# ------------------------------------------------------------------ counterfactuals
def _perturbations():
    """Each changes one decisive record of a native dossier; the new answer is recomputed by the rubric."""
    def flip_cohorts(rs):
        meta = _one(rs, "bulk_meta"); ref = 1 if meta["log2fc"] > 0 else -1
        cohorts = [r for r in rs if r["type"] == "cohort_de"]
        for r in cohorts[:5]:
            r["log2fc"] = -ref * max(abs(r["log2fc"]), 0.5); r["padj"] = 1e-06
        return "five cohorts set significant in the direction opposite to the meta-analysis"
    def composition_explains(rs):
        r = _one(rs, "composition_adjusted"); r["adjusted_log2fc"] = round(0.2 * r["unadjusted_log2fc"], 4); r["adjusted_padj"] = 0.4
        return "adjusted change reduced to a fifth of the unadjusted one and no longer significant"
    def partly(rs):
        r = _one(rs, "composition_adjusted"); r["adjusted_log2fc"] = round(0.3 * r["unadjusted_log2fc"], 4); r["adjusted_padj"] = 0.001
        return "adjusted change kept at 30 % of the unadjusted one and still significant"
    def intrinsic(rs):
        r = _one(rs, "composition_adjusted"); r["adjusted_log2fc"] = round(0.8 * r["unadjusted_log2fc"], 4); r["adjusted_padj"] = 1e-06
        return "adjusted change kept at 80 % of the unadjusted one and significant"
    def internal(rs):
        r = _one(rs, "surface_annotation"); r["surface_call"] = "internal"
        r["evidence"] = "UniProt: Cytoplasm | SURFY: not classified | CSPA: not observed"
        return "surface call changed to internal (cytoplasm)"
    def surface(rs):
        r = _one(rs, "surface_annotation"); r["surface_call"] = "surface"
        r["evidence"] = "UniProt: Cell membrane | SURFY: surface protein | CSPA: observed"
        return "surface call changed to surface (cell membrane)"
    def vital_enriched(rs):
        r = _one(rs, "normal_proteome"); r.update(vital_protein_enriched=True, vital_protein_ts_max=6.1, vital_protein_ts_tissue="Liver")
        return "vital-organ protein set enriched in the liver"
    def clear_vital(rs):
        r = _one(rs, "normal_proteome"); r.update(vital_protein_enriched=False, vital_protein_ts_max=1.2)
        return "vital-organ enrichment removed"
    def meta_gone(rs):
        rs[:] = [x for x in rs if x["type"] != "bulk_meta"]
        return "meta-analysis record withheld"
    def meta_down(rs):
        m = _one(rs, "bulk_meta"); m["log2fc"] = -abs(m["log2fc"]); m["padj"] = 1e-10
        for r in rs:
            if r["type"] == "cohort_de":
                r["log2fc"] = -abs(r["log2fc"]); r["padj"] = 1e-05
        return "meta-analysis and every cohort set significantly down"
    def mr_hit(rs):
        r = _one(rs, "mr_plasma") or _one(rs, "mr_colon"); r["q"] = 0.01
        return "a Mendelian randomisation record set to q = 0.01"
    return [("flip_cohorts", flip_cohorts), ("composition_explains", composition_explains), ("partly", partly), ("intrinsic", intrinsic), ("internal", internal),
            ("surface", surface), ("vital_enriched", vital_enriched), ("clear_vital", clear_vital), ("meta_gone", meta_gone), ("meta_down", meta_down), ("mr_hit", mr_hit)]


def _applicable(name, rs):
    need = {"flip_cohorts": ["bulk_meta", "cohort_de"], "composition_explains": ["composition_adjusted"], "partly": ["composition_adjusted"],
            "intrinsic": ["composition_adjusted"], "internal": ["surface_annotation"], "surface": ["surface_annotation"], "vital_enriched": ["normal_proteome"],
            "clear_vital": ["normal_proteome"], "meta_gone": ["bulk_meta"], "meta_down": ["bulk_meta"], "mr_hit": []}[name]
    if name == "mr_hit":
        return bool(_one(rs, "mr_plasma") or _one(rs, "mr_colon"))
    return all(_one(rs, t) for t in need)


def build(out: Path = FROZEN, seed: int = SEED) -> dict:
    if (out / "manifest.json").exists():
        raise FileExistsError("frozen suite exists; build into a new folder instead of editing it")
    t = tables()
    panel = draw(t, seed)
    GENES, DISTRACTOR_POOL = panel["genes"], panel["distractors"]
    rng = random.Random(seed)
    codes = [f"ENTITY_{i:02d}" for i in range(1, 100)]
    rng.shuffle(codes)
    native = {g: records(g, t) for g in GENES}
    distract = {g: records(g, t) for g in DISTRACTOR_POOL}
    perts = _perturbations()
    cases, golds, prov = [], {}, {}
    seen = {v: 0 for v in VERDICTS}
    for g in GENES:
        seen[gold(native[g])["verdict"]] += 1
    for i, g in enumerate(GENES):
        variants = [("native", "none", copy.deepcopy(native[g]))]
        base_gold = gold(native[g])
        # first perturbation (gene-specific rotation) that changes the verdict; failing that, one that changes any answer
        options = []
        for k in range(len(perts)):
            name, fn = perts[(i + k) % len(perts)]
            if _applicable(name, native[g]):
                rs = copy.deepcopy(native[g]); note = fn(rs)
                if gold(rs) != base_gold:
                    options.append((gold(rs)["verdict"] != base_gold["verdict"], name, note, rs))
        if options:
            # balance the verdict classes: among verdict-changing options take the rarest resulting verdict
            changing = [o for o in options if o[0]] or options
            _, name, note, rs = min(changing, key=lambda o: seen[gold(o[3])["verdict"]])
            seen[gold(rs)["verdict"]] += 1
            variants.append((name, note, rs))
        for v, (kind, note, rs) in enumerate(variants):
            cid = f"g{i + 1:02d}v{v}"
            target = codes[2 * i + v]
            others = rng.sample(list(DISTRACTOR_POOL), 2)
            pool = [dict(r, entity=target) for r in rs]
            for j, o in enumerate(others):
                # look-alike records of other entities: same record types, different values, no "unrelated" label
                pick = rng.sample(distract[o], min(6, len(distract[o])))
                pool += [dict(r, entity=codes[60 + 2 * i + j]) for r in pick]
            rng.shuffle(pool)
            for n, r in enumerate(pool):
                r["id"] = f"{cid}.r{n + 1:02d}"
            cases.append({"id": cid, "target_entity": target, "records": pool})
            golds[cid] = {**gold(rs), "gene_index": i, "variant": v, "kind": kind, "is_synthetic": v > 0,
                          "target_record_ids": [r["id"] for r in pool if r["entity"] == target]}
            prov[cid] = {"gene": g, "perturbation": kind, "note": note, "distractor_genes": others}
    out.mkdir(parents=True, exist_ok=True)
    provenance = {"draw": {"seed": seed, "per_class": PER_CLASS, "genes": GENES, "distractor_pool": DISTRACTOR_POOL, "class_sizes": panel["class_sizes"],
                           "complete_genes": panel["complete_genes"]}, "cases": prov}
    files = {"cases.json": cases, "gold.json": golds, "provenance.json": provenance, "protocol.txt": PROTOCOL}
    for name, obj in files.items():
        text = obj if isinstance(obj, str) else json.dumps(obj, indent=1, ensure_ascii=False)
        (out / name).write_text(text + "\n", encoding="utf-8", newline="\n")
    manifest = {"version": 2, "atlas": "ulcerative colitis", "seed": seed, "n_cases": len(cases), "n_genes": len(GENES),
                "files": {n: hashlib.sha256((out / n).read_bytes()).hexdigest() for n in files}}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8", newline="\n")
    return manifest


if __name__ == "__main__":
    print(json.dumps(build(), indent=1))
