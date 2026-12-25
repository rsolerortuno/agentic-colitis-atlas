"""B16: the Mendelian-randomisation layers of colitis against an independent second outcome, FinnGen R13 (K11_UC_STRICT2).

Pre-registered in evals/history.md ("B16 pre-registration: the Mendelian-randomisation layers of colitis against an independent second outcome") before the file
was downloaded and before any estimate existed. The engine is `ucatlas.qtl_mr`, unchanged; only the outcome file changes. The specification of the outcome is the
constant `SECOND_OUTCOME` below and not a key of `config.yaml`, a scoring file that stays byte-identical to the audited one. Nothing here enters the lists, the
lights, the convergence scores or the graph.

The FinnGen file (803 MB) is read once and reduced to the positions of the instruments of the five layers, with the column names that the engine reads for the
GWAS-SSF format; the engine then runs as it does for the first outcome.

Output: data/processed/second_outcome_<layer>.parquet (not named qtl_*, a pattern that the lists read as layers) and the tracked summary
evals/block13/b16_second_outcome_colitis.json.
"""
from __future__ import annotations

import copy
import gzip
import hashlib
import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import qtl_mr
from .paths import PROCESSED, RAW, ROOT

SUMMARY = ROOT / "evals" / "block13" / "b16_second_outcome_colitis.json"
PREREGISTERED = "evals/history.md (this repository), commit 05838a09529c, before the file was downloaded and before any estimate existed"
SOURCE = "finngen_r13_uc_strict2/finngen_R13_K11_UC_STRICT2.gz"
SUBSET = "finngen_r13_uc_strict2/instrument_variants.ssf.tsv.gz"
SECOND_OUTCOME = {
    "name": "ulcerative colitis, strict definition (FinnGen R13, K11_UC_STRICT2; 7,447 cases and 491,820 controls)",
    "file": SUBSET, "format": "gwas_ssf", "log_odds": True, "n_total": 7447 + 491820, "source_file": SOURCE,
    "url": "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_K11_UC_STRICT2.gz",
    "md5": "c8ce47dc9a9658a0200a7978d82e9222", "bytes": 803752575}
# layer of the engine -> (table of the first outcome, value of its `layer` column when the table is shared, table of its instruments)
FIRST = {"plasma": ("mr_pqtl.parquet", None, "mr_instruments.parquet"),
         "colon_tissue": ("mr_colon.parquet", "colon_tissue", "mr_colon_instruments.parquet"),
         "gut_cell": ("mr_colon.parquet", "gut_cell", "mr_colon_instruments.parquet"),
         "colon_sqtl": ("qtl_colon_sqtl.parquet", None, "qtl_colon_sqtl_instruments.parquet"),
         "colon_tuqtl": ("qtl_colon_tuqtl.parquet", None, "qtl_colon_tuqtl_instruments.parquet")}
CONTROLS = ("IL12B", "IL10", "CD274")
SAME_SIGN_MIN, MIN_TESTABLE, COVERAGE_MIN, Z05 = 0.70, 10, 0.90, 1.959964
LABEL = "an independent outcome chosen before any estimate existed: it replicates the outcome side only, and a sign that replicates is not a causal claim"


# ------------------------------------------------------------------------------------------------------ conversion
def _chrom(x: str) -> str:
    x = x[3:] if x.lower().startswith("chr") else x
    return {"23": "X", "24": "Y", "25": "MT"}.get(x, x)


def finngen_to_ssf(lines, want: set[tuple[str, str]]):
    """The GWAS-SSF header and the rows of a FinnGen summary-statistics file at the wanted (chromosome, position) pairs, with the names that the engine reads."""
    header = next(lines).rstrip("\n").split("\t")
    ix = {h.lstrip("#"): i for i, h in enumerate(header)}
    need = [ix[k] for k in ("chrom", "pos", "alt", "ref", "beta", "sebeta", "pval", "rsids")]
    yield "\t".join(("chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error", "p_value", "rsid")) + "\n"
    for line in lines:
        x = line.rstrip("\n").split("\t")
        c = _chrom(x[need[0]])
        if (c, x[need[1]]) in want:
            yield "\t".join((c, x[need[1]], x[need[2]], x[need[3]], x[need[4]], x[need[5]], x[need[6]], x[need[7]].split(",")[0])) + "\n"


def convert(want: set[tuple[str, str]], src: Path, dst: Path) -> int:
    """Write the instrument positions of the FinnGen file as a deterministic gzip (no timestamp); returns the number of rows written."""
    n = 0
    with gzip.open(src, "rt") as f, open(dst, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as z:
        for line in finngen_to_ssf(f, want):
            z.write(line.encode())
            n += 1
    return n - 1


# ------------------------------------------------------------------------------------------------------ measures
def expected_same_sign(b1, s2):
    """Probability that the second estimate is nominally significant (p < 0.05) with the sign of the first, if the true effect were the first estimate (an upper bound)."""
    return stats.norm.cdf(np.abs(np.asarray(b1, float)) / np.asarray(s2, float) - Z05)


def _verdict(share: float | None, p: float | None, n: int) -> str:
    if n < MIN_TESTABLE or share is None:
        return f"not judged (fewer than {MIN_TESTABLE} testable genes)"
    return "replicates in direction" if (share >= SAME_SIGN_MIN and p < 0.05) else "does not replicate in direction"


def replication(first: pd.DataFrame, second: pd.DataFrame, q_cut: float = 0.05) -> dict:
    """The measures fixed in the pre-registration, for the estimates (gene, study) of one layer. `first` carries gene, studyId, beta, se, p, q; `second` carries the estimate of
    every gene and study of the second outcome (gene, studyId, beta, se, p): the estimate that replicates is the one of the same study, not the strongest study of each outcome."""
    m = first[["gene", "studyId", "beta", "se", "p", "q"]].rename(columns={"q": "q_1"}).merge(second[["gene", "studyId", "beta", "se", "p"]], on=["gene", "studyId"], suffixes=("_1", "_2"))
    sig = m[m["q_1"] < q_cut]
    out = {"estimates_first": int(len(first)), "significant_first": int((first["q"] < q_cut).sum()), "estimates_second": int(len(second)),
           "tested_in_both": int(len(m)), "significant_first_and_tested_second": int(len(sig))}
    n = len(sig)
    if n:
        same = (np.sign(sig["beta_1"]) == np.sign(sig["beta_2"])).to_numpy()
        k = int(same.sum())
        p1 = float(stats.binomtest(k, n, 0.5, alternative="greater").pvalue)
        nominal = same & (sig["p_2"].to_numpy() < 0.05)
        out.update(same_sign=[k, n], same_sign_share=round(k / n, 4), same_sign_binomial_p_one_sided=float(f"{p1:.3g}"),
                   nominal_replication=[int(nominal.sum()), n], nominal_replication_share=round(float(nominal.sum()) / n, 4),
                   expected_nominal_replication_upper_bound=round(float(expected_same_sign(sig["beta_1"], sig["se_2"]).sum()), 2),
                   verdict=_verdict(k / n, p1, n))
    else:
        out.update(verdict=_verdict(None, None, 0))
    if len(m) >= 3 and m["beta_1"].std() > 0 and m["beta_2"].std() > 0:
        out.update(spearman_rho_all_tested=round(float(stats.spearmanr(m["beta_1"], m["beta_2"])[0]), 4),
                   pearson_r_all_tested=round(float(np.corrcoef(m["beta_1"], m["beta_2"])[0, 1]), 4))
    return out


def new_in_second(first: pd.DataFrame, second: pd.DataFrame, q_cut: float = 0.05, top: int = 15) -> list[dict]:
    """Significant in the second outcome and not in the first: listed, not interpreted as discoveries."""
    seen = set(zip(first.loc[first["q"] < q_cut, "gene"], first.loc[first["q"] < q_cut, "studyId"]))
    s = second[(second["q"] < q_cut) & ~pd.Series(list(zip(second["gene"], second["studyId"])), index=second.index).isin(seen)].sort_values("q")
    return [{"gene": x.gene, "studyId": x.studyId, "beta": round(float(x.beta), 4), "p": float(f"{x.p:.3g}"), "q": float(f"{x.q:.3g}")} for x in s.head(top).itertuples()]


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def second_config(c: dict | None = None) -> dict:
    """The config of the engine with the second outcome in place of the first; the dictionary that is passed in is left as it is."""
    c = copy.deepcopy(c or qtl_mr.cfg())
    c["outcome"] = dict(SECOND_OUTCOME)
    return c


def instrument_positions(c: dict) -> tuple[set[tuple[str, str]], dict]:
    """The (chromosome, position) pairs of the instruments of the five layers, and the credible sets per layer."""
    want: set[tuple[str, str]] = set()
    sets = {}
    for name in FIRST:
        spec = c["layers"][name]
        cs = qtl_mr.instruments(pd.read_parquet(RAW / spec["extract"]), qtl_mr.select_studies(spec["select"]), c["p_instrument"], c["mhc"], spec.get("z_from_p", False))
        want |= {tuple(k.split("_")[:2]) for k in qtl_mr.variant_keys(cs)}
        sets[name] = int(len(cs))
    return want, sets


def _first_table(layer: str) -> pd.DataFrame:
    f, flt, _ = FIRST[layer]
    t = pd.read_parquet(PROCESSED / f)
    return t[t["layer"] == flt] if flt else t


def layer_instrument_count(instruments: pd.DataFrame, study_ids: set[str]) -> int:
    """The harmonised instruments of one layer: the rows of a table that two layers may share, restricted to the studies that the layer selects."""
    return int(instruments["studyId"].isin(study_ids).sum())


def _first_instruments(layer: str, c: dict) -> int | None:
    path = PROCESSED / FIRST[layer][2]
    if not path.exists():
        return None
    return layer_instrument_count(pd.read_parquet(path, columns=["studyId"]), set(qtl_mr.select_studies(c["layers"][layer]["select"])["studyId"]))


def run(write: bool = True) -> dict:
    c = qtl_mr.cfg()
    c2 = second_config(c)
    o = c2["outcome"]
    src, sub = RAW / o["source_file"], RAW / o["file"]
    if not sub.exists():
        if _md5(src) != o["md5"] or src.stat().st_size != o["bytes"]:
            raise ValueError(f"{o['source_file']} is not the file that was approved")
        want, _ = instrument_positions(c)
        convert(want, src, sub)
    md5 = _md5(src)
    layers, tables, studies = {}, {}, {}
    for name in FIRST:
        r = qtl_mr.run_layer(name, c2, with_coloc=False)
        if r["status"] != "ok":
            layers[name] = {"status": r["status"]}
            continue
        t2, first = r["genes"], _first_table(name)
        est2 = qtl_mr.per_study(r["instruments"])
        n1, n2 = _first_instruments(name, c), int(len(r["instruments"]))
        cov = None if not n1 else round(n2 / n1, 4)
        entry = {"status": "ok", "credible_sets": r["credible_sets"], "instruments_second": n2, "instruments_first": n1, "coverage_second_over_first": cov,
                 "testable": bool(cov is None or cov >= COVERAGE_MIN)}
        entry.update(replication(first, est2) if entry["testable"] else {"verdict": "not testable (fewer than 90% of the instruments found in the second file)"})
        entry["significant_second_q05"] = int((t2["q"] < 0.05).sum())
        entry["significant_in_second_and_not_in_first"] = new_in_second(first, t2)
        layers[name] = entry
        tables[name], studies[name] = t2, est2
        if write:
            t2.to_parquet(PROCESSED / f"second_outcome_{name}.parquet", index=False)
    summary = {"milestone": "B16", "date": date.today().isoformat(), "atlas": "colitis", "preregistered_in": PREREGISTERED, "label": LABEL,
               "engine_sha256": hashlib.sha256((ROOT / "src" / "ucatlas" / "qtl_mr.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
               "outcomes": {"first": {"name": c["outcome"]["name"], "n_cases": 12366, "n_controls": 33609},
                            "second": {"name": o["name"], "md5": md5, "md5_verified": md5 == o["md5"], "bytes": src.stat().st_size, "n_cases": 7447, "n_controls": 491820}},
               "rule": {"same_sign_min": SAME_SIGN_MIN, "min_testable": MIN_TESTABLE, "coverage_min": COVERAGE_MIN, "binomial": "exact, one-sided, against 0.5"},
               "layers": layers}
    if "plasma" in tables:
        summary["plasma_subsets"] = plasma_subsets(tables["plasma"], studies["plasma"])
    if write:
        SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8", newline="\n")
    return summary


def plasma_subsets(t2: pd.DataFrame, est2: pd.DataFrame) -> dict:
    """The plasma proteins that stay at q < 0.05 with random effects (B15) against those that do not, and the three plasma controls."""
    from . import qtl_sensitivity as qs
    st = pd.read_parquet(RAW / "extra" / "ot_study.parquet", columns=["studyId", "nSamples"]).set_index("studyId")["nSamples"]
    sens = qs.layer_table("plasma_protein", st, np.random.default_rng(qs.RNG_SEED))
    first = _first_table("plasma")
    sig = first[first["q"] < 0.05]
    keep = set(sens.loc[(sens["q"] < 0.05) & (sens["q_random"] < 0.05), "gene"])
    out = {}
    for label, genes in (("stay_significant_with_random_effects", keep), ("lose_significance_with_random_effects", set(sig["gene"]) - keep)):
        out[label] = {"genes_in_first": int(len(genes)), **{k: v for k, v in replication(first[first["gene"].isin(genes)], est2).items() if k in
                       ("tested_in_both", "significant_first_and_tested_second", "same_sign", "same_sign_share", "same_sign_binomial_p_one_sided", "nominal_replication", "expected_nominal_replication_upper_bound", "verdict")}}
    m = first.merge(est2, on=["gene", "studyId"], suffixes=("_1", "_2"))
    out["controls"] = [{"gene": g, "first": {"beta": round(float(x.beta_1), 4), "p": float(f"{x.p_1:.3g}")}, "second": {"beta": round(float(x.beta_2), 4), "p": float(f"{x.p_2:.3g}")},
                        "same_sign": bool(np.sign(x.beta_1) == np.sign(x.beta_2))} for g in CONTROLS for x in m[m["gene"] == g].head(1).itertuples()]
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
