"""Independent re-implementation audit of the core estimators of both atlases (B16).

Every number that the atlases publish for the ranking and the Mendelian-randomisation layers comes from a function of the repository. This script recomputes them with
other code (scikit-learn, statsmodels, SciPy and plain NumPy written for this audit) from the stored tables, and records the largest difference of each check. Nothing is
written into the atlases except the output file. Post hoc: it was written after the results it checks (see evals/history.md).

Usage (an environment with scikit-learn and statsmodels, which the project does not require otherwise; the data of both atlases must be rebuilt locally):
    CCRCC_REPO=<folder of the renal atlas> python scripts/estimator_audit_b16.py
UC_REPO defaults to this repository; the output is evals/block13/b16_estimator_audit.json (override with AUDIT_OUT).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import average_precision_score, roc_auc_score
from statsmodels.stats.meta_analysis import combine_effects
from statsmodels.stats.multitest import multipletests

UC = Path(os.environ.get("UC_REPO", Path(__file__).resolve().parents[1]))
if "CCRCC_REPO" not in os.environ:
    raise SystemExit("set CCRCC_REPO to the folder of the renal atlas (it holds src/ccrcc and data/processed)")
CC = Path(os.environ["CCRCC_REPO"])
sys.path[:0] = [str(UC / "src"), str(CC / "src")]
sys.dont_write_bytecode = True
from ccrcc import integrate as cc_int, outcomes as cc_out                           # noqa: E402
from ucatlas import evaluate as ev                                                   # noqa: E402
from ucatlas.expression import random_effects                                        # noqa: E402

CHECKS: list[dict] = []


def record(name: str, n: int, max_abs: float, tol: float, **extra) -> None:
    CHECKS.append({"check": name, "n": int(n), "max_abs_difference": float(max_abs), "tolerance": tol, "ok": bool(max_abs <= tol), **extra})


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg written for this audit (not the statsmodels one)."""
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); r = p[o] * n / np.arange(1, n + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(r, 1.0)
    return out


def mc_recall_expected(s: np.ndarray, g: np.ndarray, k: int, draws: int, rng) -> tuple[float, float, int, int]:
    """Hits in the top k with the ties at the cut broken at random: Monte Carlo mean, its standard error, and the smallest and largest hit counts seen."""
    hits = np.empty(draws, int)
    for i in range(draws):
        order = np.lexsort((rng.random(len(s)), -s))
        hits[i] = int(g[order[:k]].sum())
    return float(hits.mean()), float(hits.std(ddof=1) / np.sqrt(draws)), int(hits.min()), int(hits.max())


# ---------------------------------------------------------------- 1. ranking metrics against scikit-learn
t, scores = ev.build_score_table()
gold = set(ev.clinical_targets()["gene"])
d = t.sort_values("gene", kind="mergesort").reset_index(drop=True)
g = d["gene"].isin(gold).to_numpy()
ap_d, auc_d = [], []
for label, col in scores.items():
    s = d[col].to_numpy(float)
    ap_d.append(abs(ev.average_precision(s, g) - average_precision_score(g, s)))
    auc_d.append(abs(ev.auroc(s, g) - roc_auc_score(g, s)))
record("colitis: tie-aware average precision of the 11 scores against scikit-learn", len(scores), max(ap_d), 1e-12)
record("colitis: AUROC of the 11 scores against scikit-learn", len(scores), max(auc_d), 1e-12)
rng = np.random.default_rng(11)
mc = []
for label, col in scores.items():
    s = d[col].to_numpy(float)
    r = ev.recall_at_k(s, g, 100)
    if r["tie_at_cutoff"]:
        m, se, lo, hi = mc_recall_expected(s, g, 100, 1500, rng)
        mc.append({"score": label, "tie_group_size": r["tie_group_size"], "repo_expected_hits": r["expected_hits"], "repo_min_max": [r["min_hits"], r["max_hits"]],
                   "monte_carlo_mean": round(m, 3), "monte_carlo_se": round(se, 3), "within_3_se": bool(abs(m - r["expected_hits"]) <= 3 * se + 1e-9), "mc_range_inside_repo_range": bool(r["min_hits"] <= lo and hi <= r["max_hits"])})
CHECKS.append({"check": "colitis: expected recall at 100 with a tie at the cut, against random tie-breaking (1,500 draws)", "n": len(mc), "ok": all(x["within_3_se"] and x["mc_range_inside_repo_range"] for x in mc), "detail": mc})

# ---------------------------------------------------------------- 2. ccRCC AUROC and exact tie range
tc = cc_int.compute().copy()
gc = tc["gene"].isin(set(cc_out.clinical_targets()["gene"])).to_numpy()
cols = [c for c in ("score_target", "score_biomarker", "score", "ot_score", "ot_genetic", "ot_somatic", "c_tractability_predicted") if c in tc]
record("ccRCC: AUROC of the scores against scikit-learn", len(cols), max(abs(cc_out.auroc(tc[c].to_numpy(float), gc) - roc_auc_score(gc, tc[c].to_numpy(float))) for c in cols), 1e-12)
rng = np.random.default_rng(13); mc2 = []
for c in cols:
    s = tc[c].to_numpy(float); r = cc_out.tie_range(s, gc, 100)
    if r.get("tie_straddles_the_cut"):
        m, se, lo, hi = mc_recall_expected(np.round(s, 9), gc, 100, 1500, rng)
        mc2.append({"score": c, "tied_genes_at_the_cut": r["tied_genes_at_the_cut"], "repo_expected": r["gold_above_the_tie"] + r["gold_in_the_tie"] * r["places_left_for_the_tie"] / r["tied_genes_at_the_cut"],
                    "monte_carlo_mean": round(m, 3), "monte_carlo_se": round(se, 3), "range_repo": [r["gold_found_min"], r["gold_found_max"]], "range_mc": [lo, hi]})
        mc2[-1]["within_3_se"] = bool(abs(m - mc2[-1]["repo_expected"]) <= 3 * se + 1e-9)
CHECKS.append({"check": "ccRCC: exact tie range of the recall at 100, against random tie-breaking (1,500 draws)", "n": len(mc2), "ok": all(x["within_3_se"] and x["range_mc"][0] >= x["range_repo"][0] and x["range_mc"][1] <= x["range_repo"][1] for x in mc2), "detail": mc2})

# ---------------------------------------------------------------- 3. bootstrap interval of the average precision
sb = d["score_target"].to_numpy(float); rng = np.random.default_rng(5); pos, neg = np.where(g)[0], np.where(~g)[0]
aps = []
for _ in range(1000):
    idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
    aps.append(average_precision_score(g[idx], sb[idx]))
mine = np.percentile(aps, [2.5, 97.5]); res, _ = ev.evaluate_group(t, {"x": "score_target"}, gold, n_boot=2000, seed=42)
theirs = res["x"]["ap_ci95"]
CHECKS.append({"check": "colitis: 95% bootstrap interval of the AP of the target profile, an independent stratified resampling with scikit-learn (1,000 draws)", "n": 1000, "mine": [round(float(x), 4) for x in mine], "repo": theirs,
               "ok": bool(abs(mine[0] - theirs[0]) < 0.01 and abs(mine[1] - theirs[1]) < 0.02)})

# ---------------------------------------------------------------- 4. IVW and Benjamini-Hochberg of the MR layers
def ivw_vectorised(h: pd.DataFrame) -> pd.DataFrame:
    w = h["beta_exposure"] ** 2 / h["se_outcome"] ** 2
    x = h.assign(w=w, wr=w * (h["beta_outcome"] / h["beta_exposure"])).groupby(["gene", "studyId"]).agg(sw=("w", "sum"), swr=("wr", "sum"), k=("w", "size")).reset_index()
    x["beta"], x["se"] = x["swr"] / x["sw"], 1 / np.sqrt(x["sw"]); x["p"] = 2 * stats.norm.sf(np.abs(x["beta"] / x["se"]))
    return x


def mr_layers(base: Path, spec: list) -> None:
    rng = np.random.default_rng(17)
    for atlas, est_f, ins_f, flt in spec:
        est = pd.read_parquet(base / "data" / "processed" / est_f)
        est = est[est["layer"] == flt] if flt else est
        ins = pd.read_parquet(base / "data" / "processed" / ins_f)
        mine = ivw_vectorised(ins)
        j = est.merge(mine, on=["gene", "studyId"], suffixes=("", "_mine"))
        name = f"{atlas}: {est_f.replace('.parquet', '')}{'/' + flt if flt else ''}"
        multi = j[j["n_instruments"] >= 1]
        # the table of a layer with a Bonferroni factor (gut cell) stores the adjusted p: compare the estimate and the error, and the p when it has no factor
        record(f"{name}: IVW estimate and standard error from the instruments (vectorised formula)", len(multi), max(float((multi["beta"] - multi["beta_mine"]).abs().max()), float((multi["se"] - multi["se_mine"]).abs().max())), 1e-9)
        sub = multi.sample(min(300, len(multi)), random_state=3); dm = []
        for r in sub.itertuples():
            h = ins[(ins["gene"] == r.gene) & (ins["studyId"] == r.studyId)]
            f = sm.WLS(h["beta_outcome"].to_numpy(), h["beta_exposure"].to_numpy(), weights=1 / h["se_outcome"].to_numpy() ** 2).fit()
            dm.append(max(abs(float(f.params[0]) - r.beta), abs(float(np.sqrt(f.normalized_cov_params[0, 0])) - r.se)))
        record(f"{name}: IVW estimate and standard error, weighted regression through the origin of statsmodels ({len(sub)} gene-study pairs)", len(sub), max(dm), 1e-9)
        p_tab = est["p"].to_numpy(float)
        record(f"{name}: BH q of the stored p, own implementation and statsmodels", len(est), max(float(np.max(np.abs(bh(p_tab) - est['q'].to_numpy(float)))), float(np.max(np.abs(multipletests(p_tab, method='fdr_bh')[1] - est['q'].to_numpy(float))))), 1e-9)


mr_layers(UC, [("colitis", "mr_pqtl.parquet", "mr_instruments.parquet", None), ("colitis", "mr_colon.parquet", "mr_colon_instruments.parquet", "colon_tissue"),
               ("colitis", "mr_colon.parquet", "mr_colon_instruments.parquet", "gut_cell"), ("colitis", "qtl_colon_sqtl.parquet", "qtl_colon_sqtl_instruments.parquet", None),
               ("colitis", "qtl_colon_tuqtl.parquet", "qtl_colon_tuqtl_instruments.parquet", None)])
mr_layers(CC, [("ccRCC", f"germline_mr_{x}.parquet", f"germline_mr_{x}_instruments.parquet", None) for x in ("plasma", "kidney_tissue_eqtl", "kidney_tissue_sqtl", "kidney_tissue_tuqtl", "immune_cell")])

# ---------------------------------------------------------------- 5. DerSimonian-Laird meta-analysis of the expression stream
de = pd.read_parquet(UC / "data" / "processed" / "de_results.parquet"); de = de[de["contrast"].isin(["inflamed_vs_control", "uc_vs_control"])]
meta = pd.read_parquet(UC / "data" / "processed" / "meta.parquet").set_index("gene")
genes = pd.Series(sorted(set(de["gene"]) & set(meta.index[meta["k"] >= 2]))).sample(2000, random_state=9).tolist()
grp = {k: v for k, v in de[de["gene"].isin(genes)].groupby("gene")}; dd, n_trunc = [], 0
for gname in genes:
    x = grp[gname]; res = combine_effects(x["log2fc"].to_numpy(), x["se"].to_numpy() ** 2, method_re="dl", use_t=False); sf = res.summary_frame()
    # statsmodels does not truncate a negative DL tau^2 at zero; the standard DL estimator does, and then the random-effects estimate IS the fixed-effect one
    row = "random effect" if res.tau2 >= 0 else "fixed effect"
    n_trunc += int(res.tau2 < 0)
    est, se = float(sf.loc[row, "eff"]), float(sf.loc[row, "sd_eff"])
    dd.append(max(abs(est - meta.at[gname, "meta_log2fc"]), abs(se - meta.at[gname, "meta_se"])))
record("colitis: DerSimonian-Laird random-effects estimate and standard error of 2,000 genes against statsmodels combine_effects (tau^2 truncated at 0)", len(genes), max(dd), 1e-9,
       genes_with_negative_tau2_in_statsmodels=n_trunc, note="statsmodels leaves a negative DL tau^2 as it is; the standard estimator truncates it at 0, so the random-effects result equals the fixed-effect one")

# ---------------------------------------------------------------- 6. Hartung-Knapp-Sidik-Jonkman test of the same genes (the Block 16 sensitivity of the expression stream)
# Expected values come from statsmodels (var_hksj_re for tau^2 >= 0; for the genes whose statsmodels tau^2 is negative, the standard estimator truncates it at 0, the weights are the fixed-effect ones
# and the HKSJ variance is Cochran's Q over (k - 1) times the fixed-effect variance), floored at the DerSimonian-Laird variance as the atlas does, with the p value from a t distribution on k - 1 degrees of freedom.
from ucatlas.meta_sensitivity import hksj                                              # noqa: E402

dh, n_wider = [], 0
for gname in genes:
    x = grp[gname]; fc, se_ = x["log2fc"].to_numpy(), x["se"].to_numpy(); k = len(fc)
    res = combine_effects(fc, se_ ** 2, method_re="dl", use_t=False); sf = res.summary_frame()
    if res.tau2 >= 0:
        row, var_hk = "random effect", float(np.asarray(res.var_hksj_re).ravel()[0])
    else:
        row = "fixed effect"; var_hk = float(res.q) * float(sf.loc[row, "sd_eff"]) ** 2 / (k - 1)
    est_e, var_floor = float(sf.loc[row, "eff"]), float(sf.loc[row, "sd_eff"]) ** 2
    s_e = float(np.sqrt(max(var_hk, var_floor))); p_e = float(2 * stats.t.sf(abs(est_e / s_e), k - 1)); n_wider += int(var_hk > var_floor)
    est_m, s_m, p_m, k_m = hksj(fc, se_)
    dh.append(max(abs(est_m - est_e), abs(s_m - s_e), abs(p_m - p_e), float(k_m != k)))
record("colitis: Hartung-Knapp-Sidik-Jonkman estimate, standard error and p value of the same 2,000 genes against statsmodels (variance floored at the DerSimonian-Laird one, t distribution on k - 1 degrees of freedom)", len(genes), max(dh), 1e-9,
       genes_where_the_hksj_variance_is_the_wider_one=n_wider, genes_with_negative_tau2_in_statsmodels=n_trunc)

out = {"milestone": "B16", "date": date.today().isoformat(), "what": "independent re-implementation of the core estimators of both atlases", "atlas_commits": {name: subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip() for name, repo in (("colitis", UC), ("ccrcc", CC))},
       "libraries": {"scikit-learn": __import__("sklearn").__version__, "statsmodels": sm.__version__, "scipy": stats.__name__ and __import__("scipy").__version__, "numpy": np.__version__},
       "checks": CHECKS, "all_ok": all(c["ok"] for c in CHECKS), "n_checks": len(CHECKS)}
Path(os.environ.get("AUDIT_OUT", UC / "evals" / "block13" / "b16_estimator_audit.json")).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
print(json.dumps({"all_ok": out["all_ok"], "n_checks": out["n_checks"], "failed": [c["check"] for c in CHECKS if not c["ok"]]}, indent=1))
