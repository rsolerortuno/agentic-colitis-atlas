"""M26 deterministic Mendelian randomisation + colocalisation + sensitivity for RA (Ishigaki 2022 EUR + UKB-PPP EUR).

Exposure: UKB-PPP European plasma cis-pQTL credible sets (Open Targets 26.09 SuSiE; p < 5e-8, non-MHC, non-palindromic).
Outcome:  Ishigaki et al. Nat Genet 2022 (doi:10.1038/s41588-022-01213-w, PMID 36333501):
  - Primary MR outcome: European RA GWAS (GCST90132223, 22,350 cases / 74,823 controls, GRCh38 harmonised) — matched ancestry.
  - Locus annotation only (NEVER mixed into European MR): Multi-ancestry RA GWAS (GCST90132222, 35,871 / 240,149).

Honest non-target-tissue caveat embedded in EVERY record:
  GTEx lacks synovium; plasma pQTL / blood immune eQTL is not synovial target tissue.

Outputs under `examples/rheumatoid_arthritis_v2/data/`:
  - mr_results.parquet          (validated OptionalParquetSpec connector for Universal Atlas Core)
  - mr_sensitivity_summary.json (Egger, weighted median, Steiger, Cochran Q, colocalisation & positive controls)
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats

from ucatlas import mr as mr_mod
from ucatlas import mr_sensitivity as sens_mod

ROOT = Path(__file__).resolve().parents[1]
RA_DIR = ROOT / "examples" / "rheumatoid_arthritis_v2"
GWAS_CACHE = RA_DIR / "cache" / "gwas"
DATA_DIR = RA_DIR / "data"

# Read-only cached Open Targets 26.09 public UKB-PPP EUR credible sets & study metadata
OT_PQTL_CANDIDATES = [
    ROOT / "data" / "raw" / "extra" / "ot_pqtl_credible_sets.parquet",
    Path(r"C:\Users\rafae\Documents\uc-graphrag\data\raw\extra\ot_pqtl_credible_sets.parquet"),
]
OT_STUDY_CANDIDATES = [
    ROOT / "data" / "raw" / "extra" / "ot_study.parquet",
    Path(r"C:\Users\rafae\Documents\uc-graphrag\data\raw\extra\ot_study.parquet"),
]
HGNC_CANDIDATES = [
    RA_DIR / "cache" / "hgnc_complete_set.txt",
    ROOT / "data" / "raw" / "hgnc_complete_set.txt",
    Path(r"C:\Users\rafae\Documents\uc-graphrag\data\raw\hgnc_complete_set.txt"),
]

EUR_URL = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz"
TRANS_URL = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132222/harmonised/GCST90132222.h.tsv.gz"

N_OUTCOME_EUR = 22350 + 74823  # 97,173 European subjects (Ishigaki 2022)
RA_TRAIT_RE = re.compile(r"rheumatoid arthritis|MONDO_0008383|EFO_0000685", re.I)
TISSUE_CAVEAT = (
    "Plasma cis-pQTL (UKB-PPP European) vs European RA GWAS (Ishigaki 2022 GCST90132223); "
    "GTEx does not include synovium, so plasma/blood immune is NOT synovial target tissue."
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _first_existing(paths: list[Path], label: str) -> Path:
    for p in paths:
        if p.exists():
            return p
    raise FileNotFoundError(f"Could not find {label} in {paths}")


def _download(url: str, dest: Path, timeout: int = 300) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        tmp = dest.with_suffix(dest.suffix + ".part")
        for attempt in range(3):
            try:
                with requests.get(url, stream=True, timeout=timeout, headers={"User-Agent": "agentic-atlas-m26/1.0"}) as r:
                    r.raise_for_status()
                    expected = int(r.headers.get("Content-Length") or 0)
                    written = 0
                    with tmp.open("wb") as fh:
                        for chunk in r.iter_content(chunk_size=1 << 20):
                            if chunk:
                                fh.write(chunk)
                                written += len(chunk)
                    if expected and written < expected:
                        raise IOError(f"Truncated download {url}: {written} < {expected}")
                tmp.replace(dest)
                break
            except Exception:
                if tmp.exists():
                    tmp.unlink()
                if attempt == 2:
                    raise
                time.sleep(3 * (attempt + 1))
        mode = "live"
    else:
        mode = "cache"
    return {
        "name": dest.name,
        "source": url,
        "fetch_mode": mode,
        "bytes": dest.stat().st_size,
        "sha256": _sha256_file(dest),
    }


def _load_instruments(pqtl_path: Path, study_path: Path, hgnc_path: Path) -> tuple[pd.DataFrame, pd.Series, dict[str, str]]:
    cs = pd.read_parquet(pqtl_path)
    cs["p"] = cs["pValueMantissa"].astype(float) * 10.0 ** cs["pValueExponent"].astype(float)
    st = pd.read_parquet(study_path, columns=["studyId", "geneId", "studyType", "nSamples"])
    st = st[st["studyId"].str.startswith(mr_mod.PROJECT)]
    hg = pd.read_csv(hgnc_path, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    ens_to_sym = dict(zip(hg["ensembl_gene_id"], hg["symbol"]))
    study_to_gene = st.set_index("studyId")["geneId"].map(ens_to_sym)
    study_n = st.set_index("studyId")["nSamples"]

    cs["gene"] = cs["studyId"].map(study_to_gene)
    # Audit positive controls BEFORE MHC/cis filtering so we know exact reason if untested!
    ctrl_reasons: dict[str, str] = {}
    for g in ("IL6R", "CTLA4", "TNF", "TYK2", "PADI4", "PTPN22", "STAT4", "CD40", "IL6"):
        sub = cs[cs["gene"] == g]
        if sub.empty:
            ctrl_reasons[g] = "not_in_UKB_PPP_Olink_panel"
        else:
            cis_sub = sub[(~sub["isTransQtl"].fillna(False)) & (sub["p"] < mr_mod.P_INSTRUMENT)]
            if cis_sub.empty:
                ctrl_reasons[g] = "no_cis_pQTL_at_5e-8"
            else:
                in_mhc = (cis_sub["chromosome"] == mr_mod.MHC[0]) & cis_sub["position"].between(mr_mod.MHC[1], mr_mod.MHC[2])
                if bool(in_mhc.all()):
                    ctrl_reasons[g] = "excluded_MHC_chr6_25_34Mb"
                else:
                    ctrl_reasons[g] = "has_cis_instrument"

    cs = cs[(~cs["isTransQtl"].fillna(False)) & (cs["p"] < mr_mod.P_INSTRUMENT)].copy()
    cs = cs.dropna(subset=["gene", "beta", "zScore"])
    cs = cs[cs["zScore"] != 0]
    cs["se"] = (cs["beta"] / cs["zScore"]).abs()
    mhc = (cs["chromosome"] == mr_mod.MHC[0]) & cs["position"].between(mr_mod.MHC[1], mr_mod.MHC[2])
    cs = cs[~mhc].copy()
    return cs, study_n, ctrl_reasons


def _read_gwas_harm_for_keys(path: Path, keys: set[str]) -> pd.DataFrame:
    """Read GWAS Catalog harmonised .h.tsv.gz matching instrument (chrom, pos) positions."""
    want = {tuple(k.split("_")[:2]) for k in keys}
    rows: list[dict[str, Any]] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(header)}
        c_col = "hm_chrom" if "hm_chrom" in ix else "chromosome"
        p_col = "hm_pos" if "hm_pos" in ix else "base_pair_location"
        ea_col = "hm_effect_allele" if "hm_effect_allele" in ix else "effect_allele"
        oa_col = "hm_other_allele" if "hm_other_allele" in ix else "other_allele"
        b_col = "hm_beta" if "hm_beta" in ix else "beta"
        se_col = "standard_error"
        pv_col = "p_value"
        rs_col = "hm_rsid" if "hm_rsid" in ix else ("rsid" if "rsid" in ix else c_col)
        ic, ip, iea, ioa, ib, ise, ipv, irs = (
            ix[c_col], ix[p_col], ix[ea_col], ix[oa_col], ix[b_col], ix[se_col], ix[pv_col], ix[rs_col]
        )
        for line in f:
            x = line.rstrip("\n").split("\t")
            c, p = x[ic], x[ip]
            if (c, p) in want:
                rows.append({
                    "chrom": c, "pos": p, "effect": x[iea], "other": x[ioa],
                    "beta": x[ib], "se": x[ise], "p": x[ipv], "rsid": x[irs],
                })
    g = pd.DataFrame(rows)
    for c in ("beta", "se", "p"):
        g[c] = pd.to_numeric(g[c], errors="coerce")
    return g.dropna(subset=["beta", "se"])


def _query_ra_coloc(study_locus_ids: list[str], cache_path: Path) -> dict[str, dict[str, Any]]:
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    dirty = False
    for sl in study_locus_ids:
        if sl in cache:
            continue
        data: dict[str, Any] = {}
        for attempt in range(4):
            try:
                r = requests.post(mr_mod.API, json={"query": mr_mod.COLOC_Q, "variables": {"id": sl}}, timeout=60)
                if r.status_code == 200 and r.text.strip():
                    data = r.json()
                    break
            except Exception:
                pass
            time.sleep(1.5 * (attempt + 1))
        cache[sl] = data
        dirty = True
    if dirty:
        cache_path.write_text(json.dumps(cache), encoding="utf-8")

    out: dict[str, dict[str, Any]] = {}
    for sl in study_locus_ids:
        rows = (((cache.get(sl) or {}).get("data") or {}).get("credibleSet") or {}).get("colocalisation", {}).get("rows") or []
        best_h4: float | None = None
        best_clpp: float | None = None
        best_trait = ""
        for row in rows:
            other = (row.get("otherStudyLocus") or {}).get("study") or {}
            trait = str(other.get("traitFromSource") or "")
            dis_str = " ".join(f"{d.get('id','')} {d.get('name','')}" for d in (other.get("diseases") or []))
            if not RA_TRAIT_RE.search(f"{trait} {dis_str}"):
                continue
            h4 = row.get("h4")
            clpp = row.get("clpp")
            if h4 is not None and (best_h4 is None or float(h4) > best_h4):
                best_h4 = float(h4)
                best_trait = trait or dis_str.strip()
            if clpp is not None and (best_clpp is None or float(clpp) > best_clpp):
                best_clpp = float(clpp)
                if not best_trait:
                    best_trait = trait or dis_str.strip()
        colocalises = bool((best_h4 is not None and best_h4 >= 0.80) or (best_clpp is not None and best_clpp >= 0.01))
        out[sl] = {
            "h4": round(best_h4, 4) if best_h4 is not None else None,
            "clpp": round(best_clpp, 4) if best_clpp is not None else None,
            "colocalises": colocalises,
            "ra_trait": best_trait,
        }
    return out


def _per_estimate_sens(d: pd.DataFrame, n_exp: float, n_out: float, rng: np.random.Generator) -> dict[str, Any]:
    bx = d["beta_exposure"].to_numpy(float)
    by = d["beta_outcome"].to_numpy(float)
    sy = d["se_outcome"].to_numpy(float)
    sx = d["se_exposure"].to_numpy(float)
    ratio, se_r = by / bx, sy / np.abs(bx)
    w = 1.0 / (se_r ** 2)
    ivw = float((w * ratio).sum() / w.sum())
    out: dict[str, Any] = {"n": len(d)}
    if len(d) >= 2:
        q = float((w * (ratio - ivw) ** 2).sum())
        out["cochran_q"] = round(q, 4)
        out["het_p"] = float(stats.chi2.sf(q, len(d) - 1))
    if len(d) >= 3:
        sgn = np.sign(bx)
        X = np.column_stack([np.ones(len(d)), np.abs(bx)])
        W = np.diag(1.0 / (sy ** 2))
        Y = by * sgn
        cov = np.linalg.pinv(X.T @ W @ X)
        coef = cov @ X.T @ W @ Y
        resid = Y - X @ coef
        phi = max(float(resid @ W @ resid) / (len(d) - 2), 1.0)
        se = np.sqrt(np.maximum(np.diag(cov) * phi, 1e-18))
        out["egger_slope"] = round(float(coef[1]), 4)
        out["egger_slope_p"] = float(2 * stats.t.sf(abs(coef[1] / se[1]), len(d) - 2))
        out["egger_intercept"] = round(float(coef[0]), 4)
        out["egger_intercept_p"] = float(2 * stats.t.sf(abs(coef[0] / se[0]), len(d) - 2))
        wm = sens_mod._wmedian(ratio, w)
        boots = [sens_mod._wmedian(rng.normal(by, sy) / rng.normal(bx, sx), w) for _ in range(sens_mod.N_BOOT)]
        wse = float(np.std(boots))
        out["wmedian"] = round(wm, 4)
        out["wmedian_se"] = round(wse, 4)
        out["wmedian_p"] = float(2 * stats.norm.sf(abs(wm / max(wse, 1e-12))))
    zx, zy = bx / sx, by / sy
    r2x = float((zx ** 2 / (zx ** 2 + n_exp)).sum())
    r2y = float((zy ** 2 / (zy ** 2 + n_out)).sum())
    out["r2_exposure"] = round(r2x, 6)
    out["r2_outcome"] = round(r2y, 6)
    out["steiger_correct_direction"] = bool(r2x > r2y)
    return out


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    GWAS_CACHE.mkdir(parents=True, exist_ok=True)

    pqtl_path = _first_existing(OT_PQTL_CANDIDATES, "ot_pqtl_credible_sets.parquet")
    study_path = _first_existing(OT_STUDY_CANDIDATES, "ot_study.parquet")
    hgnc_path = _first_existing(HGNC_CANDIDATES, "hgnc_complete_set.txt")

    print("1/5 Downloading Ishigaki 2022 European (GCST90132223) & Multi-ancestry (GCST90132222) RA GWAS...")
    eur_p = GWAS_CACHE / "GCST90132223_ishigaki2022_EUR.h.tsv.gz"
    trans_p = GWAS_CACHE / "GCST90132222_ishigaki2022_TRANS.h.tsv.gz"
    ck_eur = _download(EUR_URL, eur_p)
    ck_trans = _download(TRANS_URL, trans_p)
    print(f"   EUR:   {ck_eur['bytes']:,} B ({ck_eur['fetch_mode']}) sha256={ck_eur['sha256'][:12]}")
    print(f"   TRANS: {ck_trans['bytes']:,} B ({ck_trans['fetch_mode']}) sha256={ck_trans['sha256'][:12]}")

    print("2/5 Loading European UKB-PPP cis-pQTL instruments & harmonising with European RA GWAS...")
    cs, study_n, ctrl_reasons = _load_instruments(pqtl_path, study_path, hgnc_path)
    keys = mr_mod._variant_keys(cs)
    print(f"   cis-pQTL credible sets (non-MHC, p<5e-8): {len(cs):,} across {cs['gene'].nunique():,} proteins")

    g_eur = _read_gwas_harm_for_keys(eur_p, keys)
    h_eur = mr_mod.harmonise(cs, g_eur)
    est = mr_mod.estimate(h_eur)
    print(f"   Harmonised instruments: {len(h_eur):,}; proteins tested in MR: {len(est):,}; BH q<0.05: {int((est['q'] < 0.05).sum())}")

    # Multi-ancestry locus annotation ONLY (separate column, NEVER mixed into European MR!)
    print("3/5 Annotating lead instrument loci in Ishigaki 2022 multi-ancestry GWAS (locus annotation only)...")
    lead_keys = set(h_eur["gwas_variant"].unique())
    g_trans = _read_gwas_harm_for_keys(trans_p, lead_keys)
    trans_by_pos = g_trans.groupby(["chrom", "pos"])["p"].min().to_dict()
    h_eur["trans_locus_p"] = h_eur["gwas_variant"].map(lambda v: trans_by_pos.get(tuple(v.split("_")[:2]), np.nan))
    trans_min_p = h_eur.groupby(["gene", "studyId"])["trans_locus_p"].min().to_dict()

    print("4/5 Running MR sensitivity analyses (Cochran Q, MR-Egger, weighted median, Steiger direction)...")
    rng = np.random.default_rng(sens_mod.RNG_SEED)
    hg = {k: d for k, d in h_eur.groupby(["gene", "studyId"])}
    sens_map: dict[tuple[str, str], dict[str, Any]] = {}
    for x in est.itertuples(index=False):
        d = hg.get((x.gene, x.studyId))
        if d is None:
            continue
        nv = study_n.get(x.studyId, np.nan)
        n_exp = float(nv) if pd.notna(nv) else 54219.0
        sens_map[(x.gene, x.studyId)] = _per_estimate_sens(d, n_exp, N_OUTCOME_EUR, rng)

    print("5/5 Querying Open Targets GraphQL colocalisation (H4 / CLPP) for significant hits & positive controls...")
    sig_or_ctrl = set(est[est["q"] < 0.05]["gene"]) | {"IL6R", "CTLA4", "TNF", "TYK2", "PADI4", "PTPN22", "STAT4", "CD40", "IL6"}
    sl_by_gene: dict[str, list[str]] = {}
    for x in est[est["gene"].isin(sig_or_ctrl)].itertuples(index=False):
        d = hg.get((x.gene, x.studyId))
        if d is not None:
            sl_by_gene[x.gene] = d["studyLocusId"].tolist()
    all_sls = sorted({sl for sls in sl_by_gene.values() for sl in sls})
    coloc_raw = _query_ra_coloc(all_sls, GWAS_CACHE / "ot_ra_coloc_cache.json")

    # Assemble validated mr_results.parquet (conforming strictly to connectors.py `mr_results` schema!)
    out_rows: list[dict[str, Any]] = []
    for x in est.itertuples(index=False):
        s = sens_map.get((x.gene, x.studyId), {})
        sls = sl_by_gene.get(x.gene, [])
        h4_vals = [coloc_raw[sl]["h4"] for sl in sls if sl in coloc_raw and coloc_raw[sl]["h4"] is not None]
        clpp_vals = [coloc_raw[sl]["clpp"] for sl in sls if sl in coloc_raw and coloc_raw[sl]["clpp"] is not None]
        best_h4 = max(h4_vals) if h4_vals else None
        best_clpp = max(clpp_vals) if clpp_vals else None
        coloc_pass = bool((best_h4 is not None and best_h4 >= 0.80) or (best_clpp is not None and best_clpp >= 0.01))
        coloc_tested = bool(sls)

        diag_parts = [f"method={x.method}", f"Steiger={'pass' if s.get('steiger_correct_direction', True) else 'FAIL'}"]
        if "het_p" in s:
            diag_parts.append(f"het_p={s['het_p']:.3g}")
        if "egger_intercept_p" in s:
            diag_parts.append(f"Egger_int_p={s['egger_intercept_p']:.3g}")
            diag_parts.append(f"WM_beta={s['wmedian']:+.3f}(p={s['wmedian_p']:.2g})")
        if coloc_tested:
            diag_parts.append(f"coloc_RA={'PASS' if coloc_pass else 'no'}(H4={best_h4},CLPP={best_clpp})")
        else:
            diag_parts.append("coloc_RA=not_queried_ns")
        tp = trans_min_p.get((x.gene, x.studyId), np.nan)
        if pd.notna(tp):
            diag_parts.append(f"trans_locus_p={float(tp):.2e}")

        out_rows.append({
            "gene": str(x.gene),
            "study": f"UKB_PPP_EUR->GCST90132223({x.studyId})",
            "population": "European (UKB-PPP EUR -> Ishigaki 2022 EUR 22,350/74,823)",
            "disease": "rheumatoid arthritis",
            "exposure_trait": "plasma_protein_cis_pQTL",
            "outcome_trait": "rheumatoid_arthritis_EUR_GCST90132223",
            "effect_value": round(float(x.or_per_sd), 4),
            "beta": round(float(x.beta), 4),
            "se": round(float(x.se), 4),
            "pvalue": float(x.p),
            "padj": float(x.q),
            "n_instruments": int(x.n_instruments),
            "method": str(x.method),
            "lead_instrument": str(x.lead_instrument),
            "steiger_pass": bool(s.get("steiger_correct_direction", True)),
            "het_p": s.get("het_p"),
            "egger_slope": s.get("egger_slope"),
            "egger_intercept_p": s.get("egger_intercept_p"),
            "wmedian": s.get("wmedian"),
            "wmedian_p": s.get("wmedian_p"),
            "coloc_tested": coloc_tested,
            "coloc_pass": coloc_pass,
            "coloc_h4": best_h4,
            "coloc_clpp": best_clpp,
            "trans_ancestry_locus_p": float(tp) if pd.notna(tp) else None,
            "diagnostics": "; ".join(diag_parts),
            "limitations": TISSUE_CAVEAT,
        })

    mr_df = pd.DataFrame(out_rows)
    mr_path = DATA_DIR / "mr_results.parquet"
    mr_df.to_parquet(mr_path, index=False)

    # Summary + positive controls report
    sig = mr_df[mr_df["padj"] < 0.05]
    coloc_sig = sig[sig["coloc_pass"]]
    m3 = sig[sig["n_instruments"] >= 3]

    pos_controls: list[dict[str, Any]] = []
    print("\n=== M26 POSITIVE CONTROLS (EUROPEAN RA MR + COLOCALISATION + SENSITIVITY) ===")
    for g in ("IL6R", "CTLA4", "TNF", "TYK2", "PADI4", "PTPN22", "STAT4", "CD40", "IL6"):
        sub = mr_df[mr_df["gene"] == g]
        if sub.empty:
            rec = {"gene": g, "status": "not_tested", "reason": ctrl_reasons.get(g, "no_harmonised_instrument")}
            pos_controls.append(rec)
            print(f"  {g:8s} | NOT TESTED ({rec['reason']})")
        else:
            r = sub.iloc[0]
            rec = {
                "gene": g,
                "status": "tested",
                "or_per_sd": float(r["effect_value"]),
                "beta": float(r["beta"]),
                "pvalue": float(r["pvalue"]),
                "padj": float(r["padj"]),
                "n_instruments": int(r["n_instruments"]),
                "steiger_pass": bool(r["steiger_pass"]),
                "coloc_pass": bool(r["coloc_pass"]),
                "coloc_h4": r["coloc_h4"],
                "coloc_clpp": r["coloc_clpp"],
                "diagnostics": r["diagnostics"],
            }
            pos_controls.append(rec)
            print(
                f"  {g:8s} | OR={r['effect_value']:.3f} beta={r['beta']:+.3f} p={r['pvalue']:.2e} q={r['padj']:.2e} "
                f"n={r['n_instruments']} coloc={r['coloc_pass']}(H4={r['coloc_h4']},CLPP={r['coloc_clpp']}) steiger={r['steiger_pass']}"
            )

    print(f"\n=== TOP 15 SIGNIFICANT & COLOCALISING RA MR PROTEINS (of {len(sig)} q<0.05, {len(coloc_sig)} colocalising) ===")
    for r in coloc_sig.head(15).itertuples(index=False):
        print(f"  {r.gene:10s} | OR={r.effect_value:.3f} q={r.padj:.2e} n={r.n_instruments} H4={r.coloc_h4} CLPP={r.coloc_clpp} Steiger={r.steiger_pass}")

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "outcome_gwas_eur": {"accession": "GCST90132223", "cases": 22350, "controls": 74823, "doi": "10.1038/s41588-022-01213-w", **ck_eur},
        "locus_annotation_gwas_trans": {"accession": "GCST90132222", "cases": 35871, "controls": 240149, "note": "Locus annotation only; never mixed into European MR", **ck_trans},
        "exposure_pqtl": {"source": "Open Targets 26.09 UKB-PPP EUR cis-pQTL", "sha256": _sha256_file(pqtl_path)},
        "tissue_caveat": TISSUE_CAVEAT,
        "proteins_tested": int(len(mr_df)),
        "significant_bh05": int(len(sig)),
        "colocalising_among_sig": int(len(coloc_sig)),
        "steiger_correct_among_sig": int(sig["steiger_pass"].sum()),
        "sig_with_3plus_instruments": int(len(m3)),
        "egger_intercept_ok_among_3plus": int((m3["egger_intercept_p"] >= 0.05).sum()) if len(m3) else 0,
        "weighted_median_agrees_among_3plus": int(((np.sign(m3["wmedian"]) == np.sign(m3["beta"])) & (m3["wmedian_p"] < 0.05)).sum()) if len(m3) else 0,
        "positive_controls": pos_controls,
        "mr_results_parquet": {"path": "data/mr_results.parquet", "rows": len(mr_df), "sha256": _sha256_file(mr_path)},
    }
    (DATA_DIR / "mr_sensitivity_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nWROTE {mr_path} ({len(mr_df):,} rows, sha256={summary['mr_results_parquet']['sha256'][:12]})")


if __name__ == "__main__":
    main()
