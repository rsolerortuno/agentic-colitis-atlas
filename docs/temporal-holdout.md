# Dated Temporal Holdout (`M20`)

## 1. Pre-Specified Protocol (Fixed Before Measurement)

This evaluation closes the M8(b) gap documented in `evals/results.md` ("inputs not frozen at the cutoffs"). All rules were fixed in `evals/history.md` prior to computing any dated metric.

- **Cutoffs:** `2016-01-01` (`2016`) and `2020-01-01` (`2020`).
- **Strict input-freezing rule:** Only evidence records in the M19 schema v2 graph (`data/graph/kg_dated.sqlite`) with `source_date IS NOT NULL`, `source_date < YYYY-01-01`, and `source_date_kind != 'unknown'` enter a cutoff's ranking. Records with `unknown` or `NULL` `source_date` are strictly excluded.
- **Label rule (`trial_start`, not approval date):** Positives are UC Phase 2+ targets (`<= 5` targets/drug) whose earliest UC clinical trial of any phase has a complete `studyStartDate >= YYYY-01-01`. Genes with any pre-cutoff UC trial (or incomplete trial start dates) are excluded from that cutoff's universe.
- **Universe:** Genes measured in the frozen pre-cutoff cohorts (strictly smaller than the 26,551 retrospective eight-cohort universe because post-2020 RNA-seq cohorts such as MSCCR `GSE193677` are excluded).
- **Zero weight tuning:** Every evaluated score uses the exact unchanged weights in `config.yaml`.

## 2. Layer Freezing Table (Frozen vs Non-Freezable vs Excluded)

| Layer / Evidence Type | `source_date` | Cutoff `2016` (`< 2016-01-01`) | Cutoff `2020` (`< 2020-01-01`) | Reason |
|---|---|---|---|---|
| `omics_de` (`GSE16879`, `GSE73661`) | `2009-06-29`, `2015-10-01` | **Frozen (included)** | **Frozen (included)** | GEO submission before 2016 |
| `omics_de` (`GSE92415`, `GSE109142`, `GSE117993`) | `2016-12-14`, `2018-01-12`, `2018-08-01` | Excluded (post-cutoff) | **Frozen (included)** | GEO submission between 2016 and 2019 |
| `omics_de` (`GSE165512`, `GSE193677` MSCCR, `GSE206285` UNIFI) | `2021-01-26`, `2022-01-13`, `2022-06-16` | Excluded (post-cutoff) | Excluded (post-cutoff) | Submitted after 2020 |
| `disease_activity` (`GSE73661`) | `2015-10-01` | **Frozen (included)** | **Frozen (included)** | Pre-2016 Mayo endoscopic correlation |
| `disease_activity` (`GSE193677` MSCCR) | `2022-01-13` | Excluded (post-cutoff) | Excluded (post-cutoff) | Submitted in 2022 |
| `omics_de` paired (`GSE193677` `inflamed_vs_noninflamed_paired`) | `2022-01-13` | Excluded (post-cutoff) | Excluded (post-cutoff) | Submitted in 2022 (`c_inflammation = 0`) |
| `composition_effect` (`MSCCR` + `Gubatan 2026`) | `2026-01-01` | Excluded (post-cutoff) | Excluded (post-cutoff) | Depends on 2022 + 2026 cohorts (`c_tissue_change = 0`) |
| `open_targets_association`, `open_targets_tractability`, `open_targets_drug`, `clinical_indications` (`Open Targets 26.09`) | `2026-09-01` | **Non-freezable (ablated)** | **Non-freezable (ablated)** | Single 26.09 snapshot without historical releases in repo; profiles requiring tractability/drugs are declared non-datable |
| `mendelian_randomization*` (`UKB-PPP 2023`, `FinnGen R12 2024`, `GTEx v10 2024`) | `2023-01-01`..`2024-01-01` | Excluded (post-cutoff) | Excluded (post-cutoff) | Post-2020 QTL/GWAS resources |
| Any evidence with `source_date IS NULL` / `source_date_kind = unknown` | `NULL` | **Excluded by rule** | **Excluded by rule** | Unknown dates never enter a temporal holdout |

---

## 3. Results & Comparison Against Retrospective Benchmarks

_Pending execution of `uv run python -m ucatlas.temporal_holdout --cutoff 2016 --cutoff 2020 --write`._
