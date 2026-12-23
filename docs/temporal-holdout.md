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

- **Command:** `uv run python -m ucatlas.temporal_holdout --cutoff 2016 --cutoff 2020 --write` (`seed=42`, `B=2000`)
- **Dated graph used:** `kg_dated.sqlite` (strictly `source_date IS NOT NULL AND source_date < cutoff AND source_date_kind != 'unknown'`)

### Non-Datable Profiles (Declared Honest Ablation)

- convergence v1 (incl. literature + drugs) — requires Open Targets 26.09 drugs & literature snapshot
- target profile (M14) — requires Open Targets 26.09 predicted tractability & germline association snapshot
- target profile, tractability without ligand history — requires Open Targets 26.09 tractability snapshot
- tractability alone / predicted tractability alone — requires Open Targets 26.09 snapshot
- genetics alone (Open Targets 26.09) — single 2026 snapshot without historical GWAS freeze

### Cutoff `2016` (`source_date < 2016-01-01`)

- **Frozen cohorts included (2):** `GSE16879, GSE73661` (activity: `GSE73661`)
- **Max `source_date` entering ranking:** `2015-10-01` (strictly `< 2016-01-01`; `0` post-cutoff or `unknown` records)
- **Frozen universe:** `20,654` measurable genes (`16,841` with `k >= 2` cohorts; retrospective universe was `26,460`)
- **Positives (`trial_start >= 2016-01-01`, Phase 2+ UC, in frozen universe):** `20` of `20` clinical targets (`CD40LG, EPCAM, GIPR, GLP1R, HMGCR, HRH1, IL1A, IL1B, IL1RAP, IL36R, IL4R, MAP3K8, NR1H4, OSMR, PPARA, PTAFR, SELPLG, SLC5A2, SLC6A2, XDH`)
- **Random AP baseline (prevalence):** `0.000968`

| Dated profile (unchanged `config.yaml` weights) | Universe | Positives | Random AP | Dated AP (95% CI) | Dated AUROC (95% CI) | Recall@100 | Median rank |
|---|---:|---:|---:|---:|---:|---:|---:|
| convergence without literature/tractability | 20,654 | 20 | 0.000968 | 0.0065 [0.0015, 0.0268] | 0.590 [0.471, 0.719] | 2/20 | 13353.5 |
| expression alone | 20,654 | 20 | 0.000968 | 0.0070 [0.0019, 0.0267] | 0.600 [0.475, 0.730] | 2/20 | 13353.5 |
| target profile without tractability | 20,654 | 20 | 0.000968 | 0.0093 [0.0019, 0.0378] | 0.602 [0.492, 0.715] | 3/20 | 11651 |
| biomarker profile (M14) | 20,654 | 20 | 0.000968 | 0.0065 [0.0015, 0.0268] | 0.590 [0.471, 0.719] | 2/20 | 13353.5 |

#### Explicit Comparison: Strictly Dated `2016` Holdout vs Retrospective `>= 2016` (`evals/results.md`)

| Profile | Dated 2016 AP | Retro ≥ 2016 AP | ΔAP (Dated − Retro) | Dated 2016 AUROC | Retro ≥ 2016 AUROC | ΔAUROC |
|---|---:|---:|---:|---:|---:|---:|
| convergence without literature/tractability | 0.0065 | 0.0080 | -0.0015 | 0.590 | 0.731 | -0.141 |
| expression alone | 0.0070 | 0.0029 | +0.0041 | 0.600 | 0.686 | -0.086 |
| target profile without tractability | 0.0093 | 0.0135 | -0.0041 | 0.602 | 0.674 | -0.072 |
| biomarker profile (M14) | 0.0065 | 0.0043 | +0.0022 | 0.590 | 0.711 | -0.121 |

### Cutoff `2020` (`source_date < 2020-01-01`)

- **Frozen cohorts included (5):** `GSE109142, GSE117993, GSE16879, GSE73661, GSE92415` (activity: `GSE73661`)
- **Max `source_date` entering ranking:** `2018-08-01` (strictly `< 2020-01-01`; `0` post-cutoff or `unknown` records)
- **Frozen universe:** `23,893` measurable genes (`21,817` with `k >= 2` cohorts; retrospective universe was `26,460`)
- **Positives (`trial_start >= 2020-01-01`, Phase 2+ UC, in frozen universe):** `13` of `13` clinical targets (`EPCAM, GIPR, GLP1R, HMGCR, HRH1, IL1A, IL1B, IL4R, OSMR, PPARA, PTAFR, SLC5A2, SLC6A2`)
- **Random AP baseline (prevalence):** `0.000544`

| Dated profile (unchanged `config.yaml` weights) | Universe | Positives | Random AP | Dated AP (95% CI) | Dated AUROC (95% CI) | Recall@100 | Median rank |
|---|---:|---:|---:|---:|---:|---:|---:|
| convergence without literature/tractability | 23,893 | 13 | 0.000544 | 0.0052 [0.0010, 0.0218] | 0.681 [0.524, 0.832] | 1/13 | 5112 |
| expression alone | 23,893 | 13 | 0.000544 | 0.0032 [0.0009, 0.0130] | 0.670 [0.514, 0.820] | 1/13 | 6540 |
| target profile without tractability | 23,893 | 13 | 0.000544 | 0.0036 [0.0008, 0.0155] | 0.614 [0.478, 0.762] | 1/13 | 14326.5 |
| biomarker profile (M14) | 23,893 | 13 | 0.000544 | 0.0052 [0.0010, 0.0218] | 0.681 [0.524, 0.832] | 1/13 | 5112 |
