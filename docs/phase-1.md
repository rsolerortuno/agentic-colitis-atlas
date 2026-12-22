# Publication audit · af36c9c

The public report uses the 28 November narrative. The five-cohort comparison (9 November),
eight-cohort benchmark (10 November and subsequent corrections), November 11 input manifest
(`reproducibility/inputs.json`) and November 28 editorial review are separate snapshots.
Historical records remain unchanged in Git.

## Baseline & test verification

Branch `codex/phase-1-publication`, Windows, Python 3.12.16, `uv 0.13.6`.
- **Fresh checkout (no local `data/`):** baseline 47 passed, 104 skipped; after Phase 1 test additions and `tests/test_engine.py` isolation fix: **54 passed, 104 skipped** (two consecutive runs; skips require local data and are not full pipeline validation).
- **Full-data local workspace (`uc-graphrag`, with `data/graph/kg.sqlite` and `data/processed/`):** **158 passed, 0 failed, 0 skipped** (`pytest -q -m "not network"`).
- **Verification & report validation on real `render.py` output (`2026-11-28`):**
  - `scripts/verify.py final 2026-11-28`: 140 statements checked, 0 unsupported, 0 semantic failures, 0 stale.
  - `scripts/validate_report.py`: 821 claims, 1,766 distinct evidence IDs, 2,079 citation links, 0 external resources (`report valid`).
  - `scripts/split_site.py`: splits cleanly into `index.html` + `assets/` for GitHub Pages.

Git blob SHA-256 at baseline `af36c9c` (before working-tree line ending conversion):

| Input | SHA-256 |
|---|---|
| `uv.lock` | `2c3906d06dce89f4d0261e534cce819734be177f3592fbdcf3619fa85c6ce466` |
| `config.yaml` | `35c7dba3cf5ffc6f36fd4daac77008d81f94ed04584bda387da09ee41e6c5e2b` |
| `reproducibility/inputs.json` | `29cd39d72e83779a52c5bb516f943632705499027fca4ab93c8ef876670a9057` |
| `evals/results.json` | `e4f13c872e498ad59544ec68075fbf0eb08474159cc86194e54befba9cf288b7` |
| `runs/2026-11-28/findings.json` | `8fc0d7325a086b08e25a5f8dedeb8dabf5262e73a29b64c5276d66a6e2886f67` |

## Saved specialist passes & local provenance audit

### Archived Git runs (`runs/`)

The 15 archived `verification_agents.json` logs report 1,135 submissions and zero drops. File history varies across commits, and revision files contain selected objections rather than a population of raw first drafts. **No complete pre-control cohort exists in Git or local folders.** Do not compute a pre/post filter benefit from these files. See [capture protocol](first-pass.md).

| Run | Submitted | Dropped | Raw/checked file pairs | Pairs identical as JSON | Revision files | Reader files |
|---|---:|---:|---:|---:|---:|---:|
| [2026-11-09](../runs/2026-11-09) | 38 | 0 | 3 | 2 | 0 | 0 |
| [2026-11-09_full](../runs/2026-11-09_full) | 79 | 0 | 6 | 5 | 0 | 0 |
| [2026-11-09_rep1](../runs/2026-11-09_rep1) | 74 | 0 | 6 | 5 | 0 | 0 |
| [2026-11-09_rep2](../runs/2026-11-09_rep2) | 76 | 0 | 6 | 6 | 0 | 0 |
| [2026-11-09_single](../runs/2026-11-09_single) | 91 | 0 | 1 | 1 | 0 | 0 |
| [2026-11-10](../runs/2026-11-10) | 75 | 0 | 6 | 5 | 0 | 0 |
| [2026-11-10_rep1](../runs/2026-11-10_rep1) | 74 | 0 | 6 | 3 | 0 | 0 |
| [2026-11-10_rep2](../runs/2026-11-10_rep2) | 75 | 0 | 6 | 4 | 0 | 0 |
| [2026-11-10_single](../runs/2026-11-10_single) | 98 | 0 | 1 | 1 | 0 | 0 |
| [2026-11-11](../runs/2026-11-11) | 73 | 0 | 6 | 5 | 0 | 0 |
| [2026-11-13](../runs/2026-11-13) | 78 | 0 | 6 | 4 | 0 | 0 |
| [2026-11-14](../runs/2026-11-14) | 72 | 0 | 6 | 5 | 0 | 18 |
| [2026-11-23](../runs/2026-11-23) | 79 | 0 | 6 | 6 | 7 | 13 |
| [2026-11-27](../runs/2026-11-27) | 67 | 0 | 6 | 6 | 8 | 31 |
| [2026-11-28](../runs/2026-11-28) | 86 | 0 | 6 | 6 | 9 | 35 |

### Local non-Git provenance check (`uc-graphrag`)

| Local artifact | Date(s) | Stage | Integrity & relation to frozen evidence | Eligible as raw pre-control draft? |
|---|---|---|---|---|
| `data/claim_check/{2026-11-14,23,27,28}` (37, 47, 64, 72 files: `batches/`, `read/`, `reread/`, `agents/`, `narrative/`, `key.json`) | 2026-11-14 to 2026-11-28 | Post-verification reader inputs & outputs | Complete local batches matching `kg.sqlite` evidence records | **No** — generated *after* `verify.py` already passed/repaired specialist & narrative outputs; useful for regression tests only |
| `data/expert_review/{2026-11-23,27,28}` (9, 3, 13 files: `input*.json`, `review*.json`, `key*.json`, `seeded/`) | 2026-11-23 to 2026-11-28 | Post-narrative LLM-assisted review & seeded controls | Preserves separate Sonnet (`*_sonnet.json`) and Codex (`review.json`) reviews plus 12 seeded controls | **No** — post-verification editorial critique, not raw first-pass specialist drafts |
| `runs/last_informe_session.json` (tracked in Git; 16 turns, `$6.56`) | 2026-11-14 | Orchestrator session log | Explicitly records that the first verification pass dropped **17 findings** (mostly formatting and gene-tag mismatches, including 8 of 13 in pathway findings), after which affected specialists repaired and overwrote their files to reach 69/69 passing | **No** (summary log, not raw pre-filter files) — confirms empirically why saved `agent_*.json` files show 0 drops |

**Decision (Phase 1 -> Phase 2):** Historical files are retained for regression and traceability only. Any paired before/after filter study in Phase 2 must generate fresh first-pass drafts over frozen evidence captured via `scripts/capture_draft.py` before any check or retry. Simulated capture tests (`tests/test_capture_draft.py`) pass; live producer-boundary capture awaits a fresh run.

## Benchmark reconciliation

### Historical drift across commits

| Source | Universe | Expression AUROC | Predicted tractability AUROC | Its Recall@100 | Drug history AUROC | Wider target AUROC |
|---|---:|---:|---:|---:|---:|---:|
| `f88a1d9` | 24,788 | 0.722 | 0.829 | 0.017 | 0.805 | — |
| `825ba80` | 26,551 | 0.764 | 0.828 | 0.017 | 0.822 | 0.809 |
| `89fd192` | 26,551 | 0.778 | 0.819 | 0.0 | 0.782 | 0.798 |
| `af36c9c` | 26,551 | 0.778 | 0.819 | 0.0 | 0.782 | 0.798 |

**Causes & resolution:**
- Prior Markdown tables mixed old populations (`24,788` from `f88a1d9`) with later rounded values (`825ba80`, `89fd192`).
- Universe expanded to `26,551` in `825ba80`; scores changed again in `89fd192` without a universe change (e.g., expression AUROC `0.764 -> 0.778`, predicted tractability Recall@100 `0.017 -> 0.0`).
- Historical tractability Recall@100 is `35/59 = 59.32%` (`59.3%`), not `61%`.
- `evals/results.json` is now the single structured source for all four tables (`README.md`, `evals/results.md`, `docs/manuscript-table.md`, `reports/uc_report.html`), guarded by `tests/test_result_consistency.py` and GitHub Actions.
- The only edit to `evals/results.json` was replacing nonstandard `"first_trial": NaN` with `"first_trial": null`.
- **Reproducibility check on `uc-graphrag` (`src/ucatlas/evaluate.py` @ `af36c9c`):** Re-running `evaluate.py`'s baseline algorithm against local `data/processed/` + `data/raw/` reproduced **all 33 rows of `evals/results.json` with 0 diffs** (identical AUROC, 95% CI, Recall@100, median rank, and universe). No Phase 2 algorithm change (tie-aware AP or removal of `only_*` tie-breaking noise) has been applied in Phase 1; Phase 2 will recompute and compare both versions explicitly.

### Verified unrounded point estimates (`evaluate.py` @ `af36c9c`, pre-Phase-2 revision)

| Reference | Score | Population (`N`) | Recall@100 (exact) | Unrounded AUROC | Stored 95% CI |
|---|---|---:|---:|---:|---|
| UC clinical targets | convergence v1 (incl. literature + drugs) | 26,551 | 10/59 (0.169492) | 0.874269 | [0.836, 0.916] |
| UC clinical targets | convergence without literature/tractability | 26,551 | 5/59 (0.084746) | 0.775116 | [0.715, 0.838] |
| UC clinical targets | expression alone | 26,551 | 3/59 (0.050847) | 0.777628 | [0.721, 0.839] |
| UC clinical targets | genetics alone | 26,551 | 4/59 (0.067797) | 0.549094 | [0.473, 0.632] |
| UC clinical targets | tractability alone | 26,551 | 35/59 (0.593220) | 0.781886 | [0.708, 0.864] |
| UC clinical targets | target profile (M14) | 26,551 | 7/59 (0.118644) | 0.845166 | [0.803, 0.883] |
| UC clinical targets | target profile without tractability | 26,551 | 8/59 (0.135593) | 0.739369 | [0.679, 0.804] |
| UC clinical targets | predicted tractability alone | 26,551 | 0/59 (0.000000) | 0.819467 | [0.761, 0.868] |
| UC clinical targets | biomarker profile (M14) | 26,551 | 3/59 (0.050847) | 0.786486 | [0.733, 0.842] |
| UC clinical targets | target profile, tractability without ligand history | 26,551 | 7/59 (0.118644) | 0.825583 | [0.784, 0.868] |
| UC clinical targets | predicted tractability without ligand history, alone | 26,551 | 0/59 (0.000000) | 0.732737 | [0.654, 0.795] |
| First UC trial >= 2018 | convergence v1 (incl. literature + drugs) | 26,496 | 0/4 (0.000000) | 0.769553 | [0.591, 0.933] |
| First UC trial >= 2018 | convergence without literature/tractability | 26,496 | 0/4 (0.000000) | 0.714433 | [0.545, 0.869] |
| First UC trial >= 2018 | expression alone | 26,496 | 0/4 (0.000000) | 0.664644 | [0.450, 0.823] |
| First UC trial >= 2018 | genetics alone | 26,496 | 0/4 (0.000000) | 0.735892 | [0.621, 0.894] |
| First UC trial >= 2018 | tractability alone | 26,496 | 0/4 (0.000000) | 0.676251 | [0.634, 0.715] |
| First UC trial >= 2018 | target profile (M14) | 26,496 | 0/4 (0.000000) | 0.755058 | [0.716, 0.797] |
| First UC trial >= 2018 | target profile without tractability | 26,496 | 0/4 (0.000000) | 0.504681 | [0.332, 0.681] |
| First UC trial >= 2018 | predicted tractability alone | 26,496 | 0/4 (0.000000) | 0.936962 | [0.929, 0.944] |
| First UC trial >= 2018 | biomarker profile (M14) | 26,496 | 0/4 (0.000000) | 0.706855 | [0.518, 0.848] |
| First UC trial >= 2018 | target profile, tractability without ligand history | 26,496 | 0/4 (0.000000) | 0.771525 | [0.739, 0.807] |
| First UC trial >= 2018 | predicted tractability without ligand history, alone | 26,496 | 0/4 (0.000000) | 0.952476 | [0.946, 0.958] |
| First UC trial >= 2016 | convergence v1 (incl. literature + drugs) | 26,460 | 3/20 (0.150000) | 0.806376 | [0.717, 0.894] |
| First UC trial >= 2016 | convergence without literature/tractability | 26,460 | 2/20 (0.100000) | 0.731132 | [0.616, 0.837] |
| First UC trial >= 2016 | expression alone | 26,460 | 1/20 (0.050000) | 0.702952 | [0.583, 0.822] |
| First UC trial >= 2016 | genetics alone | 26,460 | 2/20 (0.100000) | 0.527127 | [0.370, 0.681] |
| First UC trial >= 2016 | tractability alone | 26,460 | 3/20 (0.150000) | 0.544262 | [0.393, 0.705] |
| First UC trial >= 2016 | target profile (M14) | 26,460 | 3/20 (0.150000) | 0.797561 | [0.718, 0.872] |
| First UC trial >= 2016 | target profile without tractability | 26,460 | 2/20 (0.100000) | 0.674193 | [0.556, 0.797] |
| First UC trial >= 2016 | predicted tractability alone | 26,460 | 1/20 (0.050000) | 0.774826 | [0.645, 0.880] |
| First UC trial >= 2016 | biomarker profile (M14) | 26,460 | 1/20 (0.050000) | 0.710930 | [0.596, 0.827] |
| First UC trial >= 2016 | target profile, tractability without ligand history | 26,460 | 3/20 (0.150000) | 0.810821 | [0.735, 0.881] |
| First UC trial >= 2016 | predicted tractability without ligand history, alone | 26,460 | 1/20 (0.050000) | 0.783538 | [0.652, 0.889] |

## Editorial omissions in the November 28 view (historical vs corrected state)

- **Historical state (`runs/2026-11-28/findings.json`, unchanged):** 140 statements containing 677 atomic claims; the automated LLM reader (`evals/claim_check.json`) flagged 6/677 (0.89%) across 5 statements as `not_in_evidence` (0 contradicted). That 6/677 figure is a post-review signal from an automated reader and does not estimate raw error rate or filter efficacy.
- **Display-only corrected state (`src/ucatlas/publication.py` applied during `render.py`):** All 6 flagged clauses are omitted or shortened in the rendered HTML, plus the archived limitation wording `"The expert review was made twice:"` is rendered as `"The LLM-assisted review was made twice:"` so zero `"expert review"` labels remain in the rendered HTML. Historical JSON records, reader objections, and totals remain intact.
- **Private review sheet:** Rebuild outside the repository with `uv run python scripts/audit_claims.py PATH_OUTSIDE_REPO`. All 6 cases are flagged `human_review="pending"` and `eligible_for_blind_test=False` (excluded from Phase 2 blind evaluation). Final interpretation awaits explicit author sign-off before merging to `main`.

| Case | Archived location | Reader reason | Display proposal | First evidence anchor |
|---|---|---|---|---|
| 1 | `agent_findings.expression[5]` | No cohort count for CHI3L1 in cited records. | Omit the eight-cohort count and comparative wording. | [EV:omics_de:8bf471549447](../reports/uc_report.html#ev-EV-omics-de-8bf471549447) |
| 2 | `agent_findings.external[0]` | Rank record is for MR gut set (91 of 257), not Open Targets. | Omit the unsupported ranking. | [EV:mendelian_randomization_gut:889be2060c1c](../reports/uc_report.html#ev-EV-mendelian-randomization-gut-889be2060c1c) |
| 3 | `agent_findings.literature[0]` | Replication status is not stated in the records. | Omit both the replication and cross-gene comparisons. | [EV:literature:b324d5280bd3](../reports/uc_report.html#ev-EV-literature-b324d5280bd3) |
| 4 | `agent_findings.literature[0]` | No cross-gene comparison in cited evidence. | Omit both the replication and cross-gene comparisons. | [EV:literature:b324d5280bd3](../reports/uc_report.html#ev-EV-literature-b324d5280bd3) |
| 5 | `agent_findings.pathways[1]` | No CXCL1 record cited for this statement. | Omit the shared-receptor comparison and dependent inference. | [EV:expression_meta:d832bc78ffd7](../reports/uc_report.html#ev-EV-expression-meta-d832bc78ffd7) |
| 6 | `targets.TUFM` | No cited record describes TUFM as ubiquitous or mitochondrial. | Omit the unsupported description and dependent inference from the rationale. | [EV:omics_de:b34091a6fe79](../reports/uc_report.html#ev-EV-omics-de-b34091a6fe79) |
