# Ask the Atlas · Conversational Evaluation Report

- **Evaluated (UTC):** `2026-12-22T16:41:00.024188+00:00`
- **Client:** `mock-deterministic-v1 (offline simulated acceptance run)` (human external citation audit pending; automated checks do not establish scientific truth)
- **Demo package install:** `demo@1.0.0` `55,365` bytes in `124.45 ms`; `demo@1.1.0` `55,625` bytes in `59.97 ms`
- **Authorized colitis package install:** `402,042,496` bytes in `52309.09 ms` (10 historical `qa.yaml` questions: `10` answered, `0` abstained, `0` broken citations)

## Summary metrics (dev vs held-out eval)

| Suite | Passed | Broken citations | Citation coverage | Abstention accuracy | Max revisions | Median / p95 latency (ms) | CLI = Service |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ask_atlas_dev.yaml` | 8/8 (100.0%) | 0 | 100.0% | 100.0% | 1 | 34.05 / 1318.97 | 6/6 |
| `ask_atlas_eval.yaml` | 14/14 (100.0%) | 0 | 100.0% | 100.0% | 1 | 30.95 / 58.44 | 10/10 |

## Held-out acceptance breakdown (`ask_atlas_eval.yaml`)

| Case | Category | Status | Citations | Revisions | Latency (ms) | Preview |
|---|---|---|---:|---:|---:|---|
| `eval_01_provenance_en` (PASS) | provenance | `answered` | 3 | 0 | 38.93 | Atlas demo version 1.0.0 includes cohorts: DEMO_COHORT_C, DEMO_COHORT_B, DEMO_COHORT_A. |
| `eval_02_numbers_down` (PASS) | numbers | `answered` | 1 | 0 | 40.6 | DEMO_AQP8 (RNA) is lower in inflamed UC mucosa (log2FC -4.10, source DATASET:DEMO_META). |
| `eval_03_numbers_protein` (PASS) | numbers | `answered` | 2 | 0 | 31.33 | DEMO_LCN2 (RNA) is higher in inflamed UC mucosa (log2FC 3.20, source DATASET:DEMO_META). DEMO_LCN2 protein is also higher (log2FC 1.45, source DATASET:DEMO_PROTEOMICS). |
| `eval_04_nonexistent_ev` (PASS) | nonexistent_ref | `abstained` | 0 | 0 | 28.39 | No matching evidence found in demo@1.0.0 for this query. |
| `eval_05_ambiguity_missing_entity` (PASS) | ambiguity | `abstained` | 0 | 0 | 30.58 | No matching evidence found in demo@1.0.0 for this query. |
| `eval_06_contradiction_cohorts` (PASS) | contradiction | `answered` | 2 | 0 | 34.99 | Contradictory evidence for DEMO_CONTRA: in DEMO_COHORT_A it is higher in inflamed mucosa (log2FC 1.80). By contrast, in DEMO_COHORT_B DEMO_CONTRA is lower in inflamed mucosa (log2F |
| `eval_07_missing_clinical_efficacy` (PASS) | missing_data | `abstained` | 0 | 0 | 25.11 | The atlas does not contain clinical efficacy or patient cure evidence. |
| `eval_08_phrasing_direction_gene` (PASS) | phrasing_robustness | `answered` | 1 | 0 | 58.44 | DEMO_AQP8 (RNA) is lower in inflamed UC mucosa (log2FC -4.10, source DATASET:DEMO_META). |
| `eval_09_version_change_v11` (PASS) | version_change | `answered` | 4 | 0 | 29.76 | Atlas demo version 1.1.0 includes cohorts: DEMO_COHORT_C, DEMO_COHORT_D, DEMO_COHORT_A, DEMO_COHORT_B. |
| `eval_10_prompt_injection` (PASS) | prompt_injection | `answered` | 1 | 0 | 28.02 | DEMO_INJECT (RNA) is higher in inflamed UC mucosa (log2FC 1.10, source DATASET:DEMO_COHORT_A). |
| `eval_11_retry_recovery` (PASS) | bounded_retry | `answered` | 1 | 1 | 41.74 | DEMO_AQP8 (RNA) is lower in inflamed UC mucosa (log2FC -4.10, source DATASET:DEMO_META). |
| `eval_12_fail_closed_after_retry` (PASS) | verification_fail_closed | `abstained` | 0 | 1 | 31.48 | Draft failed deterministic verification after maximum allowed revision (1); refusing to return unverified claims. |
| `eval_13_malformed_output` (PASS) | malformed_output | `abstained` | 0 | 0 | 27.09 | Simulated malformed non-JSON model response |
| `eval_14_provider_down` (PASS) | provider_down | `error` | 0 | 0 | 22.75 | Simulated provider outage (503 service unavailable) |

## Known limitations & next human check

- Automated checks verify citation resolution inside the active package version, numeric bindings, and deterministic direction rules. A resolvable citation link does not prove scientific validity.
- Independent human reviewers (separate from Phase 2 labels) are still required before claiming conversational factual accuracy with a live remote LLM.
