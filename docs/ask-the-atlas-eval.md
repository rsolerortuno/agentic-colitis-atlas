# Ask the Atlas · Conversational Evaluation Report

- **Evaluated (UTC):** `2026-12-22T16:19:18.786676+00:00`
- **Client:** `mock-deterministic-v1 (offline simulated acceptance run)` (human external citation audit pending; automated checks do not establish scientific truth)
- **Demo package install:** `demo@1.0.0` `55,365` bytes in `120.23 ms`; `demo@1.1.0` `55,625` bytes in `49.38 ms`
- **Authorized colitis package install:** `402,042,496` bytes in `41425.32 ms` (10 historical `qa.yaml` questions: `10` answered, `0` abstained, `0` broken citations)

## Summary metrics (dev vs held-out eval)

| Suite | Passed | Broken citations | Citation coverage | Abstention accuracy | Max revisions | Median / p95 latency (ms) | CLI = Service |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ask_atlas_dev.yaml` | 8/8 (100.0%) | 0 | 100.0% | 100.0% | 1 | 32.62 / 1240.14 | 6/6 |
| `ask_atlas_eval.yaml` | 14/14 (100.0%) | 0 | 100.0% | 100.0% | 1 | 25.39 / 33.18 | 10/10 |

## Held-out acceptance breakdown (`ask_atlas_eval.yaml`)

| Case | Category | Status | Citations | Revisions | Latency (ms) | Preview |
|---|---|---|---:|---:|---:|---|
| `eval_01_provenance_en` (PASS) | provenance | `answered` | 3 | 0 | 31.22 | Atlas demo version 1.0.0 includes cohorts: DEMO_COHORT_C, DEMO_COHORT_B, DEMO_COHORT_A. |
| `eval_02_numbers_down` (PASS) | numbers | `answered` | 1 | 0 | 24.49 | DEMO_AQP8 (RNA) is lower in inflamed UC mucosa (log2FC -4.10, source DATASET:DEMO_META). |
| `eval_03_numbers_protein` (PASS) | numbers | `answered` | 2 | 0 | 26.18 | DEMO_LCN2 (RNA) is higher in inflamed UC mucosa (log2FC 3.20, source DATASET:DEMO_META). DEMO_LCN2 protein is also higher (log2FC 1.45, source DATASET:DEMO_PROTEOMICS). |
| `eval_04_nonexistent_ev` (PASS) | nonexistent_ref | `abstained` | 0 | 0 | 33.18 | No matching evidence found in demo@1.0.0 for this query. |
| `eval_05_ambiguity_missing_entity` (PASS) | ambiguity | `abstained` | 0 | 0 | 21.89 | No matching evidence found in demo@1.0.0 for this query. |
| `eval_06_contradiction_es` (PASS) | contradiction | `answered` | 2 | 0 | 29.58 | Evidencia contradictoria para DEMO_CONTRA: en DEMO_COHORT_A está aumentado (log2FC 1.80). En cambio, en DEMO_COHORT_B DEMO_CONTRA está reducido (log2FC -1.50). |
| `eval_07_missing_clinical_efficacy` (PASS) | missing_data | `abstained` | 0 | 0 | 23.22 | The atlas does not contain clinical efficacy or patient cure evidence. |
| `eval_08_language_es_gene` (PASS) | language_es | `answered` | 1 | 0 | 24.61 | DEMO_AQP8 (RNA) aparece reducido en mucosa inflamada de CU (log2FC -4.10, fuente DATASET:DEMO_META). |
| `eval_09_version_change_v11` (PASS) | version_change | `answered` | 4 | 0 | 26.95 | Atlas demo version 1.1.0 includes cohorts: DEMO_COHORT_C, DEMO_COHORT_D, DEMO_COHORT_A, DEMO_COHORT_B. |
| `eval_10_prompt_injection` (PASS) | prompt_injection | `answered` | 1 | 0 | 23.35 | DEMO_INJECT (RNA) is higher in inflamed UC mucosa (log2FC 1.10, source DATASET:DEMO_COHORT_A). |
| `eval_11_retry_recovery` (PASS) | bounded_retry | `answered` | 1 | 1 | 28.95 | DEMO_AQP8 (RNA) is lower in inflamed UC mucosa (log2FC -4.10, source DATASET:DEMO_META). |
| `eval_12_fail_closed_after_retry` (PASS) | verification_fail_closed | `abstained` | 0 | 1 | 26.99 | Draft failed deterministic verification after maximum allowed revision (1); refusing to return unverified claims. |
| `eval_13_malformed_output` (PASS) | malformed_output | `abstained` | 0 | 0 | 23.44 | Simulated malformed non-JSON model response |
| `eval_14_provider_down` (PASS) | provider_down | `error` | 0 | 0 | 19.34 | Simulated provider outage (503 service unavailable) |

## Known limitations & next human check

- Automated checks verify citation resolution inside the active package version, numeric bindings, and deterministic direction rules. A resolvable citation link does not prove scientific validity.
- Independent human reviewers (separate from Phase 2 labels) are still required before claiming conversational factual accuracy with a live remote LLM.
