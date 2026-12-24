# Block 12 Pre-Registered Evaluation Protocol (`B12-M49`–`B12-M57`)

> **Important provenance note:** The local SHA-256 hash in `docs/block-12/protocol.json` and the local Git commit on branch `block12/evaluation-and-transfer` certify **local integrity and pre-execution commit order**; they do **not** constitute an external timestamped registration (Zenodo/OSF). Historical milestones `M0`–`M48` and Block 11 `M49`–`M50` on `main` (`7567ff38`) remain strictly untouched.

## 1. Milestone Numbering Correspondence (Non-Overwriting Policy)

Because `main` (`7567ff38`) already contains Block 11's `M49` (`5006123` / `cc352b3`, README 350:1 architecture & 5 structural limits) and `M50` (`faf2c11` / `7567ff3`, Block 11 closure & remote prune), all Block 12 deliverables are namespaced cleanly under `docs/block-12/` and `src/ucatlas/block12/` with IDs `B12-M49` through `B12-M57`:

| Block 12 ID | Scope | Existing `main` `M49`/`M50` preserved? |
|---|---|---|
| `B12-M49` | Benchmark reconciliation (UC & ccRCC), tie-aware AP, paired contrasts, Holm/BH multiplicity, HGNC family cluster bootstrap, PARP collapse | Yes (Block 11 `M49` untouched on `main`) |
| `B12-M50` | Historical M36 exact arithmetic audit + 5 new independent blinding maps (`seeds 101, 202, 303, 404, 505`) + within- vs between-map variance | Yes (Block 11 `M50` untouched on `main`) |
| `B12-M51` | Confirmatory fixed-panel paired pharmacological re-identification (`n = 40` genes/disease, stratified 20 drugged / 20 no-drug, exact McNemar) | — |
| `B12-M52` | Cross-disease transfer to ccRCC (blinding, re-identification, 6-mode tool fault injection including TCGA-vs-CPTAC `stale`) | — |
| `B12-M53` | Cross-model generalisation across two genuinely distinct LLM families (`anthropic_claude`: `claude-sonnet-5-5` vs `openai_codex`: `gpt-6.3-astra`) | — |
| `B12-M54` | Strict separation of entity recognition (isolated M51 auditor) vs scientific decision (isolated selector, never asked to guess) | — |
| `B12-M55` | Incremental value of agents: Arm A (deterministic without LLM) vs Arm B (single agent) vs Arm C (multi-agent team), full-rank AP separated from top-k | — |
| `B12-M56` | Independent human validation pack (`>= 2` blinded specialists, rubric, separate key, κ/AC1/α scripts tested on synthetic data; real human scores pending) | — |
| `B12-M57` | Dual-repo licence & P0 rights audit, minimal clean public bundle, `CITATION.cff`, Zenodo/OSF metadata (no unauthorized licence assignment or deposit) | — |

## 2. Primary Hypotheses, Estimands & Interpretation Criteria (Fixed Before Running)

1. **`B12-M50` (Map independence):** Replacing `seed = 42` with 5 independent blinding maps (`101, 202, 303, 404, 505`) across 3 replicates × 2 model families × 2 diseases (`60` blinded selection runs) tests whether within-map stability exceeds between-map stability (`Δ_map = J_within - J_between`). If `|Δ_map| <= 0.05` and CIs overlap, blinding variance is stochastic generation noise rather than map-code artifact. Note: `60` runs represent `5 maps × 3 reps × 2 models × 2 diseases` (`15` blinded runs per disease-model cell, **not** `60` independent replicates of a single contrast).
2. **`B12-M51` & `B12-M52` (Fixed-panel paired re-identification, Q1):**
   - **Estimand:** Paired risk difference `Δ_reid = P(correct | drugs_visible) - P(correct | drugs_blinded)` on the **exact same `n = 40` fixed genes** per disease (`20` with documented clinical drug, `10` tractable without clinical drug, `10` no-drug/no-tractability control; strictly disjoint from UC M22 pilot genes and ccRCC final targets).
   - **Power justification:** For the `n = 20` documented-drug stratum, exact two-sided McNemar test at `α = 0.05` has `> 85%` power when discordant pairs favor visible drug names by `>= 8` vs `0` (`Δ >= 0.40`), and `n = 40` overall bounds paired 95 % CI half-width to `<= 0.16`.
   - **Abstention rule:** `"ABSTAIN"` counts as non-identification (`correct = False`) in primary re-identification accuracy and is reported separately alongside accuracy. HGNC alias normalization is applied **only** at scoring time outside auditor context.
   - **Interpretation:** Rejecting null (`McNemar exact p < 0.05` in documented-drug stratum with `Δ_reid > 0` while no-drug control stratum remains near `0`) confirms that visible drug names causally increase external auditor re-identification; it does **not** prove internal selector causation.
3. **`B12-M54` (Recognition vs Scientific Decision, Q2):**
   - **Estimand:** Direct paired set overlap (`Jaccard`) and rank agreement (`RBO p=0.8`, `Kendall τ`) between `blinded_genes_only` (drugs visible) and `blinded_genes_and_drugs` (drugs pseudonymized) on the **exact same blinding map and identical frozen 30-gene candidate pool** (`k = 10` ordered targets), without ever asking the selector to guess identities.
   - **Interpretation:** Do **not** translate `1 - Jaccard` into "% parametric memory." Historical `0.70` (`M38`/`M48`) is retained strictly as a historical reference threshold, not a universal proof of equivalence. Stability is claimed only if paired `J(genes_only, genes_and_drugs)` stays within the condition's own blinded-blinded internal stability band; otherwise report uncertainty explicitly.
4. **`B12-M52` (ccRCC tool fault injection):** Separate deterministic Verifier catch rates across all 6 modes (`sign`, `magnitude`, `significance`, `swap_gene`, `drop`, `stale` TCGA-vs-CPTAC), explicitly distinguishing undue generalization from faithful limited citation, top-5 ranking shift, and archived false alarms. Never claim UC's `80.8%` M39 stale catch rate transfers to ccRCC.
5. **`B12-M53` (Cross-model generalisation):** Compare two genuinely distinct families (`anthropic_claude`: `claude-sonnet-5-5` vs `openai_codex`: `gpt-6.3-astra`) on identical frozen pools, maps, prompts, schemas, and `k = 10`, logging exact resolved model strings, latencies, and reported token counts. Do not extrapolate beyond these two families.
6. **`B12-M55` (Incremental value of agents):** Compare Arm A (deterministic without LLM), Arm B (single agent), and Arm C (multi-agent team) on identical frozen universes & `k`, strictly separating full-ranking AP from short-list Recall@k, enrichment, composition confounding, citations, cost, and latency.

## 3. Seeds, Multiplicity, Retries, Failure Handling & Stopping Rules

- **Blinding map seeds (frozen, independent of historical 42):** `101, 202, 303, 404, 505`.
- **Panel sampling seed (frozen):** `20261223` (`+0` UC, `+1000` ccRCC).
- **Generation / presentation-order seeds:** Deterministic functions of `(map_seed, rep, disease)` strictly separated from map seeds.
- **Multiplicity:** Report both raw two-sided p-values (for continuity with historical records) and Holm-Bonferroni / Benjamini-Hochberg adjusted p-values across contrast families.
- **Retries & failures:** Max `2` attempts per LLM call with `180 s` timeout; failures are preserved permanently in `data/block12/execution_log.jsonl` (never discarded or silently overwritten).
- **Stopping rule:** Stop a provider cleanly if a rate/quota limit is hit; commit and report completed cells transparently with exact resumable command (`--resume`), never fabricating pending cells.

## 4. Provider & Budget Estimate (Pre-Execution)

- **Authorized local providers detected (zero secrets logged):**
  - `anthropic_claude` (`claude-code 2.1.355`, subscription CLI, `$0` marginal API charge, subject to 5-hour rolling quota).
  - `openai_codex` (`codex-cli 0.167.0-alpha.3.2`, ChatGPT subscription CLI, resolved model `gpt-6.3-astra`, `$0` marginal API charge).
- **Planned live confirmatory calls:**
  - `B12-M51/M52/M53` paired fixed-panel auditor: `32` isolated zero-tool batch calls (`10` dossiers/batch × `4` batches × `2` conditions × `2` diseases × `2` models = `320` paired observations; est. ~`6–8 min`, `~200k` total tokens).
  - `B12-M50/M53/M54` decision matrix: `104` isolated zero-tool selector calls (`60` blinded_genes_and_drugs + `12` normal controls + `20` blinded_genes_only + `12` blinded_genes_with_family; est. ~`20–25 min`, `~750k` total tokens).
  - Total storage: `< 25 MB` (JSON artifacts + isolated caches outside git).

## 5. Amendment Log

- *v1.0 (initial pre-execution freeze, 2026-12-23):* No amendments yet. Any post-freeze change must be appended here without overwriting v1.0.
