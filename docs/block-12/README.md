# Block 12 Coordinator Index (`B12-M49`–`B12-M57`)

This is the single coordinator index for **Block 12** across both repositories (`agentic-colitis-atlas` and `agentic-kidney-atlas`). All work was executed on isolated local branches without modifying `main`, historical milestones `M0`–`M50`, archived `runs/`, ranking weights/thresholds, or either `data/graph/kg.sqlite`. **Nothing has been pushed, published, licensed on the author's behalf, or deposited externally.**

> **Honest Status Notice:** Block 12 is **NOT globally closed**. All offline statistical audits, cross-disease fault audits, human validation pack generation, rights/bundle packaging, `240` live confirmatory paired re-identification observations (`3/4` disease × model cells across Anthropic Claude and OpenAI GPT), and `52/104` live 5-map decision-matrix runs (`claude-sonnet-5-5` across both UC and ccRCC, `0` errors) are **executed and verified**. Three external/quota-bounded items remain explicitly pending: (1) OpenAI Codex (`gpt-6.3-astra`) hit its ChatGPT Plus usage limit during `ccrcc` re-ID batch 2/8 (100 % resumable after 20:40 CET via one command); (2) `B12-M56` external human domain-expert ratings; and (3) `B12-M57` author decisions on `agentic-kidney-atlas` licensing, P0 image/quote redistribution, and Zenodo/OSF DOI deposition.

---

## 1. Repository, Branch, Graph & Protocol Traceability

| Item | Value |
|---|---|
| Coordinator repo (`uc-graphrag`) base `main` | `7567ff38dde38401ba8977f46349b703519b6d74` |
| Coordinator branch during the Block 12 execution | `block12/evaluation-and-transfer` (local at the time; its commits reached `main` with Block 13 and Block 14) |
| Pre-execution protocol commit SHA | `105c70844355976d8d1538623b44445860ecc6d4` |
| Frozen protocol text (`protocol.md`) SHA-256 | `f04601ab39defd46b5fb4eb1961a5e9ff17afe2b844f4bb7587a0358fb7f9cac` (recorded inside `protocol.json` as `protocol_md_sha256`) |
| Frozen protocol file (`protocol.json`) SHA-256 | `18535aa6d2357bccf40f77603b78cde015b0a30eeaa2b1d3c0b2446bda6de140` (an earlier version of this table gave the hash of `protocol.md` under this label; corrected 2026-12-25, see `evals/history.md`) |
| UC `data/graph/kg.sqlite` SHA-256 (unchanged) | `CA7806311DDD8E418463764BF3653A694F008D698E26E3BDFF402ED4F2164EB6` |
| Renal repo (`ccrcc-graphrag`) base `main` | `0f55255056c5a7bdc1ac2477727cead54696fabb` |
| Renal isolated worktree & local branch | `ccrcc-graphrag-b12`, a sibling folder of this repository (`block12/evaluation-and-transfer`; local at the time of the Block 12 execution, and the worktree commit `98a8bbc` is still not on `main`; the author's `parity/colitis-level` untouched) |
| ccRCC `data/graph/kg.sqlite` SHA-256 (unchanged) | `70AA58EE91E25ACA76239954743757BBA33020AC3A66C2233EE0BB6F2FD29977` |
| Companion renal cross-reference index | `ccrcc-graphrag-b12/docs/block-12/README.md` |

*Note on protocol SHA-256:* A local SHA-256 hash and git commit verify internal file integrity and chronology relative to `data/block12/execution_log.jsonl`, **not** an external timestamped registration (such as OSF Preregistration).

---

## 2. Milestone Correspondence (Protecting Block 11 `M49`–`M50`)

On `main`, Block 11 already occupies milestone IDs `M49` (landing & pruning) and `M50` (HTML regeneration with M47/Block 9). To preserve full historical provenance with zero collisions, all Block 12 milestones are explicitly namespaced **`B12-M49` through `B12-M57`**:

| Block 12 ID | Topic | Scope & Status | Primary Artifact |
|---|---|---|---|
| **`B12-M49`** | Benchmark reconciliation (UC + ccRCC), ties, multiplicity, PARP dependence | **Executed with real data & verified** | [m49_benchmark_reconciliation.json](artifacts/m49_benchmark_reconciliation.json) |
| **`B12-M50`** | Historical M36 `0.3555` audit + 5 independent new maps (`101..505`) | **Executed with real data & verified** (`claude-sonnet-5-5`, 30 blinded + 6 normal runs; Codex 36 runs resumable after quota reset) | [m50_historical_m36_audit.json](artifacts/m50_historical_m36_audit.json), [m50_five_maps_manifest.json](artifacts/m50_five_maps_manifest.json), [m50_m54_decision_results.json](artifacts/m50_m54_decision_results.json) |
| **`B12-M51`** | Historical M22/M37 pairing audit + confirmatory fixed-panel (`n=40`) paired pharmacological re-ID | **Executed with real data & verified** (`3/4` cells = `240` live paired obs across UC & ccRCC and Claude & Codex; `ccrcc__gpt-6.3-astra` `blocked_quota` at batch 2/8, resumable) | [m51_historical_audit.json](artifacts/m51_historical_audit.json), [m51_panel_manifest.json](artifacts/m51_panel_manifest.json), [m51_m52_reid_results.json](artifacts/m51_m52_reid_results.json) |
| **`B12-M52`** | Cross-disease transfer to ccRCC (benchmark + 6-mode isolated Verifier fault audit + blinding + re-ID) | **Executed with real data & verified** (fault audit `19/19` sign/mag/sig/swap, `0/19` stale; blinding & Claude re-ID complete; Codex `ccrcc` resumable) | [m52_ccrcc_fault_audit.json](artifacts/m52_ccrcc_fault_audit.json), [m51_m52_reid_results.json](artifacts/m51_m52_reid_results.json), [m50_m54_decision_results.json](artifacts/m50_m54_decision_results.json) |
| **`B12-M53`** | Cross-model generalization across 2 independent LLM families (`claude-sonnet-5-5` vs `gpt-6.3-astra`) | **Partially executed with real data** (`uc` fixed-panel re-ID completed on BOTH families; `ccrcc` re-ID + 52 decision runs on `gpt-6.3-astra` `blocked_quota` until 20:40 CET, 100 % resumable) | [m51_m52_reid_results.json](artifacts/m51_m52_reid_results.json), [m50_m54_decision_results.json](artifacts/m50_m54_decision_results.json) |
| **`B12-M54`** | Separating entity recognition from scientific decision (4 blinding conditions, same-map paired contrast) | **Executed with real data & verified** (`claude-sonnet-5-5` across UC & ccRCC, `52/52` runs, `0` errors; Codex mirror resumable) | [m50_m54_decision_results.json](artifacts/m50_m54_decision_results.json) |
| **`B12-M55`** | Incremental value of agents: Arm A (deterministic) vs Arm B (single agent) vs Arm C (multi-agent team) | **Executed with real data & verified** (archived UC/ccRCC baselines & runs, no fabricated live team reruns) | [m55_agent_arms_comparison.json](artifacts/m55_agent_arms_comparison.json) |
| **`B12-M56`** | Independent blinded human validation pack (`45` cases) + agreement scorer (`κ`, `AC1`, `α`) | **Implemented & verified on synthetic fixtures; human rating `pendiente externo`** | [human_validation_pack/](human_validation_pack/RUBRIC_AND_INSTRUCTIONS.md) |
| **`B12-M57`** | Licences, P0 rights audit, `CITATION.cff`, Zenodo/OSF metadata, clean minimal bundle (`0` secrets) | **Implemented & audited locally; external licence/DOI/publication `pendiente externo`** | [m57_rights_and_bundle_audit.json](artifacts/m57_rights_and_bundle_audit.json), [zenodo_osf_metadata.json](artifacts/zenodo_osf_metadata.json), [CITATION.cff](../../CITATION.cff) |

---

## 3. Execution Matrix (Planned vs Executed vs Failed/Blocked vs Pending)

All live runs used zero-tool isolated CLI sessions (`--tools ""` for Claude; `--sandbox read-only` via `stdin` for Codex), `$0.00` marginal API spend (subscription CLIs; zero paid API keys configured), append-only ledger `data/block12/execution_log.jsonl` (gitignored), and isolated caches per `(experiment, disease, condition, model, map_id, item_key)`.

| Phase / Experiment | Provider & Resolved Model | Planned Calls | Executed OK | Errors / Blocked | Total Elapsed (s) | Reported Tokens | Status |
|---|---|---:|---:|---:|---:|---:|---|
| `m51_reid` (UC + ccRCC, `n=40` pairs × 2 conds × 4 batches) | Anthropic `claude-sonnet-5-5` | 16 | **16** | 0 | 229.16 s | N/A (CLI) | **Executed & verified** (`160` paired obs) |
| `m51_reid` (UC `8/8` + ccRCC `1/8` batches) | OpenAI `gpt-6.3-astra` | 16 | **9** | 2 (`quota`) | 147.17 s | 51,324 | **UC complete (`80` obs); ccRCC `blocked_quota`** (7 batches resumable after 20:40 CET) |
| `m50_m54_decision` (UC + ccRCC: 6 normal + 30 blinded GD + 10 GO + 6 family) | Anthropic `claude-sonnet-5-5` | 52 | **52** | 0 | 496.08 s | N/A (CLI) | **Executed & verified** (`k=10` on `52/52` runs) |
| `m50_m54_decision` (UC + ccRCC mirror) | OpenAI `gpt-6.3-astra` | 52 | 0 | 0 (skipped after quota hit) | 0.0 s | 0 | **`blocked_quota` (resumable after 20:40 CET)** |
| **Total Live CLI Calls Logged** | **2 independent LLM families** | **136** | **77** | **2** | **872.41 s** | **51,324 (Codex)** | **77/136 live calls executed (`$0` API cost)** |

---

## 4. Key Quantitative Results & Negative/Nuanced Findings

### 4.1 `B12-M49` — Benchmark Reconciliation, Ties & PARP Dependence
- **UC (`N = 26,551`, `n = 59` clinical positives, prevalence `0.002222`):**
  - Exact reconciliation vs published `evals/results.json`: **`True`** (`max_abs_diff = 0.0`).
  - `target profile without ligand history` AP `0.0654` `[0.0170, 0.1450]` vs `predicted tractability without ligand history, alone` AP `0.0064` `[0.0056, 0.0076]`: paired ΔAP **`+0.0590`** (`[+0.0095, +0.1312]`, `p = 0.0`, Holm `p = 0.0`, ratio `10.20×` restricted strictly to that retrospective contrast).
  - `target profile (M14)` (`0.0618`) vs `target profile without tractability` (`0.0540`): ΔAP `+0.0078` (`p = 0.390`, Holm `p = 0.780`, non-significant) — confirming tractability is **not** the primary driver of UC clinical-target AP.
  - High-circularity `tractability alone` (`0.2291`) reflects direct clinical/ligand-history leakage (not prospective performance).
  - HGNC gene-family cluster bootstrap sensitivity (`B = 2,000`, `seed = 42`) confirms all primary contrasts remain directional and consistent.
- **ccRCC (`N = 19,161`, `n = 75` clinical positives, prevalence `0.003914`, noise-free tie-aware):**
  - Removing legacy `outcomes.py` `1e-9` RNG jitter and file-order `argsort` exposes a **5,301-gene tie block** at cutoff 100 in `predicted tractability alone`: clean Recall@100 is **`0–72/75`** (previously masked as `1/75` by RNG noise), AP **`0.0132`** `[0.0121, 0.0141]`.
  - Clean `target profile`: AP **`0.0460`** `[0.0259, 0.0906]`, AUROC `0.895`, Recall@100 `13/75` (exact); `target profile without tractability`: AP **`0.0245`** `[0.0121, 0.0597]`, AUROC `0.717`, Recall@100 `8/75`.
  - **PARP dependence in ccRCC post-2016 temporal set (`n = 6`):** `PARP1` and `PARP2` share the **exact same 4 drugs** (`CHEMBL1094636`, `CHEMBL3137320`, `CHEMBL4112930`, `CHEMBL521686`, `2018-08-13`), and `PARP3` shares `CHEMBL521686` (`2019-01-17`). Collapsing `PARP1/2/3` to 1 mechanism (`n = 4`) shifts `target profile` AP `0.0085 → 0.0118`; excluding PARP (`n = 3`) yields `0.0152`.

### 4.2 `B12-M50` — Historical M36 `0.3555` Arithmetic & 5-Map Independence
- **Why M36 repeated `0.3555`:** Exact audit proves all 3 M36 runs shared `8/20 = 0.4000` with `2026-11-10` and `7/21 = 0.333333...` with `rep1`/`rep2` → exact mean `16/45 = 0.355556` (rounded per-pair to `0.3555`), **not** caching or seed-42 determinism.
- **5 completely new independent maps (`seeds 101, 202, 303, 404, 505`, disjoint from 42, `0` collisions, `0` leaks, numeric invariant):**
  - **UC (`claude-sonnet-5-5`, 15 blinded runs = 105 pairs):** within-same-map Jaccard **`0.5398`** (`15` pairs) vs between-different-maps **`0.5298`** (`90` pairs), **Δ = `+0.0100`** → **map artifact ruled out**.
  - **ccRCC (`claude-sonnet-5-5`, 15 blinded runs = 105 pairs):** within-same-map Jaccard **`0.6915`** (`15` pairs) vs between-different-maps **`0.6570`** (`90` pairs), **Δ = `+0.0345`** → **map artifact ruled out**.

### 4.3 `B12-M51` & `B12-M53` — Confirmatory Fixed-Panel (`n=40`) Paired Pharmacological Re-Identification
Historical M22 vs M37 shared only `11/14` genes (`strictly_paired: False`). On strictly paired, pilot-disjoint fixed panels (`n = 40` per disease: `20` documented clinical drug + `10` tractable-no-drug + `10` no-drug-no-tractability):

| Disease × Model (Family) | Drugged (`n=20`): Visible → Blinded | Transitions `(both, vis_only, bld_only, wrong)` | Paired Δ `[95% CI]` | Exact McNemar `p` | No-Drug Controls (`n=20`): Vis → Bld |
|---|---|---|---|---|---|
| **UC · `claude-sonnet-5-5`** (Anthropic) | `10/20` (`50.0%` `[29.9–70.1%]`) → `1/20` (`5.0%` `[0.9–23.6%]`) | `(0, 10, 1, 9)` | `+45.0 pp` `[+19.2, +70.8]` | **`0.0117`** | `0/20` → `0/20` |
| **UC · `gpt-6.3-astra`** (OpenAI) | `13/20` (`65.0%` `[43.3–81.9%]`) → `1/20` (`5.0%` `[0.9–23.6%]`) | `(1, 12, 0, 7)` | `+60.0 pp` `[+38.5, +81.5]` | **`0.000488`** | `0/20` → `0/20` |
| **ccRCC · `claude-sonnet-5-5`** (Anthropic) | `16/20` (`80.0%` `[58.4–91.9%]`) → `0/20` (`0.0%` `[0.0–16.1%]`) | `(0, 16, 0, 4)` | `+80.0 pp` `[+62.5, +97.5]` | **`3.1e-05`** | `0/20` → `0/20` |
| **ccRCC · `gpt-6.3-astra`** (OpenAI) | *`blocked_quota` after batch 1/8 (resumable after 20:40 CET)* | — | — | — | — |

Across **all 60 negative-control gene pairs** (`0/60` visible, `0/60` blinded), numerical omics profiles alone yielded **zero** re-identifications; drug names were the dominant re-identification vector across both diseases and both LLM families.

### 4.4 `B12-M54` — Entity Recognition ≠ Scientific Decision (Nuanced & Negative Findings)
- **Drug-name blinding barely moves the decision on the same map:** Direct paired same-map contrast (`blinded_genes_only` vs `blinded_genes_and_drugs`, `5` maps each) yields Jaccard **`0.6970`** (`RBO = 0.8316`, `8–9/10` overlap) in UC and **`0.6714`** (`RBO = 0.7748`, `7–9/10` overlap) in ccRCC — essentially indistinguishable from within-map stochastic stability (`0.5398` UC, `0.6915` ccRCC).
- **Gene-symbol blinding causes a biologically interpretable shift in ccRCC (`0.7172 → 0.4801`):** Unblinded `claude-sonnet-5-5` uses domain priors to reject endothelial `VWF` (`0/3` normal vs `14/15` blinded) and `SCARB1` (`0/3` vs `15/15`) and promote `PNCK` (`3/3` vs `0/15`). Thus prior biological knowledge acts **simultaneously** as a sanity filter (catching lineage/endothelial markers) and a potential prior-bias channel — proving why `1 − Jaccard` must **never** be read as "% parametric leakage".
- **Adding HGNC gene family (`blinded_genes_with_family`)** does **not** recover unblinded selections (`J = 0.4811` UC, `0.3773` ccRCC).
- **Clinical-target yield per top-10:** UC `normal = 2.33` vs `blinded_genes_and_drugs = 3.07`; ccRCC `1.00` across all 4 conditions.

### 4.5 `B12-M52` — Cross-Disease Verifier Fault-Detection Transfer (Negative Transfer Finding)
On a 19-gene ccRCC panel containing both CPTAC (`omics_de`) and TCGA-KIRC (`tcga_de`), `ccrcc.verify.Verifier` catches `19/19` (`100%` `[83.2–100%]`) of `sign`, `magnitude`, `significance`, and `swap_gene`, and abstains cleanly (`19/19`) on `drop` — **but catches `0/19` (`0.0%` `[0.0–16.8%]`) of `stale_undue_generalization`** (TCGA-KIRC substituted for CPTAC while shifting top-5 from `[UMOD, SLC12A1, AQP2, KNG1, ALDOB]` to `[UMOD, AQP2, KNG1, SLC12A1, CA9]`). UC's M39 `cohort_scope_mismatch()` rule does **not** automatically transfer to ccRCC until ported.

### 4.6 `B12-M55` — Arm A (Deterministic) vs Arm B (Single Agent) vs Arm C (Multi-Agent Team)
- **UC (`k = 14`):** Arm A `target profile M14` selects `3/14` clinical targets (`7/14` composition-confounded `<50%` retained, `$0`, `0 min`); Arm B single-agent `2026-11-10` selects `4/14` clinical (`10/14` composition-confounded, `~$0.41`); Arm C multi-agent team `2026-11-10` selects mean `4.0/14` clinical (`12.0/14` composition-confounded, `~$4.79`, internal Jaccard `0.9111`).
- **ccRCC (`k = 12`):** Arm A `target` selects `1/12` clinical (`0/12` purity-confounded).
- Agents add structured provenance-checked multi-omic synthesis and catch certain biological confounders (e.g., `VWF` in ccRCC), **not** a large guaranteed recall jump over the deterministic ranking.

---

## 5. Interactive Figures (Generated from Machine-Readable JSONs)

- [fig1_m49_ap_comparators.html](figures/fig1_m49_ap_comparators.html) — `B12-M49` tie-aware AP comparators with 95 % CIs (UC & ccRCC separated by universe; circular comparators highlighted).
- [fig2_m51_reidentification.html](figures/fig2_m51_reidentification.html) — `B12-M51`/`M52`/`M53` pilot vs confirmatory `n=40` paired pharmacological re-identification across diseases & models.
- [fig3_m50_map_independence.html](figures/fig3_m50_map_independence.html) — `B12-M50` within-same-map vs between-different-maps Jaccard across 5 new independent maps.
- [fig4_m54_decision_shift.html](figures/fig4_m54_decision_shift.html) — `B12-M54` decision shift across blinding conditions & direct same-map drug-visibility contrast.
- [fig5_m55_arms_comparison.html](figures/fig5_m55_arms_comparison.html) — `B12-M55` Arm A vs Arm B vs Arm C clinical-target share and composition-confounding share.
- [fig6_m52_fault_transfer.html](figures/fig6_m52_fault_transfer.html) — `B12-M52` deterministic fault-detection transfer (UC post-M39 vs unported ccRCC Verifier).

---

## 6. Exact Runnable Commands

```powershell
# 1. Run full offline verification suite (Block 12 + metrics + engine + coverage)
uv run pytest -q tests/test_block12.py tests/test_evaluate_metrics.py tests/test_engine.py tests/test_coverage_declarations.py

# 2. Recompute all offline audits (M49, M50 audit/maps, M51 panels, M52 ccRCC faults, M55 arms, M56 human pack, M57 rights/bundle)
uv run python -m ucatlas.block12.reconcile_m49
uv run python -m ucatlas.block12.audit_m36_m50
uv run python -m ucatlas.block12.panel_m51
uv run python -m ucatlas.block12.ccrcc_faults_m52
uv run python -m ucatlas.block12.arms_m55
uv run python -m ucatlas.block12.human_pack_m56
uv run python -m ucatlas.block12.rights_release_m57
# (the stored audit `artifacts/m57_rights_and_bundle_audit.json` is the Block 12 snapshot and says that the ccRCC repository had no LICENSE; it has one since 2026-12-24)

# 3. Resume OpenAI Codex (gpt-6.3-astra) live cells after ChatGPT Plus quota resets (20:40 CET)
#    All completed Claude & UC Codex calls are cached; only remaining Codex calls will execute:
uv run python -m ucatlas.block12.run_live_experiments --phase all --provider all

# 4. Regenerate all 6 interactive Plotly figures from updated JSONs
uv run python -m ucatlas.block12.figures_b12
```

---

## 7. Variable Dictionary (Machine-Readable JSON Artifacts)

- `m49_benchmark_reconciliation.json`: `ap` (tie-aware step-function Average Precision), `ap_ci95` (stratified paired bootstrap 95 % CI, `B=2000`, `seed=42`), `p_holm` / `p_bh` (Holm-Bonferroni / Benjamini-Hochberg adjusted two-sided p-values), `recall_at_k.{min_hits,max_hits,tie_at_cutoff}` (exact tie bounds at cutoff `k`), `family_cluster_bootstrap_sensitivity` (HGNC gene-family cluster bootstrap).
- `m51_m52_reid_results.json`: `visible_rate` / `blinded_rate` (top-1 exact symbol match rate), `transitions.{both_correct, visible_only_correct_b, blinded_only_correct_c, both_wrong}` (2×2 paired contingency counts), `paired_diff_visible_minus_blinded` & `paired_diff_95_ci` (paired proportion difference), `mcnemar_exact_p_two_sided` (exact binomial McNemar p-value).
- `m50_m54_decision_results.json`: `within_same_map_mean_jaccard` vs `between_different_maps_mean_jaccard` (`delta_within_minus_between`), `mean_rbo` (finite-depth normalized Rank-Biased Overlap, `p=0.8`), `mean_shared_kendall_tau` (Kendall's τ on shared genes, requires `≥3` shared), `direct_paired_m54_drugs_visible_vs_blinded_same_map` (same-map paired contrast).
- `m52_ccrcc_fault_audit.json`: `caught_by_ccrcc_verifier.{k,n,rate,wilson_95_ci}`, `stale_shifts_top5_ranking`.

---

## 8. Claim → Evidence → File → Test → Limitation Matrix

| Claim | Quantitative Evidence | Source File | Automated Test | Primary Limitation |
|---|---|---|---|---|
| UC M14 / no-ligand multi-omic profile beats single-layer comparators without ligand circularity | `0.0654` vs `0.0064` (`ΔAP +0.0590`, Holm `p=0.0`, exact match vs published JSON `max_abs_diff=0.0`) | [m49_benchmark_reconciliation.json](artifacts/m49_benchmark_reconciliation.json) | `test_m49_reconciliation_artifact_matches_uc_historical_values`, `test_ap_ties_and_permutation_invariance` | Retrospective Open Targets labels; unlabeled genes are untested, not proven negatives; `10.20×` applies only to this ratio |
| Legacy ccRCC `outcomes.py` `1e-9` noise hid a 5,301-gene tie block; 3/6 post-2016 temporal genes share PARP drugs | Clean `predicted tractability` Recall@100 = `0–72/75` (legacy `1/75`); `PARP1/2` share 4 identical ChEMBL drugs, `PARP3` shares `CHEMBL521686` | [m49_benchmark_reconciliation.json](artifacts/m49_benchmark_reconciliation.json) | `test_m49_reconciliation_artifact_matches_uc_historical_values` | Small temporal positive count (`n=6` raw, `4` mechanisms, `3` non-PARP) limits statistical power |
| M36's repeated `0.3555` was exact arithmetic (`16/45`), and blinded selections are independent of blinding-map seed | Exact `(8/20 + 7/21 + 7/21)/3 = 16/45`; 5 new maps `Δ(within−between) = +0.0100` (UC) and `+0.0345` (ccRCC) | [m50_historical_m36_audit.json](artifacts/m50_historical_m36_audit.json), [m50_m54_decision_results.json](artifacts/m50_m54_decision_results.json) | `test_m36_exact_arithmetic_explains_0_3555`, `test_blinding_map_bijection_and_numeric_invariance`, `test_block12_live_and_audit_artifacts_integrity` | Codex mirror of 5-map decision matrix still pending quota reset |
| Drug names drive entity re-identification across diseases and LLM families; pseudonymizing drugs collapses re-ID | UC Claude `10/20→1/20` (`p=0.0117`); UC GPT `13/20→1/20` (`p=0.000488`); ccRCC Claude `16/20→0/20` (`p=3.1e-5`); no-drug controls `0/60→0/60` | [m51_m52_reid_results.json](artifacts/m51_m52_reid_results.json) | `test_mcnemar_exact_and_rbo_and_agreement_metrics`, `test_block12_live_and_audit_artifacts_integrity` | `ccrcc__gpt-6.3-astra` blocked by ChatGPT Plus limit at batch 2/8 (resumable); zero-tool auditor isolates dossier leakage, not full web-search re-ID |
| Re-identification does not automatically equal decision shift; gene blinding reveals both useful biological priors (`VWF`) and bias | Direct same-map drug blinding `J=0.6970` (UC), `0.6714` (ccRCC); gene blinding in ccRCC shifts `0.7172→0.4801` (`VWF` `0/3→14/15`, `PNCK` `3/3→0/15`) | [m50_m54_decision_results.json](artifacts/m50_m54_decision_results.json) | `test_block12_live_and_audit_artifacts_integrity` | Frozen 30-gene dossier isolates decision policy from open-ended MCP retrieval; Codex mirror pending quota reset |
| UC's M39 `stale` catch rate does NOT auto-transfer to ccRCC | `ccrcc.verify.Verifier` catches `19/19` sign/mag/sig/swap, `0/19` (`[0–16.8%]`) `stale_undue_generalization` (TCGA→CPTAC) | [m52_ccrcc_fault_audit.json](artifacts/m52_ccrcc_fault_audit.json) | `test_block12_live_and_audit_artifacts_integrity` | Deterministic probe on 19 dual-cohort genes; `cohort_scope_mismatch()` not yet ported to ccRCC (by design in read-only Block 12) |
| Multi-agent synthesis adds provenance-checked interpretation, not guaranteed recall gain over deterministic ranking | UC Arm A `3/14` clinical (`$0`) vs Arm C `4.0/14` clinical (`~$4.79`), with higher composition-confounding share (`12/14` vs `7/14`) | [m55_agent_arms_comparison.json](artifacts/m55_agent_arms_comparison.json) | `test_block12_live_and_audit_artifacts_integrity` | Compares archived UC/ccRCC baselines and runs; prospective wet-lab and human validation remain absent |
| Independent blinded human evaluation pack & agreement pipeline are ready without fabricating scores | `45` blinded cases (`24` UC + `16` ccRCC + `5` enrichment), private key separated, synthetic agreement test `κ=0.8669` | [human_validation_pack/](human_validation_pack/RUBRIC_AND_INSTRUCTIONS.md) | `test_mcnemar_exact_and_rbo_and_agreement_metrics`, `test_block12_live_and_audit_artifacts_integrity` | **External human ratings not yet collected (`pendiente externo`)** |
| Clean minimal release bundle passes secret scan (`0` hits) and excludes P0 third-party assets | `25` files, `0` secret hits, stripped HTML, excludes GSE189184 H&E, verbatim PubMed quotes, AlphaGenome, session logs, reverse keys | [m57_rights_and_bundle_audit.json](artifacts/m57_rights_and_bundle_audit.json), [CITATION.cff](../../CITATION.cff) | `test_block12_live_and_audit_artifacts_integrity` | **Author decision pending** on `ccrcc-graphrag` licence, P0 HTML policy, and Zenodo/OSF upload |

---

## 9. Supporting Documents

- [protocol.md](protocol.md) / [protocol.json](protocol.json) — Pre-execution frozen statistical & experimental protocol (`105c708`).
- [literature-and-manuscript.md](literature-and-manuscript.md) — Verified primary 2026 literature bibliography (8 primary papers + RABBITS/EHR context), comparison table, and manuscript framing proposal.
- [test-report.md](test-report.md) — Full test commands, real outputs, errors fixed, secret scan, and `kg.sqlite` integrity checks.
- [human_validation_pack/RUBRIC_AND_INSTRUCTIONS.md](human_validation_pack/RUBRIC_AND_INSTRUCTIONS.md) — Blinded domain-expert evaluation rubric and scoring sheet.
