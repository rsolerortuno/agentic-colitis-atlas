# Phase 2 · Ranking statistics audit (`evaluate.py`)

Method version: `phase2_tie_aware_ap_v1` (recomputed from frozen local `data/processed/` and `data/raw/` on `uc-graphrag`).

## 1. Population, comparators & statistical protocol

- **Primary universe:** `N = 26,551` HGNC-resolved human genes with at least one measurement (`n = 59` UC clinical targets, phase >= 2 with >= 2 trials or approval and drugs with <= 5 targets; prevalence `0.2222%`). Each clinical target corresponds to `1.69` percentage points of `Recall@100`.
- **Retrospective temporal subsets (inputs NOT frozen at cutoffs; not prospective predictions):**
  - `temporal_holdout` (first UC trial >= 2018): `n = 4`, `N = 26,496` (prevalence `0.0151%`) — **descriptive only**.
  - `temporal_wide` (first UC trial >= 2016): `n = 20`, `N = 26,460` (prevalence `0.0756%`) — **exploratory retrospective**.
- **Unlabeled genes:** Genes without a UC clinical label are **untested**, not confirmed negatives.
- **Primary metric:** Tie-aware step-function **Average Precision (AP)** grouping identical scores by threshold (matches `sklearn.metrics.average_precision_score`), distinct from trapezoidal PR-AUC (which linearly interpolates across tied/sparse thresholds and overestimates precision; e.g., for all-tied scores at 30% prevalence, step AP = `0.30` while trapezoidal PR-AUC = `0.65`).
- **Secondary metrics:** Midrank AUROC (Mann-Whitney U), tie-aware `Recall@100` (exact counts; reporting `[min, max]` and exact proportional expectation when a tie straddles position 100), and midrank median rank.
- **Uncertainty & paired contrasts:** Stratified paired bootstrap (`2,000` replicates, `seed = 42`) resampling identical positive and unlabeled gene indices across all 11 scores simultaneously (preserving exact prevalence). Note: genes within shared pathways or cohorts are not fully independent.
  - **Bootstrap sensitivity (`target profile (M14)` AP 95% CI on UC clinical targets):**
    - Primary stratified (`seed = 42`): `[0.0176, 0.1348]`
    - Unstratified full-universe bootstrap (`seed = 42`): `[0.0173, 0.1360]` (paired ΔAP vs expression: `[+0.0093, +0.1198]`)
    - Alternate stratified seed (`seed = 142`): `[0.0180, 0.1348]`

## 2. Pre-specified paired ΔAP comparisons

### Primary: UC clinical targets (`n = 59`, `N = 26,551`, prevalence `0.0022`)

| Comparator (A vs B) | AP (A) | AP (B) | ΔAP (A − B) | 95% paired CI | Two-sided p |
|---|---:|---:|---:|---:|---:|
| `target profile (M14)` vs `expression alone` | 0.0618 | 0.0108 | +0.0510 | [+0.0088, +0.1186] | < 0.001 |
| `target profile (M14)` vs `predicted tractability alone` | 0.0618 | 0.0081 | +0.0537 | [+0.0097, +0.1260] | < 0.001 |
| `target profile (M14)` vs `target profile without tractability` | 0.0618 | 0.0540 | +0.0078 | [-0.0166, +0.0286] | 0.390 |
| `target profile (no ligand history)` vs `predicted tractability (no ligand history) alone` | 0.0654 | 0.0064 | +0.0590 | [+0.0095, +0.1312] | < 0.001 |
| `convergence v1 (incl. lit + drugs)` vs `convergence without lit/tractability` | 0.0614 | 0.0356 | +0.0258 | [+0.0122, +0.0568] | < 0.001 |
| `convergence v1 (incl. lit + drugs)` vs `target profile (M14)` | 0.0614 | 0.0618 | -0.0004 | [-0.0406, +0.0285] | 0.919 |

### Exploratory retrospective: First UC trial >= 2016 (`n = 20`, `N = 26,460`, prevalence `0.0008`)

| Comparator (A vs B) | AP (A) | AP (B) | ΔAP (A − B) | 95% paired CI | Two-sided p |
|---|---:|---:|---:|---:|---:|
| `target profile (M14)` vs `expression alone` | 0.0120 | 0.0029 | +0.0091 | [+0.0005, +0.0479] | 0.010 |
| `target profile (M14)` vs `predicted tractability alone` | 0.0120 | 0.0023 | +0.0096 | [+0.0000, +0.0509] | 0.050 |
| `target profile (M14)` vs `target profile without tractability` | 0.0120 | 0.0135 | -0.0015 | [-0.0500, +0.0166] | 0.966 |
| `target profile (no ligand history)` vs `predicted tractability (no ligand history) alone` | 0.0088 | 0.0027 | +0.0061 | [-0.0006, +0.0339] | 0.104 |
| `convergence v1 (incl. lit + drugs)` vs `convergence without lit/tractability` | 0.0117 | 0.0080 | +0.0037 | [-0.0059, +0.0285] | 0.329 |
| `convergence v1 (incl. lit + drugs)` vs `target profile (M14)` | 0.0117 | 0.0120 | -0.0003 | [-0.0249, +0.0272] | 0.964 |

**Key takeaway:** Under AUROC, discrete `predicted tractability alone` (`0.816`) appeared close to `target profile (M14)` (`0.845`). Under tie-aware AP, `predicted tractability alone` collapses to `0.0081` because `5,296` genes share the top discrete bucket, whereas `target profile (M14)` (`AP = 0.0618`, and `0.0654` after removing ligand history) outperforms both `predicted tractability alone` and `expression alone` (`0.0108`) by 6x–10x with 95% paired CIs well above zero.

## 3. Separate impact of legacy bugs (`af36c9c` vs corrected)

Two distinct tie-breaking bugs existed in `af36c9c`:
- **Bug A (noise on `only_*`):** Adding `rng(0) * 1e-9` broke ties before AUROC and AP. On `clinical_targets`, removing this noise changed `expression alone` AUROC by `-0.0146` (`0.778 -> 0.763`), `genetics alone` by `+0.0103` (`0.549 -> 0.559`), and `tractability alone` by `+0.0121` (`0.782 -> 0.794`). On descriptive `temporal_holdout` (`n = 4`), removing noise dropped `tractability alone` AUROC from `0.676` to `0.495` (chance — revealing a `+0.181` noise artifact on tied zeros).
- **Bug B (`lexsort` random tie-breaking at cutoff 100):** On discrete tractability scores, a single random draw hid massive tie groups straddling rank 100:

| Score (`clinical_targets`) | Legacy `1e-9` noise? | ΔAP (clean − noisy) | ΔAUROC (clean − noisy) | Tie at 100 (group size) | Legacy `R@100` hits | Clean + `lexsort` (seed 4) | Tie-aware `R@100` `[min, exp, max]` |
|---|---:|---:|---:|---|---:|---:|---|
| `expression alone` | yes | -0.001468 | -0.014574 | no (0) | 3 | 3 | `3` (exact) |
| `genetics alone` | yes | -0.000424 | +0.010277 | no (0) | 4 | 4 | `4` (exact) |
| `tractability alone` | yes | -0.009030 | +0.012101 | yes (204) | 35 | 35 | `35` (`[35, 35.0, 35]`) |
| `predicted tractability alone` | yes | +0.000164 | -0.003243 | **yes (5,296)** | 0 | 0 | **`[0, 0.93, 49]`** |
| `predicted tractability without ligand history, alone` | yes | -0.000366 | -0.001807 | **yes (3,965)** | 0 | 0 | **`[0, 0.91, 36]`** |

All six composite scores (`convergence v1`, `convergence without lit/tractability`, `target profile (M14)`, `target profile without tractability`, `biomarker profile (M14)`, `target profile without ligand history`) had neither legacy noise nor ties crossing rank 100 (`ΔAP = 0`, `ΔAUROC = 0`, exact `Recall@100`).

## 4. Source dependence & circularity matrix

| Score | Uses drug/ligand history? | Uses UC literature? | Circularity & confounding summary |
|---|---|---|---|
| `convergence v1 (incl. literature + drugs)` | Yes (direct clinical precedence + tractability) | Yes | High (partly circular against UC clinical targets) |
| `tractability alone` | Yes (direct clinical drug/ligand tractability) | Indirect | High (clinical targets are druggable by construction) |
| `target profile (M14)` | No direct UC drug history; predicted tractability includes ligand history | No | Moderate (indirect ligand-history reuse; tested via ablation below) |
| `predicted tractability alone` | Indirect (ligand history in predicted buckets) | Indirect | Moderate (druggability confounding + heavy ties: 5,296 genes tied at rank 100) |
| `target profile, tractability without ligand history` | No (ligand history removed) | No | Low-to-moderate (structural/sequence tractability only) |
| `predicted tractability without ligand history, alone` | No (ligand history removed) | No | Low-to-moderate (heavy ties: 3,965 genes tied at rank 100) |
| `target profile without tractability` | No | No | Low (omics + cell/spatial + genetics only) |
| `convergence without literature/tractability` | No | No | Low (omics + genetics only; retrospective) |
| `expression alone` | No | No | Low (8 bulk UC biopsy cohorts) |
| `genetics alone` | No | No | Low (UC GWAS / eQTL / pQTL MR; retrospective) |
| `biomarker profile (M14)` | No | No | Low (expression/cell/activity features; not designed for target druggability) |
