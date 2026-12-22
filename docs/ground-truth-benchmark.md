# Ground-Truth Target Recovery Benchmark (UC & UC/IBD)

- **Generated (UTC):** `2026-12-22T18:37:09.113179+00:00`
- **Method:** `ground_truth_recovery_v1 (tie-aware step AP + midrank AUROC + paired stratified bootstrap + Fisher/McNemar)` (`B=2000`, `seed=42`)
- **Non-circularity note:** Profiles containing literature or clinical drug history (`convergence v1`, `tractability alone`) are flagged as **partly circular**; primary methodological evaluation uses **`target profile without tractability`**, **`target profile, tractability without ligand history`**, and **`target profile (M14)`** compared against **`expression alone`**, **`genetics alone`**, and the random baseline.

## 1. FEV Framing (Pham & Hy 2026)

- **Function:** Multi-omic ranking + LangGraph/MCP query & verification architecture; calibrated slot abstention.
- **Evidence:** Strongest axis: SHA-256 provenance, stale-evidence invalidation, deterministic claim/number/direction checks (37/48 direction sabotage, 0 FP on 140 statements).
- **Validation:** Retrospective clinical target recovery (this benchmark) + strictly dated `2016`/`2020` temporal holdout with frozen inputs (`docs/temporal-holdout.md`, M19–M20) + MCP tool fault-injection harness (`docs/fault-injection.md`, M21) + epistemic blinding harness (`docs/epistemic-blinding.md`, M22) + cross-cohort replication (PROTECT/RISK) + second indication software portability (ccRCC) + content-hashed experimental pre-registration of the 16 decision targets (`preregistration.json`, `docs/preregistration.md`, M23); prospective wet-lab and clinical validation remain absent (and live Claude Code M21/M22 runs + external Zenodo/OSF DOI deposit remain pending author execution).

## 2. Explicit Ground-Truth Reference Sets

| Reference set | Positives | Universe (`N`) | Excluded ambiguous | Random baseline AP |
|---|---:|---:|---:|---:|
| `uc_approved_full_universe` | 19 | 26,551 | 0 | 0.000716 |
| `uc_approved_strict_negatives` | 19 | 25,371 | 1,180 | 0.000749 |
| `uc_clinical_full_universe` | 59 | 26,551 | 0 | 0.002222 |
| `uc_clinical_strict_negatives` | 59 | 25,411 | 1,140 | 0.002322 |
| `uc_ibd_approved_full_universe` | 23 | 26,551 | 0 | 0.000866 |
| `uc_ibd_clinical_full_universe` | 95 | 26,551 | 0 | 0.003578 |

## 3. UC Approved Targets — Full Scored Genome (`n=19`)

_Approved UC drug targets (Open Targets clinical precedence, <=5 targets/drug) vs all other scored genes_ (`N=26,551`, positives=`19`, random AP=`0.000716`).

| Profile | Circularity | AP (95% CI) | AUROC (95% CI) | Recall@25 | Recall@100 | Median rank |
|---|---|---:|---:|---:|---:|---:|
| convergence v1 (incl. literature + drugs) | high (partly circular against UC clinical targets) | 0.0185 [0.0097, 0.0432] | 0.937 [0.889, 0.975] | 0.000 | 0.158 | 731 |
| convergence without literature/tractability | low (omics + genetics only; retrospective data) | 0.0063 [0.0031, 0.0171] | 0.823 [0.691, 0.928] | 0.000 | 0.053 | 2030 |
| expression alone | low (8 bulk UC biopsy cohorts) | 0.0030 [0.0018, 0.0069] | 0.808 [0.709, 0.892] | 0.000 | 0.000 | 2838 |
| genetics alone | low (UC GWAS / eQTL / pQTL MR; retrospective) | 0.0292 [0.0007, 0.1585] | 0.563 [0.483, 0.645] | 0.105 | 0.105 | 13741 |
| tractability alone | high (clinical targets are druggable by construction) | 0.2088 [0.1775, 0.2533] | 0.999 [0.998, 0.999] | 0.275 | 1.000 | 46 |
| target profile (M14) | moderate (indirect ligand-history leakage via predicted tractability) | 0.0238 [0.0038, 0.1265] | 0.904 [0.862, 0.939] | 0.053 | 0.053 | 2160 |
| target profile without tractability | low (omics + cell/spatial + genetics only) | 0.0147 [0.0022, 0.1007] | 0.818 [0.722, 0.894] | 0.053 | 0.105 | 4067 |
| predicted tractability alone | moderate (druggability confounding; discrete tied buckets) | 0.0029 [0.0021, 0.0036] | 0.848 [0.769, 0.902] | 0.004 | 0.017 | 2648.5 |
| biomarker profile (M14) | low (expression/cell/activity features; not designed for target druggability) | 0.0047 [0.0025, 0.0111] | 0.819 [0.701, 0.917] | 0.000 | 0.000 | 1835 |
| target profile, tractability without ligand history | low-to-moderate (structural/sequence tractability only) | 0.0309 [0.0027, 0.1630] | 0.864 [0.810, 0.916] | 0.053 | 0.053 | 2484 |
| predicted tractability without ligand history, alone | low-to-moderate (discrete tied buckets; druggability confounding remains) | 0.0017 [0.0010, 0.0028] | 0.689 [0.582, 0.794] | 0.003 | 0.013 | 1983 |

**Paired bootstrap ΔAP comparisons:**

| Score A vs Score B | ΔAP (95% CI) | Two-sided bootstrap p |
|---|---:|---:|
| `target profile (M14)` vs `expression alone` | +0.0207 [+0.0006, +0.1236] | 0.0130 |
| `target profile (M14)` vs `genetics alone` | -0.0054 [-0.1105, +0.0659] | 0.9830 |
| `target profile without tractability` vs `expression alone` | +0.0117 [-0.0019, +0.0976] | 0.3220 |
| `target profile without tractability` vs `genetics alone` | -0.0145 [-0.1142, +0.0252] | 0.6940 |
| `target profile, tractability without ligand history` vs `expression alone` | +0.0279 [-0.0012, +0.1597] | 0.1610 |
| `convergence v1 (incl. literature + drugs)` vs `target profile (M14)` | -0.0053 [-0.0951, +0.0186] | 0.8820 |

## 4. UC Approved Targets — Medea-Style Strict Negatives (`n=19`)

_Approved UC drug targets vs strict negatives (no UC/IBD trials and ot_genetic == 0)_ (`N=25,371`, positives=`19`, random AP=`0.000749`).

| Profile | Circularity | AP (95% CI) | AUROC (95% CI) | Recall@25 | Recall@100 | Median rank |
|---|---|---:|---:|---:|---:|---:|
| convergence v1 (incl. literature + drugs) | high (partly circular against UC clinical targets) | 0.0257 [0.0131, 0.0598] | 0.944 [0.897, 0.979] | 0.000 | 0.158 | 525 |
| convergence without literature/tractability | low (omics + genetics only; retrospective data) | 0.0082 [0.0039, 0.0223] | 0.831 [0.697, 0.934] | 0.000 | 0.105 | 1694 |
| expression alone | low (8 bulk UC biopsy cohorts) | 0.0033 [0.0020, 0.0073] | 0.812 [0.713, 0.895] | 0.000 | 0.000 | 2621 |
| genetics alone | low (UC GWAS / eQTL / pQTL MR; retrospective) | 0.1585 [0.0007, 0.3163] | 0.579 [0.500, 0.658] | 0.159 | 0.161 | 12687.5 |
| tractability alone | high (clinical targets are druggable by construction) | 0.3800 [0.3065, 0.4872] | 0.999 [0.999, 1.000] | 0.500 | 1.000 | 25.5 |
| target profile (M14) | moderate (indirect ligand-history leakage via predicted tractability) | 0.0616 [0.0050, 0.1762] | 0.915 [0.877, 0.948] | 0.053 | 0.158 | 1723 |
| target profile without tractability | low (omics + cell/spatial + genetics only) | 0.0586 [0.0027, 0.1732] | 0.830 [0.735, 0.904] | 0.053 | 0.105 | 3507 |
| predicted tractability alone | moderate (druggability confounding; discrete tied buckets) | 0.0033 [0.0024, 0.0040] | 0.854 [0.775, 0.907] | 0.005 | 0.019 | 2385 |
| biomarker profile (M14) | low (expression/cell/activity features; not designed for target druggability) | 0.0052 [0.0028, 0.0125] | 0.823 [0.706, 0.920] | 0.000 | 0.053 | 1663 |
| target profile, tractability without ligand history | low-to-moderate (structural/sequence tractability only) | 0.0589 [0.0035, 0.1708] | 0.877 [0.826, 0.926] | 0.053 | 0.105 | 2020 |
| predicted tractability without ligand history, alone | low-to-moderate (discrete tied buckets; druggability confounding remains) | 0.0018 [0.0010, 0.0031] | 0.693 [0.587, 0.799] | 0.004 | 0.015 | 1792.5 |

**Paired bootstrap ΔAP comparisons:**

| Score A vs Score B | ΔAP (95% CI) | Two-sided bootstrap p |
|---|---:|---:|
| `target profile (M14)` vs `expression alone` | +0.0583 [+0.0017, +0.1713] | 0.0030 |
| `target profile (M14)` vs `genetics alone` | -0.0969 [-0.2480, +0.0085] | 0.2690 |
| `target profile without tractability` vs `expression alone` | +0.0553 [-0.0012, +0.1693] | 0.1860 |
| `target profile without tractability` vs `genetics alone` | -0.0999 [-0.2508, +0.0041] | 0.2690 |
| `target profile, tractability without ligand history` vs `expression alone` | +0.0556 [-0.0004, +0.1661] | 0.0710 |
| `convergence v1 (incl. literature + drugs)` vs `target profile (M14)` | -0.0359 [-0.1329, +0.0256] | 0.6830 |

## 5. UC Phase 2+ Clinical Targets — Full Scored Genome (`n=59`)

_UC Phase 2+ (>=2 trials or approved, <=5 targets/drug) targets vs all other scored genes_ (`N=26,551`, positives=`59`, random AP=`0.002222`).

| Profile | Circularity | AP (95% CI) | AUROC (95% CI) | Recall@25 | Recall@100 | Median rank |
|---|---|---:|---:|---:|---:|---:|
| convergence v1 (incl. literature + drugs) | high (partly circular against UC clinical targets) | 0.0614 [0.0259, 0.1279] | 0.874 [0.832, 0.914] | 0.051 | 0.169 | 1108 |
| convergence without literature/tractability | low (omics + genetics only; retrospective data) | 0.0356 [0.0105, 0.0836] | 0.775 [0.708, 0.843] | 0.034 | 0.085 | 2801 |
| expression alone | low (8 bulk UC biopsy cohorts) | 0.0108 [0.0065, 0.0206] | 0.763 [0.698, 0.825] | 0.013 | 0.051 | 3454 |
| genetics alone | low (UC GWAS / eQTL / pQTL MR; retrospective) | 0.0183 [0.0034, 0.0712] | 0.559 [0.517, 0.610] | 0.051 | 0.068 | 13741 |
| tractability alone | high (clinical targets are druggable by construction) | 0.2291 [0.1478, 0.3238] | 0.794 [0.726, 0.862] | 0.163 | 0.593 | 46 |
| target profile (M14) | moderate (indirect ligand-history leakage via predicted tractability) | 0.0618 [0.0176, 0.1348] | 0.845 [0.800, 0.886] | 0.102 | 0.119 | 2915 |
| target profile without tractability | low (omics + cell/spatial + genetics only) | 0.0540 [0.0125, 0.1262] | 0.739 [0.675, 0.805] | 0.068 | 0.136 | 4955 |
| predicted tractability alone | moderate (druggability confounding; discrete tied buckets) | 0.0081 [0.0064, 0.0096] | 0.816 [0.764, 0.860] | 0.004 | 0.016 | 2648.5 |
| biomarker profile (M14) | low (expression/cell/activity features; not designed for target druggability) | 0.0164 [0.0090, 0.0356] | 0.786 [0.726, 0.845] | 0.017 | 0.051 | 3516 |
| target profile, tractability without ligand history | low-to-moderate (structural/sequence tractability only) | 0.0654 [0.0158, 0.1377] | 0.826 [0.776, 0.869] | 0.102 | 0.119 | 3646 |
| predicted tractability without ligand history, alone | low-to-moderate (discrete tied buckets; druggability confounding remains) | 0.0064 [0.0047, 0.0084] | 0.731 [0.671, 0.789] | 0.004 | 0.015 | 1983 |

**Paired bootstrap ΔAP comparisons:**

| Score A vs Score B | ΔAP (95% CI) | Two-sided bootstrap p |
|---|---:|---:|
| `target profile (M14)` vs `expression alone` | +0.0510 [+0.0088, +0.1186] | 0.0000 |
| `target profile (M14)` vs `genetics alone` | +0.0435 [-0.0075, +0.0955] | 0.0840 |
| `target profile without tractability` vs `expression alone` | +0.0432 [+0.0027, +0.1112] | 0.0110 |
| `target profile without tractability` vs `genetics alone` | +0.0357 [-0.0124, +0.0857] | 0.1410 |
| `target profile, tractability without ligand history` vs `expression alone` | +0.0546 [+0.0071, +0.1231] | 0.0000 |
| `convergence v1 (incl. literature + drugs)` vs `target profile (M14)` | -0.0004 [-0.0406, +0.0285] | 0.9190 |

## 6. UC/IBD Approved Targets — Full Scored Genome

_Approved UC/IBD drug targets (<=5 targets/drug) vs all other scored genes_ (`N=26,551`, positives=`23`, random AP=`0.000866`).

| Profile | Circularity | AP (95% CI) | AUROC (95% CI) | Recall@25 | Recall@100 | Median rank |
|---|---|---:|---:|---:|---:|---:|
| convergence v1 (incl. literature + drugs) | high (partly circular against UC clinical targets) | 0.0159 [0.0077, 0.0381] | 0.877 [0.787, 0.949] | 0.000 | 0.130 | 769 |
| convergence without literature/tractability | low (omics + genetics only; retrospective data) | 0.0057 [0.0028, 0.0151] | 0.776 [0.651, 0.883] | 0.000 | 0.043 | 2600 |
| expression alone | low (8 bulk UC biopsy cohorts) | 0.0029 [0.0018, 0.0063] | 0.762 [0.657, 0.855] | 0.000 | 0.000 | 3375 |
| genetics alone | low (UC GWAS / eQTL / pQTL MR; retrospective) | 0.0244 [0.0009, 0.1311] | 0.549 [0.483, 0.617] | 0.087 | 0.087 | 13741 |
| tractability alone | high (clinical targets are druggable by construction) | 0.1912 [0.1298, 0.2536] | 0.933 [0.866, 0.999] | 0.239 | 0.870 | 46 |
| target profile (M14) | moderate (indirect ligand-history leakage via predicted tractability) | 0.0203 [0.0036, 0.1070] | 0.882 [0.842, 0.921] | 0.043 | 0.043 | 2725 |
| target profile without tractability | low (omics + cell/spatial + genetics only) | 0.0125 [0.0021, 0.0875] | 0.769 [0.673, 0.856] | 0.043 | 0.087 | 5087 |
| predicted tractability alone | moderate (druggability confounding; discrete tied buckets) | 0.0037 [0.0028, 0.0044] | 0.857 [0.792, 0.901] | 0.004 | 0.017 | 2648.5 |
| biomarker profile (M14) | low (expression/cell/activity features; not designed for target druggability) | 0.0045 [0.0025, 0.0104] | 0.791 [0.689, 0.882] | 0.000 | 0.000 | 2602 |
| target profile, tractability without ligand history | low-to-moderate (structural/sequence tractability only) | 0.0261 [0.0027, 0.1372] | 0.844 [0.796, 0.893] | 0.043 | 0.043 | 4416 |
| predicted tractability without ligand history, alone | low-to-moderate (discrete tied buckets; druggability confounding remains) | 0.0022 [0.0013, 0.0037] | 0.708 [0.599, 0.816] | 0.004 | 0.014 | 1983 |

**Paired bootstrap ΔAP comparisons:**

| Score A vs Score B | ΔAP (95% CI) | Two-sided bootstrap p |
|---|---:|---:|
| `target profile (M14)` vs `expression alone` | +0.0174 [+0.0007, +0.1042] | 0.0010 |
| `target profile (M14)` vs `genetics alone` | -0.0041 [-0.0894, +0.0515] | 0.9730 |
| `target profile without tractability` vs `expression alone` | +0.0096 [-0.0015, +0.0855] | 0.3210 |
| `target profile without tractability` vs `genetics alone` | -0.0119 [-0.0917, +0.0257] | 0.6850 |
| `target profile, tractability without ligand history` vs `expression alone` | +0.0232 [-0.0006, +0.1339] | 0.1360 |
| `convergence v1 (incl. literature + drugs)` vs `target profile (M14)` | -0.0044 [-0.0793, +0.0161] | 0.9010 |

## 7. UC/IBD Phase 2+ Clinical Targets — Full Scored Genome

_UC/IBD Phase 2+ (>=2 trials or approved, <=5 targets/drug) targets vs all other scored genes_ (`N=26,551`, positives=`95`, random AP=`0.003578`).

| Profile | Circularity | AP (95% CI) | AUROC (95% CI) | Recall@25 | Recall@100 | Median rank |
|---|---|---:|---:|---:|---:|---:|
| convergence v1 (incl. literature + drugs) | high (partly circular against UC clinical targets) | 0.0722 [0.0346, 0.1270] | 0.804 [0.757, 0.850] | 0.053 | 0.137 | 2476 |
| convergence without literature/tractability | low (omics + genetics only; retrospective data) | 0.0436 [0.0156, 0.0862] | 0.717 [0.654, 0.777] | 0.032 | 0.074 | 3690 |
| expression alone | low (8 bulk UC biopsy cohorts) | 0.0144 [0.0095, 0.0248] | 0.707 [0.649, 0.764] | 0.008 | 0.042 | 4964 |
| genetics alone | low (UC GWAS / eQTL / pQTL MR; retrospective) | 0.0146 [0.0046, 0.0494] | 0.541 [0.509, 0.578] | 0.032 | 0.053 | 13741 |
| tractability alone | high (clinical targets are druggable by construction) | 0.1692 [0.1091, 0.2469] | 0.697 [0.649, 0.745] | 0.110 | 0.400 | 13423.5 |
| target profile (M14) | moderate (indirect ligand-history leakage via predicted tractability) | 0.0661 [0.0265, 0.1234] | 0.833 [0.803, 0.863] | 0.074 | 0.095 | 4034 |
| target profile without tractability | low (omics + cell/spatial + genetics only) | 0.0557 [0.0162, 0.1108] | 0.683 [0.631, 0.739] | 0.053 | 0.095 | 5696 |
| predicted tractability alone | moderate (druggability confounding; discrete tied buckets) | 0.0141 [0.0123, 0.0159] | 0.838 [0.802, 0.869] | 0.004 | 0.016 | 2648.5 |
| biomarker profile (M14) | low (expression/cell/activity features; not designed for target druggability) | 0.0220 [0.0135, 0.0409] | 0.725 [0.667, 0.782] | 0.011 | 0.063 | 4276 |
| target profile, tractability without ligand history | low-to-moderate (structural/sequence tractability only) | 0.0576 [0.0210, 0.1121] | 0.813 [0.778, 0.846] | 0.074 | 0.095 | 4872 |
| predicted tractability without ligand history, alone | low-to-moderate (discrete tied buckets; druggability confounding remains) | 0.0123 [0.0097, 0.0151] | 0.768 [0.720, 0.813] | 0.004 | 0.017 | 1983 |

**Paired bootstrap ΔAP comparisons:**

| Score A vs Score B | ΔAP (95% CI) | Two-sided bootstrap p |
|---|---:|---:|
| `target profile (M14)` vs `expression alone` | +0.0516 [+0.0136, +0.1020] | 0.0000 |
| `target profile (M14)` vs `genetics alone` | +0.0515 [+0.0120, +0.0909] | 0.0080 |
| `target profile without tractability` vs `expression alone` | +0.0413 [+0.0034, +0.0902] | 0.0130 |
| `target profile without tractability` vs `genetics alone` | +0.0411 [+0.0039, +0.0799] | 0.0350 |
| `target profile, tractability without ligand history` vs `expression alone` | +0.0432 [+0.0088, +0.0920] | 0.0000 |
| `convergence v1 (incl. literature + drugs)` vs `target profile (M14)` | +0.0061 [-0.0216, +0.0323] | 0.5580 |

## 8. Archived Agent Runs (Multi-Agent Team vs Single-Agent Ablation)

| Run | k nominated | UC Approved hits (P@k / R@k, Fisher p) | UC Clinical hits (P@k / R@k, Fisher p) |
|---|---:|---|---|
| `multi_agent_team_rep0` (`2026-11-10`) | 14 | 2 (0.14 / 0.105, p=4.4e-05) | 4 (0.29 / 0.068, p=0) |
| `multi_agent_team_rep1` (`2026-11-10_rep1`) | 14 | 2 (0.14 / 0.105, p=4.4e-05) | 4 (0.29 / 0.068, p=0) |
| `multi_agent_team_rep2` (`2026-11-10_rep2`) | 14 | 2 (0.14 / 0.105, p=4.4e-05) | 4 (0.29 / 0.068, p=0) |
| `single_agent` (`2026-11-10_single`) | 14 | 3 (0.21 / 0.158, p=0) | 5 (0.36 / 0.085, p=0) |
| `final_2026_11_28_excludes_approved_uc_by_design` (`2026-11-28`) | 16 | 0 (0.00 / 0.000, p=1) | 0 (0.00 / 0.000, p=1) |
| `team_consensus (>=2/3 reps)` | 14 | 2 (0.14 / 0.105, p=4.4e-05) | 4 (0.29 / 0.068, p=0) |

- **Paired McNemar (team consensus vs single-agent on UC clinical targets):** team-only hits=['JAK2'] (`b=1`), single-only hits=['ITGB7', 'TNF'] (`c=2`), exact two-sided `p=1.0`.
- **Statistical honesty note:** Archived architecture ablation has n=3 multi-agent runs vs n=1 single-agent run; underpowered to claim superior biological accuracy, supporting only cost/runtime efficiency at comparable verification quality.
- **Why `2026-11-28` has 0 approved UC targets:** The final 4-list decision protocol explicitly excludes already-approved UC drug targets (`first_in_class`, `known`, `repurposing`, `genetic`).

## 9. 2026 Literature Context

- Sui et al. 2026 (Medea, bioRxiv 10.64898/2026.01.16.696667): multi-step omics agent benchmarked with positive/negative targets and calibrated abstention.
- Rajdeo et al. 2026 (LungChat, bioRxiv 10.64898/2026.08.08.743577): hierarchical supervisor ablation and DART cell-type perturbation directionality.
- Pham & Hy 2026 (arXiv:2607.27556): survey of 109 agentic systems proposing the FEV (Function, Evidence, Validation) evaluation framework.
