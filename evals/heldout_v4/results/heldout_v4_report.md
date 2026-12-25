# Independent external held-out validation of the V4 atlases (colitis and ccRCC)

Protocol locked 2026-12-24T17:58:47+00:00 (SHA-256 `ea5e8dd39ff8e407…`, before any held-out file was downloaded); seed 42, bootstrap B = 2000; cost 0 USD, no language model. This is an *independent external / orthogonal held-out validation* on public cohorts, not wet-laboratory validation. All results, including null and negative ones, are listed; every deviation from the written protocol is in `protocol/amendments.md`.

## 0. Summary of the results

- **Scale 1, tissue transcriptomics (layer 1).** The atlas effect agrees with the held-out cohorts: colitis RNA ρ = 0.83 (GSE243625, inflamed against control) and 0.77 (GSE128682, active against control); ccRCC RNA ρ = 0.86 (GSE126964), 0.81 (GSE167093, patients 102 and above), 0.68 (GSE66272). Non-inflamed mucosa against control (U2) and remission against control (U5) agree much less (0.15 and 0.33), as expected for a weak or absent disease signal.
- **Layer 2, proteomics.** ccRCC: ρ = 0.66 between the CPTAC protein effect and the Qu 2022 proteome (232 pairs). Colitis: ρ = 0.42 with the Schniers protein effect, but the PXD001608 proteome (10 against 10 individuals) has **1 protein with BH < 0.05 of 5,723**, so the strict replication rates of Scale 2 and Scale 3 are 0 there by construction and say nothing.
- **Layer 3.** Activity gradient (colitis) ρ = 0.65 and 0.60; grade and stage (ccRCC) ρ between 0.20 and 0.30; anti-TNF response (GSE14580, GSE12251) ρ about 0.3. **Survival (GSE29609, n = 39, exploratory) does not replicate and goes the other way: ρ = -0.32 [-0.34, -0.31] against the TCGA-KIRC hazard ratios, 38.7 % of genes with the same sign.**
- **P3 (genome-wide agreement).** The lower bound of ρ is above 0 in 22 of 22 atlas-reference × layer 1 and 2 contrast pairs.
- **P2 (colitis composition contrast on HPA).** Genes retained after composition adjustment (292) have a higher glandular-cell detection in colon IHC and a much higher epithelial/immune ratio than the 1,796 composition-confounded genes (Cliff's δ = 0.17 and 0.56); supported = True. In bulk RNA the same groups are not separated in a consistent direction (section 2.1): in GSE243625 the difference is small and its interval includes 0 in the three contrasts; in GSE128682 the confounded genes rise more in active colitis against control and against remission, and the retained genes more in remission against control.
- **P1 (did ccRCC V4 improve over V3 out of sample?).** At k = 100 in the four layer 1 and 2 contrasts: Convergence **no detectable difference** and Biomarker **no detectable difference** (no paired difference with Holm p < 0.05). At k = 500 (not primary) the differences are small and of both signs (section 3.3).
- **Scale 2.** In the six contrasts with a strong disease signal (U1, U4, R1 to R4) the strict replication rate of the top 100 of the omics-based comparators is 0.88 to 1.00, against 0.41 to 0.63 for all measured genes of the same contrast: the rankings select genes whose change repeats. Predicted tractability alone gives 0.49 to 0.68 (an expected rate over a tie block whose exact range is 0 to 1). The omics comparators differ little among themselves; Target profile has the lowest rate in 4 of the 6 contrasts (it carries a tractability term). In the weak-signal contrasts (U2, U5) the rates are 0.23 to 0.55 and in the activity, response, stage, grade and survival contrasts (U3, U6, U9, U10, R5 to R9) 0.00 to 0.99 (see the tables).
- **Scale 3 (descriptive, Wilson intervals are wide).** Colitis: in GSE243625 every frozen shortlist has all its measured genes replicating except Arm A k=14 · deterministic_expression_alone_top14 (13/14), Arm B single agent k=14 (12/13), Arm A k=20 · deterministic_expression_alone (19/20); in GSE128682 except Arm A k=14 · deterministic_expression_alone_top14 (13/14), Arm A k=14 · published_no_agent_shortlist_groupA (13/14), Arm A k=20 · deterministic_expression_alone (19/20). ccRCC: 10 to 12 genes replicate per Arm A or team shortlist in GSE126964 (of 11 to 12 measured) and 10 to 12 in GSE167093. In the PXD001608 proteome no shortlist can replicate (see above).

## 1. Cohorts and contrasts

| disease | id | cohort | layer | contrast | n (a) | n (b) | pairs | genes tested | genes BH < 0.05 |
|---|---|---|---|---|---|---|---|---|---|
| uc | U1 | GSE243625 | L1 | inflamed vs control | 15 | 15 | 0 | 15,615 | 6,653 |
| uc | U2 | GSE243625 | L1 | non-inflamed vs control | 15 | 15 | 0 | 15,618 | 5,760 |
| uc | U3 | GSE243625 | L3 | inflamed vs non-inflamed | 15 | 15 | 0 | 15,607 | 8,120 |
| uc | U4 | GSE128682 | L1 | active vs control | 14 | 16 | 0 | 19,367 | 10,255 |
| uc | U5 | GSE128682 | L1 | remission vs control | 14 | 16 | 0 | 19,358 | 6,642 |
| uc | U6 | GSE128682 | L3 | active vs remission | 14 | 14 | 0 | 19,364 | 7,057 |
| uc | U7 | PXD001608 | L2 | UC vs control (proteome) | 10 | 10 | 0 | 5,723 | 1 |
| uc | U9 | GSE14580 | L3 | non-responders vs responders at baseline (infliximab) | 16 | 8 | 0 | 18,998 | 0 |
| uc | U10 | GSE12251 | L3 | non-responders vs responders at baseline (infliximab) | 11 | 12 | 0 | 18,998 | 96 |
| ccrcc | R1 | GSE126964 | L1 | tumour vs normal (paired) | 55 | 11 | 11 | 15,996 | 8,511 |
| ccrcc | R2 | GSE167093 | L1 | tumour vs normal (paired) | 153 | 153 | 153 | 16,453 | 11,855 |
| ccrcc | R3 | GSE66272 | L1 | tumour vs normal (paired) | 26 | 27 | 26 | 17,023 | 8,827 |
| ccrcc | R4 | Qu2022 | L2 | tumour vs adjacent tissue (paired, protein) | 232 | 232 | 232 | 9,262 | 6,838 |
| ccrcc | R5 | GSE73731 | L3 | high vs low grade (G3-G4 vs G1-G2) | 144 | 112 | 0 | 17,023 | 4,861 |
| ccrcc | R6 | GSE73731 | L3 | stage III-IV vs I-II | 72 | 53 | 0 | 17,023 | 3,874 |
| ccrcc | R7 | GSE126964 | L3 | high vs low grade (G3-G4 vs G1-G2) | 17 | 37 | 0 | 16,010 | 1,858 |
| ccrcc | R8 | GSE126964 | L3 | T3 vs T1-T2 | 11 | 44 | 0 | 16,010 | 11 |
| ccrcc | R9 | GSE29609 | L3 | overall survival, Cox log HR per SD (exploratory, n = 39) | 39 | 17 | 0 | 17,081 | 1 |

Survival (R9): n = 39 patients; `n (b)` is the number of deaths; the Cox model is univariable and exploratory.

## 2. Scale 1 · genome-wide agreement

| disease | contrast | cohort | layer | atlas reference | genes | Spearman ρ | 95 % CI | same sign % (all) | same sign % (atlas-significant) | same sign % (externally significant) |
|---|---|---|---|---|---|---|---|---|---|---|
| uc | U1 | GSE243625 | L1 | meta_log2fc | 15,626 | 0.834 | [0.827, 0.840] | 81.7 | 93.5 | 96.0 |
| uc | U1 | GSE243625 | L1 | schniers_log2_ratio | 7,107 | 0.524 | [0.505, 0.544] | 67.4 | 75.7 | 79.3 |
| uc | U2 | GSE243625 | L1 | meta_log2fc | 15,626 | 0.148 | [0.133, 0.164] | 56.0 | 58.4 | 57.7 |
| uc | U2 | GSE243625 | L1 | schniers_log2_ratio | 7,107 | 0.054 | [0.028, 0.078] | 51.1 | 50.8 | 52.4 |
| uc | U3 | GSE243625 | L3 | meta_log2fc | 15,626 | 0.654 | [0.643, 0.665] | 72.1 | 83.1 | 83.4 |
| uc | U3 | GSE243625 | L3 | schniers_log2_ratio | 7,107 | 0.447 | [0.426, 0.467] | 65.5 | 73.9 | 71.0 |
| uc | U4 | GSE128682 | L1 | meta_log2fc | 19,365 | 0.770 | [0.762, 0.777] | 80.2 | 93.4 | 93.4 |
| uc | U4 | GSE128682 | L1 | schniers_log2_ratio | 7,214 | 0.579 | [0.561, 0.596] | 70.3 | 80.1 | 78.7 |
| uc | U5 | GSE128682 | L1 | meta_log2fc | 19,365 | 0.329 | [0.316, 0.342] | 61.5 | 67.7 | 74.6 |
| uc | U5 | GSE128682 | L1 | schniers_log2_ratio | 7,214 | 0.185 | [0.162, 0.207] | 56.5 | 59.9 | 62.2 |
| uc | U6 | GSE128682 | L3 | meta_log2fc | 19,365 | 0.601 | [0.590, 0.611] | 70.0 | 81.6 | 86.6 |
| uc | U6 | GSE128682 | L3 | schniers_log2_ratio | 7,214 | 0.517 | [0.497, 0.536] | 65.0 | 72.3 | 77.8 |
| uc | U7 | PXD001608 | L2 | meta_log2fc | 5,769 | 0.290 | [0.265, 0.316] | 59.5 | 64.9 | 100.0 |
| uc | U7 | PXD001608 | L2 | schniers_log2_ratio | 5,357 | 0.423 | [0.399, 0.446] | 65.1 | 71.6 | 100.0 |
| uc | U9 | GSE14580 | L3 | meta_log2fc | 18,996 | 0.328 | [0.313, 0.341] | 61.2 | 68.1 | — |
| uc | U9 | GSE14580 | L3 | schniers_log2_ratio | 7,090 | 0.299 | [0.277, 0.322] | 61.1 | 66.7 | — |
| uc | U10 | GSE12251 | L3 | meta_log2fc | 18,996 | 0.297 | [0.283, 0.311] | 59.1 | 65.3 | 89.6 |
| uc | U10 | GSE12251 | L3 | schniers_log2_ratio | 7,090 | 0.245 | [0.221, 0.269] | 56.5 | 59.3 | 81.4 |
| ccrcc | R1 | GSE126964 | L1 | rna_log2fc | 15,970 | 0.857 | [0.852, 0.862] | 84.6 | 90.2 | 96.2 |
| ccrcc | R1 | GSE126964 | L1 | protein_log2fc | 9,877 | 0.688 | [0.674, 0.701] | 75.7 | 80.7 | 85.9 |
| ccrcc | R1 | GSE126964 | L1 | tcga_log2fc | 16,009 | 0.811 | [0.803, 0.819] | 80.5 | 88.0 | 92.5 |
| ccrcc | R2 | GSE167093 | L1 | rna_log2fc | 16,315 | 0.810 | [0.802, 0.817] | 79.5 | 85.5 | 88.3 |
| ccrcc | R2 | GSE167093 | L1 | protein_log2fc | 9,587 | 0.646 | [0.633, 0.660] | 73.9 | 78.9 | 78.4 |
| ccrcc | R2 | GSE167093 | L1 | tcga_log2fc | 16,121 | 0.696 | [0.687, 0.706] | 74.6 | 83.0 | 82.9 |
| ccrcc | R3 | GSE66272 | L1 | rna_log2fc | 16,957 | 0.680 | [0.670, 0.689] | 72.2 | 76.9 | 86.2 |
| ccrcc | R3 | GSE66272 | L1 | protein_log2fc | 10,320 | 0.531 | [0.515, 0.546] | 67.2 | 70.8 | 76.9 |
| ccrcc | R3 | GSE66272 | L1 | tcga_log2fc | 16,745 | 0.584 | [0.571, 0.595] | 68.9 | 74.9 | 80.5 |
| ccrcc | R4 | Qu2022 | L2 | rna_log2fc | 9,505 | 0.474 | [0.456, 0.491] | 67.2 | 69.9 | 71.6 |
| ccrcc | R4 | Qu2022 | L2 | protein_log2fc | 8,424 | 0.658 | [0.644, 0.671] | 76.0 | 80.1 | 81.6 |
| ccrcc | R4 | Qu2022 | L2 | tcga_log2fc | 9,456 | 0.418 | [0.400, 0.437] | 63.8 | 67.8 | 68.6 |
| ccrcc | R5 | GSE73731 | L3 | rna_log2fc | 16,957 | 0.203 | [0.188, 0.219] | 56.7 | 58.2 | 61.9 |
| ccrcc | R5 | GSE73731 | L3 | protein_log2fc | 10,320 | 0.168 | [0.148, 0.187] | 57.5 | 58.7 | 63.9 |
| ccrcc | R5 | GSE73731 | L3 | tcga_log2fc | 16,745 | 0.175 | [0.158, 0.190] | 54.9 | 56.7 | 59.8 |
| ccrcc | R6 | GSE73731 | L3 | rna_log2fc | 16,957 | 0.214 | [0.198, 0.229] | 57.3 | 58.9 | 61.0 |
| ccrcc | R6 | GSE73731 | L3 | protein_log2fc | 10,320 | 0.185 | [0.166, 0.205] | 58.3 | 59.5 | 64.9 |
| ccrcc | R6 | GSE73731 | L3 | tcga_log2fc | 16,745 | 0.189 | [0.173, 0.204] | 55.4 | 57.2 | 58.9 |
| ccrcc | R7 | GSE126964 | L3 | rna_log2fc | 15,970 | 0.304 | [0.290, 0.319] | 60.5 | 62.6 | 75.8 |
| ccrcc | R7 | GSE126964 | L3 | protein_log2fc | 9,877 | 0.245 | [0.226, 0.267] | 58.6 | 59.9 | 69.3 |
| ccrcc | R7 | GSE126964 | L3 | tcga_log2fc | 16,009 | 0.272 | [0.255, 0.287] | 60.3 | 62.8 | 75.8 |
| ccrcc | R8 | GSE126964 | L3 | rna_log2fc | 15,970 | 0.273 | [0.257, 0.289] | 60.6 | 62.4 | 81.8 |
| ccrcc | R8 | GSE126964 | L3 | protein_log2fc | 9,877 | 0.262 | [0.241, 0.282] | 60.0 | 62.0 | 60.0 |
| ccrcc | R8 | GSE126964 | L3 | tcga_log2fc | 16,009 | 0.195 | [0.178, 0.212] | 57.2 | 59.1 | 72.7 |
| ccrcc | R9 | GSE29609 | L3 | tcga_cox_log_hr | 15,040 | -0.322 | [-0.337, -0.308] | 38.7 | 32.6 | — |

### 2.1 Colitis: composition-intrinsic against composition-confounded genes

Groups from the V4 `composition_effect` table (`unadjusted_log2fc ≥ 0.5`; `retained ≥ 0.5` against `< 0.5`): **292 intrinsic and 1,796 confounded genes** (the objective text says 293 and 1,796; the rule as written gives these counts). Sensitivity: `verdict == intrinsic` (2,853) against `verdict == composition` (5,339), sign-aligned.

| contrast | cohort | groups | n intrinsic | n confounded | median intrinsic | median confounded | 95 % CI of the difference | Cliff's δ | 95 % CI | Mann–Whitney p |
|---|---|---|---|---|---|---|---|---|---|---|
| U1 | GSE243625 | up-regulated genes, retained | 245 | 1475 | 0.789 | 0.743 | [-0.026, 0.138] | 0.076 | [-0.005, 0.156] | 0.0558 |
| U1 | GSE243625 | verdict, sign-aligned | 2538 | 4648 | 0.352 | 0.266 | [0.067, 0.104] | 0.157 | [0.130, 0.183] | 0.0000 |
| U2 | GSE243625 | up-regulated genes, retained | 245 | 1475 | 0.221 | 0.183 | [-0.009, 0.086] | 0.055 | [-0.031, 0.140] | 0.1651 |
| U2 | GSE243625 | verdict, sign-aligned | 2538 | 4648 | 0.040 | 0.052 | [-0.030, 0.005] | -0.006 | [-0.035, 0.022] | 0.6668 |
| U3 | GSE243625 | up-regulated genes, retained | 245 | 1475 | 0.654 | 0.569 | [-0.003, 0.145] | 0.049 | [-0.030, 0.126] | 0.2148 |
| U3 | GSE243625 | verdict, sign-aligned | 2538 | 4648 | 0.318 | 0.240 | [0.062, 0.100] | 0.115 | [0.089, 0.142] | 0.0000 |
| U4 | GSE128682 | up-regulated genes, retained | 279 | 1619 | 0.980 | 1.168 | [-0.256, -0.097] | -0.112 | [-0.188, -0.037] | 0.0028 |
| U4 | GSE128682 | verdict, sign-aligned | 2717 | 4927 | 0.414 | 0.418 | [-0.026, 0.018] | -0.011 | [-0.039, 0.014] | 0.4068 |
| U5 | GSE128682 | up-regulated genes, retained | 279 | 1619 | 0.430 | 0.226 | [0.114, 0.290] | 0.234 | [0.158, 0.303] | 0.0000 |
| U5 | GSE128682 | verdict, sign-aligned | 2717 | 4927 | 0.131 | 0.139 | [-0.030, 0.010] | 0.013 | [-0.014, 0.039] | 0.3508 |
| U6 | GSE128682 | up-regulated genes, retained | 279 | 1619 | 0.537 | 0.947 | [-0.554, -0.220] | -0.265 | [-0.338, -0.187] | 0.0000 |
| U6 | GSE128682 | verdict, sign-aligned | 2717 | 4927 | 0.289 | 0.268 | [-0.004, 0.045] | -0.002 | [-0.027, 0.024] | 0.8973 |
| U7 | PXD001608 | up-regulated genes, retained | 95 | 367 | 0.440 | 0.365 | [-0.123, 0.207] | 0.079 | [-0.050, 0.202] | 0.2341 |
| U7 | PXD001608 | verdict, sign-aligned | 1004 | 1731 | 0.169 | 0.111 | [0.026, 0.098] | 0.102 | [0.058, 0.150] | 0.0000 |

**HPA colon (the only two metrics, directional hypothesis intrinsic > confounded):**

| metric | n intrinsic | n confounded | median intrinsic | median confounded | Cliff's δ | 95 % CI | one-sided p |
|---|---|---|---|---|---|---|---|
| glandular-cell IHC level (0–3) | 134 | 1064 | 2.000 | 1.000 | 0.173 | [0.078, 0.269] | 0.0003 |
| epithelial / immune log2 ratio (single cell) | 253 | 1671 | 0.083 | -1.576 | 0.564 | [0.504, 0.621] | 0.0000 |

Glandular detection proportion: intrinsic 0.694 against confounded 0.541, difference 0.153 [0.072, 0.237]. P2 (Holm over the two one-sided tests): p = ['0.0003', '0.0000']; **supported: True**.

### 2.2 ccRCC: tumour-intrinsic genes and genes replicated in the confirmatory proteome (sign-aligned external effect)

| contrast | cohort | groups | n high | n low | median high | median low | Cliff's δ | 95 % CI | Mann–Whitney p (two-sided) |
|---|---|---|---|---|---|---|---|---|---|
| R1 | GSE126964 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 231 | 2462 | 2.459 | 1.342 | 0.433 | [0.360, 0.504] | 0.0000 |
| R1 | GSE126964 | replicated in the CPTAC confirmatory cohort vs not | 781 | 50 | 1.198 | 0.715 | 0.266 | [0.063, 0.469] | 0.0016 |
| R2 | GSE167093 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 215 | 2354 | 1.036 | 0.420 | 0.509 | [0.421, 0.589] | 0.0000 |
| R2 | GSE167093 | replicated in the CPTAC confirmatory cohort vs not | 742 | 42 | 0.496 | 0.198 | 0.277 | [0.090, 0.461] | 0.0025 |
| R3 | GSE66272 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 227 | 2507 | 2.034 | 0.985 | 0.467 | [0.392, 0.540] | 0.0000 |
| R3 | GSE66272 | replicated in the CPTAC confirmatory cohort vs not | 784 | 50 | 0.946 | 0.302 | 0.201 | [0.010, 0.385] | 0.0173 |
| R4 | Qu2022 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 160 | 1622 | 1.313 | 0.925 | 0.114 | [0.020, 0.204] | 0.0176 |
| R4 | Qu2022 | replicated in the CPTAC confirmatory cohort vs not | 775 | 47 | 1.229 | 0.902 | 0.154 | [-0.053, 0.375] | 0.0763 |
| R5 | GSE73731 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 227 | 2507 | -0.037 | 0.101 | -0.259 | [-0.342, -0.177] | 0.0000 |
| R5 | GSE73731 | replicated in the CPTAC confirmatory cohort vs not | 784 | 50 | 0.103 | 0.115 | 0.004 | [-0.160, 0.171] | 0.9655 |
| R6 | GSE73731 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 227 | 2507 | 0.074 | 0.127 | -0.077 | [-0.164, 0.012] | 0.0534 |
| R6 | GSE73731 | replicated in the CPTAC confirmatory cohort vs not | 784 | 50 | 0.140 | 0.100 | 0.071 | [-0.098, 0.243] | 0.3978 |
| R7 | GSE126964 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 231 | 2462 | 0.134 | 0.268 | -0.158 | [-0.244, -0.078] | 0.0001 |
| R7 | GSE126964 | replicated in the CPTAC confirmatory cohort vs not | 781 | 50 | 0.258 | 0.198 | 0.066 | [-0.092, 0.228] | 0.4361 |
| R8 | GSE126964 | tumour-intrinsic (c_tumor_intrinsic >= 0.5) vs low | 231 | 2462 | -0.042 | 0.154 | -0.310 | [-0.387, -0.228] | 0.0000 |
| R8 | GSE126964 | replicated in the CPTAC confirmatory cohort vs not | 781 | 50 | 0.132 | 0.141 | -0.011 | [-0.174, 0.146] | 0.8982 |

## 3. Scale 2 · experimental budget (strict replication = expected sign and BH < 0.05; ties handled exactly)

The expected sign of a gene is the sign of the atlas reference effect (colitis `meta_log2fc`; ccRCC CPTAC RNA if significant, else protein, else RNA). **Survival (R9):** the expected sign is the sign of the TCGA-KIRC Cox log hazard ratio and the criterion is the nominal p < 0.05 (the BH-based rate is also in the metrics file); the rate shown for R9 is the nominal one.


### 3.1 Colitis: replication rate at k = 100

| contrast | cohort | comparator | version | measured in top-k | rate | 95 % CI | tie [min, max] | enrichment | median |log2FC| | Δ vs target | 95 % CI | Holm p |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| U1 | GSE243625 | Target profile (M14) | v4=v3 | 97.0 | 0.928 | [0.872, 0.977] | — | 2.27 | 2.391 | ref |  |  |
| U1 | GSE243625 | Target profile (no ligand) | v4=v3 | 96.0 | 0.938 | [0.885, 0.981] | — | 2.29 | 2.342 | 0.010 | [-0.004, 0.033] | 0.4218 |
| U1 | GSE243625 | Convergence (data-only) | v4=v3 | 96.0 | 0.990 | [0.966, 1.000] | — | 2.42 | 2.663 | 0.062 | [0.010, 0.122] | 0.0450 |
| U1 | GSE243625 | Expression alone | v4=v3 | 75.0 | 0.987 | [0.954, 1.000] | — | 2.41 | 3.223 | 0.059 | [0.002, 0.119] | 0.0960 |
| U1 | GSE243625 | Predicted tractability (no ligand) | v4=v3 | 78.2 | 0.510 | [0.492, 0.528] | [0.000, 1.000] | 1.25 | 0.310 | -0.418 | [-0.470, -0.360] | 0.0040 |
| U2 | GSE243625 | Target profile (M14) | v4=v3 | 97.0 | 0.299 | [0.208, 0.390] | — | 1.40 | 0.392 | ref |  |  |
| U2 | GSE243625 | Target profile (no ligand) | v4=v3 | 96.0 | 0.302 | [0.210, 0.396] | — | 1.42 | 0.392 | 0.003 | [-0.032, 0.040] | 0.9045 |
| U2 | GSE243625 | Convergence (data-only) | v4=v3 | 96.0 | 0.229 | [0.147, 0.317] | — | 1.08 | 0.322 | -0.070 | [-0.151, 0.017] | 0.3568 |
| U2 | GSE243625 | Expression alone | v4=v3 | 75.0 | 0.253 | [0.157, 0.356] | — | 1.19 | 0.473 | -0.046 | [-0.142, 0.056] | 0.7396 |
| U2 | GSE243625 | Predicted tractability (no ligand) | v4=v3 | 78.2 | 0.217 | [0.202, 0.231] | [0.000, 1.000] | 1.02 | 0.189 | -0.082 | [-0.172, 0.010] | 0.2999 |
| U3 | GSE243625 | Target profile (M14) | v4=v3 | 97.0 | 0.856 | [0.785, 0.921] | — | 1.97 | 1.871 | ref |  |  |
| U3 | GSE243625 | Target profile (no ligand) | v4=v3 | 96.0 | 0.875 | [0.806, 0.939] | — | 2.02 | 1.821 | 0.019 | [-0.002, 0.049] | 0.1109 |
| U3 | GSE243625 | Convergence (data-only) | v4=v3 | 96.0 | 0.990 | [0.963, 1.000] | — | 2.28 | 2.313 | 0.134 | [0.064, 0.207] | 0.0040 |
| U3 | GSE243625 | Expression alone | v4=v3 | 75.0 | 0.973 | [0.929, 1.000] | — | 2.24 | 2.679 | 0.118 | [0.041, 0.194] | 0.0080 |
| U3 | GSE243625 | Predicted tractability (no ligand) | v4=v3 | 78.2 | 0.501 | [0.484, 0.519] | [0.000, 1.000] | 1.15 | 0.317 | -0.355 | [-0.424, -0.284] | 0.0040 |
| U4 | GSE128682 | Target profile (M14) | v4=v3 | 98.0 | 0.939 | [0.889, 0.980] | — | 1.90 | 3.098 | ref |  |  |
| U4 | GSE128682 | Target profile (no ligand) | v4=v3 | 97.0 | 0.938 | [0.887, 0.980] | — | 1.90 | 3.154 | -0.001 | [-0.007, 0.005] | 0.9235 |
| U4 | GSE128682 | Convergence (data-only) | v4=v3 | 96.0 | 0.990 | [0.966, 1.000] | — | 2.00 | 4.005 | 0.051 | [0.011, 0.098] | 0.0210 |
| U4 | GSE128682 | Expression alone | v4=v3 | 74.0 | 0.973 | [0.932, 1.000] | — | 1.97 | 4.164 | 0.034 | [-0.015, 0.085] | 0.3938 |
| U4 | GSE128682 | Predicted tractability (no ligand) | v4=v3 | 92.3 | 0.574 | [0.558, 0.590] | [0.000, 1.000] | 1.16 | 0.446 | -0.364 | [-0.411, -0.312] | 0.0040 |
| U5 | GSE128682 | Target profile (M14) | v4=v3 | 98.0 | 0.357 | [0.261, 0.452] | — | 1.39 | 0.542 | ref |  |  |
| U5 | GSE128682 | Target profile (no ligand) | v4=v3 | 97.0 | 0.371 | [0.275, 0.472] | — | 1.45 | 0.660 | 0.014 | [-0.024, 0.056] | 0.4878 |
| U5 | GSE128682 | Convergence (data-only) | v4=v3 | 96.0 | 0.490 | [0.385, 0.589] | — | 1.91 | 0.934 | 0.132 | [0.038, 0.222] | 0.0120 |
| U5 | GSE128682 | Expression alone | v4=v3 | 73.0 | 0.548 | [0.434, 0.662] | — | 2.14 | 1.278 | 0.191 | [0.083, 0.300] | 0.0040 |
| U5 | GSE128682 | Predicted tractability (no ligand) | v4=v3 | 92.3 | 0.254 | [0.240, 0.268] | [0.000, 1.000] | 0.99 | 0.285 | -0.103 | [-0.198, -0.007] | 0.0720 |
| U6 | GSE128682 | Target profile (M14) | v4=v3 | 98.0 | 0.776 | [0.694, 0.856] | — | 2.46 | 2.236 | ref |  |  |
| U6 | GSE128682 | Target profile (no ligand) | v4=v3 | 97.0 | 0.784 | [0.704, 0.864] | — | 2.48 | 2.254 | 0.008 | [-0.023, 0.041] | 0.6367 |
| U6 | GSE128682 | Convergence (data-only) | v4=v3 | 96.0 | 0.833 | [0.753, 0.907] | — | 2.64 | 2.488 | 0.058 | [-0.029, 0.151] | 0.6237 |
| U6 | GSE128682 | Expression alone | v4=v3 | 74.0 | 0.838 | [0.753, 0.918] | — | 2.65 | 3.019 | 0.062 | [-0.035, 0.161] | 0.6237 |
| U6 | GSE128682 | Predicted tractability (no ligand) | v4=v3 | 92.3 | 0.400 | [0.385, 0.416] | [0.000, 1.000] | 1.27 | 0.375 | -0.375 | [-0.458, -0.294] | 0.0040 |
| U7 | PXD001608 | Target profile (M14) | v4=v3 | 35.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 1.235 | ref |  |  |
| U7 | PXD001608 | Target profile (no ligand) | v4=v3 | 33.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 1.283 | 0.000 | [0.000, 0.000] | 1.0000 |
| U7 | PXD001608 | Convergence (data-only) | v4=v3 | 39.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 1.150 | 0.000 | [0.000, 0.000] | 1.0000 |
| U7 | PXD001608 | Expression alone | v4=v3 | 33.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 1.283 | 0.000 | [0.000, 0.000] | 1.0000 |
| U7 | PXD001608 | Predicted tractability (no ligand) | v4=v3 | 37.6 | 0.000 | [0.000, 0.000] | [0.000, —] | 0.00 | 0.316 | 0.000 | [0.000, 0.000] | 1.0000 |
| U9 | GSE14580 | Target profile (M14) | v4=v3 | 91.0 | 0.000 | [0.000, 0.000] | — | — | 0.641 | ref |  |  |
| U9 | GSE14580 | Target profile (no ligand) | v4=v3 | 90.0 | 0.000 | [0.000, 0.000] | — | — | 0.566 | 0.000 | [0.000, 0.000] | 1.0000 |
| U9 | GSE14580 | Convergence (data-only) | v4=v3 | 92.0 | 0.000 | [0.000, 0.000] | — | — | 0.965 | 0.000 | [0.000, 0.000] | 1.0000 |
| U9 | GSE14580 | Expression alone | v4=v3 | 67.0 | 0.000 | [0.000, 0.000] | — | — | 0.973 | 0.000 | [0.000, 0.000] | 1.0000 |
| U9 | GSE14580 | Predicted tractability (no ligand) | v4=v3 | 94.2 | 0.000 | [0.000, 0.000] | [0.000, —] | — | 0.310 | 0.000 | [0.000, 0.000] | 1.0000 |
| U10 | GSE12251 | Target profile (M14) | v4=v3 | 91.0 | 0.121 | [0.061, 0.194] | — | 26.70 | 0.576 | ref |  |  |
| U10 | GSE12251 | Target profile (no ligand) | v4=v3 | 90.0 | 0.111 | [0.052, 0.180] | — | 24.55 | 0.605 | -0.010 | [-0.034, 0.008] | 0.4018 |
| U10 | GSE12251 | Convergence (data-only) | v4=v3 | 92.0 | 0.152 | [0.086, 0.230] | — | 33.62 | 0.946 | 0.031 | [-0.005, 0.075] | 0.3508 |
| U10 | GSE12251 | Expression alone | v4=v3 | 67.0 | 0.164 | [0.085, 0.258] | — | 36.27 | 0.975 | 0.043 | [-0.009, 0.107] | 0.3508 |
| U10 | GSE12251 | Predicted tractability (no ligand) | v4=v3 | 94.2 | 0.009 | [0.006, 0.013] | [0.000, 1.000] | 2.07 | 0.278 | -0.112 | [-0.183, -0.052] | 0.0040 |

### 3.2 ccRCC: replication rate at k = 100

| contrast | cohort | comparator | version | measured in top-k | rate | 95 % CI | tie [min, max] | enrichment | median |log2FC| | Δ vs target | 95 % CI | Holm p |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R1 | GSE126964 | Target profile | v4=v3 | 97.0 | 0.918 | [0.860, 0.968] | — | 1.80 | 3.180 | ref |  |  |
| R1 | GSE126964 | Target profile (no tractability) | v4=v3 | 97.0 | 0.928 | [0.874, 0.978] | — | 1.82 | 3.136 | 0.010 | [-0.040, 0.062] | 0.7466 |
| R1 | GSE126964 | Convergence V4 | v4 | 97.0 | 0.959 | [0.917, 0.991] | — | 1.88 | 4.879 | 0.041 | [-0.010, 0.099] | 0.6717 |
| R1 | GSE126964 | Convergence V3 | v3 | 99.0 | 0.960 | [0.920, 0.991] | — | 1.88 | 5.690 | 0.042 | [-0.009, 0.100] | 0.6717 |
| R1 | GSE126964 | Biomarker V4 | v4 | 97.0 | 0.979 | [0.949, 1.000] | — | 1.92 | 3.581 | 0.062 | [0.008, 0.120] | 0.1199 |
| R1 | GSE126964 | Biomarker V3 | v3 | 98.0 | 0.949 | [0.902, 0.989] | — | 1.86 | 4.590 | 0.031 | [-0.033, 0.097] | 0.7466 |
| R1 | GSE126964 | Convergence (data-only) V4 | v4 | 95.0 | 0.947 | [0.900, 0.989] | — | 1.86 | 5.776 | 0.030 | [-0.019, 0.086] | 0.7466 |
| R1 | GSE126964 | Convergence (data-only) V3 | v3 | 98.0 | 0.959 | [0.918, 0.991] | — | 1.88 | 6.210 | 0.042 | [-0.010, 0.099] | 0.6717 |
| R1 | GSE126964 | Omics alone | v4=v3 | 95.0 | 0.979 | [0.946, 1.000] | — | 1.92 | 5.920 | 0.061 | [0.010, 0.121] | 0.1329 |
| R1 | GSE126964 | Predicted tractability (no ligand) | v4=v3 | 89.9 | 0.554 | [0.538, 0.571] | [0.000, 1.000] | 1.09 | 0.831 | -0.363 | [-0.417, -0.306] | 0.0090 |
| R2 | GSE167093 | Target profile | v4=v3 | 91.0 | 0.945 | [0.895, 0.988] | — | 1.50 | 1.570 | ref |  |  |
| R2 | GSE167093 | Target profile (no tractability) | v4=v3 | 93.0 | 0.957 | [0.912, 0.990] | — | 1.52 | 1.576 | 0.012 | [-0.003, 0.037] | 1.0000 |
| R2 | GSE167093 | Convergence V4 | v4 | 90.0 | 0.978 | [0.941, 1.000] | — | 1.55 | 2.177 | 0.033 | [-0.022, 0.087] | 1.0000 |
| R2 | GSE167093 | Convergence V3 | v3 | 88.0 | 0.966 | [0.923, 1.000] | — | 1.53 | 2.427 | 0.021 | [-0.020, 0.064] | 1.0000 |
| R2 | GSE167093 | Biomarker V4 | v4 | 85.0 | 1.000 | [1.000, 1.000] | — | 1.58 | 1.586 | 0.055 | [0.012, 0.105] | 0.0960 |
| R2 | GSE167093 | Biomarker V3 | v3 | 83.0 | 0.964 | [0.918, 1.000] | — | 1.53 | 1.920 | 0.019 | [-0.025, 0.063] | 1.0000 |
| R2 | GSE167093 | Convergence (data-only) V4 | v4 | 87.0 | 0.977 | [0.939, 1.000] | — | 1.55 | 2.379 | 0.032 | [-0.023, 0.087] | 1.0000 |
| R2 | GSE167093 | Convergence (data-only) V3 | v3 | 90.0 | 0.967 | [0.925, 1.000] | — | 1.53 | 2.143 | 0.022 | [-0.020, 0.066] | 1.0000 |
| R2 | GSE167093 | Omics alone | v4=v3 | 88.0 | 0.977 | [0.941, 1.000] | — | 1.55 | 2.436 | 0.032 | [-0.013, 0.082] | 1.0000 |
| R2 | GSE167093 | Predicted tractability (no ligand) | v4=v3 | 89.2 | 0.683 | [0.667, 0.697] | [0.000, 1.000] | 1.08 | 0.147 | -0.262 | [-0.306, -0.213] | 0.0090 |
| R3 | GSE66272 | Target profile | v4=v3 | 98.0 | 0.908 | [0.845, 0.963] | — | 2.05 | 2.726 | ref |  |  |
| R3 | GSE66272 | Target profile (no tractability) | v4=v3 | 98.0 | 0.939 | [0.888, 0.981] | — | 2.12 | 2.743 | 0.031 | [-0.023, 0.089] | 1.0000 |
| R3 | GSE66272 | Convergence V4 | v4 | 97.0 | 0.918 | [0.858, 0.968] | — | 2.07 | 3.683 | 0.009 | [-0.058, 0.079] | 1.0000 |
| R3 | GSE66272 | Convergence V3 | v3 | 95.0 | 0.937 | [0.883, 0.980] | — | 2.12 | 3.947 | 0.029 | [-0.040, 0.100] | 1.0000 |
| R3 | GSE66272 | Biomarker V4 | v4 | 100.0 | 0.930 | [0.877, 0.972] | — | 2.10 | 2.800 | 0.022 | [-0.053, 0.098] | 1.0000 |
| R3 | GSE66272 | Biomarker V3 | v3 | 96.0 | 0.948 | [0.899, 0.989] | — | 2.14 | 3.427 | 0.040 | [-0.033, 0.113] | 1.0000 |
| R3 | GSE66272 | Convergence (data-only) V4 | v4 | 97.0 | 0.938 | [0.883, 0.981] | — | 2.12 | 3.934 | 0.030 | [-0.033, 0.097] | 1.0000 |
| R3 | GSE66272 | Convergence (data-only) V3 | v3 | 94.0 | 0.957 | [0.913, 0.990] | — | 2.16 | 4.094 | 0.049 | [-0.012, 0.117] | 0.8956 |
| R3 | GSE66272 | Omics alone | v4=v3 | 94.0 | 0.979 | [0.944, 1.000] | — | 2.21 | 3.957 | 0.071 | [0.010, 0.136] | 0.1759 |
| R3 | GSE66272 | Predicted tractability (no ligand) | v4=v3 | 93.9 | 0.489 | [0.474, 0.506] | [0.000, 1.000] | 1.11 | 0.660 | -0.419 | [-0.476, -0.356] | 0.0090 |
| R4 | Qu2022 | Target profile | v4=v3 | 87.0 | 0.885 | [0.814, 0.948] | — | 1.63 | 1.505 | ref |  |  |
| R4 | Qu2022 | Target profile (no tractability) | v4=v3 | 83.0 | 0.880 | [0.806, 0.947] | — | 1.62 | 1.751 | -0.006 | [-0.070, 0.058] | 0.8956 |
| R4 | Qu2022 | Convergence V4 | v4 | 87.0 | 0.954 | [0.906, 0.990] | — | 1.76 | 2.711 | 0.069 | [-0.002, 0.144] | 0.2039 |
| R4 | Qu2022 | Convergence V3 | v3 | 92.0 | 0.946 | [0.895, 0.989] | — | 1.74 | 2.504 | 0.061 | [-0.013, 0.139] | 0.2159 |
| R4 | Qu2022 | Biomarker V4 | v4 | 89.0 | 0.966 | [0.924, 1.000] | — | 1.78 | 1.966 | 0.081 | [0.013, 0.155] | 0.1049 |
| R4 | Qu2022 | Biomarker V3 | v3 | 91.0 | 0.956 | [0.912, 0.990] | — | 1.76 | 2.160 | 0.071 | [0.000, 0.147] | 0.2039 |
| R4 | Qu2022 | Convergence (data-only) V4 | v4 | 87.0 | 0.966 | [0.922, 1.000] | — | 1.78 | 2.729 | 0.080 | [0.012, 0.153] | 0.1139 |
| R4 | Qu2022 | Convergence (data-only) V3 | v3 | 88.0 | 0.966 | [0.920, 1.000] | — | 1.78 | 2.647 | 0.081 | [0.007, 0.159] | 0.1799 |
| R4 | Qu2022 | Omics alone | v4=v3 | 92.0 | 0.978 | [0.944, 1.000] | — | 1.80 | 2.823 | 0.093 | [0.031, 0.164] | 0.0560 |
| R4 | Qu2022 | Predicted tractability (no ligand) | v4=v3 | 56.3 | 0.608 | [0.589, 0.628] | [0.000, 1.000] | 1.12 | 0.821 | -0.277 | [-0.342, -0.203] | 0.0090 |
| R5 | GSE73731 | Target profile | v4=v3 | 98.0 | 0.184 | [0.112, 0.261] | — | 1.05 | 0.236 | ref |  |  |
| R5 | GSE73731 | Target profile (no tractability) | v4=v3 | 98.0 | 0.163 | [0.092, 0.239] | — | 0.94 | 0.225 | -0.020 | [-0.085, 0.048] | 1.0000 |
| R5 | GSE73731 | Convergence V4 | v4 | 97.0 | 0.165 | [0.095, 0.241] | — | 0.95 | 0.226 | -0.019 | [-0.108, 0.074] | 1.0000 |
| R5 | GSE73731 | Convergence V3 | v3 | 95.0 | 0.147 | [0.081, 0.224] | — | 0.84 | 0.231 | -0.036 | [-0.124, 0.052] | 1.0000 |
| R5 | GSE73731 | Biomarker V4 | v4 | 100.0 | 0.480 | [0.373, 0.580] | — | 2.75 | 0.422 | 0.296 | [0.177, 0.416] | 0.0090 |
| R5 | GSE73731 | Biomarker V3 | v3 | 96.0 | 0.354 | [0.253, 0.452] | — | 2.03 | 0.343 | 0.170 | [0.058, 0.279] | 0.0400 |
| R5 | GSE73731 | Convergence (data-only) V4 | v4 | 97.0 | 0.144 | [0.075, 0.220] | — | 0.83 | 0.218 | -0.039 | [-0.132, 0.056] | 1.0000 |
| R5 | GSE73731 | Convergence (data-only) V3 | v3 | 94.0 | 0.181 | [0.109, 0.259] | — | 1.04 | 0.229 | -0.003 | [-0.098, 0.094] | 1.0000 |
| R5 | GSE73731 | Omics alone | v4=v3 | 94.0 | 0.170 | [0.095, 0.250] | — | 0.98 | 0.231 | -0.013 | [-0.114, 0.087] | 1.0000 |
| R5 | GSE73731 | Predicted tractability (no ligand) | v4=v3 | 93.9 | 0.168 | [0.155, 0.180] | [0.000, 1.000] | 0.96 | 0.119 | -0.016 | [-0.092, 0.055] | 1.0000 |
| R6 | GSE73731 | Target profile | v4=v3 | 98.0 | 0.133 | [0.070, 0.204] | — | 0.97 | 0.268 | ref |  |  |
| R6 | GSE73731 | Target profile (no tractability) | v4=v3 | 98.0 | 0.122 | [0.064, 0.194] | — | 0.89 | 0.224 | -0.010 | [-0.062, 0.042] | 1.0000 |
| R6 | GSE73731 | Convergence V4 | v4 | 97.0 | 0.082 | [0.032, 0.140] | — | 0.60 | 0.179 | -0.050 | [-0.122, 0.021] | 0.5597 |
| R6 | GSE73731 | Convergence V3 | v3 | 95.0 | 0.053 | [0.011, 0.099] | — | 0.38 | 0.172 | -0.080 | [-0.151, -0.015] | 0.0800 |
| R6 | GSE73731 | Biomarker V4 | v4 | 100.0 | 0.240 | [0.159, 0.326] | — | 1.75 | 0.388 | 0.107 | [0.017, 0.199] | 0.1439 |
| R6 | GSE73731 | Biomarker V3 | v3 | 96.0 | 0.198 | [0.121, 0.274] | — | 1.45 | 0.302 | 0.065 | [-0.024, 0.150] | 0.5597 |
| R6 | GSE73731 | Convergence (data-only) V4 | v4 | 97.0 | 0.052 | [0.011, 0.099] | — | 0.38 | 0.178 | -0.081 | [-0.157, -0.012] | 0.1259 |
| R6 | GSE73731 | Convergence (data-only) V3 | v3 | 94.0 | 0.064 | [0.020, 0.120] | — | 0.47 | 0.178 | -0.069 | [-0.146, 0.003] | 0.3498 |
| R6 | GSE73731 | Omics alone | v4=v3 | 94.0 | 0.043 | [0.009, 0.085] | — | 0.31 | 0.178 | -0.090 | [-0.162, -0.023] | 0.0720 |
| R6 | GSE73731 | Predicted tractability (no ligand) | v4=v3 | 93.9 | 0.117 | [0.107, 0.128] | [0.000, 1.000] | 0.86 | 0.134 | -0.016 | [-0.086, 0.048] | 1.0000 |
| R7 | GSE126964 | Target profile | v4=v3 | 97.0 | 0.155 | [0.085, 0.228] | — | 1.78 | 0.501 | ref |  |  |
| R7 | GSE126964 | Target profile (no tractability) | v4=v3 | 97.0 | 0.144 | [0.075, 0.220] | — | 1.66 | 0.441 | -0.010 | [-0.056, 0.034] | 0.6907 |
| R7 | GSE126964 | Convergence V4 | v4 | 97.0 | 0.093 | [0.039, 0.153] | — | 1.07 | 0.604 | -0.062 | [-0.124, -0.000] | 0.1499 |
| R7 | GSE126964 | Convergence V3 | v3 | 99.0 | 0.081 | [0.029, 0.138] | — | 0.93 | 0.606 | -0.074 | [-0.136, -0.018] | 0.0500 |
| R7 | GSE126964 | Biomarker V4 | v4 | 97.0 | 0.309 | [0.221, 0.402] | — | 3.56 | 1.117 | 0.155 | [0.057, 0.255] | 0.0140 |
| R7 | GSE126964 | Biomarker V3 | v3 | 98.0 | 0.224 | [0.146, 0.311] | — | 2.59 | 1.086 | 0.070 | [-0.013, 0.155] | 0.2159 |
| R7 | GSE126964 | Convergence (data-only) V4 | v4 | 95.0 | 0.042 | [0.009, 0.087] | — | 0.49 | 0.509 | -0.113 | [-0.182, -0.046] | 0.0090 |
| R7 | GSE126964 | Convergence (data-only) V3 | v3 | 98.0 | 0.041 | [0.009, 0.086] | — | 0.47 | 0.611 | -0.114 | [-0.183, -0.048] | 0.0090 |
| R7 | GSE126964 | Omics alone | v4=v3 | 95.0 | 0.053 | [0.011, 0.100] | — | 0.61 | 0.588 | -0.102 | [-0.171, -0.039] | 0.0140 |
| R7 | GSE126964 | Predicted tractability (no ligand) | v4=v3 | 90.0 | 0.071 | [0.062, 0.080] | [0.000, 1.000] | 0.82 | 0.331 | -0.084 | [-0.154, -0.015] | 0.0600 |
| R8 | GSE126964 | Target profile | v4=v3 | 97.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.300 | ref |  |  |
| R8 | GSE126964 | Target profile (no tractability) | v4=v3 | 97.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.316 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Convergence V4 | v4 | 97.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.400 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Convergence V3 | v3 | 99.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.474 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Biomarker V4 | v4 | 97.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.690 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Biomarker V3 | v3 | 98.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.653 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Convergence (data-only) V4 | v4 | 95.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.444 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Convergence (data-only) V3 | v3 | 98.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.509 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Omics alone | v4=v3 | 95.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.509 | 0.000 | [0.000, 0.000] | 1.0000 |
| R8 | GSE126964 | Predicted tractability (no ligand) | v4=v3 | 90.0 | 0.001 | [0.000, 0.002] | [0.000, 1.000] | 1.49 | 0.239 | 0.001 | [0.000, 0.002] | 1.0000 |
| R9 | GSE29609 | Target profile | v4=v3 | 100.0 | 0.000 | [0.000, 0.000] | — | 4.13 | 0.212 | ref |  |  |
| R9 | GSE29609 | Target profile (no tractability) | v4=v3 | 99.0 | 0.000 | [0.000, 0.000] | — | 4.17 | 0.257 | 0.001 | [-0.027, 0.027] | 0.9715 |
| R9 | GSE29609 | Convergence V4 | v4 | 99.0 | 0.000 | [0.000, 0.000] | — | 1.67 | 0.215 | -0.030 | [-0.076, 0.011] | 0.5187 |
| R9 | GSE29609 | Convergence V3 | v3 | 99.0 | 0.000 | [0.000, 0.000] | — | 0.83 | 0.201 | -0.040 | [-0.082, -0.008] | 0.1469 |
| R9 | GSE29609 | Biomarker V4 | v4 | 96.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.296 | -0.050 | [-0.097, -0.010] | 0.1169 |
| R9 | GSE29609 | Biomarker V3 | v3 | 95.0 | 0.000 | [0.000, 0.000] | — | 0.00 | 0.265 | -0.050 | [-0.097, -0.010] | 0.1169 |
| R9 | GSE29609 | Convergence (data-only) V4 | v4 | 97.0 | 0.000 | [0.000, 0.000] | — | 1.70 | 0.232 | -0.029 | [-0.076, 0.011] | 0.5187 |
| R9 | GSE29609 | Convergence (data-only) V3 | v3 | 98.0 | 0.000 | [0.000, 0.000] | — | 0.84 | 0.203 | -0.040 | [-0.082, -0.007] | 0.1469 |
| R9 | GSE29609 | Omics alone | v4=v3 | 98.0 | 0.000 | [0.000, 0.000] | — | 0.84 | 0.223 | -0.040 | [-0.082, -0.007] | 0.1469 |
| R9 | GSE29609 | Predicted tractability (no ligand) | v4=v3 | 94.9 | 0.000 | [0.000, 0.000] | [0.000, 1.000] | 0.90 | 0.183 | -0.039 | [-0.085, -0.001] | 0.1719 |

### 3.3 ccRCC: V4 minus V3 (paired bootstrap, Holm over the two comparators of each contrast and k)

| contrast | cohort | comparator | k | Δ rate (V4 − V3) | 95 % CI | bootstrap p | Holm p |
|---|---|---|---|---|---|---|---|
| R1 | GSE126964 | Convergence | 50 | -0.022 | [-0.072, 0.005] | 0.3758 | 0.3758 |
| R1 | GSE126964 | Biomarker | 50 | 0.041 | [-0.003, 0.104] | 0.1619 | 0.3238 |
| R1 | GSE126964 | Convergence | 100 | -0.001 | [-0.030, 0.025] | 0.9255 | 0.9255 |
| R1 | GSE126964 | Biomarker | 100 | 0.030 | [0.000, 0.069] | 0.0550 | 0.1099 |
| R1 | GSE126964 | Convergence | 250 | -0.004 | [-0.027, 0.017] | 0.6717 | 0.6717 |
| R1 | GSE126964 | Biomarker | 250 | -0.021 | [-0.044, -0.001] | 0.0370 | 0.0740 |
| R1 | GSE126964 | Convergence | 500 | 0.016 | [0.005, 0.029] | 0.0040 | 0.0080 |
| R1 | GSE126964 | Biomarker | 500 | -0.009 | [-0.025, 0.007] | 0.3008 | 0.3008 |
| R2 | GSE167093 | Convergence | 50 | -0.000 | [-0.009, 0.005] | 1.0000 | 1.0000 |
| R2 | GSE167093 | Biomarker | 50 | 0.022 | [0.000, 0.071] | 0.7476 | 1.0000 |
| R2 | GSE167093 | Convergence | 100 | 0.012 | [-0.023, 0.051] | 0.5137 | 0.5137 |
| R2 | GSE167093 | Biomarker | 100 | 0.036 | [0.000, 0.082] | 0.0890 | 0.1779 |
| R2 | GSE167093 | Convergence | 250 | 0.009 | [-0.001, 0.024] | 0.1229 | 0.2459 |
| R2 | GSE167093 | Biomarker | 250 | 0.004 | [-0.021, 0.029] | 0.7786 | 0.7786 |
| R2 | GSE167093 | Convergence | 500 | 0.004 | [-0.001, 0.011] | 0.2129 | 0.2129 |
| R2 | GSE167093 | Biomarker | 500 | 0.023 | [0.007, 0.040] | 0.0050 | 0.0100 |
| R3 | GSE66272 | Convergence | 50 | -0.040 | [-0.107, 0.004] | 0.1439 | 0.2419 |
| R3 | GSE66272 | Biomarker | 50 | 0.042 | [-0.002, 0.102] | 0.1209 | 0.2419 |
| R3 | GSE66272 | Convergence | 100 | -0.019 | [-0.050, 0.004] | 0.1439 | 0.2879 |
| R3 | GSE66272 | Biomarker | 100 | -0.018 | [-0.067, 0.027] | 0.4558 | 0.4558 |
| R3 | GSE66272 | Convergence | 250 | -0.012 | [-0.040, 0.014] | 0.3998 | 0.3998 |
| R3 | GSE66272 | Biomarker | 250 | -0.031 | [-0.060, -0.005] | 0.0180 | 0.0360 |
| R3 | GSE66272 | Convergence | 500 | -0.016 | [-0.031, -0.004] | 0.0130 | 0.0260 |
| R3 | GSE66272 | Biomarker | 500 | -0.014 | [-0.035, 0.007] | 0.2099 | 0.2099 |
| R4 | Qu2022 | Convergence | 50 | -0.049 | [-0.128, 0.000] | 0.1619 | 0.3238 |
| R4 | Qu2022 | Biomarker | 50 | 0.020 | [-0.010, 0.076] | 0.4498 | 0.4498 |
| R4 | Qu2022 | Convergence | 100 | 0.008 | [-0.007, 0.035] | 0.6017 | 0.8996 |
| R4 | Qu2022 | Biomarker | 100 | 0.010 | [-0.006, 0.037] | 0.4498 | 0.8996 |
| R4 | Qu2022 | Convergence | 250 | 0.061 | [0.028, 0.096] | 0.0010 | 0.0020 |
| R4 | Qu2022 | Biomarker | 250 | 0.064 | [0.029, 0.106] | 0.0010 | 0.0020 |
| R4 | Qu2022 | Convergence | 500 | 0.036 | [0.013, 0.059] | 0.0040 | 0.0080 |
| R4 | Qu2022 | Biomarker | 500 | 0.044 | [0.015, 0.074] | 0.0040 | 0.0080 |
| R5 | GSE73731 | Convergence | 50 | -0.066 | [-0.173, 0.023] | 0.1699 | 0.1699 |
| R5 | GSE73731 | Biomarker | 50 | 0.214 | [0.087, 0.352] | 0.0030 | 0.0060 |
| R5 | GSE73731 | Convergence | 100 | 0.018 | [-0.019, 0.059] | 0.3878 | 0.3878 |
| R5 | GSE73731 | Biomarker | 100 | 0.126 | [0.041, 0.215] | 0.0100 | 0.0200 |
| R5 | GSE73731 | Convergence | 250 | 0.016 | [-0.018, 0.052] | 0.3738 | 0.3738 |
| R5 | GSE73731 | Biomarker | 250 | 0.109 | [0.058, 0.160] | 0.0010 | 0.0020 |
| R5 | GSE73731 | Convergence | 500 | 0.004 | [-0.018, 0.027] | 0.7596 | 0.7596 |
| R5 | GSE73731 | Biomarker | 500 | 0.087 | [0.054, 0.121] | 0.0010 | 0.0020 |
| R6 | GSE73731 | Convergence | 50 | -0.001 | [-0.059, 0.059] | 0.9745 | 0.9745 |
| R6 | GSE73731 | Biomarker | 50 | 0.098 | [-0.004, 0.207] | 0.0650 | 0.1299 |
| R6 | GSE73731 | Convergence | 100 | 0.030 | [0.000, 0.065] | 0.0520 | 0.1039 |
| R6 | GSE73731 | Biomarker | 100 | 0.042 | [-0.023, 0.109] | 0.2069 | 0.2069 |
| R6 | GSE73731 | Convergence | 250 | 0.008 | [-0.019, 0.033] | 0.5627 | 0.5627 |
| R6 | GSE73731 | Biomarker | 250 | 0.085 | [0.043, 0.124] | 0.0010 | 0.0020 |
| R6 | GSE73731 | Convergence | 500 | -0.004 | [-0.021, 0.013] | 0.6467 | 0.6467 |
| R6 | GSE73731 | Biomarker | 500 | 0.041 | [0.015, 0.068] | 0.0020 | 0.0040 |
| R7 | GSE126964 | Convergence | 50 | 0.022 | [-0.007, 0.074] | 0.3158 | 0.3158 |
| R7 | GSE126964 | Biomarker | 50 | 0.102 | [-0.005, 0.228] | 0.0700 | 0.1399 |
| R7 | GSE126964 | Convergence | 100 | 0.012 | [-0.018, 0.047] | 0.4848 | 0.4848 |
| R7 | GSE126964 | Biomarker | 100 | 0.085 | [0.009, 0.168] | 0.0410 | 0.0820 |
| R7 | GSE126964 | Convergence | 250 | 0.033 | [0.007, 0.059] | 0.0080 | 0.0080 |
| R7 | GSE126964 | Biomarker | 250 | 0.067 | [0.028, 0.111] | 0.0030 | 0.0060 |
| R7 | GSE126964 | Convergence | 500 | 0.002 | [-0.013, 0.018] | 0.7396 | 0.7396 |
| R7 | GSE126964 | Biomarker | 500 | 0.036 | [0.008, 0.064] | 0.0150 | 0.0300 |
| R8 | GSE126964 | Convergence | 50 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R8 | GSE126964 | Biomarker | 50 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R8 | GSE126964 | Convergence | 100 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R8 | GSE126964 | Biomarker | 100 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R8 | GSE126964 | Convergence | 250 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R8 | GSE126964 | Biomarker | 250 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R8 | GSE126964 | Convergence | 500 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R8 | GSE126964 | Biomarker | 500 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R9 | GSE29609 | Convergence | 50 | 0.000 | [-0.006, 0.006] | 1.0000 | 1.0000 |
| R9 | GSE29609 | Biomarker | 50 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R9 | GSE29609 | Convergence | 100 | 0.010 | [-0.001, 0.034] | 0.4848 | 0.9695 |
| R9 | GSE29609 | Biomarker | 100 | 0.000 | [0.000, 0.000] | 1.0000 | 1.0000 |
| R9 | GSE29609 | Convergence | 250 | -0.008 | [-0.022, 0.000] | 0.1569 | 0.2079 |
| R9 | GSE29609 | Biomarker | 250 | -0.012 | [-0.029, 0.000] | 0.1039 | 0.2079 |
| R9 | GSE29609 | Convergence | 500 | -0.000 | [-0.006, 0.006] | 0.9935 | 0.9935 |
| R9 | GSE29609 | Biomarker | 500 | -0.004 | [-0.010, 0.000] | 0.1349 | 0.2699 |

**P1 (k = 100, contrasts R1–R4, Holm over 8 tests):**

| comparator | contrasts | improved (Holm p < 0.05) | worse (Holm p < 0.05) | verdict |
|---|---|---|---|---|
| Biomarker | 4 | 0 | 0 | no detectable difference |
| Convergence | 4 | 0 | 0 | no detectable difference |

## 4. Scale 3 · frozen shortlists (descriptive; Wilson 95 % intervals)


### 4.1 Colitis

| contrast | cohort | shortlist | k | measured | replicated | rate | Wilson 95 % CI |
|---|---|---|---|---|---|---|---|
| U1 | GSE243625 | Arm A k=14 · deterministic_target_profile_M14_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U1 | GSE243625 | Arm A k=14 · deterministic_target_profile_no_ligand_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U1 | GSE243625 | Arm A k=14 · deterministic_convergence_v1_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U1 | GSE243625 | Arm A k=14 · deterministic_convergence_data_only_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U1 | GSE243625 | Arm A k=14 · deterministic_expression_alone_top14 | 14 | 14 | 13 | 0.929 | [0.685, 0.987] |
| U1 | GSE243625 | Arm A k=14 · published_no_agent_shortlist_groupA | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U1 | GSE243625 | Arm B single agent k=14 | 14 | 13 | 12 | 0.923 | [0.667, 0.986] |
| U1 | GSE243625 | Arm C team run 1 k=14 | 14 | 13 | 13 | 1.000 | [0.772, 1.000] |
| U1 | GSE243625 | Arm C team run 2 k=14 | 14 | 13 | 13 | 1.000 | [0.772, 1.000] |
| U1 | GSE243625 | Arm C team run 3 k=14 | 14 | 13 | 13 | 1.000 | [0.772, 1.000] |
| U1 | GSE243625 | Arm A k=20 · deterministic_target_profile_M14 | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U1 | GSE243625 | Arm A k=20 · deterministic_target_profile_no_ligand | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U1 | GSE243625 | Arm A k=20 · deterministic_convergence_v1 | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U1 | GSE243625 | Arm A k=20 · deterministic_convergence_data_only | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U1 | GSE243625 | Arm A k=20 · deterministic_expression_alone | 20 | 20 | 19 | 0.950 | [0.764, 0.991] |
| U1 | GSE243625 | spotlight: SERPINB5, REG3A, JAK2 | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| U1 | GSE243625 | spotlight: CXCR2, CXCR1, FCGR2A | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| U2 | GSE243625 | Arm A k=14 · deterministic_target_profile_M14_top14 | 14 | 14 | 5 | 0.357 | [0.163, 0.612] |
| U2 | GSE243625 | Arm A k=14 · deterministic_target_profile_no_ligand_top14 | 14 | 14 | 5 | 0.357 | [0.163, 0.612] |
| U2 | GSE243625 | Arm A k=14 · deterministic_convergence_v1_top14 | 14 | 14 | 2 | 0.143 | [0.040, 0.399] |
| U2 | GSE243625 | Arm A k=14 · deterministic_convergence_data_only_top14 | 14 | 14 | 2 | 0.143 | [0.040, 0.399] |
| U2 | GSE243625 | Arm A k=14 · deterministic_expression_alone_top14 | 14 | 14 | 2 | 0.143 | [0.040, 0.399] |
| U2 | GSE243625 | Arm A k=14 · published_no_agent_shortlist_groupA | 14 | 14 | 2 | 0.143 | [0.040, 0.399] |
| U2 | GSE243625 | Arm B single agent k=14 | 14 | 13 | 4 | 0.308 | [0.127, 0.576] |
| U2 | GSE243625 | Arm C team run 1 k=14 | 14 | 13 | 3 | 0.231 | [0.082, 0.503] |
| U2 | GSE243625 | Arm C team run 2 k=14 | 14 | 13 | 3 | 0.231 | [0.082, 0.503] |
| U2 | GSE243625 | Arm C team run 3 k=14 | 14 | 13 | 3 | 0.231 | [0.082, 0.503] |
| U2 | GSE243625 | Arm A k=20 · deterministic_target_profile_M14 | 20 | 20 | 8 | 0.400 | [0.219, 0.613] |
| U2 | GSE243625 | Arm A k=20 · deterministic_target_profile_no_ligand | 20 | 20 | 8 | 0.400 | [0.219, 0.613] |
| U2 | GSE243625 | Arm A k=20 · deterministic_convergence_v1 | 20 | 20 | 4 | 0.200 | [0.081, 0.416] |
| U2 | GSE243625 | Arm A k=20 · deterministic_convergence_data_only | 20 | 20 | 3 | 0.150 | [0.052, 0.360] |
| U2 | GSE243625 | Arm A k=20 · deterministic_expression_alone | 20 | 20 | 2 | 0.100 | [0.028, 0.301] |
| U2 | GSE243625 | spotlight: SERPINB5, REG3A, JAK2 | 3 | 3 | 1 | 0.333 | [0.061, 0.792] |
| U2 | GSE243625 | spotlight: CXCR2, CXCR1, FCGR2A | 3 | 3 | 0 | 0.000 | [0.000, 0.561] |
| U4 | GSE128682 | Arm A k=14 · deterministic_target_profile_M14_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm A k=14 · deterministic_target_profile_no_ligand_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm A k=14 · deterministic_convergence_v1_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm A k=14 · deterministic_convergence_data_only_top14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm A k=14 · deterministic_expression_alone_top14 | 14 | 14 | 13 | 0.929 | [0.685, 0.987] |
| U4 | GSE128682 | Arm A k=14 · published_no_agent_shortlist_groupA | 14 | 14 | 13 | 0.929 | [0.685, 0.987] |
| U4 | GSE128682 | Arm B single agent k=14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm C team run 1 k=14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm C team run 2 k=14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm C team run 3 k=14 | 14 | 14 | 14 | 1.000 | [0.785, 1.000] |
| U4 | GSE128682 | Arm A k=20 · deterministic_target_profile_M14 | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U4 | GSE128682 | Arm A k=20 · deterministic_target_profile_no_ligand | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U4 | GSE128682 | Arm A k=20 · deterministic_convergence_v1 | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U4 | GSE128682 | Arm A k=20 · deterministic_convergence_data_only | 20 | 20 | 20 | 1.000 | [0.839, 1.000] |
| U4 | GSE128682 | Arm A k=20 · deterministic_expression_alone | 20 | 20 | 19 | 0.950 | [0.764, 0.991] |
| U4 | GSE128682 | spotlight: SERPINB5, REG3A, JAK2 | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| U4 | GSE128682 | spotlight: CXCR2, CXCR1, FCGR2A | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| U5 | GSE128682 | Arm A k=14 · deterministic_target_profile_M14_top14 | 14 | 14 | 5 | 0.357 | [0.163, 0.612] |
| U5 | GSE128682 | Arm A k=14 · deterministic_target_profile_no_ligand_top14 | 14 | 14 | 5 | 0.357 | [0.163, 0.612] |
| U5 | GSE128682 | Arm A k=14 · deterministic_convergence_v1_top14 | 14 | 14 | 8 | 0.571 | [0.326, 0.786] |
| U5 | GSE128682 | Arm A k=14 · deterministic_convergence_data_only_top14 | 14 | 14 | 10 | 0.714 | [0.454, 0.883] |
| U5 | GSE128682 | Arm A k=14 · deterministic_expression_alone_top14 | 14 | 13 | 6 | 0.462 | [0.232, 0.709] |
| U5 | GSE128682 | Arm A k=14 · published_no_agent_shortlist_groupA | 14 | 14 | 4 | 0.286 | [0.117, 0.546] |
| U5 | GSE128682 | Arm B single agent k=14 | 14 | 14 | 6 | 0.429 | [0.214, 0.674] |
| U5 | GSE128682 | Arm C team run 1 k=14 | 14 | 14 | 6 | 0.429 | [0.214, 0.674] |
| U5 | GSE128682 | Arm C team run 2 k=14 | 14 | 14 | 5 | 0.357 | [0.163, 0.612] |
| U5 | GSE128682 | Arm C team run 3 k=14 | 14 | 14 | 5 | 0.357 | [0.163, 0.612] |
| U5 | GSE128682 | Arm A k=20 · deterministic_target_profile_M14 | 20 | 20 | 10 | 0.500 | [0.299, 0.701] |
| U5 | GSE128682 | Arm A k=20 · deterministic_target_profile_no_ligand | 20 | 20 | 10 | 0.500 | [0.299, 0.701] |
| U5 | GSE128682 | Arm A k=20 · deterministic_convergence_v1 | 20 | 20 | 11 | 0.550 | [0.342, 0.742] |
| U5 | GSE128682 | Arm A k=20 · deterministic_convergence_data_only | 20 | 20 | 13 | 0.650 | [0.433, 0.819] |
| U5 | GSE128682 | Arm A k=20 · deterministic_expression_alone | 20 | 19 | 10 | 0.526 | [0.317, 0.727] |
| U5 | GSE128682 | spotlight: SERPINB5, REG3A, JAK2 | 3 | 3 | 1 | 0.333 | [0.061, 0.792] |
| U5 | GSE128682 | spotlight: CXCR2, CXCR1, FCGR2A | 3 | 3 | 1 | 0.333 | [0.061, 0.792] |
| U7 | PXD001608 | Arm A k=14 · deterministic_target_profile_M14_top14 | 14 | 4 | 0 | 0.000 | [0.000, 0.490] |
| U7 | PXD001608 | Arm A k=14 · deterministic_target_profile_no_ligand_top14 | 14 | 4 | 0 | 0.000 | [0.000, 0.490] |
| U7 | PXD001608 | Arm A k=14 · deterministic_convergence_v1_top14 | 14 | 6 | 0 | 0.000 | [0.000, 0.390] |
| U7 | PXD001608 | Arm A k=14 · deterministic_convergence_data_only_top14 | 14 | 6 | 0 | 0.000 | [0.000, 0.390] |
| U7 | PXD001608 | Arm A k=14 · deterministic_expression_alone_top14 | 14 | 5 | 0 | 0.000 | [0.000, 0.434] |
| U7 | PXD001608 | Arm A k=14 · published_no_agent_shortlist_groupA | 14 | 0 | 0 | — | — |
| U7 | PXD001608 | Arm B single agent k=14 | 14 | 7 | 0 | 0.000 | [0.000, 0.354] |
| U7 | PXD001608 | Arm C team run 1 k=14 | 14 | 5 | 0 | 0.000 | [0.000, 0.434] |
| U7 | PXD001608 | Arm C team run 2 k=14 | 14 | 5 | 0 | 0.000 | [0.000, 0.434] |
| U7 | PXD001608 | Arm C team run 3 k=14 | 14 | 5 | 0 | 0.000 | [0.000, 0.434] |
| U7 | PXD001608 | Arm A k=20 · deterministic_target_profile_M14 | 20 | 6 | 0 | 0.000 | [0.000, 0.390] |
| U7 | PXD001608 | Arm A k=20 · deterministic_target_profile_no_ligand | 20 | 6 | 0 | 0.000 | [0.000, 0.390] |
| U7 | PXD001608 | Arm A k=20 · deterministic_convergence_v1 | 20 | 9 | 0 | 0.000 | [0.000, 0.299] |
| U7 | PXD001608 | Arm A k=20 · deterministic_convergence_data_only | 20 | 10 | 0 | 0.000 | [0.000, 0.278] |
| U7 | PXD001608 | Arm A k=20 · deterministic_expression_alone | 20 | 8 | 0 | 0.000 | [0.000, 0.324] |
| U7 | PXD001608 | spotlight: SERPINB5, REG3A, JAK2 | 3 | 2 | 0 | 0.000 | [0.000, 0.658] |
| U7 | PXD001608 | spotlight: CXCR2, CXCR1, FCGR2A | 3 | 1 | 0 | 0.000 | [0.000, 0.793] |

Layer 3 contrasts for the same shortlists are in `results/heldout_v4_summary.csv`; the gene-level table is `results/heldout_v4_shortlists_gene_level.csv`.


### 4.2 ccRCC

| contrast | cohort | shortlist | k | measured | replicated | rate | Wilson 95 % CI |
|---|---|---|---|---|---|---|---|
| R1 | GSE126964 | Arm A k=12 · deterministic_target_profile_top12 | 12 | 12 | 11 | 0.917 | [0.646, 0.985] |
| R1 | GSE126964 | Arm A k=12 · deterministic_convergence_v3_top12 | 12 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R1 | GSE126964 | Arm A k=12 · deterministic_convergence_data_only_top12 | 12 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R1 | GSE126964 | Arm C team run 1 k=11 | 11 | 11 | 10 | 0.909 | [0.623, 0.984] |
| R1 | GSE126964 | Arm C team run 2 k=12 | 12 | 12 | 11 | 0.917 | [0.646, 0.985] |
| R1 | GSE126964 | Arm C team run 3 k=12 | 12 | 12 | 11 | 0.917 | [0.646, 0.985] |
| R1 | GSE126964 | S11 shared (rank-only and team) 9 | 9 | 9 | 9 | 1.000 | [0.701, 1.000] |
| R1 | GSE126964 | S11 team-added 4 | 4 | 4 | 3 | 0.750 | [0.301, 0.954] |
| R1 | GSE126964 | S11 team-dropped 4 | 4 | 4 | 4 | 1.000 | [0.510, 1.000] |
| R1 | GSE126964 | S11 published team 13 | 13 | 13 | 12 | 0.923 | [0.667, 0.986] |
| R1 | GSE126964 | blinding-sensitive VWF, SCARB1, SLC22A8 | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| R1 | GSE126964 | blinding-sensitive PNCK | 1 | 1 | 1 | 1.000 | [0.207, 1.000] |
| R1 | GSE126964 | Convergence V4 entered top 25 | 5 | 5 | 4 | 0.800 | [0.376, 0.964] |
| R1 | GSE126964 | Convergence V4 left top 25 | 5 | 5 | 5 | 1.000 | [0.566, 1.000] |
| R2 | GSE167093 | Arm A k=12 · deterministic_target_profile_top12 | 12 | 12 | 11 | 0.917 | [0.646, 0.985] |
| R2 | GSE167093 | Arm A k=12 · deterministic_convergence_v3_top12 | 12 | 12 | 11 | 0.917 | [0.646, 0.985] |
| R2 | GSE167093 | Arm A k=12 · deterministic_convergence_data_only_top12 | 12 | 11 | 10 | 0.909 | [0.623, 0.984] |
| R2 | GSE167093 | Arm C team run 1 k=11 | 11 | 11 | 11 | 1.000 | [0.741, 1.000] |
| R2 | GSE167093 | Arm C team run 2 k=12 | 12 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R2 | GSE167093 | Arm C team run 3 k=12 | 12 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R2 | GSE167093 | S11 shared (rank-only and team) 9 | 9 | 8 | 8 | 1.000 | [0.676, 1.000] |
| R2 | GSE167093 | S11 team-added 4 | 4 | 4 | 4 | 1.000 | [0.510, 1.000] |
| R2 | GSE167093 | S11 team-dropped 4 | 4 | 4 | 3 | 0.750 | [0.301, 0.954] |
| R2 | GSE167093 | S11 published team 13 | 13 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R2 | GSE167093 | blinding-sensitive VWF, SCARB1, SLC22A8 | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| R2 | GSE167093 | blinding-sensitive PNCK | 1 | 1 | 1 | 1.000 | [0.207, 1.000] |
| R2 | GSE167093 | Convergence V4 entered top 25 | 5 | 3 | 3 | 1.000 | [0.439, 1.000] |
| R2 | GSE167093 | Convergence V4 left top 25 | 5 | 4 | 4 | 1.000 | [0.510, 1.000] |
| R3 | GSE66272 | Arm A k=12 · deterministic_target_profile_top12 | 12 | 11 | 11 | 1.000 | [0.741, 1.000] |
| R3 | GSE66272 | Arm A k=12 · deterministic_convergence_v3_top12 | 12 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R3 | GSE66272 | Arm A k=12 · deterministic_convergence_data_only_top12 | 12 | 11 | 11 | 1.000 | [0.741, 1.000] |
| R3 | GSE66272 | Arm C team run 1 k=11 | 11 | 10 | 9 | 0.900 | [0.596, 0.982] |
| R3 | GSE66272 | Arm C team run 2 k=12 | 12 | 11 | 10 | 0.909 | [0.623, 0.984] |
| R3 | GSE66272 | Arm C team run 3 k=12 | 12 | 11 | 10 | 0.909 | [0.623, 0.984] |
| R3 | GSE66272 | S11 shared (rank-only and team) 9 | 9 | 8 | 8 | 1.000 | [0.676, 1.000] |
| R3 | GSE66272 | S11 team-added 4 | 4 | 4 | 3 | 0.750 | [0.301, 0.954] |
| R3 | GSE66272 | S11 team-dropped 4 | 4 | 4 | 4 | 1.000 | [0.510, 1.000] |
| R3 | GSE66272 | S11 published team 13 | 13 | 12 | 11 | 0.917 | [0.646, 0.985] |
| R3 | GSE66272 | blinding-sensitive VWF, SCARB1, SLC22A8 | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| R3 | GSE66272 | blinding-sensitive PNCK | 1 | 1 | 1 | 1.000 | [0.207, 1.000] |
| R3 | GSE66272 | Convergence V4 entered top 25 | 5 | 5 | 3 | 0.600 | [0.231, 0.882] |
| R3 | GSE66272 | Convergence V4 left top 25 | 5 | 4 | 4 | 1.000 | [0.510, 1.000] |
| R4 | Qu2022 | Arm A k=12 · deterministic_target_profile_top12 | 12 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R4 | Qu2022 | Arm A k=12 · deterministic_convergence_v3_top12 | 12 | 12 | 12 | 1.000 | [0.758, 1.000] |
| R4 | Qu2022 | Arm A k=12 · deterministic_convergence_data_only_top12 | 12 | 11 | 11 | 1.000 | [0.741, 1.000] |
| R4 | Qu2022 | Arm C team run 1 k=11 | 11 | 10 | 10 | 1.000 | [0.722, 1.000] |
| R4 | Qu2022 | Arm C team run 2 k=12 | 12 | 11 | 11 | 1.000 | [0.741, 1.000] |
| R4 | Qu2022 | Arm C team run 3 k=12 | 12 | 11 | 11 | 1.000 | [0.741, 1.000] |
| R4 | Qu2022 | S11 shared (rank-only and team) 9 | 9 | 8 | 8 | 1.000 | [0.676, 1.000] |
| R4 | Qu2022 | S11 team-added 4 | 4 | 3 | 3 | 1.000 | [0.439, 1.000] |
| R4 | Qu2022 | S11 team-dropped 4 | 4 | 4 | 4 | 1.000 | [0.510, 1.000] |
| R4 | Qu2022 | S11 published team 13 | 13 | 11 | 11 | 1.000 | [0.741, 1.000] |
| R4 | Qu2022 | blinding-sensitive VWF, SCARB1, SLC22A8 | 3 | 3 | 3 | 1.000 | [0.439, 1.000] |
| R4 | Qu2022 | blinding-sensitive PNCK | 1 | 1 | 1 | 1.000 | [0.207, 1.000] |
| R4 | Qu2022 | Convergence V4 entered top 25 | 5 | 4 | 4 | 1.000 | [0.510, 1.000] |
| R4 | Qu2022 | Convergence V4 left top 25 | 5 | 4 | 4 | 1.000 | [0.510, 1.000] |

Layer 3 contrasts for the same shortlists are in `results/heldout_v4_summary.csv`; the gene-level table is `results/heldout_v4_shortlists_gene_level.csv`.

## 5. Primary questions

- **P1** (ccRCC V4 against V3): see section 3.3.
- **P2** (colitis HPA): supported = True.
- **P3** (genome-wide agreement): the lower bound of the 95 % interval of ρ is above 0 in 22 of 22 atlas-reference × layer 1/2 contrast pairs.

## 6. Limitations

- Cohort sizes differ widely (from 20 individuals in PXD001608 to 464 tissue samples in Qu 2022); small cohorts have little power, so a low replication rate in PXD001608, GSE14580, GSE12251 or GSE29609 mostly reflects power. The survival cohort also has a cohort-wide factor that moves most genes the same way (ρ = -0.32), which a 39-patient retrospective series cannot disentangle.
- The 12-gene to 20-gene shortlists are short: the Wilson intervals are wide and are descriptive.
- Replication is limited to measured genes; the proteomes cover 5,723 (PXD001608) and 9,262 (Qu 2022) proteins, so top-k lists of low-abundance genes are measured only in part (the column 'measured in top-k' of section 3).
- Bulk contrasts cannot separate cell composition from expression change; this is the question of the colitis composition test, answered here only through HPA.
- The V4 colitis graph carries 32 Open Targets tractability records with an HPA location label (an indirect, location-based HPA signal in the predicted-tractability component); HPA expression and IHC rows are absent.
- The ccRCC V4 convergence differs from V3 only in the replication component, which uses the four M67 cohorts and TCGA-KIRC; the external cohorts here are independent of both.
- Survival (GSE29609, n = 39, 17 deaths) is exploratory.

## 7. Reproducibility

Inputs: `manifests/v4_inputs_audit.json`, `v4_inputs_snapshot.json`, `heldout_v4_manifest.json` (URL, bytes, SHA-256, MD5, UTC time of every file). `scripts/verify_heldout_v4.py` re-checks the integrity of the repositories, the zero data overlap with both graphs, the hashes, the protocol lock, the exact determinism on a second run from the raw files and that the manuscript folders are unmodified.

