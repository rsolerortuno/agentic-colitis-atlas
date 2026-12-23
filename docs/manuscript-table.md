# Supplementary table · Retrospective evaluation

<!-- benchmark:start -->
Retrospective recovery of clinical references (tie-aware step-function Average Precision [AP] as primary metric; midrank AUROC and tie-aware Recall@100 as secondary). Genes without a UC clinical label are unlabeled (untested), not confirmed negatives. Prevalence (n/universe) is the random-ranking AP baseline. Step-function AP groups tied scores by threshold and differs from trapezoidal PR-AUC. The 59 clinical references are distinct from the 16 decision cards (each reference = 1.69 pp of Recall@100). Convergence v1 reuses literature and drug history; the target profile excludes direct UC clinical drug history, while predicted tractability retains ligand history (tested separately without ligand history). The temporal rows below are retrospective (preserved for continuity): ≥ 2018 (n = 4) is descriptive and ≥ 2016 (n = 20) is exploratory retrospective; strictly dated holdouts with inputs frozen before 2016-01-01 and 2020-01-01 (excluding post-cutoff/unknown-dated evidence and non-freezable Open Targets 26.09 snapshots) are reported alongside in docs/temporal-holdout.md and evals/temporal_holdout.json. Intervals use a stratified paired bootstrap (2,000 replicates, seed 42).

| Reference | Score | Universe (prevalence) | AP (95% CI) | AUROC (95% CI) | Recall@100 | Median rank |
| --- | --- | --- | --- | --- | --- | --- |
| UC clinical targets | convergence v1 (incl. literature + drugs) | 26,551 (0.22%) | 0.0614 (0.0259–0.1279) | 0.874 (0.832–0.914) | 10/59 (16.9%) | 1,108 |
| UC clinical targets | convergence without literature/tractability | 26,551 (0.22%) | 0.0356 (0.0105–0.0836) | 0.775 (0.708–0.843) | 5/59 (8.5%) | 2,801 |
| UC clinical targets | expression alone | 26,551 (0.22%) | 0.0108 (0.0065–0.0206) | 0.763 (0.698–0.825) | 3/59 (5.1%) | 3,454 |
| UC clinical targets | genetics alone | 26,551 (0.22%) | 0.0183 (0.0034–0.0712) | 0.559 (0.517–0.610) | 4/59 (6.8%) | 13,741 |
| UC clinical targets | tractability alone | 26,551 (0.22%) | 0.2291 (0.1478–0.3238) | 0.794 (0.726–0.862) | 35/59 (59.3%) | 46 |
| UC clinical targets | target profile (M14) | 26,551 (0.22%) | 0.0618 (0.0176–0.1348) | 0.845 (0.800–0.886) | 7/59 (11.9%) | 2,915 |
| UC clinical targets | target profile without tractability | 26,551 (0.22%) | 0.0540 (0.0125–0.1262) | 0.739 (0.675–0.805) | 8/59 (13.6%) | 4,955 |
| UC clinical targets | predicted tractability alone | 26,551 (0.22%) | 0.0081 (0.0064–0.0096) | 0.816 (0.764–0.860) | 0–49/59 (exp 0.9, 1.6%) | 2,648.5 |
| UC clinical targets | biomarker profile (M14) | 26,551 (0.22%) | 0.0164 (0.0090–0.0356) | 0.786 (0.726–0.845) | 3/59 (5.1%) | 3,516 |
| UC clinical targets | target profile, tractability without ligand history | 26,551 (0.22%) | 0.0654 (0.0158–0.1377) | 0.826 (0.776–0.869) | 7/59 (11.9%) | 3,646 |
| UC clinical targets | predicted tractability without ligand history, alone | 26,551 (0.22%) | 0.0064 (0.0047–0.0084) | 0.731 (0.671–0.789) | 0–36/59 (exp 0.9, 1.5%) | 1,983 |
| First UC trial ≥ 2018 (descriptive, n=4) | convergence v1 (incl. literature + drugs) | 26,496 (0.02%) | 0.0006 (0.0003–0.0026) | 0.770 (0.603–0.934) | 0/4 (0.0%) | 5,766 |
| First UC trial ≥ 2018 (descriptive, n=4) | convergence without literature/tractability | 26,496 (0.02%) | 0.0004 (0.0003–0.0009) | 0.714 (0.556–0.870) | 0/4 (0.0%) | 7,007.5 |
| First UC trial ≥ 2018 (descriptive, n=4) | expression alone | 26,496 (0.02%) | 0.0003 (0.0002–0.0007) | 0.647 (0.419–0.823) | 0/4 (0.0%) | 7,020.5 |
| First UC trial ≥ 2018 (descriptive, n=4) | genetics alone | 26,496 (0.02%) | 0.0004 (0.0002–0.0026) | 0.604 (0.482–0.846) | 0/4 (0.0%) | 13,709.5 |
| First UC trial ≥ 2018 (descriptive, n=4) | tractability alone | 26,496 (0.02%) | 0.0002 (0.0002–0.0002) | 0.495 (0.495–0.496) | 0/4 (0.0%) | 13,378.5 |
| First UC trial ≥ 2018 (descriptive, n=4) | target profile (M14) | 26,496 (0.02%) | 0.0004 (0.0004–0.0006) | 0.755 (0.715–0.795) | 0/4 (0.0%) | 6,563 |
| First UC trial ≥ 2018 (descriptive, n=4) | target profile without tractability | 26,496 (0.02%) | 0.0002 (0.0001–0.0004) | 0.505 (0.331–0.679) | 0/4 (0.0%) | 13,210.2 |
| First UC trial ≥ 2018 (descriptive, n=4) | predicted tractability alone | 26,496 (0.02%) | 0.0008 (0.0007–0.0008) | 0.901 (0.899–0.903) | 0–4/4 (exp 0.1, 1.9%) | 2,626 |
| First UC trial ≥ 2018 (descriptive, n=4) | biomarker profile (M14) | 26,496 (0.02%) | 0.0003 (0.0003–0.0008) | 0.707 (0.533–0.847) | 0/4 (0.0%) | 6,096 |
| First UC trial ≥ 2018 (descriptive, n=4) | target profile, tractability without ligand history | 26,496 (0.02%) | 0.0004 (0.0004–0.0006) | 0.772 (0.738–0.805) | 0/4 (0.0%) | 6,126.5 |
| First UC trial ≥ 2018 (descriptive, n=4) | predicted tractability without ligand history, alone | 26,496 (0.02%) | 0.0010 (0.0010–0.0010) | 0.926 (0.924–0.928) | 0–4/4 (exp 0.1, 2.5%) | 1,967 |
| First UC trial ≥ 2016 (exploratory, n=20) | convergence v1 (incl. literature + drugs) | 26,460 (0.08%) | 0.0117 (0.0031–0.0522) | 0.806 (0.705–0.891) | 3/20 (15.0%) | 2,550 |
| First UC trial ≥ 2016 (exploratory, n=20) | convergence without literature/tractability | 26,460 (0.08%) | 0.0080 (0.0020–0.0358) | 0.731 (0.611–0.844) | 2/20 (10.0%) | 3,618.5 |
| First UC trial ≥ 2016 (exploratory, n=20) | expression alone | 26,460 (0.08%) | 0.0029 (0.0012–0.0106) | 0.686 (0.565–0.803) | 1/20 (5.0%) | 5,530.5 |
| First UC trial ≥ 2016 (exploratory, n=20) | genetics alone | 26,460 (0.08%) | 0.0057 (0.0008–0.0302) | 0.584 (0.507–0.682) | 2/20 (10.0%) | 13,689.5 |
| First UC trial ≥ 2016 (exploratory, n=20) | tractability alone | 26,460 (0.08%) | 0.0091 (0.0008–0.0376) | 0.571 (0.495–0.647) | 3/20 (15.0%) | 13,359 |
| First UC trial ≥ 2016 (exploratory, n=20) | target profile (M14) | 26,460 (0.08%) | 0.0120 (0.0025–0.0529) | 0.798 (0.716–0.871) | 3/20 (15.0%) | 5,437 |
| First UC trial ≥ 2016 (exploratory, n=20) | target profile without tractability | 26,460 (0.08%) | 0.0135 (0.0013–0.0873) | 0.674 (0.556–0.788) | 2/20 (10.0%) | 7,062.5 |
| First UC trial ≥ 2016 (exploratory, n=20) | predicted tractability alone | 26,460 (0.08%) | 0.0023 (0.0015–0.0034) | 0.777 (0.677–0.875) | 0–15/20 (exp 0.3, 1.4%) | 2,609 |
| First UC trial ≥ 2016 (exploratory, n=20) | biomarker profile (M14) | 26,460 (0.08%) | 0.0043 (0.0015–0.0160) | 0.711 (0.586–0.827) | 1/20 (5.0%) | 5,298 |
| First UC trial ≥ 2016 (exploratory, n=20) | target profile, tractability without ligand history | 26,460 (0.08%) | 0.0088 (0.0025–0.0360) | 0.811 (0.732–0.880) | 3/20 (15.0%) | 5,170.5 |
| First UC trial ≥ 2016 (exploratory, n=20) | predicted tractability without ligand history, alone | 26,460 (0.08%) | 0.0027 (0.0016–0.0042) | 0.776 (0.676–0.877) | 0–14/20 (exp 0.4, 1.8%) | 1,956 |

### Pre-specified paired ΔAP comparisons (UC clinical targets, n = 59)

| Comparator (A vs B) | AP (A) | AP (B) | ΔAP (A − B) | 95% paired CI | Two-sided p |
| --- | --- | --- | --- | --- | --- |
| target profile (M14) vs expression alone | 0.0618 | 0.0108 | +0.0510 | [+0.0088, +0.1186] | < 0.001 |
| target profile (M14) vs predicted tractability alone | 0.0618 | 0.0081 | +0.0537 | [+0.0097, +0.1260] | < 0.001 |
| target profile (M14) vs target profile without tractability | 0.0618 | 0.0540 | +0.0078 | [-0.0166, +0.0286] | 0.390 |
| target profile, tractability without ligand history vs predicted tractability without ligand history, alone | 0.0654 | 0.0064 | +0.0590 | [+0.0095, +0.1312] | < 0.001 |
| convergence v1 (incl. literature + drugs) vs convergence without literature/tractability | 0.0614 | 0.0356 | +0.0258 | [+0.0122, +0.0568] | < 0.001 |
| convergence v1 (incl. literature + drugs) vs target profile (M14) | 0.0614 | 0.0618 | -0.0004 | [-0.0406, +0.0285] | 0.919 |
<!-- benchmark:end -->
