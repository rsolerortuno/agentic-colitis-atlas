# Supplementary table · Retrospective evaluation

<!-- benchmark:start -->
Retrospective recovery of clinical references. The 59 labels are distinct from the 16 decision cards. Convergence v1 reuses literature and drug history. The target profile excludes direct clinical history but predicted tractability can include ligand history. Earlier trials were excluded from the temporal comparisons, but inputs were not frozen at the cutoffs. The 2018 set is small and the 2016 expansion was exploratory. Tied scores can make single-run top-100 counts unstable.

| Reference | Score | Universe | AUROC (95% CI) | Recall@100 | Median rank |
| --- | --- | --- | --- | --- | --- |
| UC clinical targets | convergence v1 (incl. literature + drugs) | 26,551 | 0.874 (0.836–0.916) | 10/59 (16.9%) | 1,108 |
| UC clinical targets | convergence without literature/tractability | 26,551 | 0.775 (0.715–0.838) | 5/59 (8.5%) | 2,801 |
| UC clinical targets | expression alone | 26,551 | 0.778 (0.721–0.839) | 3/59 (5.1%) | 3,454 |
| UC clinical targets | genetics alone | 26,551 | 0.549 (0.473–0.632) | 4/59 (6.8%) | 11,152 |
| UC clinical targets | tractability alone | 26,551 | 0.782 (0.708–0.864) | 35/59 (59.3%) | 75 |
| UC clinical targets | target profile (M14) | 26,551 | 0.845 (0.803–0.883) | 7/59 (11.9%) | 2,756 |
| UC clinical targets | target profile without tractability | 26,551 | 0.739 (0.679–0.804) | 8/59 (13.6%) | 4,955 |
| UC clinical targets | predicted tractability alone | 26,551 | 0.819 (0.761–0.868) | 0/59 (0.0%) | 3,619 |
| UC clinical targets | biomarker profile (M14) | 26,551 | 0.786 (0.733–0.842) | 3/59 (5.1%) | 3,516 |
| UC clinical targets | target profile, tractability without ligand history | 26,551 | 0.826 (0.784–0.868) | 7/59 (11.9%) | 3,646 |
| UC clinical targets | predicted tractability without ligand history, alone | 26,551 | 0.733 (0.654–0.795) | 0/59 (0.0%) | 3,372 |
| First UC trial ≥ 2018 | convergence v1 (incl. literature + drugs) | 26,496 | 0.770 (0.591–0.933) | 0/4 (0.0%) | 5,766 |
| First UC trial ≥ 2018 | convergence without literature/tractability | 26,496 | 0.714 (0.545–0.869) | 0/4 (0.0%) | 7,007 |
| First UC trial ≥ 2018 | expression alone | 26,496 | 0.665 (0.450–0.823) | 0/4 (0.0%) | 7,020 |
| First UC trial ≥ 2018 | genetics alone | 26,496 | 0.736 (0.621–0.894) | 0/4 (0.0%) | 8,227 |
| First UC trial ≥ 2018 | tractability alone | 26,496 | 0.676 (0.634–0.715) | 0/4 (0.0%) | 8,362 |
| First UC trial ≥ 2018 | target profile (M14) | 26,496 | 0.755 (0.716–0.797) | 0/4 (0.0%) | 5,953 |
| First UC trial ≥ 2018 | target profile without tractability | 26,496 | 0.505 (0.332–0.681) | 0/4 (0.0%) | 9,284 |
| First UC trial ≥ 2018 | predicted tractability alone | 26,496 | 0.937 (0.929–0.944) | 0/4 (0.0%) | 1,626 |
| First UC trial ≥ 2018 | biomarker profile (M14) | 26,496 | 0.707 (0.518–0.848) | 0/4 (0.0%) | 6,096 |
| First UC trial ≥ 2018 | target profile, tractability without ligand history | 26,496 | 0.772 (0.739–0.807) | 0/4 (0.0%) | 5,680 |
| First UC trial ≥ 2018 | predicted tractability without ligand history, alone | 26,496 | 0.952 (0.946–0.958) | 0/4 (0.0%) | 1,229 |
| First UC trial ≥ 2016 | convergence v1 (incl. literature + drugs) | 26,460 | 0.806 (0.717–0.894) | 3/20 (15.0%) | 2,550 |
| First UC trial ≥ 2016 | convergence without literature/tractability | 26,460 | 0.731 (0.616–0.837) | 2/20 (10.0%) | 3,618 |
| First UC trial ≥ 2016 | expression alone | 26,460 | 0.703 (0.583–0.822) | 1/20 (5.0%) | 5,530 |
| First UC trial ≥ 2016 | genetics alone | 26,460 | 0.527 (0.370–0.681) | 2/20 (10.0%) | 11,645 |
| First UC trial ≥ 2016 | tractability alone | 26,460 | 0.544 (0.393–0.705) | 3/20 (15.0%) | 9,405 |
| First UC trial ≥ 2016 | target profile (M14) | 26,460 | 0.798 (0.718–0.872) | 3/20 (15.0%) | 5,437 |
| First UC trial ≥ 2016 | target profile without tractability | 26,460 | 0.674 (0.556–0.797) | 2/20 (10.0%) | 7,062 |
| First UC trial ≥ 2016 | predicted tractability alone | 26,460 | 0.775 (0.645–0.880) | 1/20 (5.0%) | 4,024 |
| First UC trial ≥ 2016 | biomarker profile (M14) | 26,460 | 0.711 (0.596–0.827) | 1/20 (5.0%) | 5,298 |
| First UC trial ≥ 2016 | target profile, tractability without ligand history | 26,460 | 0.811 (0.735–0.881) | 3/20 (15.0%) | 5,170 |
| First UC trial ≥ 2016 | predicted tractability without ligand history, alone | 26,460 | 0.784 (0.652–0.889) | 1/20 (5.0%) | 3,099 |
<!-- benchmark:end -->
