# Held-out validation of the V4 atlases (colitis and ccRCC): archive of the results

Independent external (orthogonal) validation of both version 4 atlases on public cohorts that played no part in building either of them. It is **not wet-laboratory validation**. It was run on 2026-12-24 outside both repositories, at no cost and with no language model (seed 42, bootstrap B = 2,000); this folder archives its results on 2026-12-25. Nothing was recomputed for the archive: every file was copied byte for byte and its SHA-256 is in `provenance.json`.

**Pre-registration.** The protocol was written and locked before any held-out file was downloaded (`protocol_lock.json`: locked 2026-12-24T17:58:47+00:00, SHA-256 `ea5e8dd39ff8e407355159fd557e93f1c4dd7df7c3753fefd2cef157f314c488`). The scoring files of both atlases were not touched (`scripts/verify_heldout_v4.py` of the held-out folder checks their SHA-256 against the audited main).

**Start with** `results/heldout_v4_report.md` (all numbers, null and negative results, limits), then `plots/` and `results/heldout_v4_summary.csv`.

| File | Content |
|---|---|
| `results/heldout_v4_report.md` | the report: cohorts and contrasts, Scale 1 (genome-wide agreement), Scale 2 (replication of the top k), Scale 3 (frozen shortlists), primary questions, limits |
| `results/heldout_v4_summary.csv` | every metric with its interval (3,232 rows) |
| `results/heldout_v4_shortlists_gene_level.csv` | gene-level replication of the frozen shortlists |
| `results/heldout_v4_metrics.json` | all metrics in one file |
| `plots/` | `diag_uc_heldout_v4`, `diag_ccrcc_heldout_v4`, `diag_parallel_v4` (PNG 300 dpi and PDF) |
| `cohorts.csv` | the 20 downloaded files: accession, URL, bytes, SHA-256, MD5, time |
| `cached_inputs.csv` | the 3 files read from caches of the atlases (annotations and one series matrix used only for the overlap check) |
| `protocol_lock.json`, `provenance.json` | the lock, the verification summary (32 integrity checks, all passed on 2026-12-24T19:11:43+00:00), the SHA-256 of every archived file and of the scripts that are not archived |

**Not archived here.** The protocol text and the twelve scripts contain the absolute paths of the author's two checkouts, and the locked protocol cannot be edited without breaking its hash, so they stay in the original folder (`outputs/heldout-validation-v4`, 653 MB with the raw downloads, about 4 MB without them); `provenance.json` records their SHA-256. The folder is to be deposited with a persistent identifier together with the repositories. The raw files can be fetched again from the URLs of `cohorts.csv` and compared with the checksums.

**Headline results** (all in `results/heldout_v4_summary.csv`): the atlas effect agrees with the held-out tissue effect genome-wide (Spearman rho 0.83 and 0.77 in two colitis cohorts, 0.86, 0.81 and 0.68 in three renal tumour-normal cohorts, 0.66 against an independent renal proteome); agreement is weak where the disease signal is weak (non-inflamed mucosa 0.15); the colitis proteome cohort has one significant protein of 5,723; overall survival (n = 39) does not replicate (rho -0.32); version 4 of the renal atlas is not detectably better than version 3 out of sample at k = 100. Predicted tractability alone is a tie block, so its top 100 replicates only 1.08 to 1.25 times as often as an arbitrary gene.
