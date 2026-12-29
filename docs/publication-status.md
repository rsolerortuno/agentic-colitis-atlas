# Publication status tracker

Updated 2026-12-29 (scientific integrity audit on `audit/validate-t00-t03-20261229`, after Block 18 v2 and the independent MCP release packages merged into `main`). Status taxonomy (never conflate stages):
- **prepared locally**: files and code written on a local branch; not merged and not pushed.
- **validated**: verified locally against frozen data, the test suite and the report validators.
- **deployed**: merged into `main`, pushed, and checked at the public endpoint (GitHub Pages) or in the public repository.
- **published**: deposited with an issued DOI (Zenodo or OSF) or accepted by a journal.

| Item | Status | Evidence | Next action (owner) |
|---|---|---|---|
| Ranking statistics and the audit of circularity and ties (tie-aware average precision, paired bootstrap, Recall@100 bounds) | deployed (`main`) | `src/ucatlas/evaluate.py`, `docs/ranking-audit.md`, `tests/test_evaluate_metrics.py`, `tests/test_result_consistency.py`, `evals/results.json` | none |
| Claim review and the honest labels of the report (LLM-assisted review, scoped *Verified*) | deployed (`main`) | `docs/phase-1.md`, the table of the README | none |
| Reliability audits: tool faults, epistemic blinding, transfer of the verifier to a second disease (Blocks 9 to 12) | deployed (`main`) | `docs/fault-injection.md`, `docs/epistemic-blinding.md`, `docs/block-12/README.md` | none |
| Pre-registration of the 16 decision targets | deployed (`main`) | `preregistration.json` (content SHA-256 `44ecf2aa12139e37573041391552e3ff501b0a63d44e5a21870d245e76885870`), `docs/preregistration.md` | Author: deposit it with a DOI |
| Licence and third-party rights | validated | `LICENSE` (MIT for code), `THIRD_PARTY_NOTICES.md` (CC BY 4.0 for original outputs, with the exclusions), `docs/block-12/artifacts/m57_rights_and_bundle_audit.json` | Author: confirm the third-party exclusions (deposited GSE189184 images, PubMed excerpts, AlphaGenome outputs) before any redistribution outside the repositories |
| Mendelian-randomisation layers: sensitivity to heterogeneity (Block 15) | deployed (`main`) | `evals/block13/b15_mr_sensitivity_colitis.json` | none |
| Second outcome, public comparator, Hartung-Knapp meta-analysis, ablation, archive of the held-out validation (Block 16) | deployed (`main`) | `evals/block13/b16_*.json`, `evals/heldout_v4/README.md`, `evals/history.md` | none |
| Agentic layer of the two atlases made the same, slot by slot, and the blinding corrected (the replies of six tools showed a real symbol under masking) | deployed (`main`) | `docs/agentic-layer-parity.md`, `docs/agentic-layer-contract.json`, `tests/test_agentic_parity.py`, `docs/epistemic-blinding.md` (section 8), `evals/history.md` | none |
| Block 18 v2 Claude arm on structure v2 (X1 model-tiers k=20, X2 4-option, X5 paired blinding 0/401 MCP leaks, X6c complete run at 5 per list) and independent zip-installable MCP release (`colitis-atlas`, `atlas-package-2026.11.28`) | deployed (`main`) | `evals/block13/b18v2_*.json`, `runs/2026-12-26_v2decision1c/`, `reproducibility/atlas_package_release.json`, `docs/model-tiers.md`, `docs/mcp-setup.md` | Codex/Gemini v2 arms optional (`docs/b18v2-other-families`) |
| Scientific integrity audit (T00–T04.1, AlphaGenome track-list guard, structured QA v2, HGNC aliases in `atlas_app`, PNG-to-JSON check, persisted `duplicates_removed`, X5 transcript hashes) | validated (`audit/validate-t00-t03-20261229`) | `audits/README.md`, `audits/tasks.json`, `tests/test_audit_fixes_20261229.py` | Author review before any merge to `main` |
| Independent human evaluation of the statement checks | pending | `docs/evaluator-pack.md`, `docs/block-12/human_validation_pack/` | Author: two independent raters |
| Manuscript (bioRxiv review draft, one article for both atlases) | prepared locally, in a separate folder, not in this repository | the draft cites the commits of both repositories | Author: approve, post, then submit to a journal |
| Persistent identifier (Zenodo or OSF) for the repositories, the pre-registration and the held-out folder | pending | none | Author |
