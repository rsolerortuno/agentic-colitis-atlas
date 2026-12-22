# Author Release Checklist · Human Decisions Before Merging to `main`

All automated code, deterministic verification, MCP server, FastAPI/Plotly web UI, Docker CI smoke test, ground-truth benchmark, DART analysis, and unified Atlas Factory milestones are complete and verified on stacked feature branches (`204+` offline tests passing, `runs/` untouched).

This single-page checklist isolates the **five exclusively human decisions** required before merging to `main`, updating GitHub Pages, or starting manuscript drafting (Phase 4).

---

## 1. Approve the 6 Phase-1 Claim Corrections (`codex/phase-1-publication`)
- **Where to review:** `docs/phase-1.md` and `src/ucatlas/publication.py` (`CORRECTIONS` table, 5 sentences / 6 claim-check flags out of 677 atomic claims in `runs/2026-11-28/`).
- **Decision required:** Confirm each proposed edit/softening/removal as scientifically accurate, and confirm these 6 cases remain excluded (`eligible_for_blind_test=False`) from any future blind human evaluation.

## 2. Decide Public Redistribution of Third-Party Media (`THIRD_PARTY_NOTICES.md`)
- **Where to review:** `THIRD_PARTY_NOTICES.md` and `scripts/public_summary.py`.
- **Specific items requiring author sign-off:**
  - **9 embedded Visium H&E histological images** (`GSE189184` GSMs + donor metadata in `spatial_viewer.json`): keep in GitHub Pages with confirmed attribution, or publish the trimmed public summary without embedded histology images (linking back to GEO).
  - **29 verbatim PubMed abstract quotes** (checked via Europe PMC in `THIRD_PARTY_NOTICES.md`): confirm fair-use quotation scope or replace with structured paraphrases + PMID links in the public web release.
  - **AlphaGenome outputs:** already explicitly excluded from CC BY 4.0 in `LICENSE`, `README.md`, and the HTML footer (`1704bab` / `d432e85`) — confirm alignment before pushing to `main`.

## 3. Add a `LICENSE` File to `ccrcc-graphrag` (Kidney Portability)
- **Where to review:** `docs/portability-report.md` (`C:\Users\rafae\Documents\ccrcc-graphrag` was audited strictly read-only).
- **Why it matters:** Because `ccrcc-graphrag` currently has no `LICENSE` file, `atlas install ccrcc` marks the installed package `redistributable=False` by policy. Adding an explicit licence and third-party notice inventory in `ccrcc-graphrag` unlocks public redistribution of the renal package alongside `colitis`.

## 4. Clinical / Biological Sign-Off on DART Notes & Rheumatoid Arthritis Example
- **DART compartment audit (`docs/dart-compartment-audit.md`):** Confirm the proposed wording clarifications for `CXCL1` (dual fibroblast + neutrophil expression in Gubatan 2026), `CHI3L1` (lexical false positive from epithelial safety warning), and `SELP` (vascular endothelium grouped under coarse `stromal` lineage).
- **3rd-disease Atlas Factory demonstration (`examples/rheumatoid_arthritis/report.html`):** Review the 3 GEO synovial cohorts (`GSE55235`, `GSE55457`, `GSE77298`), configured weights, and the `16/16` calibrated nominations (`decisions.json`) before citing `ra_synovium` externally.

## 5. Codex Audit & Exact Merge Sequence into `main`
- **Recommended audit handoff:** Pass the stacked branch stack and `REVISION_CODEX_BLOQUES_4_A_6.md` + `REVISION_CODEX_BLOQUE_7.md` to Codex once quota is available.
- **Exact stacked merge order (preserving clean linear history from `main @ af36c9c`):**
  1. `codex/phase-1-publication` (`d432e85`) — Phase 1 corrections, table consistency, rights inventory, pre-filter draft capture.
  2. `phase-2-ranking-stats` (`4883214`) — Noise-free tie-aware AP, paired stratified bootstrap, tie bounds, circularity audit.
  3. `feat/engine-hardening` (`c36cf04`) — Calibrated `0..4` abstention in `decision.py`, `run-all --dry-run/--force` guards, deterministic direction improvements.
  4. `feat/ask-the-atlas` (`76c634f`) — Local read-only packages, `atlas` CLI, LangGraph verified Q&A, privacy-by-default traces, dev/eval suite.
  5. `feat/mcp-and-portability` (`4f1e0e0`) — Multi-omic retrieval priority, `--local-full`, universal read-only `atlas mcp`, `ccrcc` portability, `atlas init/validate/preview`.
  6. `feat/webui-and-mcp-numeric` (`690c928`) — `numeric_annotation` + `numeric_claims` in MCP, FastAPI + Plotly web UI (`atlas serve`), spatial/single-cell plot series, Docker + cost table.
  7. `feat/benchmark-and-dart` (`f6b8ec0`) — 6-set ground-truth benchmark (`benchmark_ground_truth.py`) + DART cell-type directionality & compartment fidelity (`dart_celltype.py`).
  8. `feat/atlas-factory` (`375d793`) — Conversational MCP Atlas Factory + real 3rd-disease `ra_synovium` end-to-end build.
  9. `feat/unified-atlas-template` (HEAD) — Hybrid MCP Atlas + live PubMed/bioRxiv/web prompts, `docker-smoke` CI job, unified colitis-style `report.html` + single-config layers/weights/`0..4` abstention, DART audit, and this checklist.
- **Post-merge verification on `main`:** Confirm GitHub Actions (`unit` + `docker-smoke`) pass green and inspect the live GitHub Pages URL for updated labels, tables, and links.
