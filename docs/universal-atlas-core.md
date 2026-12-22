# Universal Atlas Core · Architecture, Configuration & Licensing

The **Universal Atlas Core** (`src/ucatlas/factory/`) separates disease-agnostic scientific computation, evidence normalization, deterministic verification, and offline visual presentation from disease-specific configurations (`config.yaml`), datasets, weights, and editorial interpretations.

## 1. Layered Architecture (Strict Separation of Concerns)

1. **Declarative Configuration (`config_schema.py`)**
   - Entry point: `config.yaml` (`schema_version: "2.0"`, backward-compatible with legacy `"1.0"` configs with explicit migration warnings).
   - Strict relative-path enforcement (`OptionalParquetSpec` rejects absolute host paths).
   - Zero disease-specific defaults (no colitis fallback values).
   - **Content-bound approval gate:** `compute_config_content_sha256()` hashes the canonical configuration payload excluding approval metadata. Production builds require `approved: true`, `approved_by`, and a matching `approved_config_sha256`. Unapproved or modified configs are blocked unless `--draft-preview` is passed explicitly, which stamps `build_mode: "draft_preview"`, `redistributable: false`, and renders an unmistakable top banner in `report.html`.

2. **Common Data Contract & 6-State Layer Lifecycle (`contracts.py`)**
   - Separates **scientific layers** (`LayerLifecycleRecord`) from **presentation modules** (`PresentationModuleRecord`).
   - Every scientific layer explicitly records six independent boolean states plus machine-readable provenance (`LayerProvenance`):
     - `requested` — enabled in `config.yaml`
     - `implemented` — backed by a real adapter in code (unimplemented layers can never be advertised as active)
     - `available` — authorized source data accessible and verified
     - `processed` — computed cleanly into normalized evidence records
     - `reviewed` — explicitly approved by human review
     - `redistributable` — cleared for external redistribution under verified licensing
   - Written to machine-readable `coverage.json` alongside `inputs.json` and `decisions.json`.

3. **Shared Scientific Modules (`src/ucatlas/factory/`)**
   - `hgnc.py` — Versioned HGNC TSV symbol resolution (approved, previous symbol, optional strict alias, withdrawn/ambiguous logging) and explicit protein-coding locus-group filter with before/after denominators and collision audit.
   - `stability.py` — Reproducible Dirichlet weight-sensitivity analysis (`Dirichlet(concentration * w)`, default `1,000` draws, fixed seed, `90%` central rank interval, top-K inclusion probability), preserving exact zero weights, tracking missing streams explicitly without silent weight redistribution, and checking component score-sum reconciliation (`<= 1e-6`).
   - `pathways_core.py` — One-sided Fisher exact Over-Representation Analysis (ORA) with within-direction Benjamini-Hochberg FDR over the fixed HGNC protein-coding universe, defaulting to **Reactome Pathways (CC0 1.0)** and explicitly separating enrichment from transcription-factor (TF) activity inference.
   - `opentargets_core.py` — Batched Open Targets GraphQL v4 (26.x schema) enrichment for SM/AB/PROTAC tractability, gnomAD LOEUF constraint + curated safety liabilities, and split drug precedence (index-disease clinical vs other-indication repurposing vs broad/ambiguous exclusion), with explicit circularity disclosure.
   - `network_core.py` — STRING v12.0 REST API high-confidence associations differentiating physical/experimental vs functional vs internal atlas edges, with display caps, omission counters, Cytoscape graph payload, and accessible edge table.
   - `proteins3d_core.py` — UniProtKB/Swiss-Prot reviewed entry resolution + AlphaFold DB canonical monomer PDB caching and gzip+base64 offline embedding (no silent isoform substitution), CA pLDDT confidence computation, and textual/no-WebGL fallback.
   - `connectors.py` — Strict validated ingestion for five optional reviewed parquet modalities (`sc_summary`, `spatial_summary`, `proteomics_de`, `mr_results`, `treatment_response`) plus optional derived layers (`tf_activity`, `dart_scores`).
   - `lights.py` — Shared 7-state accessible traffic lights (`green`, `amber`, `red`, `grey`, `blue`, `dash`, `fail`) combining icon, text label, and color, plus unified category definitions (`first_in_class`, `known`, `repurposing`, `clinical`, `biomarkers`).

4. **Deterministic Graph, Verification & Offline Presentation (`pipeline.py`, `render_modular.py`)**
   - Populates a local read-only compatible SQLite evidence graph (`package/kg.sqlite` + `manifest.json`) verified by `ucatlas.verify.Verifier` and `atlas validate`.
   - Browser tabs NEVER recompute scientific rankings or statistics; they display pre-computed, verified payloads only.
   - Zero CDN dependencies: `render_modular.py` embeds local `plotly.min.js`, `cytoscape.min.js`, and `3Dmol-min.js` for single-file `report.html` AND emits an optimized split static site (`--split-site` → `site/index.html` + `site/assets/`) for fast local HTTP hosting.

## 2. Dependencies & Third-Party Licenses

| Component / Source | Role | License / Terms | Distribution Policy |
|---|---|---|---|
| **NCBI GEO / GPL** | Public bulk expression series matrices & platform annotations | Public repository under provider terms | Raw matrices excluded from git/packages; reconstructed via frozen SHA-256 in `inputs.json` |
| **HGNC Complete Set** | Official human gene nomenclature & locus groups | Public / CC0 (EMBL-EBI HGNC) | Cached locally; SHA-256 & version recorded in `inputs.json` & `coverage.json` |
| **Open Targets Platform API v4** | Disease associations, tractability, safety liabilities, drug precedence | CC0 1.0 / Open Targets public API terms | Structured derived summaries stored with provenance; raw API cache gitignored |
| **Reactome Pathways GMT** | Default open pathway ORA collection | CC0 1.0 (Reactome) | Cached locally; SHA-256 recorded. MSigDB Hallmark is NOT bundled due to separate license terms |
| **UniProtKB / Swiss-Prot** | Reviewed human protein annotations & canonical accessions | CC BY 4.0 (UniProt Consortium) | Attributed in provenance & report footer |
| **STRING v12.0 REST API** | High-confidence protein-protein associations | CC BY 4.0 (STRING Consortium) | Attributed in Network tab & provenance |
| **AlphaFold DB (EMBL-EBI / DeepMind)** | Predicted canonical monomer 3D PDB structures | CC BY 4.0 | Embedded gzip+b64 only for capped top canonical models with explicit attribution & predicted-model caveat |
| **Plotly.js (`plotly.offline`)** | Interactive offline charts (volcano, forest, heatmaps, stability) | MIT License | Bundled locally from installed Python `plotly` package (zero CDN) |
| **Cytoscape.js (`cytoscape.min.js`)** | Interactive offline network viewer | MIT License | Bundled locally under `src/ucatlas/report_assets/` (zero CDN) |
| **3Dmol.js (`3Dmol-min.js`)** | Interactive offline WebGL 3D protein structure viewer | BSD-3-Clause License | Bundled locally under `src/ucatlas/report_assets/` (zero CDN) |

## 3. Schema Migration (`1.0` -> `2.0`)

- Existing Block 7 `schema_version: "1.0"` configs continue to load cleanly via `load_atlas_config()` and emit a non-fatal migration notice recommending upgrade to `"2.0"`.
- New configs written by `draft_atlas_config()` default to `schema_version: "2.0"` with `gene_universe`, `sensitivity`, `optional_parquets`, `approved_config_sha256`, and all 13 lifecycle layers explicitly declared.
- CLI usage:
  - Production (requires valid `approved: true`, `approved_by`, and matching `approved_config_sha256`):
    `atlas factory build path/to/config.yaml --split-site`
  - Technical draft preview (unapproved configs; marks `redistributable=False` and adds permanent draft banner):
    `atlas factory build path/to/config.yaml --draft-preview --split-site`
