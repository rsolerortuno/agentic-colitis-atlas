# Block 8 · Verification & Test Report

- **Date:** 2026-12-22
- **Branch:** `feat/universal-atlas-core`
- **Base commit:** `a0e0f1d7e015a5ff972d74081a90dfaeae635b46` (`feat/unified-atlas-template`)
- **Environment:** Windows 11, Python 3.12 (`uv sync --frozen`), Google Chrome (via Playwright `channel="chrome"`), isolated git worktree (author working tree and `ATLAS_HOME` untouched).

## 1. Test Suite Summary (Exact Counts)

| Category | Command | Passed | Failed | Skipped | Blocked | Not Run | Notes |
|---|---|---:|---:|---:|---:|---:|---|
| **Universal Atlas Core offline & fixture suite** | `pytest -q -m "not network" tests/test_universal_core_contract.py tests/test_hgnc_and_stability.py tests/test_pathways_and_ot_core.py tests/test_network_and_proteins3d.py tests/test_optional_connectors.py tests/test_universal_core_integration.py tests/test_atlas_factory.py` | **17** | **0** | **0** | **0** | **0** | Covers contract v2, content-hash approval, HGNC filter, Dirichlet 1,000-draw stability, Reactome ORA, Open Targets tractability/safety/repurposing, STRING/Cytoscape, AlphaFold/3Dmol, 5 optional connectors (valid/invalid/cross-disease/SHA/species), minimal package, partial package, visual-module invariance, 5-connector full build, total 0/16 abstention, incompatible format rejection, deterministic reproducibility, zero-CDN HTML, and split static site. |
| **Full offline unit & integration suite** | `pytest -q -m "not network"` | **113** | **0** | **107** | **0** | **0** | `107` skipped are colitis/ccRCC data-dependent tests that cleanly skip when `data/processed/` and `data/graph/kg.sqlite` are absent in the isolated worktree (and `semantic.py` read-only guard verified `data/graph/kg.sqlite` is NEVER created during clean runs). |
| **Published benchmark integrity** | `python -c "from ucatlas.publication import regenerate; regenerate(check=True)"` | **1** | **0** | **0** | **0** | **0** | `REGENERATE_OK` — historical published snapshot unchanged. |
| **Ask the Atlas conversational eval harness** | `python evals/eval_ask_atlas.py --check` | **22** (`8/8` dev + `14/14` eval) | **0** | **0** | **0** | **0** | `0` broken citations, `100%` citation coverage, `100%` abstention accuracy, `16/16` CLI=Service equivalence, `10` historical `qa.yaml` questions preserved (`mock-deterministic-v1`, NOT a live LLM benchmark). |
| **RA v2 package validator** | `atlas validate examples/rheumatoid_arthritis_v2/package` | **1** | **0** | **0** | **0** | **0** | `VALID (activation allowed) \| atlas=ra_synovium@2026.12.22-core-draft \| errors=0 warnings=0`. |
| **Ask the Atlas RA v2 consistency check** | Isolated temp `ATLAS_HOME` install + `ask_atlas` + MCP `explore_gene` on `CXCL13` | **1** | **0** | **0** | **0** | **0** | `ASK_ATLAS_CONSISTENCY_OK`: `CXCL13` `log2FC 5.64`, `version=2026.12.22-core-draft`, `redistributable=False`, exact `EV:...` match with `report.html`. |
| **Colitis `scripts/validate_report.py`** | `python scripts/validate_report.py` | **0** | **0** | **0** | **1** | **0** | Requires local `data/graph/kg.sqlite` (not present in isolated clean worktree; historical `reports/uc_report.html` confirmed byte-identical via `git diff a0e0f1d..HEAD -- runs/ reports/uc_report.html examples/rheumatoid_arthritis/` = `0` lines). |
| **Live external-LLM evaluation & Docker CI** | Live remote LLM / GitHub Actions `docker-smoke` | **0** | **0** | **0** | **0** | **2** | Live paid LLM calls intentionally not run per operational rules; `docker-smoke` runs in GitHub Actions Linux CI on PR/push. |

## 2. Real-Chrome Playwright QA (`examples/rheumatoid_arthritis_v2/`)

### 2.1 `file://` Offline Audit (`offline=True`, `1440×900`, clean profile)
- **Active tabs:** `17`
- **Total rendered citation links:** `532`
- **Unique evidence destinations across all tabs:** `337`
- **Broken links:** **`0`**
- **Interactive Plotly charts rendered offline:** **`9`** (`4` Expression incl. Forest plot, `2` Rankings, `2` Validation Dirichlet stability, `1` Pathways)
- **Cytoscape.js network canvases (`#cy-box canvas`):** **`3`**
- **3Dmol.js WebGL structure canvas (`#protein-canvas canvas`):** **`1`** (visually verified on `CXCL13`)
- **External HTTP/HTTPS requests:** **`0`**
- **Failed requests:** **`0`**
- **Console / page errors:** **`0`**

| Tab (`#tab-*`) | Rendered Links | Unique Targets | Broken Links | Plotly Plots | Cytoscape Canvas | 3Dmol Canvas |
|---|---:|---:|---:|---:|---:|---:|
| `overview` | 16 | 16 | 0 | 0 | 0 | 0 |
| `first_in_class` | 33 | 33 | 0 | 0 | 0 | 0 |
| `known` | 28 | 28 | 0 | 0 | 0 | 0 |
| `repurposing` | 72 | 72 | 0 | 0 | 0 | 0 |
| `clinical` | 109 | 109 | 0 | 0 | 0 | 0 |
| `biomarkers` | 31 | 31 | 0 | 0 | 0 | 0 |
| `decision` | 58 | 29 | 0 | 0 | 0 | 0 |
| `coverage` | 0 | 0 | 0 | 0 | 0 | 0 |
| `cohorts` | 3 | 3 | 0 | 0 | 0 | 0 |
| `expression` | 0 | 0 | 0 | 4 | 0 | 0 |
| `candidates` | 67 | 67 | 0 | 2 | 0 | 0 |
| `validation` | 0 | 0 | 0 | 2 | 0 | 0 |
| `pathways` | 30 | 30 | 0 | 1 | 0 | 0 |
| `network` | 43 | 43 | 0 | 0 | 3 | 0 |
| `proteins` | 42 | 42 | 0 | 0 | 0 | 1 |
| `methods` | 0 | 0 | 0 | 0 | 0 | 0 |
| `provenance` | 0 | 0 | 0 | 0 | 0 | 0 |
| **Total (all 17 tabs)** | **532** | **337 (union)** | **0** | **9** | **3** | **1** |

### 2.2 Split Static Site over Local HTTP (`site/index.html`, external requests aborted)
- Local assets served with HTTP 200: `index.html`, `assets/plotly.min.js`, `assets/cytoscape.min.js`, `assets/3Dmol-min.js`, `assets/proteins.b64`.
- Verified active offline: `4` Expression Plotly charts, `3` Cytoscape canvases, `1` 3Dmol WebGL canvas, **`0` external requests**, **`0` console errors**.

### 2.3 Responsive Multi-Viewport Overflow Audit (All 17 Tabs, `offline=True`)
- `1440×900` (desktop): `any_overflow = false` across all 17 tabs.
- `768×1024` (tablet): `any_overflow = false` across all 17 tabs.
- `390×844` (mobile): `any_overflow = false` across all 17 tabs.
- `360×800` (narrow mobile): `any_overflow = false` across all 17 tabs.

### 2.4 Visual Inspection Screenshots (stored outside git in local review scratch folder)
- `ra_v2_overview_1440.png` — Draft preview banner, accessible traffic-light cards, 17-tab navigation bar.
- `ra_v2_decision_1440.png` — `0..4` decision cards with explicit `insufficient_evidence` abstentions (`12/16` filled, `4` abstained).
- `ra_v2_network_1440.png` — Interactive Cytoscape.js STRING v12.0 network + accessible edge table.
- `ra_v2_proteins_1440.png` — Interactive 3Dmol.js WebGL AlphaFold ribbon (`CXCL13`) + pLDDT legend + textual fallback table.

## 3. Integrity & Hygiene Checks
- `git diff --check`: **0 issues**.
- `git diff a0e0f1d7e015a5ff972d74081a90dfaeae635b46..HEAD -- runs/ reports/uc_report.html examples/rheumatoid_arthritis/`: **0 lines changed**.
- Private host paths, secrets, and CDN script tags scanned across committed Block 8 files: **0 matches**.
- CI separation (`.github/workflows/tests.yml`): added explicit `Universal Atlas Core offline & fixture regression suite` step alongside `Full offline unit & integration suite`, `Ask the Atlas` smoke checks, and `docker-smoke`.
