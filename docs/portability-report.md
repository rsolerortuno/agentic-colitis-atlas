# Multi-Atlas Portability Report (`colitis` vs `ccrcc`) & Atlas Builder

This report documents the empirical portability audit between **`uc-graphrag`** (ulcerative colitis, `MONDO:0005101`) and **`ccrcc-graphrag`** (clear cell renal cell carcinoma, `MONDO:0005005`, inspected strictly read-only), the incompatibilities found before extracting shared code, measured package metrics, cross-atlas isolation tests, and the **Atlas Builder** workflow (`atlas init`, `atlas validate`, `atlas preview`).

---

## 1. Repository & Knowledge Graph Audit (Read-Only Comparison)

| Dimension | `uc-graphrag` (`colitis`) | `ccrcc-graphrag` (`ccrcc`) | Portability Impact |
|---|---|---|---|
| Source SQLite (`data/graph/kg.sqlite`) | `393,506,816` bytes (`39,696` nodes, `384,503` evidence, `592,211` claims) | `141,926,400` bytes (`26,655` nodes, `192,745` evidence, `230,646` claims) | Identical 3-table schema (`nodes`, `evidence`, `claims`) — 100 % reusable by `ReadOnlyAtlasStore` |
| Licence status | MIT (code) + CC BY 4.0 (original outputs); `THIRD_PARTY_NOTICES.md` present | MIT (code) + CC BY 4.0 (original outputs); `LICENSE` and `THIRD_PARTY_NOTICES.md` present since 2026-12-24 (B13) | `ccrcc` packages default to `redistributable=True`, like `colitis`; third-party sources keep their providers' terms (until 2026-12-24 the policy was `False` because the repository had no licence) |
| Evidence ID format | `EV:<type>:<12-hex>` | `EV:<type>:<12-hex>` | Compatible, **but identical IDs collide across atlases** (see §2) |
| Node types | 12 types (`Gene`, `Chunk`, `CellCommunication`, `PathwayActivity`, `Drug`, `Publication`, `Pathway`, `Protein`, `Concept`, `CellType`, `Dataset`, `Disease`) | 11 types (`Gene`, `Chunk`, `Pathway`, `Drug`, `Protein`, `Publication`, `Pocket`, `Concept`, `Dataset`, `CellType`, `Disease`) | `retrieve()` expanded to include `Pocket` alongside `Gene`/`Drug`/`Pathway`/`Protein` |
| Evidence types | 48 total (15 shared, 33 UC-only) | 40 total (15 shared, 25 ccRCC-only) | Multi-omic ranking assigns explicit priorities to known layers and neutral priority (`50`) to unknown types |
| Overlapping genes | `26,557` gene nodes | `20,424` gene nodes | **`19,925` shared gene symbols** (`CA9`, `VHL`, `SERPINB5`, `LCN2`, `VEGFA`, `HILPDA`, `AQP8`, …) |
| Primary DE layer | `expression_meta` (`log2fc`) + `omics_de` (8 cohorts) | `omics_de` (CPTAC RNA/protein/phospho, `log2fc`) + `tcga_de` (`log2fc`) + `sc_tumor_vs_pt` (`log2fc`) | `semantic._de_signs`, `store.plot_data_for_gene`, and `MockLLMClient` extended to handle `tcga_de` and `sc_tumor_vs_pt` |
| Proteomics field | `proteomics_de` uses `log2_ratio` (not `log2fc`) | `omics_de` (`layer="protein"`) uses `log2fc`; `confirmatory_replication` uses `protein_conf_log2fc` | Adapters read `log2_ratio` without mislabeling it as `log2FC`; `plot_data_for_gene` records `metric_field` |
| Cohort metadata field | `omics_de.cohort` (e.g., `GSE193677`) | No `cohort` key on `omics_de`; uses `source` (e.g., `DATASET:CPTAC-CCRCC-RNA`, `DATASET:TCGA-KIRC-RNA`) | `list_cohorts()` groups by `(type, source, cohort)` across DE/multi-omic tables |
| Verbatim literature types | `drug_literature` (59), `pubmed_quote` (8), `literature_relation` (203), `provenance` chunks (6,534 with `sentence`); plus AlphaGenome `genetic_target` (29) | `literature_relation` (198 with `sentence`), `literature_review` (3 with `source_quotes`); `provenance` chunks (3,487) store `pmid` only | Clean exports exclude verbatim sentence/quote tables and AlphaGenome; `--local-full` optionally retains 100 % locally with `redistributable=False` |

---

## 2. Real Incompatibilities Discovered Before Code Extraction

1. **Cross-atlas `evidence_id` collision (empirical finding):**
   - Both graphs hash `REL00000` into **`EV:literature:1f4e8bd4d272`**: in `uc-graphrag` it points to `PMID:39806040` (`SLC6A14` in ulcerative colitis), whereas in `ccrcc-graphrag` it points to `PMID:42331208` (`NDUFA4L2` in ccRCC).
   - Similarly, gene-level hashes such as `7f65da177878` recur across tables in both atlases.
   - **Mitigation:** `ReadOnlyAtlasStore`, `AtlasMCPService`, and `verify_claims_against_store` never share caches across atlases, open the requested `(atlas_id, version)` SQLite read-only per call, and tag every `RetrievedEvidence` and `CitationRef` with `(atlas_id, atlas_version)`. Verified in `tests/test_portability.py::test_cross_atlas_colliding_key_isolation_and_hot_switch`.
2. **Hardcoded ulcerative colitis phrasing in `adapters.py`:**
   - Earlier mock prose hardcoded `"in inflamed UC mucosa"` and `"for UC"`.
   - **Mitigation:** Moved `disease` and `contrast_label` into `AtlasManifest` / `AtlasRef` (`src/ucatlas/atlas_app/adapters_registry.py`), removing all colitis-specific literals from shared query and verification code.
3. **Arbitrary SQLite row order in `evidence_for()`:**
   - For high-evidence genes (`SERPINB5` in UC, `CA9` in ccRCC), `LIMIT 12` returned arbitrary types without `expression_meta` or `proteomics_de`.
   - **Mitigation:** Implemented priority-ordered round-robin ranking across evidence types in `ReadOnlyAtlasStore.evidence_for()`.
4. **Missing licence in `ccrcc-graphrag`:**
   - Documented explicitly in `ATLAS_PROFILES["ccrcc"]` (`redistributable=True` since 2026-12-24, when the ccRCC repository received its `LICENSE`) and enforced by `atlas validate` (which still rejects `redistributable=True` when `license` contains `UNLICENSED`).

---

## 3. Measured Package Sizes, Install Times, and Coverage

Measured on Windows (`Python 3.12.16`, `ATLAS_HOME` in a clean temporary directory):

| Atlas package | Version | Export size (bytes) | Install time | Nodes | Evidence | Claims | Evidence types | Cohorts | Redistributable |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `demo` | `1.0.0` | `55,365` | `91.02 ms` | `8` | `9` | `9` | `4` | `3` | `True` (CC0/MIT) |
| `colitis` (clean) | `2026.11.28` | `399,641,161` | `61.63 s` | `32,813` | `377,670` | `582,283` | `43` | `9` | `True` (CC BY 4.0*) |
| `ccrcc` (clean) | `2026.11.03` | `158,519,062` | `17.29 s` | `26,574` | `192,544` | `230,247` | `38` | `6` | `True` (licence added 2026-12-24; this row was measured on 2026-12-22 with `False`) |

*\*Colitis structured literature summaries (`mouse_colitis_literature`, `shortlist_literature`, `repurposing_literature`, `known_literature`) are kept for local querying; curator `key_papers` excerpts remain flagged for author sign-off before external public bundle upload.*

### Verified Multi-Omic Retrieval & Hot-Switching (`colitis` ↔ `ccrcc`)

- **`SERPINB5` in `colitis@2026.11.28`** (top 6 types returned): `expression_meta`, `proteomics_de`, `omics_de`, `composition_effect`, `mendelian_randomization_gut`, `sc_summary` (`12` verified expression plot series).
  - Verified answer: `SERPINB5 (RNA) is higher in inflamed UC mucosa (log2FC 3.01, source DATASET:META). SERPINB5 protein is recorded as higher in DATASET:PROTEOMICS_SCHNIERS2019.` (2 citations).
- **`CA9` in `ccrcc@2026.11.03`** (top 6 types returned): `omics_de`, `tcga_de`, `purity`, `depmap_dependency`, `somatic_recurrence`, `tcga_survival` (`5` verified expression plot series).
  - Verified answer: `CA9 (RNA) is higher in ccRCC tumour vs normal kidney (log2FC 6.31, source DATASET:CPTAC-CCRCC-RNA).` (1 citation).
- **Cross-atlas rejection:** querying a `ccrcc`-only `tcga_de` `evidence_id` against `colitis` returns `valid_count=0` and lists it in `invalid_ids`; hot-switching `colitis -> ccrcc -> colitis` in the same `AtlasMCPService` and `ask_atlas` process preserves 100 % citation isolation.

---

## 4. What Was Reused vs Adapted

- **Reused unchanged (~90 % of runtime):** `ReadOnlyAtlasStore` SQLite schema, `PackageManager` atomic staging/SHA-256/rollback, `TraceStore` redacted logging, `AtlasMCPService` + `FastMCP` server, `langgraph` verification state machine, and `ucatlas.verify.Verifier`.
- **Adapted (~10 %):** `AtlasProfile` registry (`adapters_registry.py`) for disease metadata/exclusions, `tcga_de`/`sc_tumor_vs_pt` support in `semantic._de_signs`, `log2_ratio`/`protein_conf_log2fc` extraction in `store.py`, and `Pocket` entity resolution.

---

## 5. Atlas Builder Workflow & Rollback Safety

To prepare a new documentary atlas for another disease:

```bash
# 1. Create a reproducible workspace template
atlas init ./my_atlas --atlas-id my_disease --disease "target disease name" --maintainer "Your Name"

# 2. Populate kg.sqlite (3-table schema) and chunks.json, refresh manifest.json checksums

# 3. Validate strictly (exits non-zero and blocks activation on missing IDs, broken citations, duplicates, or source ambiguity)
atlas validate ./my_atlas

# 4. Inspect read-only local preview and issue log
atlas preview ./my_atlas

# 5. Install atomically and verify
atlas install my_disease --source ./my_atlas
atlas doctor

# 6. Restore the previous package version at any time if needed
atlas rollback my_disease
```

---

## 6. Limits (Software Portability ≠ Scientific Certification)

- Passing `atlas validate`, `atlas preview`, and `tests/test_portability.py` proves **software portability and isolation** between `colitis` and `ccrcc` (two atlases sharing the 3-table GraphStore schema).
- It does **not** certify that scientific conclusions, thresholds, or weighting choices transfer automatically to a new disease; specialist/author scientific review remains mandatory before activating or publishing any new atlas.
