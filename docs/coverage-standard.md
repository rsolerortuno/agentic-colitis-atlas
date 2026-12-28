# Two-Atlas Coverage Standard (`M42` / `M46`): `colitis` and `ccrcc`

**Standard date:** `2026-12-23`  
**Released atlases covered:** `colitis` (`uc-graphrag`, ulcerative colitis, `MONDO:0005101`, chronic immune-mediated inflammatory disease) and `ccrcc` (`ccrcc-graphrag`, clear cell renal cell carcinoma, `MONDO:0005005`, sporadic somatic oncology).  
**Scope & code independence (`M46`):** This document is the **canonical, self-contained definition** of the six-state coverage reporting standard. It does **not** depend on any Python enum, schema class, or retired `factory/` module (`factory/contracts.py` is absent from `main` by design). Rheumatoid arthritis prototypes are retired from `main` and archived under git tags (`archive/ra-v2`, `archive/factory`), and are intentionally excluded from this standard and from the manuscript. No data layer was added to either `colitis` or `ccrcc` to populate this table.

---

## 1. Layer Lifecycle: Self-Contained Six-State Reporting Vocabulary (Terminal vs Transient)

A coverage taxonomy describes what was actually built and verified; it never directs adding layers merely to decorate a matrix. The six lifecycle states partition cleanly into **four terminal states** exercised by released atlases and **two transient build-time states** exited before release:

| Class | State | Standalone Definition | Concrete Example | Expected in a Released Atlas? |
|---|---|---|---|---|
| **Terminal** | `functional_real` | Real public dataset ingested with SHA-256 manifest, computed by deterministic Python, loaded into `kg.sqlite` with `EV:` provenance, and verified (`0` unsupported claims). | `colitis`: 8 GEO bulk cohorts (`MSCCR`–`GSE165512`); `ccrcc`: `CPTAC` discovery + `PDC000411` confirmatory proteomics. | **Yes** |
| **Terminal** | `unavailable_data` | Biologically meaningful for this disease class, audited live against public repositories with date and query logged, and confirmed absent from public data. | `colitis`: human colon-mucosa protein QTL dataset (confirmed absent; colon genetics uses mRNA eQTL instead). | **Yes** (only with documented search) |
| **Terminal** | `blocked_permissions` | Dataset exists under controlled access (e.g. NIH dbGaP / GDC controlled tier) and **access was deliberately not requested** to preserve open-access reproducibility. | `ccrcc`: `TCGA-KIRC` controlled tier (`phs000178.v11.p8`, **not requested**); `colitis`: NIDDK IBDGC (`phs000345.v1.p1`, `phs001721.v1.p1`, **not requested**). | **Yes** (must state *"not requested"*) |
| **Terminal** | `not_implemented` | Slot is biologically valid and public data exist, yet the atlas has not implemented it. | `colitis`: primary human T-cell CRISPR perturbation screens (`OBJECTIVE.md:144`) and microbiome; `ccrcc`: host-associated microbiome. | **Yes** (honest *"did not build"*) |
| **Transient** | `fixture_only` | Synthetic/stub fixture used exclusively during unit testing or early scaffolding prior to ingesting real public data. | Toy two-gene graph (`LCN2`/`AQP8`) built inside `tests/test_engine.py` for offline verifier unit testing. | **No** — exited prior to release |
| **Transient** | `pending_review` | Candidate layer, configuration, or draft narrative awaiting author scientific sign-off before release activation. | A newly processed omics layer prior to human inspection of positive controls and verification pass. | **No** — exited prior to release |

By definition, a released atlas has already passed through and exited `fixture_only` and `pending_review`. Their absence from `colitis` and `ccrcc` is not missing evidence — it is what *"released"* means.

---

## 2. Three Biological/Data Categories per Slot

Every cell in the two-atlas matrix falls into exactly one of three biological/data categories so readers can separate **"does not apply"** from **"did not do"** and **"data do not exist"**:

1. **Present (`functional_real`)** — real public data processed and linked in `kg.sqlite`.
2. **Absent for lack of data, access, or implementation** — `unavailable_data` (live-verified absent), `blocked_permissions` (controlled access, *not requested*), or `not_implemented` (public data exist, not built).
3. **Not meaningful / different construct for this disease class (`not_applicable_construct`)** — even when a public dataset exists, the assay measures a different biological construct from the slot's therapeutic-target question in this disease class.

---

## 3. Three Worked Slot Examples Across Opposite Disease Classes

The two released atlases (`colitis` vs `ccrcc`) instantiate the exact same architectural slots with disease-class-appropriate biology:

1. **Outcome slot (clinical severity / progression):**
   - **`ccrcc`:** Overall survival in `TCGA-KIRC` (`n = 533` patients; `ccB` subtype HR ≈ `2.3`) and progression-free survival / response on therapy (`IMmotion150`, `n = 263`; `CheckMate 025`, `n = 250`).
   - **`colitis`:** Endoscopic mucosal disease activity (`Mayo endoscopic score`: `MSCCR GSE193677 n = 375`, `GSE73661 n = 67`) and paediatric faecal calprotectin (`PROTECT GSE109142 n = 145`).
   - *Design principle:* Identical slot in the biomarker/translational architecture; disease biology dictates the clinical endpoint.

2. **Confounder slot (bulk-tissue mixing gate):**
   - **`ccrcc`:** Tumour purity and immune-microenvironment deconvolution (`CPTAC ESTIMATE`, `CIBERSORT`, `xCell`, `n = 110` tumours) — verifying tumour-cell signal persists at high tumour purity.
   - **`colitis`:** Mucosal cell-composition adjustment (`Gubatan 2026` 9-lineage marker OLS on `MSCCR`, `n = 231` inflamed / `236` control biopsies, `50%`-retained rule separating intrinsic epithelial/stromal change from neutrophil influx).
   - *Design principle:* In **both** atlases, no gene is called a target without passing the disease-specific confounder check.

3. **Causal genetics slot:**
   - **`colitis` (`functional_real`):** Germline Mendelian randomisation using fine-mapped cis instruments on UC GWAS (`GCST004133` de Lange 2017, replicated in FinnGen R12 and Liu 2023): plasma pQTL (`UKB-PPP`, `1,693` proteins, `64` significant, `17` colocalised; recovers `IL12B`, `IL10`, `CD274`), colon-tissue eQTL (`GTEx v10` / `CEDAR`, `5,852` genes), and gut single-cell eQTL (`IBDverse`, `6,895` genes).
   - **`ccrcc` (`not_applicable_construct` for germline pQTL MR; `functional_real` for somatic causal genetics):** Live audit `M40` (`docs/ccrcc-mr-audit.md`, `2026-12-23`) verified that public EUR ccRCC GWAS summary statistics (`GCST90320058`, Purdue et al. 2024 *Nat Genet* `PMID:38671320`, `n = 752,817`, `HTTP 200` on EBI FTP) and `UKB-PPP` cis-pQTLs (`1,693` proteins) **both exist** — rejecting `unavailable_data`. However, germline pQTL MR measures lifelong inherited susceptibility to tumour initiation, not somatic tumour-tissue state or established-tumour vulnerability in `VHL`-deficient ccRCC. In somatic oncology, the causal-genetics slot is filled instead by somatic driver mutations (`CPTAC` + `TCGA-KIRC`, `n = 511` tumours), copy-number-to-protein cis effects, and `DepMap 26Q1` CRISPR cell-line genetic dependency (`24` ccRCC vs `1,184` other lines).

---

## 4. Two-Atlas Coverage Matrix (`colitis` vs `ccrcc`, Zero Arthritis Columns)

Every cell below cites its verified repository proof, sample size `n`, or live-audited documentation (`M40`, `M41`).

| Architectural Slot / Layer | `colitis` (`uc-graphrag`, `MONDO:0005101`) | `ccrcc` (`ccrcc-graphrag`, `MONDO:0005005`) | Category / Evidence Basis |
|---|---|---|---|
| **Bulk transcriptomics (discovery + replication)** | **`functional_real`** — `8` GEO cohorts (`MSCCR GSE193677` `293`/`391`/`340`, `UNIFI`, `PURSUIT`, `GSE16879`, `GSE73661`, `PROTECT`, `RISK`, `GSE165512`; `13,840` genes in all `8` cohorts; `meta.parquet`) | **`functional_real`** — `CPTAC` discovery (`110` tumours / `75` matched normals) + `TCGA-KIRC` (`72` matched pairs; `omics_de`, `tcga_de`) | Present in both; verified in `reproducibility/inputs.json` & `tests/test_portability.py` |
| **Tissue proteomics / phosphoproteomics** | **`functional_real`** (proteomics) — Schniers 2019 untreated UC vs healthy colon (`7,416` proteins; `proteomics.parquet`); phosphoproteomics **`unavailable_data`** (no public UC mucosal phosphoproteome cohort matched to bulk RNA) | **`functional_real`** — `CPTAC` discovery (`110` tumours / `84` pairs, protein + phospho) + `PDC000411` confirmatory (`111` tumours / ~`86` pairs) + kinase activity | Present in both (proteomics); phospho present in `ccrcc`, absent (`unavailable_data`) in `colitis` |
| **Confounder adjustment (cell mix / purity)** | **`functional_real`** — 9-lineage OLS composition adjustment on `MSCCR` (`n = 231` inflamed / `236` control, `8,318` genes; `composition_effect.parquet`) | **`functional_real`** — `CPTAC` tumour purity (`ESTIMATE`, `CIBERSORT`, `xCell`, `n = 110` tumours; `purity` evidence records) | Present in both; mandatory target gate in both atlases |
| **Single-cell RNA-seq** | **`functional_real`** — `4` atlases (`Smillie 2019` `365,492`, `Garrido-Trigo 2023` `46,700`, `Gubatan 2026` `408,930`, `Thomas 2024 GSE282122` `694,801` cells) | **`functional_real`** — `2` atlases (`Li 2022` `178,817`, `Zhang 2021` `20,509` cells; pseudobulk tumour vs proximal tubule) | Present in both |
| **Spatial transcriptomics** | **`functional_real`** — `Xenium 5K` (`6` sections, `619,017` cells), `CosMx` (`2` slides, `88,409` cells), `Visium` (`9` sections, `16,699` deconvolved spots) | **`functional_real`** — `Li 2022` `10x Visium` (`16` sections, `38,836` spots, deconvolved with neighbourhood permutation tests) | Present in both |
| **Clinical outcome / disease activity** | **`functional_real`** — `Mayo endoscopic score` (`MSCCR n = 375`, `GSE73661 n = 67`) + faecal calprotectin (`PROTECT n = 145`) | **`functional_real`** — `TCGA-KIRC` overall survival (`n = 533` patients) + `ClearCode34` subtypes (`ccA` vs `ccB`, HR ≈ `2.3`) | Present in both (disease-class-specific clinical outcome) |
| **Treatment response (baseline vs outcome)** | **`functional_real`** — `6` cohorts (`UNIFI` ustekinumab/placebo, `PURSUIT` golimumab/placebo, `ACT1` infliximab/placebo, `EUCALYPTUS` etrolizumab, `GSE16879`, `GSE73661`) | **`functional_real`** — `3` trial cohorts (`IMmotion150 n = 263`, `Choueiri 2016 n = 16`, `CheckMate 025 n = 250` nivolumab vs everolimus) | Present in both |
| **Germline causal genetics (pQTL / eQTL MR)** | **`functional_real`** — `UKB-PPP` plasma pQTL (`1,693` proteins), `GTEx v10`/`CEDAR` colon eQTL (`5,852` genes), `IBDverse` gut-cell eQTL (`6,895` genes) on `GCST004133` (+ FinnGen R12, Liu 2023) | **`not_applicable_construct`** (for somatic target slot) — audited live in `M40` (`docs/ccrcc-mr-audit.md`, `2026-12-23`): `GCST90320058` (`n = 752,817`) and `UKB-PPP` exist (NOT `unavailable_data`), but germline tumour-initiation risk ≠ somatic tumour-tissue state | Present in `colitis`; different biological construct in `ccrcc` (`M40`) |
| **Mucosal tissue pQTL MR** | **`unavailable_data`** — no public human colon-mucosa protein QTL dataset exists (`README.md §8`, `PROGRESS.md:73`); gut genetics uses mRNA eQTL instead | **`not_applicable_construct`** — somatic tumour state is not germline mucosal pQTL-governed | `unavailable_data` in `colitis`; different construct in `ccrcc` |
| **Somatic mutations, copy number & cancer CRISPR dependency** | **`not_applicable_construct`** — ulcerative colitis is non-neoplastic mucosal inflammation (`PROGRESS.md:86`) | **`functional_real`** — somatic mutations (`CPTAC` + `TCGA-KIRC`, `n = 511`), copy-number cis effects, `DepMap 26Q1` CRISPR (`24` ccRCC vs `1,184` other lines), `PRISM 20Q2` (`5,274` compounds) | Present in `ccrcc`; different construct in `colitis` |
| **Literature relations & external drugs / safety / structure** | **`functional_real`** — `PubTator3` (`299` papers, `203` verbatim relations), `Open Targets 26.09`, `STRING`, `UniProt`, `HPA`, `MGI` mouse models, `AlphaFold DB` (`87` models) + `PDBe-KB` | **`functional_real`** — `PubTator3` / `Europe PMC` (`319` abstracts, `198` verbatim relations), `Open Targets 26.09`, `ChEMBL`, `UniProt`, `HPA`, `SURFY`/`CSPA` surfaceome, `GTEx` proteome, `AlphaFold DB` + `PDBe-KB` | Present in both |
| **Controlled-access individual-level genomics (dbGaP / GDC)** | **`blocked_permissions`** — NIDDK IBDGC (`phs000345.v1.p1`, `phs001721.v1.p1`, verified live `2026-12-23`); **access was not requested** (`docs/coverage-terminal-states.md`) | **`blocked_permissions`** — `TCGA-KIRC` controlled tier (`phs000178.v11.p8`, verified live `2026-12-23`); **access was not requested** (`docs/coverage-terminal-states.md`) | Terminal `blocked_permissions` in both (`M41`) |
| **Primary human immune-cell CRISPR perturbation screens** | **`not_implemented`** — named as optional `M14` slot (`OBJECTIVE.md:144`); public data exist, not implemented (`docs/coverage-terminal-states.md`) | **`not_applicable_construct`** (immune-inflammation T-cell slot; oncology dependency is covered by `DepMap 26Q1` above) | Terminal `not_implemented` in `colitis` (`M41`) |
| **Host-associated microbiome (16S / metagenomics)** | **`not_implemented`** — public cohorts exist, not implemented (`docs/coverage-terminal-states.md`) | **`not_implemented`** — not implemented (`docs/coverage-terminal-states.md`) | Terminal `not_implemented` in both (`M41`) |

---

## 5. Portability Proofs Already Verified in the Repository

This standard supports **an extrapolable software and verification design demonstrated across two opposite disease classes** — it does **not** claim automatic scientific transfer without disease-specific data curation and specialist review:

1. **Zero oncology-specific terms in the shared engine (present on `main` since `M0`, commit `3cf1aa0`):** Automated test `tests/test_engine.py::test_engine_has_no_oncology_specific_terms` scans all `15` engine modules (`graph.py`, `verify.py`, `semantic.py`, `claim_display.py`, `coverage.py`, `provenance.py`, `reproducibility.py`, `search.py`, `literature_entities.py`, `runs.py`, `paths.py`, `config.py`, `ranking_evidence.py`, `assemble.py`, and `mcp_servers/common.py`) and enforces **`0` hits** for `ccrcc|renal|kidney|cptac|tcga|depmap|\bvhl\b`. This proof predates and is entirely independent of the retired `factory/` layer.
2. **Cross-atlas isolation and hot-switching suite (commit `435f0a2`):** `tests/test_portability.py` and `docs/portability-report.md` verify live read-only interoperability across both real `kg.sqlite` graphs (`colitis`: `32,813` nodes / `377,670` evidence / `582,283` claims clean; `ccrcc`: `26,574` nodes / `192,544` evidence / `230,247` claims clean; `19,925` overlapping gene symbols), empirically handle real cross-atlas `evidence_id` collisions (`EV:literature:1f4e8bd4d272`), enforce zero cache/citation bleed across hot switches (`colitis ↔ ccrcc`), and preserve `redistributable = False` when a source atlas lacks a licence file.
3. **Zero data layers added in Block 9.1:** Verifiable directly via `git diff --stat 4d80ff2..HEAD` — Block 9.1 touches exclusively evaluation/power instrumentation, `stale` scope verification, tests, and documentation.
