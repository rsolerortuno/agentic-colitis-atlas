# ccRCC Mendelian Randomisation Public-Data Audit (`M40`)

**Audit date:** `2026-12-23`  
**Scope:** Verify empirically whether public clear cell renal cell carcinoma (ccRCC) / kidney cancer GWAS summary statistics and UKB-PPP cis-pQTL instruments exist, and determine the honest coverage-standard classification for the causal-genetics (MR) slot in the `ccrcc` atlas.  
**Rule:** No new data layer is built in Block 9.1; this audit determines the exact classification before `M42` writes the two-atlas coverage standard.

---

## 1. Pre-Specified Audit Outcomes (Fixed Before Inspecting Live Queries)

Before querying EBI GWAS Catalog, three legitimate outcomes were fixed:

1. **Outcome A (`not_implemented` / mislabelled):** Public summary statistics exist AND germline pQTL MR measures the same therapeutic-target construct as in UC → `unavailable_data` is a false omission; re-label as not yet built and queue outside Block 9.1.
2. **Outcome B (`not_applicable_construct` — different biological construct for this disease class):** Public summary statistics exist (so `unavailable_data` is factually wrong), **but** germline pQTL MR on a cancer-incidence GWAS measures lifelong inherited susceptibility to tumour initiation rather than somatic established-tumour state or therapeutic vulnerability → classify under the third coverage category (*not meaningful / different construct for this disease class*).
3. **Outcome C (`unavailable_data` confirmed):** No public ccRCC/RCC GWAS summary statistics exist → retain `unavailable_data` with documented search evidence.

---

## 2. Live Verification Queries (`2026-12-23`)

### 2.1 EBI GWAS Catalog REST API v2 and FTP Summary Statistics

Note: EBI GWAS Catalog v1 endpoints (`/gwas/rest/api/studies/search/...`) returned `HTTP 410 Gone` on `2026-12-23`; all live queries below used **GWAS Catalog REST API v2** (`/gwas/rest/api/v2/studies`) and direct HTTPS checks against `ftp.ebi.ac.uk`.

| Query / Endpoint | Date | Result (`2026-12-23`) |
|---|---|---|
| `GET https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=38671320&size=50` (Purdue et al. 2024, *Nature Genetics* 56:809–818) | `2026-12-23` | **`12` studies returned** (`GCST90320054`–`GCST90320065`), covering multi-ancestry and ancestry-stratified kidney cancer, ccRCC, and papillary RCC (`29,020` cases / `835,670` controls overall). |
| `GET https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90320058` | `2026-12-23` | **Clear cell renal cell carcinoma** (`MONDO_0005005` / `EFO_0000349`), **`752,817` European ancestry individuals** (`PMID:38671320`). |
| `GET https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90320001-GCST90321000/GCST90320058/` | `2026-12-23` | **`HTTP 200 OK`** — publicly downloadable without registration: `GCST90320058.tsv.gz` (`GWAS-SSF v1.0`, `GRCh38`, SAIGE `v1.1.6.2`, `MAF >= 0.005`, MD5 `d570db0decf89e52566ac3d7d514fc48`), `GCST90320058.tsv.gz-meta.yaml`, `md5sum.txt`. |
| `GET https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90320057` + EBI FTP listing | `2026-12-23` | **`HTTP 200 OK`** — Kidney cancer (`MONDO_0005206`), **`25,890` EUR cases / `743,585` EUR controls** (`PMID:38671320`), `GCST90320057.tsv.gz` publicly downloadable. |
| `GET https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90320055` | `2026-12-23` | Multi-ancestry Clear cell renal cell carcinoma (`752,817` EUR + `3,526` African American + `3,457` Hispanic/Latin American, `PMID:38671320`). |
| `GET https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=28598434&size=50` (Scelo et al. 2017, *Nat Commun*) + FTP check | `2026-12-23` | `1` study returned: `GCST004710` (`MONDO_0005086`, `10,784` EUR cases / `20,406` EUR controls); EBI FTP summary-statistics directory returned `HTTP 404 Not Found`. |

### 2.2 Plasma cis-pQTL Instruments (UKB-PPP via Open Targets `26.09`)

Checked locally in the frozen `colitis` processing directory (identical exposure dataset that `uc-graphrag` already uses for plasma MR):

- `data/processed/mr_instruments.parquet`: **`8,013` fine-mapped European cis-pQTL instruments** from UKB-PPP (Open Targets `26.09` credible sets).
- `data/processed/mr_pqtl.parquet`: **`1,693` unique plasma proteins** with at least one usable cis instrument.

Both the exposure instruments (UKB-PPP EUR cis-pQTLs) and the outcome summary statistics (`GCST90320058`, EUR ccRCC, `n = 752,817`, `GRCh38`) are **openly available today without controlled-access permissions**.

---

## 3. Verdict: Outcome B — Different Biological Construct (`not_applicable_construct`), NOT `unavailable_data`

1. **Reject `unavailable_data`:** Calling ccRCC germline MR `unavailable_data` is **factually false**. Full genome-wide ccRCC summary statistics (`GCST90320058`, Purdue et al. 2024) and UKB-PPP cis-pQTL instruments (`1,693` proteins) are both publicly available on EBI FTP / Open Targets. Avoiding false omissions requires checking the repositories live rather than assuming data are absent.
2. **Why germline pQTL MR in ccRCC is a different construct from UC MR:**
   - **In ulcerative colitis (`colitis`):** UC is a chronic immune-mediated inflammatory disease driven by inherited host immune and epithelial-barrier susceptibility acting continuously during active flares. Germline plasma pQTL and gut eQTL MR directly test whether lifelong perturbation of a gene/protein causally alters mucosal inflammation risk, and empirically recover positive therapeutic controls (`IL12B` OR `1.54`, `IL10` OR `0.07`, `CD274` OR `0.60`).
   - **In clear cell renal cell carcinoma (`ccrcc`):** Sporadic ccRCC is a somatic malignancy initiated in >90 % of tumours by somatic chromosome 3p deletion and biallelic `VHL` inactivation, locking HIF-2α constitutively active. The primary therapeutic target questions in established ccRCC concern **somatic tumour-cell state, cell-surface tumour handles** (antibodies, ADCs, radioligands such as `CA9`, `CD70`, `ENPP3`), **somatic cell-line dependencies** (DepMap CRISPR screens, `24` ccRCC lines vs `1,184` others), **somatic mutational drivers** (`VHL`, `PBRM1`, `BAP1`, `SETD2`), and **progression/survival on therapy** (`TCGA-KIRC`, `IMmotion150`, `CheckMate 025`).
   - Running germline plasma pQTL MR against a case-control ccRCC susceptibility GWAS (`GCST90320058`) measures **inherited germline risk of developing a primary kidney tumour over a lifetime** (cancer etiology / prevention), **not** somatic tumour-tissue expression, somatic tumour dependency, or drug efficacy in an established `VHL`-mutant tumour. Moreover, somatic tumour expression is not germline-determined, and normal-kidney cis-eQTL/plasma cis-pQTL effects do not reflect hypoxia-locked somatic transcription in tumour cells.
3. **Why the distinction between *"does not apply"* and *"did not do"* is the backbone of the coverage standard:**
   - **`unavailable_data`**: Public data genuinely do not exist at the audit date (e.g., mucosal protein QTLs in UC colon, documented in `README.md §8`).
   - **`blocked_permissions`**: Data exist under controlled access and access was **not requested** (`M41`: TCGA-KIRC controlled tier `phs000178.v11.p8`, NIDDK IBDGC `phs000345.v1.p1`).
   - **`not_implemented`**: The slot is biologically valid for the disease class and data/methods exist, but the atlas has not built it (e.g., CRISPR perturbation screens in UC or microbiome in either atlas, `M41`; or, if a separate *cancer-prevention / germline-etiology* slot were ever added to `ccrcc`, germline MR using `GCST90320058` × UKB-PPP would sit there as `not_implemented`).
   - **`not_applicable_construct` (*not meaningful for this disease class*)**: Data may exist, yet the assay measures a different biological construct from the slot's therapeutic-target question in this disease class. For the **somatic therapeutic-target causal slot**, ccRCC germline pQTL MR is **`not_applicable_construct`** (replaced functionally in oncology by somatic mutation recurrence, copy-number-to-protein cis effects, and DepMap CRISPR genetic dependency), just as tumour somatic mutations, copy-number alterations, and cancer cell-line CRISPR dependency are **`not_applicable_construct`** in non-neoplastic ulcerative colitis.
