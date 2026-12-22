# Rheumatoid Arthritis Synovium Atlas — Public Data Verification Log

All datasets below were verified directly against their public repository metadata (NCBI GEO series matrices, EBI GWAS Catalog FTP, BioStudies / ArrayExpress IDF/SDRF, and PRIDE REST API) **prior to downloading raw matrices**. No controlled-access datasets, preprints, or conference abstracts are used as data sources.

---

## 1. Bulk Expression Cohorts (M25)

| Accession | Role | Platform | Peer-Reviewed Reference | Total Samples | Exact GEO Metadata Group Breakdown | Contrast Design | Status |
|---|---|---|---|---:|---|---|---|
| **GSE89408** | **Discovery RNA-seq** | `GPL11154` (Illumina HiSeq 2000) | Guo et al. 2018 / Walsh et al. 2016 (PMIDs `28455435`, `28863153`) | **218** | `disease: Rheumatoid arthritis (established)` (95), `disease: Rheumatoid arthritis (early)` (57) → **152 RA**; `disease: Normal` (**28**); `disease: Osteoarthritis` (**22**); `disease: Arthralgia` (10); `disease: Undifferentiated arthritis` (6). Count matrix `GSE89408_GEO_count_matrix_rename.txt.gz` aligns 1:1 with series matrix order (`normal_tissue_1..28`, `OA_tissue_1..22`, `AG_tissue_1..10`, `undiff_tissue_1..6`, `RA_tissue_1..152`). | **Primary:** RA (152) vs Normal healthy (28). **Secondary (disease control):** RA (152) vs OA (22), reported separately because OA synovium has low-grade inflammation. **Additional:** early RA (57) vs established RA (95). | **Accepted (discovery)** |
| **GSE55235** | Replication microarray | `GPL96` (HG-U133A) | Woetzel et al. 2014 (PMID `24690414`, Charite Berlin) | 30 | `rheumatoid arthritis` (10), `healthy control` (10), `osteoarthritis` (10, excluded from RA-vs-healthy contrast). | RA (10) vs healthy control (10) | **Accepted (replication)** |
| **GSE55457** | Replication microarray | `GPL96` (HG-U133A) | Woetzel et al. 2014 (PMID `24690414`, Jena Univ. Hospital) | 33 | `rheumatoid arthritis` (13), `normal control` (10), `osteoarthritis` (10, excluded). Shares PMID `24690414` with GSE55235 (distinct centers and GSMs). | RA (13) vs normal control (10) | **Accepted (replication)** |
| **GSE77298** | Replication microarray | `GPL570` (HG-U133 Plus 2.0) | Broeren et al. 2016 (PMID `26711533`, Radboud UMC Nijmegen) | 23 | `\bRA-\d+` (16), `\bHC-\d+` (7). | RA (16) vs healthy control (7) | **Accepted (replication)** |

### Design Decision: Why OA Is Separated From Healthy Controls
Osteoarthritis (OA) synovium exhibits low-grade chronic synovitis and macrophage/fibroblast activation; pooling OA with healthy synovium attenuates inflammatory effect sizes and conflates disease-specific biology with degenerative joint changes. Therefore:
1. Primary meta-analysis (`GSE89408` discovery + `GSE55235`, `GSE55457`, `GSE77298` replication) strictly compares **RA vs healthy synovium** (191 RA vs 55 healthy total across 4 cohorts).
2. `GSE89408` **RA vs OA** (152 vs 22) is computed and stored separately with explicit `control_type="disease_control"` annotation.
3. `GSE89408` **early RA vs established RA** (57 vs 95) is computed and stored separately as a disease-stage contrast.

---

## 2. Single-Cell Synovium & Composition Adjustment (M27)

| Accession | Tissue & Platform | Peer-Reviewed Reference | Total Samples | Exact Verified Group Breakdown & Files | Decision |
|---|---|---|---|---|---|
| **GSE243917** | Synovial tissue (`GPL24676`, 10x Multiome RNA+ATAC) | Weinand et al. 2024 (PMIDs `38036783`, `38594305`) | **24** | `disease: RA` (22), `disease: OA` (2); pre-annotated lineage `.h5ad.gz` files (`fibroblast`, `myeloid`, `T`, `B`, `endothelial`) + `ALL_raw.h5ad.gz`. | **Accepted (Atlas 1)** — multi-donor synovial atlas with all 5 major lineages |
| **GSE200815** + **GSE246416** | Synovial tissue (`GPL24676`, 10x Chromium single-cell suspension) | Floudas et al. 2022 (PMID `35701153`, 4 RA + 5 PsA) & MacDonald et al. 2024 (PMID `39321281`, 5 Healthy knee synovium) | **14** (4 RA + 5 Healthy + 5 PsA) | `GSE200815_RAW.tar` (4 RA synovial biopsies) + `GSE246416_RAW.tar` (5 healthy knee synovial biopsies, same Glasgow/Alivernini group & platform `GPL24676`). | **Candidate Atlas 2** (verify cell counts & lineage coverage before ingestion) |
| **GSE196150** | Synovial tissue + PBMC (`GPL24676`, 10x) | Meednu et al. 2022 (PMID `35508128`) | 5 | `4` RA synovium biopsies (`GSM5861296`–`GSM5861299`, raw `.h5` matrices) + `1` peripheral blood. **No healthy or OA controls**; B-cell focused study. | **Secondary / RA-only reference** (lacks controls; checked as fallback if needed) |
| **GSE299518** | Knee synovium, cartilage, meniscus (`GPL24676`) | PMID `40721606` (2025) | 3 | Only **1** RA synovium sample (`GSM9040303`), 1 cartilage, 1 meniscus. **No controls and single synovial donor.** | **Rejected as multi-donor atlas** (n=1 synovium, no controls) |
| **E-MTAB-8322** | Synovial tissue macrophages (`10x V2`, ArrayExpress) | Alivernini et al. *Nature Medicine* 2020 | 25+ donors | Sorted synovial macrophages only (`cell type: macrophage`, healthy + active RA + remission). Lacks fibroblasts/T/B/endothelial lineages. | **Not used for whole-synovium attribution** (macrophage-sorted only) |
| **AMP-RA Phase 2 (`syn52297840`)** | Synovial tissue (`70 RA + 9 OA`) | Zhang et al. *Nature* 2023 | 79 | Requires Synapse account and Data Use Agreement (DUA). | **`blocked_permissions`** (not downloaded automatically) |

---

## 3. Genetics & Mendelian Randomisation (M26)

| Accession | Study | Ancestry & Sample Size | Verified Public URL | Role & Caveat |
|---|---|---|---|---|
| **GCST90132223** | Ishigaki et al. *Nat Genet* 2022 (`doi:10.1038/s41588-022-01213-w`, PMID `36333501`) | **European**: 22,350 RA cases / 74,823 controls | `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132223/harmonised/GCST90132223.h.tsv.gz` | **Primary MR outcome** paired strictly with European UKB-PPP cis-pQTLs (no ancestry mixing). |
| **GCST90132222** | Ishigaki et al. *Nat Genet* 2022 | **Multi-ancestry**: 35,871 RA cases / 240,149 controls | `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132222/harmonised/GCST90132222.h.tsv.gz` | **Locus annotation only** (never mixed into European MR). |
| **UKB-PPP cis-pQTL** | Sun et al. *Nature* 2023 (via Open Targets Genetics credible sets) | European plasma proteome | Cached public Open Targets 26.09 credible sets (`ot_pqtl_credible_sets.parquet`) | **Explicit tissue caveat in every record:** GTEx does not include synovium; plasma pQTL / blood immune eQTL is not synovial target tissue. |

---

## 4. Treatment Response Cohorts (M28)

| Accession | Trial / Study | Platform | Peer-Reviewed Reference | Samples | Verification Finding | Status |
|---|---|---|---|---:|---|---|
| **E-MTAB-13733** | STRAP randomised clinical trial (etanercept, tocilizumab, rituximab) | Illumina NovaSeq 6000 | Rivellese et al. *Lancet Rheumatol* 2023 (`doi:10.1016/S2665-9913(23)00241-2`); released on ArrayExpress `2026-01-23` | 210 baseline RA biopsies | BioStudies hosts `idf.txt` and `sdrf.txt` (`acr20_response`, `pathotype`, `Bpoor/Brich`) and raw ENA `FASTQ` URIs (`ERR12528648`...), but **no pre-quantified gene count matrix** and **no per-sample treatment-arm assignment column** in `sdrf.txt`. | **Documented (FASTQ-only, no count matrix / drug arm in SDRF)** |
| **GSE47726** | Baseline synovium prior to anti-TNF therapy | `GPL8234` (Illumina HumanHT-12) | PMIDs `31312201`, `32843099` | **11** | `8` EULAR responders vs `3` EULAR non-responders at 20 weeks (`anti-tnf response 20 weeks`). | **Accepted** (small-n baseline association only; never predictive) |
| **GSE97165** | Paired early RA synovium before & after 6-month triple DMARD | `GPL11154` (Illumina HiSeq 2000) | Walsh et al. (PMID `28863153`) | **38** (19 paired patients) | `19` Baseline vs `19` 6 mo tDMARD paired biopsies (`GSE97165_GEO_count_matrix.txt.gz`). | **Accepted** (paired post-vs-pre tDMARD pharmacodynamic shift) |

---

## 5. Synovial Proteomics (M29)

| Accession | Study | Technology | Peer-Reviewed Reference | Samples & Control Type | Verification Finding | Status |
|---|---|---|---|---|---|---|
| **PXD062696** | Spatial LCM proteomics of FFPE RA synovium | DIA-NN / timsTOF | *Proteomes* 2025 (`doi:10.3390/proteomes13020017`) | **24 samples (10 donors)**: 3 Normal Healthy (`NH`, lining + sublining = 6), 6 RA (lining + fibrous sublining + immune sublining = 16), 1 OA (2). | Direct gene-level quantitative matrix `report-first-pass.unique_genes_matrix.tsv` (730 KB) + `experiment_design.xlsx` openly available on PRIDE FTP! Includes healthy controls (small `n=3` NH vs `n=6` RA). | **Accepted (primary RA vs NH)** |
| **PXD027703** | TMT LC-MS/MS of RA vs OA synovium | TMT6plex / Q Exactive | *J Proteome Res* 2021 (`doi:10.1021/acs.jproteome.1c00399`) | 10 RA vs 12 OA (3 pools per group; **OA control**, not healthy) | PRIDE hosts `Prot.xml` (10 MB), `Pep.xml`, `sdrf.tsv`, and `.raw` files. Inspect `Prot.xml` for TMT channel intensities; if quantitative RA vs OA ratios are present, ingest with OA-control caveat in every record and cap protein traffic light at `amber`. | **Verified pending `Prot.xml` quantification check** |

---

## 6. Spatial Transcriptomics (M30, Conditional)

| Accession | Study | Platform | Peer-Reviewed Reference | Samples | Verification Finding | Status |
|---|---|---|---|---|---|---|
| **GSE347797** | Spatial multi-omics of RA synovial niches | 10x Visium FFPE (`GPL24676`) | *Frontiers in Immunology* Oct 2026 (`doi:10.3389/fimmu.2026.1883263`, **PMID `42964403`**, peer-reviewed) | **12** (`6 RA`, `3 Healthy`, `3 OA`) | `GSE347797_RAW.tar` (CSV, MTX, TSV, JSON) open on GEO FTP. Shares donor IDs (`CT502`, `CT504`, `CT510`, `CT513`, `CT514`, `CT19060`, `CT21045`, `CT23031`) with `PXD062696` (documented). | **Accepted (peer-reviewed open Visium)** |
| **GSE347958** | Companion Xenium panel of RA synovial niches | 10x Xenium FFPE (`GPL33762`) | *Frontiers in Immunology* Oct 2026 (`doi:10.3389/fimmu.2026.1883263`, **PMID `42964403`**, peer-reviewed) | **17** (`9 RA`, `4 Healthy`, `4 OA`; 11 `hMulti_49g` + 6 `5K` panel) | `GSE347958_RAW.tar` (MTX, PARQUET, TSV) open on GEO FTP. | **Candidate companion Xenium** |
| **SCP460** | 3D spatial transcriptomics in RA synovium | Spatial Transcriptomics (ST) | Vickovic et al. *Commun Biol* 2022 (`doi:10.1038/s42003-022-03050-3`) | 3 RA + 3 SpA | Hosted on Broad Single Cell Portal (`SCP460`); API returned HTTP 406 on unauthenticated JSON query (portal login/UI download). | **Documented (superseded by open GEO `GSE347797` / `GSE347958`)** |
