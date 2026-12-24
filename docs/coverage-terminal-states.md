# Declared Terminal Coverage States (`M41`): `blocked_permissions` and `not_implemented`

**Verification date:** `2026-12-23`  
**Scope:** Documentation-only declaration of the two remaining terminal lifecycle states (`blocked_permissions` and `not_implemented`) across the two released atlases (`colitis` and `ccrcc`). No data layer, code change, or ranking change is introduced.

---

## 1. `blocked_permissions` (Controlled-Access Tiers Deliberately Not Requested)

Both atlases operate strictly on public, open-access datasets so any external reader can verify and reproduce results without institutional Data Access Committee (DAC) clearance. Controlled-access tiers exist for both diseases; in every case below, **access was deliberately not requested** (never applied for and never denied).

| Atlas | Controlled-Access Resource | Verified Accession(s) (`2026-12-23`) | What Lies Behind Controlled Access | Status & Mandatory Wording | Open-Access Alternative Used |
|---|---|---|---|---|---|
| **`ccrcc`** | NCI Genomic Data Commons (GDC) project `TCGA-KIRC` (*Kidney Renal Clear Cell Carcinoma*), governed under NIH dbGaP umbrella study for TCGA | **`phs000178.v11.p8`** (*National Institutes of Health The Cancer Genome Atlas (TCGA)*; verified live on NCBI dbGaP & `api.gdc.cancer.gov/projects/TCGA-KIRC`, `2026-12-23`) | Primary raw sequencing reads (BAM/FASTQ), individual-level germline variant calls, protected MAF/VCF files, individual SNP arrays, and restricted clinical text | **`blocked_permissions` — access was not requested** (no dbGaP Data Access Request was submitted). | Open-access TCGA-KIRC gene-expression matrices, survival outcomes (`n = 533` patients, `72` matched pairs via UCSC Xena), and open somatic mutation calls (`cBioPortal`). |
| **`colitis`** | NIDDK Inflammatory Bowel Disease Genetics Consortium (IBDGC) individual-level ulcerative colitis genotyping studies on NCBI dbGaP | **`phs000345.v1.p1`** (*NIDDK IBD Genetics Consortium Ulcerative Colitis Genome-Wide Association Study*) and **`phs001721.v1.p1`** (*NIDDK IBD Genetics Consortium Repository Immunochip*); both verified live on NCBI dbGaP, `2026-12-23` | Individual-level UC/control genotypes, raw intensity/dosage matrices, and restricted clinical sub-phenotypes requiring institutional eRA Commons + DAC approval | **`blocked_permissions` — access was not requested** (no dbGaP Data Access Request was submitted). | Open-access GWAS summary statistics (`GCST004133` de Lange et al. 2017, FinnGen R12, Liu et al. 2023) and Open Targets `26.09` fine-mapped QTL credible sets. |

---

## 2. `not_implemented` (Named Design Slots Not Built in Either Atlas)

These slots are biologically meaningful and named in repository design history, yet neither released atlas implements them. Declaring them explicitly as `not_implemented` distinguishes *"did not build"* from *"public data do not exist"* (`unavailable_data`) and from *"not applicable to this disease class"* (`not_applicable_construct`).

| Slot | Repository Reference | `colitis` Status | `ccrcc` Status | Distinction vs Other States |
|---|---|---|---|---|
| **Primary human immune-cell CRISPR perturbation screens** | Explicitly named as an optional `M14` slot in `OBJETIVO.md:142` (*"Perturbación (opcional): cribados CRISPR publicados en linfocitos T humanos"*) | **`not_implemented`** — named in design (`OBJETIVO.md:142`), never implemented. | *Not applicable as an immune-T-cell inflammation slot*; `ccrcc` instead implements **cancer cell-line CRISPR genetic dependency** (`DepMap 26Q1`, `24` ccRCC vs `1,184` other lines) as `functional_real` for somatic oncology. | Published primary human T-cell CRISPR screens exist in the literature, so this is **not** `unavailable_data` and **not** `blocked_permissions`; it was simply **not implemented**. |
| **Host-associated microbiome (16S rRNA / shotgun metagenomics)** | Named as an out-of-scope host-environment layer during atlas scoping (relevant to mucosal UC inflammation and RCC immunotherapy modulation) | **`not_implemented`** — public cohorts (e.g. HMP2/IBDMDB) exist, but no microbiome layer was implemented. | **`not_implemented`** — no gut/tumour microbiome layer was implemented. | Public datasets exist, so this is **not** `unavailable_data` and **not** `blocked_permissions`; it was **not implemented**. |
| **Germline cancer-predisposition / prevention MR (`ccrcc` etiology slot)** | Audited live in `docs/ccrcc-mr-audit.md` (`M40`, `2026-12-23`): `GCST90320058` (`n = 752,817` EUR ccRCC) × UKB-PPP (`1,693` cis-pQTLs) are openly downloadable | *Covered as `functional_real`* (`mr.py` plasma pQTL + `mr_colon.py` colon & gut-cell eQTL MR). | **`not_applicable_construct`** for the somatic therapeutic-target slot (germline risk ≠ somatic tumour state); the separate *germline-etiology* slot now exists (`B13-M65`, `2026-12-24`): the plasma pQTL layer is **`functional_real`** (1,705 proteins; its pre-registered positive control was **not met**, 1 of 3), while the kidney-tissue and circulating immune-cell layers are **`not_implemented`** (their credible-set extract needs a 2.85 GB Open Targets pass that has not been run). | Preserves the exact boundary between *"does not apply to the somatic target question"* (`not_applicable_construct`) and *"feasible etiology slot not built"* (`not_implemented`). |

---

## 3. Audit Verification

- **Live accession checks (`2026-12-23`):** `phs000178.v11.p8`, `phs000345.v1.p1`, and `phs001721.v1.p1` were verified directly against `https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=<phs>`, and `TCGA-KIRC` against `https://api.gdc.cancer.gov/projects/TCGA-KIRC`.
- **No data or code changes:** Verified by `git diff --stat` (documentation files only).
