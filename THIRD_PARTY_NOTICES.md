# Third-party materials and release boundaries

Review date: 2026-12-22. Scope: the [baseline](https://github.com/rsolerortuno/agentic-colitis-atlas/tree/af36c9c),
[GitHub Pages](https://rsolerortuno.github.io/agentic-colitis-atlas/), `reports/uc_report.html`, `README.md`, `runs/`,
and packaged/cached data files. The maintainer (author) is responsible for clearance and publication decisions. This
inventory documents provenance and risks; it does not grant third-party rights.

## Licence of the original material

`LICENSE` holds the MIT licence of the code. The terms for the rest of the repository followed the MIT text in that same file until 2026-12-26; they are kept here without change, except that the last sentence points to the inventory below instead of to this file, so that GitHub recognises the MIT licence of the code.

The generated report (reports/), the documentation (docs/, README.md, evals/) and the agent outputs (runs/) are
licensed under Creative Commons Attribution 4.0 International (CC BY 4.0,
https://creativecommons.org/licenses/by/4.0/).

Third-party data used by the pipeline (GEO, Broad Single Cell Portal, Open Targets, GWAS Catalog, UK Biobank
Pharma Proteomics Project, GTEx, CEDAR, IBDverse, AlphaFold DB, PDBe-KB, Human Protein Atlas, PubTator3, Europe PMC,
STRING, UniProt) keeps the terms of its providers. Bundled JavaScript libraries keep their own licences (Plotly.js MIT,
Cytoscape.js MIT, 3Dmol.js BSD-3-Clause; see src/ucatlas/report_assets).

The CC BY grant covers only original material for which the author can grant those rights.
It excludes third-party images, verbatim article extracts, AlphaGenome Atlas scores and
direct AlphaGenome API outputs, including copies embedded in the HTML and run files.
The inventory below gives source-specific attribution and unresolved permissions.

## Master third-party inventory

| Resource | Public location | Provider | Version / snapshot | Applicable terms | Attribution | Redistribution permission | Measure | Owner |
|---|---|---|---|---|---|---|---|---|
| Visium H&E histology images (9 low-res tissue PNGs cropped/resized to JPEG by `spatial_deconv.py`) | `reports/uc_report.html` (embedded) and GitHub Pages `assets/viewer.b64` | Antanaviciute et al. ([PMID 38744246](https://pubmed.ncbi.nlm.nih.gov/38744246/)), GEO [GSE189184](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189184) | GEO record updated 2024-11-18 | Article carries a CC BY indicator in Europe PMC; independent reuse terms for deposited GEO images are not explicitly stated on the series record | Credit Antanaviciute et al. (PMID 38744246), GSE189184, and describe crop/resize/JPEG transformations | Unconfirmed for standalone image redistribution | Excluded from project CC BY grant in the licence section of this file and in the HTML footer; confirm with depositor or strip images / use `scripts/public_summary.py` before repackaging | Author |
| Visium figure captions & sample/donor labels (`GSM5695828`–`GSM5695843`, donor codes e.g. `B5`, region labels) | `reports/uc_report.html`, `assets/viewer.b64`, `data/processed/spatial_viewer.json` | Antanaviciute et al., GEO [GSE189184](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189184) | GEO record updated 2024-11-18 | GEO public metadata terms; sample-level codes originate from the depositor | Cite GSE189184 and PMID 38744246 | Public GEO metadata; review scope before redistributing derived bundles | Documented below; avoid redistributing raw sample-level metadata bundles without review | Author |
| Verbatim PubMed abstract excerpts (29 PMIDs: 23 in `drug_literature.json`, 6 in `pubmed_quotes.json`) | `data/drug_literature.json`, `data/pubmed_quotes.json`, `runs/` review/reading files, report evidence appendix | Respective publishers and authors indexed in PubMed / Europe PMC ([NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)) | Queried 2026-11-27/28; Europe PMC licence check 2026-12-22 | Publisher/journal copyright per PMID (Europe PMC indicators: 7 `cc by`, 2 `cc by-nc`, 1 `cc by-nc-nd`, 19 `unconfirmed`) | Preserve PMID, citation, and verbatim attribution | Mixed / unconfirmed for 22 of 29 PMIDs | Excluded from project CC BY grant; do not blanket-license quotes; prefer links/paraphrase or remove non-CC-BY verbatim excerpts in external releases | Author |
| AlphaGenome 2 API outputs | `data/raw/alphagenome/` (local cache, not in git; `manifest.json` 2026-11-14) | Google DeepMind ([FAQ & terms](https://www.alphagenomedocs.com/faqs.html)) | Cached 2026-11-14 | Non-commercial research use only; no ML training; no clinical decision use; API terms govern raw outputs | Credit Google DeepMind AlphaGenome 2 | Restricted (not redistributable under CC BY) | Keep raw cache outside git and release bundles; excluded from CC BY in the licence section of this file, `GUIDE.md` and the HTML footer | Author + Codex |
| AlphaGenome Atlas predictions | `data/raw/alphagenome/`, `data/processed/alphagenome_*.parquet` (local, not in git) | Google DeepMind ([FAQ & terms](https://www.alphagenomedocs.com/faqs.html)) | Cached 2026-11-14 | Non-commercial research use only; no ML training; no clinical decision use | Credit Google DeepMind AlphaGenome Atlas | Restricted (not redistributable under CC BY) | Excluded from CC BY grant; confirm provider terms before distributing any cached scores | Author |
| Derived AlphaGenome variant tables & narratives | `reports/uc_report.html` (Genetics-first tab), `runs/2026-11-28/` | Derived by `alphagenome_uc.py` / `genetic_targets.py` from AlphaGenome outputs + Open Targets / Lyu 2025 GWAS | 2026-11-14 / 2026-11-28 | Subject to AlphaGenome non-commercial / non-clinical downstream restrictions; 22 signals rest on Lyu 2025 preprint (MIT repo) | Cite AlphaGenome, Open Targets 26.09, and Lyu 2025 | Unconfirmed for CC BY redistribution; verify downstream terms per release | Explicitly excluded from CC BY in the licence section of this file, `GUIDE.md` and the HTML footer; `scripts/public_summary.py` omits variant predictions | Author |
| Public omics, single-cell, GWAS, QTL, proteomics & database inputs | Referenced in `README.md`, `data/README.md`, `reproducibility/inputs.json` (raw files not in git) | GEO, Broad Single Cell Portal (SCP259, SCP3755), CZ CELLxGENE, Open Targets 26.09, GWAS Catalog, FinnGen R12, UKB-PPP, GTEx v10, CEDAR, IBDverse, AlphaFold DB, PDBe-KB, HPA, MGI, PubTator3, Europe PMC, STRING, UniProt, HGNC | Pinned in `data/raw/manifest.json` and `reproducibility/inputs.json` (2026-11-11 manifest) | Each provider's own terms (portal login required for SCP259 and SCP3755) | Retain provider citations in the licence section of this file | Do not bundle raw third-party datasets | Raw datasets remain excluded from git; users download directly under provider terms | Author + Codex |
| Bundled browser JS libraries (`Plotly.js`, `Cytoscape.js`, `3Dmol.js`) | `src/ucatlas/report_assets/`, embedded in `reports/uc_report.html`, split to `site/assets/` | Plotly, Cytoscape Consortium, 3Dmol authors | Bundled versions in `src/ucatlas/report_assets/` | MIT (Plotly.js, Cytoscape.js), BSD-3-Clause (3Dmol.js) | Retain upstream copyright/licence headers (note: HTML carries upstream library contact strings) | Permitted with licence notices | Keep licence notices intact when packaging or splitting for Pages | Codex |
| Historical execution session logs containing local account paths | `runs/2026-11-10_rep2/session.json`, `runs/2026-11-10_single/session.json`, `runs/last_informe_session.json` | Local Claude Code execution logs | 2026-11-10 and 2026-11-14 | Internal operational logs; not required for scientific claims | Maintainer | Do not redistribute raw session logs in external publication packages | Exclude raw session logs from Zenodo/manuscript packages; evaluate redaction or removal from `main` before release | Author |

## AlphaGenome vs CC BY 4.0 consistency check

- **`GUIDE.md` (Licence):** States that the CC BY 4.0 grant excludes third-party images, verbatim article extracts, AlphaGenome Atlas scores and direct AlphaGenome API outputs; the AlphaGenome terms (non-commercial research use, no clinical decision use) are in the inventory above.
- **Licence section of this file (until 2026-12-26 in `LICENSE`):** Explicitly limits the CC BY 4.0 grant to original material for which the author can grant those rights, excluding third-party images, verbatim article extracts, AlphaGenome Atlas scores, and direct AlphaGenome API outputs (including copies embedded in HTML and run files).
- **`reports/uc_report.html` (`report.html.j2` footer):** Updated to state that original report text is CC BY 4.0 excluding third-party images, verbatim quotes, and AlphaGenome outputs, with explicit reference to `LICENSE` and `THIRD_PARTY_NOTICES.md`.
- **Packaging rule:** Do not infer blanket redistribution permission from a service's general research access; review API outputs, Atlas scores, derived tables, and embedded HTML views separately before each Zenodo/preprint or Pages release.

## Tissue viewer inventory (images, captions & metadata)

The decoded viewer in the local Pages build (`assets/viewer.b64`, built from `data/processed/spatial_viewer.json`) contains **9 Visium tissue sections** from GSE189184 (7 inflamed UC, 2 healthy):
- Accessions: `GSM5695828`, `GSM5695829`, `GSM5695834`, `GSM5695835`, `GSM5695837`, `GSM5695838`, `GSM5695839`, `GSM5695840`, `GSM5695843`.
- Captions/metadata included in the viewer: study accession, region state (`UC inflamed` / `Healthy`), study donor codes (e.g., `B5`), spot counts, and deconvolved cell-type shares.
- Avoid redistributing sample-level metadata or embedded H&E images in third-party packages without confirming depositor terms.

## Abstract excerpt inventory (separate licence & presence check)

The licence indicator column comes from the [Europe PMC REST service](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:38744246%20AND%20SRC:MED&format=json&resultType=core), queried by PMID on 2026-12-22. An article-level licence indicator is a prompt to verify the publisher record, not legal clearance for an abstract or figure. `unconfirmed` means the field was absent. Literal matching against `reports/uc_report.html` after entity decoding does not rule out abbreviated, reformatted, or compressed fragments; the source JSON files (`data/drug_literature.json`, `data/pubmed_quotes.json`) hold the full excerpts.

| Source | PMID | Extracts | Literal matches in HTML | Article licence indicator |
|---|---|---:|---:|---|
| drug_literature | [31553833](https://pubmed.ncbi.nlm.nih.gov/31553833/) | 2 | 0 | unconfirmed |
| drug_literature | [37379135](https://pubmed.ncbi.nlm.nih.gov/37379135/) | 2 | 0 | unconfirmed |
| drug_literature | [28467869](https://pubmed.ncbi.nlm.nih.gov/28467869/) | 2 | 0 | unconfirmed |
| drug_literature | [35644166](https://pubmed.ncbi.nlm.nih.gov/35644166/) | 2 | 0 | unconfirmed |
| drug_literature | [34090625](https://pubmed.ncbi.nlm.nih.gov/34090625/) | 2 | 0 | unconfirmed |
| drug_literature | [25695403](https://pubmed.ncbi.nlm.nih.gov/25695403/) | 2 | 0 | unconfirmed |
| drug_literature | [21426372](https://pubmed.ncbi.nlm.nih.gov/21426372/) | 1 | 0 | unconfirmed |
| drug_literature | [39037800](https://pubmed.ncbi.nlm.nih.gov/39037800/) | 2 | 0 | unconfirmed |
| drug_literature | [39706209](https://pubmed.ncbi.nlm.nih.gov/39706209/) | 2 | 0 | unconfirmed |
| drug_literature | [40355364](https://pubmed.ncbi.nlm.nih.gov/40355364/) | 2 | 0 | cc by |
| drug_literature | [33741556](https://pubmed.ncbi.nlm.nih.gov/33741556/) | 2 | 0 | cc by-nc |
| drug_literature | [36623678](https://pubmed.ncbi.nlm.nih.gov/36623678/) | 2 | 0 | cc by-nc-nd |
| drug_literature | [32019854](https://pubmed.ncbi.nlm.nih.gov/32019854/) | 2 | 0 | unconfirmed |
| drug_literature | [35589610](https://pubmed.ncbi.nlm.nih.gov/35589610/) | 1 | 0 | cc by-nc |
| drug_literature | [30944253](https://pubmed.ncbi.nlm.nih.gov/30944253/) | 2 | 0 | unconfirmed |
| drug_literature | [20860546](https://pubmed.ncbi.nlm.nih.gov/20860546/) | 2 | 0 | unconfirmed |
| drug_literature | [31488216](https://pubmed.ncbi.nlm.nih.gov/31488216/) | 2 | 0 | cc by |
| drug_literature | [29268948](https://pubmed.ncbi.nlm.nih.gov/29268948/) | 1 | 0 | unconfirmed |
| drug_literature | [28845751](https://pubmed.ncbi.nlm.nih.gov/28845751/) | 2 | 0 | unconfirmed |
| drug_literature | [37269870](https://pubmed.ncbi.nlm.nih.gov/37269870/) | 1 | 0 | unconfirmed |
| drug_literature | [32468087](https://pubmed.ncbi.nlm.nih.gov/32468087/) | 1 | 0 | unconfirmed |
| drug_literature | [12107836](https://pubmed.ncbi.nlm.nih.gov/12107836/) | 2 | 0 | cc by |
| drug_literature | [15088884](https://pubmed.ncbi.nlm.nih.gov/15088884/) | 1 | 0 | unconfirmed |
| pubmed_quotes | [32401685](https://pubmed.ncbi.nlm.nih.gov/32401685/) | 1 | 0 | unconfirmed |
| pubmed_quotes | [41295942](https://pubmed.ncbi.nlm.nih.gov/41295942/) | 1 | 0 | cc by |
| pubmed_quotes | [29767728](https://pubmed.ncbi.nlm.nih.gov/29767728/) | 1 | 0 | cc by |
| pubmed_quotes | [16227634](https://pubmed.ncbi.nlm.nih.gov/16227634/) | 1 | 0 | unconfirmed |
| pubmed_quotes | [19643954](https://pubmed.ncbi.nlm.nih.gov/19643954/) | 1 | 0 | unconfirmed |
| pubmed_quotes | [11266380](https://pubmed.ncbi.nlm.nih.gov/11266380/) | 1 | 0 | unconfirmed |

## Release options, privacy & historical copies

A pattern scan of tracked text found local Windows user paths in two historical session logs (`runs/2026-11-10_rep2/session.json` and `runs/2026-11-10_single/session.json`), an upstream library contact address inside bundled JS in the HTML, and zero matches for standard API key formats. That scan cannot guarantee absence of other sensitive strings. Exclude raw session logs (`runs/*/session.json`, `runs/last_informe_session.json`), private `.drafts/`, reader batches (`data/claim_check/`), and private review sheets from release packages. Never publish reviewer identities without explicit consent.

To prepare a **limited static alternative** without images, quotes, variant predictions, or raw downloads in a new empty directory, run:

```bash
uv run python scripts/public_summary.py PATH_TO_EMPTY_DIRECTORY/index.html
```

**Open decision (author):** the full report, with the Visium images, the verbatim PubMed excerpts and the derived AlphaGenome tables, is live on GitHub Pages: `.github/workflows/pages.yml` deploys `reports/uc_report.html` whenever that file changes on `main`. Generating or deploying a limited view does not remove the existing `reports/uc_report.html` from Git history, prior commits (including `af36c9c`), raw GitHub URLs, forks, or external caches. The author still has to decide (1) whether to keep the 9 Visium images with confirmed attribution or to switch Pages to the limited view (`scripts/public_summary.py`), (2) whether the scope of the 29 verbatim PubMed excerpts is fair quotation or they become structured paraphrases with PMID links, and (3) whether the derived AlphaGenome tables stay in the public report; after any change, verify the live public URL and downloads.
