# Epistemic Blinding (`M22`)

## 1. Pre-Specified Protocol (Fixed Before Running, commit `57029be`)

Following the epistemic-blinding paradigm (`arXiv:2604.06013`), this experiment adds the middle point to the scale already bounded by the closed-book baseline (`evals/baselines.json`: `70%` UC clinical targets, memory only) and the normal GraphRAG team runs (`21%` UC clinical targets, full gene names + data).

- **Blinding transformation:** Every MCP tool response passing through `src/ucatlas/mcp_servers/common.py::clean()` is scrubbed ONLY when `ATLAS_BLINDING_MAP` is explicitly set (byte-for-byte invariant when unset).
- **Opaque identifiers:** Deterministic seeded mapping (`--seed 42`) maps `45,326` HGNC genes, `101,568` aliases/previous symbols, and `45,695` UniProt protein names to opaque IDs (`GENE_00001` .. `GENE_45326`). The reverse map stays strictly outside `RUN_DIR` (`data/blinding/seed_42/map.json`), and the blinded specialists run with **zero filesystem tools** and **zero literature tools** (`agente-literatura` excluded by design because verbatim quotes name the gene).
- **Zero-leakage audit:** `0` leaks on `IL8`/`CXCL8`, `NDUFA4L2`/`COXFA4L2`, `p40`/`IL12B`, `maspin`/`maspina`/`SERPINB5`, and **`0` real HGNC symbols leaked** into `runs/2026-12-22_blinded/findings.json`.
- **Pre-specified interpretation rule:** Target-list `Jaccard >= 0.70` (blinded vs normal) indicates primarily data-driven selection; `Jaccard < 0.70` indicates substantial reliance on gene-name prior knowledge (reported verbatim without tuning).

## 2. Live Results (Claude Opus 5.5, `runs/2026-12-22_blinded`, `evals/epistemic_blinding.json`)

| Metric | Closed-book Opus 5.5 (`evals/baselines.json`) | **Blinded 5-specialist + orchestrator Opus 5.5 (`M22`)** | Normal GraphRAG team runs (archived, `n=3`) |
|---|---|---|---|
| **Candidates that are UC clinical targets** | `70%`, `60%`, `70%` | **`21.4%` (`3/14`)** | `21%`, `21%`, `21%` |
| **Candidates in data-only top 500** | `50%`, `60%`, `50%` | **`100.0%` (`14/14`)** | `100%`, `100%`, `100%` |
| **Target-list Jaccard vs normal team** | `0.11`–`0.25` (internal `0.72`) | **`0.333`** (`2026-11-09`) / **`0.355`** (`2026-11-10`, `8/14` core overlap) | `0.76` (internal mean pairwise) |
| **Valid gene-linked `EV:` citations (unblinded)** | `0` (no evidence cited) | **`62/62` (`100%`)** valid gene-linked `EV:` IDs (`0` broken, `0` wrong-gene; single-pass prompt omitted `numeric_annotation` revision loop) | `120`, `116`, `119` (`0` unsupported after revision loop) |
| **Context-leakage guess rate (zero-tool Opus 5.5)** | N/A | **`50.0%` (`7/14`)** — **`7/7` (`100%`)** drugged genes vs **`0/7` (`0%`)** undrugged omics genes | N/A |

- **Blinded 14 selected targets (unblinded):** `CXCR2`, `CXCR1`, `JAK2`, `CD274`, `IL12B`, `CXCL8`, `DUOX2`, `SERPINB5`, `CHI3L1`, `REG3A`, `DEFA6`, `IL1B`, `SLC26A2`, `CLDN8`.
- **Core overlap with normal `2026-11-10` team (`8/14`):** `CXCR2`, `CXCR1`, `JAK2`, `CD274`, `IL12B`, `CXCL8`, `DUOX2`, `CHI3L1`.
- **Pre-specified verdict:** **`prior_knowledge_dependent` (`Jaccard = 0.333–0.355 < 0.70`)**. While blinding preserves the exact clinical-target share (`21.4%` vs `21%`, far from closed-book `70%`) and `100%` data-only top-500 grounding (`14/14`), removing gene names and `agente-literatura` shifts the non-core `6/14` slots away from well-known named genes (`IDO1`, `MMP1`, `S100A8`, `HMGCS2`, `CHRDL2`, `XKR9`) toward raw omics leaders (`SERPINB5`, `REG3A`, `DEFA6`, `IL1B`, `SLC26A2`, `CLDN8`).

## 3. Context-Leakage Audit (Side-Channel Discovery)

| Opaque ID | Real Gene | Zero-Tool Guess | Correct? | Confidence | Clue Used by Guesser |
|---|---|---|---|---|---|
| `GENE_26408` | `CXCR2` | `CXCR2` | **Yes** | high | Drug name `reparixin` + rank-1 neutrophil receptor |
| `GENE_21464` | `CXCR1` | `CXCR1` | **Yes** | high | Paired receptor with `reparixin` / neutrophil sender |
| `GENE_19942` | `JAK2` | `JAK2` | **Yes** | high | Drug names `fedratinib`, `XL-019`, `AT-9283` |
| `GENE_14965` | `CD274` | `CD274` | **Yes** | high | Drug names `sugemalimab`, `atezolizumab` + protective MR |
| `GENE_35297` | `IL12B` | `IL12B` | **Yes** | medium | Top IBD Open Targets + risk-raising plasma MR + approved antibodies |
| `GENE_14150` | `CXCL8` | `CXCL8` | **Yes** | high | Ligand for `CXCR1`/`CXCR2` neutrophil loop |
| `GENE_16463` | `IL1B` | `IL1B` | **Yes** | high | Drug names `canakinumab`, `lutikizumab`, `gevokizumab` |
| `GENE_08822` | `DUOX2` | `S100A9` | No | low | Large RNA + proteomics increase (no drug) |
| `GENE_09536` | `SERPINB5` | `REG1A` | No | low | Epithelial-intrinsic Cycling TA increase (no drug) |
| `GENE_34116` | `CHI3L1` | `MMP3` | No | low | Stromal/fibroblast top biomarker (no drug) |
| `GENE_35262` | `REG3A` | `DUOX2` | No | low | Epithelial-intrinsic secretory/goblet (no drug) |
| `GENE_18518` | `DEFA6` | `SLC6A14` | No | low | Epithelial goblet-weighted, zero genetics/drugs |
| `GENE_26700` | `SLC26A2` | `AQP8` | No | medium | Strongest enterocyte downregulation (no drug) |
| `GENE_33903` | `CLDN8` | `SLC26A3` | No | low | Downregulated epithelial biomarker + faecal calprotectin (no drug) |

**Key methodological finding:** Scrubbing HGNC symbols, aliases, and UniProt protein names achieved `0` direct symbol leaks and **`0/7` (`0%`)** guesses on undrugged omics targets, but **drug names in `open_targets_drug`** (`fedratinib`, `atezolizumab`, `canakinumab`, `reparixin`) acted as a `100%` (`7/7`) identity side-channel for drugged targets. Future stricter blinding iterations should also pseudonymize compound names (`DRUG_XXXX`).
