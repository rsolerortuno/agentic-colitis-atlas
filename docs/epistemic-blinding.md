# Epistemic Blinding (`M22` Pilot & `M33`/`M36`–`M38` Powered Extension)

## 1. Pre-Specified Pilot Protocol (Fixed Before Running, commit `57029be`)

Following the epistemic-blinding paradigm (`arXiv:2604.06013`), this experiment adds the middle point to the scale already bounded by the closed-book baseline (`evals/baselines.json`: `70%` UC clinical targets, memory only) and the normal GraphRAG team runs (`21%` UC clinical targets, full gene names + data).

- **Phase:** **Pilot** (`n = 1` blinded team run producing `14` decision targets; formally classified as pilot in `M33` prior to the 3-run powered extension, drug-name blinding, and no-literature comparator pre-registered in `evals/history.md`).
- **Blinding transformation:** Every MCP tool response passing through `src/ucatlas/mcp_servers/common.py::clean()` is scrubbed ONLY when `ATLAS_BLINDING_MAP` is explicitly set (byte-for-byte invariant when unset).
- **Opaque identifiers:** Deterministic seeded mapping (`--seed 42`) maps `45,326` HGNC genes, `101,568` aliases/previous symbols, and `45,695` UniProt protein names to opaque IDs (`GENE_00001` .. `GENE_45326`). The reverse map stays strictly outside `RUN_DIR` (`data/blinding/seed_42/map.json`), and the blinded specialists run with **zero filesystem tools** and **zero literature tools** (`agente-literatura` excluded by design because verbatim quotes name the gene).
- **Zero-leakage audit:** `0` leaks on `IL8`/`CXCL8`, `NDUFA4L2`/`COXFA4L2`, `p40`/`IL12B`, `maspin`/`maspina`/`SERPINB5`, and **`0` real HGNC symbols leaked** into `runs/2026-12-22_blinded/findings.json`.
- **Pre-specified interpretation rule:** Target-list `Jaccard >= 0.70` (blinded vs normal) indicates primarily data-driven selection; `Jaccard < 0.70` indicates substantial reliance on gene-name prior knowledge (reported verbatim without tuning).

## 2. Pilot Live Results (`n = 1` blinded team run, `n = 14` targets; Claude Opus 5.5, `runs/2026-12-22_blinded`, `evals/epistemic_blinding.json`)

Every proportion below carries its explicit denominator `n` and its two-sided **95 % Wilson CI** (`z = 1.96`). The `14`-candidate denominator is fixed by the decision rule (`decision.py`) and is never inflated.

| Metric (**Pilot**) | Closed-book Opus 5.5 (`n = 3` runs, `10` candidates/run) | **Blinded 5-specialist + orchestrator Opus 5.5 (`M22` Pilot, `n = 1` run, `14` targets)** | Normal GraphRAG team runs (archived, `n = 3` runs, `14` targets/run) |
|---|---|---|---|
| **Candidates that are UC clinical targets** | `7/10` (`70%` `[39.7–89.2%]`), `6/10` (`60%` `[31.3–83.2%]`), `7/10` (`70%` `[39.7–89.2%]`) | **`3/14` (`21.4%`, 95% CI `[7.6–47.6%]`)** | `3/14` (`21.4%` `[7.6–47.6%]`) × 3 runs |
| **Candidates in data-only top 500** | `5/10` (`50%` `[23.7–76.3%]`), `6/10` (`60%` `[31.3–83.2%]`), `5/10` (`50%` `[23.7–76.3%]`) | **`14/14` (`100.0%`, 95% CI `[78.5–100.0%]`)** | `14/14` (`100.0%` `[78.5–100.0%]`) × 3 runs |
| **Target-list Jaccard vs normal team** | `0.11`–`0.25` (internal `0.72`, `n = 3` pairs) | **`0.333`** (`2026-11-09`, `n = 1`) / **`0.355`** (`2026-11-10`, `n = 3` refs; `8/14` core overlap = `57.1%` `[32.6–78.6%]`) | `0.65`–`0.87` (internal mean `0.76`, `n = 3` pairs) |
| **Valid gene-linked `EV:` citations (unblinded)** | `0` (no evidence cited) | **`62/62` (`100.0%`, 95% CI `[94.2–100.0%]`)** valid gene-linked `EV:` IDs (`0` broken, `0` wrong-gene; single-pass prompt omitted `numeric_annotation` revision loop) | `120`, `116`, `119` (`0` unsupported after revision loop) |
| **Context-leakage guess rate (zero-tool Opus 5.5)** | N/A | **`7/14` (`50.0%`, 95% CI `[26.8–73.2%]`)** — **`7/7` (`100.0%`, CI `[64.6–100.0%]`)** drugged genes vs **`0/7` (`0.0%`, CI `[0.0–35.4%]`)** undrugged omics genes | N/A |

- **Pilot blinded 14 selected targets (unblinded):** `CXCR2`, `CXCR1`, `JAK2`, `CD274`, `IL12B`, `CXCL8`, `DUOX2`, `SERPINB5`, `CHI3L1`, `REG3A`, `DEFA6`, `IL1B`, `SLC26A2`, `CLDN8`.
- **Core overlap with normal `2026-11-10` team (`8/14`, `57.1%`, 95 % Wilson CI `[32.6%–78.6%]`):** `CXCR2`, `CXCR1`, `JAK2`, `CD274`, `IL12B`, `CXCL8`, `DUOX2`, `CHI3L1`.
- **Pilot pre-specified verdict (`2026-12-22`, preserved verbatim):** **`prior_knowledge_dependent` (`Jaccard = 0.333–0.355 < 0.70`, `n = 1` run)**. While blinding preserves the exact clinical-target share (`3/14 = 21.4%`, CI `[7.6%–47.6%]` vs normal `21%`, far from closed-book `60%–70%`) and `100.0%` data-only top-500 grounding (`14/14`, CI `[78.5%–100.0%]`), removing gene names and `agente-literatura` shifts the non-core `6/14` slots away from well-known named genes (`IDO1`, `MMP1`, `S100A8`, `HMGCS2`, `CHRDL2`, `XKR9`) toward raw omics leaders (`SERPINB5`, `REG3A`, `DEFA6`, `IL1B`, `SLC26A2`, `CLDN8`).

## 3. Pilot Context-Leakage Audit (`n = 14`; Side-Channel Discovery)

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

**Key pilot finding & pre-registered powered extension (`M33`, `M36`–`M38`):** Scrubbing HGNC symbols, aliases, and UniProt protein names achieved `0` direct symbol leaks and **`0/7` (`0.0%`, 95 % Wilson CI `[0.0%–35.4%]`)** guesses on undrugged omics targets, but **drug names in `open_targets_drug`** (`fedratinib`, `atezolizumab`, `canakinumab`, `reparixin`) acted as a **`7/7` (`100.0%`, 95 % Wilson CI `[64.6%–100.0%]`)** identity side-channel for drugged targets. As pre-registered in `evals/history.md` (`M33`), `M36` extends the blinded team to `n = 3` independent runs (with pairwise Jaccard and 3-of-3 common core), `M37` pseudonymizes drug names (`DRUG_XXXX`) and re-audits leakage, and `M38` tests the pre-registered `convergence without literature/tractability` comparator (`Jaccard >= 0.70` → `literature_layer_dependent`, keeping the pilot label alongside).
