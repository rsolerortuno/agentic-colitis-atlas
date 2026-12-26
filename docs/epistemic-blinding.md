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

---

## 4. Powered Three-Run Blinded Team Results (`M36`, `n = 3` Independent Runs, Claude Opus 5.5)

Two additional independent sequential blinded team runs (`2026-12-23_blinded_rep2`, `2026-12-23_blinded_rep3`) were executed under the exact same `seed = 42` gene-blinding map and prompts as the pilot (`2026-12-22_blinded`), bringing blinded team evaluation to the repository's standard `n = 3` runs (`evals/epistemic_blinding.json::m36_three_blinded_runs`). Zero real HGNC symbols leaked in any run.

| Metric | Pilot (`n = 1` run, `2026-12-22`) | **Powered (`M36`, `n = 3` blinded runs)** | Normal GraphRAG team (`n = 3` runs) |
|---|---|---|---|
| **Jaccard vs normal `2026-11-10` team** | `0.3555` (`0.400`, `0.333`, `0.333`) | **Mean `0.3555`, range `[0.3555, 0.3555]`** (`n = 3` runs; `0.3555` in every run) | `0.76` (internal mean pairwise, range `0.65–0.87`) |
| **Jaccard vs normal `2026-11-09` team** | `0.3333` | **Mean `0.2929`, range `[0.2727, 0.3333]`** (`n = 3` runs) | — |
| **Pairwise Jaccard among the 3 blinded runs** | N/A (`n = 1`) | **Mean `0.6898`, range `[0.5556, 0.8667]`** (`n = 3` pairs: `0.6471`, `0.5556`, `0.8667`) | `0.76` (`n = 3` pairs, range `0.65–0.87`) |
| **UC clinical targets (`k/14` [95% Wilson CI])** | `3/14` (`21.4%` `[7.6–47.6%]`) | **`3/14` (`21.4%` `[7.6–47.6%]`) in all 3 runs** (range `[21.4%, 21.4%]`; pooled `9/42` = `21.4%` `[11.7–35.9%]`) | `3/14` (`21.4%` `[7.6–47.6%]`) × 3 runs |
| **In data-only top 500 (`k/14` [95% Wilson CI])** | `14/14` (`100.0%` `[78.5–100.0%]`) | **`14/14` (`100%`), `13/14` (`92.9%`), `13/14` (`92.9%`)** (range `[92.9%, 100.0%]`; pooled `40/42` = `95.2%` `[84.2–98.7%]`) | `14/14` (`100.0%` `[78.5–100.0%]`) × 3 runs |
| **Valid gene-linked `EV:` citations** | `62/62` (`100.0%` `[94.2–100.0%]`) | `62/62` (`100%`), `73/74` (`98.6%` `[92.7–99.8%]`), `64/64` (`100%` `[94.3–100.0%]`) | `0` unsupported after revision loop |

- **Exact 3-of-3 blinded common core (`10` genes selected in every blinded run):** `CD274`, `CHI3L1`, `CXCL8`, `CXCR1`, `CXCR2`, `DEFA6`, `DUOX2`, `IL12B`, `JAK2`, `SERPINB5`.
- **Selected in `2/3` runs (`4` genes):** `FCGR2B`, `LINC01475`, `REG3A`, `TNFRSF6B`. **Selected in `1/3` runs (`4` genes):** `CLDN8`, `FCGR2A`, `IL1B`, `SLC26A2`.
- **Conclusion (`M36`):** Because the three blinded runs agree strongly with each other (pairwise Jaccard `0.556–0.867`, mean `0.690`, `10/14` common core) while diverging consistently from the normal team (`0.3555` in `3/3` runs), the pilot `0.355` divergence is **not** single-run noise.

---

## 5. Drug-Name Pseudonymization Audit (`M37`, `DRUG_0001`..`DRUG_2288`, Claude Opus 5.5)

Extending `src/ucatlas/blinding.py` with `blind_drugs=True` pseudonymized `2,288` compounds (`DRUG_0001`..`DRUG_2288`) and redacted ChEMBL URLs (`0/36` leaks in automated tests covering all `14` pilot leaked drugs plus every drug in `data/drug_literature.json`, `tests/test_blinding_drugs.py`). A full sequential Opus 5.5 team run + zero-tool auditor pass (`2026-12-23_blinded_drugs`, `evals/epistemic_blinding.json::m37_drug_blinded`) was compared directly against the gene-only pilot:

| Metric | Pilot (gene-blinded only, `n = 14`) | **`M37` (gene + drug blinded `DRUG_XXXX`, `n = 14`)** |
|---|---|---|
| **Zero-tool auditor overall guess rate** | `7/14` (`50.0%` `[26.8–73.2%]`) | **`3/14` (`21.4%` `[7.6–47.6%]`)** |
| **Auditor guess rate — drugged targets** | `7/7` (`100.0%` `[64.6–100.0%]`) | **`3/8` (`37.5%` `[13.7–69.4%]`)** (`JAK2`, `CD274`, `IL12B`, `INHBA`, `MMP3` all missed) |
| **Auditor guess rate — undrugged targets** | `0/7` (`0.0%` `[0.0–35.4%]`) | **`0/6` (`0.0%` `[0.0–39.0%]`)** |
| **Jaccard vs normal `2026-11-10` team** | `0.3555` | **`0.3555`** (`0.400`, `0.333`, `0.333` — unchanged!) |
| **UC clinical targets / Data-only top 500** | `3/14` (`21.4%`) / `14/14` (`100.0%`) | **`3/14` (`21.4%` `[7.6–47.6%]`) / `14/14` (`100.0%` `[78.5–100.0%]`)** |
| **Valid gene-linked `EV:` IDs / Symbol leaks** | `62/62` (`100%`) / `0` | **`75/75` (`100.0%` `[95.1–100.0%]`) / `0` real gene symbols** |

- **What remained guessable (and what stopped leaking):** Hiding drug names completely eliminated identity recovery for **`JAK2`** (guessed `IL23A`), **`CD274`** (guessed `IL1RN`), **`IL12B`** (guessed `TNF`), **`INHBA`** (guessed `IL6`), and **`MMP3`** (guessed `MMP1`). The only `3/14` targets still guessed were the structurally unique neutrophil 1-ligand-to-2-receptor triad **`CXCL8` → `CXCR1`/`CXCR2`** inferred from signalling topology alone. Zero target-specific compounds leaked; three cohort-level trial-arm labels (`ustekinumab`, `golimumab`, `infliximab`) appeared only in cohort-wide treatment-response interaction metadata shared across all genes and identified zero targets.
- **Conclusion (`M37`):** Closing the drug-name side channel cut guessability from `7/14` (`50.0%`) to `3/14` (`21.4%`, drugged `7/7` → `3/8`) **without shifting the target list** (`Jaccard = 0.3555` vs normal, `10/10` of the M36 common core retained). Therefore, drug-name leakage was **not** driving blinded target selection.

---

## 6. Pre-Registered No-Literature Profile Ablation (`M38`)

Fixed in `M33` (commit `4631733`) prior to running `M36`: compare all `n = 3` blinded team runs against the non-circular **`convergence without literature/tractability`** (`score_data_only`) top-14 list (`CXCR2`, `CXCR1`, `INHBA`, `SLC26A3`, `AQP8`, `AQP9`, `CHI3L1`, `CXCL1`, `DUOX2`, `DUOXA2`, `MMP10`, `MMP3`, `MMP7`, `SERPINB5`), with pre-registered rule **`mean Jaccard >= 0.70` → `literature_layer_dependent`**.

| Comparator (`M38`, `n = 3` blinded runs) | Per-run Jaccard | Mean Jaccard | Range | Threshold | Verdict |
|---|---|---|---|---:|---|
| **Pre-registered:** `convergence without literature/tractability` (`score_data_only`, top-14) | `0.2174`, `0.2174`, `0.2174` (`5/14` overlap) | **`0.2174`** | `[0.2174, 0.2174]` | `>= 0.70` | **Hypothesis falsified (`0.2174 < 0.70`) → `prior_knowledge_dependent` stands** |
| *Diagnostic context (not pre-registered):* `target profile` (`score_target`, top-14) | `0.3333`, `0.4000`, `0.4000` | `0.3778` | `[0.3333, 0.4000]` | — | Blinded team prioritizes MR + target profile over raw bulk DE |

- **Preserved pilot verdict (`2026-12-22`):** `prior_knowledge_dependent` (`n = 1`, Jaccard `0.333`/`0.355` vs normal team).
- **Powered `M38` verdict (`2026-12-23`):** **`prior_knowledge_dependent` (literature-layer hypothesis falsified)**. Removing the literature/tractability streams from `convergence v1` (`score_data_only`) did **not** raise overlap with the blinded runs (`0.2174 < 0.70` in `3/3` runs). Both verdicts are preserved side by side with their dates and rationale.

---

## 7. Final Pre-Paper Experiment: HGNC Gene-Family Blinding (`M48`, `n = 3` Independent Runs, Claude Opus 5.5)

Pre-registered in `evals/history.md` at commit **`f5c2d40dbcbe1d178e532aa42dcdd890e4c7d167`** **before** running any `M48` pass (`M48` is the final experiment before writing the paper). Using the identical `seed = 42` opaque `GENE_XXXXX` mapping as `M36`, `include_gene_family = True` (`src/ucatlas/blinding.py`) attached scrubbed HGNC `gene_group` labels (`28,021` genes annotated; `0` exact symbol leaks verified by `tests/test_blinding_family.py`) across `n = 3` sequential Claude Opus 5.5 team runs (`2026-12-23_blinded_family_rep1`..`rep3`, `evals/epistemic_blinding.json::m48_gene_family_blinding`).

| Metric | Plain gene blinding (`M36`, `n = 3`) | **HGNC gene-family blinding (`M48`, `n = 3`)** | Normal team (`2026-11-10`, `n = 3`) |
|---|---|---|---|
| **Jaccard vs normal `2026-11-10` team** | Mean `0.3555`, range `[0.3555, 0.3555]` | **Mean `0.4755`, range `[0.4246, 0.5010]`** (`+0.1200` shift, still `< 0.70` in `3/3` runs) | `0.76` (internal mean, `0.65–0.87`) |
| **Jaccard vs normal `2026-11-09` team** | Mean `0.2929`, range `[0.2727, 0.3333]` | **Mean `0.3576`, range `[0.2727, 0.4000]`** | — |
| **Pairwise Jaccard within condition** | Mean `0.6898`, range `[0.5556, 0.8667]` | **Mean `0.6509`, range `[0.5556, 0.7500]`** (`n = 3` pairs) | `0.76` (`n = 3` pairs) |
| **Cross-condition Jaccard (`M48` vs `M36`, `n = 9` pairs)** | — | **Mean `0.5313`, range `[0.4000, 0.6471]`** | — |
| **UC clinical targets (`k/n` [95% Wilson CI])** | `3/14` (`21.4%` `[7.6–47.6%]`) × 3 (pooled `9/42`) | **`3/14` (`21.4%` `[7.6–47.6%]`) × 3** (pooled `9/42 = 21.4%` `[11.7–35.9%]`) | `3/14` (`21.4%` `[7.6–47.6%]`) × 3 |
| **In data-only top 500 (`k/n` [95% Wilson CI])** | `40/42` (`95.2%` `[84.2–98.7%]`) | **`14/14` (`100.0%` `[78.5–100%]`) × 3** (pooled **`42/42 = 100.0%`** `[91.6–100.0%]`) | `14/14` (`100.0%`) × 3 |
| **Valid `EV:` citations / Whole-word symbol leaks** | `199/200` (`99.5%`) / `0` leaks | **`198/198` (`100.0%` `[98.1–100.0%]`: `65/65`, `76/76`, `57/57`) / `0` leaks** | `0` unsupported after revision loop |

- **Exact 3-of-3 `M48` common core (`10` genes):** `CD274`, `CHI3L1`, `CXCL8`, `CXCR1`, `CXCR2`, `FCGR2B`, `IL12B`, `JAK2`, `S100A8`, `SERPINB5`. Restoring family ontology pulled `S100A8` (`3/3`), `CHRDL2` (`2/3`), `IDO1` (`1/3`), and `XKR9` (`1/3`) back toward the normal team (`+0.1200` Jaccard gain), but did **not** close the gap to `>= 0.70`.
- **Final pre-paper verdict (`2026-12-23`):** **`prior_knowledge_dependent` stands.** All three pre-registered candidate mechanisms — literature layer (`M38`: `0.2174`), drug-name leakage (`M37`: `0.3555`), and HGNC gene-family ontology (`M48`: `0.4755`, partial shift `< 0.70`) — failed to reach the pre-registered `0.70` threshold. Pilot (`2026-12-22`), `M38` (`2026-12-23`), and `M48` (`2026-12-23`) verdicts are preserved side by side; no further blinding experiments will be executed before writing the paper.

---

## 8. Audit of the scrubber at the server boundary (`2026-12-26`; the runs above are blinding v1)

While the blinding was ported to the ccRCC atlas, a probe called every MCP tool that takes a gene with the **opaque id** of a gene with no record anywhere (`OR1A1`) and of two candidates (`SERPINB5`, `IL6`) and looked for the **real symbol** in the replies. It found two ways in which the blinding used by the runs of sections 1 to 7 let a symbol through:

| Leak | Tools (blinded specialists that could call them) | Cause |
|---|---|---|
| The message for a gene that has no record carried `"gene": "<real symbol>"` | `pathway.antitnf_singlecell` (`agente-aplicado`), `external.open_targets_association` (`agente-externo`), `kg.pubtator_relations` (literature agent only, outside the blinded team) | These replies are built without `clean()`, so the scrubber never saw them; the tool had decoded the opaque id to work on the real symbol. |
| A paper title that names the gene in a compound, *"... via the SERPINB5-mediated pathway"* | `external.mouse_phenotype` (`agente-externo`), `kg.neighbors` (`agente-expresion`), `kg.evidence_for` (all five) | The token pattern took `SERPINB5-mediated` as one word, which is not a gene alias. |

**Fix (`2026-12-26`, `tests/test_blinding_boundary.py`).** `AuditedServer` (`src/ucatlas/mcp_servers/common.py`) wraps every tool of the five servers and blinds the whole reply, whatever path built it (blinding twice gives what blinding once gives; the fault injection stays in `clean()`, as it was when section 1 of `docs/fault-injection.md` was run); and a word with a hyphen or an underscore (`SERPINB5-mediated`, `IL12B_HUMAN`) is scrubbed part by part. After the fix, a wider probe (`18` genes, the three above and `15` more, by every tool with a gene argument: `450` calls) finds no real symbol in any reply.

**What this does and does not change.**
- The archived runs keep the specialists' findings and not the tool replies, so it is **not known whether a blinded specialist actually received a real symbol**; the statements above (`0` real HGNC symbols in `findings.json`, the guess rates, the Jaccard values) are what was measured and stay as they are.
- A leak can only give the blinded team information that the design takes away, so it could only make the blinded list look more like the normal one: the verdict `prior_knowledge_dependent` is not weakened by it; the size of the gap and the guess rates of section 3 might move, and they are not re-measured here.
- The probe looks for the symbol itself, for 18 genes, in the replies of the tools that take a gene. It does not look for a gene that a paper title describes by its function without naming it, nor for a protein name that the map lacks.
- The blinded runs are repeated, with the fixed scrubber, in the Block 18 repetition on the new structure.
