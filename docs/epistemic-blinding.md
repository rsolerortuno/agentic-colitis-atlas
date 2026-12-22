# Epistemic Blinding (`M22`)

## 1. Pre-Specified Protocol (Fixed Before Running)

Following the epistemic-blinding paradigm (`arXiv:2604.06013`), this experiment adds the middle point to the scale already bounded by the closed-book baseline (`evals/baselines.json`: `70%` UC clinical targets, memory only) and the normal GraphRAG team runs (`21%` UC clinical targets, full gene names + data).

- **Blinding transformation:** Every MCP tool response passing through `src/ucatlas/mcp_servers/common.py::clean()` is scrubbed ONLY when the environment variable `ATLAS_BLINDING_MAP` is explicitly set (zero effect when unset — verified byte-for-byte).
- **Opaque identifiers:** Deterministic seeded mapping (`--seed 42`) assigns each HGNC gene an opaque ID (`GENE_0001`, `GENE_0002`, ...). The reverse map lives outside `RUN_DIR` (`data/blinding/seed_42/map.json`), and no MCP tool can read it. Inbound calls to `common.py::canonical_gene("GENE_0417")` decode the opaque ID internally to query the real graph transparently.
- **Scope (`5` numerical specialists blinded; `agente-literatura` excluded):**
  - Blinded: `agente-expresion`, `agente-celular`, `agente-vias`, `agente-externo`, `agente-aplicado`.
  - Excluded and declared: `agente-literatura` (verbatim abstract quotes name the gene; redacting them invalidates the literal-quote verifier).
- **Zero-leakage scrubbing rules:** Scrubs HGNC approved symbols, `prev_symbol`, `alias_symbol`, dataset-era symbols, and UniProt protein names/synonyms (including hyphenated/spaced variants such as `IL-8`, `p40`, `maspin`/`maspina`, `NDUFA4L2`/`COXFA4L2`, `SERPINB5`).
- **Context-leakage quantification:** Even with zero symbol leakage, a model may infer a gene from unique contextual signatures (e.g., 8 cohorts, TNF pathway, neutrophil chemokine). This is measured directly by asking `lector-afirmaciones` to guess the real gene from blinded statements; the percentage guessed correctly is reported alongside the target metrics.
- **Pre-specified interpretation rule (fixed before seeing any blinded run):**
  - **Target-list Jaccard `>= 0.70` (blinded vs normal):** selection is driven primarily by the omics/evidence data.
  - **Target-list Jaccard `< 0.70`:** the system depends on gene-name prior knowledge more than claimed; reported as a primary methodological finding.

## 2. Three-Point Comparison Table

| Metric | Closed-book LLM (`evals/baselines.json`) | Blinded 5-specialist run (M22) | Normal GraphRAG team runs (archived, `n=3`) |
|---|---|---|---|
| Target-list Jaccard vs normal team | `0.11`–`0.25` (closed-book internal `0.72`) | _Pending user Claude Code run_ | `0.76` (internal mean pairwise) |
| Candidates that are UC clinical targets | `70%`, `60%`, `70%` | _Pending user Claude Code run_ | `21%`, `21%`, `21%` |
| Candidates in data-only top 500 | `50%`, `60%`, `50%` | _Pending user Claude Code run_ | `100%`, `100%`, `100%` |
| Statements passing deterministic verifier (`0` unsupported) | `0` (no evidence cited) | _Pending user Claude Code run_ | `120`, `116`, `119` (`0` unsupported) |
| Reader context-leakage guess rate (`%` guessed from blinded text) | N/A | _Pending user Claude Code run_ | N/A |

## 3. Reproducible Preparation & User Launch Commands (Claude Code Subscription)

> **Work split:** Code, map generation, zero-leakage tests, and scoring are deterministic Python (`ucatlas.blinding`). Live specialist passes run strictly on the user's Claude Code subscription (`claude -p`, never concurrently).

```powershell
# 1. Prepare seeded opaque map outside RUN_DIR and verify 0 leaks
uv run python -m ucatlas.blinding --seed 42 --prepare --run-dir runs/2026-12-22_blinded

# 2. Launch the 5 blinded numerical specialists sequentially via Claude Code (generated script)
#    PowerShell command written to data/blinding/seed_42/run_blinded.ps1

# 3. Unblind outputs, run real GraphStore verification, and compute the 3-point table
uv run python -m ucatlas.blinding --score --run-dir runs/2026-12-22_blinded --map data/blinding/seed_42/map.json --write
```
