# Ask the Atlas · Universal Read-Only MCP Setup (`atlas mcp`, alias `colitis-atlas`)

Connect any MCP-compatible client (**Claude Desktop**, **Claude Code**, **Antigravity**, **Codex CLI**, or generic `stdio` clients) to your installed local atlas packages in under 1 minute — using your own existing client account with **zero extra API billing**, **zero writes to SQLite**, and **strict cross-atlas isolation**.

## 1. Install one or more local atlas packages

```bash
# Synthetic zero-dependency demo (~55 KB)
atlas install demo

# Authorized local ulcerative colitis query package
atlas install colitis --source-kg data/graph/kg.sqlite

# Optional: private local-only full export (includes all kg.sqlite types; marked redistributable=False)
atlas install colitis --source-kg data/graph/kg.sqlite --local-full

# Optional: a ccRCC package exported read-only from a local kg.sqlite of the kidney atlas. The kidney repository has its own, independent
# server for this (`ccrcc-atlas`, server `kidney-atlas`, its docs/mcp-setup.md); this route is kept for people who only have this repository.
atlas install ccrcc --source-kg /path/to/ccrcc-graphrag/data/graph/kg.sqlite

# Verify SHA-256 integrity across all installed packages
atlas doctor
```

Packages are stored outside the git repository under `ATLAS_HOME` (default: `%LOCALAPPDATA%\agentic-atlas` on Windows, `$XDG_DATA_HOME/agentic-atlas` on Linux/macOS) and opened strictly in SQLite read-only mode (`file:...?mode=ro` + `PRAGMA query_only = ON`).

## 2. Generate ready-to-paste client configuration

```bash
atlas mcp config --client claude-desktop        # JSON
atlas mcp config --client claude-code           # JSON for .mcp.json
atlas mcp config --client claude-code-command   # the one-line `claude mcp add`
atlas mcp config --client codex                 # TOML, with startup_timeout_sec = 30
atlas mcp config --client antigravity           # JSON
atlas mcp config --client generic               # JSON
```

`colitis-atlas` is another name of the `atlas` command (`colitis-atlas mcp config ...`). The server is called **`colitis-atlas`** in the printed block; configurations
written earlier call it `agentic-atlas`, and `--server-name agentic-atlas` prints that name again (the tools of a client are named after this key, so keep the key you
already use). Every block holds the absolute path of the Python that printed it (run it from this repository's `.venv`) and `PYTHONUNBUFFERED=1`; `ATLAS_HOME` is added
when you pass `--home`.

Paste the JSON block into your client's MCP configuration file (or the TOML block into `~/.codex/config.toml` for Codex CLI) and restart/reload MCP tools. Claude Desktop
reads `%APPDATA%\Claude\claude_desktop_config.json`; the Microsoft Store (MSIX) installation reads the copy under
`%LOCALAPPDATA%\Packages\Claude_<package id>\LocalCache\Roaming\Claude\claude_desktop_config.json` (the folder name ends with the id of your installation). Nothing in this
repository edits a client's own configuration.

**Both atlases side by side.** The two repositories are independent: colitis serves `colitis-atlas` (`atlas` or `colitis-atlas`), the kidney atlas serves `kidney-atlas`
(`ccrcc-atlas`, in `agentic-kidney-atlas`). Add both blocks to the same client, each with its own `ATLAS_HOME` (the default folders are different: `agentic-atlas` and
`agentic-kidney-atlas`), and the client sees both sets of tools under their own names.

## 3. Available MCP tools and guided prompt

All tools are **stateless per call** and strictly scoped to the requested `(atlas_id, version)`, allowing hot-switching between `demo`, `colitis`, and `ccrcc` in the same conversation without restarting the server or crossing citations.

| Tool / Prompt | Purpose |
|---|---|
| `list_atlases()` | Lists installed packages, versions, schema version, disease, SHA-256 integrity, and `redistributable` status. |
| `list_cohorts(atlas_id, version?)` | Lists cohort and dataset provenance records for the active package. |
| `explore_gene(atlas_id, gene, limit?, version?)` | Prioritized multi-omic profile (`expression_meta`, `proteomics_de`, `omics_de`, `tcga_de`, `composition_effect`/`purity`, genetics/DepMap, single-cell, safety, drugs). |
| `search_evidence(atlas_id, query, limit?, version?)` | Hybrid retrieval combining explicit `EV:...` IDs, entity resolution, cohorts, and BM25. |
| `get_evidence(atlas_id, evidence_ids, version?)` | Exact record lookup by `EV:...` IDs; explicitly reports any invalid or cross-atlas IDs. |
| `plot_data_gene(atlas_id, gene, version?)` | Returns verified numeric series (`expression_by_cohort`, `composition_or_purity`, `genetics_and_dependency`, `safety_and_drugs`, `spatial`, `single_cell`, optional lightweight `optional_assets`) tagged with `evidence_id`s so Claude Artifacts / Antigravity / ChatGPT plot exact data without fabricating numbers. |
| `numeric_annotation(atlas_id, evidence_id, field, display, unit?, version?)` | Builds a canonical `[context; field=value]` annotation and `numeric_claim` object for any metric outside free-prose `log2FC`/`padj`/`pvalue`/`log HR` (`log2_ratio`, `i2`, `retained_fraction`, `dominant_lineage_share`, `spearman_rho`, `odds_ratio_per_sd`, nested `arms`). |
| `verify_claims(atlas_id, claims, version?)` | Runs the deterministic `Verifier` + `semantic.check` engine over drafted `{statement, gene, evidence_ids, numeric_claims?}` claims, reporting `citations_verified`, `numbers_checked`, `direction_checked`, `errors`, and `interpretation_pending_review=True`. |
| Prompt `verified_atlas_answer(atlas_id, question)` | Guides the client LLM to retrieve evidence, verify atlas claims via `numeric_annotation` + `verify_claims`, abstain when support is missing, and keep any optional external literature strictly separated from verified atlas blocks. |
| Prompt `atlas_with_literature(atlas_id, question)` | Two-stage hybrid workflow: Stage 1 produces deterministically verified frozen-atlas evidence (`EV:...`), and Stage 2 adds live external context from PubMed, bioRxiv, ClinicalTrials, or web search labeled explicitly as outside the frozen atlas. |

*(Note: experimental Atlas Factory tools and local web/Docker wrappers were retired in Block 11 / `M45` and archived under tag `archive/factory`; `atlas mcp` focuses strictly on read-only querying and verification of released packages such as `colitis` and `ccrcc`.)*

## 4. Hybrid mode: Frozen Atlas + Live External Literature (PubMed / bioRxiv / Web)

When using **Claude Desktop**, **ChatGPT**, or **Antigravity** alongside live literature connectors (such as the official **PubMed**, **bioRxiv**, **ChEMBL**, or **ClinicalTrials** connectors and web search), use the `atlas_with_literature` prompt (or follow the two-block layout in `verified_atlas_answer`):

1. **`## 1. Verified Atlas Evidence`** — strictly grounded in the frozen installed package (`atlas_id@version`), with every metric checked via `numeric_annotation` + `verify_claims` and citing `EV:...` IDs only.
2. **`## 2. External Literature & Web Context (Outside Frozen Atlas)`** — complementary live search for recent mechanisms, new 2025–2026 papers, or ongoing clinical trials, explicitly marked *not deterministically verified against the frozen atlas* and citing PMIDs, DOIs, NCT IDs, or URLs separately from `EV:...`.

Example Claude Desktop prompt:

```text
Using agentic-atlas (`atlas_with_literature`) on colitis together with PubMed and bioRxiv,
summarize what the frozen colitis atlas shows for SERPINB5 (verifying every figure with
numeric_annotation + verify_claims), and then add a separate External Literature section
summarizing recent papers and clinical context outside the frozen atlas.
```

## 5. Verification boundaries and privacy

- **Read-only isolation:** `atlas mcp` never modifies `kg.sqlite`, never requires `data/raw/`, and never accesses external networks or paid APIs.
- **Client-side compliance note:** Unlike `atlas ask` (which enforces fail-closed verification in code via LangGraph), an external MCP host decides when to invoke `verify_claims`. Use the `verified_atlas_answer` prompt or instruct the assistant to call `verify_claims` before presenting answers, and use `atlas ask` for automated reproducible evaluation.
- **Scientific limit:** Deterministic verification confirms citation existence, active package/version membership, numeric agreement, and limited direction checks; it does not replace independent human scientific review.
