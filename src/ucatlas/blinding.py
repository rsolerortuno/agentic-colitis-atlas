"""M22: Epistemic blinding (arXiv:2604.06013) for separating data-driven discovery from gene-name prior knowledge.

Deterministically maps HGNC genes, previous/alias symbols, and UniProt protein names to opaque identifiers
(`GENE_0001`, ...) inside MCP tool responses (`common.py::clean()`) ONLY when `ATLAS_BLINDING_MAP` is set.
The reverse map is stored strictly outside `RUN_DIR` (`data/blinding/seed_<seed>/map.json`) with no MCP tool
able to read it.

Scope: blinds the five numerical specialists (`agente-expresion`, `agente-celular`, `agente-vias`,
`agente-externo`, `agente-aplicado`). `agente-literatura` is explicitly excluded because verbatim abstract
quotes name the gene and redacting them would break literal verification.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from functools import lru_cache
import json
import os
from pathlib import Path
import random
import re
import sqlite3
from typing import Any

import pandas as pd

from .paths import GRAPH_DB, PROCESSED, RAW, ROOT

BLINDING_DIR = ROOT / "data" / "blinding"
OPAQUE_RE = re.compile(r"\bGENE_\d{4,6}\b")
EV_ID_RE = re.compile(r"EV:[A-Za-z0-9_]+:[0-9a-f]{6,16}")

# Gene-bearing dictionary keys whose string values are mapped directly when matching a gene symbol/alias
GENE_KEYS = {"gene", "symbol", "target", "ligand", "receptor", "a", "b", "subject", "object"}
SKIP_KEYS = {"evidence_id", "evidence_ids", "url", "ensembl", "accession", "pmid", "doi", "cohort", "dataset", "contrast"}

# Known biomedical/protein aliases explicitly verified by the zero-leakage gate
EXPLICIT_PROTEIN_SYNONYMS: dict[str, list[str]] = {
    "CXCL8": ["IL8", "IL-8", "interleukin-8", "interleukin 8", "NAP-1"],
    "COXFA4L2": ["NDUFA4L2"],
    "IL12B": ["p40", "IL-12B", "IL-12p40", "IL12p40", "interleukin-12 subunit beta", "CLMF2", "NKSF2"],
    "SERPINB5": ["maspin", "maspina", "PI5", "serpin B5"],
    "LCN2": ["NGAL", "lipocalin-2", "lipocalin 2"],
    "TNF": ["TNF-alpha", "TNF-a", "TNFa", "tumor necrosis factor"],
    "IL1B": ["IL-1beta", "IL-1b", "interleukin-1 beta"],
    "OSMR": ["oncostatin-M-specific receptor subunit beta"],
    "OSM": ["oncostatin-M", "oncostatin M"],
    "S100A8": ["calgranulin A", "MRP8", "MRP-8"],
    "S100A9": ["calgranulin B", "MRP14", "MRP-14"],
}

# Short common English/scientific words that happen to be HGNC aliases and must NOT be scrubbed in prose
PROSE_STOPWORDS = {
    "A", "I", "IN", "IS", "IT", "NO", "OF", "ON", "OR", "TO", "UP", "AS", "AT", "BE", "BY", "DO", "GO", "IF",
    "ALL", "AND", "ARE", "BUT", "CAN", "FOR", "HAS", "LOW", "MAP", "MAX", "MIN", "NOT", "NOW", "ONE", "OUT",
    "PER", "SET", "THE", "TOP", "TWO", "WAS", "WHO", "HIGH", "CELL", "GENE", "DATA", "RISK", "ROLE", "TYPE",
    "RANK", "SITE", "FOLD", "DRUG", "TEST", "MEAN", "LINE", "TIME", "STEP", "PASS", "FAIL", "TRUE", "NONE",
    "OPEN", "FULL", "SAME", "ONLY", "MOST", "MORE", "LESS", "THAN", "WITH", "FROM", "THAT", "THIS", "HAVE",
    "BEEN", "WERE", "WILL", "INTO", "OVER", "ALSO", "BOTH", "EACH", "SOME", "SUCH", "VERY", "WELL", "DOWN",
    "COHORT", "COLON", "GUT", "MUCOSA", "SIGNAL", "TISSUE", "TARGET", "PROTEIN", "PATHWAY", "INFLAMED",
}

BLINDED_SPECIALISTS = (
    "agente-expresion",
    "agente-celular",
    "agente-vias",
    "agente-externo",
    "agente-aplicado",
)


def build_blinding_map(
    *,
    seed: int = 42,
    out_path: Path | None = None,
    hgnc_path: Path | None = None,
    extra_genes: list[str] | None = None,
) -> dict[str, Any]:
    """Build deterministic seeded opaque gene ID map + full HGNC/UniProt alias table outside RUN_DIR."""
    hg_file = hgnc_path or (RAW / "hgnc_complete_set.txt")
    approved_genes: set[str] = set()
    alias_to_gene: dict[str, str] = {}
    ambiguous: set[str] = set()
    protein_terms: dict[str, str] = {}

    if hg_file.exists():
        cols = ["symbol", "prev_symbol", "alias_symbol", "name"]
        hg = pd.read_csv(hg_file, sep="\t", usecols=cols, dtype=str)
        for row in hg.itertuples(index=False):
            sym = str(row.symbol or "").strip().upper()
            if not sym:
                continue
            approved_genes.add(sym)
            for col_val in (row.prev_symbol, row.alias_symbol):
                if isinstance(col_val, str) and col_val:
                    for tok in col_val.split("|"):
                        t = tok.strip()
                        tu = t.upper()
                        if not tu or tu == sym:
                            continue
                        if tu in alias_to_gene and alias_to_gene[tu] != sym:
                            ambiguous.add(tu)
                        else:
                            alias_to_gene[tu] = sym
            pname = str(row.name or "").strip()
            if len(pname) >= 6:
                protein_terms[pname] = sym
        for a in ambiguous:
            alias_to_gene.pop(a, None)

    for g in (extra_genes or []):
        approved_genes.add(g.strip().upper())
    for g in EXPLICIT_PROTEIN_SYNONYMS:
        approved_genes.add(g)

    # Dataset-era symbols from processed symbol_map.parquet if present
    smp = PROCESSED / "symbol_map.parquet"
    if smp.exists():
        sm = pd.read_parquet(smp).dropna(subset=["symbol"])
        for ds, sym in zip(sm["dataset_symbol"], sm["symbol"]):
            dsu = str(ds).strip().upper()
            symu = str(sym).strip().upper()
            if symu in approved_genes and dsu and dsu != symu:
                alias_to_gene[dsu] = symu

    # UniProt reviewed protein names from local graph (read-only) if present
    if GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0:
        try:
            conn = sqlite3.connect(f"file:{GRAPH_DB}?mode=ro", uri=True)
            for (props_raw,) in conn.execute("SELECT props FROM evidence WHERE type = 'uniprot_entry'"):
                d = json.loads(props_raw)
                g = str(d.get("gene") or "").strip().upper()
                pn = str(d.get("protein_name") or "").strip()
                if g in approved_genes and len(pn) >= 5:
                    protein_terms[pn] = g
            conn.close()
        except Exception:
            pass

    # Deterministic seeded assignment GENE_0001 .. GENE_NNNN
    sorted_genes = sorted(approved_genes)
    rng = random.Random(seed)
    shuffled = list(sorted_genes)
    rng.shuffle(shuffled)
    gene_to_opaque = {g: f"GENE_{i:05d}" for i, g in enumerate(shuffled, start=1)}
    opaque_to_gene = {v: k for k, v in gene_to_opaque.items()}

    # Build lookup of alias/protein strings -> opaque ID
    alias_to_opaque: dict[str, str] = {}
    for sym, op in gene_to_opaque.items():
        alias_to_opaque[sym] = op
    for al, sym in alias_to_gene.items():
        if sym in gene_to_opaque and al not in alias_to_opaque:
            alias_to_opaque[al] = gene_to_opaque[sym]
    for sym, syns in EXPLICIT_PROTEIN_SYNONYMS.items():
        if sym in gene_to_opaque:
            for s in syns:
                alias_to_opaque[s.upper()] = gene_to_opaque[sym]
                protein_terms[s] = sym

    protein_name_to_opaque = {
        pn: gene_to_opaque[sym]
        for pn, sym in protein_terms.items()
        if sym in gene_to_opaque and pn.upper() not in PROSE_STOPWORDS
    }

    payload = {
        "schema_version": "1.0",
        "milestone": "M22",
        "seed": seed,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "blinded_specialists": list(BLINDED_SPECIALISTS),
        "excluded_specialists": ["agente-literatura (verbatim abstract quotes cannot be scrubbed without breaking literal check)"],
        "n_genes": len(gene_to_opaque),
        "n_aliases": len(alias_to_opaque),
        "n_protein_terms": len(protein_name_to_opaque),
        "gene_to_opaque": gene_to_opaque,
        "opaque_to_gene": opaque_to_gene,
        "alias_to_opaque": alias_to_opaque,
        "protein_name_to_opaque": protein_name_to_opaque,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    return payload


class Blinder:
    """Fast deterministic scrubber/unblinder loaded from an out-of-band map JSON."""

    def __init__(self, map_data: dict[str, Any]):
        self.seed = map_data.get("seed")
        self.gene_to_opaque: dict[str, str] = map_data["gene_to_opaque"]
        self.opaque_to_gene: dict[str, str] = map_data["opaque_to_gene"]
        self.alias_to_opaque: dict[str, str] = {k.upper(): v for k, v in map_data.get("alias_to_opaque", {}).items()}
        self.protein_to_opaque: dict[str, str] = {k.lower(): v for k, v in map_data.get("protein_name_to_opaque", {}).items()}

        # Build fast prose regexes: (1) explicit multi-word & UniProt protein names, (2) token-level symbols/aliases
        self._explicit_lower: dict[str, str] = {}
        for k, op in self.protein_to_opaque.items():
            if len(k) >= 3 and k.upper() not in PROSE_STOPWORDS:
                self._explicit_lower[k] = op
        # Also include hyphenated variants from EXPLICIT_PROTEIN_SYNONYMS
        for sym, syns in EXPLICIT_PROTEIN_SYNONYMS.items():
            op = self.gene_to_opaque.get(sym)
            if op:
                for s in syns:
                    self._explicit_lower[s.lower()] = op

        # Compile protein-phrase regex only for multi-word or explicitly listed synonyms (keeps compilation < 10 ms)
        phrase_terms = sorted(
            {t for t in self._explicit_lower if (" " in t or "-" in t or t in {"maspin", "maspina", "p40", "il8", "ngal", "mrp8", "mrp14", "ndufa4l2"})},
            key=len,
            reverse=True,
        )
        self._phrase_re = (
            re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(t) for t in phrase_terms) + r")(?![A-Za-z0-9])", re.I)
            if phrase_terms
            else None
        )
        # Token regex scans candidate gene/alias tokens and looks up in O(1) dict (no 100k-branch regex!)
        self._token_re = re.compile(r"(?<![A-Za-z0-9_])([A-Za-z][A-Za-z0-9\-]{1,18})(?![A-Za-z0-9_])")

    def decode_gene(self, symbol: str) -> str | None:
        s = (symbol or "").strip().upper()
        return self.opaque_to_gene.get(s)

    def encode_gene(self, symbol: str) -> str:
        s = (symbol or "").strip().upper()
        return self.gene_to_opaque.get(s) or self.alias_to_opaque.get(s) or symbol

    def blind_text(self, text: str) -> str:
        if not text:
            return text
        # Protect EV:... evidence IDs from any accidental token rewrite
        ev_tokens: list[str] = []
        def _hold_ev(m: re.Match) -> str:
            idx = len(ev_tokens)
            ev_tokens.append(m.group(0))
            return f"__EVHOLD_{idx}__"
        s = EV_ID_RE.sub(_hold_ev, text)

        if self._phrase_re is not None:
            s = self._phrase_re.sub(lambda m: self._explicit_lower.get(m.group(1).lower(), m.group(0)), s)

        def _repl_tok(m: re.Match) -> str:
            raw = m.group(1)
            up = raw.upper()
            if up.startswith("GENE_") or up.startswith("__EVHOLD_") or up in PROSE_STOPWORDS:
                return raw
            # Exact approved symbol, previous symbol, or alias match (avoid replacing plain lowercase English words unless explicitly listed)
            if up in self.alias_to_opaque:
                if raw.islower() and raw not in self._explicit_lower:
                    return raw
                return self.alias_to_opaque[up]
            if raw.lower() in self._explicit_lower:
                return self._explicit_lower[raw.lower()]
            return raw

        s = self._token_re.sub(_repl_tok, s)
        for idx, tok in enumerate(ev_tokens):
            s = s.replace(f"__EVHOLD_{idx}__", tok)
        return s

    def blind_obj(self, obj: Any, *, key_hint: str | None = None) -> Any:
        if isinstance(obj, dict):
            return {k: self.blind_obj(v, key_hint=k) for k, v in obj.items()}
        if isinstance(obj, list):
            return [self.blind_obj(v, key_hint=key_hint) for v in obj]
        if isinstance(obj, str):
            if key_hint in SKIP_KEYS or EV_ID_RE.fullmatch(obj.strip()):
                return obj
            if key_hint in GENE_KEYS:
                up = obj.strip().upper()
                if up in self.alias_to_opaque:
                    return self.alias_to_opaque[up]
                if obj.strip().lower() in self._explicit_lower:
                    return self._explicit_lower[obj.strip().lower()]
            return self.blind_text(obj)
        return obj

    def unblind_text(self, text: str) -> str:
        if not text:
            return text
        return OPAQUE_RE.sub(lambda m: self.opaque_to_gene.get(m.group(0), m.group(0)), text)

    def unblind_obj(self, obj: Any) -> Any:
        if isinstance(obj, dict):
            return {k: self.unblind_obj(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [self.unblind_obj(v) for v in obj]
        if isinstance(obj, str):
            return self.unblind_text(obj)
        return obj


@lru_cache(maxsize=4)
def _load_blinder(map_path_str: str) -> Blinder:
    data = json.loads(Path(map_path_str).read_text(encoding="utf-8"))
    return Blinder(data)


def active_blinder() -> Blinder | None:
    p = os.environ.get("ATLAS_BLINDING_MAP")
    if not p:
        return None
    return _load_blinder(p)


def decode_gene_if_active(symbol: str) -> str | None:
    b = active_blinder()
    return b.decode_gene(symbol) if b else None


def blind_if_active(obj: Any) -> Any:
    b = active_blinder()
    return b.blind_obj(obj) if b else obj


def audit_known_leaks(blinder: Blinder) -> dict[str, Any]:
    """Run deterministic zero-leak check across the known tricky aliases & UniProt protein names."""
    probes = [
        ("CXCL8", "IL8", {"gene": "IL8", "statement": "IL8 (IL-8 / CXCL8 / interleukin-8) rises log2FC 3.4 [EV:omics_de:abc123def456]."}),
        ("COXFA4L2", "NDUFA4L2", {"gene": "NDUFA4L2", "statement": "NDUFA4L2 (now COXFA4L2) is altered in mucosa."}),
        ("IL12B", "p40", {"gene": "IL12B", "protein_name": "Interleukin-12 subunit beta", "statement": "p40 (IL12B) OR 1.54."}),
        ("SERPINB5", "maspina", {"gene": "SERPINB5", "protein_name": "maspin", "statement": "maspina / maspin (SERPINB5) increases log2FC 3.01."}),
    ]
    forbidden = ["IL8", "IL-8", "CXCL8", "interleukin-8", "NDUFA4L2", "COXFA4L2", "p40", "IL12B", "interleukin-12 subunit beta", "maspin", "maspina", "SERPINB5"]
    leaks = []
    for canonical, alias, payload in probes:
        blinded = blinder.blind_obj(payload)
        blob = json.dumps(blinded)
        for term in forbidden:
            if re.search(rf"(?<![A-Za-z0-9]){re.escape(term)}(?![A-Za-z0-9])", blob, re.I):
                leaks.append({"probe": canonical, "alias": alias, "leaked_term": term, "blinded": blinded})
        if "EV:omics_de:abc123def456" in json.dumps(payload) and "EV:omics_de:abc123def456" not in blob:
            leaks.append({"probe": canonical, "error": "evidence_id corrupted"})
    return {"probes_checked": len(probes), "leaks_found": len(leaks), "leaks": leaks, "passed": len(leaks) == 0}


def score_blinded_run(run_dir: Path, map_path: Path, *, write: bool = False) -> dict[str, Any]:
    """Unblind a completed blinded run, verify against the real GraphStore, and compute the 3-point M22 comparison."""
    from .baselines import TEAM_RUNS
    from .evaluate import clinical_targets
    from .verify import Verifier, _statements

    blinder = _load_blinder(str(map_path))
    findings_path = run_dir / "findings.json"
    if not findings_path.exists():
        raise FileNotFoundError(f"Blinded findings.json not found in {run_dir}")
    blinded_findings = json.loads(findings_path.read_text(encoding="utf-8"))
    unblinded = blinder.unblind_obj(blinded_findings)

    # Verify against real unblinded GraphStore
    v = Verifier()
    total = unsupported = 0
    for _, stmt in _statements(unblinded):
        total += 1
        ok, _ = v.check_statement(stmt)
        if not ok or len(ok["evidence_ids"]) != len(stmt.get("evidence_ids", [])):
            unsupported += 1

    blinded_genes = [str(t["gene"]).upper() for t in unblinded.get("targets", []) if isinstance(t, dict) and t.get("gene")]
    clin = set(clinical_targets()["gene"]) if (RAW / "extra" / "ot_clinical_precedence.parquet").exists() else set()

    # Compare against archived normal team runs
    team_lists = []
    for rname in TEAM_RUNS:
        np_path = ROOT / "runs" / rname / "narrative.json"
        if np_path.exists():
            team_lists.append([x["gene"].upper() for x in json.loads(np_path.read_text(encoding="utf-8")).get("targets", [])])
    jaccards = [
        round(len(set(blinded_genes) & set(tl)) / len(set(blinded_genes) | set(tl)), 3)
        for tl in team_lists
        if (set(blinded_genes) | set(tl))
    ]
    mean_jaccard = round(sum(jaccards) / len(jaccards), 3) if jaccards else None
    share_clinical = round(len(set(blinded_genes) & clin) / len(blinded_genes), 3) if (blinded_genes and clin) else None

    # Optional reader context-leakage guess rate
    guess_path = run_dir / "reader_guesses.json"
    guess_rate = None
    if guess_path.exists():
        gdata = json.loads(guess_path.read_text(encoding="utf-8"))
        guesses = gdata.get("guesses", [])
        if guesses:
            hits = sum(1 for g in guesses if blinder.decode_gene(g.get("opaque_id", "")) == str(g.get("guessed_gene", "")).upper())
            guess_rate = round(hits / len(guesses), 3)

    verdict = None
    if mean_jaccard is not None:
        verdict = "data_driven (Jaccard >= 0.70)" if mean_jaccard >= 0.70 else "prior_knowledge_dependent (Jaccard < 0.70)"

    out = {
        "milestone": "M22",
        "run_dir": run_dir.name,
        "seed": blinder.seed,
        "blinded_targets_unblinded": blinded_genes,
        "jaccard_vs_normal_team": jaccards,
        "mean_jaccard_vs_normal_team": mean_jaccard,
        "pre_specified_verdict": verdict,
        "share_uc_clinical_targets": share_clinical,
        "statements_checked": total,
        "statements_unsupported": unsupported,
        "reader_guess_rate": guess_rate,
    }
    if write:
        (ROOT / "evals" / "epistemic_blinding.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


def write_claude_launch_script(seed_dir: Path, run_dir: Path, map_path: Path) -> Path:
    """Write a sequential PowerShell script for the user to launch the 5 blinded Claude Code specialists (never parallel)."""
    script = seed_dir / "run_blinded.ps1"
    lines = [
        "# M22 Epistemic Blinding sequential launcher (run by user on Claude Code subscription; never run two claude -p concurrently)",
        f'$env:ATLAS_BLINDING_MAP = "{map_path.resolve()}"',
        f'$RunDir = "{run_dir.as_posix()}"',
        "New-Item -ItemType Directory -Force -Path $RunDir | Out-Null",
        "",
    ]
    for agent in BLINDED_SPECIALISTS:
        out_file = agent.replace("agente-", "agent_") + ".json"
        lines.append(f'Write-Host "Running blinded specialist {agent}..."')
        lines.append(
            f'claude -p "Run specialist {agent} for blinded run $RunDir. Every gene symbol is an opaque ID (GENE_XXXXX); '
            f'cite real EV:... IDs verbatim and write findings to $RunDir/{out_file}." '
            f'--agent {agent} --no-session-persistence'
        )
    lines.extend([
        "",
        "Remove-Item Env:ATLAS_BLINDING_MAP -ErrorAction SilentlyContinue",
        f'uv run python -m ucatlas.blinding --score --run-dir $RunDir --map "{map_path.resolve()}" --write',
    ])
    script.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return script


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--prepare", action="store_true", help="Generate seeded map outside RUN_DIR, run zero-leak check, and write launch script")
    ap.add_argument("--score", action="store_true", help="Unblind and score a completed blinded run directory")
    ap.add_argument("--run-dir", type=Path, default=Path("runs/2026-12-22_blinded"))
    ap.add_argument("--map", type=Path, dest="map_path", default=None)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)

    seed_dir = BLINDING_DIR / f"seed_{args.seed}"
    map_path = args.map_path or (seed_dir / "map.json")

    if args.prepare:
        payload = build_blinding_map(seed=args.seed, out_path=map_path)
        blinder = Blinder(payload)
        leak_audit = audit_known_leaks(blinder)
        script = write_claude_launch_script(seed_dir, args.run_dir, map_path)
        print(json.dumps({
            "map_path": str(map_path),
            "launch_script": str(script),
            "n_genes": payload["n_genes"],
            "n_aliases": payload["n_aliases"],
            "n_protein_terms": payload["n_protein_terms"],
            "leak_audit": leak_audit,
        }, indent=2))
        return 0 if leak_audit["passed"] else 1

    if args.score:
        res = score_blinded_run(args.run_dir, map_path, write=args.write)
        print(json.dumps(res, indent=2))
        return 0

    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
