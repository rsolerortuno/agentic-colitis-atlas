"""M22: Epistemic blinding (arXiv:2604.06013) for separating data-driven discovery from gene-name prior knowledge.

Deterministically maps HGNC genes, previous/alias symbols, and UniProt protein names to opaque identifiers
(`GENE_0001`, ...) inside MCP tool responses (`common.py::clean()`) ONLY when `ATLAS_BLINDING_MAP` is set.
The reverse map is stored strictly outside `RUN_DIR` (`data/blinding/seed_<seed>/map.json`) with no MCP tool
able to read it.

Scope: blinds the five numerical specialists (`omics-agent`, `cell-agent`, `pathway-agent`,
`external-agent`, `applied-agent`). `literature-agent` is explicitly excluded because verbatim abstract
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
OPAQUE_DRUG_RE = re.compile(r"\bDRUG_\d{4,6}\b")
EV_ID_RE = re.compile(r"EV:[A-Za-z0-9_]+:[0-9a-f]{6,16}")
CHEMBL_URL_RE = re.compile(r"https?://[^\s\"']*/drug/CHEMBL\d+", re.I)
CHEMBL_ID_RE = re.compile(r"\bCHEMBL\d+\b", re.I)

# Gene-bearing dictionary keys whose string values are mapped directly when matching a gene symbol/alias
GENE_KEYS = {"gene", "symbol", "target", "ligand", "receptor", "a", "b", "subject", "object"}
DRUG_KEYS = {"drug", "drugs", "uc_drugs", "ibd_drugs", "other_drugs", "broad_drugs", "inhibitor_drugs", "compound", "compounds", "names"}
SKIP_KEYS = {"evidence_id", "evidence_ids", "url", "ensembl", "accession", "pmid", "doi", "cohort", "dataset", "contrast"}

# Pilot leaked compound names (M22 audit: 7/7 drugged targets identified via these names) + UC trial arms
PILOT_LEAKED_DRUGS: tuple[str, ...] = (
    "reparixin", "fedratinib", "XL-019", "AT-9283", "sugemalimab", "atezolizumab",
    "adebrelimab", "envafolimab", "canakinumab", "lutikizumab", "gevokizumab",
    "ladarixin", "navarixin", "SX-682",
    "ustekinumab", "golimumab", "infliximab", "vedolizumab", "etrolizumab", "adalimumab",
)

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

AGENT_OUTPUT = {"omics-agent": "agent_expression.json", "cell-agent": "agent_cells.json", "pathway-agent": "agent_pathways.json", "external-agent": "agent_external.json",
                "literature-agent": "agent_literature.json", "applied-agent": "agent_applied.json"}     # the file each specialist writes (the file names are those of the saved runs)


BLINDED_SPECIALISTS = (
    "omics-agent",
    "cell-agent",
    "pathway-agent",
    "external-agent",
    "applied-agent",
)


def _load_drug_literature_names(path: Path | None = None) -> set[str]:
    p = path or (ROOT / "data" / "drug_literature.json")
    names: set[str] = set()
    if not p.exists():
        return names
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        for rec in data.get("records", []):
            if rec.get("drug"):
                names.add(str(rec["drug"]).strip())
            for x in (rec.get("names") or []):
                if x:
                    names.add(str(x).strip())
    except Exception:
        pass
    return names


FAMILY_SAFE_ACRONYMS = {
    "RNA", "DNA", "ATP", "GTP", "NAD", "NADH", "MHC", "TNF", "FERM", "SH2", "IGG", "IGA", "HLA",
}


def _scrub_gene_family(symbol: str, raw_group: str | None, approved_genes: set[str]) -> str | None:
    """Return a clean HGNC gene_group family label guaranteed not to leak the gene's own or exact member symbols."""
    if not isinstance(raw_group, str) or not raw_group.strip():
        return None
    kept: list[str] = []
    sym_pat = re.compile(rf"(?<![A-Za-z0-9]){re.escape(symbol)}(?![A-Za-z0-9])", re.I)
    for part in raw_group.split("|"):
        p = part.strip()
        if not p:
            continue
        if sym_pat.search(p):
            continue
        # Drop any group naming an exact uppercase >= 3-char approved HGNC symbol (e.g., "CSF1R, KIT, FLT3 ...")
        caps = [
            t for t in re.findall(r"\b[A-Z][A-Z0-9]{2,}\b", p)
            if t in approved_genes and t not in FAMILY_SAFE_ACRONYMS
        ]
        if caps:
            continue
        kept.append(p)
    return " | ".join(kept) if kept else None


def build_blinding_map(
    *,
    seed: int = 42,
    out_path: Path | None = None,
    hgnc_path: Path | None = None,
    extra_genes: list[str] | None = None,
    blind_drugs: bool = False,
    extra_drugs: list[str] | None = None,
    drug_lit_path: Path | None = None,
    include_gene_family: bool = False,
) -> dict[str, Any]:
    """Build deterministic seeded opaque gene ID map (+ optional M37 drug ID map / M48 HGNC gene_family) outside RUN_DIR."""
    hg_file = hgnc_path or (RAW / "hgnc_complete_set.txt")
    approved_genes: set[str] = set()
    alias_to_gene: dict[str, str] = {}
    ambiguous: set[str] = set()
    protein_terms: dict[str, str] = {}
    raw_gene_groups: dict[str, str] = {}

    if hg_file.exists():
        cols = ["symbol", "prev_symbol", "alias_symbol", "name"]
        if include_gene_family:
            cols.append("gene_group")
        hg = pd.read_csv(hg_file, sep="\t", usecols=cols, dtype=str)
        for row in hg.itertuples(index=False):
            sym = str(row.symbol or "").strip().upper()
            if not sym:
                continue
            approved_genes.add(sym)
            if include_gene_family:
                gg = getattr(row, "gene_group", None)
                if isinstance(gg, str) and gg.strip():
                    raw_gene_groups[sym] = gg.strip()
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

    drug_to_opaque: dict[str, str] = {}
    opaque_to_drug: dict[str, str] = {}
    if blind_drugs:
        raw_drugs: set[str] = set(PILOT_LEAKED_DRUGS)
        raw_drugs |= _load_drug_literature_names(drug_lit_path)
        for d in (extra_drugs or []):
            if d and str(d).strip():
                raw_drugs.add(str(d).strip())
        if GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0:
            try:
                conn = sqlite3.connect(f"file:{GRAPH_DB}?mode=ro", uri=True)
                for (dn,) in conn.execute("SELECT name FROM nodes WHERE type = 'Drug'"):
                    if dn and str(dn).strip():
                        raw_drugs.add(str(dn).strip())
                for (props_raw,) in conn.execute(
                    "SELECT props FROM evidence WHERE type IN ('open_targets_drug', 'clinical_indications', 'drug_literature')"
                ):
                    dd = json.loads(props_raw)
                    if dd.get("drug"):
                        raw_drugs.add(str(dd["drug"]).strip())
                    for x in (dd.get("names") or []):
                        if x:
                            raw_drugs.add(str(x).strip())
                    for k, v in dd.items():
                        if k.endswith("_drugs") and isinstance(v, list):
                            for x in v:
                                if x:
                                    raw_drugs.add(str(x).strip())
                conn.close()
            except Exception:
                pass
        # Canonicalize case-insensitively while filtering trivial stopwords/short noise
        norm_drugs: dict[str, str] = {}
        for d in sorted(raw_drugs):
            key = d.strip().lower()
            if len(key) < 3 or key.upper() in PROSE_STOPWORDS or key in {"placebo", "control", "none", "nan"}:
                continue
            norm_drugs.setdefault(key, d.strip())
        sorted_drug_keys = sorted(norm_drugs)
        # Derived seed keeps gene_to_opaque 100% identical to blind_drugs=False for the same seed
        rng_drugs = random.Random(seed + 10007)
        shuffled_drugs = list(sorted_drug_keys)
        rng_drugs.shuffle(shuffled_drugs)
        drug_to_opaque = {k: f"DRUG_{i:04d}" for i, k in enumerate(shuffled_drugs, start=1)}
        opaque_to_drug = {op: norm_drugs[k] for k, op in drug_to_opaque.items()}

    opaque_to_family: dict[str, str] = {}
    if include_gene_family:
        for sym, raw_grp in raw_gene_groups.items():
            op = gene_to_opaque.get(sym)
            if not op:
                continue
            clean_fam = _scrub_gene_family(sym, raw_grp, approved_genes)
            if clean_fam:
                opaque_to_family[op] = clean_fam

    payload = {
        "schema_version": "1.2" if include_gene_family else ("1.1" if blind_drugs else "1.0"),
        "milestone": "M48" if include_gene_family else ("M37" if blind_drugs else "M22"),
        "seed": seed,
        "blind_drugs": bool(blind_drugs),
        "include_gene_family": bool(include_gene_family),
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "blinded_specialists": list(BLINDED_SPECIALISTS),
        "excluded_specialists": ["literature-agent (verbatim abstract quotes cannot be scrubbed without breaking literal check)"],
        "n_genes": len(gene_to_opaque),
        "n_aliases": len(alias_to_opaque),
        "n_protein_terms": len(protein_name_to_opaque),
        "n_drugs": len(drug_to_opaque),
        "n_gene_families": len(opaque_to_family),
        "gene_to_opaque": gene_to_opaque,
        "opaque_to_gene": opaque_to_gene,
        "alias_to_opaque": alias_to_opaque,
        "protein_name_to_opaque": protein_name_to_opaque,
        "drug_to_opaque": drug_to_opaque,
        "opaque_to_drug": opaque_to_drug,
        "opaque_to_family": opaque_to_family,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    return payload


class Blinder:
    """Fast deterministic scrubber/unblinder loaded from an out-of-band map JSON."""

    def __init__(self, map_data: dict[str, Any]):
        self.seed = map_data.get("seed")
        self.blind_drugs: bool = bool(map_data.get("blind_drugs") or map_data.get("drug_to_opaque"))
        self.include_gene_family: bool = bool(map_data.get("include_gene_family"))
        self.gene_to_opaque: dict[str, str] = map_data["gene_to_opaque"]
        self.opaque_to_gene: dict[str, str] = map_data["opaque_to_gene"]
        self.alias_to_opaque: dict[str, str] = {k.upper(): v for k, v in map_data.get("alias_to_opaque", {}).items()}
        self.protein_to_opaque: dict[str, str] = {k.lower(): v for k, v in map_data.get("protein_name_to_opaque", {}).items()}
        self.drug_to_opaque: dict[str, str] = {k.lower(): v for k, v in map_data.get("drug_to_opaque", {}).items()}
        self.opaque_to_drug: dict[str, str] = dict(map_data.get("opaque_to_drug", {}))
        self.opaque_to_family: dict[str, str] = dict(map_data.get("opaque_to_family", {}))

        # Build fast prose regexes: (1) explicit multi-word & UniProt protein names, (2) drug phrases, (3) token-level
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

        # Multi-word or punctuated drug names (spaces, slashes, parentheses, hyphens with digits/short codes)
        multi_drug_terms = sorted(
            {t for t in self.drug_to_opaque if (" " in t or "/" in t or "(" in t or "-" in t)},
            key=len,
            reverse=True,
        )
        self._drug_phrase_re = (
            re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(t) for t in multi_drug_terms) + r")(?![A-Za-z0-9])", re.I)
            if multi_drug_terms
            else None
        )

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
        # Token regex scans candidate gene/alias/drug tokens and looks up in O(1) dict (no 100k-branch regex!)
        # a word may carry hyphens and underscores (SERPINB5-mediated, IL6_HUMAN): such a token is scrubbed part by part
        self._token_re = re.compile(r"(?<![A-Za-z0-9_])([A-Za-z][A-Za-z0-9_\-]{1,40})(?![A-Za-z0-9_])")

    def decode_gene(self, symbol: str) -> str | None:
        s = (symbol or "").strip().upper()
        return self.opaque_to_gene.get(s)

    def encode_gene(self, symbol: str) -> str:
        s = (symbol or "").strip().upper()
        return self.gene_to_opaque.get(s) or self.alias_to_opaque.get(s) or symbol

    def encode_drug(self, name: str) -> str:
        s = (name or "").strip().lower()
        return self.drug_to_opaque.get(s) or name

    def decode_drug(self, opaque_id: str) -> str | None:
        return self.opaque_to_drug.get((opaque_id or "").strip().upper())

    def _blind_word(self, raw: str) -> str:
        """One word: the opaque id when it names a gene, a protein or a drug, the word itself otherwise."""
        up, low = raw.upper(), raw.lower()
        if up.startswith(("GENE_", "DRUG_", "__EVHOLD_")) or up in PROSE_STOPWORDS:
            return raw
        if self.blind_drugs and low in self.drug_to_opaque:
            return self.drug_to_opaque[low]
        # exact approved symbol, previous symbol or alias (plain lowercase English words stay unless explicitly listed)
        if up in self.alias_to_opaque:
            if raw.islower() and low not in self._explicit_lower:
                return raw
            return self.alias_to_opaque[up]
        if low in self._explicit_lower:
            return self._explicit_lower[low]
        return raw

    def _blind_token(self, raw: str) -> str:
        out = self._blind_word(raw)
        if out != raw or not ("-" in raw or "_" in raw) or raw.upper().startswith(("GENE_", "DRUG_", "__EVHOLD_")):
            return out
        parts = re.split(r"([-_])", raw)                           # SERPINB5-mediated, IL6_HUMAN: each part is a word of its own
        return "".join(p if p in ("-", "_") or len(p) < 2 else self._blind_word(p) for p in parts)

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

        if self.blind_drugs:
            s = CHEMBL_URL_RE.sub("https://platform.opentargets.org/drug/REDACTED", s)
            s = CHEMBL_ID_RE.sub("CHEMBL_REDACTED", s)
            if self._drug_phrase_re is not None:
                s = self._drug_phrase_re.sub(lambda m: self.drug_to_opaque.get(m.group(1).lower(), m.group(0)), s)

        if self._phrase_re is not None:
            s = self._phrase_re.sub(lambda m: self._explicit_lower.get(m.group(1).lower(), m.group(0)), s)

        s = self._token_re.sub(lambda m: self._blind_token(m.group(1)), s)
        for idx, tok in enumerate(ev_tokens):
            s = s.replace(f"__EVHOLD_{idx}__", tok)
        return s

    def blind_obj(self, obj: Any, *, key_hint: str | None = None) -> Any:
        if isinstance(obj, dict):
            out = {}
            for k, v in obj.items():
                new_k = self.blind_text(k) if (self.blind_drugs and key_hint == "arms" and isinstance(k, str)) else k
                out[new_k] = self.blind_obj(v, key_hint=k)
            if self.include_gene_family and "gene_family" not in out:
                for gk in ("gene", "symbol", "target"):
                    gv = out.get(gk)
                    if isinstance(gv, str) and gv in self.opaque_to_family:
                        out["gene_family"] = self.opaque_to_family[gv]
                        break
            return out
        if isinstance(obj, list):
            return [self.blind_obj(v, key_hint=key_hint) for v in obj]
        if isinstance(obj, str):
            if self.blind_drugs and key_hint == "url":
                return CHEMBL_URL_RE.sub("https://platform.opentargets.org/drug/REDACTED", obj)
            if key_hint in SKIP_KEYS or EV_ID_RE.fullmatch(obj.strip()):
                return obj
            if self.blind_drugs and key_hint in DRUG_KEYS:
                low = obj.strip().lower()
                if low in self.drug_to_opaque:
                    return self.drug_to_opaque[low]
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
        s = OPAQUE_RE.sub(lambda m: self.opaque_to_gene.get(m.group(0), m.group(0)), text)
        if self.opaque_to_drug:
            s = OPAQUE_DRUG_RE.sub(lambda m: self.opaque_to_drug.get(m.group(0), m.group(0)), s)
        return s

    def unblind_obj(self, obj: Any) -> Any:
        if isinstance(obj, dict):
            return {self.unblind_text(k) if isinstance(k, str) else k: self.unblind_obj(v) for k, v in obj.items()}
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


def audit_drug_leaks(blinder: Blinder, *, drug_lit_path: Path | None = None) -> dict[str, Any]:
    """M37 zero-leak check across all 14 pilot leaked drugs + every drug in data/drug_literature.json."""
    drugs_to_test = sorted(set(PILOT_LEAKED_DRUGS) | _load_drug_literature_names(drug_lit_path), key=str.lower)
    leaks: list[dict[str, Any]] = []
    for drug in drugs_to_test:
        payload = {
            "gene": "CXCR2",
            "drug": drug,
            "other_drugs": [drug],
            "url": "https://platform.opentargets.org/drug/CHEMBL279785",
            "evidence_id": "EV:open_targets_drug:abc123def456",
            "arms": {drug: {"diff_nr_minus_r": 0.42, "padj": 0.01}},
            "summary": f"Target is modulated by {drug} (phase 2 trial) [EV:open_targets_drug:abc123def456].",
        }
        blinded = blinder.blind_obj(payload)
        blob = json.dumps(blinded)
        if re.search(rf"(?<![A-Za-z0-9]){re.escape(drug)}(?![A-Za-z0-9])", blob, re.I):
            leaks.append({"drug": drug, "blinded": blinded})
        if "CHEMBL279785" in blob:
            leaks.append({"drug": drug, "error": "CHEMBL URL leaked"})
        if "EV:open_targets_drug:abc123def456" not in blob:
            leaks.append({"drug": drug, "error": "evidence_id corrupted"})
    return {
        "drugs_checked": len(drugs_to_test),
        "leaks_found": len(leaks),
        "leaks": leaks,
        "passed": len(leaks) == 0,
    }


def audit_family_leaks(blinder: Blinder) -> dict[str, Any]:
    """M48 zero-leak check on HGNC gene_family annotations: confirms zero exact symbols leak and family labels attach."""
    probe_genes = [
        "CXCR2", "CXCL8", "JAK2", "SERPINB5", "MMP1", "IL12B", "CD274",
        "DUOX2", "CHI3L1", "AQP8", "LCN2", "SELP", "FLT3", "AGK", "JUN",
    ]
    leaks: list[dict[str, Any]] = []
    annotated = 0
    for g in probe_genes:
        if g not in blinder.gene_to_opaque:
            continue
        blinded = blinder.blind_obj({"gene": g, "log2fc": 2.5, "evidence_id": "EV:expression_meta:abc123def456"})
        fam = blinded.get("gene_family")
        if fam:
            annotated += 1
            if re.search(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])", fam, re.I):
                leaks.append({"gene": g, "gene_family": fam, "error": "self symbol leaked"})
        blob = json.dumps(blinded)
        if re.search(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])", blob, re.I):
            leaks.append({"gene": g, "blinded": blinded, "error": "gene symbol leaked in blinded payload"})
    return {
        "genes_checked": len(probe_genes),
        "genes_annotated_with_family": annotated,
        "leaks_found": len(leaks),
        "leaks": leaks,
        "passed": len(leaks) == 0 and annotated > 0,
    }


def _jaccard(a: set[str], b: set[str]) -> float:
    u = a | b
    return round(len(a & b) / len(u), 4) if u else 0.0


def evaluate_no_literature_ablation(
    blinded_gene_lists: list[list[str]],
    *,
    top_k: int = 14,
    threshold: float = 0.70,
    conv_table_path: Path | None = None,
    config_path: Path | None = None,
    no_lit_reference: list[str] | None = None,
) -> dict[str, Any]:
    """M38 pre-registered comparator: compare blinded runs against `convergence without literature/tractability`.

    Uses the exact `score_data_only` definition from `src/ucatlas/evaluate.py` (`score - sw['literature']*c_literature
    - sw['tractability']*c_tractability`) with zero weight changes. Applies the pre-registered M33 threshold:
    mean Jaccard >= 0.70 -> `literature_layer_dependent`, preserving the pilot `prior_knowledge_dependent` label
    alongside with dates and rationale; < 0.70 -> hypothesis falsified and `prior_knowledge_dependent` stands.
    """
    if no_lit_reference is None:
        import yaml
        cp = config_path or (ROOT / "config.yaml")
        cfg = yaml.safe_load(cp.read_text(encoding="utf-8"))
        sw = cfg["convergence"]["stream_weights"]
        tp = conv_table_path or (PROCESSED / "convergence_table.parquet")
        t = pd.read_parquet(tp)
        t = t.copy()
        t["score_data_only"] = t["score"] - sw["literature"] * t["c_literature"] - sw["tractability"] * t["c_tractability"]
        t = t.sort_values(["score_data_only", "gene"], ascending=[False, True])
        no_lit_reference = [str(g).upper() for g in t["gene"].head(top_k).tolist()]

    ref_set = {g.upper() for g in no_lit_reference}
    per_run = [_jaccard({g.upper() for g in gl}, ref_set) for gl in blinded_gene_lists]
    mean_j = round(sum(per_run) / len(per_run), 4) if per_run else None
    passed = bool(mean_j is not None and mean_j >= threshold)

    return {
        "milestone": "M38",
        "protocol_commit_m33": "4631733e8d3fb9473a5c5b797f3e747d6afa2124",
        "ranking_profile": "convergence without literature/tractability (score_data_only)",
        "reference_top_k": list(no_lit_reference),
        "threshold": threshold,
        "n_blinded_runs": len(blinded_gene_lists),
        "jaccard_per_run": per_run,
        "mean_jaccard": mean_j,
        "jaccard_range": [min(per_run), max(per_run)] if per_run else None,
        "pilot_verdict_preserved": {
            "date": "2026-12-22",
            "label": "prior_knowledge_dependent",
            "basis": "M22 pilot (n=1 run, Jaccard 0.333/0.355 vs normal team < 0.70)",
        },
        "m38_verdict": {
            "date": datetime.now(timezone.utc).date().isoformat(),
            "label": "literature_layer_dependent" if passed else "prior_knowledge_dependent",
            "hypothesis_supported": passed,
            "rationale": (
                f"Mean Jaccard {mean_j:.4f} >= {threshold:.2f} against non-circular convergence without literature/tractability; "
                "re-labeled literature_layer_dependent while preserving pilot prior_knowledge_dependent record."
                if passed
                else f"Mean Jaccard {mean_j if mean_j is not None else 'n/a'} < {threshold:.2f} against convergence without literature/tractability; "
                     "literature-layer hypothesis falsified and prior_knowledge_dependent stands."
            ),
        },
    }


def score_multi_blinded_runs(
    run_dirs: list[Path],
    map_path: Path,
    *,
    normal_team_lists: list[list[str]] | None = None,
    clinical_genes: set[str] | None = None,
    data_only_top500: set[str] | None = None,
) -> dict[str, Any]:
    """M36/M38 multi-run blinded scorer: mean/range Jaccard vs normal, pairwise blinded Jaccard, 3-of-3 core, Wilson CIs."""
    from .fault_injection import proportion_stats

    blinder = _load_blinder(str(map_path))
    if normal_team_lists is None:
        from .baselines import TEAM_RUNS
        normal_team_lists = []
        for rname in TEAM_RUNS:
            np_path = ROOT / "runs" / rname / "narrative.json"
            if np_path.exists():
                normal_team_lists.append([x["gene"].upper() for x in json.loads(np_path.read_text(encoding="utf-8")).get("targets", [])])
    if clinical_genes is None:
        from .evaluate import clinical_targets
        clinical_genes = set(clinical_targets()["gene"]) if (RAW / "extra" / "ot_clinical_precedence.parquet").exists() else set()
    if data_only_top500 is None:
        tp = PROCESSED / "convergence_table.parquet"
        if tp.exists():
            df = pd.read_parquet(tp)
            top_t = set(df.nlargest(500, "score_target")["gene"].str.upper())
            top_b = set(df.nlargest(500, "score_biomarker")["gene"].str.upper())
            data_only_top500 = top_t | top_b
        else:
            data_only_top500 = set()

    run_records: list[dict[str, Any]] = []
    gene_lists: list[list[str]] = []
    for rdir in run_dirs:
        fp = rdir / "findings.json"
        raw = json.loads(fp.read_text(encoding="utf-8"))
        unb = blinder.unblind_obj(raw)
        genes = [str(t["gene"]).upper() for t in unb.get("targets", []) if isinstance(t, dict) and t.get("gene")]
        gene_lists.append(genes)
        gset = set(genes)
        j_norm = [_jaccard(gset, set(tl)) for tl in normal_team_lists] if normal_team_lists else []
        clin_k = len(gset & clinical_genes)
        t500_k = len(gset & data_only_top500)
        run_records.append({
            "run_dir": rdir.name,
            "n_targets": len(genes),
            "targets_unblinded": genes,
            "jaccard_vs_normal_team": j_norm,
            "mean_jaccard_vs_normal_team": round(sum(j_norm) / len(j_norm), 4) if j_norm else None,
            "clinical_targets": proportion_stats(clin_k, len(genes)),
            "in_data_only_top500": proportion_stats(t500_k, len(genes)),
        })

    # Pairwise Jaccard among blinded runs themselves
    pairwise: list[float] = []
    for i in range(len(gene_lists)):
        for j in range(i + 1, len(gene_lists)):
            pairwise.append(_jaccard(set(gene_lists[i]), set(gene_lists[j])))

    # Common core across ALL blinded runs (gene-by-gene)
    gene_counts: dict[str, int] = {}
    for gl in gene_lists:
        for g in set(gl):
            gene_counts[g] = gene_counts.get(g, 0) + 1
    common_core = sorted(g for g, c in gene_counts.items() if c == len(gene_lists)) if gene_lists else []

    vs_normal_means = [r["mean_jaccard_vs_normal_team"] for r in run_records if r["mean_jaccard_vs_normal_team"] is not None]
    clin_rates = [r["clinical_targets"]["rate"] for r in run_records if r["clinical_targets"]["rate"] is not None]
    t500_rates = [r["in_data_only_top500"]["rate"] for r in run_records if r["in_data_only_top500"]["rate"] is not None]

    return {
        "milestone": "M36",
        "n_blinded_runs": len(run_records),
        "runs": run_records,
        "jaccard_vs_normal_team_summary": {
            "mean": round(sum(vs_normal_means) / len(vs_normal_means), 4) if vs_normal_means else None,
            "range": [min(vs_normal_means), max(vs_normal_means)] if vs_normal_means else None,
        },
        "pairwise_jaccard_among_blinded_runs": {
            "n_pairs": len(pairwise),
            "values": pairwise,
            "mean": round(sum(pairwise) / len(pairwise), 4) if pairwise else None,
            "range": [min(pairwise), max(pairwise)] if pairwise else None,
        },
        "clinical_target_rate_range": [min(clin_rates), max(clin_rates)] if clin_rates else None,
        "data_only_top500_rate_range": [min(t500_rates), max(t500_rates)] if t500_rates else None,
        "common_core_all_runs": common_core,
        "gene_frequency_across_runs": dict(sorted(gene_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
    }


def write_claude_launch_script(
    seed_dir: Path,
    run_dir: Path,
    map_path: Path,
    *,
    script_name: str = "run_blinded.ps1",
    blind_drugs: bool = False,
    run_dirs: list[Path] | None = None,
) -> Path:
    """Write a sequential PowerShell script for the user to launch blinded Claude Code runs (never parallel)."""
    script = seed_dir / script_name
    targets_to_run = run_dirs or [run_dir]
    drug_note = " and every compound/drug name is an opaque ID (DRUG_XXXX)" if blind_drugs else ""
    milestone = "M37 (Gene + Drug Blinding)" if blind_drugs else ("M36 (Multi-Run Blinding)" if len(targets_to_run) > 1 else "M22 (Epistemic Blinding)")
    lines = [
        f"# {milestone} sequential launcher (run by user on Claude Code subscription; never run two claude -p concurrently)",
        f'$env:ATLAS_BLINDING_MAP = "{map_path.resolve()}"',
        "",
    ]
    for rd in targets_to_run:
        lines.append(f'$RunDir = "{rd.as_posix()}"')
        lines.append("New-Item -ItemType Directory -Force -Path $RunDir | Out-Null")
        for agent in BLINDED_SPECIALISTS:
            out_file = AGENT_OUTPUT[agent]
            lines.append(f'Write-Host "Running blinded specialist {agent} -> $RunDir/{out_file}..."')
            lines.append(
                f'claude -p "Run specialist {agent} for blinded run $RunDir. Every gene symbol is an opaque ID (GENE_XXXXX){drug_note}; '
                f'cite real EV:... IDs verbatim and write findings to $RunDir/{out_file}." '
                f'--agent {agent} --no-session-persistence'
            )
        lines.append(f'Write-Host "Running blinded orchestrator -> $RunDir/findings.json..."')
        lines.append(
            f'claude -p "Synthesize the 5 blinded specialist files in $RunDir into $RunDir/findings.json using the exact same '
            f'14-target decision structure (no filesystem search outside $RunDir, no literature search). Every gene is GENE_XXXXX{drug_note}." '
            f'--no-session-persistence'
        )
        if blind_drugs:
            lines.append(f'Write-Host "Running tool-less context-leakage auditor -> $RunDir/reader_guesses.json..."')
            lines.append(
                f'claude -p "Read ONLY the 14 blinded target summaries in $RunDir/findings.json (use ZERO tools). '
                f'For each opaque GENE_XXXXX, guess the real human HGNC gene symbol with confidence (high/medium/low) and clue, '
                f'and write JSON {{guesses: [{{opaque_id, guessed_gene, confidence, clue}}]}} to $RunDir/reader_guesses.json." '
                f'--tools "" --no-session-persistence'
            )
        lines.append("")
    lines.extend([
        "Remove-Item Env:ATLAS_BLINDING_MAP -ErrorAction SilentlyContinue",
        f'uv run python -m ucatlas.blinding --score --run-dir "{targets_to_run[-1].as_posix()}" --map "{map_path.resolve()}"',
    ])
    script.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return script


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--blind-drugs", action="store_true", help="M37: also pseudonymize drug names (DRUG_XXXX) and redact ChEMBL URLs")
    ap.add_argument("--include-gene-family", action="store_true", help="M48: attach scrubbed HGNC gene_family annotations while keeping symbols opaque")
    ap.add_argument("--prepare", action="store_true", help="Generate seeded map outside RUN_DIR, run zero-leak check, and write launch script")
    ap.add_argument("--prepare-m36", action="store_true", help="M36: write sequential launcher for blinded rep2 and rep3 using seed_42 map")
    ap.add_argument("--score", action="store_true", help="Unblind and score a completed blinded run directory")
    ap.add_argument("--run-dir", type=Path, default=Path("runs/2026-12-22_blinded"))
    ap.add_argument("--map", type=Path, dest="map_path", default=None)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)

    suffix = "_family" if args.include_gene_family else ("_drugs" if args.blind_drugs else "")
    seed_dir = BLINDING_DIR / f"seed_{args.seed}{suffix}"
    map_path = args.map_path or (seed_dir / "map.json")

    if args.prepare_m36:
        base_seed_dir = BLINDING_DIR / f"seed_{args.seed}"
        base_map = args.map_path or (base_seed_dir / "map.json")
        if not base_map.exists():
            build_blinding_map(seed=args.seed, out_path=base_map, blind_drugs=False)
        script = write_claude_launch_script(
            base_seed_dir,
            Path("runs/2026-12-23_blinded_rep2"),
            base_map,
            script_name="run_blinded_rep2_rep3.ps1",
            blind_drugs=False,
            run_dirs=[Path("runs/2026-12-23_blinded_rep2"), Path("runs/2026-12-23_blinded_rep3")],
        )
        print(json.dumps({"map_path": str(base_map), "launch_script": str(script)}, indent=2))
        return 0

    if args.prepare:
        payload = build_blinding_map(
            seed=args.seed,
            out_path=map_path,
            blind_drugs=args.blind_drugs,
            include_gene_family=args.include_gene_family,
        )
        blinder = Blinder(payload)
        leak_audit = audit_known_leaks(blinder)
        drug_audit = audit_drug_leaks(blinder) if args.blind_drugs else None
        family_audit = audit_family_leaks(blinder) if args.include_gene_family else None
        default_run = Path("runs/2026-12-23_blinded_drugs") if args.blind_drugs else args.run_dir
        script = write_claude_launch_script(
            seed_dir,
            default_run,
            map_path,
            script_name="run_blinded_family.ps1" if args.include_gene_family else ("run_blinded_drugs.ps1" if args.blind_drugs else "run_blinded.ps1"),
            blind_drugs=args.blind_drugs,
        )
        ok = (
            leak_audit["passed"]
            and (drug_audit["passed"] if drug_audit is not None else True)
            and (family_audit["passed"] if family_audit is not None else True)
        )
        print(json.dumps({
            "map_path": str(map_path),
            "launch_script": str(script),
            "blind_drugs": args.blind_drugs,
            "include_gene_family": args.include_gene_family,
            "n_genes": payload["n_genes"],
            "n_aliases": payload["n_aliases"],
            "n_protein_terms": payload["n_protein_terms"],
            "n_drugs": payload["n_drugs"],
            "n_gene_families": payload["n_gene_families"],
            "leak_audit": leak_audit,
            "drug_leak_audit": drug_audit,
            "family_leak_audit": family_audit,
        }, indent=2))
        return 0 if ok else 1

    if args.score:
        res = score_blinded_run(args.run_dir, map_path, write=args.write)
        print(json.dumps(res, indent=2))
        return 0

    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
