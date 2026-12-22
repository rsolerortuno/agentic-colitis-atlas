"""Versioned HGNC gene symbol resolution, locus classification, and auditable protein-coding filter.

Never guesses non-coding status solely from prefixes such as LOC*, never silently reassigns
ambiguous aliases or previous symbols, and records exact before/after denominators and exclusions.
"""
from __future__ import annotations

import hashlib
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd
import requests

HGNC_FTP_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"

_HGNC_COLS = (
    "hgnc_id",
    "symbol",
    "name",
    "locus_group",
    "locus_type",
    "status",
    "alias_symbol",
    "prev_symbol",
    "ensembl_gene_id",
    "uniprot_ids",
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class HGNCReference:
    """In-memory indexed HGNC reference table for deterministic symbol & locus resolution."""

    def __init__(self, df: pd.DataFrame, *, source: str, sha256: str, version: str = "hgnc_complete_set"):
        self.source = source
        self.sha256 = sha256
        self.version = version
        self.total_entries = len(df)

        self.approved: dict[str, dict[str, str]] = {}
        self.withdrawn: set[str] = set()
        self.prev_map: dict[str, list[str]] = {}
        self.alias_map: dict[str, list[str]] = {}

        for row in df.itertuples(index=False):
            sym = str(getattr(row, "symbol", "") or "").strip().upper()
            if not sym:
                continue
            status = str(getattr(row, "status", "Approved") or "Approved").strip()
            rec = {
                "hgnc_id": str(getattr(row, "hgnc_id", "") or "").strip(),
                "symbol": sym,
                "name": str(getattr(row, "name", "") or "").strip(),
                "locus_group": str(getattr(row, "locus_group", "") or "").strip(),
                "locus_type": str(getattr(row, "locus_type", "") or "").strip(),
                "status": status,
                "ensembl_gene_id": str(getattr(row, "ensembl_gene_id", "") or "").strip(),
                "uniprot_ids": str(getattr(row, "uniprot_ids", "") or "").strip(),
            }
            if status == "Approved":
                self.approved[sym] = rec
                for raw_prev in str(getattr(row, "prev_symbol", "") or "").split("|"):
                    p = raw_prev.strip().strip('"').upper()
                    if p and p != sym:
                        self.prev_map.setdefault(p, []).append(sym)
                for raw_alias in str(getattr(row, "alias_symbol", "") or "").split("|"):
                    a = raw_alias.strip().strip('"').upper()
                    if a and a != sym:
                        self.alias_map.setdefault(a, []).append(sym)
            else:
                self.withdrawn.add(sym)

        # Deduplicate mapped candidate lists deterministically
        self.prev_map = {k: sorted(set(v)) for k, v in self.prev_map.items()}
        self.alias_map = {k: sorted(set(v)) for k, v in self.alias_map.items()}

    @classmethod
    def from_tsv(cls, path: Path, *, source: str | None = None, version: str = "hgnc_complete_set") -> "HGNCReference":
        header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
        usecols = [c for c in _HGNC_COLS if c in header]
        df = pd.read_csv(path, sep="\t", usecols=usecols, dtype=str, keep_default_na=False)
        return cls(df, source=source or str(path.name), sha256=_sha256_file(path), version=version)

    @classmethod
    def from_records(cls, records: list[dict[str, Any]], *, source: str = "in_memory_fixture", version: str = "fixture") -> "HGNCReference":
        df = pd.DataFrame(records)
        for col in _HGNC_COLS:
            if col not in df.columns:
                df[col] = ""
        payload = df.to_csv(sep="\t", index=False).encode("utf-8")
        return cls(df, source=source, sha256=hashlib.sha256(payload).hexdigest(), version=version)

    def resolve_symbol(
        self,
        raw_symbol: str,
        *,
        allow_previous_symbols: bool = True,
        allow_alias_symbols: bool = False,
    ) -> dict[str, Any]:
        sym = str(raw_symbol or "").strip().upper()
        if not sym:
            return {"input": raw_symbol, "match_type": "empty", "approved_symbol": None, "is_protein_coding": False}

        if sym in self.approved:
            rec = self.approved[sym]
            return {
                "input": raw_symbol,
                "match_type": "approved",
                "approved_symbol": rec["symbol"],
                "hgnc_id": rec["hgnc_id"],
                "ensembl_gene_id": rec["ensembl_gene_id"],
                "uniprot_primary": rec["uniprot_ids"].split("|")[0] if rec["uniprot_ids"] else "",
                "locus_group": rec["locus_group"],
                "locus_type": rec["locus_type"],
                "is_protein_coding": rec["locus_group"] == "protein-coding gene",
            }

        if allow_previous_symbols and sym in self.prev_map:
            cands = self.prev_map[sym]
            if len(cands) == 1:
                rec = self.approved[cands[0]]
                return {
                    "input": raw_symbol,
                    "match_type": "previous_symbol",
                    "approved_symbol": rec["symbol"],
                    "hgnc_id": rec["hgnc_id"],
                    "ensembl_gene_id": rec["ensembl_gene_id"],
                    "uniprot_primary": rec["uniprot_ids"].split("|")[0] if rec["uniprot_ids"] else "",
                    "locus_group": rec["locus_group"],
                    "locus_type": rec["locus_type"],
                    "is_protein_coding": rec["locus_group"] == "protein-coding gene",
                }
            return {
                "input": raw_symbol,
                "match_type": "ambiguous_previous",
                "approved_symbol": None,
                "candidates": cands,
                "is_protein_coding": False,
            }

        if sym in self.withdrawn:
            return {
                "input": raw_symbol,
                "match_type": "withdrawn",
                "approved_symbol": None,
                "is_protein_coding": False,
            }

        if allow_alias_symbols and sym in self.alias_map:
            cands = self.alias_map[sym]
            if len(cands) == 1:
                rec = self.approved[cands[0]]
                return {
                    "input": raw_symbol,
                    "match_type": "alias_symbol",
                    "approved_symbol": rec["symbol"],
                    "hgnc_id": rec["hgnc_id"],
                    "ensembl_gene_id": rec["ensembl_gene_id"],
                    "uniprot_primary": rec["uniprot_ids"].split("|")[0] if rec["uniprot_ids"] else "",
                    "locus_group": rec["locus_group"],
                    "locus_type": rec["locus_type"],
                    "is_protein_coding": rec["locus_group"] == "protein-coding gene",
                }
            return {
                "input": raw_symbol,
                "match_type": "ambiguous_alias",
                "approved_symbol": None,
                "candidates": cands,
                "is_protein_coding": False,
            }

        return {
            "input": raw_symbol,
            "match_type": "unmatched",
            "approved_symbol": None,
            "is_protein_coding": False,
        }

    def audit_gene_universe(
        self,
        raw_symbols: list[str],
        *,
        allow_previous_symbols: bool = True,
        allow_alias_symbols: bool = False,
    ) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
        """Resolve an entire measured gene list and return (resolved_by_input, audit_summary)."""
        raw_norm = [str(s or "").strip().upper() for s in raw_symbols]
        n_raw = len(raw_norm)
        input_counts = Counter(raw_norm)
        n_input_duplicates = sum(c - 1 for c in input_counts.values() if c > 1)
        unique_inputs = list(dict.fromkeys(raw_norm))

        resolved_by_input: dict[str, dict[str, Any]] = {}
        approved_to_inputs: dict[str, list[str]] = {}
        match_counts: Counter[str] = Counter()
        excluded_locus: Counter[str] = Counter()
        ambiguous_items: list[dict[str, Any]] = []
        withdrawn_items: list[str] = []
        unmatched_items: list[str] = []

        for sym in unique_inputs:
            info = self.resolve_symbol(
                sym,
                allow_previous_symbols=allow_previous_symbols,
                allow_alias_symbols=allow_alias_symbols,
            )
            resolved_by_input[sym] = info
            mt = info["match_type"]
            match_counts[mt] += 1
            if info.get("approved_symbol"):
                approved_to_inputs.setdefault(info["approved_symbol"], []).append(sym)
                if not info["is_protein_coding"]:
                    lg = info.get("locus_group") or "unspecified_non_coding"
                    lt = info.get("locus_type") or ""
                    excluded_locus[f"{lg} ({lt})" if lt else lg] += 1
            elif mt in ("ambiguous_previous", "ambiguous_alias"):
                ambiguous_items.append({"input": sym, "match_type": mt, "candidates": info.get("candidates", [])})
            elif mt == "withdrawn":
                withdrawn_items.append(sym)
            elif mt == "unmatched":
                unmatched_items.append(sym)

        # Collisions where two distinct input symbols map to the same approved HGNC symbol
        mapped_collisions = {k: v for k, v in approved_to_inputs.items() if len(v) > 1}
        protein_coding_symbols = sorted({
            info["approved_symbol"]
            for info in resolved_by_input.values()
            if info.get("approved_symbol") and info.get("is_protein_coding")
        })
        hgnc_resolved_symbols = sorted(approved_to_inputs.keys())

        audit = {
            "source": self.source,
            "version": self.version,
            "sha256": self.sha256,
            "hgnc_total_entries": self.total_entries,
            "allow_previous_symbols": allow_previous_symbols,
            "allow_alias_symbols": allow_alias_symbols,
            "denominators": {
                "measured_raw_entries": n_raw,
                "measured_unique_inputs": len(unique_inputs),
                "hgnc_resolved_unique": len(hgnc_resolved_symbols),
                "protein_coding_target_universe": len(protein_coding_symbols),
            },
            "input_duplicates": n_input_duplicates,
            "mapped_symbol_collisions": len(mapped_collisions),
            "mapped_collision_examples": dict(list(mapped_collisions.items())[:15]),
            "match_counts": dict(match_counts),
            "non_coding_excluded_total": len(hgnc_resolved_symbols) - len(protein_coding_symbols),
            "excluded_by_locus_group": dict(excluded_locus.most_common(15)),
            "withdrawn_count": len(withdrawn_items),
            "withdrawn_examples": withdrawn_items[:15],
            "ambiguous_count": len(ambiguous_items),
            "ambiguous_examples": ambiguous_items[:15],
            "unmatched_count": len(unmatched_items),
            "unmatched_examples": unmatched_items[:20],
        }
        return resolved_by_input, audit


def load_or_fetch_hgnc(
    cache_dir: Path,
    *,
    local_fallbacks: list[Path] | None = None,
    timeout: int = 60,
) -> tuple[HGNCReference, dict[str, Any]]:
    """Load versioned HGNC complete set from cache, read-only local fallback, or public HGNC FTP."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cached_path = cache_dir / "hgnc_complete_set.txt"
    source_label = HGNC_FTP_URL

    if cached_path.exists():
        target = cached_path
        source_label = f"cached:{cached_path.name} ({HGNC_FTP_URL})"
    else:
        found_local = None
        for fb in (local_fallbacks or []):
            if fb.exists() and fb.stat().st_size > 100_000:
                found_local = fb
                break
        if found_local is not None:
            cached_path.write_bytes(found_local.read_bytes())
            target = cached_path
            source_label = f"local_copy_of_hgnc_complete_set ({HGNC_FTP_URL})"
        else:
            resp = requests.get(HGNC_FTP_URL, timeout=timeout)
            resp.raise_for_status()
            cached_path.write_bytes(resp.content)
            target = cached_path

    ref = HGNCReference.from_tsv(target, source=source_label, version="hgnc_complete_set")
    checksum = {
        "name": target.name,
        "source": source_label,
        "bytes": target.stat().st_size,
        "sha256": ref.sha256,
    }
    return ref, checksum
