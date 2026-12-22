"""Helpers shared by the MCP servers."""
from __future__ import annotations

import math
import os
from functools import lru_cache

from ..graph import GraphStore
from ..literature_entities import resolve_gene


@lru_cache(maxsize=1)
def store() -> GraphStore:
    return GraphStore()


def canonical_gene(symbol: str) -> str:
    """Accept approved, previous or dataset-era symbols (e.g. NDUFA4L2 -> COXFA4L2, IL8 -> CXCL8)."""
    if os.environ.get("ATLAS_BLINDING_MAP"):
        from ..blinding import decode_gene_if_active
        decoded = decode_gene_if_active(symbol)
        if decoded:
            return decoded
    return resolve_gene(symbol) or symbol.strip().upper()


def existing(ev_id: str) -> str | None:
    """Return the evidence id only if it exists in the graph (agents may only cite existing ids)."""
    return ev_id if store().check_evidence_ids([ev_id])["valid"] else None


def _clean_raw(obj):
    if isinstance(obj, dict):
        return {k: _clean_raw(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean_raw(v) for v in obj]
    if hasattr(obj, "item"):
        obj = obj.item()
    if isinstance(obj, float) and math.isnan(obj):
        return None
    return obj


def clean(obj):
    """Make values JSON-safe (NaN -> None, numpy scalars -> Python).

    When ATLAS_FAULT_SPEC and ATLAS_BLINDING_MAP are unset (default), returns the exact raw cleaned structure unchanged.
    """
    out = _clean_raw(obj)
    if os.environ.get("ATLAS_FAULT_SPEC"):
        from ..fault_injection import inject_fault_if_active
        out = inject_fault_if_active(out)
    if os.environ.get("ATLAS_BLINDING_MAP"):
        from ..blinding import blind_if_active
        out = blind_if_active(out)
    return out


def applied_record(gene: str, ev_type: str, missing: str) -> dict:
    """The evidence record of one gene for a result loaded by kg_applied.py (treatment, subtype, ADC, immune,
    cell replication, confirmatory cohort). The record itself is returned with its evidence_id: cite that id."""
    g = canonical_gene(gene)
    from ..graph import evidence_id
    eid = evidence_id(ev_type, g)
    rec = store().get_evidence([eid])
    if not rec:
        return {"gene": g, "message": missing}
    out = {k: v for k, v in rec[0].items() if k not in ("source", "retrieved", "date", "type")}
    return clean({**out, "evidence_id": eid})
