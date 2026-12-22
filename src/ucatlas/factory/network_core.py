"""Reusable knowledge & protein-association network builder for Cytoscape.js (STRING CC BY 4.0 + internal atlas).

Differentiates STRING experimental physical interactions, STRING functional associations, and internal
atlas differential-expression / clinical-drug edges. Declares display caps and omitted counts explicitly,
and provides an accessible flat edge table alongside the Cytoscape payload.
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

STRING_API_URL = "https://string-db.org/api/json/network"
STRING_VERSION_LABEL = "STRING v12.0 REST (Homo sapiens 9606)"
STRING_LICENSE = "CC BY 4.0 (STRING Consortium)"


def fetch_string_interactions(
    genes: list[str],
    cache_dir: Path,
    *,
    required_score: int = 700,
    timeout: int = 35,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Fetch and cache high-confidence human STRING interactions for a candidate gene list."""
    clean_genes = sorted({g.strip().upper() for g in genes if g and g.strip()})[:40]
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / "string_network.json"

    if cache_path.exists():
        raw = cache_path.read_bytes()
        source = f"cached:{cache_path.name} ({STRING_API_URL})"
    else:
        if not clean_genes:
            raw = b"[]"
            source = "empty_gene_list"
        else:
            resp = requests.post(
                STRING_API_URL,
                data={
                    "identifiers": "\r".join(clean_genes),
                    "species": 9606,
                    "required_score": required_score,
                    "caller_identity": "agentic_atlas_universal_core",
                },
                timeout=timeout,
            )
            resp.raise_for_status()
            raw = resp.content
            cache_path.write_bytes(raw)
            source = STRING_API_URL

    rows = json.loads(raw.decode("utf-8"))
    if not isinstance(rows, list):
        rows = []

    edges: list[dict[str, Any]] = []
    seen_pairs: set[tuple[str, str]] = set()
    for r in rows:
        a = str(r.get("preferredName_A") or "").upper()
        b = str(r.get("preferredName_B") or "").upper()
        if not a or not b or a == b:
            continue
        pair = (min(a, b), max(a, b))
        if pair in seen_pairs:
            continue
        seen_pairs.add(pair)
        score = float(r.get("score") or 0.0)
        escore = float(r.get("escore") or 0.0)
        dscore = float(r.get("dscore") or 0.0)
        rel_kind = "string_physical_experimental" if escore > 0 else "string_functional_association"
        edges.append({
            "source_gene": pair[0],
            "target_gene": pair[1],
            "combined_score": round(score, 3),
            "experimental_score": round(escore, 3),
            "database_score": round(dscore, 3),
            "relation_kind": rel_kind,
            "source_db": STRING_VERSION_LABEL,
            "license": STRING_LICENSE,
            "url": f"https://string-db.org/network/9606.{pair[0]}",
        })

    edges.sort(key=lambda x: (-x["combined_score"], x["source_gene"], x["target_gene"]))
    checksum = {
        "name": cache_path.name,
        "source": source,
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "license": STRING_LICENSE,
    }
    return edges, checksum


def build_cytoscape_network(
    *,
    disease_name: str,
    mondo_id: str,
    top_candidates: list[dict[str, Any]],
    drugs: list[dict[str, Any]],
    string_edges: list[dict[str, Any]] | None = None,
    string_ev_map: dict[tuple[str, str], str] | None = None,
    max_genes: int = 25,
    max_drugs: int = 20,
    max_edges: int = 160,
) -> dict[str, Any]:
    """Build a bounded Cytoscape.js network payload + accessible edge table with explicit omission counts."""
    string_edges = string_edges or []
    string_ev_map = string_ev_map or {}

    shown_cands = top_candidates[:max_genes]
    shown_gene_set = {str(c["gene"]).upper() for c in shown_cands}
    omitted_genes = max(0, len(top_candidates) - len(shown_cands))

    nodes: list[dict[str, Any]] = [
        {
            "data": {
                "id": f"DISEASE:{mondo_id}",
                "label": disease_name,
                "kind": "disease",
                "detail": f"Index disease ({mondo_id})",
            }
        }
    ]
    for c in shown_cands:
        g = str(c["gene"]).upper()
        lfc = float(c.get("meta_log2fc", 0.0))
        nodes.append({
            "data": {
                "id": f"GENE:{g}",
                "label": g,
                "kind": "gene",
                "direction": "up" if lfc >= 0 else "down",
                "score": round(float(c.get("score", 0.0)), 3),
                "log2fc": round(lfc, 2),
                "ev": str(c.get("evidence_id") or ""),
            }
        })

    all_edges: list[dict[str, Any]] = []
    # 1. Internal atlas gene -> disease DE edges
    for c in shown_cands:
        g = str(c["gene"]).upper()
        lfc = float(c.get("meta_log2fc", 0.0))
        kind = "upregulated_in" if lfc >= 0 else "downregulated_in"
        all_edges.append({
            "id": f"de:{g}",
            "source": f"GENE:{g}",
            "target": f"DISEASE:{mondo_id}",
            "source_label": g,
            "target_label": disease_name,
            "kind": kind,
            "relation_class": "internal_atlas_expression",
            "measure": f"meta log2FC {lfc:+.2f}, padj {float(c.get('meta_padj', 1.0)):.2e}",
            "source_db": "Atlas expression_meta",
            "ev": str(c.get("evidence_id") or ""),
        })

    # 2. Internal atlas drug -> gene edges (for shown genes)
    drug_nodes_added: set[str] = set()
    relevant_drugs = [d for d in drugs if str(d.get("gene") or "").upper() in shown_gene_set]
    omitted_drugs = max(0, len(relevant_drugs) - max_drugs)
    for dr in relevant_drugs[:max_drugs]:
        g = str(dr["gene"]).upper()
        dname = str(dr["drug"])
        did = f"DRUG:{dname}"
        if did not in drug_nodes_added:
            drug_nodes_added.add(did)
            nodes.append({
                "data": {
                    "id": did,
                    "label": dname,
                    "kind": "drug",
                    "scope": str(dr.get("indication_scope") or "index_disease"),
                    "stage": str(dr.get("max_clinical_stage") or dr.get("stage") or ""),
                }
            })
        scope = str(dr.get("indication_scope") or "index_disease")
        all_edges.append({
            "id": f"drug:{dname}:{g}",
            "source": did,
            "target": f"GENE:{g}",
            "source_label": dname,
            "target_label": g,
            "kind": "drug_index_disease" if scope == "index_disease" else "drug_other_indication",
            "relation_class": "internal_atlas_drug_precedence",
            "measure": f"{dr.get('max_clinical_stage') or dr.get('stage') or 'CLINICAL'} ({scope.replace('_', ' ')})",
            "source_db": "Open Targets Platform",
            "ev": str(dr.get("evidence_id") or ""),
        })

    # 3. External STRING edges connecting shown genes
    string_kept = 0
    for se in string_edges:
        a, b = se["source_gene"], se["target_gene"]
        if a not in shown_gene_set or b not in shown_gene_set:
            continue
        pair = (min(a, b), max(a, b))
        ev = string_ev_map.get(pair, "")
        kind = se["relation_kind"]
        all_edges.append({
            "id": f"str:{a}:{b}",
            "source": f"GENE:{a}",
            "target": f"GENE:{b}",
            "source_label": a,
            "target_label": b,
            "kind": kind,
            "relation_class": "external_string_network",
            "measure": f"STRING score {se['combined_score']:.3f} (exp={se['experimental_score']:.3f}, db={se['database_score']:.3f})",
            "source_db": se.get("source_db", STRING_VERSION_LABEL),
            "ev": ev,
            "url": se.get("url", ""),
        })
        string_kept += 1

    omitted_edges = max(0, len(all_edges) - max_edges)
    shown_edges = all_edges[:max_edges]
    cy_edges = [{"data": e} for e in shown_edges]

    has_string = string_kept > 0
    return {
        "network_mode": "string_plus_atlas" if has_string else "atlas_internal_only",
        "string_available": has_string,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "limits": {
            "max_genes": max_genes,
            "max_drugs": max_drugs,
            "max_edges": max_edges,
            "omitted_genes": omitted_genes,
            "omitted_drugs": omitted_drugs,
            "omitted_edges": omitted_edges,
        },
        "counts": {
            "nodes": len(nodes),
            "edges": len(shown_edges),
            "string_edges": sum(1 for e in shown_edges if e["relation_class"] == "external_string_network"),
            "physical_edges": sum(1 for e in shown_edges if e["kind"] == "string_physical_experimental"),
            "functional_edges": sum(1 for e in shown_edges if e["kind"] == "string_functional_association"),
            "internal_edges": sum(1 for e in shown_edges if e["relation_class"] != "external_string_network"),
        },
        "caveat": (
            "Network edges represent statistical expression links, clinical drug records, or STRING protein associations "
            "(physical or functional). Associations do NOT prove causal biological regulation in this disease."
        ),
        "cytoscape": {"nodes": nodes, "edges": cy_edges},
        "edges_table": shown_edges,
    }
