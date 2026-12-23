"""Free public biomedical dataset discovery (Open Targets GraphQL + NCBI GEO E-utilities; zero paid LLM APIs)."""
from __future__ import annotations

from typing import Any

import requests

OT_GRAPHQL = "https://api.platform.opentargets.org/api/v4/graphql"
NCBI_ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"


def resolve_open_targets_disease(
    disease_name: str,
    mondo_id: str | None = None,
    *,
    timeout: int = 20,
) -> dict[str, Any]:
    """Resolve disease ontology ID, target count, and sample known drugs from Open Targets GraphQL."""
    if mondo_id:
        ot_id = mondo_id.replace(":", "_")
        q = """
        query($id: String!) {
          disease(efoId: $id) {
            id
            name
            description
            associatedTargets(page: {index: 0, size: 5}) {
              count
              rows { target { approvedSymbol } score }
            }
            drugAndClinicalCandidates {
              count
              rows {
                maxClinicalStage
                drug {
                  name
                  maximumClinicalStage
                  mechanismsOfAction { rows { targets { approvedSymbol } } }
                }
              }
            }
          }
        }
        """
        resp = requests.post(OT_GRAPHQL, json={"query": q, "variables": {"id": ot_id}}, timeout=timeout)
        resp.raise_for_status()
        d = (resp.json().get("data") or {}).get("disease")
        if d:
            return _format_ot_disease(d)

    q_search = """
    query($q: String!) {
      search(queryString: $q, entityNames: ["disease"], page: {index: 0, size: 3}) {
        hits { id name description }
      }
    }
    """
    resp = requests.post(OT_GRAPHQL, json={"query": q_search, "variables": {"q": disease_name}}, timeout=timeout)
    resp.raise_for_status()
    hits = ((resp.json().get("data") or {}).get("search") or {}).get("hits") or []
    if not hits:
        return {"found": False, "query": disease_name}
    top_id = hits[0]["id"]
    return resolve_open_targets_disease(disease_name, mondo_id=top_id, timeout=timeout)


def _format_ot_disease(d: dict[str, Any]) -> dict[str, Any]:
    assoc = d.get("associatedTargets") or {}
    drugs = d.get("drugAndClinicalCandidates") or d.get("knownDrugs") or {}
    sample_drugs: list[dict[str, Any]] = []
    for r in (drugs.get("rows") or [])[:5]:
        dr = r.get("drug") or {}
        stage = r.get("maxClinicalStage") or dr.get("maximumClinicalStage") or dr.get("maximumClinicalTrialPhase")
        genes = [
            t.get("approvedSymbol")
            for moa in ((dr.get("mechanismsOfAction") or {}).get("rows") or [])
            for t in (moa.get("targets") or [])
            if t.get("approvedSymbol")
        ]
        if not genes and (r.get("target") or {}).get("approvedSymbol"):
            genes = [r["target"]["approvedSymbol"]]
        sample_drugs.append({"drug": dr.get("name"), "stage": stage, "genes": genes[:3]})
    return {
        "found": True,
        "open_targets_id": d["id"],
        "mondo_id": d["id"].replace("_", ":"),
        "name": d.get("name"),
        "description": (d.get("description") or "")[:300],
        "associated_targets_count": assoc.get("count", 0),
        "top_targets": [
            {"gene": r["target"]["approvedSymbol"], "score": round(float(r["score"]), 4)}
            for r in (assoc.get("rows") or [])
            if r.get("target")
        ],
        "known_drugs_count": drugs.get("count", 0),
        "sample_drugs": sample_drugs,
    }


def search_geo_cohorts(
    disease_name: str,
    *,
    max_cohorts: int = 8,
    timeout: int = 20,
) -> list[dict[str, Any]]:
    """Query NCBI GEO (E-utilities) for candidate human expression Series (`GSE...`) datasets."""
    term = f'"{disease_name}"[Title] AND "Homo sapiens"[Organism] AND gse[Entry Type]'
    r1 = requests.get(
        NCBI_ESEARCH,
        params={"db": "gds", "term": term, "retmode": "json", "retmax": max(max_cohorts * 2, 16), "sort": "relevance"},
        timeout=timeout,
    )
    r1.raise_for_status()
    ids = (r1.json().get("esearchresult") or {}).get("idlist") or []
    if not ids:
        return []

    r2 = requests.get(
        NCBI_ESUMMARY,
        params={"db": "gds", "id": ",".join(ids), "retmode": "json"},
        timeout=timeout,
    )
    r2.raise_for_status()
    result = r2.json().get("result") or {}

    cohorts: list[dict[str, Any]] = []
    for uid in ids:
        item = result.get(uid)
        if not isinstance(item, dict):
            continue
        acc = str(item.get("accession") or "")
        if not acc.startswith("GSE"):
            continue
        n_samples = int(item.get("n_samples") or 0)
        if n_samples < 10:
            continue
        cohorts.append({
            "gse_id": acc,
            "title": str(item.get("title") or ""),
            "n_samples": n_samples,
            "platform": f"GPL{item['gpl']}" if item.get("gpl") else "",
            "gdstype": str(item.get("gdstype") or ""),
            "pubmed_ids": item.get("pubmedids") or [],
            "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}",
        })
        if len(cohorts) >= max_cohorts:
            break
    return cohorts


def discover_disease_datasets(
    disease_name: str,
    mondo_id: str | None = None,
    *,
    max_cohorts: int = 8,
    timeout: int = 20,
) -> dict[str, Any]:
    """Discover Open Targets ontology/targets and candidate human GEO cohorts for conversational config drafting."""
    out: dict[str, Any] = {"disease_query": disease_name, "open_targets": None, "geo_cohorts": [], "errors": []}
    try:
        out["open_targets"] = resolve_open_targets_disease(disease_name, mondo_id=mondo_id, timeout=timeout)
    except Exception as exc:
        out["errors"].append(f"Open Targets lookup failed: {exc}")
    try:
        out["geo_cohorts"] = search_geo_cohorts(disease_name, max_cohorts=max_cohorts, timeout=timeout)
    except Exception as exc:
        out["errors"].append(f"NCBI GEO lookup failed: {exc}")
    return out
