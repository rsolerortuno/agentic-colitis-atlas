"""Open Targets v4 target-level tractability (SM/AB/PROTAC), public safety (gnomAD LOEUF + liabilities),
and disease-split clinical drug precedence (Index Disease vs Other-Indication Repurposing vs Broad/Ambiguous).

Never treats missing safety records as proven safety, never equates LOEUF constraint with clinical
toxicity, and explicitly flags circularity whenever drug/ligand history enters a ranking profile.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

import requests

from .discover import OT_GRAPHQL

MAX_TARGETS_PER_BROAD_DRUG = 5
LOEUF_STRONG_THRESHOLD = 0.35

_TARGET_BATCH_QUERY = """
query($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id
    approvedSymbol
    tractability {
      label
      modality
      value
    }
    geneticConstraint {
      constraintType
      score
      oe
      oeUpper
    }
    safetyLiabilities {
      event
      eventId
      datasource
      literature
      effects { direction dosing }
      biosamples { tissueLabel cellLabel }
    }
    drugAndClinicalCandidates {
      count
      rows {
        maxClinicalStage
        diseases {
          disease { id name }
        }
        drug {
          id
          name
          maximumClinicalStage
          isApproved
          mechanismsOfAction {
            rows {
              actionType
              targets { approvedSymbol }
            }
          }
        }
      }
    }
  }
}
"""

_STAGE_ORDER = [
    "APPROVAL",
    "PHASE_4",
    "PHASE_3",
    "PHASE_2_3",
    "PHASE_2",
    "PHASE_1_2",
    "PHASE_1",
    "EARLY_PHASE_1",
    "PRECLINICAL",
    "UNKNOWN",
]
_STAGE_RANK = {s: i for i, s in enumerate(_STAGE_ORDER)}

_SM_CLINICAL = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}
_SM_PREDICTED_NO_LIGAND = {"High-Quality Pocket", "Med-Quality Pocket", "Druggable Family"}
_SM_LIGAND_HISTORY = {"High-Quality Ligand", "Structure with Ligand"}
_AB_CLINICAL = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}
_AB_PREDICTED = {"UniProt loc high conf", "UniProt loc med conf", "GO CC high conf", "UniProt SigP or TMHMM"}
_PR_CLINICAL = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}
_PR_PREDICTED = {"Literature", "UniProt Ubiquitination", "Database Ubiquitination", "Half-life Data", "Small Molecule Binder"}


def _norm_stage(raw: Any) -> str:
    if raw is None or raw == "":
        return "UNKNOWN"
    if isinstance(raw, (int, float)):
        return f"PHASE_{int(raw)}" if int(raw) > 0 else "PRECLINICAL"
    s = str(raw).strip().upper().replace(" ", "_").replace("-", "_")
    if s in _STAGE_RANK:
        return s
    if "APPROV" in s:
        return "APPROVAL"
    if "4" in s:
        return "PHASE_4"
    if "3" in s:
        return "PHASE_3"
    if "2" in s:
        return "PHASE_2"
    if "1" in s:
        return "PHASE_1"
    return "UNKNOWN"


def _stage_rank(stage: str) -> int:
    return _STAGE_RANK.get(stage, len(_STAGE_ORDER))


def fetch_ot_target_details(
    ensembl_ids: list[str],
    cache_dir: Path,
    *,
    batch_size: int = 25,
    timeout: int = 45,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Fetch and cache Open Targets GraphQL target-level tractability, safety, constraint, and all-disease drugs."""
    ids = sorted({e.strip() for e in ensembl_ids if e and e.strip().startswith("ENSG")})
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / "opentargets_target_details.json"

    cached: dict[str, dict[str, Any]] = {}
    if cache_path.exists():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            cached = {}

    missing = [e for e in ids if e not in cached]
    for i in range(0, len(missing), batch_size):
        batch = missing[i : i + batch_size]
        resp = requests.post(
            OT_GRAPHQL,
            json={"query": _TARGET_BATCH_QUERY, "variables": {"ids": batch}},
            timeout=timeout,
        )
        resp.raise_for_status()
        body = resp.json()
        for t in (body.get("data") or {}).get("targets") or []:
            tid = t.get("id")
            if tid:
                cached[tid] = t
        # Mark absent Ensembl IDs explicitly so we don't re-query forever
        for e in batch:
            cached.setdefault(e, {"id": e, "approvedSymbol": "", "_not_found": True})

    raw_bytes = json.dumps(cached, sort_keys=True, ensure_ascii=True).encode("utf-8")
    if missing or not cache_path.exists():
        cache_path.write_bytes(raw_bytes)

    sub = {e: cached[e] for e in ids if e in cached and not cached[e].get("_not_found")}
    checksum = {
        "name": cache_path.name,
        "source": f"{OT_GRAPHQL} (targets batch, n={len(sub)})",
        "bytes": len(raw_bytes),
        "sha256": hashlib.sha256(raw_bytes).hexdigest(),
    }
    return sub, checksum


def parse_target_profile(
    raw_target: dict[str, Any],
    *,
    index_disease_id: str,
    index_disease_name: str,
) -> dict[str, Any]:
    """Parse one Open Targets target record into tractability (SM/AB/PROTAC), safety, and split drug precedence."""
    sym = str(raw_target.get("approvedSymbol") or "").upper()
    ens = str(raw_target.get("id") or "")
    idx_id_norm = index_disease_id.replace(":", "_").upper()
    idx_name_re = re.compile(re.escape(index_disease_name.strip()), re.I) if index_disease_name.strip() else None

    # 1. Tractability breakdown (strictly separating predicted vs ligand history vs clinical)
    tr_rows = raw_target.get("tractability") or []
    by_mod: dict[str, list[str]] = {"SM": [], "AB": [], "PR": []}
    for row in tr_rows:
        if row.get("value"):
            mod = str(row.get("modality") or "").upper()
            lbl = str(row.get("label") or "")
            if mod in by_mod and lbl:
                by_mod[mod].append(lbl)

    sm_set, ab_set, pr_set = set(by_mod["SM"]), set(by_mod["AB"]), set(by_mod["PR"])
    tractability = {
        "small_molecule": {
            "clinical_precedence": sorted(sm_set & _SM_CLINICAL),
            "ligand_history": sorted(sm_set & _SM_LIGAND_HISTORY),
            "predicted_structural": sorted(sm_set & _SM_PREDICTED_NO_LIGAND),
            "status": (
                "clinical" if (sm_set & _SM_CLINICAL)
                else "predicted_with_ligand" if (sm_set & _SM_LIGAND_HISTORY)
                else "predicted_structural" if (sm_set & _SM_PREDICTED_NO_LIGAND)
                else "not_reported"
            ),
        },
        "antibody": {
            "clinical_precedence": sorted(ab_set & _AB_CLINICAL),
            "predicted": sorted(ab_set & _AB_PREDICTED),
            "status": (
                "clinical" if (ab_set & _AB_CLINICAL)
                else "predicted" if (ab_set & _AB_PREDICTED)
                else "not_reported"
            ),
        },
        "protac": {
            "clinical_precedence": sorted(pr_set & _PR_CLINICAL),
            "predicted": sorted(pr_set & _PR_PREDICTED),
            "status": (
                "clinical" if (pr_set & _PR_CLINICAL)
                else "predicted" if (pr_set & _PR_PREDICTED)
                else "not_reported"
            ),
        },
        "has_any_clinical_precedence": bool((sm_set & _SM_CLINICAL) or (ab_set & _AB_CLINICAL) or (pr_set & _PR_CLINICAL)),
        "has_predicted_without_ligand_history": bool((sm_set & _SM_PREDICTED_NO_LIGAND) or (ab_set & _AB_PREDICTED) or (pr_set & _PR_PREDICTED)),
        "has_ligand_history": bool(sm_set & _SM_LIGAND_HISTORY),
        "source": "Open Targets Platform GraphQL v4 (tractability)",
    }

    # 2. Safety & gnomAD LOEUF constraint (never equates missing with proven safe)
    loeuf = None
    pli = None
    for gc in (raw_target.get("geneticConstraint") or []):
        if str(gc.get("constraintType") or "").lower() == "lof":
            if gc.get("oeUpper") is not None:
                loeuf = round(float(gc["oeUpper"]), 4)
            if gc.get("score") is not None:
                pli = round(float(gc["score"]), 4)
            break

    liabilities_raw = raw_target.get("safetyLiabilities") or []
    events = sorted({str(x.get("event") or "").strip() for x in liabilities_raw if x.get("event")})
    safety = {
        "gnomad_loeuf": loeuf,
        "gnomad_pli": pli,
        "strongly_constrained": (loeuf < LOEUF_STRONG_THRESHOLD) if loeuf is not None else None,
        "safety_liabilities_count": len(events),
        "safety_events": events[:10],
        "source": "Open Targets Platform GraphQL v4 (gnomAD constraint + safetyLiabilities)",
        "caveat": (
            "Absence of recorded safety events does not demonstrate clinical safety; gnomAD LOEUF reflects "
            "human germline loss-of-function constraint, not direct drug toxicity."
        ),
    }

    # 3. Drug precedence split: index_disease vs other_indications vs ambiguous_or_broad
    dc = raw_target.get("drugAndClinicalCandidates") or raw_target.get("knownDrugs") or {}
    rows = dc.get("rows") or []
    index_drugs: dict[str, dict[str, Any]] = {}
    other_drugs: dict[str, dict[str, Any]] = {}
    broad_or_ambig: dict[str, dict[str, Any]] = {}

    for row in rows:
        dr = row.get("drug") or {}
        dname = str(dr.get("name") or "").strip()
        did = str(dr.get("id") or "")
        if not dname:
            continue
        stage = _norm_stage(row.get("maxClinicalStage") or dr.get("maximumClinicalStage") or row.get("phase"))
        moa_rows = (dr.get("mechanismsOfAction") or {}).get("rows") or []
        all_targets = sorted({
            str(t.get("approvedSymbol") or "").upper()
            for m in moa_rows
            for t in (m.get("targets") or [])
            if t.get("approvedSymbol")
        })
        actions = sorted({str(m.get("actionType") or "") for m in moa_rows if m.get("actionType")})
        is_broad = len(all_targets) > MAX_TARGETS_PER_BROAD_DRUG

        dis_entries = []
        for de in (row.get("diseases") or []):
            dz = de.get("disease") or {}
            if dz.get("id") or dz.get("name"):
                dis_entries.append((str(dz.get("id") or "").upper(), str(dz.get("name") or "")))
        if not dis_entries and isinstance(row.get("disease"), dict):
            dz = row["disease"]
            dis_entries.append((str(dz.get("id") or "").upper(), str(dz.get("name") or "")))

        rec = {
            "drug_id": did,
            "drug": dname,
            "stage": stage,
            "actions": actions,
            "n_targets": len(all_targets) if all_targets else None,
            "indications": sorted({nm for _, nm in dis_entries if nm})[:4],
        }

        if is_broad or not dis_entries:
            bucket = broad_or_ambig
            rec["classification_reason"] = (
                f"broad_multi_target ({len(all_targets)} targets > {MAX_TARGETS_PER_BROAD_DRUG})"
                if is_broad else "missing_indication_metadata"
            )
        else:
            is_idx = any(
                (did_d.replace(":", "_") == idx_id_norm) or bool(idx_name_re and idx_name_re.search(dnm))
                for did_d, dnm in dis_entries
            )
            bucket = index_drugs if is_idx else other_drugs

        prev = bucket.get(dname.upper())
        if prev is None or _stage_rank(stage) < _stage_rank(prev["stage"]):
            bucket[dname.upper()] = rec

    idx_list = sorted(index_drugs.values(), key=lambda x: (_stage_rank(x["stage"]), x["drug"]))
    # Exclude drugs already in index_disease from other_indications for clean separation
    idx_names = {x["drug"].upper() for x in idx_list}
    oth_list = sorted(
        [x for k, x in other_drugs.items() if k not in idx_names],
        key=lambda x: (_stage_rank(x["stage"]), x["drug"]),
    )
    amb_list = sorted(broad_or_ambig.values(), key=lambda x: (_stage_rank(x["stage"]), x["drug"]))

    if idx_list:
        drug_category = "index_disease"
    elif oth_list:
        drug_category = "other_indications"
    elif amb_list:
        drug_category = "ambiguous_or_broad"
    else:
        drug_category = "no_clinical_drug_recorded"

    return {
        "gene": sym,
        "ensembl_id": ens,
        "tractability": tractability,
        "safety": safety,
        "drugs": {
            "category": drug_category,
            "index_disease": idx_list[:8],
            "other_indications": oth_list[:8],
            "ambiguous_or_broad": amb_list[:6],
            "repurposing_caveat": (
                "Other-indication clinical records provide documentary tractability/safety context only; "
                "they do not demonstrate efficacy or support clinical treatment in the index disease."
            ),
        },
    }
