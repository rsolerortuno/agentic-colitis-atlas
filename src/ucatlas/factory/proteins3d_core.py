"""Shared UniProt + AlphaFold DB 3D structure fetcher and offline 3Dmol.js packager.

Resolves strictly canonical human UniProt accessions (never silently substituting alternate isoforms),
computes mean pLDDT from PDB CA B-factors, compresses coordinates via gzip+base64 for zero-CDN
offline viewing, and supplies a complete textual fallback table when WebGL or coordinates are absent.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import requests

from ..protein_viewer import gzip_b64

ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction"
ALPHAFOLD_LICENSE = "CC BY 4.0 (AlphaFold Protein Structure Database, EMBL-EBI / Google DeepMind)"


def _parse_pdb_atoms_and_plddt(pdb_text: str) -> tuple[str, str, int, float | None]:
    """Extract ATOM lines, single chain ID, residue count, and mean CA pLDDT from an AlphaFold PDB."""
    atoms = [line for line in pdb_text.splitlines() if line.startswith("ATOM  ")]
    if not atoms:
        raise ValueError("PDB contains zero ATOM records")
    chains = sorted({line[21:22].strip() or "A" for line in atoms})
    chain = chains[0]
    ca_plddt: list[float] = []
    res_ids: set[int] = set()
    for line in atoms:
        try:
            res_ids.add(int(line[22:26]))
            if line[12:16].strip() == "CA":
                ca_plddt.append(float(line[60:66]))
        except ValueError:
            continue
    mean_plddt = round(sum(ca_plddt) / len(ca_plddt), 2) if ca_plddt else None
    return "\n".join(atoms) + "\nEND\n", chain, len(res_ids), mean_plddt


def fetch_alphafold_structures(
    uniprot_entries: list[dict[str, Any]],
    cache_dir: Path,
    *,
    max_models: int = 8,
    timeout: int = 35,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Fetch and cache AlphaFold DB canonical monomer PDBs for top protein-coding candidates."""
    af_dir = cache_dir / "alphafold"
    af_dir.mkdir(parents=True, exist_ok=True)

    proteins: list[dict[str, Any]] = []
    unavailable: list[dict[str, str]] = []
    checksums: list[dict[str, Any]] = []

    for idx, entry in enumerate(uniprot_entries):
        gene = str(entry.get("gene") or "").upper()
        acc = str(entry.get("accession") or "").strip()
        pname = str(entry.get("protein_name") or "")
        if not acc:
            unavailable.append({"gene": gene, "accession": "", "reason": "no_uniprot_accession"})
            continue
        if "-" in acc:
            unavailable.append({
                "gene": gene,
                "accession": acc,
                "reason": "non_canonical_isoform_not_substituted",
            })
            continue
        if len(proteins) >= max_models:
            unavailable.append({
                "gene": gene,
                "accession": acc,
                "reason": f"omitted_by_display_cap (max_models={max_models}; UniProt table retains full link)",
            })
            continue

        meta_path = af_dir / f"{acc}_meta.json"
        pdb_path = af_dir / f"{acc}.pdb"

        try:
            if meta_path.exists():
                meta_raw = meta_path.read_bytes()
            else:
                r = requests.get(f"{ALPHAFOLD_API}/{acc}", timeout=timeout)
                if r.status_code == 404:
                    unavailable.append({"gene": gene, "accession": acc, "reason": "not_in_alphafold_db"})
                    continue
                r.raise_for_status()
                meta_raw = r.content
                meta_path.write_bytes(meta_raw)

            meta_list = json.loads(meta_raw.decode("utf-8"))
            if not isinstance(meta_list, list) or not meta_list:
                unavailable.append({"gene": gene, "accession": acc, "reason": "empty_alphafold_prediction"})
                continue
            # Strictly select canonical F1 monomer matching the exact UniProt accession
            rec = next(
                (m for m in meta_list if str(m.get("uniprotAccession") or "").upper() == acc.upper()),
                None,
            )
            if rec is None:
                unavailable.append({"gene": gene, "accession": acc, "reason": "accession_mismatch_not_substituted"})
                continue

            pdb_url = str(rec.get("pdbUrl") or "")
            if not pdb_url:
                unavailable.append({"gene": gene, "accession": acc, "reason": "no_pdb_url_in_alphafold_record"})
                continue

            if pdb_path.exists():
                pdb_raw = pdb_path.read_bytes()
                pdb_src = f"cached:{pdb_path.name} ({pdb_url})"
            else:
                r_pdb = requests.get(pdb_url, timeout=timeout)
                r_pdb.raise_for_status()
                pdb_raw = r_pdb.content
                pdb_path.write_bytes(pdb_raw)
                pdb_src = pdb_url

            pdb_clean, chain, n_res, mean_plddt = _parse_pdb_atoms_and_plddt(pdb_raw.decode("utf-8", errors="replace"))
            sha = hashlib.sha256(pdb_raw).hexdigest()
            checksums.append({
                "name": f"alphafold/{pdb_path.name}",
                "source": pdb_src,
                "bytes": len(pdb_raw),
                "sha256": sha,
                "license": ALPHAFOLD_LICENSE,
            })
            proteins.append({
                "gene": gene,
                "accession": acc,
                "protein_name": pname,
                "species": str(rec.get("organismScientificName") or "Homo sapiens"),
                "isoform": "canonical (F1)",
                "chain": chain,
                "residue_count": n_res,
                "sequence_start": rec.get("uniprotStart", 1),
                "sequence_end": rec.get("uniprotEnd", n_res),
                "mean_plddt": mean_plddt,
                "model": str(rec.get("entryId") or f"AF-{acc}-F1"),
                "version": str(rec.get("latestVersion") or "4"),
                "source_url": f"https://alphafold.ebi.ac.uk/entry/{acc}",
                "uniprot_url": f"https://www.uniprot.org/uniprotkb/{acc}",
                "model_url": pdb_url,
                "sha256": sha,
                "license": ALPHAFOLD_LICENSE,
                "experimental": False,
                "evidence_type": "Predicted monomer structure (AlphaFold DB); computational model, not experimental validation",
                "pockets": [],
                "pdb": pdb_clean,
            })
        except Exception as exc:
            unavailable.append({"gene": gene, "accession": acc, "reason": f"fetch_error: {exc}"})

    return package_proteins_payload(proteins=proteins, unavailable=unavailable), checksums


def package_proteins_payload(
    *,
    proteins: list[dict[str, Any]],
    unavailable: list[dict[str, str]] | None = None,
) -> dict[str, Any]:
    """Package validated 3D structures into an offline gzip+b64 blob + lightweight textual summary table."""
    unavailable = unavailable or []
    summary_rows = [
        {
            "gene": p["gene"],
            "accession": p["accession"],
            "protein_name": p.get("protein_name", ""),
            "species": p.get("species", "Homo sapiens"),
            "isoform": p.get("isoform", "canonical"),
            "residue_count": p.get("residue_count", 0),
            "mean_plddt": p.get("mean_plddt"),
            "model": p.get("model", ""),
            "version": p.get("version", ""),
            "experimental": bool(p.get("experimental", False)),
            "evidence_type": p.get("evidence_type", "Predicted monomer"),
            "source_url": p.get("source_url", ""),
            "uniprot_url": p.get("uniprot_url", ""),
            "sha256": p.get("sha256", ""),
            "license": p.get("license", ALPHAFOLD_LICENSE),
            "evidence_id": p.get("evidence_id", ""),
        }
        for p in proteins
    ]
    blob_json = json.dumps({"proteins": proteins}, separators=(",", ":"), ensure_ascii=True)
    packed_b64 = gzip_b64(blob_json) if proteins else ""
    return {
        "available_count": len(proteins),
        "unavailable_count": len(unavailable),
        "summary_rows": summary_rows,
        "unavailable": unavailable,
        "packed_b64": packed_b64,
        "packed_bytes": len(packed_b64),
        "license": ALPHAFOLD_LICENSE,
        "caveat": (
            "AlphaFold DB entries are predicted computational monomer models (pLDDT measures local coordinate "
            "confidence, not ligand binding, clinical efficacy, or safety). Experimental structures are labeled separately."
        ),
    }
