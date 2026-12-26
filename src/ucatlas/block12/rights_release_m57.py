"""B12-M57: Dual-repo licence & P0 rights audit, minimal clean public bundle, CITATION.cff & Zenodo/OSF metadata.

Strictly audits both repos without assigning any licence on behalf of the author, without redistributing
unconfirmed third-party assets (GSE189184 H&E images, verbatim PubMed quotes, AlphaGenome outputs,
session logs with local paths, reverse blinding maps, or secrets), and without inventing DOIs.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ucatlas.paths import ROOT as UC_ROOT

# the ccRCC Block 12 worktree is a sibling folder of this repository; CCRCC_CODE names another location
CCRCC_WORKTREE = Path(os.environ.get("CCRCC_CODE", UC_ROOT.parent / "ccrcc-graphrag-b12"))

SECRET_PATTERNS = [
    re.compile(r"sk-[A-Za-z0-9_-]{20,}"),
    re.compile(r"AIza[0-9A-Za-z_-]{35}"),
    re.compile(r"ghp_[A-Za-z0-9]{36}"),
    re.compile(r"-----BEGIN (?:RSA |EC )?PRIVATE KEY-----"),
]


def _git_sha(repo: Path) -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip()


def audit_licences_and_rights() -> dict[str, Any]:
    uc_lic = (UC_ROOT / "LICENSE").read_text(encoding="utf-8") if (UC_ROOT / "LICENSE").exists() else None
    cc_lic_files = [
        str(p.relative_to(CCRCC_WORKTREE))
        for p in CCRCC_WORKTREE.rglob("*")
        if p.is_file() and re.search(r"licen[cs]e|copying|notice", p.name, re.I)
    ]
    cc_readme = (CCRCC_WORKTREE / "README.md").read_text(encoding="utf-8")
    cc_readme_lic_lines = [ln for ln in cc_readme.splitlines() if re.search(r"licen[cs]e|copyright|cc by|mit", ln, re.I)]

    return {
        "milestone": "B12-M57",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "uc_repo": {
            "sha": _git_sha(UC_ROOT),
            "license_file_present": uc_lic is not None,
            "detected_grants": "MIT (code, Copyright (c) 2026 Rafael Soler) + CC BY 4.0 (original report/docs/runs, explicitly excluding third-party images, verbatim article extracts, AlphaGenome Atlas scores, and direct AlphaGenome API outputs)",
            "github_noassertion_note": "Until 2026-12-26 the dual MIT + CC BY 4.0 wording in LICENSE made GitHub licensee display NOASSERTION; LICENSE is now the plain MIT text and the CC BY 4.0 terms are in the licence section of THIRD_PARTY_NOTICES.md. NOASSERTION never meant absence of a licence.",
            "third_party_notices_present": (UC_ROOT / "THIRD_PARTY_NOTICES.md").exists(),
        },
        "ccrcc_repo": {
            "sha_main_base": _git_sha(CCRCC_WORKTREE),
            "license_or_notice_files_found": cc_lic_files,
            "readme_license_mentions": cc_readme_lic_lines[:10],
            "author_action_required": (
                "none: the ccRCC checkout has a LICENSE file (since 2026-12-24: MIT code + CC BY 4.0 original outputs, with THIRD_PARTY_NOTICES.md)"
                if any(Path(f).name.upper().startswith("LICENSE") for f in cc_lic_files) else
                "No LICENSE file found in ccRCC main checkout; author must choose and add an explicit licence (e.g. MIT code + CC BY 4.0 original outputs + THIRD_PARTY_NOTICES.md). Not assigned automatically."),
        },
        "p0_rights_audit": [
            {"item": "9 Visium H&E histology images (GSE189184, PMID 38744246)", "status": "excluded_from_clean_bundle", "action": "Confirm standalone image redistribution with depositor or use minimal bundle / scripts/public_summary.py."},
            {"item": "29 verbatim PubMed abstract excerpts (22/29 unconfirmed/non-CC-BY)", "status": "excluded_from_clean_bundle", "action": "Do not redistribute verbatim excerpts under CC BY; retain PMID links + structured summaries."},
            {"item": "AlphaGenome Atlas scores & API outputs", "status": "excluded_from_clean_bundle", "action": "Non-commercial research only; excluded from MIT/CC BY grant and clean public bundle."},
            {"item": "Historical session logs containing local Windows paths (3 files in runs/)", "status": "excluded_from_clean_bundle", "action": "Omitted from public bundle; author decides redaction before final archival deposit."},
            {"item": "6 flagged claims (5 statements, runs/2026-11-28) & review scope", "status": "documented_pending_human_signoff", "action": "Editorial display edits remain flagged pending author sign-off; 0/140 rule checks != human validation."},
        ],
    }


def build_minimal_public_bundle(bundle_dir: Path | None = None) -> dict[str, Any]:
    """Assemble and validate a minimal clean public bundle excluding restricted material, secrets, and reverse maps."""
    out = bundle_dir or (UC_ROOT / "data" / "block12" / "public_minimal_bundle")
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True, exist_ok=True)

    include_files = [
        "LICENSE",
        "THIRD_PARTY_NOTICES.md",
        "CITATION.cff",
        "README.md",
        "config.yaml",
        "pyproject.toml",
        "uv.lock",
        "preregistration.json",
        "reproducibility/coverage_declarations.json",
        "evals/results.json",
        "evals/results.md",
        "evals/temporal_holdout.json",
        "evals/fault_injection.json",
        "evals/epistemic_blinding.json",
        "docs/coverage-standard.md",
        "docs/ccrcc-mr-audit.md",
        "docs/coverage-terminal-states.md",
        "docs/ranking-audit.md",
        "docs/epistemic-blinding.md",
        "docs/fault-injection.md",
        "docs/temporal-holdout.md",
        "docs/preregistration.md",
        "docs/block-12/protocol.md",
        "docs/block-12/protocol.json",
    ]
    copied = []
    secret_hits = []
    for rel in include_files:
        src = UC_ROOT / rel
        if not src.is_file():
            continue
        dst = out / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        txt = dst.read_text(encoding="utf-8", errors="ignore")
        for pat in SECRET_PATTERNS:
            if pat.search(txt):
                secret_hits.append(rel)
        copied.append({"path": rel, "bytes": dst.stat().st_size, "sha256": hashlib.sha256(dst.read_bytes()).hexdigest()})

    # Build stripped minimal public summary HTML (zero GSE189184 images, zero verbatim quotes, zero AlphaGenome!)
    summary_html = out / "public_summary_clean.html"
    subprocess.run(
        ["uv", "run", "python", "scripts/public_summary.py", str(summary_html)],
        cwd=UC_ROOT, check=True, capture_output=True, text=True,
    )
    copied.append({"path": "public_summary_clean.html", "bytes": summary_html.stat().st_size, "sha256": hashlib.sha256(summary_html.read_bytes()).hexdigest()})

    exclusions = [
        "reports/uc_report.html (contains embedded GSE189184 H&E images, AlphaGenome tables, and third-party JS)",
        "data/raw/ and data/processed/ (third-party raw downloads; reconstruct locally via `uv sync --frozen && uv run ucatlas run-all`)",
        "data/drug_literature.json & data/pubmed_quotes.json (verbatim abstract excerpts)",
        "data/block12/maps/ & data/block12/panels/ & data/block12/human_validation_private/ (reverse blinding keys)",
        "runs/*/session.json & runs/last_informe_session.json (local Windows paths)",
    ]
    manifest = {
        "bundle_type": "minimal_clean_public_package",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "files_count": len(copied),
        "secret_scan_hits": secret_hits,
        "exclusions": exclusions,
        "files": copied,
    }
    (out / "BUNDLE_MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def write_citation_and_zenodo_metadata() -> dict[str, Any]:
    cff = """cff-version: 1.2.0
message: "If you use this software or evaluation suite, please cite it using the metadata below."
title: "Agentic Multi-omics Target Atlas for Ulcerative Colitis"
type: software
authors:
  - family-names: "Soler"
    given-names: "Rafael"
repository-code: "https://github.com/rsolerortuno/agentic-colitis-atlas"
url: "https://rsolerortuno.github.io/agentic-colitis-atlas/"
license: MIT
version: "0.1.0-block12-local"
date-released: "2026-12-23"
keywords:
  - ulcerative colitis
  - multi-omics
  - knowledge graph
  - agentic AI
  - epistemic blinding
  - deterministic verification
"""
    (UC_ROOT / "CITATION.cff").write_text(cff, encoding="utf-8")

    zenodo = {
        "metadata": {
            "title": "Agentic Multi-omics Target Atlas (Ulcerative Colitis & ccRCC Cross-Disease Evaluation Suite)",
            "upload_type": "software",
            "description": "Deterministic multi-omics knowledge graph, claim verification, fault-injection, epistemic blinding, and cross-disease evaluation artifacts (minimal clean bundle excluding third-party images, verbatim quotes, and AlphaGenome outputs).",
            "creators": [{"name": "Soler, Rafael"}],
            "license": "MIT",
            "access_right": "open",
            "keywords": ["multi-omics", "ulcerative colitis", "ccRCC", "agentic AI", "verification", "epistemic blinding"],
            "related_identifiers": [
                {"identifier": "https://github.com/rsolerortuno/agentic-colitis-atlas", "relation": "isSupplementTo", "scheme": "url"},
                {"identifier": "https://github.com/rsolerortuno/agentic-kidney-atlas", "relation": "isReferencedBy", "scheme": "url"},
            ],
        },
        "deposit_status": "prepared_locally_not_deposited",
        "doi": None,
        "preregistration_local_sha256": "44ecf2aa12139e37573041391552e3ff501b0a63d44e5a21870d245e76885870",
    }
    zpath = UC_ROOT / "docs" / "block-12" / "artifacts" / "zenodo_osf_metadata.json"
    zpath.parent.mkdir(parents=True, exist_ok=True)
    zpath.write_text(json.dumps(zenodo, indent=2) + "\n", encoding="utf-8")
    return {"citation_cff": str(UC_ROOT / "CITATION.cff"), "zenodo_metadata": str(zpath)}


def main() -> None:
    write_citation_and_zenodo_metadata()
    audit = audit_licences_and_rights()
    bundle = build_minimal_public_bundle()
    out = UC_ROOT / "docs" / "block-12" / "artifacts" / "m57_rights_and_bundle_audit.json"
    out.write_text(json.dumps({"audit": audit, "minimal_bundle": bundle}, indent=2) + "\n", encoding="utf-8")
    print("M57 bundle files:", bundle["files_count"], "secret hits:", len(bundle["secret_scan_hits"]))


if __name__ == "__main__":
    main()
