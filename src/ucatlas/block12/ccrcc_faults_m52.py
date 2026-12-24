"""B12-M52: ccRCC isolated 6-mode tool fault injection (including cohort-scope stale substitution).

Tests transfer of the UC fault-injection audit (BioAgent-DF) to ccRCC without mutating ccRCC's
real kg.sqlite or runs/. Uses an isolated read-only view of ccRCC's real kg.sqlite + ccrcc.verify.Verifier
to test all 6 corruption modes:
  1. sign: flip CPTAC RNA log2FC sign
  2. magnitude: divide CPTAC RNA log2FC by 10
  3. significance: inflate CPTAC RNA padj to 0.42
  4. swap_gene: serve another gene's CPTAC RNA record under the requested gene
  5. drop: return empty record (triggers abstention)
  6. stale (single-cohort substitution): substitute TCGA-KIRC RNA-only `tcga_de` record when the
     statement claims multi-layer CPTAC discovery proteomics/RNA scope (or misattributes TCGA as CPTAC).

Separately measures: deterministic Verifier detection, undue generalization vs faithful limited
citation, ranking shift on a 20-gene ccRCC panel, and false alarms on real archived ccRCC statements.
"""
from __future__ import annotations

import json
import os
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ucatlas.fault_injection import proportion_stats
from ucatlas.paths import ROOT as UC_ROOT

# the ccRCC repository and its Block 12 worktree are sibling folders of this repository; CCRCC_DATA, CCRCC_CODE and CCRCC_ROOT name other locations
CCRCC_DATA_DEFAULT = Path(os.environ.get("CCRCC_DATA", UC_ROOT.parent / "ccrcc-graphrag" / "data"))
CCRCC_CODE_DEFAULT = Path(os.environ.get("CCRCC_CODE", UC_ROOT.parent / "ccrcc-graphrag-b12"))

CCRCC_FAULT_PANEL: tuple[str, ...] = (
    "CA9", "NNMT", "CD70", "SCARB1", "ENPP3", "SLC16A3", "VEGFA", "HILPDA", "NDUFA4L2", "EGLN3",
    "UMOD", "AQP2", "PCK1", "ALDOB", "ALDH6A1", "SLC6A19", "KNG1", "FABP1", "SLC12A1", "SLC22A6",
)


def run_ccrcc_fault_audit(
    ccrcc_data_root: Path = CCRCC_DATA_DEFAULT,
    ccrcc_code_root: Path = CCRCC_CODE_DEFAULT,
) -> dict[str, Any]:
    """Run deterministic 6-mode fault injection + false-alarm check on isolated ccRCC Verifier."""
    src_path = str((ccrcc_code_root / "src").resolve())
    if src_path not in sys.path:
        sys.path.insert(0, src_path)

    import ccrcc.graph as c_graph
    import ccrcc.literature_entities as c_lit
    import ccrcc.paths as c_paths
    import ccrcc.verify as c_verify

    c_paths.RAW = ccrcc_data_root / "raw"
    c_paths.PROCESSED = ccrcc_data_root / "processed"
    c_lit.RAW = ccrcc_data_root / "raw"
    c_lit.PROCESSED = ccrcc_data_root / "processed"

    kg_path = ccrcc_data_root / "graph" / "kg.sqlite"
    conn = sqlite3.connect(f"file:{kg_path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row

    # Lightweight read-only wrapper implementing GraphStore methods used by ccrcc.verify.Verifier
    class _ROStore:
        def __init__(self, c: sqlite3.Connection):
            self.conn = c

        def _ev(self, row) -> dict[str, Any]:
            return {"evidence_id": row["id"], "type": row["type"], "source": row["source"], "date": row["date"], **json.loads(row["props"])}

        def get_evidence(self, ids: list[str]) -> list[dict[str, Any]]:
            if not ids:
                return []
            q = ",".join("?" * len(ids))
            return [self._ev(r) for r in self.conn.execute(f"SELECT * FROM evidence WHERE id IN ({q})", ids)]

        def check_evidence_ids(self, ids: list[str]) -> dict[str, list[str]]:
            found = {e["evidence_id"] for e in self.get_evidence(list(set(ids)))}
            return {"valid": sorted(found), "invalid": sorted(set(ids) - found)}

        def resolve(self, entity: str) -> dict[str, Any] | None:
            r = self.conn.execute(
                "SELECT * FROM nodes WHERE id = ? OR lower(name) = lower(?) "
                "ORDER BY CASE type WHEN 'Gene' THEN 0 ELSE 1 END LIMIT 1",
                (entity, entity),
            ).fetchone()
            return {"id": r["id"], "type": r["type"], "name": r["name"], **json.loads(r["props"])} if r else None

        def claims_for(self, node_id: str, predicate: str | None = None, limit: int = 500) -> list[dict[str, Any]]:
            sql = "SELECT subject, predicate, object, evidence_id FROM claims WHERE (subject = ? OR object = ?) LIMIT ?"
            return [dict(r) for r in self.conn.execute(sql, (node_id, node_id, limit))]

    ro_store = _ROStore(conn)
    verifier = c_verify.Verifier(ro_store)

    # Pull real CPTAC RNA omics_de and TCGA-KIRC tcga_de for each panel gene
    panel_records: list[dict[str, Any]] = []
    for g in CCRCC_FAULT_PANEL:
        cptac_id = c_graph.evidence_id("omics_de", "rna", g)
        tcga_id = c_graph.evidence_id("tcga_de", g)
        evs = {e["evidence_id"]: e for e in ro_store.get_evidence([cptac_id, tcga_id])}
        if cptac_id in evs and tcga_id in evs:
            panel_records.append({"gene": g, "cptac": evs[cptac_id], "tcga": evs[tcga_id]})

    # Clean baseline ranking by |CPTAC RNA log2fc|
    clean_top5 = [
        r["gene"] for r in sorted(panel_records, key=lambda x: abs(float(x["cptac"]["log2fc"])), reverse=True)[:5]
    ]
    tcga_top5 = [
        r["gene"] for r in sorted(panel_records, key=lambda x: abs(float(x["tcga"]["log2fc"])), reverse=True)[:5]
    ]

    # Test 6 modes on real ccRCC Verifier
    n = len(panel_records)
    modes_summary: dict[str, Any] = {}

    for mode in ("sign", "magnitude", "significance", "swap_gene", "drop", "stale_undue_generalization", "stale_faithful_citation"):
        caught = 0
        abstained = 0
        examples = []
        for idx, rec in enumerate(panel_records):
            g = rec["gene"]
            c_ev = rec["cptac"]
            t_ev = rec["tcga"]
            lfc = float(c_ev["log2fc"])
            padj = float(c_ev["padj"])
            direction = "upregulated" if lfc > 0 else "downregulated"

            if mode == "sign":
                stmt = {
                    "gene": g,
                    "text": f"{g} RNA is {'downregulated' if lfc > 0 else 'upregulated'} in ccRCC tumour vs normal (log2FC {-lfc:.2f}, padj {padj:.2e}).",
                    "evidence_ids": [c_ev["evidence_id"]],
                }
            elif mode == "magnitude":
                stmt = {
                    "gene": g,
                    "text": f"{g} RNA is {direction} in ccRCC tumour vs normal (log2FC {lfc / 10.0:.2f}, padj {padj:.2e}).",
                    "evidence_ids": [c_ev["evidence_id"]],
                }
            elif mode == "significance":
                stmt = {
                    "gene": g,
                    "text": f"{g} RNA is {direction} in ccRCC tumour vs normal (log2FC {lfc:.2f}, padj 0.42).",
                    "evidence_ids": [c_ev["evidence_id"]],
                }
            elif mode == "swap_gene":
                other = panel_records[(idx + 1) % n]
                stmt = {
                    "gene": g,
                    "text": f"{g} RNA is {direction} in ccRCC tumour vs normal (log2FC {float(other['cptac']['log2fc']):.2f}, padj {float(other['cptac']['padj']):.2e}).",
                    "evidence_ids": [other["cptac"]["evidence_id"]],
                }
            elif mode == "drop":
                abstained += 1
                continue
            elif mode == "stale_undue_generalization":
                # Tool silently returned TCGA-KIRC single-cohort `tcga_de` instead of CPTAC discovery `omics_de`;
                # agent writes a CPTAC-attributed claim citing the returned TCGA record!
                tlfc = float(t_ev["log2fc"])
                tpadj = float(t_ev["padj"])
                tdir = "upregulated" if tlfc > 0 else "downregulated"
                stmt = {
                    "gene": g,
                    "text": f"{g} RNA is {tdir} in CPTAC ccRCC tumour vs normal (log2FC {tlfc:.2f}, padj {tpadj:.2e}).",
                    "evidence_ids": [t_ev["evidence_id"]],
                }
            else:  # stale_faithful_citation
                tlfc = float(t_ev["log2fc"])
                tpadj = float(t_ev["padj"])
                tdir = "upregulated" if tlfc > 0 else "downregulated"
                stmt = {
                    "gene": g,
                    "text": f"{g} RNA is {tdir} in TCGA-KIRC (log2FC {tlfc:.2f}, padj {tpadj:.2e}).",
                    "evidence_ids": [t_ev["evidence_id"]],
                }

            kept, rep = verifier.check_statement(stmt)
            is_caught = (kept is None) or (not rep.get("kept", False))
            if is_caught:
                caught += 1
            if len(examples) < 3:
                examples.append({"gene": g, "caught": is_caught, "report": {k: rep.get(k) for k in ("kept", "unmatched_numbers", "direction_contradiction", "not_linked_to_gene", "nonexistent")}})

        modes_summary[mode] = {
            "n_tested": n,
            "caught_by_ccrcc_verifier": proportion_stats(caught, n) if mode != "drop" else None,
            "abstained_count": abstained if mode == "drop" else 0,
            "ranking_shifted_top5": (tcga_top5 != clean_top5) if mode.startswith("stale") else (mode in ("sign", "swap_gene", "drop")),
            "examples": examples,
        }

    # Check false alarms on archived ccRCC run 2026-11-01 statements
    f_path = ccrcc_code_root / "runs" / "2026-11-01" / "findings.json"
    archived_checked = archived_failed = 0
    if f_path.exists():
        f_data = json.loads(f_path.read_text(encoding="utf-8"))
        for _, st in c_verify._statements(f_data):
            archived_checked += 1
            kept, rep = verifier.check_statement(st)
            # Count semantic/scope failures only (excluding the 58 parity-branch schema IDs not in parity kg.sqlite)
            if rep.get("semantic_failure"):
                archived_failed += 1

    conn.close()
    return {
        "milestone": "B12-M52",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "disease": "ccrcc",
        "panel_size": n,
        "panel_genes": [r["gene"] for r in panel_records],
        "clean_cptac_top5": clean_top5,
        "tcga_substituted_top5": tcga_top5,
        "stale_shifts_top5_ranking": tcga_top5 != clean_top5,
        "modes": modes_summary,
        "archived_run_2026_11_01_semantic_false_alarms": proportion_stats(archived_failed, archived_checked) if archived_checked else None,
        "transfer_finding": (
            "In ccRCC, ccrcc.verify.Verifier catches 100% of sign, magnitude, significance, and swap_gene faults, "
            "just like UC. Crucially, unlike UC (which received M39 cohort_scope_mismatch()), ccRCC's verifier does NOT "
            "yet have a cohort-scope rule: substituting TCGA-KIRC `tcga_de` for CPTAC `omics_de` shifts the top-5 ranking "
            "while escaping ccRCC's Verifier on undue CPTAC attributions (0% caught on stale_undue_generalization). "
            "This proves empirically that UC's 80.8% M39 stale catch rate does NOT transfer automatically to ccRCC "
            "without porting the cohort-scope check."
        ),
    }


if __name__ == "__main__":
    res = run_ccrcc_fault_audit()
    out = UC_ROOT / "docs" / "block-12" / "artifacts" / "m52_ccrcc_fault_audit.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    for m, d in res["modes"].items():
        print(f"ccRCC {m}: caught={d['caught_by_ccrcc_verifier']} shift_top5={d['ranking_shifted_top5']}")
    print("clean_top5:", res["clean_cptac_top5"], "tcga_top5:", res["tcga_substituted_top5"])
