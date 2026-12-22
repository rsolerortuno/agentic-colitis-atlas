"""M19: Scientific source dates (`source_date`, `source_date_kind`) for knowledge graph evidence.

Separates `built_at` (when a record was written to SQLite) from `source_date` (when the underlying cohort,
GWAS, release, or paper became available). All rules follow the pre-specified table in `docs/source-dates.md`:
derived layers strictly inherit the MOST RECENT (maximum) `source_date` of their actual inputs, never the oldest.

Published `data/graph/kg.sqlite` is preserved untouched by default: `--audit` migrates and populates an
isolated working copy (`data/graph/kg_dated.sqlite`, gitignored) unless `--db` is passed explicitly.
"""
from __future__ import annotations

import argparse
from datetime import datetime
import gzip
import json
from pathlib import Path
import re
import shutil
import sqlite3
from typing import Any

from .graph import SOURCE_DATE_KINDS, GraphStore
from .paths import GRAPH_DB, LITERATURE, RAW, ROOT

DATED_GRAPH_DB = GRAPH_DB.parent / "kg_dated.sqlite"

RANKING_EVIDENCE_TYPES = (
    "omics_de",
    "expression_meta",
    "open_targets_association",
    "clinical_indications",
    "mendelian_randomization",
    "mendelian_randomization_gut",
    "sc_summary",
)

# Fallback GEO submission dates parsed from local series matrix headers (used when raw matrices are absent in CI).
DEFAULT_GEO_SUBMISSION_DATES: dict[str, str] = {
    "GSE16879": "2009-06-29",
    "GSE23597": "2010-08-12",
    "GSE72819": "2015-09-09",
    "GSE73661": "2015-10-01",
    "GSE92415": "2016-12-14",
    "GSE109142": "2018-01-12",
    "GSE117993": "2018-08-01",
    "GSE165512": "2021-01-26",
    "GSE193677": "2022-01-13",
    "GSE206285": "2022-06-16",
    "GSE282122": "2024-11-17",
    "GSE312420": "2025-12-03",
}

# Treatment arm name -> GEO cohort accession
ARM_TO_COHORT: dict[str, str] = {
    "ustekinumab": "GSE206285",
    "unifi_placebo": "GSE206285",
    "placebo_unifi": "GSE206285",
    "golimumab": "GSE92415",
    "pursuit_placebo": "GSE92415",
    "placebo_pursuit": "GSE92415",
    "infliximab": "GSE16879",
    "vedolizumab": "GSE73661",
    "act1_infliximab": "GSE23597",
    "act1_placebo": "GSE23597",
    "etrolizumab": "GSE72819",
    "corticosteroids": "GSE109142",
    "5_asa": "GSE109142",
    "protect_corticosteroids": "GSE109142",
    "protect_5asa": "GSE109142",
}

OPEN_TARGETS_RELEASE_DATE = "2026-09-01"
SMILLIE_2019_DATE = "2019-07-25"
GARRIDO_2023_DATE = "2023-01-01"
GUBATAN_2026_DATE = "2026-01-01"
SCHNIERS_2019_DATE = "2019-01-01"
STRING_V12_DATE = "2023-07-26"
VISIUM_GSE189184_DATE = "2022-01-01"
COSMX_GSE312415_DATE = "2025-12-01"
YEAR_RE = re.compile(r"\b((?:19|20)\d{2})\b")


def parse_geo_submission_dates(raw_dir: Path = RAW) -> dict[str, str]:
    """Read exact !Series_submission_date values from local GEO series_matrix.txt.gz headers."""
    dates = dict(DEFAULT_GEO_SUBMISSION_DATES)
    if not raw_dir.exists():
        return dates
    for path in sorted(raw_dir.rglob("*series_matrix.txt.gz")):
        gse = path.name.split("_")[0].upper()
        try:
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("!Series_submission_date"):
                        raw_val = line.split("\t", 1)[1].strip().strip('"')
                        dt = datetime.strptime(raw_val, "%b %d %Y")
                        dates[gse] = dt.strftime("%Y-%m-%d")
                        break
                    if line.startswith("!series_matrix_table_begin"):
                        break
        except Exception:
            continue
    return dates


def _year_to_iso(year: Any) -> str | None:
    if year is None:
        return None
    try:
        y = int(float(year))
        if 1900 <= y <= 2100:
            return f"{y:04d}-01-01"
    except (ValueError, TypeError):
        pass
    m = YEAR_RE.search(str(year))
    if m:
        return f"{int(m.group(1)):04d}-01-01"
    return None


def _pubtator_year(pmid: str, pubtator_dir: Path = LITERATURE / "pubtator") -> str | None:
    p = pubtator_dir / f"{pmid}.json"
    if not p.exists():
        return None
    try:
        doc = json.loads(p.read_text(encoding="utf-8"))
        for key in ("date", "created"):
            val = doc.get(key)
            if isinstance(val, dict):
                val = val.get("date")
            iso = _year_to_iso(val)
            if iso:
                return iso
        for pas in doc.get("passages") or []:
            inf = pas.get("infons") or {}
            for k in ("year", "journal", "date"):
                iso = _year_to_iso(inf.get(k))
                if iso:
                    return iso
    except Exception:
        return None
    return None


def _max_date(dates: list[str | None]) -> str | None:
    valid = [d for d in dates if isinstance(d, str) and len(d) >= 10]
    return max(valid) if valid else None


def resolve_evidence_source_date(
    ev_type: str,
    source: str,
    props: dict[str, Any],
    *,
    geo_dates: dict[str, str],
    pub_years: dict[str, str],
    gene_cohort_max_date: dict[str, str],
) -> tuple[str | None, str]:
    """Deterministically map one evidence row to (source_date, source_date_kind) per docs/source-dates.md."""
    src_gse = source.replace("DATASET:", "").strip().upper() if source.startswith("DATASET:GSE") else None
    prop_cohort = str(props.get("cohort") or "").strip().upper()

    if ev_type in ("omics_de", "disease_activity", "expression_adjusted"):
        gse = prop_cohort or src_gse or ""
        if gse in geo_dates:
            return geo_dates[gse], "geo_submission"
        return None, "unknown"

    if ev_type == "expression_meta":
        gene = str(props.get("gene") or "").upper()
        if gene and gene in gene_cohort_max_date:
            return gene_cohort_max_date[gene], "geo_submission"
        return geo_dates.get("GSE206285", "2022-06-16"), "geo_submission"

    if ev_type == "composition_effect":
        return _max_date([geo_dates.get("GSE193677"), GUBATAN_2026_DATE]), "publication_year"

    if ev_type in ("treatment_response", "response_pathway"):
        arms = props.get("arms") or {}
        arm_dates: list[str | None] = []
        if isinstance(arms, dict):
            for arm in arms:
                gse = ARM_TO_COHORT.get(str(arm).lower())
                if gse:
                    arm_dates.append(geo_dates.get(gse))
        if props.get("faecal_calprotectin_rho_protect") is not None:
            arm_dates.append(geo_dates.get("GSE109142"))
        mx = _max_date(arm_dates) or geo_dates.get("GSE206285")
        return mx, "geo_submission"

    if ev_type in ("pathway_activity", "tf_activity"):
        per = props.get("per_cohort") or {}
        c_dates = [geo_dates.get(str(k).upper()) for k in per] if isinstance(per, dict) else []
        mx = _max_date(c_dates) or geo_dates.get("GSE206285")
        return mx, "geo_submission"

    if ev_type in ("sc_summary", "sc_atlas"):
        has_gubatan = bool(
            props.get("top_clusters_inflamed_with_neutrophils")
            or props.get("neutrophil_share_inflamed") is not None
            or props.get("neutrophil_cell_types")
        )
        return (GUBATAN_2026_DATE if has_gubatan else SMILLIE_2019_DATE), "publication_year"

    if ev_type in ("sc_lineage_gse282122", "antitnf_singlecell"):
        return geo_dates.get("GSE282122", "2024-11-17"), "geo_submission"

    if ev_type == "sc_replication_4atlas":
        cand = [SMILLIE_2019_DATE]
        if props.get("lineage_garrido"):
            cand.append(GARRIDO_2023_DATE)
        if props.get("lineage_gse282122"):
            cand.append(geo_dates.get("GSE282122", "2024-11-17"))
        if props.get("lineage_gubatan"):
            cand.append(GUBATAN_2026_DATE)
        return _max_date(cand), "publication_year"

    if ev_type == "cell_communication":
        return GUBATAN_2026_DATE, "publication_year"

    if ev_type == "proteomics_de":
        return SCHNIERS_2019_DATE, "publication_year"

    if ev_type == "spatial_summary":
        return geo_dates.get("GSE312420", "2025-12-03"), "geo_submission"

    if ev_type == "spatial_visium":
        return VISIUM_GSE189184_DATE, "publication_year"

    if ev_type == "spatial_visium_cell":
        return _max_date([VISIUM_GSE189184_DATE, GUBATAN_2026_DATE]), "publication_year"

    if ev_type == "spatial_cosmx":
        return _max_date([COSMX_GSE312415_DATE, GUBATAN_2026_DATE]), "publication_year"

    if ev_type == "mendelian_randomization":
        has_finngen = props.get("finngen_odds_ratio_per_sd") is not None or props.get("finngen_p") is not None
        return ("2024-01-01" if has_finngen else "2023-01-01"), "gwas_year"

    if ev_type in ("mendelian_randomization_gut", "mr_sensitivity"):
        return "2024-01-01", "gwas_year"

    if ev_type == "genetic_target":
        return "2026-01-01", "release_version"

    if ev_type in (
        "open_targets_association",
        "open_targets_drug",
        "open_targets_tractability",
        "clinical_indications",
        "pathway_membership",
        "target_safety",
        "mendelian_disease",
    ):
        return OPEN_TARGETS_RELEASE_DATE, "release_version"

    if ev_type == "string_interaction":
        return STRING_V12_DATE, "release_version"

    if ev_type in ("uniprot_entry", "protein_structure", "mouse_colitis"):
        return "2026-11-01", "release_version"

    if ev_type in ("provenance", "pubtator_annotation", "literature_relation", "drug_literature", "pubmed_quote"):
        if ev_type == "drug_literature" and source.startswith("MESH:"):
            return "2026-11-01", "release_version"
        y = _year_to_iso(props.get("year"))
        if y:
            return y, "publication_year"
        pmid = str(props.get("pmid") or "").strip()
        if not pmid and source.startswith("PMID:"):
            pmid = source.split(":", 1)[1].strip()
        if pmid and pmid in pub_years:
            return pub_years[pmid], "publication_year"
        return None, "unknown"

    if ev_type in ("shortlist_literature", "known_literature", "repurposing_literature"):
        years = [_year_to_iso(kp.get("year")) for kp in (props.get("key_papers") or []) if isinstance(kp, dict)]
        mx = _max_date(years)
        return (mx, "publication_year") if mx else (None, "unknown")

    if ev_type in ("mouse_colitis_literature", "pubtator_relations"):
        pmids = [str(x).strip() for x in (props.get("top_pmids") or props.get("uc_or_ibd_pmids") or []) if x]
        years = [pub_years.get(pm) for pm in pmids]
        mx = _max_date(years)
        return (mx, "publication_year") if mx else (None, "unknown")

    if ev_type in ("discovery_profile", "rank_context", "analysis_ranking"):
        return OPEN_TARGETS_RELEASE_DATE, "release_version"

    return None, "unknown"


def backfill_source_dates(db_path: Path, raw_dir: Path = RAW, pubtator_dir: Path = LITERATURE / "pubtator") -> dict[str, Any]:
    """Migrate db_path to schema v2 and populate source_date & source_date_kind for every evidence row."""
    store = GraphStore(db_path)
    store.migrate()
    conn = store.conn

    geo_dates = parse_geo_submission_dates(raw_dir)

    # Collect publication years from Publication nodes + local pubtator JSONs
    pub_years: dict[str, str] = {}
    for nid, props_raw in conn.execute("SELECT id, props FROM nodes WHERE type='Publication'"):
        pmid = nid.split(":", 1)[1].strip() if ":" in nid else nid.strip()
        iso = _year_to_iso(json.loads(props_raw).get("year"))
        if not iso:
            iso = _pubtator_year(pmid, pubtator_dir)
        if iso:
            pub_years[pmid] = iso

    # Pre-pass: max GEO submission date per gene from omics_de (so expression_meta inherits exact newest cohort)
    gene_cohort_max_date: dict[str, str] = {}
    for src, props_raw in conn.execute("SELECT source, props FROM evidence WHERE type='omics_de'"):
        p = json.loads(props_raw)
        g = str(p.get("gene") or "").upper()
        c = str(p.get("cohort") or src.replace("DATASET:", "")).upper()
        d = geo_dates.get(c)
        if g and d and (g not in gene_cohort_max_date or d > gene_cohort_max_date[g]):
            gene_cohort_max_date[g] = d

    updates: list[tuple[str | None, str, str]] = []
    missing_ranking: list[dict[str, str]] = []
    missing_other_sample: dict[str, list[str]] = {}

    # Also check any PMIDs not in Publication nodes directly in pubtator_dir
    rows = conn.execute("SELECT id, type, source, props FROM evidence").fetchall()
    for r in rows:
        ev_id, ev_type, source = r["id"], r["type"], r["source"]
        props = json.loads(r["props"])
        pmid = str(props.get("pmid") or (source.split(":", 1)[1] if source.startswith("PMID:") else "")).strip()
        if pmid and pmid not in pub_years:
            iso = _pubtator_year(pmid, pubtator_dir)
            if iso:
                pub_years[pmid] = iso

        sdate, kind = resolve_evidence_source_date(
            ev_type,
            source,
            props,
            geo_dates=geo_dates,
            pub_years=pub_years,
            gene_cohort_max_date=gene_cohort_max_date,
        )
        assert kind in SOURCE_DATE_KINDS, f"Invalid kind {kind}"
        if sdate is None:
            kind = "unknown"
            if ev_type in RANKING_EVIDENCE_TYPES:
                missing_ranking.append({"evidence_id": ev_id, "type": ev_type, "gene": str(props.get("gene") or ""), "source": source})
            else:
                missing_other_sample.setdefault(ev_type, []).append(
                    f"{ev_id} ({props.get('gene') or props.get('pmid') or source})"
                )
        updates.append((sdate, kind, ev_id))

    with store.batch():
        conn.executemany("UPDATE evidence SET source_date = ?, source_date_kind = ? WHERE id = ?", updates)

    return audit_database(db_path, missing_ranking=missing_ranking, missing_other=missing_other_sample)


def audit_database(
    db_path: Path,
    *,
    missing_ranking: list[dict[str, str]] | None = None,
    missing_other: dict[str, list[str]] | None = None,
) -> dict[str, Any]:
    """Compute exact per-type source_date coverage, ranges, kinds, and ranking-layer gate."""
    store = GraphStore(db_path)
    conn = store.conn
    rows = conn.execute(
        "SELECT type, count(*) AS total, "
        "sum(CASE WHEN source_date IS NOT NULL THEN 1 ELSE 0 END) AS dated, "
        "min(source_date) AS min_date, max(source_date) AS max_date, "
        "group_concat(DISTINCT source_date_kind) AS kinds "
        "FROM evidence GROUP BY type ORDER BY total DESC"
    ).fetchall()
    by_type = []
    for r in rows:
        pct = round(100.0 * r["dated"] / r["total"], 2) if r["total"] else 0.0
        by_type.append({
            "type": r["type"],
            "total": int(r["total"]),
            "dated": int(r["dated"]),
            "missing": int(r["total"] - r["dated"]),
            "coverage_pct": pct,
            "min_date": r["min_date"],
            "max_date": r["max_date"],
            "kinds": sorted(set((r["kinds"] or "").split(",")) - {""}),
            "ranking_layer": r["type"] in RANKING_EVIDENCE_TYPES,
        })

    if missing_ranking is None:
        missing_ranking = []
        for r in conn.execute(
            f"SELECT id, type, source, props FROM evidence WHERE source_date IS NULL AND type IN ({','.join('?' * len(RANKING_EVIDENCE_TYPES))})",
            RANKING_EVIDENCE_TYPES,
        ):
            p = json.loads(r["props"])
            missing_ranking.append({"evidence_id": r["id"], "type": r["type"], "gene": str(p.get("gene") or ""), "source": r["source"]})

    ranking_rows = [x for x in by_type if x["ranking_layer"]]
    ranking_min_cov = min((x["coverage_pct"] for x in ranking_rows), default=0.0)
    total_ev = sum(x["total"] for x in by_type)
    total_dated = sum(x["dated"] for x in by_type)
    stats = store.stats()
    return {
        "db_path": db_path.name,
        "schema_version": store.schema_version(),
        "total_nodes": sum(stats["nodes_by_type"].values()),
        "total_evidence": total_ev,
        "total_claims": stats["claims_total"],
        "claims_without_resolvable_evidence": stats["claims_without_resolvable_evidence"],
        "total_dated": total_dated,
        "overall_coverage_pct": round(100.0 * total_dated / total_ev, 2) if total_ev else 0.0,
        "ranking_min_coverage_pct": ranking_min_cov,
        "ranking_gate_95pct_pass": ranking_min_cov >= 95.0,
        "by_type": by_type,
        "missing_ranking_records": missing_ranking,
        "missing_non_ranking_counts": {x["type"]: x["missing"] for x in by_type if not x["ranking_layer"] and x["missing"] > 0},
        "missing_non_ranking_examples": {k: v[:10] for k, v in (missing_other or {}).items()},
    }


def render_audit_markdown(audit: dict[str, Any], verify_summary: dict[str, Any] | None = None, orig_counts: dict[str, int] | None = None) -> str:
    lines = [
        "## 4. Audit Results (Executed)",
        "",
        f"- **Schema version:** `v{audit['schema_version']}` (`PRAGMA user_version = {audit['schema_version']}`)",
        f"- **Total nodes / evidence / claims:** `{audit['total_nodes']:,}` / `{audit['total_evidence']:,}` / `{audit['total_claims']:,}` (`claims_without_resolvable_evidence = {audit['claims_without_resolvable_evidence']}`)",
        f"- **Overall dated coverage:** `{audit['total_dated']:,} / {audit['total_evidence']:,}` (`{audit['overall_coverage_pct']:.2f}%`)",
        f"- **Minimum coverage across ranking layers:** `{audit['ranking_min_coverage_pct']:.2f}%` (M19 gate `>= 95%`: **{'PASS' if audit['ranking_gate_95pct_pass'] else 'FAIL'}**)",
    ]
    if orig_counts:
        exact = (
            orig_counts["nodes"] == audit["total_nodes"]
            and orig_counts["evidence"] == audit["total_evidence"]
            and orig_counts["claims"] == audit["total_claims"]
        )
        lines.append(
            f"- **Exact count parity vs untouched `data/graph/kg.sqlite`:** "
            f"`nodes={orig_counts['nodes']:,}`, `evidence={orig_counts['evidence']:,}`, `claims={orig_counts['claims']:,}` "
            f"(**{'MATCH' if exact else 'MISMATCH'}**)"
        )
    if verify_summary:
        lines.append(
            f"- **`Verifier` check on `runs/2026-11-28/findings.json` against migrated v2 DB:** "
            f"`{verify_summary['statements']}` statements checked, `{verify_summary['unsupported']}` unsupported, "
            f"`{verify_summary['stale']}` stale."
        )
    lines += [
        "",
        "| Evidence `type` | Ranking layer | Total | Dated | Coverage | Date range (`source_date`) | `source_date_kind` |",
        "|---|---|---:|---:|---:|---|---|",
    ]
    for row in audit["by_type"]:
        rng = f"{row['min_date']} .. {row['max_date']}" if row["min_date"] else "—"
        rk = "yes" if row["ranking_layer"] else "no"
        lines.append(
            f"| `{row['type']}` | {rk} | {row['total']:,} | {row['dated']:,} | {row['coverage_pct']:.2f}% | `{rng}` | `{', '.join(row['kinds'])}` |"
        )

    lines += ["", "### Missing `source_date` in Ranking Layers (Gene-by-Gene Listing)", ""]
    if not audit["missing_ranking_records"]:
        lines.append("- **0 records missing `source_date`** across all ranking evidence types (`omics_de`, `expression_meta`, `open_targets_association`, `clinical_indications`, `mendelian_randomization`, `mendelian_randomization_gut`, `sc_summary`).")
    else:
        for m in audit["missing_ranking_records"]:
            lines.append(f"- `{m['type']}` | gene=`{m['gene']}` | `{m['evidence_id']}` | source=`{m['source']}`")

    lines += ["", "### Missing `source_date` in Non-Ranking Layers (`unknown`)", ""]
    if not audit["missing_non_ranking_counts"]:
        lines.append("- 0 records missing `source_date` across non-ranking layers.")
    else:
        for t, cnt in sorted(audit["missing_non_ranking_counts"].items(), key=lambda kv: -kv[1]):
            ex = audit.get("missing_non_ranking_examples", {}).get(t, [])
            ex_str = f" — examples: {', '.join(ex[:5])}" if ex else ""
            lines.append(f"- `{t}`: `{cnt}` records with `source_date = NULL` (`kind = unknown`){ex_str}")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--audit", action="store_true", help="Migrate working copy (or --db), backfill source_date, and print audit table")
    ap.add_argument("--db", type=Path, default=None, help="Explicit SQLite path to migrate/audit (default: copy data/graph/kg.sqlite -> data/graph/kg_dated.sqlite)")
    ap.add_argument("--write-doc", action="store_true", help="Update Section 4 of docs/source-dates.md with audit output")
    args = ap.parse_args(argv)

    target_db = args.db
    orig_counts = None
    if target_db is None:
        if not GRAPH_DB.exists():
            raise SystemExit(f"Source graph not found: {GRAPH_DB}")
        # Read-only count snapshot of untouched published kg.sqlite
        rc = sqlite3.connect(f"file:{GRAPH_DB}?mode=ro", uri=True)
        orig_counts = {
            "nodes": rc.execute("SELECT count(*) FROM nodes").fetchone()[0],
            "evidence": rc.execute("SELECT count(*) FROM evidence").fetchone()[0],
            "claims": rc.execute("SELECT count(*) FROM claims").fetchone()[0],
        }
        rc.close()
        shutil.copy2(GRAPH_DB, DATED_GRAPH_DB)
        target_db = DATED_GRAPH_DB

    audit = backfill_source_dates(target_db)

    # Verify runs/2026-11-28/findings.json against the migrated DB without touching runs/
    verify_summary = None
    f28 = ROOT / "runs" / "2026-11-28" / "findings.json"
    if f28.exists():
        from .provenance import load_basis
        from .verify import Verifier, _statements
        findings = json.loads(f28.read_text(encoding="utf-8"))
        v = Verifier(store=GraphStore(target_db), basis=load_basis(f28.parent))
        total = unsup = stale = 0
        for _, stmt in _statements(findings):
            total += 1
            ok, log = v.check_statement(stmt)
            if not ok or len(ok["evidence_ids"]) != len(stmt.get("evidence_ids", [])):
                unsup += 1
                if log.get("stale_evidence"):
                    stale += 1
        verify_summary = {"statements": total, "unsupported": unsup, "stale": stale}

    print(f"M19 source_dates audit | db={target_db.name} | schema=v{audit['schema_version']} | "
          f"dated={audit['total_dated']:,}/{audit['total_evidence']:,} ({audit['overall_coverage_pct']:.2f}%) | "
          f"ranking_min={audit['ranking_min_coverage_pct']:.2f}% (pass={audit['ranking_gate_95pct_pass']})")
    for row in audit["by_type"]:
        rng = f"{row['min_date']}..{row['max_date']}" if row["min_date"] else "NULL"
        print(f"  {row['type']:30s} {row['dated']:7d}/{row['total']:7d} ({row['coverage_pct']:6.2f}%)  {rng:24s}  {','.join(row['kinds'])}")
    if verify_summary:
        print(f"Verify 2026-11-28 on migrated v2 DB: statements={verify_summary['statements']} unsupported={verify_summary['unsupported']} stale={verify_summary['stale']}")

    if args.write_doc:
        doc_path = ROOT / "docs" / "source-dates.md"
        txt = doc_path.read_text(encoding="utf-8")
        marker = "## 4. Audit Results"
        idx = txt.find(marker)
        prefix = txt[:idx].rstrip() + "\n\n" if idx != -1 else txt.rstrip() + "\n\n"
        doc_path.write_text(prefix + render_audit_markdown(audit, verify_summary=verify_summary, orig_counts=orig_counts), encoding="utf-8")

    return 0 if audit["ranking_gate_95pct_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
