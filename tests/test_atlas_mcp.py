"""Automated tests for the universal read-only MCP server (`atlas mcp`) and config generator."""
from __future__ import annotations

import json
import tomllib
import sqlite3
from pathlib import Path

import pytest

from ucatlas.atlas_app import AtlasMCPService, PackageManager, build_mcp_server, render_mcp_config
from ucatlas.atlas_app.cli import main as atlas_main


def test_mcp_all_tools_and_verify_claims(tmp_path: Path):
    pm = PackageManager(home=tmp_path)
    pm.install("demo", version="1.0.0")
    svc = AtlasMCPService(home=tmp_path)

    # 1. list_atlases
    atlases = svc.list_atlases()
    assert atlases["all_integrity_ok"] is True
    assert len(atlases["atlases"]) == 1
    assert atlases["atlases"][0]["atlas_id"] == "demo"
    assert atlases["atlases"][0]["redistributable"] is True

    # 2. list_cohorts
    cohorts = svc.list_cohorts("demo")
    assert cohorts["atlas_id"] == "demo"
    assert cohorts["atlas_version"] == "1.0.0"
    assert cohorts["count"] == 3

    # 3. explore_gene
    gene_res = svc.explore_gene("demo", "DEMO_LCN2", limit=10)
    assert gene_res["found"] is True
    assert gene_res["count"] == 2
    ev_ids = [r["evidence_id"] for r in gene_res["records"]]
    meta_id = next(r["evidence_id"] for r in gene_res["records"] if r["type"] == "expression_meta")

    # 4. search_evidence
    search_res = svc.search_evidence("demo", "DEMO_CONTRA", limit=5)
    assert search_res["count"] == 2

    # 5. get_evidence (valid + nonexistent rejected)
    got = svc.get_evidence("demo", [meta_id, "EV:omics_de:000000000000"])
    assert got["valid_count"] == 1
    assert got["invalid_ids"] == ["EV:omics_de:000000000000"]

    # 6. plot_data_gene
    plot = svc.plot_data_gene("demo", "DEMO_LCN2")
    assert plot["found"] is True
    assert plot["gene"] == "DEMO_LCN2"
    assert len(plot["expression_by_cohort"]) == 2
    assert {row["layer"] for row in plot["expression_by_cohort"]} == {"rna", "protein"}
    assert all(row["evidence_id"] in ev_ids for row in plot["expression_by_cohort"])

    # 7. verify_claims: valid statement passes
    ok = svc.verify_claims(
        "demo",
        [{
            "statement": "DEMO_LCN2 (RNA) is higher in inflamed UC mucosa (log2FC 3.20).",
            "gene": "DEMO_LCN2",
            "evidence_ids": [meta_id],
        }],
    )
    assert ok["all_passed"] is True
    assert ok["errors"] == []
    assert ok["claims"][0]["citations_verified"] is True
    assert ok["claims"][0]["numbers_checked"] is True
    assert ok["claims"][0]["direction_checked"] is True
    assert ok["claims"][0]["interpretation_pending_review"] is True

    # 8. verify_claims: catches fabricated citation
    bad_cite = svc.verify_claims(
        "demo",
        [{
            "statement": "DEMO_LCN2 is higher in inflamed UC mucosa.",
            "gene": "DEMO_LCN2",
            "evidence_ids": ["EV:expression_meta:deadbeef0000"],
        }],
    )
    assert bad_cite["all_passed"] is False
    assert any("nonexistent" in e for e in bad_cite["errors"])

    # 9. verify_claims: catches altered number
    bad_num = svc.verify_claims(
        "demo",
        [{
            "statement": "DEMO_LCN2 is higher in inflamed UC mucosa (log2FC 9.99).",
            "gene": "DEMO_LCN2",
            "evidence_ids": [meta_id],
        }],
    )
    assert bad_num["all_passed"] is False
    assert bad_num["claims"][0]["numbers_checked"] is False
    assert any("unmatched numbers" in e for e in bad_num["errors"])

    # 10. verify_claims: catches flipped direction
    bad_dir = svc.verify_claims(
        "demo",
        [{
            "statement": "DEMO_LCN2 is downregulated in inflamed UC mucosa (log2FC 3.20).",
            "gene": "DEMO_LCN2",
            "evidence_ids": [meta_id],
        }],
    )
    assert bad_dir["all_passed"] is False
    assert bad_dir["claims"][0]["direction_checked"] is False
    assert any("direction contradiction" in e for e in bad_dir["errors"])


def test_mcp_version_isolation_and_readonly_enforcement(tmp_path: Path):
    pm = PackageManager(home=tmp_path)
    pm.install("demo", version="1.0.0")
    pm.install("demo", version="1.1.0")
    svc = AtlasMCPService(home=tmp_path)

    c10 = svc.list_cohorts("demo", version="1.0.0")
    c11 = svc.list_cohorts("demo", version="1.1.0")
    assert c10["count"] == 3
    assert c11["count"] == 4

    # Citation unique to 1.1.0 must fail verification when checked against 1.0.0
    ev_v11_only = next(
        c["evidence_id"] for c in c11["cohorts"]
        if c["props"].get("cohort") == "DEMO_COHORT_D"
    )
    chk_v10 = svc.verify_claims(
        "demo",
        [{"statement": "DEMO_COHORT_D is included.", "gene": None, "evidence_ids": [ev_v11_only]}],
        version="1.0.0",
    )
    assert chk_v10["all_passed"] is False

    # Underlying SQLite remains strictly read-only
    with pm.open_store("demo", version="1.0.0") as st:
        with pytest.raises(sqlite3.OperationalError):
            st.conn.execute("DELETE FROM evidence")


def test_mcp_server_registration_and_client_configs(tmp_path: Path, capsys):
    pm = PackageManager(home=tmp_path)
    pm.install("demo", version="1.0.0")

    server = build_mcp_server(home=tmp_path)
    # Verify FastMCP registered the 8 read-only + verification tools and 2 prompts (Factory tools retired in M45)
    tool_names = set(server._tool_manager._tools.keys())
    assert {
        "list_atlases",
        "list_cohorts",
        "explore_gene",
        "search_evidence",
        "get_evidence",
        "plot_data_gene",
        "numeric_annotation",
        "verify_claims",
    } == tool_names
    prompt_names = set(server._prompt_manager._prompts.keys())
    assert {"verified_atlas_answer", "atlas_with_literature"} == prompt_names

    # Verify two-block separation between frozen atlas evidence and external live literature
    p_verified = server._prompt_manager._prompts["verified_atlas_answer"].fn(
        atlas_id="demo", question="What does DEMO_LCN2 show?"
    )
    assert "## 1. Verified Atlas Evidence" in p_verified
    assert "## 2. External Literature & Web Context (Outside Frozen Atlas)" in p_verified
    assert "NEVER mix external papers" in p_verified

    p_hybrid = server._prompt_manager._prompts["atlas_with_literature"].fn(
        atlas_id="demo", question="What does DEMO_LCN2 show?"
    )
    assert "Stage 1" in p_hybrid and "Stage 2" in p_hybrid
    assert "not deterministically verified" in p_hybrid
    assert "PubMed" in p_hybrid and "bioRxiv" in p_hybrid

    for client in ("claude-desktop", "claude-code", "antigravity", "generic"):
        cfg = render_mcp_config(client=client, home=tmp_path)
        parsed = json.loads(cfg)
        entry = parsed["mcpServers"]["colitis-atlas"]
        assert entry["env"]["ATLAS_HOME"] == str(tmp_path.resolve()) and entry["env"]["PYTHONUNBUFFERED"] == "1"
        assert entry["args"] == ["-m", "ucatlas.atlas_app.mcp_server"] and Path(entry["command"]).is_absolute()
        assert (entry.get("type") == "stdio") == (client == "claude-code")
        legacy = json.loads(render_mcp_config(client=client, home=tmp_path, server_name="agentic-atlas"))       # the name of earlier configurations still works
        assert list(legacy["mcpServers"]) == ["agentic-atlas"]

    codex_cfg = render_mcp_config(client="codex", home=tmp_path)
    toml = tomllib.loads(codex_cfg)["mcp_servers"]["colitis_atlas"]
    assert toml["startup_timeout_sec"] == 30 and toml["args"] == ["-m", "ucatlas.atlas_app.mcp_server"] and toml["env"]["ATLAS_HOME"] == str(tmp_path.resolve())
    assert "agentic_atlas" in tomllib.loads(render_mcp_config(client="codex", home=tmp_path, server_name="agentic-atlas"))["mcp_servers"]
    assert render_mcp_config(client="claude-code-command").startswith("claude mcp add colitis-atlas --scope user")
    assert "\\\\" not in render_mcp_config("claude-code-command") and "-e PYTHONUNBUFFERED=1 -- \"" in render_mcp_config("claude-code-command")
    with pytest.raises(ValueError):
        render_mcp_config(client="vscode")
    assert build_mcp_server(home=tmp_path)._mcp_server.name == "colitis-atlas" and build_mcp_server(home=tmp_path, server_name="agentic-atlas")._mcp_server.name == "agentic-atlas"

    rc = atlas_main(["--home", str(tmp_path), "mcp", "config", "--client", "claude-desktop"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert "colitis-atlas" in out["mcpServers"]
    assert atlas_main(["--home", str(tmp_path), "mcp", "config", "--client", "codex", "--server-name", "agentic-atlas"]) == 0
    assert tomllib.loads(capsys.readouterr().out)["mcp_servers"]["agentic_atlas"]["startup_timeout_sec"] == 30


def test_the_package_scripts_and_the_dependencies_the_atlas_app_really_uses():
    """`colitis-atlas` is an alias of `atlas`; fastapi, uvicorn and httpx (left behind when the web service was retired in M45) are not direct dependencies and nothing imports them."""
    root = Path(__file__).resolve().parents[1]
    project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert project["scripts"]["atlas"] == project["scripts"]["colitis-atlas"] == "ucatlas.atlas_app.cli:main"
    deps = " ".join(project["dependencies"]).lower()
    assert not any(name in deps for name in ("fastapi", "uvicorn", "httpx")) and "langgraph" in deps and "mcp" in deps
    import re
    code = "\n".join(p.read_text(encoding="utf-8", errors="ignore") for folder in ("src", "tests", "scripts") for p in (root / folder).rglob("*.py") if p.name != Path(__file__).name)
    assert not re.search(r"^\s*(import|from)\s+(fastapi|uvicorn|httpx)\b", code, re.M)


def test_mcp_numeric_annotation_and_structured_numeric_claims(tmp_path: Path):
    """Verify 100% deterministic numeric verification for non-log2FC metrics (log2_ratio, retained_fraction, i2, spearman_rho)."""
    from ucatlas.atlas_app.contracts import SUPPORTED_SCHEMA_VERSION
    from ucatlas.atlas_app.packages import _write_manifest
    from ucatlas.graph import GraphStore

    src = tmp_path / "src_metrics"
    src.mkdir()
    st = GraphStore(src / "kg.sqlite")
    st.add_node("GENE:SERPINB5", "Gene", "SERPINB5", symbol="SERPINB5")
    st.add_node("DISEASE:UC", "Disease", "ulcerative colitis")

    ev_prot = "EV:proteomics_de:8e8276a3179a"
    ev_comp = "EV:composition_effect:8e8276a3179a"
    ev_meta = "EV:expression_meta:8e8276a3179a"
    ev_act = "EV:disease_activity:8e8276a3179a"

    st.add_evidence(ev_prot, "proteomics_de", "DATASET:PROTEOMICS_SCHNIERS2019", date="2026-11-28",
                    gene="SERPINB5", layer="protein", log2_ratio=0.322, padj=0.0396)
    st.add_evidence(ev_comp, "composition_effect", "ANALYSIS:composition", date="2026-11-28",
                    gene="SERPINB5", layer="rna", adjusted_log2fc=2.109, adjusted_padj=1e-10, retained_fraction=0.683)
    st.add_evidence(ev_meta, "expression_meta", "DATASET:META", date="2026-11-28",
                    gene="SERPINB5", layer="rna", log2fc=3.007, padj=1.19e-30, i2=0.82, significant=True)
    st.add_evidence(ev_act, "disease_activity", "DATASET:GSE193677", date="2026-11-28",
                    gene="SERPINB5", cohort="GSE193677", spearman_rho=0.297, padj=3.4e-8)

    for eid in (ev_prot, ev_comp, ev_meta, ev_act):
        st.add_claim("GENE:SERPINB5", "associated_with", "DISEASE:UC", eid)
    st.conn.commit()
    st.conn.close()
    (src / "chunks.json").write_text("[]", encoding="utf-8")
    _write_manifest(
        src,
        {
            "atlas_id": "metrics_demo",
            "version": "1.0.0",
            "schema_version": SUPPORTED_SCHEMA_VERSION,
            "title": "Metrics Verification Fixture",
            "disease": "ulcerative colitis",
            "contrast_label": "in inflamed UC mucosa",
            "provenance": "Synthetic metric-binding test fixture",
            "license": "MIT",
            "redistributable": True,
            "exclusions": [],
            "maintainers": ["Test"],
            "language": "en",
            "report_url": None,
            "is_synthetic": True,
        },
        ["kg.sqlite", "chunks.json"],
    )

    home = tmp_path / "home"
    PackageManager(home=home).install("metrics_demo", source=src)
    svc = AtlasMCPService(home=home)

    # 1. Valid annotations for log2_ratio, retained_fraction (as %), i2, spearman_rho
    a_prot = svc.numeric_annotation("metrics_demo", ev_prot, ["log2_ratio"], "0.322", "native")
    a_comp = svc.numeric_annotation("metrics_demo", ev_comp, ["retained_fraction"], "68.3", "percent")
    a_meta = svc.numeric_annotation("metrics_demo", ev_meta, ["i2"], "0.82", "native")
    a_act = svc.numeric_annotation("metrics_demo", ev_act, ["spearman_rho"], "0.297", "native")
    assert all("annotation" in x and "numeric_claim" in x for x in (a_prot, a_comp, a_meta, a_act))

    claims = [
        {
            "statement": f"SERPINB5 protein shows modest elevation {a_prot['annotation']}.",
            "gene": "SERPINB5",
            "evidence_ids": [ev_prot],
            "numeric_claims": [a_prot["numeric_claim"]],
        },
        {
            "statement": f"SERPINB5 retains {a_comp['annotation']} of its RNA signal after composition adjustment.",
            "gene": "SERPINB5",
            "evidence_ids": [ev_comp],
            "numeric_claims": [a_comp["numeric_claim"]],
        },
        {
            "statement": f"SERPINB5 RNA meta-analysis heterogeneity is {a_meta['annotation']}.",
            "gene": "SERPINB5",
            "evidence_ids": [ev_meta],
            "numeric_claims": [a_meta["numeric_claim"]],
        },
        {
            "statement": f"SERPINB5 tracks endoscopic severity {a_act['annotation']}.",
            "gene": "SERPINB5",
            "evidence_ids": [ev_act],
            "numeric_claims": [a_act["numeric_claim"]],
        },
    ]
    res = svc.verify_claims("metrics_demo", claims)
    assert res["all_passed"] is True, res["errors"]
    assert all(c["numbers_checked"] and c["citations_verified"] for c in res["claims"])

    # 2. Rejects altered display value and nonexistent field path
    bad_val = svc.numeric_annotation("metrics_demo", ev_prot, ["log2_ratio"], "0.999", "native")
    assert "error" in bad_val and "available_fields" in bad_val

    bad_path = svc.numeric_annotation("metrics_demo", ev_prot, ["nonexistent_metric"], "0.322", "native")
    assert "error" in bad_path and "available_fields" in bad_path
