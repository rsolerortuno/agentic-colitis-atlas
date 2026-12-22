"""Automated tests for the universal read-only MCP server (`atlas mcp`) and config generator."""
from __future__ import annotations

import json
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
    # Verify FastMCP registered all 7 tools and the verified_atlas_answer prompt
    tool_names = set(server._tool_manager._tools.keys())
    assert {
        "list_atlases",
        "list_cohorts",
        "explore_gene",
        "search_evidence",
        "get_evidence",
        "plot_data_gene",
        "verify_claims",
    }.issubset(tool_names)
    prompt_names = set(server._prompt_manager._prompts.keys())
    assert "verified_atlas_answer" in prompt_names

    for client in ("claude-desktop", "claude-code", "antigravity", "generic"):
        cfg = render_mcp_config(client=client, home=tmp_path)
        parsed = json.loads(cfg)
        assert "agentic-atlas" in parsed["mcpServers"]
        assert parsed["mcpServers"]["agentic-atlas"]["env"]["ATLAS_HOME"] == str(tmp_path.resolve())

    codex_cfg = render_mcp_config(client="codex", home=tmp_path)
    assert "[mcp_servers.agentic_atlas]" in codex_cfg
    assert "ucatlas.atlas_app.mcp_server" in codex_cfg

    rc = atlas_main(["--home", str(tmp_path), "mcp", "config", "--client", "claude-desktop"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert "agentic-atlas" in out["mcpServers"]
