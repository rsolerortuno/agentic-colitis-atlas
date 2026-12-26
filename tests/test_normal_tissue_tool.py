"""The normal-tissue protein tool of the colitis expression server (B19-P3): the GTEx proteome records of the v4 graph.

The wiring test needs no data; the record test reads the v4 graph (git-ignored) and skips in a clean clone."""
import re

import pytest

from ucatlas.paths import GRAPH_DB, ROOT

needs_graph = pytest.mark.skipif(not (GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0), reason="needs the v4 graph")


def test_the_tool_is_defined_and_the_expression_agent_may_call_it():
    server = (ROOT / "src" / "ucatlas" / "mcp_servers" / "expression.py").read_text(encoding="utf-8")
    assert "normal_tissue_protein" in re.findall(r"@mcp\.tool\([^)]*\)\s*\n\s*def\s+(\w+)", server)
    agent = (ROOT / ".claude" / "agents" / "agente-expresion.md").read_text(encoding="utf-8")
    assert "mcp__expression-mcp__normal_tissue_protein" in agent and "vital organs" in agent


@needs_graph
def test_a_gene_returns_its_record_and_an_unknown_gene_says_so():
    from ucatlas.mcp_servers.common import store
    from ucatlas.mcp_servers.expression import normal_tissue_protein
    r = normal_tissue_protein("TSPAN6")
    assert r["evidence_id"].startswith("EV:normal_tissue_proteome:") and r["gene"] == "TSPAN6"
    assert {"vital_organs_where_detected", "highest_tissue_specificity_score", "tissue_enriched"} <= set(r)
    assert store().check_evidence_ids([r["evidence_id"]])["invalid"] == []
    miss = normal_tissue_protein("ZZZ_NOT_A_GENE")
    assert "message" in miss and "evidence_id" not in miss
