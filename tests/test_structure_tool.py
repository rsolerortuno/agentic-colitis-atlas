"""The structure tool of the colitis cell server (B19-P3): AlphaFold pockets for the 87 modelled proteins.

The wiring tests need no data; the record tests read the v4 graph (git-ignored) and skip in a clean clone."""
import re

import pytest

from ucatlas.paths import GRAPH_DB, ROOT

HAVE = GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0
needs_graph = pytest.mark.skipif(not HAVE, reason="needs the v4 graph")


def test_the_tool_is_defined_and_the_cells_agent_may_call_it():
    server = (ROOT / "src" / "ucatlas" / "mcp_servers" / "cell.py").read_text(encoding="utf-8")
    assert "structure_pockets" in re.findall(r"@mcp\.tool\([^)]*\)\s*\n\s*def\s+(\w+)", server)
    agent = (ROOT / ".claude" / "agents" / "agente-celular.md").read_text(encoding="utf-8")
    assert "mcp__cell-mcp__structure_pockets" in agent and "predicted monomer" in agent


@needs_graph
def test_a_modelled_protein_returns_its_record_and_an_unmodelled_gene_says_so():
    from ucatlas.mcp_servers.cell import structure_pockets
    from ucatlas.mcp_servers.common import store
    r = structure_pockets("CXCR2")
    assert r["evidence_id"].startswith("EV:protein_structure:") and r["gene"] == "CXCR2"
    assert 0 < r["mean_plddt"] <= 100 and r["pockets"] and r["pockets"][0]["rank"] == 1
    assert "not a binding prediction" in r["interpretation"]
    assert store().check_evidence_ids([r["evidence_id"]])["invalid"] == []
    miss = structure_pockets("ZZZ_NOT_A_GENE")
    assert "message" in miss and "evidence_id" not in miss
