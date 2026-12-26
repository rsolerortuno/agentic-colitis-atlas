"""Blinding at the server boundary (AuditedServer in mcp_servers/common.py) and the scrubbing of hyphen and underscore compounds.

Found on 2026-12-26 by a probe that called every MCP tool with the opaque id of a gene: the message for a gene without data and the title of a
paper ('the SERPINB5-mediated pathway') still carried the real symbol (docs/epistemic-blinding.md, section 8)."""
import importlib
import inspect
import json
import re
from pathlib import Path

import pytest

from ucatlas.blinding import Blinder, build_blinding_map
from ucatlas.mcp_servers import common
from ucatlas.paths import RAW, ROOT

SERVERS = ("expression", "cell", "pathway", "external", "kg")
GENES = ["CXCL8", "CXCR2", "SERPINB5", "IL12B", "NDUFA4L2", "JAK2", "CD274"]


def offline_map(tmp_path: Path, **kw):
    return build_blinding_map(seed=42, out_path=tmp_path / "map.json", hgnc_path=tmp_path / "missing_hgnc.txt", extra_genes=GENES, **kw)


@pytest.mark.parametrize("server", SERVERS)
def test_every_tool_of_every_server_is_wrapped(server):
    module = importlib.import_module(f"ucatlas.mcp_servers.{server}")
    registered = module.mcp._tool_manager.list_tools()
    declared = len(re.findall(r"^@mcp\.tool\(\)", (ROOT / "src" / "ucatlas" / "mcp_servers" / f"{server}.py").read_text(encoding="utf-8"), re.M))
    assert len(registered) == declared > 0
    assert all(getattr(t.fn, "__wrapped__", None) is not None for t in registered), [t.name for t in registered if not hasattr(t.fn, "__wrapped__")]


def test_with_the_variable_unset_a_tool_returns_the_very_object(monkeypatch):
    monkeypatch.delenv("ATLAS_BLINDING_MAP", raising=False)
    server = common.AuditedServer("probe")
    payload = {"gene": "CXCL8", "log2fc": 3.4, "message": "CXCL8 and IL8 unchanged when blinding is off"}

    @server.tool()
    def probe():
        return payload

    assert probe() is payload


def test_a_reply_that_never_went_through_clean_is_blinded_too(tmp_path: Path, monkeypatch):
    offline_map(tmp_path)
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(tmp_path / "map.json"))
    opaque = json.loads((tmp_path / "map.json").read_text(encoding="utf-8"))["gene_to_opaque"]["CXCL8"]
    server = common.AuditedServer("probe")

    @server.tool()
    def probe(gene: str):
        g = common.canonical_gene(gene)                       # the tool works on the real symbol, as every tool does
        return {"gene": g, "message": "not among the top 1999 Open Targets associations for ulcerative colitis",
                "title": "Trichostatin A ameliorates colitis via the SERPINB5-mediated pathway", "evidence_id": "EV:omics_de:abcdef123456"}

    reply = probe(opaque)
    blob = json.dumps(reply)
    assert reply["gene"] == opaque and "CXCL8" not in blob and "SERPINB5" not in blob
    assert reply["evidence_id"] == "EV:omics_de:abcdef123456"


def test_hyphen_and_underscore_compounds_are_scrubbed_part_by_part(tmp_path: Path):
    blinder = Blinder(offline_map(tmp_path))
    for text, gone in (("the SERPINB5-mediated pathway", "SERPINB5"), ("entry IL12B_HUMAN", "IL12B"), ("a CXCL8-high neutrophil", "CXCL8"),
                       ("IL8-induced signalling", "IL8")):
        out = blinder.blind_text(text)
        assert gone.lower() not in out.lower() and "GENE_" in out, (text, out)
    assert blinder.blind_text("non-inflamed T-cell score_total") == "non-inflamed T-cell score_total"


def test_blinding_twice_gives_what_blinding_once_gives(tmp_path: Path):
    blinder = Blinder(offline_map(tmp_path, blind_drugs=True, include_gene_family=True))
    payload = {"gene": "IL8", "drug": "infliximab", "summary": "CXCL8-driven; IL12B_HUMAN; infliximab and PD-L1 [EV:omics_de:abcdef123456]",
               "arms": {"infliximab": {"diff": 0.4}}, "url": "https://platform.opentargets.org/drug/CHEMBL1202"}
    once = blinder.blind_obj(payload)
    assert blinder.blind_obj(once) == once


@pytest.mark.skipif(not (RAW / "hgnc_complete_set.txt").exists(), reason="needs the HGNC table")
@pytest.mark.parametrize("server", SERVERS)
def test_no_tool_shows_the_real_symbol_of_a_gene(server, tmp_path: Path, monkeypatch):
    """The probe of 2026-12-26: a gene with no record anywhere (OR1A1) and a candidate whose papers name it in a compound (SERPINB5)."""
    payload = build_blinding_map(seed=42, out_path=tmp_path / "map.json")
    monkeypatch.setenv("ATLAS_BLINDING_MAP", str(tmp_path / "map.json"))
    mod = importlib.import_module(f"ucatlas.mcp_servers.{server}")
    leaks = []
    for tool in mod.mcp._tool_manager.list_tools():
        params = inspect.signature(tool.fn).parameters
        gene_param = next((p for p in ("gene", "entity", "symbol") if p in params), None)
        if gene_param is None or any(v.default is inspect.Parameter.empty for k, v in params.items() if k != gene_param):
            continue
        for probe in ("OR1A1", "SERPINB5", "IL6"):
            try:
                reply = json.dumps(tool.fn(**{gene_param: payload["gene_to_opaque"][probe]}), default=str)
            except Exception:                                      # the data of this tool is not in this workspace: nothing to leak
                continue
            if re.search(rf"(?<![A-Za-z0-9]){probe}(?![A-Za-z0-9])", reply):
                leaks.append((tool.name, probe))
    assert leaks == []
