import json
from scripts.b18_codex import command, collect


def test_transport():
    cmd = command("omics-agent", "sample", True)
    assert "gpt-6.2-sol" in cmd
    assert "mcp_servers.cell-mcp.enabled=false" in cmd
    assert any("enabled_tools" in field and "meta_analysis" in field for field in cmd)
    assert sum(x.endswith(".enabled=false") for x in command("synthesis", "sample")) == 5
    assert "gpt-6.3-astra" in command("single", "sample")


def test_audit_translation(tmp_path):
    raw = tmp_path / "events"
    output = tmp_path / "calls.jsonl"
    item = dict(type="mcp_tool_call", id="a", server="kg-mcp", tool="neighbors",
                result={"content": [{"type":"text", "text":"GENE_00014"}]})
    raw.write_text(json.dumps(dict(type="item.completed", item=item)))
    assert collect(raw, output)["tool_replies"] == 1
    assert json.loads(output.read_text())["message"]["content"][1]["content"] == item["result"]["content"]
