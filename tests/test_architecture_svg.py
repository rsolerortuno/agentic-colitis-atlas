"""The architecture picture is generated from the repository: the agents, servers and tools of the code and the tabs of the committed report."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _generator():
    spec = importlib.util.spec_from_file_location("make_architecture_svg", ROOT / "scripts" / "make_architecture_svg.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_picture_is_what_the_repository_produces():
    mod = _generator()
    pkg = "ccrcc" if (ROOT / "src" / "ccrcc").exists() else "colitis"
    committed = (ROOT / "assets" / "architecture.svg").read_text(encoding="utf-8")
    assert committed == mod.build(ROOT, pkg), "the agents, servers, tools or tabs changed: uv run python scripts/make_architecture_svg.py"


def test_the_picture_names_every_specialist_agent_and_server_of_the_code():
    mod = _generator()
    inv = mod._load_inventory(ROOT)
    svg = (ROOT / "assets" / "architecture.svg").read_text(encoding="utf-8")
    for a, info in inv["agents"].items():
        name = mod.AGENT_NAMES.get(a) if info["writes"] else mod.ROLE_NAMES.get(a)
        assert name and all(w in svg for w in name.replace("&", "&amp;").split()), a                 # a long name is wrapped over two lines
    specialist = {k: v for k, v in inv["servers"].items() if v["tools"] is not None}
    assert f"MCP servers: {len(specialist)} servers, {sum(len(v['tools']) for v in specialist.values())} read-only tools" in svg


def test_the_committed_report_embeds_the_current_picture():
    """The README, the guide and the overview of the interactive report show assets/architecture.png: when it changes, render the report again."""
    import base64
    report = next((ROOT / "reports").glob("*_report.html"))
    png = base64.b64encode((ROOT / "assets" / "architecture.png").read_bytes()).decode()
    assert f"data:image/png;base64,{png}" in report.read_text(encoding="utf-8"), "render the report again (scripts/render.py) and commit it: it embeds an older picture"


def test_the_picture_numbers_match_the_committed_json_and_csv_artifacts():
    """The measured figures written into the architecture picture specification must match the committed JSON/CSV artifacts."""
    import csv
    import json

    mod = _generator()
    spec = mod.ATLASES["colitis"]
    vf = json.loads((ROOT / "runs" / "2026-12-26_v2decision1c" / "verification_final.json").read_text(encoding="utf-8"))
    cc = json.loads((ROOT / "evals" / "block13" / "2026-12-26_v2decision1c_claim_check.json").read_text(encoding="utf-8"))
    n_stmt = vf["statements"]
    n_drop = vf.get("dropped_before_assembly", vf["unsupported"])
    n_claims = cc["claims"]
    n_flag = cc["claims_contradicted"] + cc["claims_not_in_evidence"]
    assert f"none of {n_stmt} statements flagged, {n_drop} specialist findings dropped before assembly" in spec["verifier"]
    assert f"{n_flag} of {n_claims} claims unsupported" in spec["verifier"]
    with (ROOT / "evals" / "heldout_v4" / "results" / "heldout_v4_summary.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    rho = {(r["contrast"], r["comparator"]): float(r["value"]) for r in rows if r["scale"] == "1" and r["metric"] == "spearman_rho"}
    assert f"{rho[('U1', 'meta_log2fc')]:.2f}" in spec["heldout"]
    assert f"{rho[('U4', 'meta_log2fc')]:.2f}" in spec["heldout"]
    # Pin SHA-256 of the visually audited illustrated PNG so any silent pixel edit requires re-auditing its numbers
    import hashlib
    png_sha = hashlib.sha256((ROOT / "assets" / "architecture.png").read_bytes()).hexdigest()
    assert png_sha == "1e0a5a29c6e64e10917f715ed9dc5fbf0f12146a77c53ca7d0d2c3d6c0092c19"
