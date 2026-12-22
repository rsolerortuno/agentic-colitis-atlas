"""Tests for the FastAPI web service (`atlas serve`), endpoints, isolation, Plotly data, and CLI equivalence."""
from __future__ import annotations

import json
from pathlib import Path

from fastapi.testclient import TestClient

from ucatlas.atlas_app import PackageManager, QuestionRequest, ask_atlas
from ucatlas.atlas_app.api import create_app
from ucatlas.atlas_app.cli import main as atlas_main
from ucatlas.atlas_app.store import sha256_file


def test_api_health_ready_atlases_and_public_only(tmp_path: Path):
    # Empty home -> /health=200 but /ready=503
    app_empty = create_app(home=tmp_path)
    c_empty = TestClient(app_empty)
    assert c_empty.get("/health").status_code == 200
    assert c_empty.get("/ready").status_code == 503

    # Install demo (redistributable=True)
    pm = PackageManager(home=tmp_path)
    pm.install("demo", version="1.0.0")

    app = create_app(home=tmp_path, public_only=True)
    client = TestClient(app)
    assert client.get("/").status_code == 200
    assert "Ask the Atlas" in client.get("/").text
    r_ready = client.get("/ready")
    assert r_ready.status_code == 200 and r_ready.json()["ready"] is True

    r_atl = client.get("/v1/atlases")
    assert r_atl.status_code == 200
    assert r_atl.json()["count"] == 1
    assert r_atl.json()["atlases"][0]["atlas_id"] == "demo"


def test_api_ask_equivalence_with_cli_and_service_plus_byok_guard(tmp_path: Path, capsys):
    pm = PackageManager(home=tmp_path)
    pm.install("demo", version="1.0.0")
    client = TestClient(create_app(home=tmp_path))

    q = "What is the log2FC of DEMO_LCN2 in ulcerative colitis?"
    r_api = client.post("/v1/ask", json={"question": q, "atlas_id": "demo", "version": "1.0.0"})
    assert r_api.status_code == 200
    api_body = r_api.json()

    svc_resp = ask_atlas(QuestionRequest(question=q, atlas_id="demo", version="1.0.0"), home=tmp_path)
    assert atlas_main(["--home", str(tmp_path), "ask", q, "--atlas", "demo", "--version", "1.0.0", "--json"]) == 0
    cli_body = json.loads(capsys.readouterr().out)

    # Exact functional equivalence across API, CLI, and Python service
    assert api_body["status"] == svc_resp.status == cli_body["status"] == "answered"
    assert api_body["answer"] == svc_resp.answer == cli_body["answer"]
    assert [c["evidence_id"] for c in api_body["citations"]] == [c.evidence_id for c in svc_resp.citations] == [c["evidence_id"] for c in cli_body["citations"]]

    # Evidence lookup endpoint works for valid ID and returns 404 for nonexistent/cross-atlas ID
    ev_id = api_body["citations"][0]["evidence_id"]
    r_ev = client.get(f"/v1/evidence/demo/{ev_id}", params={"version": "1.0.0"})
    assert r_ev.status_code == 200
    assert r_ev.json()["evidence_id"] == ev_id
    assert client.get("/v1/evidence/demo/EV:omics_de:000000000000").status_code == 404

    # Plot endpoint returns structured series + spatial/single_cell lists
    r_plot = client.get("/v1/plot/demo/DEMO_LCN2", params={"version": "1.0.0"})
    assert r_plot.status_code == 200
    pdata = r_plot.json()
    assert pdata["found"] is True
    assert len(pdata["expression_by_cohort"]) == 2
    assert "spatial" in pdata and "single_cell" in pdata and "optional_assets" in pdata

    # BYOK remote API blocked with 403 when allow_remote is False
    r_blocked = client.post(
        "/v1/ask",
        json={
            "question": q,
            "atlas_id": "demo",
            "provider": "api",
            "allow_remote": False,
            "byok_api_key": "sk-test-fake",
        },
    )
    assert r_blocked.status_code == 403

    # Voluntary structured feedback accepted; free-text extra field rejected (422)
    r_fb = client.post("/v1/feedback", json={"query_id": api_body["query_id"], "rating": "up", "category": "citation_quality"})
    assert r_fb.status_code == 200
    assert r_fb.json()["recorded"] is True

    r_fb_bad = client.post(
        "/v1/feedback",
        json={"query_id": api_body["query_id"], "rating": "up", "comment": "free text must be rejected"},
    )
    assert r_fb_bad.status_code == 422


def test_optional_lightweight_coordinate_asset_loading(tmp_path: Path):
    """Verify optional_assets (e.g. lightweight spatial coordinates JSON) load safely into plot_data_for_gene."""
    pm = PackageManager(home=tmp_path)
    info = pm.install("demo", version="1.0.0")
    pkg_dir = Path(info["path"])

    asset_file = pkg_dir / "spatial_coords.json"
    asset_file.write_text(json.dumps({"DEMO_LCN2": [{"x": 10.0, "y": 20.0, "expr": 3.2}]}), encoding="utf-8")

    mp = pkg_dir / "manifest.json"
    mdata = json.loads(mp.read_text(encoding="utf-8"))
    mdata["optional_assets"] = [
        {"filename": "spatial_coords.json", "sha256": sha256_file(asset_file), "bytes": asset_file.stat().st_size}
    ]
    mp.write_text(json.dumps(mdata, indent=2), encoding="utf-8")

    with pm.open_store("demo", version="1.0.0") as st:
        plot = st.plot_data_for_gene("DEMO_LCN2")
        assert "spatial_coords.json" in plot["optional_assets"]
        assert plot["optional_assets"]["spatial_coords.json"][0]["expr"] == 3.2
