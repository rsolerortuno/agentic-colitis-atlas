"""Robustness and lifecycle tests for Ask the Atlas local packages and offline explorer."""
from collections import namedtuple
import json
from pathlib import Path
import shutil
import socket
import sqlite3

import pytest

from ucatlas.atlas_app import cli
from ucatlas.atlas_app.packages import (
    COLITIS_EXCLUDED_TYPES,
    PackageError,
    PackageManager,
    build_colitis_package,
    build_demo_package,
)
from ucatlas.atlas_app.store import ReadOnlyAtlasStore
from ucatlas.paths import GRAPH_DB, ROOT


def test_clean_install_demo_readonly_and_offline_explore(tmp_path, monkeypatch, capsys):
    home = tmp_path / "atlas_home"
    pm = PackageManager(home=home)
    info = pm.install("demo")
    assert info["atlas_id"] == "demo"
    assert info["version"] == "1.0.0"
    assert Path(info["path"]).is_relative_to(home)

    # Strict read-only SQLite enforcement
    with pm.open_store("demo") as st:
        with pytest.raises(sqlite3.OperationalError):
            st.conn.execute("DELETE FROM nodes")
        cohorts = st.list_cohorts()
        assert len(cohorts) == 3
        lcn2 = st.explore_gene("DEMO_LCN2")
        assert len(lcn2) == 2
        ev0 = st.explore_id(lcn2[0].evidence_id)
        assert ev0 is not None and ev0.atlas_version == "1.0.0"

    # Offline explorer must make ZERO network calls
    def _block_network(*args, **kwargs):
        raise AssertionError("Offline mode attempted a network call")

    monkeypatch.setattr(socket, "create_connection", _block_network)
    rc = cli.main(["--home", str(home), "explore", "--atlas", "demo", "--cohorts", "--json"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert len(out) == 3

    rc2 = cli.main(["--home", str(home), "doctor", "--json"])
    assert rc2 == 0
    doc = json.loads(capsys.readouterr().out)
    assert doc["ok"] is True and doc["offline_explorer_ready"] is True


def test_interrupted_download_corrupted_hash_bad_schema_and_disk_full(tmp_path, monkeypatch):
    home = tmp_path / "home"
    pm = PackageManager(home=home)

    # 1. Interrupted transfer (missing file declared in manifest)
    incomplete = tmp_path / "incomplete"
    build_demo_package(incomplete, version="1.0.0")
    (incomplete / "chunks.json").unlink()
    with pytest.raises(PackageError, match="missing chunks.json"):
        pm.install("demo", source=incomplete)
    assert pm.list_installed() == []

    # 2. Tampered file (SHA-256 mismatch)
    tampered = tmp_path / "tampered"
    build_demo_package(tampered, version="1.0.0")
    raw = (tampered / "chunks.json").read_bytes()
    # Same byte size, different content -> triggers SHA-256 check
    (tampered / "chunks.json").write_bytes(b" " + raw[1:])
    with pytest.raises(PackageError, match="SHA-256 mismatch"):
        pm.install("demo", source=tampered)
    assert pm.list_installed() == []

    # 3. Incompatible schema version
    bad_schema = tmp_path / "bad_schema"
    build_demo_package(bad_schema, version="1.0.0")
    mf = json.loads((bad_schema / "manifest.json").read_text(encoding="utf-8"))
    mf["schema_version"] = "9.9"
    (bad_schema / "manifest.json").write_text(json.dumps(mf), encoding="utf-8")
    with pytest.raises(PackageError, match="Incompatible schema_version"):
        pm.install("demo", source=bad_schema)

    # 4. Insufficient disk space
    Usage = namedtuple("Usage", ["total", "used", "free"])
    monkeypatch.setattr(shutil, "disk_usage", lambda _p: Usage(1000, 999, 100))
    with pytest.raises(PackageError, match="Insufficient disk space"):
        pm.install("demo")


def test_atomic_update_failed_update_preserves_active_rollback_and_isolated_remove(tmp_path):
    home = tmp_path / "home"
    pm = PackageManager(home=home)
    pm.install("demo", version="1.0.0")

    # Install a second sibling package to ensure remove is strictly scoped
    other_src = tmp_path / "other_src"
    build_demo_package(other_src, version="1.0.0")
    mf = json.loads((other_src / "manifest.json").read_text(encoding="utf-8"))
    mf["atlas_id"] = "other"
    (other_src / "manifest.json").write_text(json.dumps(mf), encoding="utf-8")
    pm.install("other", source=other_src)

    # Atomic update to 1.1.0 (adds 4th cohort)
    v11 = tmp_path / "demo_v11"
    build_demo_package(v11, version="1.1.0")
    upd = pm.update("demo", source=v11)
    assert upd["version"] == "1.1.0" and upd["previous_version"] == "1.0.0"
    with pm.open_store("demo") as st:
        assert len(st.list_cohorts()) == 4

    # Failed update to corrupted 1.2.0 must keep 1.1.0 active and clean
    v12_bad = tmp_path / "demo_v12_bad"
    build_demo_package(v12_bad, version="1.2.0")
    (v12_bad / "kg.sqlite").write_bytes(b"corrupt")
    with pytest.raises(PackageError):
        pm.update("demo", source=v12_bad)
    with pm.open_store("demo") as st:
        assert st.manifest.version == "1.1.0"

    # Reversible rollback to 1.0.0
    rb = pm.rollback("demo")
    assert rb["active_version"] == "1.0.0" and rb["reverted_from"] == "1.1.0"
    with pm.open_store("demo") as st:
        assert len(st.list_cohorts()) == 3

    # Reinstall & isolated remove
    pm.install("demo", version="1.0.0")
    rem = pm.remove("demo")
    assert rem["removed"] is True
    assert [p["atlas_id"] for p in pm.list_installed()] == ["other"]
    assert pm.doctor()["ok"] is True


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="local colitis kg.sqlite not present")
def test_authorized_colitis_package_export_and_exclusions(tmp_path):
    home = tmp_path / "home"
    pm = PackageManager(home=home)
    info = pm.install("colitis", source_kg=GRAPH_DB, version="2026.11.28")
    assert info["atlas_id"] == "colitis"
    assert info["total_bytes"] > 0
    assert pm.doctor()["ok"] is True

    with pm.open_store("colitis") as st:
        stats = st.stats()
        assert stats["evidence"] > 1000
        # Verify excluded third-party types are completely absent
        present_types = set(stats["evidence_by_type"].keys())
        assert not (present_types & COLITIS_EXCLUDED_TYPES)
        # Verify AQP8 lookup works offline
        aqp8 = st.explore_gene("AQP8")
        assert len(aqp8) >= 1

def _zip_of(folder, zpath, extra=None):
    import zipfile
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(folder.iterdir()):
            zf.write(f, f.name)
        for name, data in (extra or {}).items():
            zf.writestr(name, data)
    return zpath


def test_a_downloaded_package_zip_installs_like_a_folder_and_an_unsafe_or_altered_zip_changes_nothing(tmp_path):
    home = tmp_path / "home"
    src = tmp_path / "src"
    build_demo_package(src, version="2.0.0")
    pm = PackageManager(home=home)
    assert pm.install("demo", source=_zip_of(src, tmp_path / "ok.zip"))["version"] == "2.0.0"
    assert PackageManager.verify_package_dir(home / "packages" / "demo" / "2.0.0").version == "2.0.0" and not list(home.glob(".unzip-*")) and not list(home.glob(".staging-*"))
    with pytest.raises(PackageError, match="Unsafe name"):
        pm.install("demo", source=_zip_of(src, tmp_path / "slip.zip", {"../evil.txt": "x"}))
    (tmp_path / "plain.zip").write_text("not a zip", encoding="utf-8")
    with pytest.raises(PackageError, match="Not a zip"):
        pm.install("demo", source=tmp_path / "plain.zip")
    bad = tmp_path / "bad"
    shutil.copytree(src, bad)
    (bad / "chunks.json").write_text("[]", encoding="utf-8")                           # altered after the manifest was written
    with pytest.raises(PackageError):
        pm.install("demo", source=_zip_of(bad, tmp_path / "bad.zip"))
    assert not list(home.glob(".unzip-*")) and not list(home.glob(".staging-*")) and pm.list_installed()[0]["active_version"] == "2.0.0"

def test_the_published_package_registry_matches_what_the_readme_and_the_guide_say():
    """reproducibility/atlas_package_release.json names the release asset; the README and the setup guide must give the same URL and SHA-256."""
    import re
    reg = json.loads((ROOT / "reproducibility" / "atlas_package_release.json").read_text(encoding="utf-8"))
    assert re.fullmatch(r"[0-9a-f]{64}", reg["asset_sha256"]) and reg["redistributable"] is True and {"kg.sqlite", "chunks.json"} <= set(reg["files_sha256"])
    assert reg["url"] == f"https://github.com/rsolerortuno/agentic-colitis-atlas/releases/download/{reg['release_tag']}/{reg['asset']}"
    assert not set(reg["excluded_evidence_types"]) & {"omics_de"}
    for doc in ("README.md", "docs/mcp-setup.md"):
        text = (ROOT / doc).read_text(encoding="utf-8")
        assert reg["url"] in text and reg["asset_sha256"] in text.lower(), doc


def test_the_package_carries_the_unambiguous_hgnc_aliases_of_its_genes(tmp_path):
    """aliases.json lets a standalone zip resolve an old symbol with no repository: only aliases that name one gene of the graph, and are not approved for another gene, are written."""
    from ucatlas.atlas_app.packages import hgnc_aliases
    from ucatlas.graph import GraphStore
    table = tmp_path / "hgnc.txt"
    table.write_text("symbol\talias_symbol\tprev_symbol\\nCXCL8\t\tIL8|3-10C\\nXYZ1\tAMB|ONLY1\t\\nXYZ2\tAMB\t\\nGENEB\t\tXYZ1\\nNOTINGRAPH\tNIG1\t\\n".replace("\\n", "\n"), encoding="utf-8")
    st = GraphStore(tmp_path / "kg.sqlite")
    for g in ("CXCL8", "XYZ1", "XYZ2", "GENEB"):
        st.add_node(f"GENE:{g}", "Gene", g)
    st.conn.commit()
    st.conn.close()
    got = hgnc_aliases(tmp_path / "kg.sqlite", table)
    assert got == {"3-10C": "CXCL8", "IL8": "CXCL8", "ONLY1": "XYZ1"}      # AMB names two genes, XYZ1 is itself approved, NIG1 belongs to a gene that is not in the graph
