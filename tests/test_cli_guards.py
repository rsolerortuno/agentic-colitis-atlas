"""Unit tests for ucatlas run-all safety guards (--dry-run, --force/--yes, --keep)."""
import pytest

from ucatlas import cli


def test_dry_run_does_not_delete_existing_files(tmp_path, monkeypatch):
    proc = tmp_path / "processed"
    proc.mkdir()
    keep_file = proc / "sc_pseudobulk.parquet"
    drop_file = proc / "meta.parquet"
    graph_db = tmp_path / "kg.sqlite"
    keep_file.write_bytes(b"keep")
    drop_file.write_bytes(b"drop")
    graph_db.write_bytes(b"sqlite")

    monkeypatch.setattr(cli, "PROCESSED", proc)
    monkeypatch.setattr(cli, "GRAPH_DB", graph_db)

    res = cli.run_all(clean=True, dry_run=True, force=False)
    assert res["dry_run"] is True
    assert str(graph_db) in res["would_remove_graph"]
    assert "meta.parquet" in res["would_remove_processed"]
    assert "sc_pseudobulk.parquet" in res["would_keep_processed"]
    assert keep_file.exists() and drop_file.exists() and graph_db.exists()


def test_clean_without_force_refuses_to_delete_existing_outputs(tmp_path, monkeypatch):
    proc = tmp_path / "processed"
    proc.mkdir()
    drop_file = proc / "meta.parquet"
    graph_db = tmp_path / "kg.sqlite"
    drop_file.write_bytes(b"drop")
    graph_db.write_bytes(b"sqlite")

    monkeypatch.setattr(cli, "PROCESSED", proc)
    monkeypatch.setattr(cli, "GRAPH_DB", graph_db)

    with pytest.raises(SystemExit, match="--force"):
        cli.run_all(clean=True, dry_run=False, force=False)
    assert drop_file.exists() and graph_db.exists()


def test_main_cli_dry_run_and_guard(tmp_path, monkeypatch):
    proc = tmp_path / "processed"
    proc.mkdir()
    (proc / "meta.parquet").write_bytes(b"x")
    graph_db = tmp_path / "kg.sqlite"
    graph_db.write_bytes(b"g")

    monkeypatch.setattr(cli, "PROCESSED", proc)
    monkeypatch.setattr(cli, "GRAPH_DB", graph_db)

    cli.main(["run-all", "--dry-run"])
    assert (proc / "meta.parquet").exists() and graph_db.exists()

    with pytest.raises(SystemExit, match="--force"):
        cli.main(["run-all"])
    assert (proc / "meta.parquet").exists() and graph_db.exists()
