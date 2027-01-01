import pytest
import pyarrow as pa
import pyarrow.parquet as pq
from ucatlas.compare_rebuild import compare, report


def test_table_changes(tmp_path):
    a, b = tmp_path / "a.parquet", tmp_path / "b.parquet"
    pq.write_table(pa.table({"x": [None, 1.]}), a)
    assert compare(a, b)[0] == "absent"
    pq.write_table(pa.table({"x": [None, 1. + 1e-12]}), b)
    assert compare(a, b)[0] == "within_tolerance"
    pq.write_table(pa.table({"x": [0., 1.]}), b)
    assert compare(a, b)[0] == "review_values_or_order"
    pq.write_table(pa.table({"x": [1.]}), b)
    assert compare(a, b)[0] == "row_count_changed"
    with pytest.raises(ValueError):
        report(tmp_path, tmp_path, tmp_path / "out.csv")


def test_restore(tmp_path):
    from ucatlas.restore_snapshot import restore, rep
    source = tmp_path / "source"
    source.mkdir()
    dest = tmp_path / "destination"
    f = source / "file"
    f.write_bytes(b"frozen")
    pins = {"file": rep.sha256(f)}
    assert restore(source, dest, pins) == 1
    assert restore(source, dest, pins) == 0
    (dest/"file").write_bytes(b"changed")
    with pytest.raises(ValueError):
        restore(source, dest, pins)
    assert (dest/"file").read_bytes() == b"changed"
    with pytest.raises(ValueError):
        restore(source, dest, {"../file": "bad"})


def test_absent_literature_fails_before_cleanup(tmp_path, monkeypatch):
    from ucatlas import restore_snapshot as m
    monkeypatch.setattr(m, "DATA", tmp_path)
    monkeypatch.setattr(m, "corpus_inventory", lambda: {"literature/pubtator/1.json": "bad"})
    with pytest.raises(ValueError, match="pubtator"):
        m.verify_corpus()
