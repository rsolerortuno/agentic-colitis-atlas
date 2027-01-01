import hashlib

import pandas as pd
import pytest

from ucatlas import network_refs as refs


def test_snapshot_is_complete_and_verified_before_use(tmp_path, monkeypatch):
    monkeypatch.setattr(refs, "RAW", tmp_path)
    df = pd.DataFrame({"gene": ["A"]})
    digest = hashlib.sha256(df.to_parquet()).hexdigest()
    monkeypatch.setattr(refs, "PINS", {"one": digest, "two": digest})
    original = refs.network
    monkeypatch.setattr(refs, "network", lambda name, live=False: df if live else original(name))
    with pytest.raises(FileNotFoundError):
        refs.verify_networks()
    refs.fetch()
    refs.fetch()
    pd.testing.assert_frame_equal(original("one"), df)
    folder = tmp_path / "extra/replay"
    (folder / "two.parquet").write_bytes(b"bad")
    with pytest.raises(ValueError, match="Unverified"):
        refs.verify_networks()
    (folder / "two.parquet").unlink()
    with pytest.raises(FileNotFoundError):
        refs.fetch()


def test_no_partial_publication(tmp_path, monkeypatch):
    monkeypatch.setattr(refs, "RAW", tmp_path)
    monkeypatch.setattr(refs, "PINS", {"one": "changed"})
    monkeypatch.setattr(refs, "network", lambda *a, **kw: pd.DataFrame({"gene": ["A"]}))
    with pytest.raises(ValueError, match="changed"):
        refs.fetch()
    assert not (tmp_path / "extra/replay").exists()
