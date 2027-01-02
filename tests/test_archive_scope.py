import json
import os

import pandas as pd
import pytest

from ucatlas import cli, runs, safety, mr


@pytest.mark.parametrize("old", [None, "another"])
def test_explicit_run_reaches_nested_readers_even_on_failure(monkeypatch, tmp_path, old):
    monkeypatch.setattr(runs, "RUNS", tmp_path)
    (tmp_path / "chosen").mkdir()
    if old is None:
        monkeypatch.delenv("ATLAS_RUN_DIR", raising=False)
    else:
        monkeypatch.setenv("ATLAS_RUN_DIR", old)

    def simulate(*args):
        assert runs.current_run() == tmp_path / "chosen"
        raise RuntimeError("interrupted")

    monkeypatch.setattr(cli, "_run_all", simulate)
    with pytest.raises(RuntimeError, match="interrupted"):
        cli.run_all(run_name="chosen")
    assert os.getenv("ATLAS_RUN_DIR") == old
    with pytest.raises(ValueError):
        cli.run_all(run_name="absent")
    assert not (tmp_path / "absent").exists()


def test_phewas_cached_and_standalone_match(monkeypatch, tmp_path):
    monkeypatch.setattr(safety, "PROCESSED", tmp_path)
    monkeypatch.setattr(mr, "COLOC_CACHE", tmp_path / "data.json")
    pd.DataFrame({"gene": ["A", "A"], "studyLocusId": ["hit", "missing"]}).to_parquet(
        tmp_path / "mr_instruments.parquet")
    row = {"h4": .88, "otherStudyLocus": {"study": {"traitFromSource": "test"}}}
    cache = {"hit": {"data": {"credibleSet": {"colocalisation": {"rows": [row]}}}}}
    mr.COLOC_CACHE.write_text(json.dumps(cache))
    assert safety.phewas("A") == safety.phewas("A", cache=cache) == [{"trait": "test", "h4": .88}]
    assert safety.phewas("A", cache={}) == []
