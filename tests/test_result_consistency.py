import json
import shutil

import pytest

from ucatlas import publication as pub


def test_published_tables():
    pub.regenerate(check=True)


def test_tampered_copy_fails(tmp_path):
    (tmp_path / "evals").mkdir()
    shutil.copy(pub.ROOT / "evals/results.json", tmp_path / "evals")
    source = (pub.ROOT / "README.md").read_text(encoding="utf-8")
    (tmp_path / "README.md").write_text(source.replace(pub.START, pub.START + "wrong"), encoding="utf-8")
    with pytest.raises(ValueError, match="README"):
        pub.regenerate(tmp_path, check=True)


def test_counts_match_references():
    data = json.loads((pub.ROOT / "evals/results.json").read_text(encoding="utf-8"))
    for group, gold in zip(pub.SETS, ["uc_clinical_targets", "temporal_holdout_targets", "temporal_wide_targets"]):
        for result in data[group].values():
            assert result["n_gold"] == len(data["gold_sets"][gold])
            assert len(result["top_hits"]) == min(15, round(result["recall_at_100"] * result["n_gold"]))
