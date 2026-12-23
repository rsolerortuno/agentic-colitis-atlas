import json
import math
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
    assert data["methodology"]["version"] == "phase2_tie_aware_ap_v1"
    for group, gold in zip(pub.SETS, ["uc_clinical_targets", "temporal_holdout_targets", "temporal_wide_targets"]):
        assert data["paired_comparisons"][group]
        for result in data[group].values():
            n = result["n_gold"]
            assert n == len(data["gold_sets"][gold])
            assert math.isclose(result["prevalence"], n / result["universe"], abs_tol=1e-6)
            assert 0.0 <= result["ap"] <= 1.0
            assert result["ap_ci95"][0] <= result["ap"] <= result["ap_ci95"][1]
            det = result["recall_at_100_detail"]
            assert det["min_hits"] <= det["expected_hits"] <= det["max_hits"]
            assert min(15, det["min_hits"]) <= len(result["top_hits"]) <= min(15, det["max_hits"])
