"""B13-M55 extension: the k = 20 deterministic figures exist only because k = 14 reproduces the Block 12 artifact exactly."""
import json

from ucatlas.paths import ROOT

R = json.loads((ROOT / "evals" / "block13" / "m55_k_extension_uc.json").read_text(encoding="utf-8"))


def test_k14_reproduces_block12_for_every_list_and_k20_has_twenty_genes():
    assert all(R["k14_reproduces_block12_exactly"].values()) and "stopped" not in R
    for name, m in R["k20"].items():
        assert m["k"] == 20 and len(m["genes"]) == 20 and m["clinical_hits"]["n"] == 20
        assert R["k14_for_comparison"][name]["k"] == 14


def test_recovery_never_decreases_with_k_and_the_agent_arms_point_to_the_b15_runs():
    for name, rec in R["recovery_by_k"].items():
        vals = [rec[str(k)] for k in (10, 14, 16, 20, 25, 30)]
        assert vals == sorted(vals)
    assert R["agent_arms"]["status"].startswith("extended in B15") and R["agent_arms"]["see"].startswith("evals/block13/b15_agent_arms_k20_uc.json")
    assert R["agent_arms"]["archived_agent_clinical_hits_at_14"] == {"single_agent": 5, "team_mean": 4.0}
