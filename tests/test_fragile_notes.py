"""B15: a genetics light that rests on an estimate fragile to heterogeneity says so in its text and keeps its colour; the k = 20 view reads the tracked evaluation."""
import json

from ucatlas import report_block13 as R


def test_a_genetics_light_on_a_fragile_estimate_says_so_without_changing_its_colour():
    c = {"genetics": ["red", "plasma OR 0.60 (q 8.6e-08)"], "safety": ["green", "x"]}
    out = R.flag_fragile(c, "CD274", {("CD274", "plasma_protein"): 0.0602})
    assert out["genetics"][0] == "red" and out["safety"] == c["safety"]
    assert out["genetics"][1].endswith("the plasma estimate is fragile to heterogeneity between its instruments (q 0.06 with random effects)")
    assert c["genetics"][1] == "plasma OR 0.60 (q 8.6e-08)"                                           # the input is not modified
    assert R.flag_fragile(c, "OTHER", {("CD274", "plasma_protein"): 0.06}) == c                        # another gene
    assert R.flag_fragile(c, "CD274", {("CD274", "gut_cell"): 0.06}) == c                              # a layer that does not set the light
    assert R.flag_fragile({"genetics": ["grey", "no genetic instrument in plasma or colon tissue"]}, "CD274", {("CD274", "plasma_protein"): 0.06})["genetics"][1].startswith("no genetic")
    colon_only = {"genetics": ["green", "colon OR 1.1 (q 2.0e-02)"]}
    assert R.flag_fragile(colon_only, "G", {("G", "plasma_protein"): 0.2}) == colon_only                  # the light does not rest on the plasma estimate that is fragile
    both = R.flag_fragile({"genetics": ["green", "plasma OR 1.2 (q 1.0e-02); colon OR 1.1 (q 2.0e-02)"]}, "G", {("G", "colon_tissue"): 0.2})
    assert "the colon estimate" in both["genetics"][1] and "the plasma estimate" not in both["genetics"][1]


def test_the_k20_view_reads_the_tracked_evaluation_and_is_none_without_it(tmp_path, monkeypatch):
    monkeypatch.setattr(R, "ROOT", tmp_path)
    assert R.k20_view() is None
    (tmp_path / "evals" / "block13").mkdir(parents=True)
    d = {"n_clinical_gold": 59, "deterministic_k20": {"deterministic_target_profile_M14": {"clinical_hits": {"k": 6, "n": 20}, "confounded": {"k": 13}}},
         "runs": {"2026-12-24_k20team1": {"arm": "team", "status": "evaluated", "k": 20}, "2026-12-24_k20single": {"arm": "single", "status": "no targets"}}}
    (tmp_path / "evals" / "block13" / "b15_agent_arms_k20_uc.json").write_text(json.dumps(d), encoding="utf-8")
    v = R.k20_view()
    assert [r["name"] for r in v["runs"]] == ["team1", "single"] and [r["name"] for r in v["evaluated"]] == ["team1"]
    assert v["det"][0]["label"] == "target profile M14"
