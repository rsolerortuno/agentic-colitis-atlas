"""B15: the helpers of the k = 20 agent evaluation read the run files and apply the interval rule written beforehand."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import arms_k20_agents as A   # noqa: E402


def test_targets_come_from_findings_then_narrative_and_a_missing_run_has_none(tmp_path):
    assert A.targets_of(tmp_path) == []
    (tmp_path / "narrative.json").write_text(json.dumps({"targets": [{"gene": "CXCR2"}, {"gene": "IL12B"}]}), encoding="utf-8")
    assert A.targets_of(tmp_path) == ["CXCR2", "IL12B"]
    (tmp_path / "findings.json").write_text(json.dumps({"targets": [{"gene": "JAK2"}, {"rationale": "no gene"}, {"gene": "OSM"}]}), encoding="utf-8")
    assert A.targets_of(tmp_path) == ["JAK2", "OSM"]


def test_the_session_file_is_read_with_its_byte_order_mark_and_bad_files_are_reported(tmp_path):
    assert A.session_of(tmp_path)["status"] == "no session.json"
    (tmp_path / "session.json").write_text("\ufeff" + json.dumps({"total_cost_usd": 4.6094, "duration_api_ms": 867950, "duration_ms": 450000, "num_turns": 53,
                                                              "stop_reason": "end_turn", "modelUsage": {"claude-opus-5-5": {"costUSD": 2.94}}}), encoding="utf-8")
    s = A.session_of(tmp_path)
    assert s["status"] == "ok" and s["cost_usd"] == 4.61 and s["api_minutes"] == 14.5 and s["wall_minutes"] == 7.5 and s["turns"] == 53
    (tmp_path / "session.json").write_text("not json", encoding="utf-8")
    assert A.session_of(tmp_path)["status"].startswith("unreadable")


def test_a_difference_is_detectable_only_if_the_wilson_intervals_do_not_overlap():
    six, three = {"wilson_95_ci": [0.1455, 0.519]}, {"wilson_95_ci": [0.0524, 0.3604]}
    assert A.detectable(six, three) is False                        # 6 of 20 against 3 of 20 overlap: no detectable difference
    assert A.detectable({"wilson_95_ci": [0.5, 0.9]}, {"wilson_95_ci": [0.0, 0.3]}) is True
    assert A.detectable({"wilson_95_ci": [0.0, 0.3]}, {"wilson_95_ci": [0.5, 0.9]}) is True


def test_verification_reads_the_unsupported_count(tmp_path):
    assert A.verification_of(tmp_path)["status"] == "no verification_final.json"
    (tmp_path / "verification_final.json").write_text(json.dumps({"statements": 310, "unsupported": 2}), encoding="utf-8")
    assert A.verification_of(tmp_path) == {"status": "ok", "statements": 310, "unsupported": 2}


def test_the_default_output_is_the_b15_file_byte_for_byte(tmp_path):
    import pytest
    from ucatlas.paths import PROCESSED
    committed = A.ROOT / "evals" / "block13" / "b15_agent_arms_k20_uc.json"
    if not (PROCESSED / "composition_effect.parquet").exists() or not (A.ROOT / "runs" / "2026-12-24_k20team1").exists():
        pytest.skip("needs the processed data and the archived B15 runs of a full local workspace")
    A.main(out_path=tmp_path / "b15.json", today=json.loads(committed.read_text(encoding="utf-8"))["date"])
    assert (tmp_path / "b15.json").read_bytes() == committed.read_bytes()


def test_the_command_line_arguments_reach_main_and_none_means_b15():
    assert A.parse_args([]) == {"runs": None, "out_path": None, "preregistered": None, "milestone": None, "today": None}
    a = A.parse_args(["--team", "x1", "x2", "--single", "s", "--out", "evals/block13/y.json", "--milestone", "M", "--preregistered", "p", "--date", "2026-12-26"])
    assert a["runs"] == {"team": ["x1", "x2"], "single": ["s"]} and a["out_path"] == A.ROOT / "evals" / "block13" / "y.json"
    assert (a["milestone"], a["preregistered"], a["today"]) == ("M", "p", "2026-12-26")
    assert A.parse_args(["--single", "s"])["runs"] == {"team": [], "single": ["s"]}


def test_a_team_arm_with_subagents_as_strong_as_the_single_agent_is_a_separate_arm():
    a = A.parse_args(["--team", "h1", "h2", "--single", "s", "--team-equal-power", "e1", "e2", "e3"])
    assert a["runs"] == {"team": ["h1", "h2"], "single": ["s"], "team_equal_power": ["e1", "e2", "e3"]}
    assert A.parse_args(["--team-equal-power", "e1"])["runs"] == {"team": [], "single": [], "team_equal_power": ["e1"]}
