"""Offline checks of the colitis four-option benchmark (Block 18 v2, X2): the frozen suite, the rubric, the masking, the batches, the parser, the structured schema and the model tiers. No model call."""
import hashlib
import json
import re
from collections import Counter

import pytest

from benchmarks.architecture_v2.build import FROZEN, PROTOCOL, QUESTIONS, VERDICTS, gold, verdict
from benchmarks.architecture_v2.evaluate import bootstrap
from benchmarks.architecture_v2.run import SPECIALISTS, batches, parse, prompt_full, prompt_specialist

CASES = json.loads((FROZEN / "cases.json").read_text(encoding="utf-8"))
GOLD = json.loads((FROZEN / "gold.json").read_text(encoding="utf-8"))
PROV = json.loads((FROZEN / "provenance.json").read_text(encoding="utf-8"))


def test_frozen_suite_matches_its_manifest():
    m = json.loads((FROZEN / "manifest.json").read_text(encoding="utf-8"))
    for name, digest in m["files"].items():
        assert hashlib.sha256((FROZEN / name).read_bytes()).hexdigest() == digest, name
    assert m["n_cases"] == len(CASES) == 24 and m["n_genes"] == 12 and m["atlas"] == "ulcerative colitis"
    assert (FROZEN / "protocol.txt").read_text(encoding="utf-8").strip() == PROTOCOL.strip()


def test_gold_is_the_rubric_applied_to_the_target_records():
    for c in CASES:
        target = [{k: v for k, v in r.items() if k not in ("id", "entity")} for r in c["records"] if r["entity"] == c["target_entity"]]
        g = gold(target)
        assert all(g[q] == GOLD[c["id"]][q] for q in QUESTIONS + ["verdict"]), c["id"]


def test_dossiers_hide_gene_names_and_mix_in_other_entities():
    text = json.dumps(CASES)
    genes = PROV["draw"]["genes"] + PROV["draw"]["distractor_pool"]
    assert len(set(genes)) == 24
    for g in genes:
        assert not re.search(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])", text, flags=re.I), g
    assert not re.search(r"ENSG\d+", text)
    for c in CASES:
        assert len({r["entity"] for r in c["records"]}) == 3
        assert "unrelated" not in json.dumps(c)
        assert all(r["entity"].startswith("ENTITY_") for r in c["records"])


def test_the_genes_were_drawn_three_per_verdict_class_and_the_classes_of_the_suite_can_discriminate():
    native = [GOLD[c["id"]]["verdict"] for c in CASES if c["id"].endswith("v0")]
    assert Counter(native) == {v: 3 for v in VERDICTS}
    d = PROV["draw"]
    assert d["per_class"] == 3 and len(d["genes"]) == 12 and d["seed"] == 20261227 and set(d["class_sizes"]) == set(VERDICTS)
    counts = Counter(g["verdict"] for g in GOLD.values())
    assert max(counts.values()) / len(GOLD) < 0.35 and len(counts) == 4


def test_missing_data_is_insufficient_not_negative():
    g = gold([])
    assert [g[q] for q in QUESTIONS] == ["insufficient"] * 6 and g["verdict"] == "needs_more_data"
    assert gold([{"type": "normal_proteome", "vital_protein_enriched": False}])["vital_safety_concern"] == "no"
    assert gold([{"type": "surface_annotation", "surface_call": "unknown"}])["surface_accessible"] == "insufficient"
    assert gold([{"type": "surface_annotation", "surface_call": "internal"}])["surface_accessible"] == "no"
    mr = lambda q: {"type": "mr_colon", "q": q}
    assert gold([mr(0.4)])["genetic_support"] == "no" and gold([mr(0.4), {"type": "mr_plasma", "q": 0.01}])["genetic_support"] == "yes"


def test_replication_needs_four_cohorts_in_the_direction_of_the_meta_analysis_and_none_against():
    meta = {"type": "bulk_meta", "log2fc": 1.0, "padj": 1e-9}
    coh = lambda lfc, padj: {"type": "cohort_de", "log2fc": lfc, "padj": padj}
    up = [coh(0.8, 0.001)] * 3 + [coh(0.1, 0.5)] * 5
    assert gold([meta] + up)["replicated"] == "insufficient"
    assert gold([meta] + up + [coh(0.8, 0.001)])["replicated"] == "yes"
    assert gold([meta] + up + [coh(0.8, 0.001), coh(-0.9, 0.01)])["replicated"] == "no"
    assert gold([{"type": "bulk_meta", "log2fc": 1.0, "padj": 0.2}] + up)["replicated"] == "insufficient"
    assert gold([{"type": "bulk_meta", "log2fc": -1.0, "padj": 1e-9}] + [coh(-0.8, 0.001)] * 4)["replicated"] == "yes"


def test_the_composition_rule_is_the_one_of_the_atlas():
    ce = lambda un, ad, p: {"type": "composition_adjusted", "unadjusted_log2fc": un, "adjusted_log2fc": ad, "adjusted_padj": p}
    assert gold([ce(2.0, 1.2, 1e-5)])["tissue_intrinsic"] == "yes"          # keeps 60 %
    assert gold([ce(2.0, 1.0, 1e-5)])["tissue_intrinsic"] == "yes"          # keeps exactly half
    assert gold([ce(2.0, 0.6, 1e-5)])["tissue_intrinsic"] == "insufficient"   # significant, keeps 30 %: partly composition
    assert gold([ce(2.0, 1.5, 0.2)])["tissue_intrinsic"] == "no"             # no longer significant: composition
    assert gold([ce(2.0, -0.5, 1e-5)])["tissue_intrinsic"] == "no"            # significant but reversed: not the same direction, so not significant in the atlas
    assert gold([ce(-2.0, -1.4, 1e-5)])["tissue_intrinsic"] == "yes"
    assert gold([])["tissue_intrinsic"] == "insufficient"


def test_the_composition_answer_follows_the_verdict_of_the_atlas_table():
    """For every gene of the processed composition table (when it is on disk) the benchmark's answer is the mapping of the atlas verdict, except where rounding of the record moves a gene across the 0.5 line."""
    import pandas as pd
    from benchmarks.architecture_v2.build import PROCESSED, _f
    path = PROCESSED / "composition_effect.parquet"
    if not path.exists():
        pytest.skip("data/processed is not on this machine")
    d = pd.read_parquet(path)
    want = {"intrinsic": "yes", "composition": "no", "partly_composition": "insufficient"}
    wrong = 0
    for r in d.itertuples():
        rec = {"type": "composition_adjusted", "unadjusted_log2fc": _f(r.unadjusted_log2fc), "adjusted_log2fc": _f(r.adjusted_log2fc), "adjusted_padj": _f(r.adjusted_padj)}
        if gold([rec])["tissue_intrinsic"] != want[r.verdict] and abs(r.retained - 0.5) > 0.01:
            wrong += 1
    assert wrong == 0


def test_verdict_rule_order():
    assert verdict(dict(up_in_inflamed="yes", replicated="yes", tissue_intrinsic="yes", surface_accessible="yes", vital_safety_concern="no")) == "surface_target_candidate"
    assert verdict(dict(up_in_inflamed="no", replicated="yes", tissue_intrinsic="no")) == "loss_biomarker"
    assert verdict(dict(up_in_inflamed="yes", replicated="yes", tissue_intrinsic="no")) == "influx_signal"
    assert verdict(dict(up_in_inflamed="insufficient", replicated="insufficient", tissue_intrinsic="yes")) == "needs_more_data"


def test_no_context_holds_two_variants_of_one_gene():
    for size in (4, 12):
        for rep in (1, 2, 3):
            bb = batches(CASES, rep, size)
            assert sorted(c["id"] for b in bb for c in b) == sorted(c["id"] for c in CASES)
            assert all(len({c["id"][:3] for c in b}) == len(b) for b in bb)


def test_specialists_see_only_their_record_types():
    batch = CASES[:2]
    for name, (types, qs) in SPECIALISTS.items():
        p = prompt_specialist(batch, name)
        payload = json.loads(p[p.index("CASES\n") + 6:])
        assert {r["type"] for c in payload for r in c["records"]} <= set(types)
    assert sorted(q for _, qs in SPECIALISTS.values() for q in qs) == sorted(QUESTIONS)
    seen = {r["type"] for c in CASES for r in c["records"]}
    assert seen <= {t for ts, _ in SPECIALISTS.values() for t in ts}              # every record type of the suite is read by a specialist
    assert "verdict" in prompt_full(batch, "role")


def test_parser_takes_first_json_object_and_rejects_missing_cases():
    a = {"id": "x", **{q: "yes" for q in QUESTIONS}, "verdict": "loss_biomarker"}
    assert parse('{"answers": [' + json.dumps(a) + ']} trailing text', ["x"], QUESTIONS, True)[0]["id"] == "x"
    with pytest.raises(ValueError):
        parse('{"answers": []}', ["x"], QUESTIONS, True)
    with pytest.raises(ValueError):
        parse('{"answers": [' + json.dumps({**a, "verdict": "maybe"}) + ']}', ["x"], QUESTIONS, True)


def test_bootstrap_pairs_by_gene():
    rows = [{"gene": g, "arm": arm, "v": float(arm == "B")} for g in range(4) for arm in "BC" for _ in range(3)]
    out = bootstrap(rows, "C", "B", "v", n=200)
    assert out["genes"] == 4 and out["diff"] == -1.0 and out["ci95"] == [-1.0, -1.0]


def test_structured_schema_fixes_ids_labels_and_count():
    from benchmarks.architecture_v2.run import json_schema
    s = json_schema(["a", "b"], ["up_in_inflamed"], True)
    arr = s["properties"]["answers"]
    assert arr["minItems"] == arr["maxItems"] == 2
    item = arr["items"]
    assert item["properties"]["id"]["enum"] == ["a", "b"]
    assert item["properties"]["up_in_inflamed"]["enum"] == ["insufficient", "no", "yes"]
    assert "verdict" in item["required"] and item["additionalProperties"] is False


def _fake_run(commands):
    """A test double of subprocess.run for the Claude Code calls: records the command and the prompt, answers with a CLI error."""
    import subprocess

    def run(cmd, input=None, **kw):
        commands.append((list(cmd), input))
        return subprocess.CompletedProcess(cmd, 1, stdout=json.dumps({"is_error": True, "subtype": "error", "total_cost_usd": 0.01,
                                                                         "modelUsage": {cmd[cmd.index("--model") + 1]: {"costUSD": 0.01}}}),
                                           stderr="")
    return run


def test_the_specialists_use_the_weak_model_and_the_single_agent_and_the_orchestrator_the_strong_one(tmp_path, monkeypatch):
    from pathlib import Path
    from benchmarks.architecture_v2 import run as R
    commands = []
    monkeypatch.setattr(R.subprocess, "run", _fake_run(commands))
    monkeypatch.setitem(R.SETTINGS, "specialist_model", "claude-haiku-5-5")
    R.run_batch(Path("claude"), 1, 0, CASES[:2], "h", tmp_path)
    by_role = {}
    for cmd, prompt in commands:
        role = "B" if "single analyst" in prompt else "D" if "orchestrator of a team" in prompt else "C"
        by_role.setdefault(role, set()).add(cmd[cmd.index("--model") + 1])
    assert by_role == {"B": {"claude-sonnet-5-5"}, "D": {"claude-sonnet-5-5"}, "C": {"claude-haiku-5-5"}}
    assert len(commands) == 6 and all("--tools" in c and c[c.index("--tools") + 1] == "" for c, _ in commands)
    saved = json.loads((tmp_path / "rep1" / "batch0" / "C_safety.json").read_text(encoding="utf-8"))
    assert saved["model"] == "claude-haiku-5-5" and saved["model_usage"] == {"claude-haiku-5-5": {"costUSD": 0.01}}


def test_without_a_specialist_model_every_role_keeps_the_one_model_of_the_earlier_runs(tmp_path, monkeypatch):
    from pathlib import Path
    from benchmarks.architecture_v2 import run as R
    commands = []
    monkeypatch.setattr(R.subprocess, "run", _fake_run(commands))
    monkeypatch.setitem(R.SETTINGS, "specialist_model", None)
    R.run_batch(Path("claude"), 1, 0, CASES[:2], "h", tmp_path)
    assert {c[c.index("--model") + 1] for c, _ in commands} == {R.SETTINGS["model"]}


def test_a_saved_answer_is_reused_only_for_the_same_prompt_and_the_same_model(tmp_path, monkeypatch):
    import hashlib
    from pathlib import Path
    from benchmarks.architecture_v2 import run as R
    commands = []
    monkeypatch.setattr(R.subprocess, "run", _fake_run(commands))
    prompt = "p"
    path = tmp_path / "C_x.json"
    saved = {"status": "ok", "prompt_sha256": hashlib.sha256(prompt.encode()).hexdigest(), "answers": [], "cost_usd": 0.5, "elapsed_s": 1.0,
             "model": "claude-sonnet-5-5"}
    path.write_text(json.dumps(saved), encoding="utf-8")
    assert R.call(Path("claude"), path, prompt, ["a"], ["protein_up"], False, "h", "claude-sonnet-5-5")["cost_usd"] == 0.5 and not commands
    again = R.call(Path("claude"), path, prompt, ["a"], ["protein_up"], False, "h", "claude-haiku-5-5")
    assert len(commands) == 1 and again["model"] == "claude-haiku-5-5" and again["previous_attempt"]["status"] == "ok"
    old = {k: v for k, v in saved.items() if k != "model"}          # a record of the runs of 2026-11-04 has no model field
    path.write_text(json.dumps(old), encoding="utf-8")
    assert R.call(Path("claude"), path, prompt, ["a"], ["protein_up"], False, "h")["cost_usd"] == 0.5 and len(commands) == 1


def test_the_evaluation_reports_the_cost_of_each_arm_by_model(tmp_path):
    from benchmarks.architecture_v2.evaluate import _calls
    d = tmp_path / "rep1" / "batch0"
    d.mkdir(parents=True)
    rec = lambda cost, model: {"status": "ok", "cost_usd": cost, "elapsed_s": 1.0, "usage": {"output_tokens": 10}, "model_usage": {model: {"costUSD": cost}}}
    files = {"B_single": rec(0.04, "claude-sonnet-5-5"), "D_orchestrator": rec(0.05, "claude-sonnet-5-5"),
             **{f"C_{n}": rec(0.01, "claude-haiku-5-5") for n in SPECIALISTS}}
    for name, r in files.items():
        (d / f"{name}.json").write_text(json.dumps(r), encoding="utf-8")
    out = _calls(tmp_path)
    assert dict(out[("rep1", "B")]["by_model"]) == {"claude-sonnet-5-5": 0.04}
    assert dict(out[("rep1", "C")]["by_model"]) == {"claude-haiku-5-5": 0.04}
    assert {m: round(v, 2) for m, v in out[("rep1", "D")]["by_model"].items()} == {"claude-haiku-5-5": 0.04, "claude-sonnet-5-5": 0.05}
    assert out[("rep1", "D")]["calls"] == 5 and out[("rep1", "D")]["cost"] == pytest.approx(0.09)


def test_the_dry_run_names_the_specialist_model_and_the_tiered_folder(monkeypatch, capsys):
    import sys
    from benchmarks.architecture_v2 import run as R
    monkeypatch.setitem(R.SETTINGS, "specialist_model", None)
    monkeypatch.setitem(R.SETTINGS, "structured", False)
    monkeypatch.setitem(R.SETTINGS, "batch_size", 4)
    monkeypatch.setattr(sys, "argv", ["run", "--structured", "--specialist-model", "claude-haiku-5-5", "--batch-size", "12"])
    R.main()
    out = json.loads(capsys.readouterr().out)
    assert out["settings"]["specialist_model"] == "claude-haiku-5-5" and out["settings"]["structured"] is True and out["calls_per_replicate"] == 12
