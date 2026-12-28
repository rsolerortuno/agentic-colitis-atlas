"""The decision rule is five genes per list since 2026-12-26 and the run of 2026-11-28 keeps the rule it was made under: its pre-registration, its rule text and
the words of its report do not change."""
import json
import re
from pathlib import Path

import pytest

from ucatlas import decision
from ucatlas.paths import PROCESSED, ROOT
from ucatlas.report_help import HELP
from ucatlas.report_text import NAV_TEXT, PLAIN, fill

needs_data = pytest.mark.skipif(not (PROCESSED / "validation_shortlist.parquet").exists(), reason="needs the processed data of a full local workspace")


def test_the_rule_text_of_the_frozen_run_is_the_text_of_its_pre_registration():
    frozen = json.loads((ROOT / "preregistration.json").read_text(encoding="utf-8"))
    assert frozen["per_list"] == decision.FROZEN_PER_LIST == 4
    assert decision.rule_text(decision.FROZEN_PER_LIST) == frozen["selection_rule"]
    assert decision.PER_LIST == 5 and decision.RULE_TEXT == decision.rule_text(5)


def test_the_published_run_records_the_rule_it_was_made_under():
    pool = json.loads((ROOT / "runs" / "2026-11-28" / "decision_pool.json").read_text(encoding="utf-8"))
    assert pool["per_list"] == 4


def test_the_pre_registration_of_the_frozen_run_is_rebuilt_unchanged():
    from ucatlas.preregistration import build_preregistration, verify_preregistration_hash
    built = build_preregistration("2026-11-28")
    frozen = json.loads((ROOT / "preregistration.json").read_text(encoding="utf-8"))
    assert built["per_list"] == 4 and built["selection_rule"] == frozen["selection_rule"]
    assert built["content_sha256"] == frozen["content_sha256"] and verify_preregistration_hash(frozen)


@needs_data
def test_the_published_run_passes_its_own_rule_and_fails_the_live_one():
    findings = json.loads((ROOT / "runs" / "2026-11-28" / "findings.json").read_text(encoding="utf-8"))
    assert decision.check(findings, per_list=4)["problems"] == []
    assert decision.check(findings)["problems"], "four genes per list are not enough under the live rule"


@needs_data
def test_the_pool_holds_the_five_genes_of_each_list_the_live_rule_asks_for():
    pools = decision.pool()
    assert all(len(v) >= decision.PER_LIST for v in pools.values())


def test_the_words_of_the_report_follow_the_run():
    for n, word, cap in ((4, "four", "Four"), (5, "five", "Five")):
        text = json.dumps([fill(PLAIN, n)["decision"], fill(HELP, n)["decision"], fill(NAV_TEXT, n)["decision"]])
        assert word in text and "@PER_LIST" not in text
        assert re.search(rf"{cap} targets to test first", text) and f"choice of {word} targets per list" in text
