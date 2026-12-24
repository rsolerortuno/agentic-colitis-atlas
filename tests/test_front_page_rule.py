"""B15: the front-page rule of the k = 20 benchmark runs skips the decision check of verify.py, and only when the launcher asks for it."""
from ucatlas import verify


def test_the_decision_rule_stays_on_unless_the_launcher_asks_for_the_front_page(monkeypatch):
    monkeypatch.delenv("ATLAS_TARGET_RULE", raising=False)
    assert verify.front_page_rule() is False
    monkeypatch.setenv("ATLAS_TARGET_RULE", "decision")
    assert verify.front_page_rule() is False
    monkeypatch.setenv("ATLAS_TARGET_RULE", "front_page")
    assert verify.front_page_rule() is True
