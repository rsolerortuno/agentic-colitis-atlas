"""B13-M70: the recorded recomputation says colitis v4 equals v3 (so the pre-registration of 44ecf2aa... is untouched)."""
import json

from ucatlas.paths import ROOT

R = json.loads((ROOT / "evals" / "block13" / "m70_displacement_colitis.json").read_text(encoding="utf-8"))


def test_nothing_moved_and_the_preregistration_hash_is_the_published_one():
    assert R["v4_equals_v3"] is True and R["displacement_of_the_preregistered_16"] == 0
    assert R["config_keys_changed_since_publication"] == [] and set(R["config_blocks_added"]) == {"qtl_mr", "surface_safety"}
    assert R["preregistration_sha256"].startswith("44ecf2aa") and R["kg_sha256"].startswith("CA7806311DDD")
