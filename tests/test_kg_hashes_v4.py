"""B13-M70: the recorded graph hashes keep the v3 hash next to the v4 one, and what was added is what the loaders report."""
import json

from ucatlas.paths import ROOT

R = json.loads((ROOT / "evals" / "block13" / "m70_kg_hashes_colitis.json").read_text(encoding="utf-8"))


def test_the_v3_hash_is_the_published_one_and_differs_from_v4():
    assert R["v3"]["sha256"] == "CA7806311DDD8E418463764BF3653A694F008D698E26E3BDFF402ED4F2164EB6"
    assert R["v4"]["sha256"] != R["v3"]["sha256"] and len(R["v4"]["sha256"]) == 64


def test_every_loaded_record_is_one_new_evidence_and_one_new_claim():
    n = sum(R["loaders"].values())
    assert sum(R["evidence_added_by_type"].values()) == n == R["claims_added"] == R["v4"]["claims"] - R["v3"]["claims"]
