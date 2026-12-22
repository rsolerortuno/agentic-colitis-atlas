"""Unit tests for M23 pre-registration: byte-for-byte reproducibility, 16 targets, failure criteria, and SHA-256."""
from __future__ import annotations

from pathlib import Path

from ucatlas.preregistration import verify_preregistration_hash, write_preregistration


def test_preregistration_reproducible_byte_for_byte(tmp_path: Path):
    j1, m1 = tmp_path / "r1" / "preregistration.json", tmp_path / "r1" / "preregistration.md"
    j2, m2 = tmp_path / "r2" / "preregistration.json", tmp_path / "r2" / "preregistration.md"

    p1 = write_preregistration("2026-11-28", json_path=j1, md_path=m1)
    p2 = write_preregistration("2026-11-28", json_path=j2, md_path=m2)

    assert j1.read_bytes() == j2.read_bytes()
    assert m1.read_bytes() == m2.read_bytes()
    assert p1["content_sha256"] == p2["content_sha256"]
    assert verify_preregistration_hash(p1) is True
    assert p1["n_targets"] == 16
    assert len({t["gene"] for t in p1["targets"]}) == 16

    # Four targets per list, every target has direction, cell system, success & failure criteria
    by_list: dict[str, int] = {}
    for t in p1["targets"]:
        by_list[t["list"]] = by_list.get(t["list"], 0) + 1
        assert t["predicted_direction"] in ("inhibit", "restore")
        assert len(t["cellular_system"]) >= 20
        assert len(t["success_criteria"]) >= 50
        assert "FALSIFIED" in t["failure_falsification_criteria"]
        assert len(t["evidence_ids"]) >= 1
    assert by_list == {"first_in_class": 4, "known": 4, "repurposing": 4, "genetic": 4}

    # Tampering with any target invalidates the SHA-256 check
    tampered = {**p1, "targets": [{**p1["targets"][0], "predicted_direction": "restore"}, *p1["targets"][1:]]}
    assert verify_preregistration_hash(tampered) is False
