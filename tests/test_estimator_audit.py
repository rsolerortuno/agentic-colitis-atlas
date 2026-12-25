"""The stored result of the independent re-implementation audit (B16) and the script that produced it."""
from __future__ import annotations

import ast
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "evals" / "block13" / "b16_estimator_audit.json"
SCRIPT = ROOT / "scripts" / "estimator_audit_b16.py"


def audit() -> dict:
    return json.loads(AUDIT.read_text(encoding="utf-8"))


def test_the_stored_audit_passed_every_check():
    a = audit()
    assert a["all_ok"] is True and a["n_checks"] == len(a["checks"]) == 37
    assert all(c["ok"] for c in a["checks"])
    numeric = [c["max_abs_difference"] for c in a["checks"] if "max_abs_difference" in c]
    assert len(numeric) == 34 and max(numeric) < 1e-9
    assert set(a["atlas_commits"]) == {"colitis", "ccrcc"} and all(len(v) == 40 for v in a["atlas_commits"].values())


def test_every_numeric_check_is_within_its_declared_tolerance():
    for c in audit()["checks"]:
        if "max_abs_difference" in c:
            assert c["max_abs_difference"] <= c["tolerance"], c["check"]


def test_the_script_parses_and_names_no_local_folder():
    src = SCRIPT.read_text(encoding="utf-8")
    ast.parse(src)
    assert "C:\\" not in src and "/Users/" not in src and "rafae" not in src
