"""Guards for the code-hygiene findings of the Block 16 review (static analysis with ruff and vulture)."""
from __future__ import annotations

import ast
import inspect
import typing
from pathlib import Path

import pytest

from ucatlas.paths import GRAPH_DB

SRC = Path(__file__).resolve().parents[1] / "src" / "ucatlas"
MUTABLE_CALLS = {"list", "dict", "set", "defaultdict", "deque", "Counter", "OrderedDict", "bytearray"}
MUTABLE_LITERALS = (ast.List, ast.Dict, ast.Set, ast.ListComp, ast.DictComp, ast.SetComp)


def mutable_defaults() -> list[str]:
    hits = []
    for path in sorted(SRC.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
                continue
            for d in [*node.args.defaults, *[k for k in node.args.kw_defaults if k is not None]]:
                is_call = isinstance(d, ast.Call) and isinstance(d.func, ast.Name) and d.func.id in MUTABLE_CALLS
                if isinstance(d, MUTABLE_LITERALS) or is_call:
                    hits.append(f"{path.relative_to(SRC).as_posix()}:{d.lineno}")
    return hits


def test_no_function_of_the_package_has_a_mutable_default_argument():
    assert mutable_defaults() == []


def test_the_two_repaired_signatures_default_to_none():
    from ucatlas import fault_injection, temporal_holdout

    assert inspect.signature(fault_injection.build_fault_specs).parameters["modes"].default is None
    assert inspect.signature(temporal_holdout.run_temporal_holdout).parameters["cutoffs"].default is None


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="the knowledge graph is not in this checkout")
def test_default_fault_modes_are_all_the_modes_and_do_not_leak_between_calls(tmp_path: Path):
    from ucatlas.fault_injection import MODES, PANEL_10, build_fault_specs

    first = build_fault_specs(replicas=1, panel=PANEL_10, out_dir=tmp_path / "a")
    second = build_fault_specs(replicas=1, panel=PANEL_10, out_dir=tmp_path / "b")
    assert len(first) == len(second) == len(MODES)
    assert [x["mode"] for x in first] == [x["mode"] for x in second] == list(MODES)


def test_cli_type_annotations_resolve():
    from ucatlas import cli

    assert "return" in typing.get_type_hints(cli.plan_clean)
