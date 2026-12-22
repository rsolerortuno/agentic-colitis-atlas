import base64
import hashlib
import json
import runpy
from pathlib import Path

import pytest

capture = runpy.run_path(str(Path(__file__).parents[1] / "scripts/capture_draft.py"))["capture"]


def test_rejected_then_corrected(tmp_path):
    fixture = tmp_path / "input.txt"
    fixture.write_bytes(b"frozen")
    def emit(attempt, data, error=None, stage="specialist"):
        return capture(tmp_path, "sample", stage, attempt, "test-model-v1",
                       [fixture], [fixture], data, error)
    raw = b'{"value": "invalid"}\r\n'
    first = emit(1, raw)
    original = first.read_bytes()
    assert json.loads(raw)["value"] != "expected"
    second = emit(2, b'{"value":"expected"}')
    assert json.loads(second.read_bytes())["previous_record_sha256"] == hashlib.sha256(original).hexdigest()
    with pytest.raises(FileExistsError):
        emit(1, b"overwrite")
    assert first.read_bytes() == original
    assert base64.b64decode(json.loads(original)["raw_base64"]) == raw
    assert json.loads(emit(3, b"").read_bytes())["status"] == "empty"
    assert json.loads(emit(4, b"", "timeout").read_bytes())["status"] == "failed"
    assert emit(1, b"draft", stage="narrative") != first
    with pytest.raises(FileNotFoundError):
        emit(6, b"gap")


def test_eval_guard(monkeypatch, tmp_path):
    guard = runpy.run_path(str(Path(__file__).parents[1] / "scripts/capture_draft.py"))["require_capture"]
    monkeypatch.setenv("ATLAS_EVAL_TASKS", "sample")
    draft = tmp_path / "agent_sample.json"
    frozen = tmp_path / "evidence"
    frozen.write_bytes(b"fixture")
    draft.write_bytes(b"first")
    with pytest.raises(ValueError, match="missing first"):
        guard(tmp_path, "specialist")
    first = capture(tmp_path, "sample", "specialist", 1, "v1", [frozen], [frozen], b"first")
    guard(tmp_path, "specialist")
    draft.write_bytes(b"corrected")
    with pytest.raises(ValueError, match="changed"):
        guard(tmp_path, "specialist")
    capture(tmp_path, "sample", "specialist", 2, "v1", [frozen], [frozen], b"corrected")
    guard(tmp_path, "specialist")
    first.write_bytes(first.read_bytes() + b" ")
    with pytest.raises(ValueError, match="invalid capture chain"):
        guard(tmp_path, "specialist")
    (tmp_path / "narrative.json").write_bytes(b"initial narrative")
    capture(tmp_path, "summary", "narrative", 1, "v1", [frozen], [frozen], b"initial narrative")
    guard(tmp_path, "narrative")
