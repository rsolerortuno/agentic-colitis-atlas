"""Block 12 (Section 0.6): Resumable execution registry, provider adapters (Claude + Codex), and isolated caches.

Never prints or persists secrets or reverse maps inside run artifacts. Every call writes an append-only
record to `execution_log.jsonl` preserving failures, retries, latencies, exact model strings, and prompt hashes.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ucatlas.paths import ROOT as UC_ROOT
from ucatlas.qa import find_claude

BLOCK12_DATA = UC_ROOT / "data" / "block12"


def find_codex() -> str | None:
    exe = shutil.which("codex")
    if exe:
        return exe
    cand = Path.home() / ".codex" / "plugins" / ".plugin-appserver" / "codex.exe"
    return str(cand) if cand.exists() else None


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def extract_json_object(text: str) -> dict[str, Any]:
    s = (text or "").strip()
    m = re.search(r"```(?:json)?\s*(\{.*\})\s*```", s, re.S)
    if m:
        return json.loads(m.group(1))
    a, b = s.find("{"), s.rfind("}")
    if a != -1 and b > a:
        return json.loads(s[a : b + 1])
    raise ValueError(f"No JSON object found in model output: {s[:300]!r}")


def detect_providers() -> dict[str, dict[str, Any]]:
    """Detect available CLI/API providers without exposing any secret values."""
    claude_path = find_claude()
    codex_path = find_codex()
    env_flags = {
        k: bool(os.environ.get(k))
        for k in ("ANTHROPIC_API_KEY", "OPENAI_API_KEY", "GEMINI_API_KEY", "GOOGLE_API_KEY", "OPENROUTER_API_KEY")
    }
    return {
        "anthropic_claude_cli": {
            "family": "anthropic_claude",
            "available": bool(claude_path),
            "binary": claude_path,
            "default_models": ["claude-sonnet-5-5", "claude-opus-5-5"],
            "auth_mode": "subscription_cli",
        },
        "openai_codex_cli": {
            "family": "openai_gpt",
            "available": bool(codex_path),
            "binary": codex_path,
            "default_models": ["gpt-6.3-astra"],
            "auth_mode": "chatgpt_subscription_cli",
        },
        "env_api_keys_present": env_flags,
    }


def call_llm_no_tools(
    provider: str,
    model: str,
    prompt: str,
    *,
    cwd: Path = UC_ROOT,
    timeout: int = 180,
    retries: int = 2,
) -> dict[str, Any]:
    """Invoke a strictly tool-less isolated session on either Anthropic Claude CLI or OpenAI Codex CLI."""
    if provider == "anthropic_claude":
        exe = find_claude()
        if not exe:
            raise RuntimeError("Claude CLI not available")
        cmd = [
            exe, "-p",
            "--model", model,
            "--tools", "",
            "--no-session-persistence",
            "--setting-sources", "",
        ]
        stdin_mode = "pipe"
    elif provider == "openai_codex":
        exe = find_codex()
        if not exe:
            raise RuntimeError("Codex CLI not available")
        cmd = [
            exe, "exec", "-",
            "--skip-git-repo-check",
            "--sandbox", "read-only",
        ]
        if model and model != "default":
            cmd += ["--model", model]
        stdin_mode = "pipe"
    else:
        raise ValueError(f"Unsupported provider: {provider!r}")

    last_err: str | None = None
    for attempt in range(1, retries + 1):
        t0 = time.time()
        try:
            if stdin_mode == "pipe":
                p = subprocess.run(
                    cmd, cwd=cwd, input=prompt, capture_output=True, text=True,
                    encoding="utf-8", errors="replace", timeout=timeout,
                )
            else:
                p = subprocess.run(
                    cmd, cwd=cwd, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                    encoding="utf-8", errors="replace", timeout=timeout,
                )
            dt = round(time.time() - t0, 2)
            # Detect reported token count in Codex stderr if present
            tokens_used = None
            m_tok = re.search(r"tokens used\s+([\d,]+)", p.stderr or "")
            if m_tok:
                tokens_used = int(m_tok.group(1).replace(",", ""))
            resolved_model = model
            m_mod = re.search(r"model:\s*(\S+)", p.stderr or "")
            if m_mod:
                resolved_model = m_mod.group(1)
            if p.returncode == 0 and (p.stdout or "").strip():
                return {
                    "ok": True,
                    "provider": provider,
                    "model_requested": model,
                    "model_resolved": resolved_model,
                    "attempt": attempt,
                    "elapsed_s": dt,
                    "tokens_used": tokens_used,
                    "stdout": p.stdout.strip(),
                    "stderr_tail": (p.stderr or "")[-400:],
                    "error": None,
                }
            last_err = f"rc={p.returncode}: {(p.stdout or '')[-240:]} | {(p.stderr or '')[-500:]}"
        except subprocess.TimeoutExpired:
            dt = round(time.time() - t0, 2)
            last_err = f"timeout after {dt}s"
        if attempt < retries:
            time.sleep(3)
    return {
        "ok": False,
        "provider": provider,
        "model_requested": model,
        "model_resolved": model,
        "attempt": retries,
        "elapsed_s": dt,
        "tokens_used": None,
        "stdout": "",
        "stderr_tail": "",
        "error": last_err,
    }


class ExecutionRegistry:
    """Append-only resumable ledger separating caches by (experiment, disease, condition, model, map_id)."""

    def __init__(self, root: Path = BLOCK12_DATA):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.log_path = self.root / "execution_log.jsonl"

    def cache_file(self, experiment: str, disease: str, condition: str, model: str, map_id: str, item_key: str) -> Path:
        safe_model = re.sub(r"[^A-Za-z0-9_.-]+", "_", model)
        p = self.root / "cache" / experiment / disease / condition / safe_model / map_id / f"{item_key}.json"
        p.parent.mkdir(parents=True, exist_ok=True)
        return p

    def load_cached_ok(self, path: Path) -> dict[str, Any] | None:
        if not path.exists():
            return None
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if data.get("status") == "ok":
                return data
        except Exception:
            return None
        return None

    def record(
        self,
        *,
        experiment: str,
        disease: str,
        condition: str,
        provider: str,
        model_requested: str,
        model_resolved: str,
        map_id: str,
        map_seed: int | None,
        gen_seed: int | None,
        item_key: str,
        prompt: str,
        tools: list[str],
        status: str,
        elapsed_s: float,
        tokens_used: int | None,
        output_path: Path | None,
        error: str | None = None,
        extra: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        entry = {
            "run_id": uuid.uuid4().hex[:16],
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "experiment": experiment,
            "disease": disease,
            "condition": condition,
            "provider": provider,
            "model_requested": model_requested,
            "model_resolved": model_resolved,
            "map_id": map_id,
            "map_seed": map_seed,
            "gen_seed": gen_seed,
            "item_key": item_key,
            "prompt_sha256": sha256_text(prompt),
            "tools": tools,
            "status": status,
            "elapsed_s": elapsed_s,
            "tokens_used": tokens_used,
            "output_path": str(output_path.relative_to(self.root)) if (output_path and output_path.is_relative_to(self.root)) else (str(output_path) if output_path else None),
            "error": error,
            **(extra or {}),
        }
        with self.log_path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(entry, ensure_ascii=False) + "\n")
        return entry
