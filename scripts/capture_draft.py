"""Archive raw, unreviewed output locally. Never infer first-pass status from a filename."""
import argparse
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def capture(run, task, stage, attempt, model, prompt, evidence, raw, error=None):
    if not all(re.fullmatch(r"[a-zA-Z0-9_-]+", x) for x in (task, stage)):
        raise ValueError("invalid task or stage")
    if attempt < 1 or not model.strip() or not prompt or not evidence:
        raise ValueError("missing provenance")
    if error and raw:
        raise ValueError("record partial output separately")
    def fingerprints(paths):
        return [{"file": p.name, "sha256": digest(p.read_bytes())} for p in paths]

    folder = run / ".drafts" / stage / task
    previous = None
    if attempt > 1:
        previous = digest((folder / f"{attempt - 1}.json").read_bytes())
    # Store exact bytes, including whitespace, invalid JSON and encoding errors.
    import base64
    meta = dict(run=run.name, task=task, stage=stage, attempt=attempt, model=model,
                captured_utc=datetime.now(timezone.utc).isoformat(),
                prompt=fingerprints(prompt), evidence=fingerprints(evidence),
                sha256=digest(raw), previous_record_sha256=previous,
                status="failed" if error else "empty" if not raw.strip() else "recorded",
                error_code=error, raw_base64=base64.b64encode(raw).decode("ascii"))
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / f"{attempt}.json"
    with target.open("xb") as file:
        file.write(json.dumps(meta, indent=2).encode())
    return target


def require_capture(run, stage):
    """In evaluation mode, fail closed before verification or coverage reads a draft."""
    import os
    import base64

    tasks = os.environ.get("ATLAS_EVAL_TASKS", "").strip()
    if not tasks:
        return
    names = {name.strip() for name in tasks.split(",")}
    if not all(re.fullmatch(r"[a-z0-9_]+", name) for name in names):
        raise ValueError("invalid ATLAS_EVAL_TASKS")
    if stage == "specialist":
        actual = {f.stem[6:] for f in run.glob("agent_*.json") if not f.name.endswith(".verified.json")}
        if names != actual:
            raise ValueError("specialist set differs from planned tasks; record missing outputs")
    else:
        names = {"summary"}
    for task in names:
        source = run / (f"agent_{task}.json" if stage == "specialist" else "narrative.json")
        records = run / ".drafts" / stage / task
        paths = sorted(records.glob("*.json"), key=lambda p: int(p.stem))
        if not paths:
            raise ValueError(f"{task}: missing first-pass capture")
        previous = None
        for n, path in enumerate(paths, 1):
            raw = path.read_bytes()
            row = json.loads(raw)
            output = base64.b64decode(row["raw_base64"], validate=True)
            if (path.stem != str(n) or row["attempt"] != n or row["task"] != task
                    or row["run"] != run.name or row["stage"] != stage
                    or row["previous_record_sha256"] != previous or digest(output) != row["sha256"]):
                raise ValueError(f"{task}: invalid capture chain")
            previous = digest(raw)
        if output != source.read_bytes() or row["status"] != "recorded":
            raise ValueError(f"{task}: latest output missing or changed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("task")
    parser.add_argument("--model", required=True)
    parser.add_argument("--stage", choices=["specialist", "narrative"], required=True)
    parser.add_argument("--attempt", type=int, default=1)
    parser.add_argument("--prompt", type=Path, action="append", required=True)
    parser.add_argument("--evidence", type=Path, action="append", required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--file", type=Path)
    source.add_argument("--failure", choices=["timeout", "provider", "interrupted", "missing"])
    args = parser.parse_args()
    if not args.run.is_dir():
        parser.error("run folder missing")
    raw = args.file.read_bytes() if args.file else b""
    print(capture(args.run, args.task, args.stage, args.attempt, args.model,
                  args.prompt, args.evidence, raw, args.failure))


if __name__ == "__main__":
    main()
