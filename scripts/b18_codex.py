"""Block 18 v2 Codex transport for the pre-registered UC arms."""
import json
import os
import re
import subprocess
import time
from pathlib import Path

STRONG = "gpt-6.3-astra"
WEAK = "gpt-6.2-sol"
SHA = "BA4C4AEE09F720E4D404FA5215345F7803B5A622640329F8497D85AB6742EF19"
SERVERS = ("cell-mcp", "external-mcp", "kg-mcp", "omics-mcp", "pathway-mcp")


def agent_spec(name):
    header, body = Path(f".claude/agents/{name}.md").read_text(encoding="utf-8-sig").split("\n---", 1)
    tools = re.search(r"^tools: (.+)$", header, re.M)[1]
    allowed = {}
    for server, tool in re.findall(r"mcp__([\w-]+)__(\w+)", tools):
        if server not in SERVERS:
            raise ValueError(server)
        allowed.setdefault(server, []).append(tool)
    return allowed, "Use only these tools: " + tools + "\n" + body


def command(role, run, weak=False):
    model, effort = (WEAK, "medium") if weak else (STRONG, "low")
    cmd = ["codex", "exec", "-p", "b18v2uc", "--ephemeral", "--json",
           "-s", "workspace-write", "-m", model, "-c", f'model_reasoning_effort="{effort}"',
           "-c", "features.multi_agent=false", "-c", "features.apps=false"]
    allowed = agent_spec(role)[0] if role.endswith("-agent") else {}
    for server in SERVERS:
        key = "mcp_servers." + server
        if role == "synthesis" or (role.endswith("-agent") and server not in allowed):
            cmd.extend(["-c", key + ".enabled=false"])
        else:
            cmd.extend(["-c", key + ".env.ATLAS_RUN_DIR=" + json.dumps(run)])
            if server in allowed:
                cmd.extend(["-c", key + ".enabled_tools=" + json.dumps(allowed[server])])
    return cmd + ["-"]


def collect(raw, transcript):
    usage = None
    replies = 0
    with transcript.open("x", encoding="utf-8") as out:
        for line in raw.read_text(encoding="utf-8").splitlines():
            ev = json.loads(line)
            if ev["type"] == "turn.completed":
                usage = ev.get("usage")
            item = ev.get("item", {})
            if ev["type"] != "item.completed" or item.get("type") != "mcp_tool_call":
                continue
            replies += 1
            result = item.get("result") or {}
            name = f"mcp__{item['server']}__{item['tool']}"
            blocks = [{"type": "tool_use", "id": item["id"], "name": name},
                      {"type": "tool_result", "tool_use_id": item["id"],
                       "content": result.get("content") or str(item.get("error") or ""),
                       "is_error": bool(item.get("error") or result.get("isError"))}]
            print(json.dumps({"message": {"content": blocks}}), file=out)
    return {"tokens": usage, "tool_replies": replies, "turns": None, "cost_usd": None}


def session(role, run, prompt, transcript, env, timeout, weak=False):
    if role.endswith("-agent"):
        prompt = agent_spec(role)[1] + "\n" + prompt
    raw = transcript.with_suffix(".raw")
    started = time.monotonic()
    with raw.open("xb") as out, transcript.with_suffix(".stderr").open("xb") as err:
        proc = subprocess.Popen(command(role, run, weak), env=env, stdin=subprocess.PIPE, stdout=out, stderr=err)
        try:
            proc.communicate(prompt.encode("utf-8"), timeout=timeout)
        except subprocess.TimeoutExpired:
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)], check=True)
            proc.wait()
    return dict(role=role, model=WEAK if weak else STRONG, effort="medium" if weak else "low",
                exit_code=proc.returncode, minutes=round((time.monotonic()-started)/60, 3),
                **collect(raw, transcript))


def smoke(role):
    from tempfile import mkdtemp
    folder = Path(mkdtemp(dir=".venv", prefix="smoke"))
    print(folder, flush=True)
    rec = session(role, "", "Reply only OK without using any tools.",
                  folder / "test.jsonl", os.environ.copy(), 180, role.endswith("-agent"))
    print(rec)
    return rec["exit_code"]



def run_x1(run):
    from concurrent.futures import ThreadPoolExecutor
    import hashlib
    import shutil
    graph = Path("data/graph/kg.sqlite")
    def digest():
        with graph.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest().upper()
    if not re.fullmatch(r"\d{4}-\d\d-\d\d_v2k20codex(hteam[123]|single)(retry1)?", run):
        raise ValueError(run)
    if digest() != SHA:
        raise RuntimeError("Graph drift")
    folder = Path("runs") / run
    folder.mkdir()
    tr = folder / "transcripts"
    tr.mkdir()
    backup = tr / "graph.bak"
    shutil.copyfile(graph, backup)
    env = dict(os.environ, ATLAS_RUN_DIR=run, ATLAS_TARGET_RULE="front_page", UV_OFFLINE="1")
    env.pop("ATLAS_BLINDING_MAP", None)
    env.pop("ATLAS_EVAL_TASKS", None)
    team = "hteam" in run
    role = "orchestrator" if team else "single"
    filename = "report_k20" if team else "report_single_k20"
    prompt = Path(f".claude/commands/{filename}.md").read_text(encoding="utf-8")
    prompt += f"\nRun only {folder.as_posix()}. Do not edit code or other runs. Do not use web or external apps."
    if team:
        prompt += f"""
Codex step 2 dispatch protocol: after step 1 create {folder.as_posix()}/dispatch.txt containing START.
The launcher automatically starts all six named specialists in parallel for this run with the specified prompts.
Wait for {folder.as_posix()}/done.txt by polling with a sleep. Do not spawn other agents.
If done.txt contains FAILED, stop. Otherwise continue at step 3. Never inspect transcripts."""
    attempts = []
    record = dict(run=run, strong=STRONG, weak=WEAK, calls=attempts, billing="subscription")
    def specialist(name):
        question = " ".join(prompt.split("Question:")[1].split('"')[1].split())
        output = re.search(re.escape(name) + r'.*?RUN/(agent_\w+.json)', prompt)[1]
        task = f"Question: {question}. Write your output to {folder.absolute().as_posix()}/{output}."
        return session(name, run, task, tr / (name+".jsonl"), env, 2400, True)
    try:
        with ThreadPoolExecutor(max_workers=7) as pool:
            lead = pool.submit(session, role, run, prompt, tr / (role+".jsonl"), env, 10800 if team else 3600)
            if team:
                while not lead.done():
                    if (folder/"dispatch.txt").exists() and (folder/"convergence.json").exists():
                        names = re.findall(r"- .([\w-]+-agent).: ", prompt)
                        if len(names) != 6:
                            raise ValueError(names)
                        attempts.extend(pool.map(specialist, names))
                        ok = all(c["exit_code"] == 0 for c in attempts)
                        (folder/"done.txt").write_text("OK" if ok else "FAILED")
                        break
                    time.sleep(2)
            attempts.append(lead.result())
    finally:
        if digest() != SHA:
            shutil.copyfile(backup, graph)
        record["graph_unchanged"] = digest() == SHA
        if record["graph_unchanged"]:
            backup.unlink()
        record["complete"] = (folder/"verification_final.json").exists() and len(attempts)==(7 if team else 1) and all(c["exit_code"]==0 for c in attempts)
        (folder/"session.json").write_text(json.dumps(record, indent=2)+"\n")
        print(record)
    return 0 if record["complete"] and record["graph_unchanged"] else 1


if __name__ == "__main__":
    import sys
    sys.exit(run_x1(sys.argv[1]))
