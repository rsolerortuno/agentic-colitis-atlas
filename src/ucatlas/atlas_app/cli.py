"""CLI entrypoint `atlas` for local package management, offline exploration, verified Q&A, and traces."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from .contracts import AnswerResponse, QuestionRequest
from .graph_flow import ask_atlas
from .mcp_server import CLIENTS, SERVER_NAME, render_mcp_config, run_stdio_server
from .packages import PackageError, PackageManager
from .traces import PRIVACY_NOTICE, TraceStore


def _print_answer(resp: AnswerResponse, as_json: bool = False) -> None:
    if as_json:
        print(resp.model_dump_json(indent=2))
        return
    print(f"[{resp.status.upper()}] query_id={resp.query_id} | atlas={resp.atlas.atlas_id}@{resp.atlas.version}")
    if resp.remote_disclosure:
        print(resp.remote_disclosure)
    if resp.status == "answered" and resp.answer:
        print("\nAnswer:")
        print(f"  {resp.answer}")
        print("\nCitations (verified in active package):")
        for c in resp.citations:
            print(f"  - [{c.evidence_id}] ({c.type}, {c.source}): {c.excerpt}")
        print("\nClaim checks:")
        for cl in resp.claims:
            print(
                f"  - citations={cl.citations_verified} numbers={cl.numbers_checked} "
                f"direction={cl.direction_checked} interpretation_pending_review={cl.interpretation_pending_review}"
            )
    elif resp.abstention:
        print(f"\nAbstained ({resp.abstention.status}): {resp.abstention.reason}")
        for m in resp.abstention.missing_evidence:
            print(f"  - Missing: {m}")
    print("\nLimits:")
    for lim in resp.limitations:
        print(f"  - {lim}")
    print(
        f"\nTrace: total={resp.trace.total_ms} ms | revisions={resp.trace.revisions_used} | "
        f"provider={resp.trace.provider} ({resp.trace.model}) | privacy={resp.trace.privacy_mode}"
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="atlas", description="Ask the Atlas local CLI (packages, offline explorer, verified Q&A)")
    ap.add_argument("--home", type=Path, default=None, help="Override ATLAS_HOME package directory")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_inst = sub.add_parser("install", help="Install an atlas package (demo, colitis, ccrcc, or from --source)")
    p_inst.add_argument("atlas_id")
    p_inst.add_argument("--source", type=Path, default=None, help="Folder with manifest.json and the package files, or the downloaded package .zip")
    p_inst.add_argument("--version", default=None, help="Expected or generated version")
    p_inst.add_argument("--source-kg", type=Path, default=None, help="Local kg.sqlite path for exporting colitis/ccrcc")
    p_inst.add_argument(
        "--local-full",
        action="store_true",
        help="Include 100% of local kg.sqlite for private personal research only (marks package redistributable=false)",
    )
    p_inst.add_argument("--json", action="store_true", dest="as_json")

    p_upd = sub.add_parser("update", help="Atomically update an installed atlas package")
    p_upd.add_argument("atlas_id")
    p_upd.add_argument("--source", type=Path, default=None)
    p_upd.add_argument("--version", default=None)
    p_upd.add_argument("--json", action="store_true", dest="as_json")

    p_rb = sub.add_parser("rollback", help="Revert an atlas package to its previous installed version")
    p_rb.add_argument("atlas_id")
    p_rb.add_argument("--json", action="store_true", dest="as_json")

    p_rm = sub.add_parser("remove", help="Remove only the selected atlas package")
    p_rm.add_argument("atlas_id")
    p_rm.add_argument("--json", action="store_true", dest="as_json")

    p_doc = sub.add_parser("doctor", help="Diagnose environment, installed packages, SHA-256 integrity, and adapters")
    p_doc.add_argument("--json", action="store_true", dest="as_json")

    p_exp = sub.add_parser("explore", help="Offline evidence explorer (no LLM, no network calls)")
    p_exp.add_argument("--atlas", default="demo", help="Installed atlas id (default: demo)")
    p_exp.add_argument("--version", default=None)
    p_exp.add_argument("--id", dest="ev_id", default=None, help="Inspect a single evidence record by EV:... ID")
    p_exp.add_argument("--gene", default=None, help="List evidence records linked to a gene")
    p_exp.add_argument("--query", default=None, help="Offline BM25/entity search")
    p_exp.add_argument("--cohorts", action="store_true", help="List cohorts in the active package")
    p_exp.add_argument("--limit", type=int, default=15)
    p_exp.add_argument("--json", action="store_true", dest="as_json")

    p_ask = sub.add_parser("ask", help="Run one verified question through the LangGraph flow")
    p_ask.add_argument("question")
    p_ask.add_argument("--atlas", default="demo")
    p_ask.add_argument("--version", default=None)
    p_ask.add_argument("--provider", choices=["mock", "api"], default="mock")
    p_ask.add_argument("--allow-remote", action="store_true", help="Explicitly consent to sending evidence excerpts to a remote API")
    p_ask.add_argument("--model", default=None)
    p_ask.add_argument("--mock-mode", choices=["normal", "fix_on_retry", "always_bad", "malformed", "provider_down"], default="normal")
    p_ask.add_argument("--json", action="store_true", dest="as_json")

    p_chat = sub.add_parser("chat", help="Interactive local Q&A session")
    p_chat.add_argument("--atlas", default="demo")
    p_chat.add_argument("--version", default=None)
    p_chat.add_argument("--provider", choices=["mock", "api"], default="mock")
    p_chat.add_argument("--allow-remote", action="store_true")
    p_chat.add_argument("--model", default=None)

    p_tr = sub.add_parser("traces", help="Inspect privacy notice, list traces, or verifiably delete/purge traces")
    tr_sub = p_tr.add_subparsers(dest="tr_cmd", required=True)
    tr_sub.add_parser("privacy", help="Print the privacy and retention notice")
    p_trl = tr_sub.add_parser("list", help="List recent redacted query traces")
    p_trl.add_argument("--limit", type=int, default=20)
    p_trl.add_argument("--json", action="store_true", dest="as_json")
    p_trd = tr_sub.add_parser("delete", help="Verifiably delete a single trace by query_id")
    p_trd.add_argument("query_id")
    p_trd.add_argument("--json", action="store_true", dest="as_json")
    p_trp = tr_sub.add_parser("purge", help="Purge traces (all, or older than --days)")
    p_trp.add_argument("--days", type=int, default=None)
    p_trp.add_argument("--json", action="store_true", dest="as_json")

    p_mcp = sub.add_parser("mcp", help="Run universal read-only MCP stdio server (also `mcp serve`) or print client setup config")
    p_mcp.add_argument("--server-name", dest="mcp_server_name", default=SERVER_NAME, help="Name the server announces (default colitis-atlas; agentic-atlas is the name of earlier configurations)")
    mcp_sub = p_mcp.add_subparsers(dest="mcp_cmd")
    p_mcp_srv = mcp_sub.add_parser("serve", help="Run the MCP server over stdio (the same as `mcp` with no subcommand)")
    p_mcp_srv.add_argument("--server-name", dest="sub_server_name", default=None)
    p_mcp_cfg = mcp_sub.add_parser("config", help="Print ready-to-paste MCP client configuration")
    p_mcp_cfg.add_argument("--client", choices=list(CLIENTS), default="generic")
    p_mcp_cfg.add_argument("--server-name", dest="sub_server_name", default=None, help="Key of the server in the client's configuration (default colitis-atlas)")

    args = ap.parse_args(argv)
    pm = PackageManager(home=args.home)

    try:
        if args.cmd == "install":
            res = pm.install(
                args.atlas_id,
                source=args.source,
                version=args.version,
                source_kg=args.source_kg,
                local_full=args.local_full,
            )
            if args.as_json:
                print(json.dumps(res, indent=2))
            else:
                print(
                    f"Installed {res['atlas_id']}@{res['version']} "
                    f"({res['total_bytes']:,} bytes in {res['elapsed_ms']} ms, redistributable={res['redistributable']}) -> {res['path']}"
                )
                if args.local_full:
                    print(
                        "WARNING: --local-full package includes all local kg.sqlite records and is marked "
                        "redistributable=False (private local research only; do NOT redistribute).",
                        file=sys.stderr,
                    )
                elif not res["redistributable"]:
                    print(
                        f"NOTE: {res['atlas_id']}@{res['version']} is marked redistributable=False "
                        "(confirm source licence before external redistribution).",
                        file=sys.stderr,
                    )
            return 0
        if args.cmd == "update":
            res = pm.update(args.atlas_id, source=args.source, version=args.version)
            print(json.dumps(res, indent=2) if args.as_json else f"Updated {res['atlas_id']} to {res['version']} (previous: {res['previous_version']})")
            return 0
        if args.cmd == "rollback":
            res = pm.rollback(args.atlas_id)
            print(json.dumps(res, indent=2) if args.as_json else f"Rolled back {res['atlas_id']} from {res['reverted_from']} to {res['active_version']}")
            return 0
        if args.cmd == "remove":
            res = pm.remove(args.atlas_id)
            print(json.dumps(res, indent=2) if args.as_json else f"Removed {res['atlas_id']}: {res['removed']}")
            return 0
        if args.cmd == "doctor":
            rep = pm.doctor()
            if args.as_json:
                print(json.dumps(rep, indent=2))
            else:
                print(f"atlas doctor: {'OK' if rep['ok'] else 'ISSUES FOUND'} | home={rep['atlas_home']}")
                for p in rep["packages"]:
                    print(f"  - {p['atlas_id']}@{p['version']}: integrity={p['integrity']}")
                print(f"  adapters: {rep['adapters']}")
            return 0 if rep["ok"] else 1
        if args.cmd == "explore":
            with pm.open_store(args.atlas, args.version) as st:
                if args.ev_id:
                    rec = st.explore_id(args.ev_id)
                    if not rec:
                        print(f"Evidence ID not found in {st.manifest.atlas_id}@{st.manifest.version}: {args.ev_id}", file=sys.stderr)
                        return 1
                    print(rec.model_dump_json(indent=2) if args.as_json else f"[{rec.evidence_id}] ({rec.atlas_id}@{rec.atlas_version}) {rec.excerpt}")
                    return 0
                if args.cohorts:
                    recs = st.list_cohorts()[:args.limit]
                elif args.gene:
                    recs = st.explore_gene(args.gene, limit=args.limit)
                elif args.query:
                    recs = st.retrieve(args.query, limit=args.limit)
                else:
                    summary = {"atlas": st.ref.model_dump(), "stats": st.stats(), "manifest": st.manifest.model_dump()}
                    print(json.dumps(summary, indent=2) if args.as_json else f"{st.manifest.atlas_id}@{st.manifest.version}: {summary['stats']}")
                    return 0
                if args.as_json:
                    print(json.dumps([r.model_dump() for r in recs], indent=2))
                else:
                    print(f"{st.manifest.atlas_id}@{st.manifest.version} ({len(recs)} records, offline):")
                    for r in recs:
                        print(f"  - [{r.evidence_id}] {r.excerpt}")
            return 0
        if args.cmd == "ask":
            req = QuestionRequest(
                question=args.question,
                atlas_id=args.atlas,
                version=args.version,
                provider=args.provider,
                allow_remote=args.allow_remote,
                model=args.model,
                mock_mode=args.mock_mode,
            )
            resp = ask_atlas(req, home=args.home)
            _print_answer(resp, as_json=args.as_json)
            return 0 if resp.status in ("answered", "abstained") else 1
        if args.cmd == "chat":
            print(f"Ask the Atlas interactive session (atlas={args.atlas}, provider={args.provider}). Type 'exit' to quit.")
            print(PRIVACY_NOTICE)
            while True:
                try:
                    q = input("\natlas> ").strip()
                except EOFError:
                    break
                if not q or q.lower() in ("exit", "quit", ":q"):
                    break
                req = QuestionRequest(
                    question=q,
                    atlas_id=args.atlas,
                    version=args.version,
                    provider=args.provider,
                    allow_remote=args.allow_remote,
                    model=args.model,
                )
                _print_answer(ask_atlas(req, home=args.home), as_json=False)
            return 0
        if args.cmd == "traces":
            ts = TraceStore(home=args.home)
            if args.tr_cmd == "privacy":
                print(PRIVACY_NOTICE)
                return 0
            if args.tr_cmd == "list":
                rows = [t.model_dump() for t in ts.list_traces(limit=args.limit)]
                print(json.dumps(rows, indent=2) if args.as_json else f"{len(rows)} trace(s) in {ts.log_path}")
                return 0
            if args.tr_cmd == "delete":
                res = ts.delete(args.query_id)
                print(json.dumps(res, indent=2) if args.as_json else f"Deleted {res['query_id']}: {res['deleted']} (verified_absent={res['verified_absent']})")
                return 0
            if args.tr_cmd == "purge":
                res = ts.purge(older_than_days=args.days)
                print(json.dumps(res, indent=2) if args.as_json else f"Purged {res['removed']} trace(s); {res['remaining']} remaining")
                return 0
        if args.cmd == "mcp":
            if args.mcp_cmd == "config":
                print(render_mcp_config(client=args.client, home=args.home, server_name=args.sub_server_name or args.mcp_server_name), end="")
                return 0
            run_stdio_server(home=args.home, server_name=getattr(args, "sub_server_name", None) or args.mcp_server_name)
            return 0
    except (PackageError, ValueError, PermissionError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
