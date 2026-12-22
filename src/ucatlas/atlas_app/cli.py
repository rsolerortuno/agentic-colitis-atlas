"""CLI entrypoint `atlas` for local package management, offline exploration, verified Q&A, and traces."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from .builder import init_atlas_project, preview_atlas_dir, validate_atlas_dir
from .contracts import AnswerResponse, QuestionRequest
from .graph_flow import ask_atlas
from .mcp_server import render_mcp_config, run_stdio_server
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
    p_inst.add_argument("--source", type=Path, default=None, help="Local directory containing manifest.json + package files")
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

    p_mcp = sub.add_parser("mcp", help="Run universal read-only MCP stdio server or print client setup config")
    mcp_sub = p_mcp.add_subparsers(dest="mcp_cmd")
    p_mcp_cfg = mcp_sub.add_parser("config", help="Print ready-to-paste MCP client configuration")
    p_mcp_cfg.add_argument(
        "--client",
        choices=["claude-desktop", "claude-code", "antigravity", "codex", "generic"],
        default="generic",
    )

    p_init = sub.add_parser("init", help="Scaffold a new documentary atlas workspace (Atlas Builder)")
    p_init.add_argument("dest_dir", type=Path)
    p_init.add_argument("--atlas-id", required=True)
    p_init.add_argument("--disease", required=True)
    p_init.add_argument("--title", default=None)
    p_init.add_argument("--version", default="0.1.0")
    p_init.add_argument("--language", default="en")
    p_init.add_argument("--maintainer", action="append", default=None)
    p_init.add_argument("--license", dest="license_str", default="UNLICENSED (author must confirm licence before redistribution)")
    p_init.add_argument("--provenance", default=None)
    p_init.add_argument("--contrast-label", default="in disease vs control")
    p_init.add_argument("--report-url", default=None)
    p_init.add_argument("--json", action="store_true", dest="as_json")

    p_val = sub.add_parser("validate", help="Validate manifest, checksums, IDs, citations, duplicates, and source ambiguity")
    p_val.add_argument("pkg_dir", type=Path)
    p_val.add_argument("--json", action="store_true", dest="as_json")

    p_prev = sub.add_parser("preview", help="Generate a safe read-only preview and issue log for a candidate atlas")
    p_prev.add_argument("pkg_dir", type=Path)
    p_prev.add_argument("--limit", type=int, default=5)
    p_prev.add_argument("--json", action="store_true", dest="as_json")

    p_srv = sub.add_parser("serve", help="Run the local FastAPI web UI and OpenAPI service over installed read-only packages")
    p_srv.add_argument("--host", default="127.0.0.1")
    p_srv.add_argument("--port", type=int, default=8000)
    p_srv.add_argument("--public-only", action="store_true", help="Expose only packages marked redistributable=True")

    p_fac = sub.add_parser("factory", help="Atlas Factory: discover datasets, validate config.yaml, and build new disease atlases")
    fac_sub = p_fac.add_subparsers(dest="fac_cmd", required=True)
    p_fdisc = fac_sub.add_parser("discover", help="Discover Open Targets disease metadata and candidate human GEO cohorts")
    p_fdisc.add_argument("--disease", required=True)
    p_fdisc.add_argument("--mondo", default=None)
    p_fdisc.add_argument("--max-cohorts", type=int, default=8)
    p_fval = fac_sub.add_parser("validate-config", help="Validate an Atlas Factory config.yaml and human approval gate")
    p_fval.add_argument("config_path", type=Path)
    p_fval.add_argument("--json", action="store_true", dest="as_json")
    p_fbld = fac_sub.add_parser("build", help="Deterministically build kg.sqlite, unified offline report.html, and package from config.yaml")
    p_fbld.add_argument("config_path", type=Path)
    p_fbld.add_argument("--output-dir", type=Path, default=None)
    p_fbld.add_argument("--install", action="store_true", help="Install the validated package into ATLAS_HOME after building")
    p_fbld.add_argument(
        "--draft-preview",
        action="store_true",
        help="Allow building an explicitly watermarked technical draft preview when human approval is pending (never bypasses production approval)",
    )
    p_fbld.add_argument(
        "--split-site",
        action="store_true",
        help="Also emit an optimized static site/ directory with local JS/data assets alongside single-file report.html",
    )
    p_fbld.add_argument("--json", action="store_true", dest="as_json")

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
                print(render_mcp_config(client=args.client, home=args.home), end="")
                return 0
            run_stdio_server(home=args.home)
            return 0
        if args.cmd == "init":
            res = init_atlas_project(
                args.dest_dir,
                atlas_id=args.atlas_id,
                disease=args.disease,
                title=args.title,
                version=args.version,
                language=args.language,
                maintainers=args.maintainer,
                license_str=args.license_str,
                provenance=args.provenance,
                contrast_label=args.contrast_label,
                report_url=args.report_url,
            )
            print(json.dumps(res, indent=2) if args.as_json else f"Initialized atlas workspace {res['atlas_id']}@{res['version']} -> {res['path']}")
            return 0
        if args.cmd == "validate":
            rep = validate_atlas_dir(args.pkg_dir)
            if args.as_json:
                print(json.dumps(rep, indent=2))
            else:
                state = "VALID (activation allowed)" if rep["valid"] else "INVALID (activation blocked)"
                print(f"atlas validate: {state} | atlas={rep['atlas_id']}@{rep['version']} | errors={rep['error_count']} warnings={rep['warning_count']}")
                for iss in rep["issues"]:
                    print(f"  - [{iss['severity'].upper()}] {iss['code']}: {iss['message']}")
            return 0 if rep["valid"] else 1
        if args.cmd == "preview":
            rep = preview_atlas_dir(args.pkg_dir, sample_limit=args.limit)
            if args.as_json:
                print(json.dumps(rep, indent=2))
            else:
                val = rep["validation"]
                print(f"atlas preview: {val['atlas_id']}@{val['version']} | valid={val['valid']} | errors={val['error_count']} warnings={val['warning_count']}")
                print(f"  counts: {val.get('summary', {})}")
                print(f"  cohorts: {len(rep['cohorts'])} | evidence_types: {len(rep['evidence_by_type'])}")
                for rec in rep["sample_records"]:
                    print(f"  - [{rec['evidence_id']}] {rec['excerpt']}")
                print("  rollback:")
                for g in rep["rollback_guidance"]:
                    print(f"    * {g}")
            return 0 if rep["validation"]["valid"] else 1
        if args.cmd == "serve":
            import uvicorn
            from .api import create_app

            app = create_app(home=args.home, public_only=args.public_only)
            uvicorn.run(app, host=args.host, port=args.port)
            return 0
        if args.cmd == "factory":
            from ..factory import build_atlas_from_config, discover_disease_datasets, validate_atlas_config

            if args.fac_cmd == "discover":
                res = discover_disease_datasets(args.disease, mondo_id=args.mondo, max_cohorts=args.max_cohorts)
                print(json.dumps(res, indent=2))
                return 0
            if args.fac_cmd == "validate-config":
                rep = validate_atlas_config(args.config_path)
                print(json.dumps(rep, indent=2) if args.as_json else f"factory validate-config: valid={rep['valid_schema']} ready_to_build={rep['ready_to_build']} issues={len(rep['issues'])}")
                return 0 if rep["ready_to_build"] else 1
            if args.fac_cmd == "build":
                res = build_atlas_from_config(
                    args.config_path,
                    output_dir=args.output_dir,
                    install_home=args.home if args.install else None,
                    allow_draft_preview=args.draft_preview,
                    emit_split_site=args.split_site,
                )
                print(json.dumps(res, indent=2) if args.as_json else f"Built {res['atlas_id']}@{res['version']} ({res['build_mode']}) -> report={res['report_html']} package={res['package_dir']}")
                return 0
    except (PackageError, ValueError, PermissionError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
