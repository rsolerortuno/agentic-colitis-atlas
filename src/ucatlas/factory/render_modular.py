"""Unified self-contained HTML report renderer for any Atlas Factory disease package.

Reuses the exact editorial stylesheet (`src/ucatlas/report_assets/style.css`), sticky section
dropdown navigation, KPI cards, multi-profile convergence rankings, 0..max_per_list calibrated
decision cards with explicit abstentions, adaptive omics-layer tabs, interactive Plotly charts,
and clickable EV:... evidence inspector/catalog of `reports/uc_report.html`.
"""
from __future__ import annotations

import html
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

STYLE_CSS_PATH = Path(__file__).resolve().parents[1] / "report_assets" / "style.css"

EXTRA_CSS = """
.tag.abstain{background:transparent;border:1px dashed var(--warn);color:var(--warn)}
.abstain-card{border:1px dashed var(--warn);background:color-mix(in srgb,var(--s4) 8%,var(--surface))}
.ev-pill{display:inline-block;font-family:ui-monospace,SFMono-Regular,Consolas,monospace;font-size:.72rem;background:var(--chip);color:var(--s1);border:1px solid var(--line);border-radius:6px;padding:1px 6px;margin:1px 3px 1px 0;cursor:pointer;text-decoration:none}
.ev-pill:hover{border-color:var(--s1);background:color-mix(in srgb,var(--s1) 10%,var(--surface))}
.layer-badge-on{background:var(--good);color:#fff}
.layer-badge-off{background:var(--chip);color:var(--muted)}
#evModalBackdrop{position:fixed;inset:0;background:rgba(28,28,27,.45);z-index:60;display:none;align-items:center;justify-content:center;padding:16px}
#evModalBackdrop.open{display:flex}
#evModal{background:var(--surface);border:1px solid var(--line);border-radius:14px;max-width:680px;width:100%;max-height:80vh;overflow-y:auto;padding:18px 20px;box-shadow:0 20px 48px rgba(28,28,27,.24)}
#evModal header{display:flex;align-items:center;justify-content:space-between;gap:12px;border-bottom:1px solid var(--line);padding-bottom:10px;margin-bottom:12px}
#evModal h3{margin:0;font-size:1rem}
#evModal .closebtn{border:1px solid var(--line);background:var(--chip);color:var(--ink);border-radius:8px;padding:4px 10px;cursor:pointer;font:inherit;font-size:.82rem}
#evModal pre{background:var(--chip);border:1px solid var(--line);border-radius:8px;padding:10px 12px;font-size:.78rem;overflow-x:auto;white-space:pre-wrap}
""".strip()


def _safe_json(obj: Any) -> str:
    return json.dumps(obj, ensure_ascii=True).replace("</", "<\\/")


def _ev_anchor(eid: str) -> str:
    return "ev-" + re.sub(r"[^a-zA-Z0-9_-]+", "-", eid).strip("-")


def _cite_pills(eids: list[str], ev_index: dict[str, int]) -> str:
    if not eids:
        return ""
    out = []
    for eid in eids:
        idx = ev_index.get(eid)
        label = f"[{idx}]" if idx is not None else eid
        anc = _ev_anchor(eid)
        out.append(
            f'<a class="cite ev-pill" href="#{anc}" data-ev-id="{html.escape(eid)}" '
            f'title="{html.escape(eid)}">{html.escape(label)}</a>'
        )
    return " ".join(out)


def _format_weights(weights: dict[str, float]) -> str:
    return ", ".join(f"{k} {v:.2f}" for k, v in weights.items())


def render_modular_report(
    *,
    manifest: dict[str, Any],
    stats: dict[str, Any],
    top_candidates: list[dict[str, Any]],
    volcano_points: list[dict[str, Any]],
    cohorts: list[dict[str, Any]],
    verified_findings: list[dict[str, Any]],
    abstentions: list[dict[str, Any]],
    drugs: list[dict[str, Any]],
    inputs_checksums: list[dict[str, Any]],
    dest_html: Path,
    layers_status: list[dict[str, Any]] | None = None,
    ranking_profiles: list[dict[str, Any]] | None = None,
    default_profile: str = "target",
    profile_top25: dict[str, list[dict[str, Any]]] | None = None,
    decisions: dict[str, Any] | None = None,
    uniprot_entries: list[dict[str, Any]] | None = None,
    cohort_heatmap: dict[str, Any] | None = None,
    evidence_catalog: list[dict[str, Any]] | None = None,
) -> Path:
    """Render a unified, self-contained HTML atlas matching the colitis report aesthetic and architecture."""
    base_css = STYLE_CSS_PATH.read_text(encoding="utf-8") if STYLE_CSS_PATH.exists() else ""

    title = html.escape(str(manifest.get("title") or manifest.get("atlas_id") or "Multi-Omics Atlas"))
    disease = html.escape(str(manifest.get("disease") or ""))
    atlas_id = html.escape(str(manifest.get("atlas_id") or ""))
    version = html.escape(str(manifest.get("version") or ""))
    lic = html.escape(str(manifest.get("license") or ""))
    provenance = html.escape(str(manifest.get("provenance") or ""))
    contrast_label = html.escape(str(manifest.get("contrast_label") or "in disease vs control"))
    redist = bool(manifest.get("redistributable", False))
    created_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    layers_status = layers_status or [
        {"key": "bulk_expression", "enabled": bool(cohorts), "notes": "GEO cohorts and meta-analysis"},
        {"key": "open_targets", "enabled": bool(drugs), "notes": "Open Targets associations and drug precedence"},
        {"key": "uniprot", "enabled": bool(uniprot_entries), "notes": "UniProtKB/Swiss-Prot reviewed annotations"},
    ]
    active_layer_keys = {x["key"] for x in layers_status if x.get("enabled")}
    uniprot_entries = uniprot_entries or []
    decisions = decisions or {"policy": {"min_per_list": 0, "max_per_list": 4}, "summary": {}, "blocks": []}
    dec_summary = decisions.get("summary") or {}
    dec_blocks = decisions.get("blocks") or []

    # Build unified evidence catalog & index
    ev_list: list[dict[str, Any]] = []
    ev_index: dict[str, int] = {}
    for item in (evidence_catalog or []):
        eid = str(item.get("id") or "")
        if not eid or eid in ev_index:
            continue
        ev_index[eid] = len(ev_list) + 1
        ev_list.append({**item, "anchor": _ev_anchor(eid)})

    # Ensure every cited evidence ID from findings/cohorts/candidates/drugs appears in the catalog
    def _ensure_ev(eid: str, etype: str, label: str, detail: str) -> None:
        if not eid or eid in ev_index:
            return
        ev_index[eid] = len(ev_list) + 1
        ev_list.append({"id": eid, "type": etype, "label": label, "detail": detail, "link": None, "anchor": _ev_anchor(eid)})

    for f in verified_findings:
        for eid in (f.get("evidence_ids") or []):
            _ensure_ev(eid, "verified_finding", str(f.get("gene") or "Finding"), str(f.get("statement") or ""))
    for co in cohorts:
        _ensure_ev(str(co.get("evidence_id") or ""), "cohort_metadata", str(co.get("gse_id") or ""), str(co.get("title") or ""))
    for c in top_candidates:
        _ensure_ev(str(c.get("evidence_id") or ""), "expression_meta", str(c.get("gene") or ""), f"log2FC {c.get('meta_log2fc', 0):+.2f}")
    for dr in drugs:
        _ensure_ev(str(dr.get("evidence_id") or ""), "open_targets_drug", f"{dr.get('drug')} -> {dr.get('gene')}", str(dr.get("max_clinical_stage") or ""))

    # Build adaptive categorized navigation menu (matching uc_report.html structure)
    nav_groups: list[tuple[str, list[tuple[str, list[tuple[str, str, str, str | None]]]]]] = []
    findings_tabs: list[tuple[str, str, str, str | None]] = [
        ("overview", "Overview", "Summary, KPIs, and layer coverage", None),
    ]
    if dec_blocks:
        chosen_n = str(dec_summary.get("chosen", 0))
        findings_tabs.append(("decision", "Target decision (0..max)", "Calibrated selection and abstentions", chosen_n))
    if top_candidates:
        findings_tabs.append(("candidates", "Convergence rankings", "Configurable multi-profile scores and top 25", str(len(top_candidates))))
    nav_groups.append(("Findings", [("Prioritisation", findings_tabs)]))

    omics_tabs: list[tuple[str, str, str, str | None]] = []
    if cohorts and "bulk_expression" in active_layer_keys:
        omics_tabs.append(("expression", "Expression & cohorts", "Volcano, cross-cohort heatmap, and GEO cohorts", str(len(cohorts))))
    if drugs and "open_targets" in active_layer_keys:
        omics_tabs.append(("clinical", "Open Targets & drugs", "Clinical drug precedence recorded in Open Targets", str(len(drugs))))
    if uniprot_entries and "uniprot" in active_layer_keys:
        omics_tabs.append(("proteins", "Proteins (UniProt)", "Reviewed human Swiss-Prot entries for top candidates", str(len(uniprot_entries))))
    if omics_tabs:
        nav_groups.append(("Omics layers", [("Active datasets", omics_tabs)]))

    nav_groups.append((
        "Trust and methods",
        [("Provenance", [
            ("provenance", "Evidence & provenance", "Frozen SHA-256 inputs, config weights, and evidence catalog", str(len(ev_list))),
        ])],
    ))

    nav_html_parts: list[str] = []
    for cat, subs in nav_groups:
        nav_html_parts.append(f'<div class="navcat"><h4>{html.escape(cat)}</h4>')
        for sub, items in subs:
            nav_html_parts.append(f'<div class="navsub"><span>{html.escape(sub)}</span>')
            for tid, label, desc, badge in items:
                b_html = f'<span class="n">{html.escape(badge)}</span>' if badge is not None else ""
                nav_html_parts.append(
                    f'<button class="tab" type="button" data-tab="{tid}" data-cat="{html.escape(cat)}">'
                    f'{html.escape(label)}{b_html}<small>{html.escape(desc)}</small></button>'
                )
            nav_html_parts.append("</div>")
        nav_html_parts.append("</div>")
    nav_menu_html = "".join(nav_html_parts)

    # KPI strip
    total_samples = sum(int(co.get("n_case", 0)) + int(co.get("n_control", 0)) for co in cohorts)
    chosen_total = int(dec_summary.get("chosen", 0))
    slots_total = int(dec_summary.get("slots_total", 0))
    abst_rate = float(dec_summary.get("abstention_rate", 0.0))
    active_n = len(active_layer_keys)
    total_layers = len(layers_status)

    # Verified findings HTML
    findings_html = "".join(
        f'<p class="claim"><strong>{html.escape(str(f.get("gene") or "Overview"))}</strong> — '
        f'{html.escape(str(f.get("statement") or ""))} '
        f'{_cite_pills(f.get("evidence_ids") or [], ev_index)}</p>'
        for f in verified_findings
    ) or '<p class="small">No verified findings emitted under the current thresholds.</p>'

    # "Where to look" cards (matching uc_report.html Overview layout)
    guide_cards: list[str] = []
    if dec_blocks:
        guide_cards.append(
            f'<div class="card"><h3><a href="#tab-decision">Calibrated target decision ({chosen_total}/{slots_total} nominated)</a></h3>'
            f'<p class="question">Which candidates meet every configured threshold — and where does the atlas abstain?</p>'
            f'<p class="small">Applies the configured <code>{decisions.get("policy", {}).get("min_per_list", 0)}..{decisions.get("policy", {}).get("max_per_list", 4)}</code> per-list rule across {len(dec_blocks)} profiles; abstention rate {abst_rate:.1%}.</p></div>'
        )
    if top_candidates:
        guide_cards.append(
            f'<div class="card"><h3><a href="#tab-candidates">Convergence rankings ({len(ranking_profiles or []) or 1} profiles)</a></h3>'
            f'<p class="question">How do the evidence streams combine under your config.yaml weights?</p>'
            f'<p class="small">Interactive switcher across all configured ranking profiles with component breakdowns and sortable top-25 tables.</p></div>'
        )
    if cohorts and "bulk_expression" in active_layer_keys:
        guide_cards.append(
            f'<div class="card"><h3><a href="#tab-expression">Expression &amp; cohorts ({len(cohorts)} GEO cohorts)</a></h3>'
            f'<p class="question">Which genes replicate across independent human studies?</p>'
            f'<p class="small">DerSimonian-Laird random-effects meta-analysis volcano plot, top-15 effect bar chart, and cross-cohort log2FC heatmap ({total_samples:,} samples).</p></div>'
        )
    if drugs and "open_targets" in active_layer_keys:
        guide_cards.append(
            f'<div class="card"><h3><a href="#tab-clinical">Open Targets clinical precedence ({len(drugs)} drug links)</a></h3>'
            f'<p class="question">Which genes already have clinical compounds in this disease?</p>'
            f'<p class="small">Reference table of clinical drug-target pairs from Open Targets Platform, linked to their evidence IDs.</p></div>'
        )
    guide_cards_html = "".join(guide_cards)

    # Layer status table (transparently explains active vs unconfigured layers)
    layer_rows_html = "".join(
        f'<tr><td><strong>{html.escape(str(l["key"]).replace("_", " "))}</strong></td>'
        f'<td><span class="tag {"layer-badge-on" if l.get("enabled") else "layer-badge-off"}">'
        f'{"active" if l.get("enabled") else "not configured"}</span></td>'
        f'<td>{html.escape(str(l.get("notes") or ""))}</td></tr>'
        for l in layers_status
    )

    # Decision panel HTML (exact uc_report.html decision_tab.html.j2 style + calibrated abstention cards)
    decision_blocks_html_parts: list[str] = []
    for blk in dec_blocks:
        w_str = _format_weights(blk.get("weights") or {})
        th = blk.get("thresholds") or {}
        decision_blocks_html_parts.append(
            f'<h3 class="group" id="decision-{html.escape(blk["key"])}">{html.escape(blk["title"])}</h3>'
            f'<p class="small">{html.escape(blk.get("description") or "")} '
            f'Weights: <code>{html.escape(w_str)}</code> · Thresholds: score ≥ {th.get("min_score", 0):.2f}, '
            f'|log2FC| ≥ {th.get("min_abs_log2fc", 0):.2f}, padj ≤ {th.get("max_padj", 0.05):g}, '
            f'sig cohorts ≥ {th.get("min_cohorts_sig", 0)} ({blk.get("eligible_count", 0)} eligible).</p>'
            f'<div class="grid">'
        )
        for idx, card in enumerate(blk.get("cards") or [], 1):
            dr_str = ", ".join(card.get("drugs") or [])
            tags = [
                f'<span class="tag t">score {card["score"]:.3f}</span>',
                f'<span class="tag">{html.escape(str(card.get("direction") or ""))}</span>',
                f'<span class="tag ok">verified</span>',
            ]
            if dr_str:
                tags.append('<span class="tag b">clinical precedence</span>')
            else:
                tags.append('<span class="tag fic">no disease drug in OT</span>')
            if card.get("uniprot_accession"):
                tags.append(f'<span class="tag">UniProt {html.escape(str(card["uniprot_accession"]))}</span>')

            decision_blocks_html_parts.append(
                f'<div class="card cand claim">'
                f'<h3>{idx}. {html.escape(card["gene"])}</h3>'
                f'<div class="meta">{"".join(tags)}</div>'
                f'<p class="small">Meta log2FC {card["meta_log2fc"]:+.2f} (padj {card["meta_padj"]:.2e}, I²={card["i2"]:.2f}); '
                f'significant in {card["n_cohorts_sig"]}/{card["cohorts"]} cohorts; OT score {card["ot_score"]:.3f} (genetics {card["ot_genetic"]:.3f}).'
                + (f' Drugs: {html.escape(dr_str)}.' if dr_str else '')
                + f'</p>'
                f'<p><strong>Verified rationale.</strong> {html.escape(card["statement"])} {_cite_pills(card.get("evidence_ids") or [], ev_index)}</p>'
                f'</div>'
            )
        for ab in (blk.get("abstentions") or []):
            decision_blocks_html_parts.append(
                f'<div class="card cand abstain-card">'
                f'<h3>Calibrated abstention ({ab.get("nominated", 0)}/{ab.get("max_slots", 4)} filled)</h3>'
                f'<div class="meta"><span class="tag abstain">{html.escape(str(ab.get("status") or "insufficient_evidence"))}</span>'
                f'<span class="tag warn">{ab.get("slots", 1)} slot(s) abstained</span></div>'
                f'<p>{html.escape(str(ab.get("reason") or ""))}</p>'
                f'</div>'
            )
        decision_blocks_html_parts.append("</div>")
        if blk.get("not_chosen"):
            decision_blocks_html_parts.append(
                f'<p class="small"><strong>Other eligible genes not chosen in this list:</strong> '
                f'{html.escape(", ".join(blk["not_chosen"]))}.</p>'
            )
    decision_blocks_html = "".join(decision_blocks_html_parts)

    # Profile switcher chips + initial Top 25 table
    profiles_meta = ranking_profiles or [
        {
            "key": default_profile,
            "title": "Convergence target ranking",
            "description": "Default convergence score.",
            "weights": {"expression": 0.45, "replication": 0.25, "genetics": 0.15, "open_targets": 0.15},
        }
    ]
    profile_map = profile_top25 or {default_profile: top_candidates}
    profile_chips_html = "".join(
        f'<button type="button" class="chip" data-profile="{html.escape(p["key"])}" '
        f'aria-pressed="{"true" if p["key"] == default_profile else "false"}">'
        f'{html.escape(p["title"])}</button>'
        for p in profiles_meta
    )

    cand_rows_html = "".join(
        f'<tr><td>{i + 1}</td><td><strong>{html.escape(str(c["gene"]))}</strong></td>'
        f'<td class="num"><span class="score" style="width:{int(round(c["score"] * 56))}px"></span>{c["score"]:.3f}</td>'
        f'<td class="num">{c["meta_log2fc"]:+.2f}</td>'
        f'<td class="num">{c["meta_padj"]:.2e}</td>'
        f'<td class="num">{c["n_cohorts_sig"]}/{c.get("cohorts", len(cohorts))}</td>'
        f'<td class="num">{c["ot_score"]:.3f}</td>'
        f'<td class="num">{c.get("ot_genetic", 0.0):.3f}</td>'
        f'<td>{html.escape(", ".join(c.get("drugs") or []) or "none recorded")}</td>'
        f'<td>{html.escape(str(c.get("uniprot_accession") or "—"))}</td>'
        f'<td class="cites">{_cite_pills(c.get("evidence_ids") or ([c["evidence_id"]] if c.get("evidence_id") else []), ev_index)}</td></tr>'
        for i, c in enumerate(top_candidates)
    )

    weight_rows_html = "".join(
        f'<tr><td><strong>{html.escape(p["key"])}</strong></td>'
        f'<td>{html.escape(p["title"])}</td>'
        f'<td><code>{html.escape(_format_weights(p.get("weights") or {}))}</code></td>'
        f'<td>score ≥ {p.get("min_score", 0):.2f}, |log2FC| ≥ {p.get("min_abs_log2fc", 0):.2f}, padj ≤ {p.get("max_padj", 0.05):g}, sig ≥ {p.get("min_cohorts_sig", 0)}</td></tr>'
        for p in profiles_meta
    )

    cohort_rows_html = "".join(
        f'<tr><td><strong><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={html.escape(str(co["gse_id"]))}" target="_blank" rel="noopener">{html.escape(str(co["gse_id"]))}</a></strong></td>'
        f'<td class="wrap">{html.escape(str(co.get("title") or ""))}</td>'
        f'<td>{html.escape(str(co.get("platform") or ""))}</td>'
        f'<td class="num">{co.get("n_case", 0)} vs {co.get("n_control", 0)}</td>'
        f'<td class="num">{co.get("genes_tested", 0):,}</td>'
        f'<td class="num">{co.get("genes_sig", 0):,}</td>'
        f'<td>{_cite_pills([co["evidence_id"]] if co.get("evidence_id") else [], ev_index)}</td></tr>'
        for co in cohorts
    )

    drug_rows_html = "".join(
        f'<tr><td><strong>{html.escape(str(dr.get("gene") or ""))}</strong></td>'
        f'<td>{html.escape(str(dr.get("drug") or ""))}</td>'
        f'<td><span class="tag">{html.escape(str(dr.get("max_clinical_stage") or ""))}</span></td>'
        f'<td>{_cite_pills([dr["evidence_id"]] if dr.get("evidence_id") else [], ev_index)}</td></tr>'
        for dr in drugs[:100]
    )

    uniprot_rows_html = "".join(
        f'<tr><td><strong>{html.escape(str(u.get("gene") or ""))}</strong></td>'
        f'<td><a href="{html.escape(str(u.get("url") or "#"))}" target="_blank" rel="noopener">{html.escape(str(u.get("accession") or ""))}</a></td>'
        f'<td class="wrap">{html.escape(str(u.get("protein_name") or ""))}</td>'
        f'<td>{_cite_pills([u["evidence_id"]] if u.get("evidence_id") else [], ev_index)}</td></tr>'
        for u in uniprot_entries
    )

    inp_rows_html = "".join(
        f'<tr><td><strong>{html.escape(str(inp.get("name") or ""))}</strong></td>'
        f'<td class="wrap">{html.escape(str(inp.get("source") or ""))}</td>'
        f'<td class="num">{inp.get("bytes", 0):,}</td>'
        f'<td><code>{html.escape(str(inp.get("sha256") or "")[:16])}…</code></td></tr>'
        for inp in inputs_checksums
    )

    ev_rows_html = "".join(
        f'<div class="ev" id="{html.escape(e["anchor"])}"><strong>[{i + 1}]</strong> '
        f'<span class="tag">{html.escape(str(e["type"]).replace("_", " "))}</span> '
        + (f'<a href="{html.escape(str(e["link"]))}" target="_blank" rel="noopener">{html.escape(str(e["label"]))}</a>'
           if e.get("link") else html.escape(str(e["label"])))
        + f' — {html.escape(str(e["detail"]))} <code>{html.escape(str(e["id"]))}</code></div>'
        for i, e in enumerate(ev_list)
    )

    # Conditional panels (only rendered for active populated layers — zero broken empty tabs)
    clinical_panel_html = ""
    if drugs and "open_targets" in active_layer_keys:
        clinical_panel_html = f"""
<section class="panel" id="tab-clinical" data-name="clinical">
  <div class="plainbox"><b>In plain words.</b> Genes that already have a clinical compound recorded for this disease in Open Targets. They serve as positive controls and repurposing reference points.</div>
  <h2>Open Targets clinical drug precedence</h2>
  <div class="filters"><input class="search" id="drugFilter" type="search" placeholder="Filter gene or drug..." aria-label="Filter drugs"></div>
  <div class="tw"><table id="drugTable">
    <thead><tr><th>Gene</th><th>Drug</th><th>Max Clinical Stage</th><th>Evidence</th></tr></thead>
    <tbody>{drug_rows_html}</tbody>
  </table></div>
</section>
"""

    proteins_panel_html = ""
    if uniprot_entries and "uniprot" in active_layer_keys:
        proteins_panel_html = f"""
<section class="panel" id="tab-proteins" data-name="proteins">
  <div class="plainbox"><b>In plain words.</b> Reviewed human Swiss-Prot protein records fetched from UniProt for the top-ranked candidates.</div>
  <h2>Reviewed proteins (UniProtKB/Swiss-Prot)</h2>
  <div class="tw"><table>
    <thead><tr><th>Gene</th><th>Accession</th><th>Protein name</th><th>Evidence</th></tr></thead>
    <tbody>{uniprot_rows_html}</tbody>
  </table></div>
</section>
"""

    decision_panel_html = ""
    if dec_blocks:
        cond_cov = dec_summary.get("conditional_coverage")
        cond_cov_str = f"{cond_cov:.1%}" if isinstance(cond_cov, (int, float)) else "n/a (100% abstained)"
        decision_panel_html = f"""
<section class="panel" id="tab-decision" data-name="decision">
  <div class="plainbox"><b>In plain words.</b> Deterministic calibrated selection from each configured profile list. Lists nominate between <b>{decisions.get("policy", {}).get("min_per_list", 0)}</b> and <b>{decisions.get("policy", {}).get("max_per_list", 4)}</b> genes and explicitly abstain with <code>insufficient_evidence</code> whenever candidates do not meet the pre-specified thresholds.</div>
  <h2>Calibrated target decision (0..{decisions.get("policy", {}).get("max_per_list", 4)} per list)</h2>
  <div class="kpis">
    <div class="kpi"><b>{chosen_total} / {slots_total}</b><span>target slots nominated</span></div>
    <div class="kpi"><b>{int(dec_summary.get("abstained_slots", 0))}</b><span>explicitly abstained slots</span></div>
    <div class="kpi"><b>{abst_rate:.1%}</b><span>calibrated abstention rate</span></div>
    <div class="kpi"><b>{cond_cov_str}</b><span>conditional verification coverage</span></div>
  </div>
  {decision_blocks_html}
  <div class="howbox"><h4>How the calibrated decision rule works</h4><ul>
    <li>Every profile list applies the weights and thresholds declared in <code>config.yaml</code> before inspecting outputs.</li>
    <li>Each list nominates up to <code>max_per_list</code> genes (minimum <code>min_per_list = {decisions.get("policy", {}).get("min_per_list", 0)}</code>); unfilled slots are recorded as structured <code>insufficient_evidence</code> abstentions rather than forcing weak candidates.</li>
    <li>Every rationale statement cites frozen <code>EV:...</code> records and passed <code>ucatlas.verify.Verifier</code> and <code>ucatlas.decision.check_generic_selection</code> with zero errors.</li>
  </ul></div>
  <div class="note"><strong>How to read this.</strong> These are computational hypotheses ranked from public datasets; none has been validated in the laboratory or clinic by this automated build.</div>
</section>
"""

    ev_lookup_json = _safe_json({e["id"]: e for e in ev_list})
    profile_payload_json = _safe_json({
        "default_profile": default_profile,
        "profiles": profiles_meta,
        "top25": profile_map,
        "ev_index": ev_index,
        "n_cohorts": len(cohorts),
    })

    doc = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
{base_css}
{EXTRA_CSS}
</style>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js" defer></script>
</head>
<body>
<div class="top"><div class="wrap">
  <div class="brand"><h1>{title}</h1>
    <span class="sub">{disease} · agentic multi-omics Atlas Factory · package <code>{atlas_id}@{version}</code> · generated {created_date}</span></div>
  <nav class="nav" aria-label="Sections">
    <button class="navbtn" type="button" id="navbtn" aria-expanded="false" aria-controls="navmenu">
      <span class="lbl">&#9776; Sections</span><span class="crumb" id="navcrumb"></span><span class="caret">&#9662;</span></button>
    <button class="navstep" type="button" id="navprev" aria-label="Previous section">&#8592;</button>
    <button class="navstep" type="button" id="navnext" aria-label="Next section">&#8594;</button>
    <div class="navmenu" id="navmenu" hidden>{nav_menu_html}</div>
  </nav>
</div></div>

<main class="wrap">

<!-- ================================================================ OVERVIEW -->
<section class="panel on" id="tab-overview" data-name="overview">
  <div class="plainbox"><b>Unified Atlas Template.</b> Built deterministically from a human-approved <code>config.yaml</code> using the same layout, verification engine, and calibrated 0..{decisions.get("policy", {}).get("max_per_list", 4)} abstention rules as the Ulcerative Colitis reference atlas. Contrast: <b>{contrast_label}</b>.</div>
  <div class="kpis">
    <div class="kpi"><b>{len(cohorts)}</b><span>human expression cohorts ({total_samples:,} samples)</span></div>
    <div class="kpi"><b>{stats.get("nodes", 0):,}</b><span>genes &amp; nodes in graph</span></div>
    <div class="kpi"><b>{stats.get("claims", 0):,}</b><span>evidence-backed claims</span></div>
    <div class="kpi"><b>{len(verified_findings)}</b><span>deterministically verified findings</span></div>
    <div class="kpi"><b>{chosen_total}/{slots_total}</b><span>calibrated nominations ({abst_rate:.0%} abstained)</span></div>
    <div class="kpi"><b>{active_n}/{total_layers}</b><span>omics layers configured</span></div>
  </div>
  <div class="note"><strong>Verification boundary.</strong> Every claim below passed deterministic citation, gene-linkage, numeric, and direction checks against <code>{atlas_id}@{version}</code> (redistributable: <code>{redist}</code>). No laboratory or clinical validation; scientific interpretation remains subject to human specialist review.</div>
  <h2>Summary of verified findings</h2>
  <p class="small">Click any citation pill <code>[#]</code> to inspect the stored evidence record directly or jump to its catalog entry.</p>
  {findings_html}
  <h2>Where to look, by what you are after</h2>
  <div class="grid">{guide_cards_html}</div>
  <h2>Configured omics layers</h2>
  <p class="small">Tabs adapt automatically to the layers enabled in <code>config.yaml</code>. Unconfigured layers are transparently marked below rather than rendering empty panels.</p>
  <div class="tw"><table>
    <thead><tr><th>Layer</th><th>Status</th><th>Notes</th></tr></thead>
    <tbody>{layer_rows_html}</tbody>
  </table></div>
</section>

{decision_panel_html}

<!-- ================================================================ CANDIDATES -->
<section class="panel" id="tab-candidates" data-name="candidates">
  <div class="plainbox"><b>In plain words.</b> Multi-stream convergence rankings computed deterministically from the weights declared in <code>config.yaml</code>. Switch profiles below to inspect how weight changes re-order the top 25 genes.</div>
  <h2>Convergence rankings</h2>
  <div class="filters" id="profileChips">{profile_chips_html}</div>
  <p class="lede" id="profileDesc"></p>
  <div class="plot" id="streamStackPlot" style="height:360px;margin-bottom:16px;"></div>
  <div class="filters">
    <input class="search" id="candFilter" type="search" placeholder="Filter gene symbol or drug..." aria-label="Filter candidates">
  </div>
  <div class="tw"><table class="t25" id="candTable">
    <thead><tr><th>#</th><th>Gene</th><th>Score</th><th>Meta log2FC</th><th>Meta padj</th><th>Sig cohorts</th><th>OT score</th><th>OT genetics</th><th>Drugs</th><th>UniProt</th><th>Evidence</th></tr></thead>
    <tbody>{cand_rows_html}</tbody>
  </table></div>
  <div class="howbox calc"><h4>Configured ranking profiles (from <code>config.yaml</code>)</h4>
    <div class="tw"><table>
      <thead><tr><th>Profile</th><th>Title</th><th>Weights</th><th>Selection thresholds</th></tr></thead>
      <tbody>{weight_rows_html}</tbody>
    </table></div>
  </div>
</section>

<!-- ================================================================ EXPRESSION -->
<section class="panel" id="tab-expression" data-name="expression">
  <div class="plainbox"><b>In plain words.</b> Random-effects meta-analysis across the {len(cohorts)} human GEO cohorts approved in <code>config.yaml</code> ({contrast_label}).</div>
  <h2>Expression meta-analysis &amp; cross-cohort consistency</h2>
  <div class="grid two">
    <div class="plot" id="volcanoPlot" style="height:360px;"></div>
    <div class="plot" id="barPlot" style="height:360px;"></div>
  </div>
  <div class="plot" id="cohortHeatmap" style="height:380px;margin-top:14px;"></div>
  <h3>Human-approved cohorts ({len(cohorts)})</h3>
  <div class="tw"><table>
    <thead><tr><th>GSE</th><th>Title</th><th>Platform</th><th class="num">Cases vs Controls</th><th class="num">Genes tested</th><th class="num">Sig (padj&lt;0.05)</th><th>Evidence</th></tr></thead>
    <tbody>{cohort_rows_html}</tbody>
  </table></div>
</section>

{clinical_panel_html}
{proteins_panel_html}

<!-- ================================================================ PROVENANCE -->
<section class="panel" id="tab-provenance" data-name="provenance">
  <div class="plainbox"><b>In plain words.</b> Complete reproducibility trail: frozen input SHA-256 checksums, licence terms, and searchable evidence records cited in this report.</div>
  <h2>Provenance, frozen checksums &amp; licence</h2>
  <p><strong>Package:</strong> <code>{atlas_id}@{version}</code> · <strong>Redistributable:</strong> <code>{redist}</code></p>
  <p><strong>Licence:</strong> {lic}</p>
  <p><strong>Provenance:</strong> {provenance}</p>
  <h3>Frozen input checksums ({len(inputs_checksums)})</h3>
  <div class="tw"><table>
    <thead><tr><th>Input</th><th>Source</th><th class="num">Bytes</th><th>SHA-256</th></tr></thead>
    <tbody>{inp_rows_html}</tbody>
  </table></div>
  <h2>Evidence catalog ({len(ev_list)} records)</h2>
  <div class="filters"><input class="search" id="esearch" type="search" placeholder="Filter evidence (gene, type, id)" aria-label="Filter evidence records"><span class="small" id="ecount"></span></div>
  <div id="evlist">{ev_rows_html}</div>
</section>

</main>

<div class="wrap"><footer>{title} · Built with Agentic Multi-Omics Atlas Factory ({atlas_id}@{version}). {lic}. Research prototype; not medical advice.</footer></div>

<div id="evModalBackdrop" role="dialog" aria-modal="true" aria-labelledby="evModalTitle">
  <div id="evModal">
    <header>
      <h3 id="evModalTitle">Evidence record</h3>
      <button type="button" class="closebtn" id="evModalClose">Close</button>
    </header>
    <div id="evModalBody"></div>
    <p class="small" style="margin-top:10px"><a id="evModalJump" href="#tab-provenance">Jump to full Evidence catalog entry →</a></p>
  </div>
</div>

<script>
(function(){{
  var VOLCANO = {_safe_json(volcano_points)};
  var TOP_CANDS = {_safe_json(top_candidates[:15])};
  var HEATMAP = {_safe_json(cohort_heatmap or {"cohorts": [], "genes": [], "z": []})};
  var PROFILES = {profile_payload_json};
  var EV_MAP = {ev_lookup_json};

  var panels = [].slice.call(document.querySelectorAll('.panel'));
  var tabs = [].slice.call(document.querySelectorAll('.tab'));
  var nb = document.getElementById('navbtn'), nm = document.getElementById('navmenu');
  var plottedExpr = false;
  var activeProfile = PROFILES.default_profile;

  function esc(t){{ var d = document.createElement('div'); d.textContent = String(t == null ? '' : t); return d.innerHTML; }}
  function closeMenu(){{ if(nm && !nm.hidden){{ nm.hidden = true; nb.setAttribute('aria-expanded','false'); }} }}

  function resizePlots(p){{
    if(!window.Plotly || !p) return;
    [].slice.call(p.querySelectorAll('.js-plotly-plot')).forEach(function(d){{ try{{ Plotly.Plots.resize(d); }}catch(e){{}} }});
  }}

  function renderProfile(key){{
    activeProfile = key;
    var prof = (PROFILES.profiles || []).filter(function(p){{ return p.key === key; }})[0] || (PROFILES.profiles || [])[0];
    var rows = (PROFILES.top25 || {{}})[key] || [];
    var descEl = document.getElementById('profileDesc');
    if(descEl && prof){{
      var w = Object.keys(prof.weights || {{}}).map(function(k){{ return k + ' ' + Number(prof.weights[k]).toFixed(2); }}).join(', ');
      descEl.textContent = (prof.description || prof.title) + ' Weights: ' + w + '.';
    }}
    [].slice.call(document.querySelectorAll('#profileChips .chip')).forEach(function(c){{
      c.setAttribute('aria-pressed', c.getAttribute('data-profile') === key ? 'true' : 'false');
    }});
    var tb = document.querySelector('#candTable tbody');
    if(tb){{
      tb.innerHTML = rows.map(function(c, i){{
        var eids = (c.evidence_ids && c.evidence_ids.length) ? c.evidence_ids : (c.evidence_id ? [c.evidence_id] : []);
        var cites = eids.map(function(eid){{
          var idx = (PROFILES.ev_index || {{}})[eid];
          var lbl = idx ? '[' + idx + ']' : eid;
          return '<a class="cite ev-pill" href="#ev-' + eid.replace(/[^a-zA-Z0-9_-]+/g,'-') + '" data-ev-id="' + esc(eid) + '">' + esc(lbl) + '</a>';
        }}).join(' ');
        return '<tr><td>' + (i+1) + '</td><td><strong>' + esc(c.gene) + '</strong></td>'
          + '<td class="num"><span class="score" style="width:' + Math.round((c.score || 0)*56) + 'px"></span>' + Number(c.score || 0).toFixed(3) + '</td>'
          + '<td class="num">' + (c.meta_log2fc >= 0 ? '+' : '') + Number(c.meta_log2fc || 0).toFixed(2) + '</td>'
          + '<td class="num">' + Number(c.meta_padj || 1).toExponential(2) + '</td>'
          + '<td class="num">' + (c.n_cohorts_sig || 0) + '/' + (c.cohorts || PROFILES.n_cohorts || 1) + '</td>'
          + '<td class="num">' + Number(c.ot_score || 0).toFixed(3) + '</td>'
          + '<td class="num">' + Number(c.ot_genetic || 0).toFixed(3) + '</td>'
          + '<td>' + esc((c.drugs && c.drugs.length) ? c.drugs.join(', ') : 'none recorded') + '</td>'
          + '<td>' + esc(c.uniprot_accession || '—') + '</td>'
          + '<td class="cites">' + cites + '</td></tr>';
      }}).join('');
    }}
    if(window.Plotly && prof && rows.length){{
      var streams = Object.keys(prof.weights || {{}});
      var palette = ['#2a78d6','#1baf7a','#eb6834','#6250d6','#eda100','#e87ba4'];
      var top15 = rows.slice(0, 15);
      var traces = streams.map(function(s, si){{
        return {{
          type: 'bar', name: s,
          x: top15.map(function(r){{ return r.gene; }}),
          y: top15.map(function(r){{ return (r.weighted_components && r.weighted_components[s] != null) ? r.weighted_components[s] : 0; }}),
          marker: {{ color: palette[si % palette.length] }}
        }};
      }});
      Plotly.newPlot('streamStackPlot', traces, {{
        barmode: 'stack', title: prof.title + ' — weighted stream contribution (top 15)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 12 }},
        yaxis: {{ title: 'Weighted score', gridcolor: 'rgba(137,135,129,.22)' }},
        margin: {{ t: 44, l: 52, r: 20, b: 56 }}, legend: {{ orientation: 'h', y: -0.22 }}
      }}, {{ responsive: true }});
    }}
  }}

  function renderExprPlots(){{
    if(plottedExpr || !window.Plotly) return;
    plottedExpr = true;
    if(VOLCANO.length && document.getElementById('volcanoPlot')){{
      Plotly.newPlot('volcanoPlot', [{{
        type: 'scattergl', mode: 'markers',
        x: VOLCANO.map(function(d){{ return d.log2fc; }}),
        y: VOLCANO.map(function(d){{ return d.neg_log10_padj; }}),
        text: VOLCANO.map(function(d){{ return d.gene; }}),
        marker: {{ size: 6, color: VOLCANO.map(function(d){{ return d.sig ? (d.log2fc >= 0 ? '#e34948' : '#2a78d6') : '#c9c8c0'; }}), opacity: 0.82 }}
      }}], {{
        title: 'Random-Effects Meta-Analysis Volcano',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 12 }},
        xaxis: {{ title: 'Pooled log2FC', gridcolor: 'rgba(137,135,129,.22)' }},
        yaxis: {{ title: '-log10(padj)', gridcolor: 'rgba(137,135,129,.22)' }},
        margin: {{ t: 42, l: 55, r: 18, b: 48 }}
      }}, {{ responsive: true }});
    }}
    if(TOP_CANDS.length && document.getElementById('barPlot')){{
      Plotly.newPlot('barPlot', [{{
        type: 'bar',
        x: TOP_CANDS.map(function(d){{ return d.gene; }}),
        y: TOP_CANDS.map(function(d){{ return d.meta_log2fc; }}),
        marker: {{ color: TOP_CANDS.map(function(d){{ return d.meta_log2fc >= 0 ? '#eb6834' : '#2a78d6'; }}) }}
      }}], {{
        title: 'Top 15 Ranked Candidates (Pooled log2FC)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 12 }},
        yaxis: {{ title: 'Meta log2FC', gridcolor: 'rgba(137,135,129,.22)' }},
        margin: {{ t: 42, l: 55, r: 18, b: 56 }}
      }}, {{ responsive: true }});
    }}
    if(HEATMAP.genes && HEATMAP.genes.length && HEATMAP.cohorts && HEATMAP.cohorts.length && document.getElementById('cohortHeatmap')){{
      Plotly.newPlot('cohortHeatmap', [{{
        type: 'heatmap',
        x: HEATMAP.cohorts, y: HEATMAP.genes, z: HEATMAP.z,
        colorscale: 'RdBu', reversescale: true, zmid: 0,
        colorbar: {{ title: 'log2FC' }}
      }}], {{
        title: 'Per-Cohort log2FC Consistency (Top 15 Candidates)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 12 }},
        margin: {{ t: 42, l: 90, r: 20, b: 50 }}
      }}, {{ responsive: true }});
    }}
  }}

  function show(name, push){{
    var p = document.getElementById('tab-' + name) || document.getElementById('tab-overview');
    name = p.getAttribute('data-name');
    panels.forEach(function(x){{ x.classList.toggle('on', x === p); }});
    tabs.forEach(function(t){{ t.setAttribute('aria-selected', t.getAttribute('data-tab') === name ? 'true' : 'false'); }});
    var cur = tabs.filter(function(t){{ return t.getAttribute('data-tab') === name; }})[0], cr = document.getElementById('navcrumb');
    if(cur && cr){{
      cr.innerHTML = '';
      var c = document.createElement('span'), b = document.createElement('b');
      c.className = 'cat'; c.textContent = cur.getAttribute('data-cat') + ' › ';
      b.textContent = cur.firstChild.textContent;
      cr.appendChild(c); cr.appendChild(b);
    }}
    closeMenu();
    if(name === 'candidates') renderProfile(activeProfile);
    if(name === 'expression') renderExprPlots();
    resizePlots(p);
    if(push !== false){{ try{{ history.replaceState(null,'','#tab='+name); }}catch(e){{}} }}
  }}

  tabs.forEach(function(t){{ t.addEventListener('click', function(){{ show(t.getAttribute('data-tab')); window.scrollTo(0,0); }}); }});
  if(nb){{ nb.addEventListener('click', function(e){{ e.stopPropagation(); var open = nm.hidden; nm.hidden = !open; nb.setAttribute('aria-expanded', open ? 'true' : 'false'); }}); }}
  document.addEventListener('click', function(e){{ if(nm && !nm.hidden && !e.target.closest('#navmenu,#navbtn')) closeMenu(); }});
  function step(d){{
    var i = tabs.map(function(t){{ return t.getAttribute('aria-selected'); }}).indexOf('true');
    var t = tabs[(i + d + tabs.length) % tabs.length];
    show(t.getAttribute('data-tab')); window.scrollTo(0,0);
  }}
  document.getElementById('navprev').addEventListener('click', function(){{ step(-1); }});
  document.getElementById('navnext').addEventListener('click', function(){{ step(1); }});

  // Profile chips
  [].slice.call(document.querySelectorAll('#profileChips .chip')).forEach(function(chip){{
    chip.addEventListener('click', function(){{ renderProfile(chip.getAttribute('data-profile')); }});
  }});

  // Table filters
  var cf = document.getElementById('candFilter');
  if(cf){{ cf.addEventListener('input', function(){{
    var q = cf.value.trim().toUpperCase();
    [].slice.call(document.querySelectorAll('#candTable tbody tr')).forEach(function(tr){{
      tr.style.display = !q || tr.textContent.toUpperCase().indexOf(q) >= 0 ? '' : 'none';
    }});
  }}); }}
  var df = document.getElementById('drugFilter');
  if(df){{ df.addEventListener('input', function(){{
    var q = df.value.trim().toUpperCase();
    [].slice.call(document.querySelectorAll('#drugTable tbody tr')).forEach(function(tr){{
      tr.style.display = !q || tr.textContent.toUpperCase().indexOf(q) >= 0 ? '' : 'none';
    }});
  }}); }}

  // Evidence search filter
  var evRows = [].slice.call(document.querySelectorAll('#evlist .ev')), es = document.getElementById('esearch');
  function efilt(){{
    var s = (es ? es.value : '').trim().toLowerCase(), n = 0;
    evRows.forEach(function(e){{ var v = !s || e.textContent.toLowerCase().indexOf(s) >= 0; e.style.display = v ? '' : 'none'; if(v) n++; }});
    var ec = document.getElementById('ecount'); if(ec) ec.textContent = n + ' of ' + evRows.length + ' shown';
  }}
  if(es){{ es.addEventListener('input', efilt); efilt(); }}

  // Evidence Inspector modal & hash links
  var backdrop = document.getElementById('evModalBackdrop');
  var modalBody = document.getElementById('evModalBody');
  var modalTitle = document.getElementById('evModalTitle');
  var modalJump = document.getElementById('evModalJump');
  function closeModal(){{ if(backdrop) backdrop.classList.remove('open'); }}
  document.getElementById('evModalClose').addEventListener('click', closeModal);
  backdrop.addEventListener('click', function(e){{ if(e.target === backdrop) closeModal(); }});
  document.addEventListener('keydown', function(e){{ if(e.key === 'Escape'){{ closeModal(); closeMenu(); }} }});

  document.addEventListener('click', function(e){{
    var pill = e.target.closest('a.ev-pill');
    if(pill && pill.dataset.evId){{
      var rec = EV_MAP[pill.dataset.evId];
      if(rec){{
        e.preventDefault();
        modalTitle.textContent = rec.label + ' (' + rec.type + ')';
        modalBody.innerHTML = '<p><strong>Evidence ID:</strong> <code>' + esc(rec.id) + '</code></p>'
          + '<p><strong>Detail:</strong> ' + esc(rec.detail) + '</p>'
          + (rec.link ? '<p><a href="' + esc(rec.link) + '" target="_blank" rel="noopener">Open external source →</a></p>' : '');
        modalJump.setAttribute('href', '#' + rec.anchor);
        backdrop.classList.add('open');
        return;
      }}
    }}
    var a = e.target.closest('a[href^="#"]'); if(!a) return;
    var id = a.getAttribute('href').slice(1); if(!id || id.indexOf('tab=') === 0) return;
    var el = document.getElementById(id); if(!el) return;
    e.preventDefault();
    closeModal();
    if(el.classList.contains('panel')){{ show(el.getAttribute('data-name')); window.scrollTo(0,0); return; }}
    var p = el.closest('.panel'); if(p) show(p.getAttribute('data-name'), false);
    el.scrollIntoView({{ behavior: 'smooth', block: 'center' }});
  }});

  var h = (location.hash || '').replace('#tab=','').replace('#','');
  if(h.indexOf('tab-') === 0 && document.getElementById(h)) h = h.slice(4);
  show(document.getElementById('tab-' + h) ? h : 'overview', false);
  window.addEventListener('load', function(){{
    var activeP = document.querySelector('.panel.on');
    if(activeP && activeP.getAttribute('data-name') === 'candidates') renderProfile(activeProfile);
    if(activeP && activeP.getAttribute('data-name') === 'expression') renderExprPlots();
    resizePlots(activeP);
  }});
}})();
</script>
</body>
</html>
"""
    dest = Path(dest_html).resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(doc, encoding="utf-8")
    return dest
