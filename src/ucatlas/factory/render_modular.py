"""Universal Atlas Core self-contained offline HTML renderer (+ optional split static site).

Zero CDN dependencies: bundles authorized local Plotly.js (MIT), Cytoscape.js (MIT), and
3Dmol.js (BSD-3-Clause) inline for single-file file:// viewing, or writes them into local
`./assets/` files when emitting an optimized split static site.

Strictly pure presentation: the browser NEVER recalculates or alters scientific values on tab switch.
"""
from __future__ import annotations

import html
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from plotly.offline import get_plotlyjs

from .lights import CATEGORY_DEFINITIONS, LIGHT_META

ASSETS_DIR = Path(__file__).resolve().parents[1] / "report_assets"
STYLE_CSS_PATH = ASSETS_DIR / "style.css"
CYTOSCAPE_JS_PATH = ASSETS_DIR / "cytoscape.min.js"
THREEDMOL_JS_PATH = ASSETS_DIR / "3Dmol-min.js"

EXTRA_CSS = """
html,body{max-width:100%;overflow-x:hidden}
main,.wrap,.panel,.card,.plot,.howbox,.plainbox,.note{min-width:0;max-width:100%}
.brand{flex-wrap:wrap}
.brand h1{font-size:clamp(1.25rem,3vw,1.9rem);overflow-wrap:anywhere}
.brand .sub{white-space:normal;overflow-wrap:anywhere}
.draft-banner{background:#7c2d12;color:#fef3c7;padding:10px 16px;font-size:.86rem;border-bottom:2px solid #f59e0b}
.draft-banner b{color:#ffffff}
.tag.abstain{background:transparent;border:1px dashed var(--warn);color:var(--warn)}
.abstain-card{border:1px dashed var(--warn);background:color-mix(in srgb,var(--s4) 8%,var(--surface))}
.ev-pill{display:inline-block;font-family:ui-monospace,SFMono-Regular,Consolas,monospace;font-size:.72rem;background:var(--chip);color:var(--s1);border:1px solid var(--line);border-radius:6px;padding:1px 6px;margin:1px 3px 1px 0;cursor:pointer;text-decoration:none}
.ev-pill:hover{border-color:var(--s1);background:color-mix(in srgb,var(--s1) 10%,var(--surface))}
.lights-row{display:flex;flex-wrap:wrap;gap:5px;margin:6px 0}
.lt-badge{display:inline-flex;align-items:center;gap:4px;font-size:.73rem;font-weight:600;padding:2px 8px;border-radius:99px;border:1px solid var(--line);line-height:1.3;max-width:100%;overflow-wrap:anywhere}
.lt-badge.lt-green{background:#e6f6ef;color:#0b5d3b;border-color:#8ed4b7}
.lt-badge.lt-amber{background:#fef6e0;color:#7a4d00;border-color:#ecc669}
.lt-badge.lt-red{background:#fdecec;color:#991b1b;border-color:#f2a2a2}
.lt-badge.lt-grey{background:#f1f0ec;color:#4d4c49;border-color:#d4d3cd}
.lt-badge.lt-blue{background:#e8f1fc;color:#1d4e89;border-color:#9bc0ec}
.lt-badge.lt-na{background:#f5f5f4;color:#6b6a65;border-color:#d6d3d1}
.lt-badge.lt-error{background:#fef2f2;color:#7f1d1d;border-color:#dc2626}
.sl-legend{display:flex;flex-wrap:wrap;gap:8px;margin:8px 0 14px;align-items:center}
.sl-card dl{display:grid;grid-template-columns:max-content 1fr;gap:3px 10px;font-size:.82rem;margin:.5em 0}
.sl-card dt{color:var(--muted);font-weight:600}.sl-card dd{margin:0;overflow-wrap:anywhere}
.btn-tool{border:1px solid var(--line);background:var(--surface);color:var(--ink);border-radius:8px;padding:5px 10px;font:inherit;font-size:.82rem;cursor:pointer}
.btn-tool:hover{border-color:var(--s1);color:var(--s1)}
#cy-box{height:480px;width:100%;max-width:100%;border:1px solid var(--line);border-radius:12px;background:var(--surface)}
#protein-canvas{height:420px;width:100%;max-width:100%;border:1px solid var(--line);border-radius:12px;background:#f3f5f7;position:relative}
.pv-controls{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin:10px 0}
.pv-controls select{border:1px solid var(--line);background:var(--surface);color:var(--ink);border-radius:8px;padding:5px 8px;font:inherit;font-size:.84rem;max-width:100%}
#evModalBackdrop{position:fixed;inset:0;background:rgba(28,28,27,.48);z-index:70;display:none;align-items:center;justify-content:center;padding:16px}
#evModalBackdrop.open{display:flex}
#evModal{background:var(--surface);border:1px solid var(--line);border-radius:14px;max-width:680px;width:100%;max-height:82vh;overflow-y:auto;padding:18px 20px;box-shadow:0 20px 48px rgba(28,28,27,.24)}
#evModal header{display:flex;align-items:center;justify-content:space-between;gap:12px;border-bottom:1px solid var(--line);padding-bottom:10px;margin-bottom:12px}
#evModal h3{margin:0;font-size:1rem;overflow-wrap:anywhere}
#evModal .closebtn{border:1px solid var(--line);background:var(--chip);color:var(--ink);border-radius:8px;padding:4px 10px;cursor:pointer;font:inherit;font-size:.82rem}
.plot{overflow:hidden}
.tw{max-width:100%;overflow-x:auto;-webkit-overflow-scrolling:touch}
@media (max-width:640px){
  .wrap{padding:0 10px}
  .grid,.grid.two{grid-template-columns:1fr}
  .sl-card dl{grid-template-columns:1fr}
  #cy-box{height:360px}
  #protein-canvas{height:320px}
}
""".strip()


def _safe_json(obj: Any) -> str:
    return json.dumps(obj, ensure_ascii=True).replace("</", "<\\/").replace("<", "\\u003c").replace(">", "\\u003e")


def _ev_anchor(eid: str) -> str:
    return "ev-" + re.sub(r"[^a-zA-Z0-9_-]+", "-", eid).strip("-")


def _cite_pills(eids: list[str], ev_index: dict[str, int]) -> str:
    if not eids:
        return ""
    out = []
    for eid in dict.fromkeys(eids):
        idx = ev_index.get(eid)
        label = f"[{idx}]" if idx is not None else eid
        anc = _ev_anchor(eid)
        out.append(
            f'<a class="cite ev-pill" href="#{anc}" data-ev-id="{html.escape(eid)}" '
            f'title="{html.escape(eid)}">{html.escape(label)}</a>'
        )
    return " ".join(out)


def _render_lights_html(lights: list[dict[str, Any]]) -> str:
    if not lights:
        return ""
    parts = ['<div class="lights-row">']
    for lt in lights:
        st = str(lt.get("state") or "grey")
        icon, _fallback = LIGHT_META.get(st, ("○", "Not measured"))
        crit = html.escape(str(lt.get("criterion") or ""))
        lbl = html.escape(str(lt.get("label") or _fallback))
        expl = html.escape(str(lt.get("explanation") or ""))
        src = html.escape(str(lt.get("source") or ""))
        tip = f"{expl} (Source: {src})" if src else expl
        parts.append(
            f'<span class="lt-badge lt-{html.escape(st)}" title="{tip}" aria-label="{crit}: {lbl} — {tip}">'
            f'<i aria-hidden="true">{icon}</i> <span>{crit}: {lbl}</span></span>'
        )
    parts.append("</div>")
    return "".join(parts)


def _render_light_legend() -> str:
    items = [
        ("green", "Meets predefined threshold"),
        ("amber", "Partial / single-cohort / 1 flag"),
        ("red", "Fails / contradiction / >=2 flags"),
        ("grey", "Not measured / unavailable"),
        ("blue", "Pending human specialist review"),
        ("na", "Not applicable"),
        ("error", "Technical/validation error"),
    ]
    badges = "".join(
        f'<span class="lt-badge lt-{st}"><i aria-hidden="true">{LIGHT_META[st][0]}</i> <span>{desc}</span></span>'
        for st, desc in items
    )
    return f'<div class="sl-legend" aria-label="Traffic light legend">{badges}</div>'


def _render_target_card(
    card: dict[str, Any],
    idx: int,
    ev_index: dict[str, int],
    *,
    show_rationale: bool = False,
) -> str:
    g = html.escape(str(card.get("gene") or ""))
    hgnc_id = html.escape(str(card.get("hgnc_id") or ""))
    score = float(card.get("score") or 0.0)
    lfc = float(card.get("meta_log2fc") or 0.0)
    padj = float(card.get("meta_padj") or 1.0)
    i2 = float(card.get("i2") or 0.0)
    n_sig = int(card.get("n_cohorts_sig") or 0)
    n_co = int(card.get("cohorts") or 1)
    sens = card.get("sensitivity") or {}
    stab_str = (
        f"ref #{sens['reference_rank']:.0f} · 90% weight-sensitivity [{sens['rank_p05']:.0f}–{sens['rank_p95']:.0f}] · top-25 {sens['freq_top25']:.0%}"
        if sens else "sensitivity not computed"
    )
    ot_p = card.get("ot_profile") or {}
    tr = ot_p.get("tractability") or {}
    sf = ot_p.get("safety") or {}
    tract_str = (
        f"SM={tr.get('small_molecule', {}).get('status', 'not_reported')}, "
        f"AB={tr.get('antibody', {}).get('status', 'not_reported')}, "
        f"PROTAC={tr.get('protac', {}).get('status', 'not_reported')}"
        if tr else "not queried"
    )
    safety_str = (
        f"gnomAD LOEUF={sf.get('gnomad_loeuf') if sf.get('gnomad_loeuf') is not None else 'not reported'}, "
        f"liabilities={sf.get('safety_liabilities_count', 0)}"
        if sf else "not queried"
    )
    idx_drugs = ", ".join(card.get("drugs") or []) or "none recorded"
    oth_drugs = ", ".join(card.get("other_drugs") or []) or "none recorded"
    missing = card.get("missing_streams") or []
    warn_html = ""
    if card.get("has_contradiction"):
        warn_html += '<span class="tag bad">contradictory cohorts</span>'
    if missing:
        warn_html += f'<span class="tag warn">incomplete coverage: {", ".join(missing)}</span>'

    comp_str = ", ".join(
        f"{k}: {v:.3f}" for k, v in (card.get("weighted_components") or {}).items()
    ) or "—"

    tags = [
        f'<span class="tag t">score {score:.3f}</span>',
        f'<span class="tag">{html.escape(str(card.get("direction") or ("up" if lfc >= 0 else "down")))}</span>',
    ]
    if hgnc_id:
        tags.append(f'<span class="tag">{hgnc_id}</span>')
    if card.get("uniprot_accession"):
        tags.append(f'<span class="tag">UniProt {html.escape(str(card["uniprot_accession"]))}</span>')

    rationale_html = ""
    if show_rationale and card.get("statement"):
        rationale_html = (
            f'<p><strong>Verified summary.</strong> {html.escape(str(card["statement"]))} '
            f'{_cite_pills(card.get("evidence_ids") or [], ev_index)}</p>'
        )

    return (
        f'<div class="card cand sl-card claim">'
        f'<h3>{idx}. {g}</h3>'
        f'<div class="meta">{"".join(tags)}{warn_html}</div>'
        f'{_render_lights_html(card.get("lights") or [])}'
        f'<dl>'
        f'<dt>Expression</dt><dd>Meta log2FC <b>{lfc:+.2f}</b> (padj {padj:.2e}, I²={i2:.2f}); {n_sig}/{n_co} cohorts sig</dd>'
        f'<dt>Stability</dt><dd>{html.escape(stab_str)}</dd>'
        f'<dt>Score breakdown</dt><dd><code>{html.escape(comp_str)}</code></dd>'
        f'<dt>Tractability</dt><dd>{html.escape(tract_str)}</dd>'
        f'<dt>Safety</dt><dd>{html.escape(safety_str)}</dd>'
        f'<dt>Drugs (index)</dt><dd>{html.escape(idx_drugs)}</dd>'
        f'<dt>Drugs (other)</dt><dd>{html.escape(oth_drugs)}</dd>'
        f'<dt>Evidence</dt><dd>{_cite_pills(card.get("evidence_ids") or [], ev_index)}</dd>'
        f'</dl>'
        f'{rationale_html}'
        f'</div>'
    )


def _format_weights(weights: dict[str, float]) -> str:
    return ", ".join(f"{k} {v:.2f}" for k, v in weights.items())


def _render_html_document(
    *,
    inline_js: bool,
    asset_prefix: str,
    plotly_js: str,
    cy_js: str,
    mol3d_js: str,
    manifest: dict[str, Any],
    stats: dict[str, Any],
    top_candidates: list[dict[str, Any]],
    volcano_points: list[dict[str, Any]],
    cohorts: list[dict[str, Any]],
    verified_findings: list[dict[str, Any]],
    abstentions: list[dict[str, Any]],
    drugs: list[dict[str, Any]],
    inputs_checksums: list[dict[str, Any]],
    layers_status: list[dict[str, Any]],
    ranking_profiles: list[dict[str, Any]],
    default_profile: str,
    profile_top25: dict[str, list[dict[str, Any]]],
    decisions: dict[str, Any],
    uniprot_entries: list[dict[str, Any]],
    cohort_heatmap: dict[str, Any],
    evidence_catalog: list[dict[str, Any]],
    build_mode: str,
    coverage_summary: dict[str, Any],
    hgnc_audit: dict[str, Any],
    cohort_overlap_audit: dict[str, Any],
    forest_data: dict[str, list[dict[str, Any]]],
    profile_sensitivity: dict[str, dict[str, Any]],
    profile_reconciliation: dict[str, dict[str, Any]],
    pathways_result: dict[str, Any] | None,
    ot_target_profiles: dict[str, dict[str, Any]],
    network_payload: dict[str, Any] | None,
    proteins_3d: dict[str, Any] | None,
    category_views: dict[str, list[dict[str, Any]]],
    category_definitions: dict[str, dict[str, str]],
    optional_connectors: dict[str, dict[str, Any]],
) -> str:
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

    dec_summary = decisions.get("summary") or {}
    dec_blocks = decisions.get("blocks") or []
    composition_active = bool(decisions.get("composition_active", False))
    chosen_total = int(dec_summary.get("chosen", 0))
    unique_chosen = int(dec_summary.get("unique_genes_chosen", chosen_total))
    slots_total = int(dec_summary.get("slots_total", 0))
    abst_rate = float(dec_summary.get("abstention_rate", 0.0))

    # Evidence catalog index
    ev_list: list[dict[str, Any]] = []
    ev_index: dict[str, int] = {}
    for item in evidence_catalog:
        eid = str(item.get("id") or "")
        if not eid or eid in ev_index:
            continue
        ev_index[eid] = len(ev_list) + 1
        ev_list.append({**item, "anchor": _ev_anchor(eid)})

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
    for dr in drugs[:120]:
        _ensure_ev(str(dr.get("evidence_id") or ""), "open_targets_drug", f"{dr.get('drug')} -> {dr.get('gene')}", str(dr.get("max_clinical_stage") or ""))

    processed_layers = [l for l in layers_status if l.get("processed")]
    total_samples = sum(int(co.get("n_case", 0)) + int(co.get("n_control", 0)) for co in cohorts)
    denoms = (hgnc_audit or {}).get("denominators") or {}

    # Build adaptive categorized navigation menu (NO empty broken tabs!)
    findings_nav: list[tuple[str, str, str, str | None]] = [
        ("overview", "Overview", "Summary, KPIs, and verified highlights", None),
    ]
    for cat_key, tab_label in [
        ("first_in_class", "First-in-class"),
        ("known", "Known"),
        ("repurposing", "Repurposing"),
        ("clinical", "Clinical"),
        ("biomarkers", "Biomarkers"),
    ]:
        rows_c = category_views.get(cat_key) or []
        if rows_c:
            findings_nav.append((cat_key, tab_label, category_definitions.get(cat_key, {}).get("title", tab_label), str(len(rows_c))))
    if dec_blocks:
        findings_nav.append(("decision", "Decision", "0..max thresholded selection & abstentions", f"{chosen_total}/{slots_total}"))

    omics_nav: list[tuple[str, str, str, str | None]] = [
        ("coverage", "Data Coverage", "6-state layer lifecycle, HGNC universe & gaps", f"{len(processed_layers)}/{len(layers_status)}"),
    ]
    if cohorts:
        omics_nav.append(("cohorts", "Cohorts", "GEO studies, platforms, sample overlap audit", str(len(cohorts))))
        omics_nav.append(("expression", "Expression", "Volcano, heatmap & per-cohort forest plot", None))
    if top_candidates:
        omics_nav.append(("candidates", "Rankings", "Multi-profile top 25, stream stack & heatmap", str(len(ranking_profiles))))
        omics_nav.append(("validation", "Validation & Robustness", "Dirichlet 1,000 weight sensitivity & reconciliation", None))
    if pathways_result and (pathways_result["upregulated"]["rows"] or pathways_result["downregulated"]["rows"]):
        pw_sig = pathways_result["upregulated"]["significant_count"] + pathways_result["downregulated"]["significant_count"]
        omics_nav.append(("pathways", "Pathways", "Reactome ORA (separated from TF activity)", str(pw_sig)))
    if network_payload and network_payload["counts"]["nodes"] > 1:
        omics_nav.append(("network", "Network", "Cytoscape.js graph, STRING & edge table", str(network_payload["counts"]["edges"])))
    if uniprot_entries or (proteins_3d and proteins_3d.get("available_count", 0) > 0):
        omics_nav.append(("proteins", "Proteins 3D", "UniProt, AlphaFold DB & 3Dmol.js viewer", str((proteins_3d or {}).get("available_count", len(uniprot_entries)))))

    # Optional reviewed parquet tabs (only rendered when valid & loaded!)
    opt_nav: list[tuple[str, str, str, str | None]] = []
    opt_tab_meta = {
        "sc_summary": ("opt_sc", "Cells", "Reviewed single-cell summary connector"),
        "spatial_summary": ("opt_spatial", "Spatial", "Reviewed spatial summary connector"),
        "proteomics_de": ("opt_prot", "Proteomics", "Reviewed proteomics DE connector"),
        "mr_results": ("opt_mr", "Genetics / MR", "Reviewed Mendelian randomisation connector"),
        "treatment_response": ("opt_tx", "Treatment", "Reviewed treatment-response connector"),
    }
    for ckey, (tid, tlabel, tdesc) in opt_tab_meta.items():
        cres = optional_connectors.get(ckey) or {}
        if cres.get("valid") and cres.get("records"):
            opt_nav.append((tid, tlabel, tdesc, str(cres.get("row_count", len(cres["records"])))))

    trust_nav: list[tuple[str, str, str, str | None]] = [
        ("methods", "Methods", "HGNC, Dirichlet sensitivity, circularity & SHA-256", None),
        ("provenance", "Evidence", "Searchable EV:... evidence catalog", str(len(ev_list))),
    ]

    nav_groups: list[tuple[str, list[tuple[str, list[tuple[str, str, str, str | None]]]]]] = [
        ("Findings", [("Target & biomarker lists" if composition_active else "Candidate signal & biomarker lists", findings_nav)]),
        ("Evidence & Omics", [("Universal core", omics_nav)] + ([("Optional connectors", opt_nav)] if opt_nav else [])),
        ("Trust & Methods", [("Auditability", trust_nav)]),
    ]

    nav_parts: list[str] = []
    for cat, subs in nav_groups:
        nav_parts.append(f'<div class="navcat"><h4>{html.escape(cat)}</h4>')
        for sub, items in subs:
            nav_parts.append(f'<div class="navsub"><span>{html.escape(sub)}</span>')
            for tid, label, desc, badge in items:
                b_html = f'<span class="n">{html.escape(badge)}</span>' if badge is not None else ""
                nav_parts.append(
                    f'<button class="tab" type="button" data-tab="{tid}" data-cat="{html.escape(cat)}">'
                    f'{html.escape(label)}{b_html}<small>{html.escape(desc)}</small></button>'
                )
            nav_parts.append("</div>")
        nav_parts.append("</div>")
    nav_menu_html = "".join(nav_parts)

    # Draft preview watermark banner
    draft_banner_html = ""
    if build_mode == "draft_preview":
        draft_banner_html = (
            '<div class="draft-banner" role="alert"><b>TECHNICAL DRAFT PREVIEW — PENDING HUMAN APPROVAL.</b> '
            f'This build was generated with <code>--draft-preview</code> for technical inspection only (config SHA-256: '
            f'<code>{html.escape(str(coverage_summary.get("config_content_sha256", ""))[:12])}</code>). '
            'It is marked <code>redistributable=False</code> and does NOT bypass human review or production approval controls.</div>'
        )

    # Overview verified findings + guide cards
    findings_html = "".join(
        f'<p class="claim"><strong>{html.escape(str(f.get("gene") or "Overview"))}</strong> — '
        f'{html.escape(str(f.get("statement") or ""))} '
        f'{_cite_pills(f.get("evidence_ids") or [], ev_index)}</p>'
        for f in verified_findings
    ) or '<p class="small">No verified findings emitted under the active thresholds.</p>'

    guide_cards_parts: list[str] = []
    for cat_key, tab_label in [("first_in_class", "First-in-class"), ("known", "Known biology"), ("repurposing", "Repurposing"), ("clinical", "Clinical benchmark"), ("biomarkers", "Biomarkers")]:
        rows_c = category_views.get(cat_key) or []
        if rows_c:
            cdef = category_definitions.get(cat_key, {})
            guide_cards_parts.append(
                f'<div class="card"><h3><a href="#tab-{cat_key}">{html.escape(tab_label)} ({len(rows_c)} genes)</a></h3>'
                f'<p class="question">{html.escape(cdef.get("question", ""))}</p>'
                f'<p class="small">{html.escape(cdef.get("scope_note", ""))}</p></div>'
            )
    if dec_blocks:
        guide_cards_parts.append(
            f'<div class="card"><h3><a href="#tab-decision">Decision ({chosen_total}/{slots_total} slots · {unique_chosen} unique genes)</a></h3>'
            f'<p class="question">Which candidates meet every configured threshold, and where does the atlas abstain?</p>'
            f'<p class="small">0..{decisions.get("policy", {}).get("max_per_list", 4)} selection per list; abstention rate {abst_rate:.1%}.</p></div>'
        )
    guide_cards_html = "".join(guide_cards_parts)

    # Category panels (First-in-class, Known, Repurposing, Clinical, Biomarkers)
    category_panels_parts: list[str] = []
    for cat_key in ("first_in_class", "known", "repurposing", "clinical", "biomarkers"):
        rows_c = category_views.get(cat_key) or []
        if not rows_c:
            continue
        cdef = category_definitions.get(cat_key, {})
        cards_html = "".join(_render_target_card(r, i + 1, ev_index) for i, r in enumerate(rows_c))
        extra_tbl = ""
        if cat_key == "repurposing":
            oth_rows = [d for d in drugs if d.get("indication_scope") == "other_indications"][:60]
            if oth_rows:
                tr_h = "".join(
                    f'<tr><td><strong>{html.escape(str(d["gene"]))}</strong></td><td>{html.escape(str(d["drug"]))}</td>'
                    f'<td><span class="tag">{html.escape(str(d.get("max_clinical_stage") or ""))}</span></td>'
                    f'<td class="wrap">{html.escape(", ".join(d.get("indications") or []) or "unspecified")}</td>'
                    f'<td>{_cite_pills([d["evidence_id"]] if d.get("evidence_id") else [], ev_index)}</td></tr>'
                    for d in oth_rows
                )
                extra_tbl = (
                    '<h3>Other-indication clinical records (documentary context only)</h3>'
                    '<div class="tw"><table><thead><tr><th>Gene</th><th>Drug</th><th>Stage</th><th>Recorded other indications</th><th>Evidence</th></tr></thead>'
                    f'<tbody>{tr_h}</tbody></table></div>'
                )
        elif cat_key == "clinical":
            idx_rows = [d for d in drugs if d.get("indication_scope") == "index_disease"][:80]
            if idx_rows:
                tr_h = "".join(
                    f'<tr><td><strong>{html.escape(str(d["gene"]))}</strong></td><td>{html.escape(str(d["drug"]))}</td>'
                    f'<td><span class="tag">{html.escape(str(d.get("max_clinical_stage") or ""))}</span></td>'
                    f'<td>{_cite_pills([d["evidence_id"]] if d.get("evidence_id") else [], ev_index)}</td></tr>'
                    for d in idx_rows
                )
                extra_tbl = (
                    f'<h3>Index-disease clinical drug records ({len(idx_rows)} shown)</h3>'
                    '<div class="filters"><input class="search" id="clinDrugFilter" type="search" placeholder="Filter gene or drug..."></div>'
                    '<div class="tw"><table id="clinDrugTable"><thead><tr><th>Gene</th><th>Drug</th><th>Max Clinical Stage</th><th>Evidence</th></tr></thead>'
                    f'<tbody>{tr_h}</tbody></table></div>'
                )
        category_panels_parts.append(
            f'<section class="panel" id="tab-{cat_key}" data-name="{cat_key}">'
            f'<div class="plainbox"><b>Question answered.</b> {html.escape(cdef.get("question", ""))}</div>'
            f'<h2>{html.escape(cdef.get("title", cat_key))} ({len(rows_c)} shown)</h2>'
            f'<div class="note"><strong>Scope &amp; limits.</strong> {html.escape(cdef.get("scope_note", ""))}</div>'
            f'{_render_light_legend()}'
            f'<div class="grid">{cards_html}</div>'
            f'{extra_tbl}'
            f'</section>'
        )
    category_panels_html = "".join(category_panels_parts)

    # Decision panel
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
            decision_blocks_html_parts.append(_render_target_card(card, idx, ev_index, show_rationale=True))
        for ab in (blk.get("abstentions") or []):
            decision_blocks_html_parts.append(
                f'<div class="card cand abstain-card">'
                f'<h3>Explicit abstention ({ab.get("nominated", 0)}/{ab.get("max_slots", 4)} filled)</h3>'
                f'<div class="meta"><span class="tag abstain">{html.escape(str(ab.get("status") or "insufficient_evidence"))}</span>'
                f'<span class="tag warn">{ab.get("slots", 1)} slot(s) abstained</span></div>'
                f'<p>{html.escape(str(ab.get("reason") or ""))}</p>'
                f'</div>'
            )
        decision_blocks_html_parts.append("</div>")
        if blk.get("not_chosen"):
            decision_blocks_html_parts.append(
                f'<p class="small"><strong>Other eligible genes not chosen in this list:</strong> {html.escape(", ".join(blk["not_chosen"]))}.</p>'
            )

    cond_cov = dec_summary.get("conditional_coverage")
    cond_cov_str = f"{cond_cov:.1%}" if isinstance(cond_cov, (int, float)) else "n/a (100% abstained)"
    decision_heading = (
        f"Target decision ({chosen_total}/{slots_total} slots · {unique_chosen} unique genes)"
        if composition_active
        else f"Candidate signal decision ({chosen_total}/{slots_total} slots · {unique_chosen} unique genes)"
    )
    comp_gate_banner = (
        ""
        if composition_active
        else (
            '<div class="note"><strong>Composition gate inactive.</strong> Single-cell composition adjustment has not been run on this atlas. '
            'Nominated genes are labeled <code>candidate signal</code> rather than <code>target</code> until bulk expression shifts are separated from cell-influx effects.</div>'
        )
    )
    decision_panel_html = ""
    if dec_blocks:
        decision_panel_html = f"""
<section class="panel" id="tab-decision" data-name="decision">
  <div class="plainbox"><b>In plain words.</b> Thresholded 0..{decisions.get("policy", {}).get("max_per_list", 4)} selection per configured profile list. Unfilled slots emit explicit <code>insufficient_evidence</code> abstentions rather than forcing weak candidates. This thresholded rule is NOT called calibrated without a separate calibration study.</div>
  <h2>{decision_heading}</h2>
  {comp_gate_banner}
  <div class="kpis">
    <div class="kpi"><b>{chosen_total} / {slots_total}</b><span>slots nominated ({unique_chosen} unique genes)</span></div>
    <div class="kpi"><b>{int(dec_summary.get("abstained_slots", 0))}</b><span>explicitly abstained slots</span></div>
    <div class="kpi"><b>{abst_rate:.1%}</b><span>abstention rate</span></div>
    <div class="kpi"><b>{cond_cov_str}</b><span>conditional verification coverage</span></div>
  </div>
  {_render_light_legend()}
  {"".join(decision_blocks_html_parts)}
  <div class="note"><strong>How to read this.</strong> Computational hypotheses ranked from public datasets; none has been validated experimentally or clinically by this build.</div>
</section>
"""

    # Data Coverage panel (6-state scientific layers + separate presentation modules + HGNC audit)
    layer_lifecycle_rows = "".join(
        f'<tr><td><strong>{html.escape(str(l["key"]).replace("_", " "))}</strong></td>'
        f'<td>{"yes" if l.get("requested") else "no"}</td>'
        f'<td>{"yes" if l.get("implemented") else "no"}</td>'
        f'<td>{"yes" if l.get("available") else "no"}</td>'
        f'<td>{"yes" if l.get("processed") else "no"}</td>'
        f'<td>{"yes" if l.get("reviewed") else "no"}</td>'
        f'<td>{"yes" if l.get("redistributable") else "no"}</td>'
        f'<td><span class="tag">{html.escape(str(l.get("status_code") or ""))}</span></td>'
        f'<td class="wrap">{html.escape(str(l.get("status_reason") or l.get("notes") or ""))}</td></tr>'
        for l in layers_status
    )
    pres_mod_rows = "".join(
        f'<tr><td><strong>{html.escape(str(m["key"]).replace("_", " "))}</strong></td>'
        f'<td>{"active" if m.get("enabled") else "inactive"}</td>'
        f'<td>{"yes" if m.get("offline_capable") else "no"}</td>'
        f'<td>{html.escape(", ".join(m.get("depends_on_layers") or []))}</td>'
        f'<td class="wrap">{html.escape(str(m.get("notes") or ""))}</td></tr>'
        for m in (coverage_summary.get("presentation_modules") or [])
    )
    hgnc_excl_rows = "".join(
        f'<tr><td>{html.escape(str(k))}</td><td class="num">{v:,}</td></tr>'
        for k, v in ((hgnc_audit or {}).get("excluded_by_locus_group") or {}).items()
    ) or '<tr><td colspan="2" class="small">No non-coding HGNC symbols excluded in this universe.</td></tr>'

    # Cohorts panel
    cohort_rows_html = "".join(
        f'<tr><td><strong><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={html.escape(str(co["gse_id"]))}" target="_blank" rel="noopener">{html.escape(str(co["gse_id"]))}</a></strong></td>'
        f'<td class="wrap">{html.escape(str(co.get("title") or ""))}</td>'
        f'<td>{html.escape(str(co.get("platform") or ""))}</td>'
        f'<td class="num">{co.get("n_case", 0)} vs {co.get("n_control", 0)} (excl. {co.get("excluded_non_contrast_samples", 0)})</td>'
        f'<td>{html.escape(", ".join(co.get("pubmed_ids") or []) or "—")}</td>'
        f'<td class="wrap">{html.escape(", ".join(co.get("institutes") or []) or "—")}</td>'
        f'<td class="num">{co.get("genes_tested", 0):,} / {co.get("genes_sig", 0):,}</td>'
        f'<td>{_cite_pills([co["evidence_id"]] if co.get("evidence_id") else [], ev_index)}</td></tr>'
        for co in cohorts
    )
    overlap_notes_html = "".join(f'<li>{html.escape(n)}</li>' for n in (cohort_overlap_audit.get("notes") or []))

    # Forest gene selector options
    forest_options = "".join(
        f'<option value="{html.escape(g)}">{html.escape(g)}</option>'
        for g in forest_data.keys()
    )

    # Rankings & Validation tables
    profiles_meta = ranking_profiles or [{"key": default_profile, "title": "Default ranking", "weights": {"expression": 1.0}}]
    profile_chips_html = "".join(
        f'<button type="button" class="chip" data-profile="{html.escape(p["key"])}" '
        f'aria-pressed="{"true" if p["key"] == default_profile else "false"}">{html.escape(p["title"])}</button>'
        for p in profiles_meta
    )
    cand_rows_html = "".join(
        f'<tr><td>{i + 1}</td><td><strong>{html.escape(str(c["gene"]))}</strong></td>'
        f'<td class="num"><span class="score" style="width:{int(round(c["score"] * 56))}px"></span>{c["score"]:.3f}</td>'
        f'<td class="num">{(str(int(round(c["sensitivity"]["rank_p05"]))) + "–" + str(int(round(c["sensitivity"]["rank_p95"])))) if c.get("sensitivity") else "—"}</td>'
        f'<td class="num">{c["meta_log2fc"]:+.2f}</td>'
        f'<td class="num">{c["meta_padj"]:.2e}</td>'
        f'<td class="num">{c["n_cohorts_sig"]}/{c.get("cohorts", len(cohorts))}</td>'
        f'<td class="num">{(format(c["ot_score"], ".3f") if c.get("ot_score") is not None else "—")}</td>'
        f'<td>{("incomplete (" + ", ".join(c["missing_streams"]) + ")") if c.get("incomplete_coverage") else "complete"}</td>'
        f'<td class="cites">{_cite_pills(c.get("evidence_ids") or ([c["evidence_id"]] if c.get("evidence_id") else []), ev_index)}</td></tr>'
        for i, c in enumerate(top_candidates)
    )
    reconcile_rows = "".join(
        f'<tr><td><strong>{html.escape(pk)}</strong></td>'
        f'<td><code>{html.escape(_format_weights(rm.get("reference_weights_normalized") or {}))}</code></td>'
        f'<td>{html.escape(", ".join(rm.get("zero_weight_streams") or []) or "none")}</td>'
        f'<td class="num">{rm.get("universe_size", 0):,}</td>'
        f'<td class="num">{rm.get("genes_with_incomplete_coverage", 0):,}</td>'
        f'<td class="num">{rm.get("max_reconciliation_error", 0.0):.2e}</td>'
        f'<td><span class="tag ok">{"pass" if rm.get("reconciliation_passed") else "fail"}</span></td></tr>'
        for pk, rm in profile_reconciliation.items()
    )
    circularity_rows = "".join(
        f'<tr><td><strong>{html.escape(p["key"])}</strong></td>'
        f'<td>{"Yes (uses Open Targets / clinical / tractability)" if any(k in (p.get("weights") or {}) for k in ("open_targets", "clinical_precedence", "tractability")) or p.get("require_clinical_drug") or p.get("require_other_disease_drug") else "No (expression/replication/genetics only)"}</td>'
        f'<td class="wrap">{"Do NOT claim independent drug-target recovery for this profile when evaluating against Open Targets clinical targets." if any(k in (p.get("weights") or {}) for k in ("open_targets", "clinical_precedence", "tractability")) else "Free of direct clinical-drug history; retrospective observational cohorts."}</td></tr>'
        for p in profiles_meta
    )

    # Pathways panel
    pathways_panel_html = ""
    if pathways_result and (pathways_result["upregulated"]["rows"] or pathways_result["downregulated"]["rows"]):
        pw_rows_all = pathways_result["upregulated"]["rows"] + pathways_result["downregulated"]["rows"]
        pw_tr = "".join(
            f'<tr><td><span class="tag {"bad" if r["direction"] == "upregulated" else "t"}">{html.escape(r["direction"])}</span></td>'
            f'<td><code>{html.escape(r["pathway_id"])}</code></td>'
            f'<td class="wrap"><strong>{html.escape(r["pathway_name"])}</strong></td>'
            f'<td class="num">{r["overlap_n"]}/{r["set_size_in_universe"]} ({r["coverage"]:.1%})</td>'
            f'<td class="num">{r["fold_enrichment"]:.2f}×</td>'
            f'<td class="num">{r["padj"]:.2e}</td>'
            f'<td class="wrap">{html.escape(", ".join(r.get("overlap_genes") or [])[:120])}</td>'
            f'<td>{_cite_pills([r["evidence_id"]] if r.get("evidence_id") else [], ev_index)}</td></tr>'
            for r in pw_rows_all
        )
        null_ex = (pathways_result["upregulated"].get("null_examples") or []) + (pathways_result["downregulated"].get("null_examples") or [])
        null_txt = ", ".join(f"{x['pathway_name']} (padj {x['padj']:.2f})" for x in null_ex[:5]) or "None recorded"
        pathways_panel_html = f"""
<section class="panel" id="tab-pathways" data-name="pathways">
  <div class="plainbox"><b>In plain words.</b> Over-representation analysis (ORA) testing whether differentially expressed protein-coding genes concentrate in curated <b>{html.escape(pathways_result["collection"])}</b> pathways ({html.escape(pathways_result["license"])}). ORA is statistical enrichment, NOT causal activation or transcription-factor activity.</div>
  <h2>Pathways ({html.escape(pathways_result["collection"])} ORA)</h2>
  <div class="kpis">
    <div class="kpi"><b>{pathways_result["universe_size"]:,}</b><span>fixed HGNC protein-coding universe</span></div>
    <div class="kpi"><b>{pathways_result["upregulated"]["significant_count"]}</b><span>significant upregulated pathways (BH &lt; 0.05)</span></div>
    <div class="kpi"><b>{pathways_result["downregulated"]["significant_count"]}</b><span>significant downregulated pathways (BH &lt; 0.05)</span></div>
    <div class="kpi"><b>Not run</b><span>TF activity inference (strictly separated)</span></div>
  </div>
  <div class="plot" id="pathwayPlot" style="height:380px;margin-bottom:14px;"></div>
  <div class="tw"><table>
    <thead><tr><th>Direction</th><th>Pathway ID</th><th>Pathway name</th><th class="num">Overlap / Set</th><th class="num">Fold</th><th class="num">BH padj</th><th>Sample overlap genes</th><th>Evidence</th></tr></thead>
    <tbody>{pw_tr}</tbody>
  </table></div>
  <div class="howbox"><h4>Null results, multiple testing &amp; TF-activity boundary</h4><ul>
    <li><strong>Multiple-testing policy:</strong> {html.escape(pathways_result["multiple_testing_policy"])}</li>
    <li><strong>Null / non-significant examples:</strong> {html.escape(null_txt)}</li>
    <li><strong>Transcription-factor activity boundary:</strong> {html.escape(pathways_result["tf_activity"]["status_reason"])}</li>
  </ul></div>
</section>
"""

    # Network panel (local Cytoscape.js + accessible flat edge table)
    network_panel_html = ""
    if network_payload and network_payload["counts"]["nodes"] > 1:
        edge_rows = "".join(
            f'<tr><td><strong>{html.escape(str(e["source_label"]))}</strong></td>'
            f'<td><strong>{html.escape(str(e["target_label"]))}</strong></td>'
            f'<td><span class="tag">{html.escape(str(e["kind"]).replace("_", " "))}</span></td>'
            f'<td>{html.escape(str(e["measure"]))}</td>'
            f'<td>{html.escape(str(e["source_db"]))}</td>'
            f'<td>{_cite_pills([e["ev"]] if e.get("ev") else [], ev_index)}</td></tr>'
            for e in network_payload["edges_table"]
        )
        lim = network_payload["limits"]
        cnt = network_payload["counts"]
        mode_note = (
            f"Combined external STRING v12.0 ({cnt['physical_edges']} experimental physical, {cnt['functional_edges']} functional) + internal atlas ({cnt['internal_edges']} expression/drug edges)."
            if network_payload["string_available"]
            else f"Internal atlas evidence network only ({cnt['internal_edges']} edges); external STRING associations were not enabled or returned 0 edges."
        )
        network_panel_html = f"""
<section class="panel" id="tab-network" data-name="network">
  <div class="plainbox"><b>In plain words.</b> Interactive knowledge and protein-association graph rendered locally with bundled <code>Cytoscape.js</code> (zero external network required). {html.escape(mode_note)}</div>
  <h2>Network ({cnt["nodes"]} nodes · {cnt["edges"]} edges)</h2>
  <div class="note"><strong>Display limits &amp; causality caveat.</strong> Capped at {lim["max_genes"]} genes, {lim["max_drugs"]} drugs, and {lim["max_edges"]} edges (omitted: {lim["omitted_genes"]} genes, {lim["omitted_drugs"]} drugs, {lim["omitted_edges"]} edges). {html.escape(network_payload["caveat"])}</div>
  <div class="filters">
    <input class="search" id="cySearch" type="search" placeholder="Highlight gene or drug node...">
    <button type="button" class="chip" data-cy-filter="all" aria-pressed="true">All edges</button>
    <button type="button" class="chip" data-cy-filter="string_physical_experimental" aria-pressed="false">STRING physical</button>
    <button type="button" class="chip" data-cy-filter="string_functional_association" aria-pressed="false">STRING functional</button>
    <button type="button" class="chip" data-cy-filter="internal_atlas_expression" aria-pressed="false">Expression DE</button>
    <button type="button" class="chip" data-cy-filter="internal_atlas_drug_precedence" aria-pressed="false">Clinical drugs</button>
    <button type="button" class="btn-tool" id="cyZoomIn">Zoom +</button>
    <button type="button" class="btn-tool" id="cyZoomOut">Zoom −</button>
    <button type="button" class="btn-tool" id="cyReset">Reset view</button>
  </div>
  <div id="cy-box" role="region" aria-label="Interactive network graph"></div>
  <p class="small" id="cy-info">Click any node or edge to inspect its source, relation type, and evidence ID.</p>
  <h3>Accessible edge table ({len(network_payload["edges_table"])} edges)</h3>
  <div class="tw"><table>
    <thead><tr><th>Source</th><th>Target</th><th>Relation type</th><th>Measure</th><th>Provenance</th><th>Evidence</th></tr></thead>
    <tbody>{edge_rows}</tbody>
  </table></div>
</section>
"""

    # Proteins 3D panel (local 3Dmol.js + AlphaFold gzip+b64 + textual/no-WebGL fallback)
    proteins_panel_html = ""
    if uniprot_entries or (proteins_3d and proteins_3d.get("available_count", 0) > 0):
        af_rows = (proteins_3d or {}).get("summary_rows") or []
        af_unavail = (proteins_3d or {}).get("unavailable") or []
        af_opts = "".join(
            f'<option value="{i}">{html.escape(p["gene"])} · {html.escape(p["accession"])} ({html.escape(p["model"])})</option>'
            for i, p in enumerate(af_rows)
        )
        af_table_rows = "".join(
            f'<tr><td><strong>{html.escape(p["gene"])}</strong></td>'
            f'<td><a href="{html.escape(p["uniprot_url"])}" target="_blank" rel="noopener">{html.escape(p["accession"])}</a></td>'
            f'<td><a href="{html.escape(p["source_url"])}" target="_blank" rel="noopener">{html.escape(p["model"])} v{html.escape(str(p["version"]))}</a></td>'
            f'<td>{html.escape(p["isoform"])}</td>'
            f'<td class="num">{p["residue_count"]}</td>'
            f'<td class="num">{p["mean_plddt"] if p["mean_plddt"] is not None else "—"}</td>'
            f'<td>{"Experimental" if p["experimental"] else "Predicted (AlphaFold DB)"}</td>'
            f'<td>{_cite_pills([p["evidence_id"]] if p.get("evidence_id") else [], ev_index)}</td></tr>'
            for p in af_rows
        ) or '<tr><td colspan="8" class="small">No embedded AlphaFold 3D models in this build.</td></tr>'
        up_table_rows = "".join(
            f'<tr><td><strong>{html.escape(str(u["gene"]))}</strong></td>'
            f'<td><a href="{html.escape(str(u.get("url") or "#"))}" target="_blank" rel="noopener">{html.escape(str(u["accession"]))}</a></td>'
            f'<td class="wrap">{html.escape(str(u.get("protein_name") or ""))}</td>'
            f'<td>{_cite_pills([u["evidence_id"]] if u.get("evidence_id") else [], ev_index)}</td></tr>'
            for u in uniprot_entries
        )
        unavail_html = ""
        if af_unavail:
            u_items = "".join(
                f'<li><code>{html.escape(u["gene"])}</code> ({html.escape(u["accession"] or "no accession")}): {html.escape(u["reason"])}</li>'
                for u in af_unavail[:20]
            )
            unavail_html = f'<details class="small" style="margin-top:10px"><summary>Unavailable or capped 3D structures ({len(af_unavail)})</summary><ul>{u_items}</ul></details>'

        viewer_html = ""
        if af_rows:
            viewer_html = f"""
  <div class="pv-controls">
    <label for="pv-select"><strong>Protein:</strong></label>
    <select id="pv-select">{af_opts}</select>
    <button type="button" class="btn-tool" id="pv-plddt" aria-pressed="true">Color by pLDDT</button>
    <button type="button" class="btn-tool" id="pv-reset">Reset 3D view</button>
  </div>
  <div id="protein-canvas" role="region" aria-label="3D protein structure viewer"></div>
  <p class="small" id="pv-status">Select a protein above to inspect its embedded AlphaFold monomer structure locally (no external requests).</p>
  <p class="small" id="pv-legend">pLDDT confidence: <b style="color:#0053d6">≥90 Very high</b> · <b style="color:#269ac6">70–90 Confident</b> · <b style="color:#ad9000">50–70 Low</b> · <b style="color:#d95e23">&lt;50 Very low</b>. Confidence describes predicted coordinates, not drug binding or clinical efficacy.</p>
"""
        else:
            viewer_html = '<div class="note">No embedded 3D coordinate models were packaged in this build; the UniProt textual reference table remains fully available below.</div>'

        proteins_panel_html = f"""
<section class="panel" id="tab-proteins" data-name="proteins">
  <div class="plainbox"><b>In plain words.</b> Canonical human UniProtKB/Swiss-Prot records and embedded AlphaFold DB predicted monomer models rendered locally via <code>3Dmol.js</code>. Alternate isoforms are never silently substituted.</div>
  <h2>Proteins 3D &amp; UniProt ({len(af_rows)} embedded models · {len(uniprot_entries)} UniProt entries)</h2>
  <div class="note"><strong>Predicted vs experimental caveat.</strong> {html.escape((proteins_3d or {}).get("caveat", "Predicted computational models only."))}</div>
  {viewer_html}
  <h3>Embedded AlphaFold DB models ({len(af_rows)})</h3>
  <div class="tw"><table>
    <thead><tr><th>Gene</th><th>UniProt</th><th>AlphaFold model</th><th>Isoform</th><th class="num">Residues</th><th class="num">Mean pLDDT</th><th>Type</th><th>Evidence</th></tr></thead>
    <tbody>{af_table_rows}</tbody>
  </table></div>
  {unavail_html}
  <h3>Reviewed UniProtKB/Swiss-Prot entries ({len(uniprot_entries)})</h3>
  <div class="tw"><table>
    <thead><tr><th>Gene</th><th>Accession</th><th>Protein name</th><th>Evidence</th></tr></thead>
    <tbody>{up_table_rows}</tbody>
  </table></div>
</section>
"""

    # Optional reviewed parquet connector panels
    opt_panels_parts: list[str] = []
    for ckey, (tid, tlabel, tdesc) in opt_tab_meta.items():
        cres = optional_connectors.get(ckey) or {}
        if not (cres.get("valid") and cres.get("records")):
            continue
        recs = cres["records"]
        cols = [c for c in recs[0].keys() if c != "evidence_id"]
        th_h = "".join(f'<th>{html.escape(c.replace("_", " "))}</th>' for c in cols) + "<th>Evidence</th>"
        tb_h = "".join(
            "<tr>" + "".join(f'<td>{html.escape(str(r.get(c, "")))}</td>' for c in cols)
            + f'<td>{_cite_pills([r["evidence_id"]] if r.get("evidence_id") else [], ev_index)}</td></tr>'
            for r in recs[:100]
        )
        lc = cres.get("lifecycle") or {}
        opt_panels_parts.append(
            f'<section class="panel" id="tab-{tid}" data-name="{tid}">'
            f'<div class="plainbox"><b>Optional reviewed connector ({html.escape(ckey)}).</b> {html.escape(tdesc)}. Status: <code>{html.escape(str(lc.get("status_code", "")))}</code>.</div>'
            f'<h2>{html.escape(tlabel)} ({cres.get("row_count", len(recs))} rows)</h2>'
            f'<p class="small">{html.escape(str(lc.get("status_reason", "")))}</p>'
            f'<div class="tw"><table><thead><tr>{th_h}</tr></thead><tbody>{tb_h}</tbody></table></div>'
            f'</section>'
        )
    opt_panels_html = "".join(opt_panels_parts)

    # Frozen inputs + evidence catalog
    inp_rows_html = "".join(
        f'<tr><td><strong>{html.escape(str(inp.get("name") or ""))}</strong></td>'
        f'<td class="wrap">{html.escape(str(inp.get("source") or ""))}</td>'
        f'<td>{html.escape(str(inp.get("fetch_mode") or "cached/verified"))}</td>'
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

    # Local JS tags (100% offline: inline or local ./assets/ for split site)
    if inline_js:
        lib_scripts = (
            f'<script data-asset="plotly.min.js">{plotly_js}</script>\n'
            f'<script data-asset="cytoscape.min.js">{cy_js}</script>\n'
            f'<script data-asset="3Dmol-min.js">{mol3d_js}</script>'
        )
        protein_data_tag = (
            f'<script type="text/plain" id="protein-data">{(proteins_3d or {}).get("packed_b64", "")}</script>'
        )
    else:
        lib_scripts = (
            f'<script src="{asset_prefix}plotly.min.js"></script>\n'
            f'<script src="{asset_prefix}cytoscape.min.js"></script>\n'
            f'<script src="{asset_prefix}3Dmol-min.js"></script>'
        )
        protein_data_tag = (
            f'<script type="text/plain" id="protein-data" data-src="{asset_prefix}proteins.b64"></script>'
        )

    # Compact JS payloads (strip bulky fields already rendered server-side)
    compact_profile_top25 = {
        pk: [
            {
                "gene": r["gene"],
                "score": r["score"],
                "meta_log2fc": r["meta_log2fc"],
                "meta_padj": r["meta_padj"],
                "n_cohorts_sig": r["n_cohorts_sig"],
                "cohorts": r.get("cohorts", len(cohorts)),
                "ot_score": r.get("ot_score"),
                "ot_genetic": r.get("ot_genetic"),
                "components": r.get("components") or {},
                "weighted_components": r.get("weighted_components") or {},
                "missing_streams": r.get("missing_streams") or [],
                "incomplete_coverage": bool(r.get("incomplete_coverage")),
                "sensitivity": r.get("sensitivity"),
                "drugs": r.get("drugs") or [],
                "uniprot_accession": r.get("uniprot_accession"),
                "evidence_ids": r.get("evidence_ids") or ([r["evidence_id"]] if r.get("evidence_id") else []),
            }
            for r in rows
        ]
        for pk, rows in profile_top25.items()
    }
    compact_sensitivity = {
        pk: {
            "n_replicates": s.get("n_replicates"),
            "seed": s.get("seed"),
            "concentration": s.get("concentration"),
            "tie_policy": s.get("tie_policy"),
            "interpretation_note": s.get("interpretation_note"),
            "top25": [
                s["genes"][r["gene"]]
                for r in (profile_top25.get(pk) or [])[:25]
                if r["gene"] in (s.get("genes") or {})
            ],
        }
        for pk, s in profile_sensitivity.items()
    }

    pw_plot_data = {
        "up": (pathways_result["upregulated"]["rows"][:10] if pathways_result else []),
        "down": (pathways_result["downregulated"]["rows"][:10] if pathways_result else []),
    }

    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
{base_css}
{EXTRA_CSS}
</style>
{lib_scripts}
</head>
<body>
{draft_banner_html}
<div class="top"><div class="wrap">
  <div class="brand"><h1>{title}</h1>
    <span class="sub">{disease} · Universal Atlas Core · package <code>{atlas_id}@{version}</code> · mode <code>{html.escape(build_mode)}</code> · {created_date}</span></div>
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
  <div class="plainbox"><b>Universal Atlas Core.</b> Deterministic multi-omics evidence explorer generated from a single declarative <code>config.yaml</code>. Every shown figure resolves to an auditable <code>EV:...</code> record or documented calculation. Contrast: <b>{contrast_label}</b>.</div>
  <div class="kpis">
    <div class="kpi"><b>{len(cohorts)}</b><span>human cohorts ({total_samples:,} samples)</span></div>
    <div class="kpi"><b>{denoms.get("protein_coding_target_universe", stats.get("nodes", 0)):,}</b><span>HGNC protein-coding genes (of {denoms.get("measured_unique_inputs", 0):,} measured)</span></div>
    <div class="kpi"><b>{stats.get("claims", 0):,}</b><span>evidence-backed graph claims</span></div>
    <div class="kpi"><b>{len(verified_findings)}</b><span>deterministically verified findings</span></div>
    <div class="kpi"><b>{chosen_total}/{slots_total}</b><span>decision slots ({unique_chosen} unique · {abst_rate:.0%} abstained)</span></div>
    <div class="kpi"><b>{len(processed_layers)}/{len(layers_status)}</b><span>scientific layers processed</span></div>
  </div>
  <div class="note"><strong>Verification &amp; scientific boundary.</strong> Every claim below passed deterministic citation, gene-linkage, numeric, and direction verification against <code>{atlas_id}@{version}</code> (redistributable: <code>{redist}</code>). No laboratory or clinical efficacy validation is claimed; specialist review remains required.</div>
  <h2>Verified summary findings</h2>
  <p class="small">Click any citation pill <code>[#]</code> to inspect the underlying evidence record or jump to the Evidence catalog.</p>
  {findings_html}
  <h2>Where to look, by what you are after</h2>
  <div class="grid">{guide_cards_html}</div>
</section>

{category_panels_html}
{decision_panel_html}

<!-- ================================================================ DATA COVERAGE -->
<section class="panel" id="tab-coverage" data-name="coverage">
  <div class="plainbox"><b>In plain words.</b> Separates scientific evidence layers from presentation widgets and distinguishes requested, implemented, available, processed, human-reviewed, and redistributable states. Missing data are never silently coerced into zeros.</div>
  <h2>Scientific layer lifecycle ({len(processed_layers)} processed of {len(layers_status)} canonical layers)</h2>
  <div class="tw"><table>
    <thead><tr><th>Scientific layer</th><th>Requested</th><th>Implemented</th><th>Available</th><th>Processed</th><th>Reviewed</th><th>Redistributable</th><th>Status</th><th>Details &amp; reason</th></tr></thead>
    <tbody>{layer_lifecycle_rows}</tbody>
  </table></div>
  <h3>Presentation modules (distinct from scientific layers)</h3>
  <div class="tw"><table>
    <thead><tr><th>Module</th><th>Status</th><th>Offline capable</th><th>Depends on layers</th><th>Notes</th></tr></thead>
    <tbody>{pres_mod_rows}</tbody>
  </table></div>
  <h3>HGNC gene universe audit</h3>
  <div class="kpis">
    <div class="kpi"><b>{denoms.get("measured_raw_entries", 0):,}</b><span>raw measured entries</span></div>
    <div class="kpi"><b>{denoms.get("hgnc_resolved_unique", 0):,}</b><span>HGNC-resolved unique genes</span></div>
    <div class="kpi"><b>{denoms.get("protein_coding_target_universe", 0):,}</b><span>protein-coding target universe</span></div>
    <div class="kpi"><b>{(hgnc_audit or {}).get("non_coding_excluded_total", 0):,}</b><span>non-coding excluded by HGNC locus</span></div>
    <div class="kpi"><b>{(hgnc_audit or {}).get("ambiguous_count", 0):,}</b><span>ambiguous symbols (never silently reassigned)</span></div>
    <div class="kpi"><b>{(hgnc_audit or {}).get("unmatched_count", 0):,}</b><span>unmatched input symbols</span></div>
  </div>
  <div class="tw"><table>
    <thead><tr><th>Excluded HGNC locus group / type</th><th class="num">Excluded count</th></tr></thead>
    <tbody>{hgnc_excl_rows}</tbody>
  </table></div>
</section>

<!-- ================================================================ COHORTS -->
<section class="panel" id="tab-cohorts" data-name="cohorts">
  <div class="plainbox"><b>In plain words.</b> Provenance, platforms, included vs excluded non-contrast samples, recruitment institutes, and cross-cohort overlap audit for every configured GEO cohort.</div>
  <h2>Expression cohorts ({len(cohorts)} studies · {total_samples:,} included samples)</h2>
  <div class="tw"><table>
    <thead><tr><th>GSE</th><th>Title</th><th>Platform</th><th class="num">Cases vs Controls</th><th>PMID</th><th>Institute</th><th class="num">Tested / Sig</th><th>Evidence</th></tr></thead>
    <tbody>{cohort_rows_html}</tbody>
  </table></div>
  <div class="howbox"><h4>Cohort overlap, sample/patient granularity &amp; comparability audit</h4>
    <ul>{overlap_notes_html}</ul>
    <p class="small">GEO series matrices list sample-level GSM accessions without separate donor IDs; non-contrast samples (e.g. other diagnoses in multicenter series) are excluded via the configured regex patterns.</p>
  </div>
</section>

<!-- ================================================================ EXPRESSION -->
<section class="panel" id="tab-expression" data-name="expression">
  <div class="plainbox"><b>In plain words.</b> DerSimonian-Laird random-effects meta-analysis across the {len(cohorts)} human cohorts ({contrast_label}), with per-cohort forest plots showing effect sizes and 95% confidence intervals.</div>
  <h2>Expression meta-analysis &amp; cross-cohort forest plot</h2>
  <div class="grid two">
    <div class="plot" id="volcanoPlot" style="height:360px;"></div>
    <div class="plot" id="barPlot" style="height:360px;"></div>
  </div>
  <div class="plot" id="cohortHeatmap" style="height:380px;margin-top:14px;"></div>
  <h3>Per-cohort forest plot (Top 25 genes)</h3>
  <div class="filters">
    <label for="forestGene"><strong>Inspect gene:</strong></label>
    <select id="forestGene" class="btn-tool">{forest_options}</select>
  </div>
  <div class="plot" id="forestPlot" style="height:320px;"></div>
</section>

<!-- ================================================================ RANKINGS -->
<section class="panel" id="tab-candidates" data-name="candidates">
  <div class="plainbox"><b>In plain words.</b> Multi-profile convergence scores over the fixed HGNC protein-coding universe. Missing streams are tracked explicitly without silent weight redistribution.</div>
  <h2>Multi-profile rankings (Top 25)</h2>
  <div class="filters" id="profileChips">{profile_chips_html}</div>
  <p class="lede" id="profileDesc"></p>
  <div class="grid two">
    <div class="plot" id="streamStackPlot" style="height:360px;"></div>
    <div class="plot" id="componentHeatmap" style="height:360px;"></div>
  </div>
  <div class="filters" style="margin-top:14px;">
    <input class="search" id="candFilter" type="search" placeholder="Filter gene symbol...">
    <button type="button" class="btn-tool" id="downloadCsvBtn">Download Top-25 CSV</button>
  </div>
  <div class="tw"><table class="t25" id="candTable">
    <thead><tr><th>#</th><th>Gene</th><th>Score</th><th class="num">90% weight-sens. rank</th><th class="num">Meta log2FC</th><th class="num">Meta padj</th><th class="num">Sig cohorts</th><th class="num">OT score</th><th>Coverage</th><th>Evidence</th></tr></thead>
    <tbody>{cand_rows_html}</tbody>
  </table></div>
</section>

<!-- ================================================================ VALIDATION & ROBUSTNESS -->
<section class="panel" id="tab-validation" data-name="validation">
  <div class="plainbox"><b>In plain words.</b> Reproducible 1,000-replicate Dirichlet weight sensitivity analysis and exact score-sum reconciliation check. Shows how stable ranks are under weight changes — NOT biological confidence intervals or probability of clinical success.</div>
  <h2>Validation, Dirichlet weight sensitivity &amp; score reconciliation</h2>
  <div class="note"><strong>Strict interpretation boundary.</strong> The p05–p95 rank intervals below are <b>90% central weight-sensitivity intervals</b> over 1,000 Dirichlet weight perturbations on the fixed gene universe (distinct from cohort sampling uncertainty and tie-group variation). They are NOT biological confidence intervals, probabilities of success, or external validations.</div>
  <div class="filters" id="valProfileChips">{profile_chips_html}</div>
  <div class="grid two">
    <div class="plot" id="stabilityPlot" style="height:380px;"></div>
    <div class="plot" id="top25FreqPlot" style="height:380px;"></div>
  </div>
  <h3>Score-sum reconciliation &amp; missing-stream coverage audit</h3>
  <div class="tw"><table>
    <thead><tr><th>Profile</th><th>Normalized reference weights</th><th>Zero-weight streams</th><th class="num">Universe</th><th class="num">Incomplete genes</th><th class="num">Max |diff|</th><th>Check</th></tr></thead>
    <tbody>{reconcile_rows}</tbody>
  </table></div>
  <h3>Circularity &amp; source-dependence disclosure</h3>
  <div class="tw"><table>
    <thead><tr><th>Profile</th><th>Uses drug/clinical/OT history?</th><th>Evaluation boundary</th></tr></thead>
    <tbody>{circularity_rows}</tbody>
  </table></div>
</section>

{pathways_panel_html}
{network_panel_html}
{proteins_panel_html}
{opt_panels_html}

<!-- ================================================================ METHODS -->
<section class="panel" id="tab-methods" data-name="methods">
  <div class="plainbox"><b>In plain words.</b> Reproducibility recipe, frozen SHA-256 input checksums, licences, and exclusions.</div>
  <h2>Methods, provenance &amp; frozen input checksums</h2>
  <p><strong>Package:</strong> <code>{atlas_id}@{version}</code> · <strong>Build mode:</strong> <code>{html.escape(build_mode)}</code> · <strong>Config SHA-256:</strong> <code>{html.escape(str(coverage_summary.get("config_content_sha256", "")))}</code></p>
  <p><strong>Licence:</strong> {lic} · <strong>Redistributable:</strong> <code>{redist}</code></p>
  <p><strong>Provenance:</strong> {provenance}</p>
  <p><strong>Missing-data policy:</strong> <code>{html.escape(str(coverage_summary.get("missing_data_policy", "explicit_missing_no_redistribution")))}</code> — absent streams are never silently coerced to zero or redistributed across other weights.</p>
  <h3>Frozen input checksums ({len(inputs_checksums)})</h3>
  <div class="tw"><table>
    <thead><tr><th>Input</th><th>Source</th><th>Fetch mode</th><th class="num">Bytes</th><th>SHA-256</th></tr></thead>
    <tbody>{inp_rows_html}</tbody>
  </table></div>
</section>

<!-- ================================================================ EVIDENCE -->
<section class="panel" id="tab-provenance" data-name="provenance">
  <div class="plainbox"><b>In plain words.</b> Complete searchable catalog of every <code>EV:...</code> record cited in this report.</div>
  <h2>Evidence catalog ({len(ev_list)} cited records)</h2>
  <div class="filters"><input class="search" id="esearch" type="search" placeholder="Filter evidence (gene, type, id)" aria-label="Filter evidence records"><span class="small" id="ecount"></span></div>
  <div id="evlist">{ev_rows_html}</div>
</section>

</main>

<div class="wrap"><footer>{title} · Universal Atlas Core ({atlas_id}@{version}, mode={html.escape(build_mode)}). {lic}. Bundled JS: Plotly.js (MIT), Cytoscape.js (MIT), 3Dmol.js (BSD-3-Clause). Research prototype; not medical advice.</footer></div>

<div id="evModalBackdrop" role="dialog" aria-modal="true" aria-labelledby="evModalTitle">
  <div id="evModal">
    <header>
      <h3 id="evModalTitle">Evidence record</h3>
      <button type="button" class="closebtn" id="evModalClose">Close</button>
    </header>
    <div id="evModalBody"></div>
    <p class="small" style="margin-top:10px"><a id="evModalJump" href="#tab-provenance">Jump to Evidence catalog entry →</a></p>
  </div>
</div>

{protein_data_tag}

<script>
(function(){{
  var VOLCANO = {_safe_json(volcano_points)};
  var TOP_CANDS = {_safe_json(compact_profile_top25.get(default_profile, [])[:15])};
  var HEATMAP = {_safe_json(cohort_heatmap)};
  var FOREST = {_safe_json(forest_data)};
  var PROFILES = {_safe_json({"default_profile": default_profile, "profiles": profiles_meta, "top25": compact_profile_top25, "ev_index": ev_index, "n_cohorts": len(cohorts)})};
  var SENS = {_safe_json(compact_sensitivity)};
  var PW_DATA = {_safe_json(pw_plot_data)};
  var NET_DATA = {_safe_json((network_payload or {}).get("cytoscape") or {"nodes": [], "edges": []})};
  var EV_MAP = {_safe_json({e["id"]: e for e in ev_list})};

  var panels = [].slice.call(document.querySelectorAll('.panel'));
  var tabs = [].slice.call(document.querySelectorAll('.tab'));
  var nb = document.getElementById('navbtn'), nm = document.getElementById('navmenu');
  var plottedExpr = false, plottedPw = false, cy = null, viewer3d = null, proteinsUnpacked = null, plddtMode = true;
  var activeProfile = PROFILES.default_profile;

  function esc(t){{ var d = document.createElement('div'); d.textContent = String(t == null ? '' : t); return d.innerHTML; }}
  function closeMenu(){{ if(nm && !nm.hidden){{ nm.hidden = true; nb.setAttribute('aria-expanded','false'); }} }}
  function resizePlots(p){{
    if(!window.Plotly || !p) return;
    [].slice.call(p.querySelectorAll('.js-plotly-plot')).forEach(function(d){{ try{{ Plotly.Plots.resize(d); }}catch(e){{}} }});
  }}

  async function loadProteinPayload(){{
    if(proteinsUnpacked !== null) return proteinsUnpacked;
    var el = document.getElementById('protein-data');
    if(!el) return [];
    var src = el.getAttribute('data-src');
    var b64 = src ? (await (await fetch(src)).text()).trim() : el.textContent.trim();
    if(!b64) return [];
    var raw = Uint8Array.from(atob(b64), function(c){{ return c.charCodeAt(0); }});
    var text = await new Response(new Blob([raw]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
    proteinsUnpacked = (JSON.parse(text).proteins) || [];
    return proteinsUnpacked;
  }}

  function renderProfile(key){{
    activeProfile = key;
    var prof = (PROFILES.profiles || []).filter(function(p){{ return p.key === key; }})[0] || (PROFILES.profiles || [])[0];
    var rows = (PROFILES.top25 || {{}})[key] || [];
    var descEl = document.getElementById('profileDesc');
    if(descEl && prof){{
      var w = Object.keys(prof.weights || {{}}).map(function(k){{ return k + ' ' + Number(prof.weights[k]).toFixed(2); }}).join(', ');
      descEl.textContent = (prof.description || prof.title) + ' Reference weights: ' + w + '.';
    }}
    [].slice.call(document.querySelectorAll('#profileChips .chip, #valProfileChips .chip')).forEach(function(c){{
      c.setAttribute('aria-pressed', c.getAttribute('data-profile') === key ? 'true' : 'false');
    }});
    var tb = document.querySelector('#candTable tbody');
    if(tb){{
      tb.innerHTML = rows.map(function(c, i){{
        var eids = c.evidence_ids || [];
        var cites = eids.map(function(eid){{
          var idx = (PROFILES.ev_index || {{}})[eid];
          return '<a class="cite ev-pill" href="#ev-' + eid.replace(/[^a-zA-Z0-9_-]+/g,'-') + '" data-ev-id="' + esc(eid) + '">' + esc(idx ? '['+idx+']' : eid) + '</a>';
        }}).join(' ');
        var stab = c.sensitivity ? (Math.round(c.sensitivity.rank_p05) + '–' + Math.round(c.sensitivity.rank_p95)) : '—';
        var cov = c.incomplete_coverage ? ('incomplete (' + (c.missing_streams || []).join(', ') + ')') : 'complete';
        return '<tr><td>' + (i+1) + '</td><td><strong>' + esc(c.gene) + '</strong></td>'
          + '<td class="num"><span class="score" style="width:' + Math.round((c.score || 0)*56) + 'px"></span>' + Number(c.score || 0).toFixed(3) + '</td>'
          + '<td class="num">' + esc(stab) + '</td>'
          + '<td class="num">' + (c.meta_log2fc >= 0 ? '+' : '') + Number(c.meta_log2fc || 0).toFixed(2) + '</td>'
          + '<td class="num">' + Number(c.meta_padj || 1).toExponential(2) + '</td>'
          + '<td class="num">' + (c.n_cohorts_sig || 0) + '/' + (c.cohorts || PROFILES.n_cohorts || 1) + '</td>'
          + '<td class="num">' + (c.ot_score != null ? Number(c.ot_score).toFixed(3) : '—') + '</td>'
          + '<td>' + esc(cov) + '</td>'
          + '<td class="cites">' + cites + '</td></tr>';
      }}).join('');
    }}
    if(window.Plotly && prof && rows.length){{
      var streams = Object.keys(prof.weights || {{}});
      var palette = ['#2a78d6','#1baf7a','#eb6834','#6250d6','#eda100','#e87ba4'];
      var top15 = rows.slice(0, 15);
      if(document.getElementById('streamStackPlot')){{
        var traces = streams.map(function(s, si){{
          return {{
            type: 'bar', name: s,
            x: top15.map(function(r){{ return r.gene; }}),
            y: top15.map(function(r){{ return (r.weighted_components && r.weighted_components[s] != null) ? r.weighted_components[s] : 0; }}),
            marker: {{ color: palette[si % palette.length] }}
          }};
        }});
        Plotly.newPlot('streamStackPlot', traces, {{
          barmode: 'stack', title: prof.title + ' — stream stack (top 15)',
          paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
          yaxis: {{ title: 'Weighted contribution', gridcolor: 'rgba(137,135,129,.22)' }},
          margin: {{ t: 40, l: 50, r: 16, b: 56 }}, legend: {{ orientation: 'h', y: -0.25 }}
        }}, {{ responsive: true }});
      }}
      if(document.getElementById('componentHeatmap')){{
        var z = top15.map(function(r){{ return streams.map(function(s){{ var v = (r.components || {{}})[s]; return v == null ? null : v; }}); }});
        Plotly.newPlot('componentHeatmap', [{{
          type: 'heatmap', x: streams, y: top15.map(function(r){{ return r.gene; }}), z: z,
          zmin: 0, zmax: 1, colorscale: 'Blues', colorbar: {{ title: 'Component' }}
        }}], {{
          title: 'Unweighted component heatmap (blank = missing)',
          paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
          margin: {{ t: 40, l: 82, r: 16, b: 52 }}
        }}, {{ responsive: true }});
      }}
    }}
  }}

  function renderValidationPlots(key){{
    if(!window.Plotly) return;
    var sObj = SENS[key];
    if(!sObj || !sObj.top25 || !sObj.top25.length) return;
    var items = sObj.top25.slice(0, 20).reverse();
    if(document.getElementById('stabilityPlot')){{
      Plotly.newPlot('stabilityPlot', [{{
        type: 'scatter', mode: 'markers',
        y: items.map(function(d){{ return d.gene; }}),
        x: items.map(function(d){{ return d.rank_median; }}),
        error_x: {{
          type: 'data', symmetric: false,
          array: items.map(function(d){{ return Math.max(0, d.rank_p95 - d.rank_median); }}),
          arrayminus: items.map(function(d){{ return Math.max(0, d.rank_median - d.rank_p05); }}),
          color: '#2a78d6'
        }},
        marker: {{ color: '#1c1c1b', size: 7 }}
      }}], {{
        title: '90% central weight-sensitivity rank interval (p05–median–p95, ' + sObj.n_replicates + ' Dirichlet draws)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
        xaxis: {{ title: 'Rank (lower is higher priority)', autorange: 'reversed', gridcolor: 'rgba(137,135,129,.22)' }},
        margin: {{ t: 44, l: 88, r: 18, b: 48 }}
      }}, {{ responsive: true }});
    }}
    if(document.getElementById('top25FreqPlot')){{
      Plotly.newPlot('top25FreqPlot', [{{
        type: 'bar', orientation: 'h',
        y: items.map(function(d){{ return d.gene; }}),
        x: items.map(function(d){{ return Math.round(d.freq_top25 * 100); }}),
        marker: {{ color: '#1baf7a' }}
      }}], {{
        title: 'Frequency remaining in Top 25 across Dirichlet draws (%)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
        xaxis: {{ title: '% of 1,000 weight draws in Top 25', range: [0, 105], gridcolor: 'rgba(137,135,129,.22)' }},
        margin: {{ t: 44, l: 88, r: 18, b: 48 }}
      }}, {{ responsive: true }});
    }}
  }}

  function renderForest(gene){{
    if(!window.Plotly || !document.getElementById('forestPlot')) return;
    var pts = FOREST[gene] || [];
    if(!pts.length) return;
    Plotly.newPlot('forestPlot', [{{
      type: 'scatter', mode: 'markers',
      y: pts.map(function(d){{ return d.cohort; }}),
      x: pts.map(function(d){{ return d.log2fc; }}),
      error_x: {{
        type: 'data', symmetric: false,
        array: pts.map(function(d){{ return Math.max(0, d.ci_high - d.log2fc); }}),
        arrayminus: pts.map(function(d){{ return Math.max(0, d.log2fc - d.ci_low); }}),
        color: '#4d4c49'
      }},
      marker: {{
        size: pts.map(function(d){{ return d.is_meta ? 13 : 9; }}),
        symbol: pts.map(function(d){{ return d.is_meta ? 'diamond' : 'circle'; }}),
        color: pts.map(function(d){{ return d.is_meta ? '#eb6834' : '#2a78d6'; }})
      }}
    }}], {{
      title: gene + ' — per-cohort log2FC (95% CI) & DerSimonian-Laird pooled estimate',
      paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
      xaxis: {{ title: 'log2FC (95% CI)', zeroline: true, zerolinecolor: '#85837d', gridcolor: 'rgba(137,135,129,.22)' }},
      margin: {{ t: 42, l: 145, r: 20, b: 46 }}
    }}, {{ responsive: true }});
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
        title: 'Random-Effects Meta-Analysis Volcano (HGNC protein-coding)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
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
        title: 'Top 15 Ranked Protein-Coding Candidates (Pooled log2FC)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
        yaxis: {{ title: 'Meta log2FC', gridcolor: 'rgba(137,135,129,.22)' }},
        margin: {{ t: 42, l: 55, r: 18, b: 56 }}
      }}, {{ responsive: true }});
    }}
    if(HEATMAP.genes && HEATMAP.genes.length && HEATMAP.cohorts && HEATMAP.cohorts.length && document.getElementById('cohortHeatmap')){{
      Plotly.newPlot('cohortHeatmap', [{{
        type: 'heatmap', x: HEATMAP.cohorts, y: HEATMAP.genes, z: HEATMAP.z,
        colorscale: 'RdBu', reversescale: true, zmid: 0, colorbar: {{ title: 'log2FC' }}
      }}], {{
        title: 'Per-Cohort log2FC Consistency (Top 15 Candidates)',
        paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
        margin: {{ t: 42, l: 90, r: 20, b: 50 }}
      }}, {{ responsive: true }});
    }}
    var fg = document.getElementById('forestGene');
    if(fg && fg.value) renderForest(fg.value);
  }}

  function renderPathwayPlot(){{
    if(plottedPw || !window.Plotly || !document.getElementById('pathwayPlot')) return;
    plottedPw = true;
    var rows = (PW_DATA.up || []).concat(PW_DATA.down || []).slice(0, 16).reverse();
    if(!rows.length) return;
    Plotly.newPlot('pathwayPlot', [{{
      type: 'bar', orientation: 'h',
      y: rows.map(function(r){{ return r.pathway_name.slice(0, 48); }}),
      x: rows.map(function(r){{ return -Math.log10(Math.max(r.padj, 1e-50)) * (r.direction === 'downregulated' ? -1 : 1); }}),
      marker: {{ color: rows.map(function(r){{ return r.direction === 'upregulated' ? '#eb6834' : '#2a78d6'; }}) }}
    }}], {{
      title: 'Reactome ORA signed -log10(BH padj) (right=upregulated, left=downregulated)',
      paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {{ color: '#1c1c1b', size: 11 }},
      xaxis: {{ title: 'Signed -log10(padj)', zeroline: true, gridcolor: 'rgba(137,135,129,.22)' }},
      margin: {{ t: 42, l: 240, r: 20, b: 48 }}
    }}, {{ responsive: true }});
  }}

  function initCytoscape(){{
    if(cy || !window.cytoscape || !document.getElementById('cy-box')) return;
    cy = cytoscape({{
      container: document.getElementById('cy-box'),
      elements: (NET_DATA.nodes || []).concat(NET_DATA.edges || []),
      layout: {{ name: 'cose', animate: false, nodeRepulsion: 7500, idealEdgeLength: 85 }},
      style: [
        {{ selector: 'node', style: {{ 'label': 'data(label)', 'font-size': 10, 'color': '#1c1c1b', 'text-valign': 'bottom', 'text-margin-y': 3 }} }},
        {{ selector: 'node[kind="gene"]', style: {{ 'background-color': '#2a78d6', 'width': 20, 'height': 20 }} }},
        {{ selector: 'node[kind="drug"]', style: {{ 'background-color': '#1baf7a', 'shape': 'diamond', 'width': 15, 'height': 15, 'font-size': 9 }} }},
        {{ selector: 'node[kind="disease"]', style: {{ 'background-color': '#eda100', 'shape': 'round-rectangle', 'width': 38, 'height': 22, 'font-weight': 'bold' }} }},
        {{ selector: 'edge', style: {{ 'width': 1.4, 'line-color': '#9aa0aa', 'curve-style': 'bezier', 'opacity': 0.78 }} }},
        {{ selector: 'edge[kind="string_physical_experimental"]', style: {{ 'line-color': '#6250d6', 'width': 2.2 }} }},
        {{ selector: 'edge[kind="string_functional_association"]', style: {{ 'line-color': '#85837d', 'line-style': 'dotted' }} }},
        {{ selector: 'edge[kind="upregulated_in"]', style: {{ 'line-color': '#e34948', 'line-style': 'dashed' }} }},
        {{ selector: 'edge[kind="downregulated_in"]', style: {{ 'line-color': '#2a78d6', 'line-style': 'dashed' }} }},
        {{ selector: 'edge[kind="drug_index_disease"]', style: {{ 'line-color': '#1baf7a', 'target-arrow-shape': 'triangle', 'target-arrow-color': '#1baf7a' }} }},
        {{ selector: 'edge[kind="drug_other_indication"]', style: {{ 'line-color': '#eb6834', 'line-style': 'dashed', 'target-arrow-shape': 'triangle', 'target-arrow-color': '#eb6834' }} }}
      ]
    }});
    cy.on('tap', 'edge', function(evt){{
      var d = evt.target.data();
      var info = document.getElementById('cy-info');
      if(info) info.textContent = d.kind + ': ' + d.source_label + ' → ' + d.target_label + ' · ' + d.measure + ' · ' + d.source_db + (d.ev ? ' (' + d.ev + ')' : '');
    }});
    cy.on('tap', 'node', function(evt){{
      var d = evt.target.data();
      var info = document.getElementById('cy-info');
      if(info) info.textContent = d.kind + ': ' + d.label + (d.score != null ? ' · score ' + d.score : '') + (d.log2fc != null ? ' · log2FC ' + d.log2fc : '') + (d.ev ? ' (' + d.ev + ')' : '');
    }});
  }}

  async function init3DViewer(){{
    var box = document.getElementById('protein-canvas');
    var stEl = document.getElementById('pv-status');
    if(!box || !window.$3Dmol) return;
    try {{
      var prots = await loadProteinPayload();
      if(!prots.length){{ if(stEl) stEl.textContent = 'No embedded 3D coordinates available.'; return; }}
      if(!viewer3d){{
        viewer3d = $3Dmol.createViewer(box, {{ backgroundColor: '#f3f5f7', antialias: true }});
      }}
      function drawSelected(){{
        var sel = document.getElementById('pv-select');
        var idx = sel ? Number(sel.value) : 0;
        var p = prots[idx] || prots[0];
        viewer3d.removeAllModels();
        viewer3d.addModel(p.pdb, 'pdb');
        if(plddtMode){{
          viewer3d.setStyle({{}}, {{ cartoon: {{ colorfunc: function(a){{ return a.b >= 90 ? '#0053d6' : a.b >= 70 ? '#65cbf3' : a.b >= 50 ? '#ffdb13' : '#ff7d45'; }} }} }});
        }} else {{
          viewer3d.setStyle({{}}, {{ cartoon: {{ color: 'spectrum' }} }});
        }}
        viewer3d.zoomTo();
        viewer3d.render();
        if(stEl) stEl.textContent = p.gene + ' (' + p.accession + ', ' + p.model + ' v' + p.version + ', ' + p.residue_count + ' aa, mean pLDDT ' + (p.mean_plddt || 'n/a') + ') · Drag to rotate, scroll to zoom.';
      }}
      var sel = document.getElementById('pv-select');
      if(sel && !sel._bound){{ sel._bound = true; sel.addEventListener('change', drawSelected); }}
      var pBtn = document.getElementById('pv-plddt');
      if(pBtn && !pBtn._bound){{ pBtn._bound = true; pBtn.addEventListener('click', function(){{ plddtMode = !plddtMode; pBtn.setAttribute('aria-pressed', String(plddtMode)); drawSelected(); }}); }}
      var rBtn = document.getElementById('pv-reset');
      if(rBtn && !rBtn._bound){{ rBtn._bound = true; rBtn.addEventListener('click', function(){{ if(viewer3d){{ viewer3d.zoomTo(); viewer3d.render(); }} }}); }}
      drawSelected();
    }} catch(err){{
      if(stEl) stEl.textContent = '3D WebGL viewer unavailable in this environment (' + err.message + '). Textual AlphaFold and UniProt tables below remain complete.';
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
    if(name === 'validation') renderValidationPlots(activeProfile);
    if(name === 'expression') renderExprPlots();
    if(name === 'pathways') renderPathwayPlot();
    if(name === 'network'){{ initCytoscape(); if(cy){{ cy.resize(); cy.fit(undefined, 28); }} }}
    if(name === 'proteins') init3DViewer();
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

  // Profile chips (Rankings & Validation)
  [].slice.call(document.querySelectorAll('#profileChips .chip, #valProfileChips .chip')).forEach(function(chip){{
    chip.addEventListener('click', function(){{
      var k = chip.getAttribute('data-profile');
      renderProfile(k);
      renderValidationPlots(k);
    }});
  }});

  // Forest selector
  var fg = document.getElementById('forestGene');
  if(fg){{ fg.addEventListener('change', function(){{ renderForest(fg.value); }}); }}

  // Download Top-25 CSV
  var csvBtn = document.getElementById('downloadCsvBtn');
  if(csvBtn){{ csvBtn.addEventListener('click', function(){{
    var rows = (PROFILES.top25 || {{}})[activeProfile] || [];
    var header = ['rank','gene','score','rank_p05','rank_median','rank_p95','freq_top25','meta_log2fc','meta_padj','n_cohorts_sig','ot_score','incomplete_coverage'];
    var lines = [header.join(',')].concat(rows.map(function(r, i){{
      var s = r.sensitivity || {{}};
      return [i+1, r.gene, r.score, s.rank_p05 ?? '', s.rank_median ?? '', s.rank_p95 ?? '', s.freq_top25 ?? '', r.meta_log2fc, r.meta_padj, r.n_cohorts_sig, r.ot_score ?? '', r.incomplete_coverage].join(',');
    }}));
    var blob = new Blob([lines.join('\\n')], {{ type: 'text/csv;charset=utf-8;' }});
    var a = document.createElement('a'); a.href = URL.createObjectURL(blob);
    a.download = '{atlas_id}_' + activeProfile + '_top25.csv'; a.click();
  }}); }}

  // Cytoscape controls
  var cySearch = document.getElementById('cySearch');
  if(cySearch){{ cySearch.addEventListener('input', function(){{
    if(!cy) return;
    var q = cySearch.value.trim().toUpperCase();
    cy.nodes().forEach(function(n){{
      var hit = !q || String(n.data('label') || '').toUpperCase().indexOf(q) >= 0;
      n.style('opacity', hit ? 1 : 0.2);
    }});
  }}); }}
  [].slice.call(document.querySelectorAll('[data-cy-filter]')).forEach(function(btn){{
    btn.addEventListener('click', function(){{
      if(!cy) return;
      var f = btn.getAttribute('data-cy-filter');
      [].slice.call(document.querySelectorAll('[data-cy-filter]')).forEach(function(b){{ b.setAttribute('aria-pressed', b === btn ? 'true' : 'false'); }});
      cy.edges().forEach(function(e){{
        var showE = (f === 'all') || (e.data('kind') === f) || (e.data('relation_class') === f);
        e.style('display', showE ? 'element' : 'none');
      }});
    }});
  }});
  var zIn = document.getElementById('cyZoomIn'); if(zIn) zIn.addEventListener('click', function(){{ if(cy) cy.zoom(cy.zoom() * 1.25); }});
  var zOut = document.getElementById('cyZoomOut'); if(zOut) zOut.addEventListener('click', function(){{ if(cy) cy.zoom(cy.zoom() * 0.8); }});
  var zRes = document.getElementById('cyReset'); if(zRes) zRes.addEventListener('click', function(){{ if(cy){{ cy.elements().style('opacity', 1).style('display', 'element'); cy.fit(undefined, 28); }} }});

  // Table filters
  var cf = document.getElementById('candFilter');
  if(cf){{ cf.addEventListener('input', function(){{
    var q = cf.value.trim().toUpperCase();
    [].slice.call(document.querySelectorAll('#candTable tbody tr')).forEach(function(tr){{ tr.style.display = !q || tr.textContent.toUpperCase().indexOf(q) >= 0 ? '' : 'none'; }});
  }}); }}
  var cdf = document.getElementById('clinDrugFilter');
  if(cdf){{ cdf.addEventListener('input', function(){{
    var q = cdf.value.trim().toUpperCase();
    [].slice.call(document.querySelectorAll('#clinDrugTable tbody tr')).forEach(function(tr){{ tr.style.display = !q || tr.textContent.toUpperCase().indexOf(q) >= 0 ? '' : 'none'; }});
  }}); }}

  // Evidence search
  var evRows = [].slice.call(document.querySelectorAll('#evlist .ev')), es = document.getElementById('esearch');
  function efilt(){{
    var s = (es ? es.value : '').trim().toLowerCase(), n = 0;
    evRows.forEach(function(e){{ var v = !s || e.textContent.toLowerCase().indexOf(s) >= 0; e.style.display = v ? '' : 'none'; if(v) n++; }});
    var ec = document.getElementById('ecount'); if(ec) ec.textContent = n + ' of ' + evRows.length + ' shown';
  }}
  if(es){{ es.addEventListener('input', efilt); efilt(); }}

  // Evidence modal & deep anchor navigation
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
          + (rec.link ? '<p><a href="' + esc(rec.link) + '" target="_blank" rel="noopener">Open external source (requires network) →</a></p>' : '');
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

  window.addEventListener('hashchange', function(){{
    var h2 = (location.hash || '').replace('#tab=','').replace('#tab-','').replace('#','');
    if(document.getElementById('tab-' + h2)) show(h2, false);
  }});
  var h = (location.hash || '').replace('#tab=','').replace('#','');
  if(h.indexOf('tab-') === 0 && document.getElementById(h)) h = h.slice(4);
  show(document.getElementById('tab-' + h) ? h : 'overview', false);
}})();
</script>
</body>
</html>
"""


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
    build_mode: str = "approved_production",
    coverage_summary: dict[str, Any] | None = None,
    hgnc_audit: dict[str, Any] | None = None,
    cohort_overlap_audit: dict[str, Any] | None = None,
    forest_data: dict[str, list[dict[str, Any]]] | None = None,
    profile_sensitivity: dict[str, dict[str, Any]] | None = None,
    profile_reconciliation: dict[str, dict[str, Any]] | None = None,
    pathways_result: dict[str, Any] | None = None,
    ot_target_profiles: dict[str, dict[str, Any]] | None = None,
    network_payload: dict[str, Any] | None = None,
    proteins_3d: dict[str, Any] | None = None,
    category_views: dict[str, list[dict[str, Any]]] | None = None,
    category_definitions: dict[str, dict[str, str]] | None = None,
    optional_connectors: dict[str, dict[str, Any]] | None = None,
    split_site_dir: Path | None = None,
) -> Path:
    """Render 100%-offline single-file report.html (zero CDN) + optional optimized split static site/."""
    plotly_js = get_plotlyjs()
    cy_js = CYTOSCAPE_JS_PATH.read_text(encoding="utf-8") if CYTOSCAPE_JS_PATH.exists() else ""
    mol3d_js = THREEDMOL_JS_PATH.read_text(encoding="utf-8") if THREEDMOL_JS_PATH.exists() else ""

    common_kwargs: dict[str, Any] = {
        "plotly_js": plotly_js,
        "cy_js": cy_js,
        "mol3d_js": mol3d_js,
        "manifest": manifest,
        "stats": stats,
        "top_candidates": top_candidates,
        "volcano_points": volcano_points,
        "cohorts": cohorts,
        "verified_findings": verified_findings,
        "abstentions": abstentions,
        "drugs": drugs,
        "inputs_checksums": inputs_checksums,
        "layers_status": layers_status or [],
        "ranking_profiles": ranking_profiles or [{"key": default_profile, "title": "Default ranking", "weights": {"expression": 1.0}}],
        "default_profile": default_profile,
        "profile_top25": profile_top25 or {default_profile: top_candidates},
        "decisions": decisions or {"policy": {"min_per_list": 0, "max_per_list": 4}, "summary": {}, "blocks": []},
        "uniprot_entries": uniprot_entries or [],
        "cohort_heatmap": cohort_heatmap or {"cohorts": [], "genes": [], "z": []},
        "evidence_catalog": evidence_catalog or [],
        "build_mode": build_mode,
        "coverage_summary": coverage_summary or {},
        "hgnc_audit": hgnc_audit or {},
        "cohort_overlap_audit": cohort_overlap_audit or {"notes": []},
        "forest_data": forest_data or {},
        "profile_sensitivity": profile_sensitivity or {},
        "profile_reconciliation": profile_reconciliation or {},
        "pathways_result": pathways_result,
        "ot_target_profiles": ot_target_profiles or {},
        "network_payload": network_payload,
        "proteins_3d": proteins_3d,
        "category_views": category_views or {},
        "category_definitions": category_definitions or CATEGORY_DEFINITIONS,
        "optional_connectors": optional_connectors or {},
    }

    single_html = _render_html_document(inline_js=True, asset_prefix="", **common_kwargs)
    dest = Path(dest_html).resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(single_html, encoding="utf-8")

    if split_site_dir is not None:
        site_dir = Path(split_site_dir).resolve()
        assets_out = site_dir / "assets"
        assets_out.mkdir(parents=True, exist_ok=True)
        (assets_out / "plotly.min.js").write_text(plotly_js, encoding="utf-8")
        (assets_out / "cytoscape.min.js").write_text(cy_js, encoding="utf-8")
        (assets_out / "3Dmol-min.js").write_text(mol3d_js, encoding="utf-8")
        (assets_out / "proteins.b64").write_text((proteins_3d or {}).get("packed_b64", ""), encoding="utf-8")
        split_html = _render_html_document(inline_js=False, asset_prefix="./assets/", **common_kwargs)
        (site_dir / "index.html").write_text(split_html, encoding="utf-8")

    return dest
