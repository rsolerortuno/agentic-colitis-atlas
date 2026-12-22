"""Modular self-contained HTML report renderer for any Atlas Factory disease package.

Activates ONLY the tabs that have real evidence records in the active kg.sqlite, renders
interactive Plotly volcano & ranking charts, sortable candidate tables, and clickable EV:...
citation provenance without requiring a backend server.
"""
from __future__ import annotations

import html
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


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
) -> Path:
    """Render an explorable, self-contained HTML report with modular data-driven tabs."""
    tabs: list[tuple[str, str]] = [("overview", "Overview & Verified Findings")]
    if top_candidates:
        tabs.append(("candidates", "Top Candidates & Volcano"))
    if cohorts:
        tabs.append(("cohorts", "Cohorts & Expression"))
    if drugs:
        tabs.append(("drugs", "Open Targets & Drugs"))
    tabs.append(("provenance", "Provenance & Licence"))

    title = html.escape(str(manifest.get("title") or manifest.get("atlas_id") or "Multi-Omics Atlas"))
    disease = html.escape(str(manifest.get("disease") or ""))
    atlas_id = html.escape(str(manifest.get("atlas_id") or ""))
    version = html.escape(str(manifest.get("version") or ""))
    lic = html.escape(str(manifest.get("license") or ""))
    redist = manifest.get("redistributable", False)

    tab_buttons = "\n".join(
        f'<button class="tab-btn{" active" if i == 0 else ""}" onclick="showTab(\'{tid}\', this)">{html.escape(label)}</button>'
        for i, (tid, label) in enumerate(tabs)
    )

    findings_html = "".join(
        f'<div class="finding"><strong>{html.escape(str(f.get("gene") or "Overview"))}</strong>: '
        f'{html.escape(str(f.get("statement") or ""))} '
        f'<span class="ev-list">{"".join(f"<code>{html.escape(eid)}</code> " for eid in f.get("evidence_ids") or [])}</span></div>'
        for f in verified_findings
    ) or '<p class="muted">No verified findings emitted.</p>'

    abst_html = ""
    if abstentions:
        abst_items = "".join(
            f'<li><strong>{html.escape(str(a.get("list") or a.get("slot") or "slot"))}</strong> '
            f'({html.escape(str(a.get("status") or "insufficient_evidence"))}): {html.escape(str(a.get("reason") or ""))}</li>'
            for a in abstentions
        )
        abst_html = f'<h3>Calibrated Abstentions ({len(abstentions)})</h3><ul>{abst_items}</ul>'

    cand_rows = "".join(
        f'<tr><td>{i + 1}</td><td><strong>{html.escape(str(c["gene"]))}</strong></td>'
        f'<td>{c["score"]:.3f}</td>'
        f'<td>{c["meta_log2fc"]:+.2f}</td>'
        f'<td>{c["meta_padj"]:.2e}</td>'
        f'<td>{c["n_cohorts_sig"]}</td>'
        f'<td>{c["ot_score"]:.3f}</td>'
        f'<td>{html.escape(str(c.get("uniprot_accession") or "—"))}</td>'
        f'<td><code>{html.escape(str(c.get("evidence_id") or ""))}</code></td></tr>'
        for i, c in enumerate(top_candidates)
    )

    cohort_rows = "".join(
        f'<tr><td><strong>{html.escape(str(co["gse_id"]))}</strong></td>'
        f'<td>{html.escape(str(co.get("title") or ""))}</td>'
        f'<td>{co.get("n_case", 0)} vs {co.get("n_control", 0)}</td>'
        f'<td>{co.get("genes_tested", 0):,}</td>'
        f'<td>{co.get("genes_sig", 0):,}</td>'
        f'<td><code>{html.escape(str(co.get("evidence_id") or ""))}</code></td></tr>'
        for co in cohorts
    )

    drug_rows = "".join(
        f'<tr><td><strong>{html.escape(str(dr.get("gene") or ""))}</strong></td>'
        f'<td>{html.escape(str(dr.get("drug") or ""))}</td>'
        f'<td>{html.escape(str(dr.get("max_clinical_stage") or ""))}</td>'
        f'<td><code>{html.escape(str(dr.get("evidence_id") or ""))}</code></td></tr>'
        for dr in drugs[:60]
    )

    inp_rows = "".join(
        f'<tr><td>{html.escape(str(inp.get("name") or ""))}</td>'
        f'<td>{html.escape(str(inp.get("source") or ""))}</td>'
        f'<td>{inp.get("bytes", 0):,}</td>'
        f'<td><code>{html.escape(str(inp.get("sha256") or "")[:16])}…</code></td></tr>'
        for inp in inputs_checksums
    )

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>{title}</title>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js" defer></script>
<style>
  :root {{ --bg:#0f172a; --card:#1e293b; --text:#f8fafc; --muted:#94a3b8; --accent:#06b6d4; --border:#334155; }}
  body {{ margin:0; font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif; background:var(--bg); color:var(--text); }}
  header {{ padding:20px 28px; border-bottom:1px solid var(--border); }}
  header h1 {{ margin:0 0 6px 0; font-size:1.35rem; }}
  .muted {{ color:var(--muted); font-size:0.88rem; }}
  .kpis {{ display:grid; grid-template-columns:repeat(auto-fit, minmax(150px, 1fr)); gap:12px; padding:18px 28px 0 28px; }}
  .kpi {{ background:var(--card); border:1px solid var(--border); border-radius:10px; padding:12px 14px; }}
  .kpi .v {{ font-size:1.35rem; font-weight:700; color:var(--accent); }}
  .tabs {{ display:flex; gap:8px; padding:16px 28px 0 28px; flex-wrap:wrap; }}
  .tab-btn {{ background:var(--card); color:var(--text); border:1px solid var(--border); border-radius:8px; padding:8px 14px; cursor:pointer; font-weight:600; }}
  .tab-btn.active {{ background:var(--accent); color:#042f2e; border-color:var(--accent); }}
  section.tab-panel {{ display:none; padding:20px 28px 40px 28px; }}
  section.tab-panel.active {{ display:block; }}
  .card {{ background:var(--card); border:1px solid var(--border); border-radius:12px; padding:18px; margin-bottom:16px; }}
  table {{ width:100%; border-collapse:collapse; font-size:0.86rem; }}
  th, td {{ border-bottom:1px solid var(--border); padding:8px 10px; text-align:left; }}
  th {{ color:var(--muted); font-weight:600; }}
  code {{ background:#0b1220; padding:2px 6px; border-radius:5px; font-size:0.78rem; color:#7dd3fc; }}
  .finding {{ padding:10px 12px; border-left:3px solid var(--accent); background:#0b1220; margin-bottom:8px; border-radius:6px; }}
  .notice {{ background:#451a03; border:1px solid #92400e; color:#fde68a; padding:12px 14px; border-radius:8px; font-size:0.85rem; }}
</style>
</head>
<body>
<header>
  <h1>{title}</h1>
  <div class="muted">{disease} · Package <code>{atlas_id}@{version}</code> · Generated {datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")} · Redistributable: <code>{redist}</code></div>
</header>

<div class="kpis">
  <div class="kpi"><div class="muted">Genes &amp; Nodes</div><div class="v">{stats.get("nodes", 0):,}</div></div>
  <div class="kpi"><div class="muted">Evidence Records</div><div class="v">{stats.get("evidence", 0):,}</div></div>
  <div class="kpi"><div class="muted">Claims</div><div class="v">{stats.get("claims", 0):,}</div></div>
  <div class="kpi"><div class="muted">Cohorts</div><div class="v">{len(cohorts)}</div></div>
  <div class="kpi"><div class="muted">Verified Findings</div><div class="v">{len(verified_findings)}</div></div>
</div>

<nav class="tabs">{tab_buttons}</nav>

<section id="tab-overview" class="tab-panel active">
  <div class="card">
    <h2 style="margin-top:0;">Deterministically Verified Findings</h2>
    <div class="notice" style="margin-bottom:12px;">
      Research prototype generated from public datasets via Atlas Factory. Every claim below passed deterministic citation, gene-linkage, numeric, and direction checks against <code>{atlas_id}@{version}</code>. No laboratory or clinical validation; scientific interpretation requires human specialist review.
    </div>
    {findings_html}
    {abst_html}
  </div>
</section>

<section id="tab-candidates" class="tab-panel">
  <div class="card">
    <h2 style="margin-top:0;">Meta-Analysis Volcano &amp; Top Ranked Candidates</h2>
    <div id="volcanoPlot" style="width:100%;height:360px;"></div>
    <div id="barPlot" style="width:100%;height:320px;margin-top:16px;"></div>
  </div>
  <div class="card">
    <h3 style="margin-top:0;">Top Candidates Table</h3>
    <input id="candFilter" placeholder="Filter gene symbol..." oninput="filterTable()" style="margin-bottom:10px;padding:7px 10px;border-radius:6px;border:1px solid #334155;background:#0b1220;color:#f8fafc;" />
    <table id="candTable">
      <thead><tr><th>#</th><th>Gene</th><th>Score</th><th>Meta log2FC</th><th>Meta padj</th><th>Sig cohorts</th><th>OT score</th><th>UniProt</th><th>Evidence ID</th></tr></thead>
      <tbody>{cand_rows}</tbody>
    </table>
  </div>
</section>

<section id="tab-cohorts" class="tab-panel">
  <div class="card">
    <h2 style="margin-top:0;">Human-Approved Cohorts</h2>
    <table>
      <thead><tr><th>GSE</th><th>Title</th><th>Cases vs Controls</th><th>Genes Tested</th><th>Sig (padj&lt;0.05)</th><th>Evidence ID</th></tr></thead>
      <tbody>{cohort_rows}</tbody>
    </table>
  </div>
</section>

<section id="tab-drugs" class="tab-panel">
  <div class="card">
    <h2 style="margin-top:0;">Open Targets Clinical Drug Precedence</h2>
    <table>
      <thead><tr><th>Gene</th><th>Drug</th><th>Max Clinical Stage</th><th>Evidence ID</th></tr></thead>
      <tbody>{drug_rows}</tbody>
    </table>
  </div>
</section>

<section id="tab-provenance" class="tab-panel">
  <div class="card">
    <h2 style="margin-top:0;">Provenance, Frozen Checksums &amp; Licence</h2>
    <p><strong>Licence:</strong> {lic}</p>
    <p><strong>Provenance:</strong> {html.escape(str(manifest.get("provenance") or ""))}</p>
    <h3>Frozen Input Checksums</h3>
    <table>
      <thead><tr><th>Input</th><th>Source</th><th>Bytes</th><th>SHA-256</th></tr></thead>
      <tbody>{inp_rows}</tbody>
    </table>
  </div>
</section>

<script>
const VOLCANO = {json.dumps(volcano_points)};
const TOP_CANDS = {json.dumps(top_candidates[:15])};

function showTab(id, btn) {{
  document.querySelectorAll('.tab-panel').forEach(s => s.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  const el = document.getElementById('tab-' + id);
  if (el) el.classList.add('active');
  if (btn) btn.classList.add('active');
  if (id === 'candidates') renderPlots();
}}

let PLOTTED = false;
function renderPlots() {{
  if (PLOTTED || !window.Plotly) return;
  PLOTTED = true;
  if (VOLCANO.length) {{
    Plotly.newPlot('volcanoPlot', [{{
      type: 'scattergl', mode: 'markers',
      x: VOLCANO.map(d => d.log2fc),
      y: VOLCANO.map(d => d.neg_log10_padj),
      text: VOLCANO.map(d => d.gene),
      marker: {{ size: 6, color: VOLCANO.map(d => d.sig ? '#06b6d4' : '#475569'), opacity: 0.8 }}
    }}], {{
      title: 'Meta-Analysis Volcano Plot',
      paper_bgcolor: '#0b1220', plot_bgcolor: '#0b1220', font: {{ color: '#f8fafc' }},
      xaxis: {{ title: 'Meta log2FC' }}, yaxis: {{ title: '-log10(padj)' }}, margin: {{ t: 40, l: 55, r: 20, b: 45 }}
    }}, {{ responsive: true }});
  }}
  if (TOP_CANDS.length) {{
    Plotly.newPlot('barPlot', [{{
      type: 'bar',
      x: TOP_CANDS.map(d => d.gene),
      y: TOP_CANDS.map(d => d.meta_log2fc),
      marker: {{ color: TOP_CANDS.map(d => d.meta_log2fc >= 0 ? '#10b981' : '#f43f5e') }}
    }}], {{
      title: 'Top 15 Ranked Candidates (Meta log2FC)',
      paper_bgcolor: '#0b1220', plot_bgcolor: '#0b1220', font: {{ color: '#f8fafc' }},
      yaxis: {{ title: 'Meta log2FC' }}, margin: {{ t: 40, l: 55, r: 20, b: 55 }}
    }}, {{ responsive: true }});
  }}
}}

function filterTable() {{
  const q = (document.getElementById('candFilter').value || '').toUpperCase();
  document.querySelectorAll('#candTable tbody tr').forEach(tr => {{
    tr.style.display = tr.textContent.toUpperCase().includes(q) ? '' : 'none';
  }});
}}
</script>
</body>
</html>
"""
    dest = Path(dest_html).resolve()
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(doc, encoding="utf-8")
    return dest
