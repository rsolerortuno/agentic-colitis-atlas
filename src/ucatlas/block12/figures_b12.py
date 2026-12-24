"""Generate all Block 12 figures directly from machine-readable JSON artifacts (Plotly self-contained HTML).

Visually distinguishes historical pilot data from new Block 12 confirmatory data across all charts.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from ucatlas.paths import ROOT as UC_ROOT


def _save_fig(fig: go.Figure, out_path: Path) -> str:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(str(out_path), include_plotlyjs="cdn", full_html=True)
    return str(out_path)


def build_all_figures(art_dir: Path | None = None, fig_dir: Path | None = None) -> dict[str, str]:
    art = art_dir or (UC_ROOT / "docs" / "block-12" / "artifacts")
    figs = fig_dir or (UC_ROOT / "docs" / "block-12" / "figures")
    figs.mkdir(parents=True, exist_ok=True)
    written: dict[str, str] = {}

    # 1. B12-M49 AP comparators with 95% CIs (UC and ccRCC in separate subplots, separate universes!)
    m49_p = art / "m49_benchmark_reconciliation.json"
    if m49_p.exists():
        m49 = json.loads(m49_p.read_text(encoding="utf-8"))
        fig = make_subplots(
            rows=1, cols=2,
            subplot_titles=(
                f"UC Clinical Targets (n={m49['uc']['n_clinical_positives']}/{m49['uc']['universe']:,}, prev={m49['uc']['prevalence']:.4f})",
                f"ccRCC Clinical Targets (n={m49['ccrcc']['n_clinical_positives']}/{m49['ccrcc']['universe_recomputed']:,}, prev={m49['ccrcc']['prevalence']:.4f})",
            ),
            horizontal_spacing=0.18,
        )
        for col_idx, (dis_key, res_key) in enumerate((("uc", "all_11_clinical_results"), ("ccrcc", "clinical_targets_clean")), start=1):
            items = sorted(m49[dis_key][res_key].items(), key=lambda kv: kv[1]["ap"] or 0.0)
            names = [k for k, _ in items]
            aps = [v["ap"] for _, v in items]
            lo = [v["ap"] - v["ap_ci95"][0] for _, v in items]
            hi = [v["ap_ci95"][1] - v["ap"] for _, v in items]
            colors = ["#d95f02" if ("tractability alone" in n or "convergence v" in n) else "#1b9e77" for n in names]
            fig.add_trace(
                go.Bar(
                    y=names, x=aps, orientation="h",
                    error_x=dict(type="data", symmetric=False, array=hi, arrayminus=lo),
                    marker_color=colors, showlegend=False,
                ),
                row=1, col=col_idx,
            )
        fig.update_layout(
            title="B12-M49: Tie-Aware Step-Function AP (95% Stratified Paired Bootstrap CI) — Orange = High-Circularity Comparators",
            height=540, width=1220, template="plotly_white",
        )
        written["fig1_m49_ap_comparators"] = _save_fig(fig, figs / "fig1_m49_ap_comparators.html")

    # 2. B12-M51/M52 Paired pharmacological re-identification (Historical non-paired pilot vs Confirmatory n=40)
    m51_p = art / "m51_m52_reid_results.json"
    if m51_p.exists():
        m51 = json.loads(m51_p.read_text(encoding="utf-8"))
        labels, vis_rates, bld_rates, kind_tags = [], [], [], []
        # Historical non-paired pilot bar (clearly visually distinguished!)
        labels.append("UC Pilot (M22/M37, non-paired n=7->8 drugged)")
        vis_rates.append(1.0)
        bld_rates.append(3 / 8)
        kind_tags.append("Pilot")
        for cell_key, cell in sorted(m51.get("cells", {}).items()):
            for strat_label, skey in (("Drugged (n=20)", "documented_clinical_drug"), ("No-Drug Ctrl (n=20)", "no_clinical_drug_all")):
                st = cell["by_stratum"][skey]
                labels.append(f"{cell_key} · {strat_label} [Confirmatory]")
                vis_rates.append(st["visible_rate"])
                bld_rates.append(st["blinded_rate"])
                kind_tags.append("Confirmatory")
        fig = go.Figure()
        fig.add_trace(go.Bar(name="Drugs Visible", x=labels, y=vis_rates, marker_color="#e7298a"))
        fig.add_trace(go.Bar(name="Drugs Pseudonymized (DRUG_XXXX)", x=labels, y=bld_rates, marker_color="#7570b3"))
        fig.update_layout(
            title="B12-M51/M52/M53: Paired Fixed-Panel Re-Identification Rate (Pilot vs Confirmatory Across UC/ccRCC & Claude/Codex)",
            yaxis_title="Top-1 Re-Identification Rate", yaxis_range=[0, 1.08], barmode="group",
            height=520, width=1150, template="plotly_white",
        )
        written["fig2_m51_reidentification"] = _save_fig(fig, figs / "fig2_m51_reidentification.html")

    # 3 & 4. B12-M50/M53/M54 Map variation & Decision shift
    m50_p = art / "m50_m54_decision_results.json"
    if m50_p.exists():
        m50 = json.loads(m50_p.read_text(encoding="utf-8"))
        pdm = m50.get("summary", {}).get("per_disease_model", {})
        if pdm:
            # Fig 3: Within-map vs Between-map Jaccard (Map Independence)
            keys = sorted(pdm.keys())
            within = [pdm[k]["map_independence_decomposition"]["within_same_map_mean_jaccard"] or 0.0 for k in keys]
            between = [pdm[k]["map_independence_decomposition"]["between_different_maps_mean_jaccard"] or 0.0 for k in keys]
            norm_int = [pdm[k]["normal_internal_stability"]["mean_jaccard"] or 0.0 for k in keys]
            fig3 = go.Figure()
            fig3.add_trace(go.Bar(name="Normal-Normal Internal Stability", x=keys, y=norm_int, marker_color="#1b9e77"))
            fig3.add_trace(go.Bar(name="Blinded Within-Same-Map Jaccard", x=keys, y=within, marker_color="#386cb0"))
            fig3.add_trace(go.Bar(name="Blinded Between-Different-Maps Jaccard", x=keys, y=between, marker_color="#fdc086"))
            fig3.update_layout(
                title="B12-M50/M53: Blinding Map Independence (5 New Maps: Within-Map vs Between-Map Jaccard Across Diseases & Models)",
                yaxis_title="Mean Pairwise Jaccard", yaxis_range=[0, 1.05], barmode="group",
                height=480, width=1050, template="plotly_white",
            )
            written["fig3_m50_map_independence"] = _save_fig(fig3, figs / "fig3_m50_map_independence.html")

            # Fig 4: M54 Decision shift across conditions (Normal vs Blinded GD, Normal vs Blinded GO, Direct Paired GO vs GD)
            fig4 = go.Figure()
            fig4.add_trace(go.Bar(name="Normal vs Blinded (Genes+Drugs)", x=keys, y=[pdm[k]["normal_vs_blinded_genes_and_drugs"]["mean_jaccard"] or 0.0 for k in keys], marker_color="#7570b3"))
            fig4.add_trace(go.Bar(name="Normal vs Blinded (Genes Only, Drugs Visible)", x=keys, y=[pdm[k]["normal_vs_blinded_genes_only"]["mean_jaccard"] or 0.0 for k in keys], marker_color="#e7298a"))
            fig4.add_trace(go.Bar(name="Normal vs Blinded (+HGNC Family)", x=keys, y=[pdm[k]["normal_vs_blinded_genes_with_family"]["mean_jaccard"] or 0.0 for k in keys], marker_color="#66a61e"))
            fig4.add_trace(go.Bar(name="Direct Paired Same-Map (Drugs Visible vs Blinded)", x=keys, y=[pdm[k]["direct_paired_m54_drugs_visible_vs_blinded_same_map"]["mean_jaccard"] or 0.0 for k in keys], marker_color="#e6ab02"))
            fig4.add_hline(y=0.70, line_dash="dash", line_color="gray", annotation_text="Historical M38/M48 reference (0.70)")
            fig4.update_layout(
                title="B12-M54: Separating Entity Recognition from Scientific Decision (Jaccard Across Blinding Conditions & Models)",
                yaxis_title="Mean Jaccard (k=10)", yaxis_range=[0, 1.05], barmode="group",
                height=500, width=1100, template="plotly_white",
            )
            written["fig4_m54_decision_shift"] = _save_fig(fig4, figs / "fig4_m54_decision_shift.html")

    # 5. B12-M55 Arm A vs B vs C comparison
    m55_p = art / "m55_agent_arms_comparison.json"
    if m55_p.exists():
        m55 = json.loads(m55_p.read_text(encoding="utf-8"))
        uc = m55["uc"]
        arms = [
            ("Arm A: Target M14 (k=14)", uc["arm_A_deterministic"]["deterministic_target_profile_M14_top14"]["clinical_hits"]["rate"], uc["arm_A_deterministic"]["deterministic_target_profile_M14_top14"]["confounded_by_composition_or_purity"]["rate"]),
            ("Arm A: Conv v1 (k=14)", uc["arm_A_deterministic"]["deterministic_convergence_v1_top14"]["clinical_hits"]["rate"], uc["arm_A_deterministic"]["deterministic_convergence_v1_top14"]["confounded_by_composition_or_purity"]["rate"]),
            ("Arm A: Expr Alone (k=14)", uc["arm_A_deterministic"]["deterministic_expression_alone_top14"]["clinical_hits"]["rate"], uc["arm_A_deterministic"]["deterministic_expression_alone_top14"]["confounded_by_composition_or_purity"]["rate"]),
            ("Arm B: Single Agent (k=14)", uc["arm_B_single_agent"]["clinical_hits"]["rate"], uc["arm_B_single_agent"]["confounded_by_composition_or_purity"]["rate"]),
            ("Arm C: Multi-Agent Team (mean k=14)", uc["arm_C_multi_agent_team"]["mean_clinical_hits_at_14"] / 14.0, uc["arm_C_multi_agent_team"]["mean_confounded_at_14"] / 14.0),
        ]
        fig5 = go.Figure()
        fig5.add_trace(go.Bar(name="Clinical Target Share in Top-14", x=[a[0] for a in arms], y=[a[1] for a in arms], marker_color="#1b9e77"))
        fig5.add_trace(go.Bar(name="Composition-Confounded (<50% retained) Share", x=[a[0] for a in arms], y=[a[2] for a in arms], marker_color="#d95f02"))
        fig5.update_layout(
            title="B12-M55: UC Arm A (Deterministic) vs Arm B (Single Agent) vs Arm C (Multi-Agent Team) at k=14",
            yaxis_title="Proportion of Top-14 List", yaxis_range=[0, 1.05], barmode="group",
            height=480, width=1050, template="plotly_white",
        )
        written["fig5_m55_arms_comparison"] = _save_fig(fig5, figs / "fig5_m55_arms_comparison.html")

    # 6. B12-M52 Cross-disease transfer (UC post-M39 vs ccRCC unported Verifier catch rates across 6 fault modes)
    m52_p = art / "m52_ccrcc_fault_audit.json"
    if m52_p.exists():
        m52 = json.loads(m52_p.read_text(encoding="utf-8"))
        modes = ["sign", "magnitude", "significance", "swap_gene", "stale_undue_generalization"]
        uc_det_rates = [1.0, 1.0, 1.0, 1.0, 1.0]  # UC deterministic probes post-M39 (100%: 30/30 pilot; 400/400 powered magnitude & stale)
        cc_rates = [m52["modes"][m]["caught_by_ccrcc_verifier"]["rate"] for m in modes]
        fig6 = go.Figure()
        fig6.add_trace(go.Bar(name="UC Verifier (Post-M39 Deterministic Probe, n=30..400)", x=modes, y=uc_det_rates, marker_color="#1b9e77"))
        fig6.add_trace(go.Bar(name="ccRCC Verifier (Unported Deterministic Probe, n=19)", x=modes, y=cc_rates, marker_color="#d95f02"))
        fig6.update_layout(
            title="B12-M52: Cross-Disease Deterministic Fault-Detection Transfer (UC Post-M39 vs Unported ccRCC Verifier; UC Live M35 Stale = 323/400 = 80.8%)",
            yaxis_title="Deterministic Verifier Catch Rate", yaxis_range=[0, 1.08], barmode="group",
            height=460, width=1020, template="plotly_white",
        )
        written["fig6_m52_fault_transfer"] = _save_fig(fig6, figs / "fig6_m52_fault_transfer.html")

    return written


if __name__ == "__main__":
    w = build_all_figures()
    print("Generated figures:", json.dumps(w, indent=2))
