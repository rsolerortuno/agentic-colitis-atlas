"""M48: Unit tests for HGNC gene-family blinding (zero symbol leaks, seed-42 ID invariance, clean family attachment)."""
from __future__ import annotations

from pathlib import Path

from ucatlas.blinding import Blinder, audit_family_leaks, audit_known_leaks, build_blinding_map


def _write_mini_hgnc(path: Path) -> Path:
    rows = [
        "symbol\tprev_symbol\talias_symbol\tname\tgene_group",
        "CXCR2\tIL8RB\tCD182\tC-X-C motif chemokine receptor 2\tCD molecules|Interleukin receptors|C-X-C motif chemokine receptors",
        "CXCL8\tIL8\tNAP1\tC-X-C motif chemokine ligand 8\tChemokine ligands|Interleukins",
        "JAK2\t\tJTK10\tJanus kinase 2\tSH2 domain containing|FERM domain containing|Jak family tyrosine kinases",
        "SERPINB5\t\tPI5\tserpin family B member 5\tSerpin peptidase inhibitors",
        "MMP1\t\tCLG\tmatrix metallopeptidase 1\tReceptor ligands|M10 matrix metallopeptidases",
        "IL12B\t\tNKSF2\tinterleukin 12B\tImmunoglobulin like domain containing|Interleukins|Interleukin 12 type subunits",
        "CD274\t\tPDL1\tCD274 molecule\tCD molecules|Receptor ligands|B7 family",
        "DUOX2\t\tLNOX2\tdual oxidase 2\tFlavoproteins|Dual oxidase family",
        "CHI3L1\t\tYKL40\tchitinase 3 like 1\tChitinases",
        "AQP8\t\t\taquaporin 8\tAquaporins",
        "LCN2\t\tNGAL\tlipocalin 2\tLipocalins",
        "SELP\t\tCD62P\tselectin P\tCD molecules|Selectins",
        "FLT3\t\tCD135\tfms related receptor tyrosine kinase 3\tCD molecules|CSF1R, KIT, FLT3 receptor tyrosine kinase family",
        "AGK\t\tMULK\tacylglycerol kinase\tSPHK, AGK, CERK lipid kinase family",
        "JUN\t\tAP1\tJun proto-oncogene\tJun transcription factor family",
        "CSF1R\t\tFMS\tcolony stimulating factor 1 receptor\tCD molecules",
        "KIT\t\tSCFR\tKIT proto-oncogene\tCD molecules",
    ]
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


def test_gene_family_blinding_preserves_seed_ids_and_scrubs_symbol_leaks(tmp_path: Path):
    hg = _write_mini_hgnc(tmp_path / "hgnc.tsv")
    base = build_blinding_map(seed=42, hgnc_path=hg, include_gene_family=False)
    fam = build_blinding_map(seed=42, hgnc_path=hg, include_gene_family=True)

    assert base["gene_to_opaque"] == fam["gene_to_opaque"]
    assert base["n_gene_families"] == 0
    assert fam["n_gene_families"] > 0

    b_base = Blinder(base)
    b_fam = Blinder(fam)

    # Base blinder remains strictly invariant (never attaches gene_family)
    plain = b_base.blind_obj({"gene": "CXCR2", "log2fc": 2.84})
    assert "gene_family" not in plain

    # Family blinder attaches clean HGNC family label without leaking symbol
    annotated = b_fam.blind_obj({"gene": "CXCR2", "log2fc": 2.84})
    assert annotated["gene"] == fam["gene_to_opaque"]["CXCR2"]
    assert "C-X-C motif chemokine receptors" in annotated["gene_family"]
    assert "CXCR2" not in annotated["gene_family"]

    # Self-symbol / exact member-symbol groups are scrubbed cleanly
    flt3_out = b_fam.blind_obj({"gene": "FLT3"})
    assert flt3_out["gene_family"] == "CD molecules"
    assert "FLT3" not in flt3_out["gene_family"] and "CSF1R" not in flt3_out["gene_family"]

    agk_out = b_fam.blind_obj({"gene": "AGK"})
    assert "gene_family" not in agk_out

    jun_out = b_fam.blind_obj({"gene": "JUN"})
    assert "gene_family" not in jun_out

    assert audit_known_leaks(b_fam)["passed"] is True
    fam_audit = audit_family_leaks(b_fam)
    assert fam_audit["passed"] is True
    assert fam_audit["leaks_found"] == 0
    assert fam_audit["genes_annotated_with_family"] >= 10
