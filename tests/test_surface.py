"""B13-M63: curated surfaceome and normal-proteome layers (synthetic tables; no raw files)."""
import numpy as np
import pandas as pd
import pytest

from ucatlas import surface

TABLE = pd.DataFrame({"surfy_label": ["surface", "nonsurface", None, "surface"], "cspa_category": ["1 - high confidence", None, None, "3 - putative"]},
                     index=pd.Index(["P1", "P2", "P3", "P4"], name="accession"))


def test_surface_call_order():
    assert surface.surface_call(None, "P1", TABLE)[0] == "surface"            # CSPA category 1
    assert surface.surface_call(None, "P2", TABLE)[0] == "internal"           # SURFY nonsurface, nothing more specific known
    assert surface.surface_call(None, "P3", TABLE)[0] == "unknown"
    assert surface.surface_call(None, "P4", TABLE)[0] == "surface"            # CSPA 3 does not decide; SURFY does
    assert surface.surface_call(None, "ZZZ", TABLE)[0] == "unknown"           # accession absent from both resources
    # a specific UniProt location beats the in-silico prediction, as in ccRCC
    assert surface.surface_call(["Mitochondrion"], "P1", pd.DataFrame({"surfy_label": ["surface"], "cspa_category": [None]}, index=["P1"]))[0] == "internal"


def test_surface_genes_keeps_the_best_call_per_gene():
    hgnc = pd.DataFrame({"symbol": ["GENEA", "GENEB"], "ensembl_gene_id": ["E1", "E2"], "uniprot_ids": ["P2|P1", "P3"]})
    out = surface.surface_genes(TABLE.reset_index(), hgnc).set_index("gene")
    assert out.loc["GENEA", "surface_call"] == "surface"                       # P1 (surface) beats P2 (internal)
    assert out.loc["GENEB", "surface_call"] == "unknown"


def test_gtex_cells_with_a_single_replicate_are_not_numbers():
    assert np.isnan(surface._num("0.02;NA_one_rep_in_raw")) and np.isnan(surface._num("NA")) and surface._num("3.5") == 3.5
    am = surface._argmax(pd.DataFrame({"Liver": [1.0, np.nan], "Lung": [2.0, np.nan]}))
    assert am.iloc[0] == "Lung" and pd.isna(am.iloc[1])


def test_controls_need_both_surface_and_approved_drug():
    genes = pd.DataFrame({"gene": ["ITGA4", "ITGB7"], "surface_call": ["surface", "internal"]})
    drugs = pd.DataFrame({"gene": ["ITGA4", "ITGB7"], "uc_stage": ["APPROVAL", "APPROVAL"], "uc_drugs": ["[Vedolizumab]"] * 2})
    prot = pd.DataFrame({"gene": ["ALB", "APOA1", "TNNT2", "MYH7"], "vital_protein_ts_max": [9.0, 8.0, 7.0, 1.0],
                         "vital_protein_ts_tissue": ["Liver", "Liver", "Heart Ventricle", "Heart Ventricle"],
                         "vital_protein_enriched": [True, True, True, False]})
    cfg = {"controls": {"surface_and_approved_drug": ["ITGA4", "ITGB7"], "tissue_enriched": ["ALB", "APOA1", "TNNT2", "MYH7"], "tissue_enriched_min": 3}}
    res = surface.evaluate_controls(genes, drugs, prot, cfg)
    assert res["1_surface_and_approved_drug_ITGA4_ITGB7"]["met"] is False        # ITGB7 is not called surface here
    assert res["2_gtex_layer_measures_what_it_claims"]["met"] is True and res["all_met"] is False
    genes.loc[1, "surface_call"] = "surface"
    assert surface.evaluate_controls(genes, drugs, prot, cfg)["all_met"] is True


def test_load_writes_surface_and_normal_proteome_records(tmp_path, monkeypatch):
    from ucatlas import graph
    pd.DataFrame({"gene": ["ITGA4", "ACTB", "NOINFO"], "accession": ["P13612", "P60709", "Q00000"], "surface_call": ["surface", "internal", "unknown"], "evidence": ["CSPA", "SURFY", "none"],
                  "surfy_label": ["surface", "nonsurface", None], "cspa_category": ["1 - high confidence", None, None]}).to_parquet(tmp_path / "surface_genes.parquet", index=False)
    pd.DataFrame({"gene": ["ITGA4"], "vital_protein_detected": [9], "vital_protein_ts_max": [1.2], "vital_protein_ts_tissue": ["Spleen"], "vital_protein_enriched": [False]}).to_parquet(
        tmp_path / "normal_proteome.parquet", index=False)
    monkeypatch.setattr(surface, "PROCESSED", tmp_path)
    store = graph.GraphStore(tmp_path / "t.sqlite")
    for g in ("ITGA4", "ACTB", "NOINFO"):
        store.add_node(f"GENE:{g}", "Gene", g)
    assert surface.load(store) == 3                                   # two surface records (unknown is not written) and one proteome record
    types = {r[0] for r in store.conn.execute("SELECT DISTINCT type FROM evidence")}
    assert types == {"surface_annotation", "normal_tissue_proteome"}
