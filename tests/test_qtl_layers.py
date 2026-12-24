"""B13-M64: colon splicing layers (the run itself is evals/block13/m64_qtl_colitis.json; here only the pieces that do not need the extract)."""
import pandas as pd

from ucatlas import graph, qtl_layers, qtl_mr


def test_layers_are_declared_in_the_config_and_are_splicing_layers():
    c = qtl_mr.cfg()
    for name in qtl_layers.LAYERS:
        spec = c["layers"][name]
        assert spec["kind"] == "tissue" and spec["z_from_p"] is True
        assert spec["select"][0]["study_type"] in ("sqtl", "tuqtl")


def test_a_layer_without_its_extract_is_reported_not_skipped(tmp_path, monkeypatch):
    c = qtl_mr.cfg()
    monkeypatch.setattr(qtl_mr, "RAW", tmp_path)                          # no extract anywhere
    assert qtl_mr.run_layer("colon_sqtl", c)["status"] == "extract_missing"


def test_load_writes_gut_evidence_for_the_splicing_layers(tmp_path, monkeypatch):
    t = pd.DataFrame({"gene": ["IL23R"], "exposure_kind": ["colon tissue sQTL"], "label": ["GTEx sigmoid colon"], "method": ["Wald ratio"], "n_instruments": [1], "beta": [-0.2],
                      "se": [0.05], "or_per_sd": [0.82], "p": [1e-4], "q": [0.01], "studyId": ["gtex-v10_sqtl_x"]})
    t.to_parquet(tmp_path / "qtl_colon_sqtl.parquet", index=False)
    monkeypatch.setattr(qtl_layers, "PROCESSED", tmp_path)
    store = graph.GraphStore(tmp_path / "t.sqlite")
    store.add_node("GENE:IL23R", "Gene", "IL23R")
    assert qtl_layers.load(store) == 1
    assert store.conn.execute("SELECT type FROM evidence").fetchone()[0] == "mendelian_randomization_gut"
