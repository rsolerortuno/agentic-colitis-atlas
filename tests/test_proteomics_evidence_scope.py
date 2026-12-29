from contextlib import nullcontext
from unittest.mock import Mock

import pandas as pd
from ucatlas import proteomics


def test_measurement_does_not_imply_change(monkeypatch):
    store = Mock()
    store.batch.return_value = nullcontext()
    store.resolve.return_value = {"id": "gene", "type": "Gene"}
    rows = pd.DataFrame(dict(gene=["A", "B"], padj=[.8, .049999], log2_ratio=[.2, .4],
                             p=[.3, .01], n_samples=[32, 32], significant_authors=[False, False],
                             meta_log2fc=[.9, 1.2], replicates=["", "yes"]))
    monkeypatch.setattr(pd, "read_parquet", lambda _: rows)
    assert proteomics.load(store) == 2
    assert [call.args[1] for call in store.add_claim.call_args_list] == ["measured_in", "protein_changed_in"]
    row = store.add_evidence.call_args.kwargs
    assert row["padj"] == .049999
    assert row["significant_by_authors"] is False
    assert row["significant_by_atlas_bh"] is True


def test_frozen_edges_are_checked_before_filtering(monkeypatch):
    from ucatlas.mcp_servers import kg
    store = Mock()
    store.get_evidence.return_value = [
        dict(evidence_id=k, type="proteomics_de", padj=q)
        for k, q in [("a", .01), ("b", .05), ("c", None)]
    ]
    monkeypatch.setattr(kg, "store", lambda: store)
    result = list(kg._protein_neighbors([dict(predicate="protein_changed_in", evidence_ids=["a", "b", "c"])]))
    assert {r["predicate"]: r["evidence_ids"] for r in result} == {
        "protein_changed_in": ["a"], "measured_in": ["b", "c"]}
