"""A run reads the snapshot of the PubMed quote registry that it kept, so that a later run re-registering an entry does not change the records of the earlier ones."""
import json

from ucatlas import pubmed_quotes as P


def test_a_run_reads_the_snapshot_of_the_registry_it_kept(tmp_path):
    snap = tmp_path / "pubmed_quotes_at_run.json"
    snap.write_text(json.dumps({"entries": [{"key": "k1", "run": "later"}]}), encoding="utf-8")
    assert [e["key"] for e in P.entries(snap)] == ["k1"] and P.entries(tmp_path / "missing.json") == []
    assert P.entries() == P.entries(P.DATA)
