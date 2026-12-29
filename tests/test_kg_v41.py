"""The graph v4.1 of the colitis atlas (audit of 2026-12-29, option B): only the predicate of the protein results without a change at the atlas BH threshold differs from v4."""
import json
import sqlite3

import pytest

from ucatlas.paths import GRAPH_DB, ROOT

R = json.loads((ROOT / "evals" / "block13" / "m71_kg_hashes_colitis.json").read_text(encoding="utf-8"))
V4 = "C1D9A27089219A02258DC467D4E2E5A017E0E0925BDD989B406D45B7B6F108E0"
V41 = "BA4C4AEE09F720E4D404FA5215345F7803B5A622640329F8497D85AB6742EF19"


def test_the_record_says_what_changed_and_what_did_not():
    assert R["v4"]["sha256"] == V4 and R["v4_1"]["sha256"] == V41 and V4 != V41
    assert (R["v4"]["protein_changed_in"], R["v4_1"]["protein_changed_in"]) == (6112, 3697)
    assert R["v4"]["protein_changed_in_not_significant"] == 2415 and R["v4_1"]["protein_changed_in_not_significant"] == 0
    assert (R["nodes_changed"], R["evidence_changed"], R["claims_total_changed"], R["claims_changed_to_measured_in"]) == (0, 0, 0, 2415)
    assert R["v4"]["evidence_by_type"] == R["v4_1"]["evidence_by_type"]
    a, b = R["v4"]["claims_by_predicate"], R["v4_1"]["claims_by_predicate"]
    assert {k for k in set(a) | set(b) if a.get(k) != b.get(k)} == {"protein_changed_in", "measured_in"}


@pytest.mark.skipif(not GRAPH_DB.exists(), reason="the knowledge graph is not in this checkout")
def test_the_graph_has_exactly_the_significant_protein_edges():
    con = sqlite3.connect(f"file:{GRAPH_DB.as_posix()}?mode=ro", uri=True)
    assert con.execute("select count(*) from claims where predicate = 'protein_changed_in'").fetchone()[0] == 3697
    assert con.execute("select count(*) from claims c join evidence e on e.id = c.evidence_id where c.predicate = 'protein_changed_in' and json_extract(e.props, '$.padj') >= 0.05").fetchone()[0] == 0
    assert con.execute("select count(*) from claims c join evidence e on e.id = c.evidence_id where e.type = 'proteomics_de' and c.predicate = 'measured_in'").fetchone()[0] == 2415

