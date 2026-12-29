"""Graph v4.1 of the colitis atlas: the protein_changed_in edges are the ones whose protein change passes the atlas BH threshold (padj < 0.05), as the corrected `proteomics.load` writes them.

The v4 graph labelled all 6,112 protein results of Schniers 2019 as `protein_changed_in`, 2,415 of them without a change at the atlas BH threshold. The audit of 2026-12-29 corrected the producer
(`ucatlas.proteomics.load`: `significant_by_atlas_bh = padj < 0.05`, predicate `protein_changed_in` or `measured_in`). This script applies that rule to the pinned v4 graph, offline and with no download:
it changes the predicate of the 2,415 edges to `measured_in` and nothing else (no node, no evidence record, no other edge; evidence ids and fingerprints stay, so the runs that cite them still verify).

Every run starts from the saved v4 copy (data/graph/kg_v4_raw_6112.sqlite, made the first time after checking its sha256 against the pinned one), so the result does not depend on how many times
this script ran. The graph files are not tracked by git; the hashes are recorded in evals/block13/m71_kg_hashes_colitis.json.
  uv run python scripts/rebuild_graph_v41.py
"""
import hashlib
import json
import shutil
import sqlite3

import pandas as pd

from ucatlas.graph import evidence_id
from ucatlas.paths import PROCESSED, ROOT

V4_SHA = "C1D9A27089219A02258DC467D4E2E5A017E0E0925BDD989B406D45B7B6F108E0"
DB, RAW = ROOT / "data" / "graph" / "kg.sqlite", ROOT / "data" / "graph" / "kg_v4_raw_6112.sqlite"
ATLAS_BH = 0.05


def sha(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def counts(p) -> dict:
    con = sqlite3.connect(f"file:{p.as_posix()}?mode=ro", uri=True)
    out = {"nodes": con.execute("select count(*) from nodes").fetchone()[0], "claims": con.execute("select count(*) from claims").fetchone()[0],
           "evidence": con.execute("select count(*) from evidence").fetchone()[0],
           "evidence_by_type": dict(con.execute("select type, count(*) from evidence group by type")),
           "claims_by_predicate": dict(con.execute("select predicate, count(*) from claims group by predicate")),
           "protein_changed_in": con.execute("select count(*) from claims where predicate = 'protein_changed_in'").fetchone()[0],
           "protein_changed_in_not_significant": con.execute(
               "select count(*) from claims c join evidence e on e.id = c.evidence_id where c.predicate = 'protein_changed_in' and e.type = 'proteomics_de' "
               "and (json_extract(e.props, '$.padj') >= ?)", (ATLAS_BH,)).fetchone()[0]}
    con.close()
    return out


def main() -> dict:
    if not RAW.exists():
        if sha(DB) != V4_SHA:
            raise SystemExit("data/graph/kg.sqlite is not the v4 graph and there is no saved copy: refusing to continue")
        shutil.copy2(DB, RAW)
    if sha(RAW) != V4_SHA:
        raise SystemExit("the saved v4 copy does not match the pinned sha256")
    shutil.copy2(RAW, DB)
    before = counts(DB)
    d = pd.read_parquet(PROCESSED / "proteomics.parquet")
    d = d[d.padj.notna()]
    not_significant = sorted(evidence_id("proteomics_de", g) for g in d[~(d.padj < ATLAS_BH)].gene)
    con = sqlite3.connect(DB)
    with con:
        n = con.executemany("update claims set predicate = 'measured_in' where evidence_id = ? and predicate = 'protein_changed_in'", [(e,) for e in not_significant]).rowcount
    con.close()
    after = counts(DB)
    out = {"milestone": "audit 2026-12-29, option B", "atlas": "colitis", "rule": f"protein_changed_in only when padj < {ATLAS_BH} (atlas BH); the others are measured_in",
           "v4": {"sha256": V4_SHA, "bytes": RAW.stat().st_size, "kept_as": "data/graph/kg_v4_raw_6112.sqlite (untracked)", **before},
           "v4_1": {"sha256": sha(DB), "bytes": DB.stat().st_size, **after}, "claims_changed_to_measured_in": n,
           "nodes_changed": after["nodes"] - before["nodes"], "evidence_changed": after["evidence"] - before["evidence"], "claims_total_changed": after["claims"] - before["claims"]}
    (ROOT / "evals" / "block13" / "m71_kg_hashes_colitis.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8", newline="\n")
    return out


if __name__ == "__main__":
    r = main()
    print(json.dumps({k: r[k] for k in ("claims_changed_to_measured_in", "nodes_changed", "evidence_changed", "claims_total_changed")}), r["v4"]["protein_changed_in"], "->", r["v4_1"]["protein_changed_in"], r["v4_1"]["sha256"])
