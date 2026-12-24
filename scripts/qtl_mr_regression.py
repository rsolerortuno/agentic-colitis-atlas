"""B13-M64: the common MR engine (ucatlas.qtl_mr) must reproduce the v3 estimates of mr.py (plasma) and mr_colon.py (gut eQTL).

Read-only on every v3 table. Writes evals/block13/m64_qtl_regression_colitis.json.
  uv run python scripts/qtl_mr_regression.py
"""
import hashlib
import json
from datetime import date

import numpy as np
import pandas as pd

from ucatlas import qtl_mr
from ucatlas.paths import PROCESSED, ROOT

KEYS = ["gene", "studyId", "n_instruments", "method", "beta", "se", "p", "q"]


def compare(name: str, new: pd.DataFrame, old: pd.DataFrame) -> dict:
    a = new[KEYS].set_index("gene").sort_index()
    b = old[KEYS].set_index("gene").sort_index()
    both = a.index.intersection(b.index)
    num = ["beta", "se", "p", "q"]
    diff = {c: float(np.nanmax(np.abs(a.loc[both, c].to_numpy(float) - b.loc[both, c].to_numpy(float)))) if len(both) else None for c in num}
    return {"layer": name, "genes_engine": int(len(a)), "genes_v3": int(len(b)), "genes_in_both": int(len(both)),
            "same_gene_set": bool(set(a.index) == set(b.index)),
            "same_study": float((a.loc[both, "studyId"] == b.loc[both, "studyId"]).mean()) if len(both) else None,
            "same_n_instruments": float((a.loc[both, "n_instruments"] == b.loc[both, "n_instruments"]).mean()) if len(both) else None,
            "same_method": float((a.loc[both, "method"] == b.loc[both, "method"]).mean()) if len(both) else None,
            "max_abs_difference": diff, "exact": bool(all(v is not None and v < 1e-9 for v in diff.values()) and set(a.index) == set(b.index))}


def main() -> dict:
    c = qtl_mr.cfg()
    out = {"milestone": "B13-M64", "date": date.today().isoformat(), "atlas": "colitis",
           "engine_sha256": hashlib.sha256((ROOT / "src" / "ucatlas" / "qtl_mr.py").read_bytes().replace(b"\r\n", b"\n")).hexdigest(), "layers": []}
    v3_plasma = pd.read_parquet(PROCESSED / "mr_pqtl.parquet")
    v3_colon = pd.read_parquet(PROCESSED / "mr_colon.parquet")
    for layer, old in (("plasma", v3_plasma), ("colon_tissue", v3_colon[v3_colon["layer"] == "colon_tissue"]),
                       ("gut_cell", v3_colon[v3_colon["layer"] == "gut_cell"])):
        r = qtl_mr.run_layer(layer, c, with_coloc=False)
        res = compare(layer, r["genes"], old)
        res.update({"credible_sets": r["credible_sets"], "studies_selected": r["studies_selected"]})
        out["layers"].append(res)
        print(layer, {k: res[k] for k in ("genes_engine", "genes_v3", "same_gene_set", "exact", "max_abs_difference")}, flush=True)
    out["all_exact"] = all(x["exact"] for x in out["layers"])
    p = ROOT / "evals" / "block13" / "m64_qtl_regression_colitis.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    main()
