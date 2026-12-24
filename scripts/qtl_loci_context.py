"""B13-M64 post-hoc: genomic windows behind the significant and colocalising genes of the new colitis layers (not pre-registered; see src/ucatlas/qtl_loci.py).
  uv run python scripts/qtl_loci_context.py
"""
import json
from datetime import date

import pandas as pd

from ucatlas import qtl_loci
from ucatlas.paths import PROCESSED, ROOT

LAYERS = ("colon_sqtl", "colon_tuqtl")


def main() -> dict:
    out = {"milestone": "B13-M64", "kind": "post-hoc, not pre-registered", "date": date.today().isoformat(), "window_bp": qtl_loci.WINDOW_BP, "build": "GRCh38 (Open Targets variant ids)",
           "reading": "the number of genes overstates the number of independent findings: genes of one locus share their variants, and a colocalising gene is not proof of the causal gene of its locus",
           "layers": {n: qtl_loci.layer_context(pd.read_parquet(PROCESSED / f"qtl_{n}.parquet")) for n in LAYERS}}
    (ROOT / "evals" / "block13" / "m64_loci_context_colitis.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out


if __name__ == "__main__":
    r = main()
    for n, c in r["layers"].items():
        print(n, {k: v for k, v in c.items() if not k.endswith("largest_windows")})
        for w in c["colocalising_largest_windows"]:
            print("    ", w)
