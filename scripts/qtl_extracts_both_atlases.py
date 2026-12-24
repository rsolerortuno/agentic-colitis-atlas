"""B13-M64/M65: build the credible-set extracts of every new QTL layer of BOTH atlases in one pass over Open Targets 26.09.

The colitis and ccRCC layers need different studies of the same 200-part, 2.85 GB `credible_set` dataset, so the parts are streamed once with the
union of the studies and each atlas receives its own extract. The engine (ucatlas.qtl_mr.download_extracts) caches every filtered part, so a network
failure is resumed, not restarted. Approved by the author for this purpose only (the download size and source were stated before approval).
  uv run python scripts/qtl_extracts_both_atlases.py
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

import yaml

from ucatlas import qtl_mr
from ucatlas.paths import RAW, ROOT

# the ccRCC repository: the sibling folder `ccrcc-graphrag` unless CCRCC_REPO names another checkout
CCRCC = Path(os.environ.get("CCRCC_REPO", ROOT.parent / "ccrcc-graphrag"))
COLITIS_LAYERS = ["colon_sqtl", "colon_tuqtl"]
CCRCC_LAYERS = ["kidney_tissue_eqtl", "kidney_tissue_sqtl", "kidney_tissue_tuqtl", "immune_cell"]


def merged_config() -> tuple[dict, dict, dict]:
    """(colitis config, ccRCC config, merged config with the new layers of both atlases)."""
    c = qtl_mr.cfg()
    cc = yaml.safe_load((CCRCC / "config.yaml").read_text(encoding="utf-8"))["qtl_mr"]
    merged = {**c, "layers": {**{n: c["layers"][n] for n in COLITIS_LAYERS}, **{n: cc["layers"][n] for n in CCRCC_LAYERS}}}
    assert merged["open_targets"] == cc["open_targets"] and merged["p_instrument"] == cc["p_instrument"]
    return c, cc, merged


def main() -> None:
    c, cc, merged = merged_config()
    print("studies per layer:", {n: int(len(qtl_mr.select_studies(s["select"]))) for n, s in merged["layers"].items()}, flush=True)
    res = None
    for attempt in range(1, 13):
        try:
            res = qtl_mr.download_extracts(layers=list(merged["layers"]), workers=3, c=merged)
            break
        except Exception as e:                                  # network hiccup: the filtered parts are cached, so retry resumes
            print(f"attempt {attempt} failed: {type(e).__name__}: {str(e)[:160]}", flush=True)
            time.sleep(min(30 * attempt, 180))
    if res is None:
        sys.exit("download did not complete")
    print("download result:", res, flush=True)
    # hand the ccRCC extracts to the ccRCC repository and take their entries out of the colitis manifest
    mpath = RAW / "manifest.json"
    m = json.loads(mpath.read_text(encoding="utf-8"))
    cm = json.loads((CCRCC / "data" / "raw" / "manifest.json").read_text(encoding="utf-8"))
    for rel in sorted({cc["layers"][n]["extract"] for n in CCRCC_LAYERS}):
        src, dst = RAW / rel, CCRCC / "data" / "raw" / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(src), str(dst))
        cm[rel] = m.pop(rel)
        print("moved to ccRCC:", rel, dst.stat().st_size, "bytes", flush=True)
    mpath.write_text(json.dumps(m, indent=1, sort_keys=True), encoding="utf-8")
    (CCRCC / "data" / "raw" / "manifest.json").write_text(json.dumps(cm, indent=1, sort_keys=True), encoding="utf-8")


if __name__ == "__main__":
    main()
