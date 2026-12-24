"""B13-M64/M65: use Open Targets credible_set parts downloaded by hand (from a browser) instead of by the script.

Put the files, with their original names (part-00150-....zstd.parquet), in data/raw/extra/_manual_parts/ and run this script. Each file is checked to be a complete
parquet file (a truncated download is refused, never used), filtered with the same function and the same study set as scripts/qtl_extracts_both_atlases.py, and stored
in the resumable cache that script reads. Then run scripts/qtl_extracts_both_atlases.py again: it downloads only what is still missing and builds the extracts.
  uv run python scripts/qtl_filter_local_parts.py [--folder PATH]
"""
import argparse
import importlib.util
from pathlib import Path

import pyarrow.parquet as pq

from ucatlas import qtl_mr
from ucatlas.paths import RAW


def main(folder: Path, cache: Path | None = None, ids: set[str] | None = None, p_instrument: float | None = None) -> dict:
    if ids is None:
        spec = importlib.util.spec_from_file_location("both", Path(__file__).with_name("qtl_extracts_both_atlases.py"))
        both = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(both)
        _, _, merged = both.merged_config()
        ids = set().union(*[set(qtl_mr.select_studies(s["select"])["studyId"]) for s in merged["layers"].values()])
        p_instrument = merged["p_instrument"]
    cache = cache or RAW / "extra" / "_qtl_mr_parts"
    cache.mkdir(parents=True, exist_ok=True)
    used = refused = already = 0
    for f in sorted(folder.glob("part-*.parquet")):
        dest = cache / f.name
        if dest.exists():
            already += 1
            continue
        try:
            pq.ParquetFile(f).metadata                       # a truncated download has no footer and raises here
            t = qtl_mr.filter_part_bytes(f.read_bytes(), ids, p_instrument)
        except Exception as e:                               # never use a file that cannot be read completely
            print(f"NOT USED (incomplete or corrupt, download it again): {f.name} [{type(e).__name__}]")
            refused += 1
            continue
        t.to_parquet(dest, index=False)
        used += 1
    res = {"used": used, "already_in_cache": already, "refused": refused, "cache_parts": len(list(cache.glob('part-*.parquet')))}
    print(res)
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", type=Path, default=RAW / "extra" / "_manual_parts")
    main(ap.parse_args().folder)
