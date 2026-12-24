"""B13-M64/M65: a hand-downloaded part is used only if it is complete; a truncated one is refused (synthetic parquet)."""
import importlib.util
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

SPEC = importlib.util.spec_from_file_location("filter_local", Path(__file__).resolve().parents[1] / "scripts" / "qtl_filter_local_parts.py")
mod = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mod)


def _part(path: Path, study: str):
    locus = [[{"variantId": "1_5_A_C", "posteriorProbability": 0.9, "beta": 0.2, "is95CredibleSet": True}]]
    pq.write_table(pa.table({"studyLocusId": ["x"], "studyId": [study], "variantId": ["1_5_A_C"], "chromosome": ["1"], "position": [5], "beta": [0.2], "zScore": [6.0],
                             "pValueMantissa": [1.0], "pValueExponent": [-9], "isTransQtl": [False], "locus": locus}), path)


def test_complete_part_is_filtered_into_the_cache_and_a_truncated_one_is_refused(tmp_path):
    folder, cache = tmp_path / "manual", tmp_path / "cache"
    folder.mkdir()
    _part(folder / "part-00001-aaa.zstd.parquet", "wanted")
    good = (folder / "part-00001-aaa.zstd.parquet").read_bytes()
    (folder / "part-00002-bbb.zstd.parquet").write_bytes(good[: len(good) // 2])        # interrupted download
    res = mod.main(folder, cache=cache, ids={"wanted"}, p_instrument=5e-8)
    assert res["used"] == 1 and res["refused"] == 1
    assert (cache / "part-00001-aaa.zstd.parquet").exists() and not (cache / "part-00002-bbb.zstd.parquet").exists()
    again = mod.main(folder, cache=cache, ids={"wanted"}, p_instrument=5e-8)
    assert again["used"] == 0 and again["already_in_cache"] == 1                       # idempotent
