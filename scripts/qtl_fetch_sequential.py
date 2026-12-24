"""B13-M64/M65: fetch the Open Targets credible_set parts that are still missing, one at a time over one connection.

The three-worker download kept being cut by the EBI server ("connection aborted", "incomplete read"). Here every part is requested alone, an interrupted file is resumed
with an HTTP Range request, and a file is accepted only when its size equals the size the server announces. The accepted files go to data/raw/extra/_manual_parts/ and are
then filtered into the resumable cache by qtl_filter_local_parts.py, which also refuses anything that is not a complete parquet file.
  uv run python scripts/qtl_fetch_sequential.py
"""
import re
import time
from pathlib import Path

import requests

from ucatlas.paths import RAW

OT = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/output/credible_set"


def listing() -> list[str]:
    return sorted(set(re.findall(r'href="(part-[^"]+\.parquet)"', requests.get(OT + "/", timeout=60).text)))


def fetch(name: str, folder: Path, attempts: int = 10) -> bool:
    dest, tmp = folder / name, folder / (name + ".part")
    if dest.exists():
        return True
    for attempt in range(attempts):
        have = tmp.stat().st_size if tmp.exists() else 0
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            with requests.get(f"{OT}/{name}", headers=headers, stream=True, timeout=(20, 90)) as r:
                if r.status_code == 416:                        # the partial file already holds everything
                    tmp.replace(dest)
                    return True
                r.raise_for_status()
                total = int(r.headers["Content-Range"].split("/")[-1]) if r.status_code == 206 else int(r.headers["Content-Length"])
                with open(tmp, "ab" if r.status_code == 206 else "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            if tmp.stat().st_size == total:
                tmp.replace(dest)
                return True
        except Exception as e:                                  # cut connection: wait and resume from where the file stopped
            print(f"  {name[:13]} attempt {attempt + 1}: {type(e).__name__}", flush=True)
        time.sleep(min(3 * 2 ** attempt, 60))
    return False


def main() -> dict:
    manual = RAW / "extra" / "_manual_parts"
    cache = RAW / "extra" / "_qtl_mr_parts"
    manual.mkdir(parents=True, exist_ok=True)
    cache.mkdir(parents=True, exist_ok=True)
    todo = [n for n in listing() if not (cache / n).exists()]
    print(f"{len(todo)} parts to fetch", flush=True)
    ok, failed = 0, []
    for i, name in enumerate(todo, 1):
        if fetch(name, manual):
            ok += 1
        else:
            failed.append(name)
        if i % 5 == 0 or i == len(todo):
            print(f"  {i}/{len(todo)} done, {ok} fetched, {len(failed)} failed", flush=True)
        time.sleep(0.5)
    return {"fetched": ok, "failed": failed}


if __name__ == "__main__":
    print(main())
