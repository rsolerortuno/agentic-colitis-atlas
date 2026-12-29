"""The archived results of the held-out validation of the V4 atlases: unchanged since archiving, free of local paths, internally consistent."""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

D = Path(__file__).resolve().parents[1] / "evals" / "heldout_v4"
TEXT = {".md", ".csv", ".json"}


def sha256(p: Path) -> str:
    b = p.read_bytes()
    if p.suffix in TEXT:                      # a checkout that converts line endings must not break the test
        b = b.replace(b"\r\n", b"\n")
    return hashlib.sha256(b).hexdigest()


def test_every_archived_file_keeps_its_recorded_sha256():
    prov = json.loads((D / "provenance.json").read_text(encoding="utf-8"))
    expected = {**prov["sha256_of_archived_files"], **prov["sha256_of_text_files_with_line_endings_normalised_to_LF"]}
    files = sorted(set(prov["sha256_of_archived_files"]))
    assert len(files) == 13
    bad = [f for f in files if sha256(D / f) != expected[f]]
    assert not bad, bad


def test_protocol_lock_and_provenance_agree():
    prov = json.loads((D / "provenance.json").read_text(encoding="utf-8"))
    lock = json.loads((D / "protocol_lock.json").read_text(encoding="utf-8"))
    assert lock["protocol_sha256"] == prov["protocol_sha256"] and lock["locked_utc"] == prov["protocol_locked_utc"]
    assert prov["verification"]["all_passed"] is True and prov["verification"]["n_checks"] == 32
    with (D / "cohorts.csv").open(encoding="utf-8") as fh:
        assert prov["protocol_locked_utc"] < min(r["downloaded_utc"] for r in csv.DictReader(fh))


def test_no_local_path_in_the_archive():
    pat = re.compile(r"[A-Za-z]:[\\/]+Users|/Users/|/home/[a-z]")
    hits = [p.relative_to(D).as_posix() for p in D.rglob("*") if p.is_file() and p.suffix in TEXT and pat.search(p.read_text(encoding="utf-8"))]
    assert not hits, hits


def test_downloads_list_url_size_and_checksums():
    with (D / "cohorts.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 20
    assert all(r["url"].startswith(("https://", "http://")) and len(r["sha256"]) == 64 and len(r["md5"]) == 32 and int(r["bytes"]) > 0 for r in rows)


def test_summary_is_coherent_and_gives_the_headline_agreement():
    with (D / "results" / "heldout_v4_summary.csv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 3232
    rho = {(r["contrast"], r["comparator"]): r for r in rows if r["scale"] == "1" and r["metric"] == "spearman_rho"}
    assert all(float(r["ci_low"]) <= float(r["value"]) <= float(r["ci_high"]) for r in rho.values())
    assert abs(float(rho[("U1", "meta_log2fc")]["value"]) - 0.8336) < 5e-4          # colitis, inflamed against control
    assert abs(float(rho[("R1", "rna_log2fc")]["value"]) - 0.8570) < 5e-4           # ccRCC, tumour against normal
    assert float(rho[("R9", "tcga_cox_log_hr")]["value"]) < 0                        # survival does not replicate: the sign is reversed
