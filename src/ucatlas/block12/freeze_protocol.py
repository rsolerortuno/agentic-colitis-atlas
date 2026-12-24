"""Freeze Block 12 pre-registered protocol, M51 confirmatory fixed panels, and M50/M53/M54 candidate pools."""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

from ucatlas.block12.decision_matrix_m50_m54 import build_frozen_candidate_pool
from ucatlas.block12.panel_m51 import audit_historical_m22_vs_m37, build_fixed_panel
from ucatlas.block12.registry import detect_providers
from ucatlas.paths import ROOT as UC_ROOT


def main() -> None:
    art = UC_ROOT / "docs" / "block-12" / "artifacts"
    art.mkdir(parents=True, exist_ok=True)
    pdata = UC_ROOT / "data" / "block12" / "panels"
    pdata.mkdir(parents=True, exist_ok=True)
    pooldata = UC_ROOT / "data" / "block12" / "pools"
    pooldata.mkdir(parents=True, exist_ok=True)

    hist = audit_historical_m22_vs_m37()
    (art / "m51_historical_audit.json").write_text(json.dumps(hist, indent=2) + "\n", encoding="utf-8")
    print("M51 historical shared:", hist["n_shared_entities"], "strictly_paired:", hist["strictly_paired"])

    p_manifest: dict = {"milestone": "B12-M51", "generated_utc": datetime.now(timezone.utc).isoformat(), "panels": {}}
    for dis in ("uc", "ccrcc"):
        mpath = UC_ROOT / "data" / "block12" / "maps" / dis / "seed_101" / "map.json"
        pan = build_fixed_panel(dis, mpath)
        out_priv = pdata / f"m51_panel_{dis}.json"
        raw = json.dumps(pan, indent=2) + "\n"
        out_priv.write_text(raw, encoding="utf-8")
        p_manifest["panels"][dis] = {
            "n_total": pan["n_total"],
            "stratum_counts": pan["stratum_counts"],
            "excluded_count": len(pan["excluded_pilot_or_final_genes"]),
            "all_pairs_identity_verified": pan["all_pairs_identity_verified"],
            "panel_sha256": hashlib.sha256(raw.encode("utf-8")).hexdigest(),
            "pair_ids_and_strata": [
                {"pair_id": x["pair_id"], "stratum": x["stratum"], "pair_non_drug_sha256": x["pair_non_drug_sha256"]}
                for x in pan["pairs"]
            ],
        }
        print(f"Panel {dis}: n={pan['n_total']} strata={pan['stratum_counts']} verified={pan['all_pairs_identity_verified']}")
    (art / "m51_panel_manifest.json").write_text(json.dumps(p_manifest, indent=2) + "\n", encoding="utf-8")

    pools_man: dict = {"milestone": "B12-M50/M53/M54", "generated_utc": datetime.now(timezone.utc).isoformat(), "pools": {}}
    for dis in ("uc", "ccrcc"):
        pool = build_frozen_candidate_pool(dis)
        (pooldata / f"{dis}_pool30.json").write_text(json.dumps(pool, indent=2) + "\n", encoding="utf-8")
        pools_man["pools"][dis] = {k: v for k, v in pool.items() if k != "candidates"}
        print(f"Pool {dis}: n={pool['pool_size']} clin={len(pool['clinical_targets_in_pool'])} top500={pool['n_pool_in_data_only_top500']}")
    (art / "m50_pools_manifest.json").write_text(json.dumps(pools_man, indent=2) + "\n", encoding="utf-8")

    proto_md = UC_ROOT / "docs" / "block-12" / "protocol.md"
    proto_json = {
        "version": "1.0",
        "frozen_utc": datetime.now(timezone.utc).isoformat(),
        "note": "Local SHA-256 certifies local integrity and pre-execution order, NOT external timestamped deposit.",
        "protocol_md_sha256": hashlib.sha256(proto_md.read_bytes()).hexdigest(),
        "m50_five_maps_manifest_sha256": hashlib.sha256((art / "m50_five_maps_manifest.json").read_bytes()).hexdigest(),
        "m51_panel_manifest_sha256": hashlib.sha256((art / "m51_panel_manifest.json").read_bytes()).hexdigest(),
        "m50_pools_manifest_sha256": hashlib.sha256((art / "m50_pools_manifest.json").read_bytes()).hexdigest(),
        "providers_detected": detect_providers(),
    }
    (UC_ROOT / "docs" / "block-12" / "protocol.json").write_text(json.dumps(proto_json, indent=2) + "\n", encoding="utf-8")
    print("PROTOCOL_FROZEN_SHA256:", proto_json["protocol_md_sha256"])


if __name__ == "__main__":
    main()
