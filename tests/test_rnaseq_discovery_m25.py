"""Offline unit tests for M25 RNA-seq count-matrix ingestion and secondary within-cohort contrasts."""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ucatlas.factory.config_schema import CohortSpec, SecondaryContrastSpec
from ucatlas.factory.pipeline import (
    _match_contrast_indices,
    _normalize_rna_counts,
    _parse_geo_series_matrix,
)


def test_normalize_rna_counts_median_of_ratios_and_filter() -> None:
    rng = np.random.default_rng(7)
    n_genes, n_samples = 700, 12
    base = rng.integers(50, 500, size=(n_genes, n_samples)).astype(float)
    # Double library depth for half the samples -> median-of-ratios must remove the depth shift
    base[:, 6:] *= 2.0
    # Add 20 low-count genes that should be filtered out
    low = np.zeros((20, n_samples), dtype=float)
    mat = np.vstack([base, low])
    genes = [f"GENE{i}" for i in range(n_genes + 20)]
    cols = [f"S{j}" for j in range(n_samples)]
    df = pd.DataFrame(mat, index=genes, columns=cols)

    norm, meta = _normalize_rna_counts(df)
    assert meta["method"] == "median_of_ratios_log2p1"
    assert meta["genes_raw"] == 720
    assert meta["genes_after_filter"] == 700
    assert abs(meta["size_factor_max"] / meta["size_factor_min"] - 2.0) < 0.25
    # After normalization, sample medians should match closely
    med_first = float(norm.iloc[:, :6].median().mean())
    med_second = float(norm.iloc[:, 6:].median().mean())
    assert abs(med_first - med_second) < 0.15


def test_parse_geo_series_matrix_with_supplementary_counts_and_secondary_contrasts(tmp_path: Path) -> None:
    # Build cached series matrix (metadata only) + cached supplementary count matrix (12 samples: 4 Normal, 4 OA, 4 RA)
    gse = "GSE999901"
    gsms = [f"GSM99{i:02d}" for i in range(12)]
    titles = (
        [f"healthy {i}" for i in range(4)]
        + [f"oa {i}" for i in range(4)]
        + [f"ra {i}" for i in range(4)]
    )
    diseases = (
        ["disease: Normal"] * 4
        + ["disease: Osteoarthritis"] * 4
        + ["disease: Rheumatoid arthritis (early)"] * 2
        + ["disease: Rheumatoid arthritis (established)"] * 2
    )
    sm_lines = [
        '!Series_platform_id\t"GPL11154"',
        '!Series_pubmed_id\t"28455435"',
        "!Sample_geo_accession\t" + "\t".join(f'"{x}"' for x in gsms),
        "!Sample_title\t" + "\t".join(f'"{x}"' for x in titles),
        "!Sample_characteristics_ch1\t" + "\t".join(f'"{x}"' for x in diseases),
        "!series_matrix_table_begin",
        "!series_matrix_table_end",
    ]
    (tmp_path / f"{gse}_series_matrix.txt.gz").write_bytes(gzip.compress("\n".join(sm_lines).encode("utf-8")))

    # Count matrix with strong upregulation of CXCL13 in RA vs Normal and RA vs OA
    rows = ["\t".join([""] + [f"col_{i}" for i in range(12)])]
    rows.append("\t".join(["CXCL13"] + ["10", "12", "11", "9", "14", "15", "13", "16", "400", "450", "500", "480"]))
    for k in range(30):
        vals = [str(100 + (k + i) % 15) for i in range(12)]
        rows.append("\t".join([f"HOUSE{k}"] + vals))
    cm_name = f"{gse}_counts.txt.gz"
    (tmp_path / cm_name).write_bytes(gzip.compress("\n".join(rows).encode("utf-8")))

    spec = CohortSpec(
        gse_id=gse,
        role="discovery",
        platform="GPL11154",
        case_pattern="disease: Rheumatoid arthritis",
        control_pattern="disease: Normal",
        min_samples_per_group=4,
        count_matrix_url=f"https://example.org/{cm_name}",
        count_matrix_format="counts",
        secondary_contrasts=[
            SecondaryContrastSpec(
                key="ra_vs_oa",
                label="RA vs OA disease control",
                case_pattern="disease: Rheumatoid arthritis",
                control_pattern="disease: Osteoarthritis",
                control_type="disease_control",
                min_samples_per_group=4,
            ),
        ],
    )
    df, case_idx, ctrl_idx, smeta, cks = _parse_geo_series_matrix(spec, tmp_path)
    assert len(case_idx) == 4
    assert len(ctrl_idx) == 4
    assert smeta["role"] == "discovery"
    assert smeta["excluded_non_contrast_samples"] == 4
    assert len(smeta["secondary_contrasts"]) == 1
    sc = smeta["secondary_contrasts"][0]
    assert sc["key"] == "ra_vs_oa"
    assert sc["control_type"] == "disease_control"
    cx_row = sc["de"][sc["de"]["gene"] == "CXCL13"].iloc[0]
    assert float(cx_row["log2fc"]) > 4.0
    assert any(c.get("dimensions", {}).get("cols") == 12 for c in cks)


def test_match_contrast_indices_rejects_underpowered_group() -> None:
    with pytest.raises(ValueError, match="need >= 5"):
        _match_contrast_indices(["disease: RA", "disease: Normal"], "RA", "Normal", 5, "GSE1")
