"""Optional reviewed parquet connectors (P2) with versioned column adapters and strict validation.

Supports the five core reviewed evidence contracts:
  - sc_summary.parquet       -> Cells (single_cell)
  - spatial_summary.parquet  -> Spatial (spatial)
  - proteomics_de.parquet    -> Proteomics (proteomics)
  - mr_results.parquet       -> Genetics / MR (genetics_mr)
  - treatment_response.parquet -> Treatment (treatment_response)
plus separate optional derived contracts (`tf_activity`, `dart_scores`).

Rejects malformed, empty, null-corrupted, duplicate-keyed, wrong-species, or cross-disease files
without ever importing them as valid, and never auto-enables DART interpretation without review.
"""
from __future__ import annotations

import hashlib
import math
from pathlib import Path
from typing import Any

import pandas as pd

from .config_schema import OptionalParquetSpec
from .contracts import LayerLifecycleRecord, LayerProvenance

CONNECTOR_TO_LAYER: dict[str, str] = {
    "sc_summary": "single_cell",
    "spatial_summary": "spatial",
    "proteomics_de": "proteomics",
    "mr_results": "genetics_mr",
    "treatment_response": "treatment_response",
    "tf_activity": "pathways",
    "dart_scores": "single_cell",
}

# Versioned semantic column maps: canonical_field -> tuple of accepted source aliases
CONNECTOR_SCHEMAS: dict[str, dict[str, Any]] = {
    "sc_summary": {
        "view": "Cells",
        "adapter_version": "1.0",
        "key_cols": ("gene", "study"),
        "required": {
            "gene": ("gene", "symbol", "gene_symbol"),
            "study": ("study", "dataset", "atlas"),
            "tissue": ("tissue", "organ"),
            "dominant_lineage": ("dominant_lineage", "cell_type", "top_lineage"),
            "dominant_share": ("dominant_share", "dominant_lineage_share", "share"),
            "analysis_unit": ("analysis_unit", "unit"),
            "coverage_cells": ("coverage_cells", "n_cells"),
            "review_status": ("review_status", "reviewed"),
        },
        "numeric": ("dominant_share", "coverage_cells"),
        "unit_desc": "transcript share [0, 1] per dominant cell lineage",
    },
    "spatial_summary": {
        "view": "Spatial",
        "adapter_version": "1.0",
        "key_cols": ("gene", "section_id"),
        "required": {
            "gene": ("gene", "symbol"),
            "platform": ("platform", "technology"),
            "section_id": ("section_id", "sample_id", "gsm"),
            "measurement_scale": ("measurement_scale", "scale"),
            "aggregation_method": ("aggregation_method", "method"),
            "compartment": ("compartment", "dominant_compartment"),
            "signal_value": ("signal_value", "enrichment", "share"),
            "limitations": ("limitations", "caveat"),
        },
        "numeric": ("signal_value",),
        "unit_desc": "spatial compartment attribution or enrichment",
    },
    "proteomics_de": {
        "view": "Proteomics",
        "adapter_version": "1.0",
        "key_cols": ("gene", "protein_id", "contrast"),
        "required": {
            "gene": ("gene", "symbol"),
            "protein_id": ("protein_id", "uniprot", "accession"),
            "study": ("study", "dataset"),
            "contrast": ("contrast", "comparison"),
            "effect_value": ("effect_value", "log2_ratio", "log2fc"),
            "effect_unit": ("effect_unit", "unit"),
            "uncertainty_value": ("uncertainty_value", "padj", "qvalue", "se"),
            "coverage_samples": ("coverage_samples", "n_samples"),
        },
        "numeric": ("effect_value", "uncertainty_value", "coverage_samples"),
        "unit_desc": "protein differential abundance (explicit unit per row)",
    },
    "mr_results": {
        "view": "Genetics / MR",
        "adapter_version": "1.0",
        "key_cols": ("gene", "study", "exposure_trait"),
        "required": {
            "gene": ("gene", "symbol"),
            "study": ("study", "dataset"),
            "population": ("population", "ancestry"),
            "exposure_trait": ("exposure_trait", "exposure"),
            "outcome_trait": ("outcome_trait", "outcome"),
            "effect_value": ("effect_value", "odds_ratio_per_sd", "beta"),
            "padj": ("padj", "q", "qvalue"),
            "n_instruments": ("n_instruments", "instruments"),
            "diagnostics": ("diagnostics", "assumptions_and_diagnostics"),
            "limitations": ("limitations", "caveat"),
        },
        "numeric": ("effect_value", "padj", "n_instruments"),
        "unit_desc": "Mendelian randomisation effect per SD (OR or beta)",
    },
    "treatment_response": {
        "view": "Treatment",
        "adapter_version": "1.0",
        "key_cols": ("gene", "study", "comparator"),
        "required": {
            "gene": ("gene", "symbol"),
            "study": ("study", "cohort"),
            "timepoint": ("timepoint", "visit"),
            "response_variable": ("response_variable", "endpoint"),
            "comparator": ("comparator", "arm"),
            "effect_value": ("effect_value", "diff_nr_minus_r", "log2fc"),
            "padj": ("padj", "qvalue"),
            "limitations": ("limitations", "interpretation_limits"),
        },
        "numeric": ("effect_value", "padj"),
        "unit_desc": "treatment-response association (not predictive efficacy)",
    },
    "tf_activity": {
        "view": "Pathways (TF Activity)",
        "adapter_version": "1.0",
        "key_cols": ("tf", "cohort"),
        "required": {
            "tf": ("tf", "source", "regulator"),
            "cohort": ("cohort", "study"),
            "method": ("method",),
            "score": ("score", "t", "activity_score"),
            "padj": ("padj", "qvalue"),
            "limitations": ("limitations",),
        },
        "numeric": ("score", "padj"),
        "unit_desc": "inferred transcription-factor activity score",
    },
    "dart_scores": {
        "view": "Cells (DART)",
        "adapter_version": "1.0",
        "key_cols": ("gene",),
        "required": {
            "gene": ("gene", "symbol"),
            "dart_score": ("dart_score",),
            "dominant_compartment": ("dominant_compartment",),
            "expected_moa": ("expected_moa",),
            "review_status": ("review_status", "automated_vs_reviewed_status"),
        },
        "numeric": ("dart_score",),
        "unit_desc": "computational cell-type directionality score (requires human review)",
    },
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _normalize_disease_token(text: str) -> str:
    return " ".join(str(text or "").lower().replace("_", " ").replace("-", " ").split())


def validate_and_load_connector(
    connector_key: str,
    spec: OptionalParquetSpec,
    *,
    config_dir: Path,
    atlas_disease: str,
    atlas_mondo_id: str,
    known_genes: set[str] | None = None,
) -> dict[str, Any]:
    """Strictly validate and load one optional reviewed parquet connector without silent coercion."""
    if connector_key not in CONNECTOR_SCHEMAS:
        raise ValueError(f"Unsupported connector key: {connector_key!r}")
    schema = CONNECTOR_SCHEMAS[connector_key]
    layer_key = CONNECTOR_TO_LAYER[connector_key]
    errors: list[str] = []
    warnings: list[str] = []

    if not spec.enabled:
        return {
            "connector": connector_key,
            "layer": layer_key,
            "valid": False,
            "loaded": False,
            "records": [],
            "errors": [],
            "warnings": [],
            "lifecycle": LayerLifecycleRecord(
                key=layer_key,
                requested=False,
                implemented=True,
                available=False,
                processed=False,
                reviewed=spec.reviewed,
                redistributable=spec.redistributable,
                required=spec.required,
                status_code="not_requested",
                status_reason="Connector disabled in config.yaml",
                notes=spec.notes,
            ),
        }

    # Metadata species & disease match checks (prevent cross-disease contamination!)
    if spec.species.strip().lower() not in ("homo sapiens", "human"):
        errors.append(f"Unsupported species {spec.species!r}; expected 'Homo sapiens'.")
    if spec.disease.strip():
        d_spec = _normalize_disease_token(spec.disease)
        d_atlas = _normalize_disease_token(atlas_disease)
        m_atlas = _normalize_disease_token(atlas_mondo_id)
        if d_spec != d_atlas and d_spec != m_atlas and d_atlas not in d_spec and d_spec not in d_atlas:
            errors.append(
                f"Cross-disease mismatch: connector declares disease={spec.disease!r}, "
                f"active atlas is {atlas_disease!r} ({atlas_mondo_id})."
            )
    else:
        errors.append("Connector spec must declare explicit `disease` matching the active atlas.")

    fp = (config_dir / spec.path).resolve()
    if not fp.exists() or not fp.is_file():
        errors.append(f"Connector file not found: {spec.path}")
        return _failed_result(connector_key, layer_key, spec, errors, warnings, "unavailable_data")

    file_sha = _sha256_file(fp)
    if spec.expected_sha256 and spec.expected_sha256.lower() != file_sha.lower():
        errors.append(
            f"SHA-256 mismatch for {spec.path}: expected {spec.expected_sha256[:12]}..., got {file_sha[:12]}..."
        )

    try:
        df = pd.read_parquet(fp)
    except Exception as exc:
        errors.append(f"Failed to read parquet {spec.path}: {exc}")
        return _failed_result(connector_key, layer_key, spec, errors, warnings, "validation_failed")

    if df.empty:
        errors.append(f"Parquet {spec.path} contains zero rows.")
        return _failed_result(connector_key, layer_key, spec, errors, warnings, "validation_failed")

    # Optional in-file disease/species column cross-check
    lower_cols = {c.lower(): c for c in df.columns}
    if "disease" in lower_cols:
        col_d = lower_cols["disease"]
        bad_dis = [
            str(v) for v in df[col_d].dropna().unique()
            if _normalize_disease_token(str(v)) not in (_normalize_disease_token(atlas_disease), _normalize_disease_token(atlas_mondo_id))
            and _normalize_disease_token(atlas_disease) not in _normalize_disease_token(str(v))
        ]
        if bad_dis:
            errors.append(f"Parquet contains cross-disease rows {bad_dis[:5]} incompatible with {atlas_disease!r}.")

    # Map semantic columns via versioned aliases
    col_map: dict[str, str] = {}
    for canonical, aliases in schema["required"].items():
        matched = None
        for al in aliases:
            if al.lower() in lower_cols:
                matched = lower_cols[al.lower()]
                break
        if matched is None:
            errors.append(f"Missing required column for {canonical!r} (accepted aliases: {list(aliases)}).")
        else:
            col_map[canonical] = matched

    if errors:
        return _failed_result(connector_key, layer_key, spec, errors, warnings, "validation_failed")

    norm = pd.DataFrame({can: df[src] for can, src in col_map.items()})
    # Preserve additional non-conflicting metadata columns (e.g., composition_verdict, replication_status, control_type)
    mapped_src_cols = set(col_map.values())
    extra_cols: list[str] = []
    for raw_c in df.columns:
        if raw_c in mapped_src_cols or raw_c in norm.columns:
            continue
        extra_cols.append(raw_c)
        norm[raw_c] = df[raw_c]

    # Null validation in required fields only
    req_cols = list(col_map.keys())
    null_cols = [c for c in req_cols if norm[c].isna().any() or (norm[c].astype(str).str.strip() == "").any()]
    if null_cols:
        errors.append(f"Null or empty values found in required columns: {null_cols}.")

    # Numeric validation
    for nc in schema["numeric"]:
        vals = pd.to_numeric(norm[nc], errors="coerce")
        if vals.isna().any() or not vals.map(lambda v: math.isfinite(float(v))).all():
            errors.append(f"Non-numeric or non-finite values in numeric column {nc!r}.")
        else:
            norm[nc] = vals

    # Duplicate key check
    key_cols = list(schema["key_cols"])
    if "gene" in norm.columns:
        norm["gene"] = norm["gene"].astype(str).str.strip().str.upper()
    dup_mask = norm.duplicated(subset=key_cols, keep=False)
    if dup_mask.any():
        errors.append(f"Duplicate rows detected on key columns {key_cols} (count={int(dup_mask.sum())}).")

    # DART safety gate: never activate DART interpretation unless explicitly reviewed
    if connector_key == "dart_scores" and not spec.reviewed:
        warnings.append(
            "dart_scores connector loaded as unreviewed automated output; card interpretations are NOT modified automatically."
        )

    if errors:
        return _failed_result(connector_key, layer_key, spec, errors, warnings, "validation_failed")

    # Gene overlap coverage audit
    matched_genes = None
    if known_genes and "gene" in norm.columns:
        in_atlas = set(norm["gene"]) & known_genes
        matched_genes = len(in_atlas)
        if matched_genes == 0:
            warnings.append("Zero gene symbols overlapped the active atlas measured gene universe.")

    records = norm.to_dict(orient="records")
    prov = LayerProvenance(
        source=spec.source or str(spec.path),
        version=f"adapter_v{spec.adapter_version}",
        stable_id=connector_key,
        unit=schema["unit_desc"],
        population=f"{spec.species}; {spec.disease}; {spec.organ or 'unspecified organ'}",
        method=f"Validated optional reviewed parquet connector ({connector_key})",
        coverage_count=len(records),
        coverage_universe=matched_genes,
        limitations=spec.notes or "Reviewed external summary; not recomputed from raw data inside Atlas Factory.",
        license=spec.license,
        sha256=file_sha,
    )
    lifecycle = LayerLifecycleRecord(
        key=layer_key,
        requested=True,
        implemented=True,
        available=True,
        processed=True,
        reviewed=bool(spec.reviewed and spec.reviewed_by),
        redistributable=bool(spec.redistributable),
        required=spec.required,
        status_code="functional_real" if spec.reviewed else "pending_review",
        status_reason=(
            f"Validated {len(records)} rows from {spec.path} (sha256={file_sha[:12]}...)."
            + ("" if spec.reviewed else " Pending explicit human review flag.")
        ),
        notes=spec.notes,
        provenance=prov,
    )
    return {
        "connector": connector_key,
        "layer": layer_key,
        "view": schema["view"],
        "valid": True,
        "loaded": True,
        "column_mapping": col_map,
        "sha256": file_sha,
        "row_count": len(records),
        "matched_genes": matched_genes,
        "records": records,
        "errors": [],
        "warnings": warnings,
        "lifecycle": lifecycle,
    }


def _failed_result(
    connector_key: str,
    layer_key: str,
    spec: OptionalParquetSpec,
    errors: list[str],
    warnings: list[str],
    status_code: str,
) -> dict[str, Any]:
    return {
        "connector": connector_key,
        "layer": layer_key,
        "view": CONNECTOR_SCHEMAS[connector_key]["view"],
        "valid": False,
        "loaded": False,
        "records": [],
        "errors": errors,
        "warnings": warnings,
        "lifecycle": LayerLifecycleRecord(
            key=layer_key,
            requested=True,
            implemented=True,
            available=False,
            processed=False,
            reviewed=False,
            redistributable=False,
            required=spec.required,
            status_code=status_code,  # type: ignore[arg-type]
            status_reason="; ".join(errors),
            notes=spec.notes,
        ),
    }


def write_synthetic_connector_fixture(
    connector_key: str,
    dest_path: Path,
    *,
    disease: str = "rheumatoid arthritis",
    genes: list[str] | None = None,
) -> tuple[Path, str]:
    """Generate a valid synthetic parquet fixture for automated offline testing and schema documentation."""
    genes = genes or ["IL6", "MMP3", "CXCL13"]
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    if connector_key == "sc_summary":
        df = pd.DataFrame([
            {
                "gene": g, "study": "SYNTH_SC_STUDY", "tissue": "synovium", "disease": disease,
                "dominant_lineage": "fibroblast" if i % 2 == 0 else "myeloid",
                "dominant_share": round(0.75 - 0.1 * i, 2), "analysis_unit": "cell",
                "coverage_cells": 12000, "review_status": "synthetic_fixture",
            }
            for i, g in enumerate(genes)
        ])
    elif connector_key == "spatial_summary":
        df = pd.DataFrame([
            {
                "gene": g, "platform": "Visium", "section_id": f"SEC_{i + 1}", "disease": disease,
                "measurement_scale": "55um_spot", "aggregation_method": "NNLS_deconvolution",
                "compartment": "lining_fibroblast", "signal_value": round(0.65 - 0.05 * i, 2),
                "limitations": "Synthetic fixture for connector validation only",
            }
            for i, g in enumerate(genes)
        ])
    elif connector_key == "proteomics_de":
        df = pd.DataFrame([
            {
                "gene": g, "protein_id": f"P0000{i + 1}", "study": "SYNTH_PROT", "disease": disease,
                "contrast": "disease_vs_control", "effect_value": round(1.2 - 0.2 * i, 2),
                "effect_unit": "log2_ratio", "uncertainty_value": 0.002 * (i + 1), "coverage_samples": 24,
            }
            for i, g in enumerate(genes)
        ])
    elif connector_key == "mr_results":
        df = pd.DataFrame([
            {
                "gene": g, "study": "SYNTH_MR", "population": "European", "disease": disease,
                "exposure_trait": "plasma_pQTL", "outcome_trait": disease,
                "effect_value": round(1.18 + 0.04 * i, 3), "padj": 0.01 * (i + 1),
                "n_instruments": 3 + i, "diagnostics": "Steiger_pass; Egger_p=0.41",
                "limitations": "Synthetic fixture for connector validation only",
            }
            for i, g in enumerate(genes)
        ])
    elif connector_key == "treatment_response":
        df = pd.DataFrame([
            {
                "gene": g, "study": "SYNTH_TX", "disease": disease, "timepoint": "baseline",
                "response_variable": "DAS28_remission_week12", "comparator": "anti_TNF_NR_vs_R",
                "effect_value": round(0.55 - 0.1 * i, 2), "padj": 0.02 * (i + 1),
                "limitations": "Baseline association only; not a validated predictive biomarker",
            }
            for i, g in enumerate(genes)
        ])
    else:
        raise ValueError(f"Unsupported fixture connector: {connector_key}")

    df.to_parquet(dest_path, index=False)
    return dest_path, _sha256_file(dest_path)
