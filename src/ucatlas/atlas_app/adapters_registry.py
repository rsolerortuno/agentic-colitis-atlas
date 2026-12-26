"""Disease-agnostic atlas profile registry separating dataset metadata/exclusions from shared query code."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class AtlasProfile:
    atlas_id: str
    default_version: str
    title: str
    disease: str
    contrast_label: str
    provenance: str
    license: str
    redistributable: bool
    report_url: str | None
    excluded_types: frozenset[str]
    exclusions_doc: tuple[str, ...]
    bm25_index_types: frozenset[str]
    maintainers: tuple[str, ...] = ("Rafael Soler",)
    default_source_candidates: tuple[str, ...] = field(default_factory=tuple)


COLITIS_EXCLUDED_TYPES = frozenset({
    "drug_literature",         # verbatim PubMed abstracts (mixed/unconfirmed publisher licences)
    "pubmed_quote",            # verbatim PubMed quotes
    "chunk",                   # raw abstract chunks
    "literature_relation",     # verbatim PubMed abstract sentences
    "provenance",              # UC kg.sqlite stores raw PubTator3 abstract sentences under type='provenance'
    "alphagenome",             # AlphaGenome non-commercial API/Atlas predictions
    "alphagenome_uc",
    "alphagenome_validation",
    "genetic_target",          # derived directly from AlphaGenome predictions
})

COLITIS_EXCLUSIONS_DOC = (
    "Raw GEO / Single Cell Portal / GWAS matrices excluded (reconstruct from provider portals).",
    "GSE189184 Visium H&E histology images and spatial_viewer.json excluded (unconfirmed standalone redistribution).",
    "Verbatim PubMed abstract excerpts (drug_literature, pubmed_quote, chunk, literature_relation, provenance chunks) excluded (mixed publisher licences; see THIRD_PARTY_NOTICES.md).",
    "AlphaGenome API outputs, AlphaGenome Atlas scores, and AlphaGenome-derived genetic_target records excluded from CC BY package.",
    "Structured literature summaries (mouse_colitis_literature, shortlist_literature, repurposing_literature, known_literature) are retained for local query; curator key_papers excerpts remain subject to author check prior to external release.",
)

CCRCC_EXCLUDED_TYPES = frozenset({
    "literature_relation",     # verbatim PubMed abstract sentences
    "literature_review",       # verbatim abstract source_quotes
    "pubmed_quote",            # verbatim PubMed quotes
    "chunk",                   # raw abstract chunks
})

CCRCC_EXCLUSIONS_DOC = (
    "Source repository ccrcc-graphrag carries the same LICENSE as this one (MIT for code) and the same CC BY 4.0 terms for original material, excluding third-party items (THIRD_PARTY_NOTICES.md); third-party sources keep their providers' terms.",
    "Raw CPTAC / TCGA-KIRC / DepMap / PRISM / CZ CELLxGENE / Visium matrices and microscope images excluded (reconstruct from provider portals).",
    "Verbatim PubMed abstract sentences and source quotes (literature_relation, literature_review, pubmed_quote, chunk) excluded in clean export.",
)

SHARED_BM25_TYPES = frozenset({
    "cohort_metadata",
    "expression_meta",
    "omics_de",
    "tcga_de",
    "proteomics_de",
    "confirmatory_replication",
    "composition_effect",
    "purity",
    "discovery_profile",
    "pathway_activity",
    "tf_activity",
    "kinase_activity",
    "mendelian_randomization",
    "mendelian_randomization_gut",
    "depmap_dependency",
    "somatic_recurrence",
    "tcga_survival",
    "open_targets_association",
    "open_targets_drug",
    "uniprot_entry",
    "clinical_indications",
    "adc_profile",
    "immune_profile",
    "subtype_profile",
    "target_safety",
    "normal_proteome",
    "sc_summary",
    "sc_tumor_vs_pt",
    "spatial_summary",
})


ATLAS_PROFILES: dict[str, AtlasProfile] = {
    "colitis": AtlasProfile(
        atlas_id="colitis",
        default_version="2026.11.28",
        title="Ulcerative Colitis Multi-Omics Atlas (Query Package)",
        disease="ulcerative colitis (MONDO:0005101)",
        contrast_label="in inflamed UC mucosa",
        provenance="Derived from agentic-colitis-atlas kg.sqlite with third-party exclusions per THIRD_PARTY_NOTICES.md",
        license="CC BY 4.0 (original structured outputs; third-party sources retain provider terms)",
        redistributable=True,
        report_url="https://rsolerortuno.github.io/agentic-colitis-atlas/",
        excluded_types=COLITIS_EXCLUDED_TYPES,
        exclusions_doc=COLITIS_EXCLUSIONS_DOC,
        bm25_index_types=SHARED_BM25_TYPES - {"omics_de"},  # UC has 195k omics_de rows; index expression_meta & summaries
        default_source_candidates=("data/graph/kg.sqlite",),
    ),
    "ccrcc": AtlasProfile(
        atlas_id="ccrcc",
        default_version="2026.11.03",
        title="Clear Cell Renal Cell Carcinoma Multi-Omics Atlas (Query Package)",
        disease="clear cell renal cell carcinoma (MONDO:0005005)",
        contrast_label="in ccRCC tumour vs normal kidney",
        provenance="Derived from agentic-kidney-atlas (ccrcc-graphrag) kg.sqlite in read-only mode",
        license="CC BY 4.0 (original structured outputs; third-party sources retain provider terms)",
        redistributable=True,
        report_url="https://rsolerortuno.github.io/agentic-kidney-atlas/",
        excluded_types=CCRCC_EXCLUDED_TYPES,
        exclusions_doc=CCRCC_EXCLUSIONS_DOC,
        bm25_index_types=SHARED_BM25_TYPES - {"omics_de", "tcga_de"},  # keep BM25 index compact and fast; genes resolve directly via SQLite
        default_source_candidates=(
            "../ccrcc-graphrag/data/graph/kg.sqlite",
            # the sibling checkout `ccrcc-graphrag` of this repository, found from any working directory
            str(Path(__file__).resolve().parents[3].parent / "ccrcc-graphrag" / "data" / "graph" / "kg.sqlite"),
        ),
    ),
}


def get_profile(atlas_id: str) -> AtlasProfile | None:
    return ATLAS_PROFILES.get(atlas_id)
