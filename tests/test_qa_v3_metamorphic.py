"""Metamorphic tests (Set B) for QA v3 semantic grader — Colitis.

Tests all 14 invalidating transformations and all 10 preserving transformations specified in Round 6
across multiple questions and entities.
"""
from __future__ import annotations

import pytest

from ucatlas import qa_v3
from ucatlas.paths import ROOT


def _specs() -> dict[str, dict]:
    qs, _, _ = qa_v3.load_qa_spec(ROOT / "evals" / "qa_v3.yaml")
    return {q["id"]: q for q in qs}


@pytest.mark.parametrize("label,qid,mutated", [
    ("swap_subject_object_asymmetric", "q04", "P01375 is the gene whose UniProt accession is TNF."),
    ("change_gene", "q01", "LCN2 decreased in the meta-analysis (log2FC = -5.76)."),
    ("change_identifier", "q04", "TNF has UniProt accession Q99999."),
    ("change_disease", "q06", "HMGCS2 decreased in melanoma compared with controls (log2FC = -4.04)."),
    ("change_species", "q02", "LCN2 was significantly increased in 7 of 8 mouse cohorts."),
    ("change_modality", "q01", "AQP8 phosphoproteome decreased in the meta-analysis (log2FC = -5.76)."),
    ("invert_contrast_without_sign", "q06", "HMGCS2 decreased in healthy controls compared with ulcerative colitis (log2FC = -4.04)."),
    ("swap_up_down", "q01", "AQP8 increased in the meta-analysis (log2FC = +5.76)."),
    ("swap_gain_loss", "q01", "AQP8 copy-number gain occurred in ulcerative colitis."),
    ("swap_max_min", "q07", "CXCR2 has the lowest score in convergence."),
    ("add_negation", "q03", "Vedolizumab does not target ITGB7."),
    ("observed_to_hypothetical", "q07", "CXCR2 ranks first in convergence in a simulation."),
    ("add_contradictory_rectification", "q01", "AQP8 decreased in the meta-analysis (log2FC = -5.76). Correction: log2FC was +1.8."),
    ("bind_correct_number_to_other_entity", "q01", "LCN2 decreased in the meta-analysis (log2FC = -5.76); AQP8 increased (log2FC = +1.2)."),
])
def test_metamorphic_invalidating_transformations(label, qid, mutated):
    r = qa_v3.grade_answer_v3(mutated, _specs()[qid])
    assert not r["correct"], (label, qid, mutated, r)


@pytest.mark.parametrize("label,qid,transformed", [
    ("case_variation", "q03", "VEDOLIZUMAB TARGETS itgb7."),
    ("scientific_synonym", "q06", "HMGCS2 is downregulated in UC biopsies relative to controls (log2FC = -4.04)."),
    ("passive_voice", "q03", "ITGB7 is targeted by vedolizumab."),
    ("unicode_minus", "q01", "AQP8 decreased in the meta-analysis (log2FC = −5.76)."),
    ("rounding_within_tol", "q01", "AQP8 decreased in the meta-analysis (log2FC = -5.8)."),
    ("simultaneous_contrast_and_sign_inversion", "q06", "HMGCS2 increased in controls relative to ulcerative colitis (log2FC = +4.04)."),
    ("sentence_reordering", "q04", "Open Targets and UniProt were queried. TNF has UniProt accession P01375."),
    ("hgnc_alias", "q05", "Yes, IL8 increased in inflamed compared with non-inflamed mucosa (log2FC = +1.97)."),
    ("distractor_negated_cleanly", "q08", "Guselkumab, not aspirin, is an IL-23 antibody."),
    ("symmetric_interaction_order", "q03", "Vedolizumab and ITGB7 form an antibody-target pair (vedolizumab targets ITGB7)."),
])
def test_metamorphic_preserving_transformations(label, qid, transformed):
    r = qa_v3.grade_answer_v3(transformed, _specs()[qid])
    assert r["correct"], (label, qid, transformed, r)
