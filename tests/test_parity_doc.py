"""B13-M69: the two-atlas parity document cites only declarations that exist and promises no automatic transfer."""
import re

from ucatlas.graph import evidence_id, load_coverage_declarations
from ucatlas.paths import ROOT

DOC = (ROOT / "docs" / "universal-core-parity.md").read_text(encoding="utf-8")
CITE = re.compile(r"(colitis|ccRCC) `(EV:coverage_declaration:[0-9a-f]{12})`")


def test_every_colitis_citation_resolves_in_the_colitis_registry():
    decls = load_coverage_declarations()
    mine = [i for atlas, i in CITE.findall(DOC) if atlas == "colitis"]
    assert mine and all(i in decls for i in mine)


def test_every_ccrcc_citation_is_the_id_of_a_declared_ccrcc_slot():
    known = {evidence_id("coverage_declaration", "ccrcc", s) for s in (
        "germline_mr_somatic_target", "germline_etiology_plasma", "germline_etiology_kidney_tissue", "germline_etiology_immune_cell",
        "kidney_cell_sceqtl", "rcc_survival_progression_gwas", "host_associated_microbiome")}
    theirs = [i for atlas, i in CITE.findall(DOC) if atlas == "ccRCC"]
    assert theirs and set(theirs) <= known


def test_no_promise_of_automatic_transfer_and_controls_not_met_are_listed():
    assert "makes no claim that the engine transfers by itself" in DOC
    assert not re.search(r"one[- ]click|automatic(ally)? (transfer|generali)", DOC.replace("makes no claim that the engine transfers by itself", ""), re.I)
    assert DOC.count("pre-registered control") >= 1 and "these six as validated" in DOC and "unvalidated" in DOC and "not testable" in DOC


def test_every_asymmetric_row_of_section_two_has_a_declaration_or_says_it_has_none():
    sec = DOC.split("## 2.")[1].split("## 3.")[0]
    rows = [r for r in sec.splitlines() if r.startswith("|") and not r.startswith("|---") and not r.startswith("| Slot")]
    assert rows and all(("EV:coverage_declaration" in r) or ("none until" in r) or ("no registry record" in r) or ("(the colitis layer" in r) for r in rows)
