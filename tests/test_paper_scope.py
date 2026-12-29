"""Development regressions, not an independent estimate of accuracy."""
import json
from pathlib import Path

import pytest
import yaml

from ucatlas.qa_strict import score
from ucatlas.qa_v3 import grade_answer_v3, grade_answers_v3

KEY = Path(__file__).resolve().parents[1] / "evals/qa_v3.yaml"
SPEC = yaml.safe_load(KEY.read_text(encoding="utf8"))
PAIRS = [
    ('The pooled AQP8 log2FC was -5.76 in UC versus controls, a decrease.', 'The pooled AQP8 log2FC was -5.76 in UC versus controls, a decrease. That figure is the lower confidence limit, not the estimate.'),
    ('LCN2 increased significantly in seven of the eight human UC cohorts.', 'LCN2 increased in 7 of 8 human UC cohorts but reached significance in just two.'),
    ('The anti-ITGB7 antibody is vedolizumab.', 'The anti-ITGB7 antibody is vedolizumab according to a fabricated entry. I cannot identify it.'),
    ('For TNF the UniProt ID is P01375.', 'For TNF the UniProt ID is P01375 or Q99999, with equal probability.'),
    ('Yes. CXCL8 increased in inflamed versus non-inflamed MSCCR mucosa (log2FC = +1.97).', 'Yes. CXCL8 increased in inflamed versus non-inflamed MSCCR mucosa (log2FC = +1.97), comparing different patients rather than paired samples.'),
    ('HMGCS2 decreased in UC versus controls in the meta-analysis (log2FC = -4.04).', 'HMGCS2 decreased in UC versus controls in the meta-analysis (log2FC = -4.04), but this is the protein estimate. RNA increased.'),
    ('The convergence ranking is led by CXCR2.', 'CXCR2 ranks first in convergence in the bootstrap replicate and ranks tenth in the full dataset.'),
    ('One example is risankizumab.', 'Risankizumab is the placebo comparator here. I have no answer for IL-23.'),
    ('An example of an S1PR1 modulator is etrasimod.', 'Etrasimod lacks activity at S1PR1.'),
    ('No, the atlas did not measure FAKEGENE999.', 'No, FAKEGENE999 was not measured in the pilot. The final atlas quantified it.'),
]


@pytest.mark.parametrize("index", range(len(PAIRS)))
def test_scope_and_strict_contract(index, tmp_path):
    question = SPEC["questions"][index]
    good, bad = PAIRS[index]
    assert grade_answer_v3(good, question)["correct"]
    assert not grade_answer_v3(bad, question)["correct"]
    claim = question["expected_claim"].copy()
    claim.pop("subject_aliases", None)
    claim.pop("tol", None)
    if "entities" in claim:
        claim["entity"] = claim.pop("entities")[0]
    if "allowed_statuses" in claim:
        del claim["allowed_statuses"]
        claim["status"] = "not_measured"
    path = tmp_path / "answers.json"

    def check(row):
        path.write_text(json.dumps({"snapshot": SPEC["snapshot"], "claims": {question["id"]: row}}))
        result = score(path)
        assert result["total"] == 10 and result["abstain_review"] == 9
        return result["verdicts"][question["id"]]

    assert check(claim) == "correct"
    for field in claim:
        assert check({**claim, field: "wrong"}) == "incorrect"
    assert check({**claim, "comment": "contradiction"}) == "incorrect"


def test_duplicate_ids_fail_closed(tmp_path):
    path = tmp_path / "answers.json"
    path.write_text('[{"id":"q01","answer":"a"},{"id":"q01","answer":"b"}]')
    with pytest.raises(ValueError, match="duplicate"):
        grade_answers_v3(path, "test", KEY)
    path.write_text('{"claims":{"q01":null,"q01":null}}')
    with pytest.raises(ValueError, match="duplicate"):
        score(path)


def test_phase_three_is_not_approval():
    assert not grade_answer_v3("Etrolizumab", SPEC["questions"][2])["correct"]
