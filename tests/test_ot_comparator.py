"""B16: the Open Targets comparator of colitis. The result needs the data; these tests fix what is written before it: the labels and the columns."""
from ucatlas import ot_comparator as oc


def test_the_overall_score_is_labelled_circular_and_the_genetic_one_is_not_an_independent_resource():
    assert "circular" in oc.C1 and "known drugs" in oc.C1
    assert "stream" in oc.LABEL and "post hoc" in oc.LABEL
    assert oc.SCORES[oc.C1] == "ot_score" and oc.SCORES[oc.C2] == "ot_genetic"


def test_describe_counts_the_genes_with_a_record_and_the_distinct_scores():
    d = oc.describe([0, 0, 0.5, 0.5, 0.9])
    assert d == {"genes_with_a_record": 3, "distinct_scores": 3, "genes": 5}
