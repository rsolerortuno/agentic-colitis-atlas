"""B16: the ablation of the colitis target profile. The result needs the data; the reading rule fixed before it is tested here."""
from ucatlas import target_ablation as ta


def test_the_reading_rule_is_the_one_written_before_the_computation():
    assert ta.reading([0.01, 0.09]) == "carries the result"
    assert ta.reading([-0.02, 0.09]) == "not detectable"
    assert ta.reading([-0.09, -0.01]) == "removing it raises the average precision"
    assert ta.reading([0.0, 0.05]) == "not detectable"                          # an interval that touches 0 does not exclude it
