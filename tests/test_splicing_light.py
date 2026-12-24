"""B15: the colon splicing estimates (sQTL, tuQTL) are a sentence in the genetics light, never its colour."""
import pandas as pd

from ucatlas import validation_shortlist as V

SPL = [("colon sQTL", 0.19, 8e-4, False), ("colon tuQTL", -0.2, 0.2, None)]
CASES = ([], [("plasma", 0.4, 0.3)], [("plasma", 0.4, 0.3), ("colon", -0.1, 0.9)], [("colon", 0.3, 1e-4)], [("colon", -0.3, 1e-4)], [("plasma", 0.2, 0.01), ("colon", -0.3, 1e-4)])


def test_a_splicing_estimate_never_changes_the_colour_and_is_always_written():
    for mrs in CASES:
        without, with_ = V._genetics_light(mrs, []), V._genetics_light(mrs, SPL)
        assert with_[0] == without[0]
        assert with_[1].startswith(without[1])
        assert "colon sQTL OR 1.21 per SD (q 8.0e-04, no colocalisation)" in with_[1] and "does not set the colour" in with_[1]
        assert "tuQTL" not in with_[1]                      # q 0.2 is not significant: no sentence for it
        assert "splicing" not in without[1]


def test_the_texts_name_the_layers_that_were_tested():
    assert V._genetics_light([("plasma", 0.4, 0.3)], []) == ("amber", "tested in plasma, no causal effect (scores 0)")
    assert V._genetics_light([("plasma", 0.4, 0.3), ("colon", 0.1, 0.5)], [])[1] == "tested in plasma and colon, no causal effect (scores 0)"
    assert V._genetics_light([], []) == ("grey", "no genetic instrument in plasma or colon tissue")
    # a gene with a splicing estimate and no instrument in the layers that set the colour is grey, and says what it has
    col, txt = V._genetics_light([], SPL)
    assert col == "grey" and txt.startswith("no genetic instrument in plasma or colon tissue; splicing estimate: colon sQTL")


def test_the_colour_rule_is_the_v3_rule():
    assert V._genetics_light([("colon", 0.3, 1e-4)], [])[0] == "green"          # genetically higher level raises risk: supports inhibition
    assert V._genetics_light([("colon", -0.3, 1e-4)], [])[0] == "red"
    assert V._genetics_light([("plasma", -0.3, 1e-4), ("colon", 0.3, 1e-4)], [])[0] == "green"


def test_the_note_has_at_most_two_estimates_smallest_q_first_and_says_when_colocalisation_was_not_tested():
    rows = [("colon sQTL", 0.1, 0.04, True), ("colon tuQTL", 0.2, 1e-6, None), ("colon sQTL", 0.3, 1e-3, False), ("colon sQTL", 0.4, 0.5, True)]
    note = V._splicing_note(rows)
    assert note.count(" OR ") == 2 and note.index("1.0e-06") < note.index("1.0e-03") and "colocalisation not tested" in note
    assert V._splicing_note([("colon sQTL", 0.1, 0.5, True)]) == "" and V._splicing_note([]) == ""


def test_the_splicing_rows_come_from_the_two_layers_and_tolerate_a_missing_file(tmp_path, monkeypatch):
    pd.DataFrame({"gene": ["A", "B"], "beta": [0.1, -0.2], "q": [0.01, 0.9], "colocalises": [True, None]}).to_parquet(tmp_path / "qtl_colon_sqtl.parquet")
    monkeypatch.setattr(V, "PROCESSED", tmp_path)                                  # the tuQTL file does not exist here
    rows = V._splicing_rows()
    assert rows == {"A": [("colon sQTL", 0.1, 0.01, True)], "B": [("colon sQTL", -0.2, 0.9, None)]}
