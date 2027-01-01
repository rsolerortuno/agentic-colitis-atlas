import pandas as pd
import pytest
from ucatlas.observed_scores import alternatives


def test_available_zero_and_missing():
    x = pd.DataFrame({"a": [0., 1., 1.], "b": [0., 0., 1.]})
    m = pd.DataFrame({"a": [True, True, False], "b": [True, False, False]})
    r = alternatives(x, m, {"a": 1, "b": 2})
    assert r.complete_only[0] == 0
    assert pd.isna(r.complete_only[1]) and r.adjusted[1] == 3
    assert pd.isna(r.adjusted[2]) and pd.isna(r.measured_sum[2])
    with pytest.raises(ValueError):
        alternatives(x, m.iloc[::-1], {"a": 1, "b": 2})


def test_unmeasured_cell_attribution():
    from ucatlas.discovery import status
    assert status(dict(composition=None, neutrophil_directed=pd.NA)) == "insufficient cell attribution"
