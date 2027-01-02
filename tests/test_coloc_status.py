import pandas as pd
import pytest
from ucatlas.coloc_status import decisions, recorded


def test_coloc_missing_zero_thresholds_and_eligibility():
    df = pd.DataFrame(dict(q=[.01]*5+[.05, None],
                           coloc_h4=[None,0,.8,None,.2,1,1],
                           coloc_clpp=[None,None,None,.01,.009,1,1]),
                      index=range(3,10))
    result = decisions(df, .05)
    assert result.index.equals(df.index)
    assert result.tolist() == [None,False,True,True,False,None,None]
    df["colocalises"] = [False,False,True,True,False,None,None]
    assert [recorded(x) for x in df.itertuples()] == result.tolist()
    df.loc[3,"coloc_clpp"] = 1.1
    with pytest.raises(ValueError):
        decisions(df, .05)
