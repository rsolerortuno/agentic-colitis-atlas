import pandas as pd
import pytest
from ucatlas.alphagenome_uc import _weighted


def rows():
    return pd.DataFrame(dict(locus=[1, 1], gene=["A", "A"], pip=[.1, .6],
                             variant=["x", "y"], rsid=["rx", "ry"], risk_sign=[-1, 1],
                             score=[float("nan"), float("nan")]))


def test_missing_is_unknown():
    r = _weighted(rows(), ["score"]).iloc[0]
    assert pd.isna(r.score) and pd.isna(r.top_variant)
    assert r.covered_pip == 0 and r.n_observed == 0


def test_partial_is_conditional_and_zero_is_measured():
    r = _weighted(rows().assign(score=[2., None]), ["score"]).iloc[0]
    assert r.score == -2 and r.top_variant == "x"
    assert r.covered_pip == .1 and r.n_observed == 1
    assert _weighted(rows().assign(score=0.), ["score"]).iloc[0].score == 0


def test_invalid_weight_or_duplicate():
    for frame in [rows().assign(pip=-1), rows().assign(variant="x")]:
        with pytest.raises(ValueError):
            _weighted(frame, ["score"])

def test_conflicting_symbols_are_not_double_counted():
    from ucatlas.alphagenome_uc import _exclude_ambiguous
    data = rows().assign(score=[2., 4.])
    dup = pd.concat([data, data.iloc[:1].assign(score=9.)], ignore_index=True)
    r = _weighted(_exclude_ambiguous(dup, ["score"]), ["score"], data).iloc[0]
    assert r.coverage == "partial" and r.n_ambiguous == 1
    assert r.score == 4 and r.top_variant == "y" and r.covered_pip == .6
