import numpy as np
import pytest
from ucatlas.sc_neutrophil import aggregate


def test_sparse_counts_match_full_expansion():
    rng = np.random.default_rng(77)
    codes = rng.integers(0, 7, 91)
    counts = rng.integers(0, 7, len(codes))
    p = np.r_[0, counts.cumsum()]
    i = rng.integers(0, 11, p[-1])
    x = rng.integers(1, 200, p[-1]).astype(float)
    cols = np.repeat(np.arange(len(codes)), counts)
    idx = i * 7 + codes[cols]
    weights = x * (1e4 / np.bincount(cols, weights=x)[cols])
    for batch in (1, 8, 200):
        sums, n = aggregate(i, p, x, codes, 11, 7, batch)
        np.testing.assert_array_equal(sums, np.bincount(idx, weights=weights, minlength=77))
        np.testing.assert_array_equal(n, np.bincount(idx, minlength=77))
    with pytest.raises(ValueError):
        aggregate(i, p[:-1], x, codes, 11, 7)
