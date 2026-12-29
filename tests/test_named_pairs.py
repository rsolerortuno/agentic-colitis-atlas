import pandas as pd
import pytest
from ucatlas.expression import paired


def test_aligns_named_patients_and_rejects_mismatches():
    a = ["p1|A", "p2|A", "p3|A"]
    b = ["p1|B", "p2|B", "p3|B"]
    x = pd.DataFrame([[2., 4., 8., 1., 2., 5.]], columns=a + b)
    pd.testing.assert_frame_equal(paired(x, a, b), paired(x, a, b[::-1]))
    with pytest.raises(ValueError):
        paired(x, a, b[:1])
    with pytest.raises(ValueError):
        paired(x, a, [b[0], b[0], b[2]])
