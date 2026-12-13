"""Validate the newly specified association statistics without patient records."""
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from recompute_cp_gene_associations import holm, permuted_spearman_p  # noqa: E402


def test_holm_adjustment_is_monotone_and_family_wide():
    np.testing.assert_allclose(holm(np.array([.04, .01, .03, 1.])), [.09, .04, .09, 1.])
    with pytest.raises(ValueError, match='finite p-values'):
        holm(np.array([0.1, np.nan]))


def test_spearman_permutation_uses_binary_midrank_ties_and_fixed_seed():
    y = np.array([0, 0, 1, 1])
    values = np.array([[1., 4.], [2., 3.], [3., 2.], [4., 1.]])
    a = permuted_spearman_p(values, y, iterations=10000, seed=44)
    b = permuted_spearman_p(values, y, iterations=10000, seed=44)
    np.testing.assert_array_equal(a, b)
    np.testing.assert_allclose(a[0], a[1], atol=0, rtol=0)
    # Two of six possible two-positive assignments are as extreme as observed.
    assert abs(a[0] - 1/3) < .02
    tied = np.array([[1.], [1.], [2.], [2.]])
    assert abs(permuted_spearman_p(tied, y, iterations=10000, seed=44)[0] - 1/3) < .02
    with pytest.raises(ValueError, match='positive iteration count'):
        permuted_spearman_p(values, y, iterations=0, seed=1)
