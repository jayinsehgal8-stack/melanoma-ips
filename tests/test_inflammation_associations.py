"""Synthetic checks for the fixed 40-test checkpoint/marker screen."""
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from recompute_inflammation_associations import benjamini_hochberg,correlation_permutation_p  # noqa: E402


def test_bh_adjustment_handles_ties_and_multiplicity():
    np.testing.assert_allclose(benjamini_hochberg(np.array([.03,1.,.01,.02])),[.04,1.,.04,.04])
    np.testing.assert_allclose(benjamini_hochberg(np.array([.01,.01,.9])),[.015,.015,.9])
    with pytest.raises(ValueError,match='finite p-values'):
        benjamini_hochberg(np.array([.01,np.nan]))


def test_permutation_detects_monotone_and_independent_pairs_with_fixed_seed():
    n=12
    x=np.column_stack([np.arange(n),np.arange(n)[::-1],np.arange(n)%3,np.arange(n)%2]).astype(float)
    m=np.column_stack([np.arange(n),np.roll(np.arange(n),3)]).astype(float)
    a=correlation_permutation_p(x,m,iterations=10000,seed=6)
    b=correlation_permutation_p(x,m,iterations=10000,seed=6)
    np.testing.assert_array_equal(a,b)
    assert a.shape==(4,2)
    assert a[0,0]==a[1,0]  # reversing ranks changes sign, not two-sided p-value
    assert a[0,0]<.001
    with pytest.raises(ValueError,match='positive permutation count'):
        correlation_permutation_p(x,m,iterations=0,seed=6)
