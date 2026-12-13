"""Check prior-report comparisons fail closed when a point estimate changes."""
import sys
from pathlib import Path

import pytest
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from compare_prior_perturbations import compare  # noqa: E402


def test_prior_comparison_checks_200_keys_and_detects_numeric_changes():
    current = pd.read_csv(ROOT / 'results/tables/gene_perturbations_five_cohorts.csv')
    prior = current.loc[current.cohort.ne('Riaz')].rename(columns={
        'pairs_unchanged_vs_Splus': 'pairs_tied_vs_Splus',
        'pairs_unchanged_vs_S0': 'pairs_tied_vs_S0',
    }).copy()
    comparison = compare(current, prior)
    assert comparison.matched_perturbations.sum() == 200
    assert comparison.point_and_pair_counts_match.all()

    changed = prior.copy()
    changed.loc[changed.index[0], 'modified_AUROC'] += 0.001
    comparison = compare(current, changed)
    assert not comparison.point_and_pair_counts_match.all()
    assert comparison.max_abs_AUROC_or_delta_difference.max() >= 0.001 - 1e-12

    with pytest.raises(ValueError, match='Duplicate'):
        compare(current, pd.concat([prior, prior.iloc[[0]]], ignore_index=True))
