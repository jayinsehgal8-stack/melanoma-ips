import numpy as np
import pytest

from melanoma_ips.statistics import (
    binary_auroc,
    paired_auc_bootstrap,
    paired_auc_difference,
    pair_ranking_decomposition,
)


def test_auroc_matches_pairwise_ranking_with_ties():
    labels = [1, 1, 0, 0]
    assert binary_auroc(labels, [0.9, 0.5, 0.5, 0.1]) == pytest.approx(0.875)
    assert binary_auroc([0, 1], [2, 2]) == pytest.approx(0.5)


def test_paired_difference_and_ranking_decomposition_agree():
    labels = [1, 1, 0, 0]
    a = [0.9, 0.2, 0.8, 0.1]
    b = [0.2, 0.9, 0.8, 0.1]
    result = pair_ranking_decomposition(labels, a, b)
    assert result["total_pairs"] == 4
    assert result["a_better_pairs"] == 1
    assert result["b_better_pairs"] == 1
    assert result["equal_pairs"] == 2
    assert result["auroc_difference"] == pytest.approx(paired_auc_difference(labels, a, b))


def test_stratified_paired_bootstrap_is_reproducible():
    labels = [1, 1, 1, 0, 0, 0]
    a = [0.8, 0.7, 0.4, 0.6, 0.3, 0.2]
    b = [0.7, 0.6, 0.5, 0.4, 0.3, 0.2]
    first = paired_auc_bootstrap(labels, a, b, n_bootstrap=200, seed=19)
    second = paired_auc_bootstrap(labels, a, b, n_bootstrap=200, seed=19)
    assert first == second
    assert first["ci_lower"] <= first["auroc_difference"] <= first["ci_upper"]
    assert first["n_bootstrap"] == 200


@pytest.mark.parametrize(
    "labels,scores",
    [([1, 1], [0.2, 0.3]), ([1, 0], [0.2, np.nan]), ([1, 2], [0.2, 0.3])],
)
def test_auroc_rejects_invalid_inputs(labels, scores):
    with pytest.raises(ValueError):
        binary_auroc(labels, scores)


def test_bootstrap_rejects_invalid_settings():
    with pytest.raises(ValueError):
        paired_auc_bootstrap([1, 0], [1, 0], [0, 1], n_bootstrap=0)
    with pytest.raises(ValueError):
        paired_auc_bootstrap([1, 0], [1, 0], [0, 1], confidence=1)
