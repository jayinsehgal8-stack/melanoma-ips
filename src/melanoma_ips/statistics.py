"""Small, auditable statistics helpers for paired IPS comparisons.

These functions operate on supplied score vectors. They do not reproduce any
cohort-specific preprocessing or manuscript result by themselves.
"""
from __future__ import annotations

from math import erfc, sqrt
from statistics import NormalDist

import numpy as np


def _validated_binary_inputs(y_true, scores) -> tuple[np.ndarray, np.ndarray]:
    labels = np.asarray(y_true)
    values = np.asarray(scores, dtype=float)
    if labels.ndim != 1 or values.ndim != 1 or labels.size != values.size:
        raise ValueError("Labels and scores must be one-dimensional and equally sized")
    if labels.size == 0 or not np.isin(labels, (0, 1, False, True)).all():
        raise ValueError("Labels must contain only binary values 0 and 1")
    labels = labels.astype(np.int8)
    if np.unique(labels).size != 2:
        raise ValueError("Both outcome classes must be present")
    if not np.isfinite(values).all():
        raise ValueError("Scores must be finite")
    return labels, values


def binary_auroc(y_true, scores) -> float:
    """Compute binary AUROC as the positive-negative pairwise ranking rate.

    Tied positive-negative scores contribute one half. Labels must be encoded
    as 0/1 (or booleans), and higher scores must indicate the positive class.
    """
    labels, values = _validated_binary_inputs(y_true, scores)
    positive = values[labels == 1]
    negative = values[labels == 0]
    comparisons = positive[:, None] - negative[None, :]
    return float((np.count_nonzero(comparisons > 0) + 0.5 * np.count_nonzero(comparisons == 0)) / comparisons.size)


def paired_auc_difference(y_true, scores_a, scores_b) -> float:
    """Return AUROC(A) - AUROC(B) on the same patients."""
    labels_a, a = _validated_binary_inputs(y_true, scores_a)
    labels_b, b = _validated_binary_inputs(y_true, scores_b)
    if not np.array_equal(labels_a, labels_b) or a.size != b.size:
        raise ValueError("Paired score vectors must use identical labels and patients")
    return binary_auroc(labels_a, a) - binary_auroc(labels_b, b)


def paired_delong(y_true, scores_a, scores_b, *, confidence: float = 0.95) -> dict[str, float]:
    """Paired DeLong normal-approximation CI and two-sided p-value for AUROC(A)-AUROC(B).

    Uses positive and negative placement values for the two correlated ROC
    estimates. Both outcome classes need at least two observations to estimate
    the placement variances. This is an asymptotic test, not a replacement for
    prespecified multiplicity control or external validation.
    """
    labels, a = _validated_binary_inputs(y_true, scores_a)
    labels_b, b = _validated_binary_inputs(y_true, scores_b)
    if not np.array_equal(labels, labels_b) or a.size != b.size:
        raise ValueError("Paired score vectors must use identical labels and patients")
    positive = labels == 1
    if positive.sum() < 2 or (~positive).sum() < 2:
        raise ValueError("DeLong inference requires at least two observations per class")
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between 0 and 1")

    def placements(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        margins = values[positive, None] - values[~positive][None, :]
        credit = (margins > 0).astype(float) + 0.5 * (margins == 0)
        return credit.mean(axis=1), credit.mean(axis=0)

    a_pos, a_neg = placements(a)
    b_pos, b_neg = placements(b)
    delta = float(a_pos.mean() - b_pos.mean())
    variance = float(
        np.var(a_pos - b_pos, ddof=1) / positive.sum()
        + np.var(a_neg - b_neg, ddof=1) / (~positive).sum()
    )
    se = sqrt(max(variance, 0.0))
    zcrit = NormalDist().inv_cdf((1 + confidence) / 2)
    if se == 0:
        z_score = float("inf") if delta != 0 else 0.0
        p_value = 0.0 if delta != 0 else 1.0
    else:
        z_score = delta / se
        p_value = erfc(abs(z_score) / sqrt(2))
    return {
        "auroc_difference": delta,
        "standard_error": se,
        "ci_lower": delta - zcrit * se,
        "ci_upper": delta + zcrit * se,
        "z_score": z_score,
        "p_value": p_value,
        "confidence": float(confidence),
    }


def pair_ranking_decomposition(y_true, scores_a, scores_b) -> dict[str, float | int]:
    """Decompose a paired AUROC difference over positive-negative pairs.

    Returns how many pairs have higher, lower, or equal ranking contribution
    under A versus B. Ties contribute 0.5 to AUROC, so advantage totals retain
    fractional credit and exactly decompose the overall AUROC difference.
    """
    labels, a = _validated_binary_inputs(y_true, scores_a)
    labels_b, b = _validated_binary_inputs(y_true, scores_b)
    if not np.array_equal(labels, labels_b) or a.size != b.size:
        raise ValueError("Paired score vectors must use identical labels and patients")
    pos = labels == 1
    a_margin = a[pos, None] - a[~pos][None, :]
    b_margin = b[pos, None] - b[~pos][None, :]

    def contribution(margin: np.ndarray) -> np.ndarray:
        return (margin > 0).astype(float) + 0.5 * (margin == 0)

    delta = contribution(a_margin) - contribution(b_margin)
    higher = int(np.count_nonzero(delta > 0))
    lower = int(np.count_nonzero(delta < 0))
    equal = int(np.count_nonzero(delta == 0))
    return {
        "a_better_pairs": higher,
        "b_better_pairs": lower,
        "equal_pairs": equal,
        "total_pairs": int(delta.size),
        "a_pair_credit_advantage": float(delta[delta > 0].sum()),
        "b_pair_credit_advantage": float(-delta[delta < 0].sum()),
        "auroc_difference": float(delta.mean()),
    }


def paired_auc_bootstrap(
    y_true,
    scores_a,
    scores_b,
    *,
    n_bootstrap: int = 2000,
    confidence: float = 0.95,
    seed: int = 0,
) -> dict[str, float | int]:
    """Estimate a paired AUROC difference and percentile CI by stratified bootstrap.

    Positive and negative patients are resampled separately, preserving class
    counts and pairing both score vectors on every replicate. This helper is
    intended for exploratory uncertainty summaries, not confirmatory inference.
    """
    labels, a = _validated_binary_inputs(y_true, scores_a)
    labels_b, b = _validated_binary_inputs(y_true, scores_b)
    if not np.array_equal(labels, labels_b) or a.size != b.size:
        raise ValueError("Paired score vectors must use identical labels and patients")
    if not isinstance(n_bootstrap, (int, np.integer)) or n_bootstrap < 1:
        raise ValueError("n_bootstrap must be a positive integer")
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between 0 and 1")

    positive = np.flatnonzero(labels == 1)
    negative = np.flatnonzero(labels == 0)
    rng = np.random.default_rng(seed)
    differences = np.empty(n_bootstrap, dtype=float)
    for i in range(n_bootstrap):
        sampled = np.concatenate((
            rng.choice(positive, size=positive.size, replace=True),
            rng.choice(negative, size=negative.size, replace=True),
        ))
        boot_labels = labels[sampled]
        differences[i] = paired_auc_difference(boot_labels, a[sampled], b[sampled])

    tail = (1 - confidence) / 2
    lower, upper = np.quantile(differences, [tail, 1 - tail])
    return {
        "auroc_difference": paired_auc_difference(labels, a, b),
        "ci_lower": float(lower),
        "ci_upper": float(upper),
        "confidence": float(confidence),
        "n_bootstrap": int(n_bootstrap),
        "seed": int(seed),
    }
