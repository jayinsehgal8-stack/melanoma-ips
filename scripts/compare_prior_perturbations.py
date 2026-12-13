#!/usr/bin/env python3
"""Audit new source-derived CP perturbations against an earlier aggregate CSV.

This comparison is a consistency check, never a substitute for computing the
new estimates from patient-level expression and response records.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

COHORTS = ('Hugo', 'Gide', 'Liu', 'PUCH', 'PUCH_alt_sensitivity')
METRICS = ('Splus_AUROC', 'S0_AUROC', 'modified_AUROC',
           'delta_AUROC_vs_Splus', 'delta_AUROC_vs_S0')
PAIR_METRICS = ('pairs_improved_vs_Splus', 'pairs_worsened_vs_Splus',
                'pairs_unchanged_vs_Splus', 'pairs_improved_vs_S0',
                'pairs_worsened_vs_S0', 'pairs_unchanged_vs_S0')
INTERVALS = ('delta_vs_Splus_CI95_low', 'delta_vs_Splus_CI95_high',
             'delta_vs_S0_CI95_low', 'delta_vs_S0_CI95_high')
KEY = ['cohort', 'gene', 'modification']


def compare(current: pd.DataFrame, prior: pd.DataFrame, tolerance: float = 1e-10) -> pd.DataFrame:
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError('Tolerance must be finite and nonnegative')
    if current.duplicated(KEY).any() or prior.duplicated(KEY).any():
        raise ValueError('Duplicate cohort/gene/modification keys')
    new = current.loc[current.cohort.isin(COHORTS)].copy()
    if len(new) != 200 or not new.groupby('cohort').size().eq(40).all():
        raise ValueError('Expected 40 source-derived rows for each of five cohort/representation groups')
    old = prior.loc[prior.cohort.isin(COHORTS)].copy()
    # The historical file calls unchanged ranking transitions "tied".
    old = old.rename(columns={'pairs_tied_vs_Splus': 'pairs_unchanged_vs_Splus',
                              'pairs_tied_vs_S0': 'pairs_unchanged_vs_S0'})
    relevant = KEY + list(METRICS) + list(PAIR_METRICS) + list(INTERVALS)
    overlap = new[relevant].merge(old[relevant], on=KEY, how='left',
                                  validate='one_to_one', suffixes=('_new', '_prior'), indicator=True)
    if len(overlap) != 200 or not overlap['_merge'].eq('both').all():
        raise ValueError('Earlier analysis lacks a new cohort/gene/modification key')
    results = []
    for cohort in COHORTS:
        rows = overlap.loc[overlap.cohort.eq(cohort)]
        differences = {}
        for metric in METRICS + PAIR_METRICS + INTERVALS:
            left = rows[metric + '_new'].to_numpy(dtype=float)
            right = rows[metric + '_prior'].to_numpy(dtype=float)
            if not np.isfinite(left).all() or not np.isfinite(right).all():
                raise ValueError(f'{cohort}: missing or nonfinite {metric}')
            differences[metric] = float(np.max(np.abs(left - right)))
        row = {
            'cohort': cohort, 'matched_perturbations': len(rows),
            'max_abs_AUROC_or_delta_difference': max(differences[k] for k in METRICS),
            'max_abs_pair_count_difference': max(differences[k] for k in PAIR_METRICS),
            'max_abs_bootstrap_CI_limit_difference': max(differences[k] for k in INTERVALS),
            'point_and_pair_counts_match': max(differences[k] for k in METRICS + PAIR_METRICS) <= tolerance,
            'point_tolerance': tolerance,
            'bootstrap_interval_note': 'new paired class-stratified draws, seed 20261207; bounds need not match',
        }
        results.append(row)
    return pd.DataFrame(results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--current', type=Path, required=True)
    p.add_argument('--prior', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--tolerance', type=float, default=1e-10)
    args = p.parse_args()
    new = pd.read_csv(args.current)
    earlier = pd.read_csv(args.prior)
    result = compare(new, earlier, tolerance=args.tolerance)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output, index=False)
    print(result[['cohort', 'matched_perturbations', 'max_abs_AUROC_or_delta_difference',
                  'max_abs_pair_count_difference', 'max_abs_bootstrap_CI_limit_difference']].to_string(index=False))
    if not result.point_and_pair_counts_match.all():
        raise SystemExit('Aggregate comparison failed: investigate differences before release')


if __name__ == '__main__':
    main()
