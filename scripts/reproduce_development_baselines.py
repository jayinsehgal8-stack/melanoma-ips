#!/usr/bin/env python3
"""Reconstruct Hugo/Gide/Liu original IPS pillars and export aggregate-only QC.

Input expression, gene definitions and archived patient-level reference scores
must be obtained separately. No patient-level scores or IDs are written.
Riaz uses a separately documented source sensitivity, not this baseline gate.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit_baselines import audit

ALIASES = {'IARS': 'IARS1', 'DARS': 'DARS1', 'SDPR': 'CAVIN2'}


def aggregate(cohort, frame, genes, reference, *, tolerance=1e-8, source, notes=''):
    """Aggregate the private patient-level audit into one identifier-free row."""
    if not (np.isfinite(tolerance) and tolerance > 0):
        raise ValueError('Tolerance must be finite and positive')
    rows = list(audit(cohort, frame, genes, reference, 'direct-log2', ALIASES, source, notes))
    expected = int(reference.cohort.eq(cohort).sum())
    if len(rows) != expected or expected == 0:
        raise ValueError('Reference patient count is missing or inconsistent')
    errors = np.array([[row['max_pillar_abs_error'], row['S_plus_abs_error']] for row in rows])
    matched = np.isfinite(errors).all(axis=1) & (errors <= tolerance).all(axis=1)
    meta = rows[0]
    return {
        'cohort': cohort, 'n_reference_patients': expected, 'n_scored_patients': int(np.isfinite(errors).all(axis=1).sum()),
        'n_matching_all_four_pillars_and_Splus': int(matched.sum()),
        'absolute_tolerance': tolerance,
        'max_pillar_abs_error': float(np.nanmax(errors[:, 0])) if np.isfinite(errors[:, 0]).any() else np.nan,
        'max_Splus_abs_error': float(np.nanmax(errors[:, 1])) if np.isfinite(errors[:, 1]).any() else np.nan,
        'n_expression_rows_in_standardization': int(meta['gene_universe']),
        'missing_ips_genes': meta['missing_ips_genes'],
        'max_CP_minus_gene_contributions_abs': float(meta['CP_gene_sum_max_abs']),
        'source_processing': source,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('hugo_fpkm', 'gide_counts', 'liu_expression', 'genes', 'reference', 'output'):
        p.add_argument('--' + name.replace('_', '-'), type=Path, required=True)
    p.add_argument('--tolerance', type=float, default=1e-8)
    args = p.parse_args()
    g = pd.read_csv(args.genes, sep='\t')
    ref = pd.read_csv(args.reference)
    if g.GENE.nunique() != 160 or g.NAME.nunique() != 26:
        raise ValueError('Expected 160 IPS genes and 26 feature groups')
    hugo = pd.read_excel(args.hugo_fpkm).set_index('Gene')
    if hugo.index.has_duplicates:
        raise ValueError('Hugo expression genes must be unique')
    hugo = hugo.div(hugo.sum(axis=0), axis=1) * 1e6
    hugo.columns = hugo.columns.str.replace('.baseline', '', regex=False)
    if not {'Pt27A', 'Pt27B'}.issubset(hugo.columns):
        raise ValueError('Hugo Pt27 biopsy columns are missing')
    hugo['Pt27'] = hugo[['Pt27A', 'Pt27B']].mean(axis=1)
    gide = pd.read_csv(args.gide_counts, sep='\t').set_index('Gene').iloc[:, 2:]
    gide = gide.groupby(level=0).mean()
    gide.columns = gide.columns.str.replace('_PRE', '', regex=False)
    liu = pd.read_csv(args.liu_expression, sep='\t', index_col=0).T
    rows = [
        aggregate('Hugo', hugo, g, ref, tolerance=args.tolerance,
                  source='author FPKM > per-biopsy TPM > duplicate-biopsy mean TPM > log2(TPM+1)'),
        aggregate('Gide', gide, g, ref, tolerance=args.tolerance,
                  source='author normalized counts > duplicate-gene mean > log2(expression+1)'),
        aggregate('Liu', liu, g, ref, tolerance=args.tolerance,
                  source='author matrix > log2(expression+1)'),
    ]
    summary = pd.DataFrame(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.output, index=False)
    print(summary[['cohort', 'n_reference_patients', 'n_matching_all_four_pillars_and_Splus',
                   'max_pillar_abs_error']].to_string(index=False))
    if (summary.n_matching_all_four_pillars_and_Splus != summary.n_reference_patients).any():
        raise SystemExit('Baseline verification failed; aggregate report written for inspection')


if __name__ == '__main__':
    main()
