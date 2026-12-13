#!/usr/bin/env python3
"""Audit the public IPS Python package against saved source-expression pillars.

Reads locally obtained study expression, the original IPS gene definitions,
and saved historical pillars; writes cohort-level diagnostics only.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from melanoma_ips.ips import (ips_display_score, resolve_gene_symbol,
                              score_pillars, validate_reference_definition)


def load_expression(args):
    hugo = pd.read_excel(args.hugo_fpkm).set_index('Gene')
    hugo = hugo.div(hugo.sum(axis=0), axis=1) * 1e6
    hugo.columns = hugo.columns.str.replace('.baseline', '', regex=False)
    hugo['Pt27'] = hugo[['Pt27A', 'Pt27B']].mean(axis=1)
    gide = pd.read_csv(args.gide_counts, sep='\t').set_index('Gene').iloc[:, 2:]
    gide = gide.groupby(level=0).mean()
    gide.columns = gide.columns.str.replace('_PRE', '', regex=False)
    liu = pd.read_csv(args.liu_expression, sep='\t', index_col=0).T
    return {'Hugo': hugo, 'Gide': gide, 'Liu': liu}


def verify(frames, genes, reference, *, tolerance=1e-8):
    validate_reference_definition(genes)
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError('Absolute tolerance must be finite and positive')
    results = []
    for cohort in ('Hugo', 'Gide', 'Liu'):
        rr = reference.loc[reference.cohort.eq(cohort)].set_index('patient')
        if rr.empty or rr.index.has_duplicates or not set(rr.index).issubset(frames[cohort].columns):
            raise ValueError(f'{cohort}: missing or repeated saved patients')
        # Corrected source processing uses TPM for Hugo and the author-supplied
        # representation for Gide and Liu before taking log2(expression+1).
        expr = np.log2(frames[cohort].loc[:, rr.index].apply(pd.to_numeric) + 1)
        pillars = score_pillars(expr, genes)
        raw = pillars.sum(axis=1)
        targets = rr[['MHC', 'CP', 'EC', 'SC', 'original_IPS_rawAZ']]
        errors = np.abs(np.column_stack([pillars.to_numpy(), raw.to_numpy()]) - targets.to_numpy())
        matched = (errors <= tolerance).all(axis=1)
        symbols = set(expr.index.astype(str))
        alias_use = sorted(f'{gene}->{target}' for gene in genes.GENE.unique()
                           if (target := resolve_gene_symbol(gene, symbols)) is not None and gene != target)
        results.append({
            'cohort': cohort, 'n_reference_patients': len(rr),
            'n_matching_all_four_pillars_and_raw_Splus': int(matched.sum()),
            'absolute_tolerance': tolerance,
            'max_pillar_abs_error': float(errors[:, :4].max()),
            'max_raw_Splus_abs_error': float(errors[:, 4].max()),
            'n_standardization_rows': int(expr.shape[0]),
            'alias_fallback_used': ';'.join(alias_use),
            'n_distinct_discrete_IPS_display_scores': int(ips_display_score(raw).nunique()),
        })
    return pd.DataFrame(results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('hugo_fpkm', 'gide_counts', 'liu_expression', 'genes', 'reference', 'output'):
        p.add_argument('--'+name.replace('_', '-'), type=Path, required=True)
    args = p.parse_args()
    genes = pd.read_csv(args.genes, sep='\t')
    reference = pd.read_csv(args.reference)
    result = verify(load_expression(args), genes, reference)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output, index=False)
    print(result.to_string(index=False))
    if not (result.n_matching_all_four_pillars_and_raw_Splus == result.n_reference_patients).all():
        raise SystemExit('Python package did not match all saved patient-level IPS pillars')


if __name__ == '__main__':
    main()
