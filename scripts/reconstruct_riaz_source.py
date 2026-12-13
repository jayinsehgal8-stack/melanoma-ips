#!/usr/bin/env python3
"""Recreate Riaz source-based sensitivity estimates; never claim historical IPS agreement.

Uses permitted, locally held source files. Writes aggregate outputs and an
anonymous numerical audit only: no patient-level labels or predictions.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from audit_baselines import calculate
from recalculate_perturbations import GENES, MODS, estimates

ALIASES = {'IARS': 'IARS1', 'DARS': 'DARS1', 'SDPR': 'CAVIN2'}
MOD_NAMES = {'S0_plus_original': 'S0_addition', 'S0_plus_reversed': 'S0_reversed_addition'}


def source_reconstruction(expression, mapping, gene_definitions, reference, *, seed=20261207):
    """Return aggregate sensitivity table and diagnostic summary for 49 patients."""
    ref = reference.loc[reference.cohort.eq('Riaz')].copy()
    if len(ref) != 49 or ref.patient.duplicated().any() or ref.response.sum() != 10:
        raise ValueError('Expected 49 unique Riaz patients and 10 responders')
    if expression.shape[0] != 22187 or expression.shape[1] != 109:
        raise ValueError('Expected original hg19 FPKM source dimensions 22,187 x 109')
    ids = expression.index.astype(str)
    if ids.has_duplicates or expression.columns.has_duplicates:
        raise ValueError('Duplicate Entrez or source sample identifiers')
    if not np.isfinite(expression.to_numpy(dtype=float)).all() or (expression.to_numpy() < 0).any():
        raise ValueError('FPKM must be finite and nonnegative')
    gene_info = mapping.loc[mapping['#tax_id'].astype(str).eq('9606')].copy()
    if gene_info.GeneID.astype(str).duplicated().any():
        raise ValueError('Duplicate current Entrez GeneIDs')
    symbols = gene_info.set_index(gene_info.GeneID.astype(str)).Symbol.reindex(ids)
    mapped = symbols.notna().to_numpy()
    if int(mapped.sum()) != 22065:
        raise ValueError('Current map differs from the audited 22,065 IDs')
    if symbols[mapped].duplicated().any():
        raise ValueError('Current annotation contains duplicate symbols: handling undefined')

    pretreatment = [str(c) for c in expression.columns if '_Pre_' in str(c)]
    patient_from_sample = [col.split('_Pre_', 1)[0] for col in pretreatment]
    if len(set(patient_from_sample)) != len(patient_from_sample):
        raise ValueError('Duplicate pretreatment sample assignments')
    sample_by_patient = dict(zip(patient_from_sample, pretreatment))
    if not set(ref.patient.astype(str)).issubset(sample_by_patient):
        raise ValueError('Saved Riaz patient is missing a pretreatment source sample')
    patients = list(ref.patient.astype(str))
    frame = expression.loc[:, [sample_by_patient[p] for p in patients]].copy()
    frame.columns = patients
    # TPM denominator always covers all 22,187 original expression rows.
    tpm_full = frame.div(frame.sum(axis=0), axis=1) * 1e6
    if not np.isfinite(tpm_full.to_numpy()).all():
        raise ValueError('Invalid source TPM conversion')
    row_names = [s if present else f'__unmapped_{i}' for i, (s, present) in enumerate(zip(symbols, mapped))]
    tpm_full.index = row_names
    y = ref.response.to_numpy(dtype=int)
    results = []
    audit = {'n_patients': len(patients), 'n_responders': int(y.sum()),
             'n_entrez_rows': len(frame), 'n_current_mapped_symbols': int(mapped.sum()),
             'n_unmapped_rows': int((~mapped).sum()), 'historical_saved_universe_reported': 20716,
             'saved_score_tolerance': 1e-8,
             'interpretation': 'new source-based sensitivity; historical patient scores not reproduced'}
    for variant, universe in [('primary_all22187', tpm_full),
                              ('sensitivity_mapped_only', tpm_full.iloc[mapped])]:
        pillars, meta, cp = calculate(universe, gene_definitions, patients, 'direct-log2', ALIASES, return_cp=True)
        if meta['CP_gene_sum_max_abs'] > 1e-12:
            raise AssertionError('CP gene sum differs from CP pillar')
        target = ref.set_index('patient').loc[patients, ['MHC','CP','EC','SC','original_IPS_rawAZ']]
        errors = np.abs(pillars[['MHC','CP','EC','SC','S+']].to_numpy() - target.to_numpy())
        audit[variant] = {
            'n_zscore_rows': int(universe.shape[0]),
            'max_pillar_abs_error': float(errors[:, :4].max()),
            'max_Splus_abs_error': float(errors[:, 4].max()),
            'n_patients_matching_all_five': int(np.sum((errors <= 1e-8).all(axis=1))),
            'CP_gene_sum_max_abs': meta['CP_gene_sum_max_abs'],
        }
        splus = pillars['S+'].to_numpy()
        s0 = (pillars.MHC + pillars.EC + pillars.SC).to_numpy()
        scores = {'S+': splus, 'S0': s0}
        for gene in GENES:
            c = cp[gene]
            scores[(gene, 'ablation')] = splus - c
            scores[(gene, 'reversal')] = splus - 2*c
            scores[(gene, 'S0_plus_original')] = s0 + c
            scores[(gene, 'S0_plus_reversed')] = s0 - c
        rng = np.random.default_rng(seed)
        pos = int(y.sum()); neg = len(y)-pos
        bp = np.eye(pos)[rng.integers(pos, size=(10000, pos))].sum(axis=1)
        bn = np.eye(neg)[rng.integers(neg, size=(10000, neg))].sum(axis=1)
        for row in estimates(scores, y, bp, bn):
            row['modification'] = MOD_NAMES.get(row['modification'], row['modification'])
            row.update(cohort='Riaz', reconstruction_variant=variant,
                       validation_status='new_source_reconstruction_historical_baseline_unverified',
                       CP_sum_max_abs=meta['CP_gene_sum_max_abs'])
            results.append(row)
    table = pd.DataFrame(results)
    if len(table) != 2 * len(GENES) * len(MODS):
        raise AssertionError('Missing gene perturbation results')
    return table, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('expression', 'gene_info', 'genes', 'reference', 'output'):
        parser.add_argument('--'+name.replace('_', '-'), type=Path, required=True)
    args = parser.parse_args()
    expression = pd.read_csv(args.expression, index_col=0)
    gene_info = pd.read_csv(args.gene_info, sep='\t', compression='infer', dtype=str, low_memory=False)
    genes = pd.read_csv(args.genes, sep='\t')
    reference = pd.read_csv(args.reference)
    output, audit = source_reconstruction(expression, gene_info, genes, reference)
    for name in ('expression', 'gene_info', 'genes', 'reference'):
        with getattr(args, name).open('rb') as stream:
            digest = hashlib.sha256()
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                digest.update(block)
            audit[name + '_sha256'] = digest.hexdigest()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output.to_csv(args.output, index=False)
    args.output.with_suffix('.audit.json').write_text(json.dumps(audit, indent=2)+'\n')
    print(f'Wrote {len(output)} aggregate rows and anonymous audit; historical baseline gate: '
          f"{audit['primary_all22187']['n_patients_matching_all_five']}/49")


if __name__ == '__main__':
    main()
