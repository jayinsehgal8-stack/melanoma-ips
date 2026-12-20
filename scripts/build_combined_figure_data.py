"""Combine verified cohort estimates with labeled Riaz source sensitivity.

Archived R output called unchanged pair credits ``pairs_tied``. Accept its
legacy header and expose the accurate ``pairs_unchanged`` name publicly.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def combined(historical: pd.DataFrame, riaz: pd.DataFrame,
             contributions: pd.DataFrame) -> pd.DataFrame:
    keys = ['cohort','gene','modification']
    if len(historical) != 240 or historical.duplicated(keys).any():
        raise ValueError('Expected 240 unique historical-gated rows')
    blocked = historical.loc[historical.cohort.eq('Riaz')]
    if len(blocked) != 40 or blocked.modified_AUROC.notna().any():
        raise ValueError('Historical Riaz must contain 40 unavailable estimates')
    r = riaz.loc[riaz.reconstruction_variant.eq('primary_all22187')].copy()
    if len(r) != 40 or r.duplicated(['gene','modification']).any():
        raise ValueError('Expected 40 unique primary source-based Riaz estimates')
    c = contributions.loc[contributions.reconstruction_variant.eq('primary_all22187')].copy()
    if len(c) != 490 or c.duplicated(['patient','gene']).any():
        raise ValueError('Expected 49 by 10 source-based CP contributions')
    if not np.allclose(c.contribution, c.weight*c.z/10, rtol=0, atol=1e-12):
        raise ValueError('CP gene contributions differ from original weights')
    cp = c.groupby('patient').agg(sum_c=('contribution','sum'),
                                  CP=('CP_pillar','first'), genes=('gene','nunique'))
    if not (cp.genes == 10).all() or not np.allclose(cp.sum_c, cp.CP, rtol=0, atol=1e-12):
        raise ValueError('Ten CP contributions do not sum to the original pillar')
    for baseline in ('Splus','S0'):
        legacy = 'pairs_tied_vs_' + baseline
        correct = 'pairs_unchanged_vs_' + baseline
        if legacy in r and correct in r:
            if not np.array_equal(r[legacy].to_numpy(), r[correct].to_numpy()):
                raise ValueError('Riaz legacy and corrected pair counts disagree')
        elif legacy in r:
            r[correct] = r[legacy]
        elif correct not in r:
            raise ValueError('Riaz unchanged pair counts are missing')
        r = r.drop(columns=legacy, errors='ignore')
        counts = r['pairs_improved_vs_' + baseline] + r['pairs_worsened_vs_' + baseline] + r[correct]
        if not (counts == r.responder_nonresponder_pairs).all():
            raise ValueError('Riaz changed and unchanged pair counts do not add up')
    r.modification = r.modification.replace({
        'S0_addition':'S0_plus_original',
        'S0_reversed_addition':'S0_plus_reversed',
    })
    r['cohort'] = 'Riaz'
    r['validation_status'] = 'new_source_reconstruction_historical_baseline_unverified'
    r['CP_sum_max_abs'] = float(np.abs(cp.sum_c-cp.CP).max())
    r['source_reconstruction_variant'] = 'primary_all22187'
    base = historical.copy()
    base['source_reconstruction_variant'] = 'historical_baseline_or_PUCH_primary'
    out = pd.concat([base.loc[base.cohort.ne('Riaz')], r], ignore_index=True)
    out = out.drop(columns=['pairs_tied_vs_Splus', 'pairs_tied_vs_S0'], errors='ignore')
    if len(out) != 240 or out.duplicated(keys).any():
        raise ValueError('Combined table lacks unique cohort/gene/modification keys')
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('historical','riaz','contributions','output'):
        p.add_argument('--' + name, type=Path, required=True)
    args = p.parse_args()
    out = combined(pd.read_csv(args.historical), pd.read_csv(args.riaz),
                   pd.read_csv(args.contributions))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

if __name__ == '__main__':
    main()
