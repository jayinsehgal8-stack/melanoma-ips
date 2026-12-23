#!/usr/bin/env python3
"""Independently verify archived Riaz R perturbations from local patient scores.

Reads private patient-level CSVs, emits only an aggregate PASS report. This
checks the arithmetic and R/Python agreement of an archived R run, not the
historical IPS baseline or the source expression preprocessing.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

GENES = ('PDCD1', 'CTLA4', 'LAG3', 'TIGIT', 'HAVCR2',
         'CD274', 'PDCD1LG2', 'IDO1', 'CD27', 'ICOS')
MODS = ('ablation', 'reversal', 'S0_addition', 'S0_reversed_addition')
VARIANTS = ('primary_all22187', 'sensitivity_mapped_only')
TOL = 1e-10


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def credits(y: np.ndarray, values: np.ndarray) -> np.ndarray:
    positive = values[y == 1, None]
    negative = values[y == 0][None, :]
    return (positive > negative).astype(float) + 0.5 * (positive == negative)


def close(actual: float, expected: float, label: str) -> float:
    error = abs(float(actual) - float(expected))
    require(np.isfinite(error) and error <= TOL, f'{label}: difference exceeds {TOL}')
    return error


def verify(scores: pd.DataFrame, contributions: pd.DataFrame,
           perturbations: pd.DataFrame, public: pd.DataFrame | None = None,
           *, expected_patients: int = 49) -> dict:
    """Validate both R variants and optionally the public primary 40 rows."""
    for name, frame in [('scores', scores), ('contributions', contributions),
                        ('perturbations', perturbations)]:
        require(set(frame.reconstruction_variant) == set(VARIANTS),
                f'{name}: both reconstruction variants are required')
    require(len(scores) == 2 * expected_patients and
            len(contributions) == 2 * expected_patients * len(GENES) and
            len(perturbations) == 2 * len(GENES) * len(MODS),
            'Archive does not have the expected variant/patient/gene row counts')
    require(not scores.duplicated(['reconstruction_variant', 'patient']).any(),
            'Duplicate patient scores')
    require(not contributions.duplicated(['reconstruction_variant', 'patient', 'gene']).any(),
            'Duplicate CP contributions')
    require(not perturbations.duplicated(['reconstruction_variant', 'gene', 'modification']).any(),
            'Duplicate perturbations')
    require(public is None or not public.duplicated(['cohort','gene','modification']).any(),
            'Duplicate public perturbations')
    comparisons = 0
    max_error = 0.0
    def check(actual, expected, label):
        nonlocal comparisons, max_error
        max_error = max(max_error, close(actual, expected, label))
        comparisons += 1

    for variant in VARIANTS:
        s = scores.loc[scores.reconstruction_variant.eq(variant)].sort_values('patient')
        c = contributions.loc[contributions.reconstruction_variant.eq(variant)]
        p = perturbations.loc[perturbations.reconstruction_variant.eq(variant)]
        require(len(s) == expected_patients and len(c) == 10 * expected_patients and len(p) == 40,
                f'{variant}: incomplete Riaz rows')
        require(set(c.patient) == set(s.patient), f'{variant}: contribution patients disagree')
        require(set(map(tuple, p[['gene','modification']].itertuples(index=False,name=None))) ==
                {(gene, mod) for gene in GENES for mod in MODS},
                f'{variant}: missing or extra gene/modification')
        require(set(c.gene) == set(GENES) and
                c.groupby('patient').gene.nunique().eq(10).all(),
                f'{variant}: missing CP gene for patient')
        require(s.response.isin([0,1]).all() and
                (s.response == 1).any() and (s.response == 0).any(),
                f'{variant}: binary response classes required')
        require(np.isfinite(s[['MHC','CP','EC','SC','S_plus','S0']].to_numpy(dtype=float)).all(),
                f'{variant}: nonfinite patient score')
        weight = {gene: -1 if i < 8 else 1 for i,gene in enumerate(GENES)}
        require((c.weight.to_numpy() == c.gene.map(weight).to_numpy()).all(),
                f'{variant}: original CP weights changed')
        require((c.response.to_numpy() == c.patient.map(s.set_index('patient').response).to_numpy()).all(),
                f'{variant}: contribution response labels disagree')
        require(c.groupby('patient').CP_pillar.nunique(dropna=False).eq(1).all(),
                f'{variant}: inconsistent per-patient CP pillars')
        require(np.isfinite(c[['weight','z','contribution','CP_pillar']].to_numpy(dtype=float)).all(),
                f'{variant}: nonfinite CP values')
        for row in c.itertuples(index=False):
            check(row.contribution, row.weight * row.z / 10, f'{variant}: contribution')
        cp = c.groupby('patient').contribution.sum().reindex(s.patient).to_numpy()
        for actual, expected in zip(cp,s.CP):
            check(actual,expected,f'{variant}: CP pillar')
        for row in s.itertuples(index=False):
            check(row.S_plus,row.MHC+row.CP+row.EC+row.SC,f'{variant}: S+')
            check(row.S0,row.MHC+row.EC+row.SC,f'{variant}: S0')
        y = s.response.to_numpy(dtype=int)
        base = {'Splus': credits(y,s.S_plus.to_numpy(dtype=float)),
                'S0': credits(y,s.S0.to_numpy(dtype=float))}
        n_pairs = base['Splus'].size
        for gene in GENES:
            contribution = c.loc[c.gene.eq(gene)].set_index('patient').contribution.reindex(s.patient).to_numpy()
            splus = s.S_plus.to_numpy(dtype=float)
            s0 = s.S0.to_numpy(dtype=float)
            modified = {'ablation':splus-contribution,
                        'reversal':splus-2*contribution,
                        'S0_addition':s0+contribution,
                        'S0_reversed_addition':s0-contribution}
            for mod in MODS:
                row = p.loc[p.gene.eq(gene)&p.modification.eq(mod)].iloc[0]
                new = credits(y,modified[mod]); auc = float(new.mean())
                check(row.n,len(s),f'{variant}/{gene}/{mod}: n')
                check(row.responders,int(y.sum()),f'{variant}/{gene}/{mod}: responders')
                check(row.nonresponders,int((y==0).sum()),f'{variant}/{gene}/{mod}: nonresponders')
                check(row.responder_nonresponder_pairs,n_pairs,f'{variant}/{gene}/{mod}: pairs')
                check(row.modified_AUROC,auc,f'{variant}/{gene}/{mod}: modified AUROC')
                for baseline in ('Splus','S0'):
                    original = base[baseline]
                    original_auc = float(original.mean())
                    check(row[baseline+'_AUROC'],original_auc,f'{variant}/{gene}/{mod}: baseline AUROC')
                    check(row['delta_AUROC_vs_'+baseline],auc-original_auc,
                          f'{variant}/{gene}/{mod}: AUROC delta')
                    delta = new-original
                    for suffix,expected in [('improved',int((delta>0).sum())),
                                            ('worsened',int((delta<0).sum())),
                                            ('unchanged',int((delta==0).sum()))]:
                        column = ('pairs_tied_vs_' if suffix=='unchanged' and
                                  'pairs_tied_vs_'+baseline in row.index else
                                  'pairs_'+suffix+'_vs_')+baseline
                        check(row[column],expected,f'{variant}/{gene}/{mod}: {suffix} {baseline}')
                if variant == VARIANTS[0] and public is not None:
                    public_mod = {'S0_addition':'S0_plus_original',
                                  'S0_reversed_addition':'S0_plus_reversed'}.get(mod,mod)
                    published = public.loc[public.cohort.eq('Riaz')&public.gene.eq(gene)&
                                           public.modification.eq(public_mod)]
                    require(len(published)==1,f'{gene}/{mod}: missing public sensitivity row')
                    published = published.iloc[0]
                    require(published.validation_status ==
                            'new_source_reconstruction_historical_baseline_unverified',
                            f'{gene}/{mod}: historical Riaz provenance missing')
                    expected_public = {'modified_AUROC': auc}
                    for baseline in ('Splus','S0'):
                        transitions = new-base[baseline]
                        expected_public.update({
                            'delta_AUROC_vs_'+baseline: auc-float(base[baseline].mean()),
                            'pairs_improved_vs_'+baseline:int((transitions>0).sum()),
                            'pairs_worsened_vs_'+baseline:int((transitions<0).sum()),
                            'pairs_unchanged_vs_'+baseline:int((transitions==0).sum()),
                        })
                    for col, expected in expected_public.items():
                        check(published[col],expected,f'{gene}/{mod}: public {col}')
    return {'status':'PASS','variants_checked':2,'perturbations_checked':80,
            'published_primary_rows_checked':40 if public is not None else 0,
            'numerical_checks':comparisons,'max_absolute_difference':max_error,
            'historical_Riaz_baseline_reproduced':False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scores',required=True,type=Path)
    parser.add_argument('--contributions',required=True,type=Path)
    parser.add_argument('--perturbations',required=True,type=Path)
    parser.add_argument('--public',type=Path,help='Optional checked-in combined aggregate CSV')
    parser.add_argument('--output',type=Path,help='Optional private destination for aggregate report')
    args=parser.parse_args()
    result=verify(pd.read_csv(args.scores),pd.read_csv(args.contributions),
                  pd.read_csv(args.perturbations),
                  pd.read_csv(args.public) if args.public else None)
    payload=json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(payload)
    print(payload,end='')


if __name__=='__main__':
    main()
