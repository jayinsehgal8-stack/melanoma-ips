#!/usr/bin/env python3
"""Audit exploratory checkpoint/immune-marker coexpression from private source inputs.

Explicitly specified 4 checkpoint x 2 marker x 5 cohort panel. Writes only
cohort/gene/marker aggregates; source expression and patients remain private.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from audit_baselines import calculate, private_output_dir
from recalculate_perturbations import kernel
from recompute_cp_gene_associations import ALIASES, COHORTS, PUBLIC_TABLE, source_frames, transformed

CHECKPOINTS = ('PDCD1','CD274','TIGIT','CD27')
MARKERS = ('CD8A','IFNG')
SCALES = ('ips_within_sample_z','log2_expression')


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    if p.ndim != 1 or not len(p) or not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError('Expected finite p-values in [0, 1]')
    order = np.argsort(p, kind='stable')
    adjusted_sorted = np.minimum(1, np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    out = np.empty(len(p))
    out[order] = adjusted_sorted
    return out


def correlation_permutation_p(checkpoints: np.ndarray, markers: np.ndarray,
                              *, iterations: int, seed: int, batch_size: int = 1024) -> np.ndarray:
    """Two-sided joint-marker-permutation p-values for the 4-by-2 Spearman panel."""
    x = np.asarray(checkpoints, dtype=float)
    m = np.asarray(markers, dtype=float)
    if (x.ndim != 2 or m.ndim != 2 or x.shape[0] != m.shape[0]
        or x.shape[1] != len(CHECKPOINTS) or m.shape[1] != len(MARKERS)
        or x.shape[0] < 4 or not np.isfinite(x).all() or not np.isfinite(m).all()
        or iterations < 1):
        raise ValueError('Expected finite patient-by-gene matrices and positive permutation count')
    xr = np.column_stack([rankdata(col) for col in x.T])
    mr = np.column_stack([rankdata(col) for col in m.T])
    xr -= xr.mean(axis=0)
    mr -= mr.mean(axis=0)
    if (xr.std(axis=0) == 0).any() or (mr.std(axis=0) == 0).any():
        raise ValueError('Cannot correlate a constant gene or marker')
    observed = np.abs(xr.T @ mr)
    exceed = np.zeros_like(observed, dtype=np.int64)
    rng = np.random.default_rng(seed)
    remaining = iterations
    while remaining:
        batch = min(batch_size, remaining)
        positions = np.argsort(rng.random((batch, len(x))), axis=1)
        permuted = mr[positions]
        covariance = np.einsum('ni,bnj->bij', xr, permuted, optimize=True)
        exceed += (np.abs(covariance) >= observed - 1e-10).sum(axis=0)
        remaining -= batch
    return (exceed + 1) / (iterations + 1)


def associations(frames: dict, genes: pd.DataFrame, reference: pd.DataFrame,
                 published: pd.DataFrame, *, iterations: int = 100000, seed: int = 20261213) -> pd.DataFrame:
    if set(frames) != set(COHORTS):
        raise ValueError('Expected exactly five supplied cohorts')
    rows = []
    for cohort in COHORTS:
        frame, patients, labels, transform = frames[cohort]
        y = np.asarray(labels,dtype=int)
        if len(patients) != len(set(patients)) or len(patients) != len(y) or set(y) != {0,1}:
            raise ValueError(f'{cohort}: duplicate samples or invalid response labels')
        pillars, meta = calculate(frame, genes, patients, transform, ALIASES)
        if not np.isfinite(pillars.to_numpy()).all():
            raise ValueError(f'{cohort}: invalid IPS source baseline')
        if cohort in ('Hugo','Gide','Liu'):
            saved=reference.loc[reference.cohort.eq(cohort)].set_index('patient').loc[patients]
            if not np.array_equal(saved.response.to_numpy(dtype=int), y):
                raise ValueError(f'{cohort}: response labels differ from saved reference')
            err=np.abs(pillars[['MHC','CP','EC','SC','S+']].to_numpy()-saved[['MHC','CP','EC','SC','original_IPS_rawAZ']].to_numpy())
            if not (err <= 1e-8).all():
                raise ValueError(f'{cohort}: historical source-based IPS baseline not reproduced')
        if cohort=='Riaz' and meta['gene_universe']!=22187:
            raise ValueError('Riaz requires all 22,187 source rows in the new reconstruction')
        published_rows=published.loc[published.cohort.eq(cohort)]
        baseline=published_rows.Splus_AUROC.dropna().unique()
        if (len(published_rows)!=40 or len(baseline)!=1
            or not (published_rows.n==len(y)).all()
            or not (published_rows.responders==y.sum()).all()
            or not np.isclose(kernel(pillars['S+'].to_numpy(),y).mean(),baseline[0],atol=1e-10,rtol=0)):
            raise ValueError(f'{cohort}: published source-based baseline differs')
        log=transformed(frame,patients,transform)
        means=log.mean(axis=0).to_numpy()
        stds=log.std(axis=0,ddof=1).to_numpy()
        first=log.loc[~log.index.duplicated(keep='first')]
        if not set(CHECKPOINTS+MARKERS).issubset(first.index):
            raise ValueError(f'{cohort}: a required checkpoint or marker is missing')
        for scale in SCALES:
            values={gene:(first.loc[gene].to_numpy(dtype=float)-means)/stds if scale=='ips_within_sample_z'
                    else first.loc[gene].to_numpy(dtype=float) for gene in CHECKPOINTS+MARKERS}
            x=np.column_stack([values[g] for g in CHECKPOINTS])
            m=np.column_stack([values[g] for g in MARKERS])
            permutation=correlation_permutation_p(x,m,iterations=iterations,seed=seed)
            for i,checkpoint in enumerate(CHECKPOINTS):
                for j,marker in enumerate(MARKERS):
                    rho,p=spearmanr(x[:,i],m[:,j])
                    rows.append(dict(cohort=cohort,checkpoint_gene=checkpoint,inflammation_marker=marker,
                                     expression_scale=scale,n=len(y),spearman_rho=float(rho),
                                     spearman_p_asymptotic=float(p),spearman_p_permutation=float(permutation[i,j]),
                                     baseline_status='historical_pillars_verified' if cohort in ('Hugo','Gide','Liu')
                                         else 'source_based_historical_unverified' if cohort=='Riaz' else 'PUCH_source_based'))
    result=pd.DataFrame(rows)
    for _,indices in result.groupby('expression_scale',sort=False).groups.items():
        if len(indices)!=40:
            raise ValueError('BH family must contain all 40 cohort/checkpoint/marker tests')
        result.loc[indices,'bh_p_40']=benjamini_hochberg(result.loc[indices,'spearman_p_asymptotic'].to_numpy())
        result.loc[indices,'bh_permutation_p_40']=benjamini_hochberg(result.loc[indices,'spearman_p_permutation'].to_numpy())
    return result


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('hugo_fpkm','gide_counts','liu_expression','riaz_fpkm','gene_info','puch_expression','puch_clinical','genes','reference','output'):
        parser.add_argument('--'+name.replace('_','-'),type=Path,required=True)
    parser.add_argument('--public-perturbations',type=Path,default=PUBLIC_TABLE)
    parser.add_argument('--permutations',type=int,default=100000)
    parser.add_argument('--seed',type=int,default=20261213)
    args=parser.parse_args()
    private_output_dir(args.output.parent)
    genes=pd.read_csv(args.genes,sep='\t')
    saved=pd.read_csv(args.reference)
    clinical=pd.read_csv(args.puch_clinical,index_col=0)
    frames=source_frames(args.hugo_fpkm,args.gide_counts,args.liu_expression,args.riaz_fpkm,
                         args.gene_info,args.puch_expression,saved,clinical)
    out=associations(frames,genes,saved,pd.read_csv(args.public_perturbations),
                     iterations=args.permutations,seed=args.seed)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    out.to_csv(args.output,index=False)
    print(f'Wrote {len(out)} checkpoint/marker/scale aggregates to {args.output}')


if __name__=='__main__':
    main()
