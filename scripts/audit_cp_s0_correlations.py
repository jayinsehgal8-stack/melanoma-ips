#!/usr/bin/env python3
"""Audit manuscript CP/S0 correlations from archived and source-based pillars.

Only cohort-level aggregate output is written. Riaz historical and new source
preprocessing are compared separately and never conflated.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from audit_baselines import calculate, private_output_dir
from recalculate_perturbations import kernel
from recompute_cp_gene_associations import ALIASES, COHORTS, PUBLIC_TABLE, source_frames

REPORTED = {'Hugo': -.106, 'Riaz': -.707, 'Gide': -.774, 'Liu': -.753, 'PUCH': -.703}


def cp_s0_rho(pillars: pd.DataFrame) -> float:
    if not {'MHC','CP','EC','SC'}.issubset(pillars.columns) or len(pillars) < 3:
        raise ValueError('Expected matched MHC, CP, EC and SC patient pillars')
    cp=pillars.CP.to_numpy(dtype=float)
    s0=pillars[['MHC','EC','SC']].sum(axis=1).to_numpy(dtype=float)
    if not np.isfinite(cp).all() or not np.isfinite(s0).all():
        raise ValueError('Pillars must be finite')
    rho=float(spearmanr(cp,s0).statistic)
    if not np.isfinite(rho):
        raise ValueError('Cannot correlate constant pillar values')
    return rho


def audit(frames: dict, genes: pd.DataFrame, reference: pd.DataFrame,
          published: pd.DataFrame) -> pd.DataFrame:
    if set(frames)!=set(COHORTS):
        raise ValueError('Expected the same five eligible source cohorts')
    rows=[]
    for cohort in COHORTS:
        frame,patients,labels,transform=frames[cohort]
        y=np.asarray(labels,dtype=int)
        if len(patients)!=len(set(patients)) or len(patients)!=len(y) or set(y)!={0,1}:
            raise ValueError(f'{cohort}: patient mapping or labels are invalid')
        source,meta=calculate(frame,genes,patients,transform,ALIASES)
        pub=published.loc[published.cohort.eq(cohort)]
        auc=pub.Splus_AUROC.dropna().unique()
        if (len(pub)!=40 or len(auc)!=1 or not (pub.n==len(y)).all()
            or not (pub.responders==y.sum()).all()
            or not np.isclose(kernel(source['S+'].to_numpy(),y).mean(),auc[0],atol=1e-10,rtol=0)):
            raise ValueError(f'{cohort}: published source baseline failed')
        if cohort=='Riaz' and meta['gene_universe']!=22187:
            raise ValueError('Riaz current annotation must retain 22,187 standardization rows')
        archived_rho=np.nan
        if cohort!='PUCH':
            saved=reference.loc[reference.cohort.eq(cohort)].set_index('patient').loc[patients]
            if not np.array_equal(saved.response.to_numpy(dtype=int),y):
                raise ValueError(f'{cohort}: saved response labels differ')
            archived_rho=cp_s0_rho(saved)
            if cohort!='Riaz':
                err=np.abs(source[['MHC','CP','EC','SC','S+']].to_numpy()-saved[['MHC','CP','EC','SC','original_IPS_rawAZ']].to_numpy())
                if not (err<=1e-8).all():
                    raise ValueError(f'{cohort}: patient pillars do not reproduce')
        expected=REPORTED[cohort]
        reportable=archived_rho if cohort!='PUCH' else cp_s0_rho(source)
        rows.append(dict(cohort=cohort,n=len(y),reported_rho_3dp=expected,
                         archived_rho=archived_rho,source_rho=cp_s0_rho(source),
                         reported_representation='archived_patient_pillars' if cohort!='PUCH' else 'PUCH_reconstructed_TPM',
                         reported_3dp_matches=bool(np.isclose(reportable,expected,atol=.0005,rtol=0)),
                         source_baseline_status='Riaz_new_mapping_historical_unverified' if cohort=='Riaz'
                                                else 'PUCH_reconstructed_TPM' if cohort=='PUCH'
                                                else 'historical_patient_pillars_verified'))
    result=pd.DataFrame(rows)
    if not result.reported_3dp_matches.all():
        raise ValueError('At least one reported CP/S0 correlation does not reproduce to 3 decimals')
    return result


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('hugo_fpkm','gide_counts','liu_expression','riaz_fpkm','gene_info','puch_expression','puch_clinical','genes','reference','output'):
        parser.add_argument('--'+name.replace('_','-'),type=Path,required=True)
    parser.add_argument('--public-perturbations',type=Path,default=PUBLIC_TABLE)
    args=parser.parse_args()
    private_output_dir(args.output.parent)
    saved=pd.read_csv(args.reference)
    frames=source_frames(args.hugo_fpkm,args.gide_counts,args.liu_expression,args.riaz_fpkm,
                         args.gene_info,args.puch_expression,saved,pd.read_csv(args.puch_clinical,index_col=0))
    rows=audit(frames,pd.read_csv(args.genes,sep='\t'),saved,pd.read_csv(args.public_perturbations))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    rows.to_csv(args.output,index=False)
    print('All five reported CP/S0 Spearman correlations match at 3 decimals under their stated representations.')
    print('Riaz source-based rho:',rows.loc[rows.cohort.eq('Riaz'),'source_rho'].iloc[0])


if __name__=='__main__':
    main()
