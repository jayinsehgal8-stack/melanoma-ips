#!/usr/bin/env python3
"""Audit an independently documented Riaz annotation and scoring universe.

Requires a predeclared Entrez universe and one-to-one historical Entrez-symbol
mapping. Never searches, trims, or selects genes based on saved IPS agreement.
This audit does not establish that the candidate was used historically.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit_baselines import calculate, private_output_dir
from recalculate_perturbations import kernel

DOCUMENTED_ALIASES={'IARS':'IARS1','DARS':'DARS1','SDPR':'CAVIN2'}


def candidate_audit(expression: pd.DataFrame, mapping: pd.DataFrame,
                    universe: pd.DataFrame, genes: pd.DataFrame, saved: pd.DataFrame,
                    *, tpm_denominator: str, aliases: dict | None = None,
                    expected_patients: int = 49, expected_universe: int = 20716) -> dict:
    if tpm_denominator not in ('full-source','selected-universe'):
        raise ValueError('Specify the documented TPM denominator')
    if not {'EntrezID','Symbol'}.issubset(mapping) or 'EntrezID' not in universe:
        raise ValueError('Candidate mapping requires EntrezID,Symbol and universe requires EntrezID')
    ids=expression.index.astype(str)
    if ids.has_duplicates or not np.isfinite(expression.to_numpy(dtype=float)).all() or (expression.to_numpy(dtype=float)<0).any():
        raise ValueError('Source expression must have unique Entrez IDs and finite nonnegative FPKM')
    declared=universe.EntrezID.astype(str)
    if len(declared)!=expected_universe or declared.duplicated().any() or not set(declared).issubset(set(ids)):
        raise ValueError('Declared historical universe size, uniqueness or source overlap failed')
    annotation=mapping[['EntrezID','Symbol']].copy()
    annotation.EntrezID=annotation.EntrezID.astype(str)
    if annotation.EntrezID.duplicated().any():
        raise ValueError('Historical Entrez mapping is ambiguous; resolve it from its provenance')
    symbols=annotation.set_index('EntrezID').Symbol.reindex(declared)
    if symbols.isna().any() or symbols.astype(str).duplicated().any() or symbols.astype(str).eq('').any():
        raise ValueError('Historical universe has missing or duplicate mapped symbols')
    ref=saved.loc[saved.cohort.eq('Riaz')].copy()
    if len(ref)!=expected_patients or ref.patient.duplicated().any() or not np.isin(ref.response,[0,1]).all():
        raise ValueError('Saved Riaz patient cohort or labels differ from the declared audit')
    pre={}
    for col in expression.columns:
        if '_Pre_' in str(col):
            patient=str(col).split('_Pre_',1)[0]
            if patient in pre:
                raise ValueError('Duplicate pretreatment sample for patient '+patient)
            pre[patient]=col
    if not set(ref.patient.astype(str)).issubset(pre):
        raise ValueError('A saved patient lacks an exact source pretreatment sample')
    patients=list(ref.patient.astype(str))
    measured=expression.loc[:,[pre[p] for p in patients]].copy()
    measured.columns=patients
    selected=measured.loc[declared].copy()
    denominator=measured.sum(axis=0) if tpm_denominator=='full-source' else selected.sum(axis=0)
    if not np.isfinite(denominator).all() or (denominator<=0).any():
        raise ValueError('TPM denominator must be positive')
    tpm=selected.div(denominator,axis=1)*1e6
    tpm.index=symbols.astype(str).to_numpy()
    pillars,meta,cp=calculate(tpm,genes,patients,'direct-log2',aliases or {},return_cp=True)
    if not np.isfinite(pillars.to_numpy()).all() or meta['CP_gene_sum_max_abs']>1e-12:
        raise ValueError('IPS feature coverage or CP decomposition failed')
    target=ref.set_index('patient').loc[patients,['MHC','CP','EC','SC','original_IPS_rawAZ']].to_numpy()
    error=np.abs(pillars[['MHC','CP','EC','SC','S+']].to_numpy()-target)
    y=ref.response.to_numpy(dtype=int)
    return dict(n_patients=len(patients),responders=int(y.sum()),candidate_universe_rows=len(declared),
                tpm_denominator=tpm_denominator,alias_rule='documented-correction' if aliases else 'none',
                matched_all_five_at_1e8=int((error<=1e-8).all(axis=1).sum()),
                max_pillar_abs_error=float(error[:,:4].max()),max_Splus_abs_error=float(error[:,4].max()),
                candidate_Splus_AUROC=float(kernel(pillars['S+'].to_numpy(),y).mean()),
                archived_Splus_AUROC=float(kernel(ref.original_IPS_rawAZ.to_numpy(),y).mean()),
                CP_contribution_max_abs_error=float(meta['CP_gene_sum_max_abs']),
                interpretation='candidate audit only; historical provenance must be established independently')


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('expression','mapping','universe','genes','saved','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--tpm-denominator',choices=('full-source','selected-universe'),required=True)
    parser.add_argument('--aliases',choices=('none','documented-correction'),default='none')
    parser.add_argument('--mapping-provenance',required=True)
    parser.add_argument('--universe-provenance',required=True)
    args=parser.parse_args()
    private_output_dir(args.output.parent)
    expression=pd.read_csv(args.expression,index_col=0)
    if expression.shape!=(22187,109):
        raise ValueError('Expected the original 22,187-by-109 Riaz hg19 FPKM source')
    result=candidate_audit(expression,pd.read_csv(args.mapping),pd.read_csv(args.universe),
                           pd.read_csv(args.genes,sep='\t'),pd.read_csv(args.saved),
                           tpm_denominator=args.tpm_denominator,
                           aliases=DOCUMENTED_ALIASES if args.aliases=='documented-correction' else None)
    result['mapping_provenance']=args.mapping_provenance
    result['universe_provenance']=args.universe_provenance
    args.output.parent.mkdir(parents=True,exist_ok=True)
    pd.DataFrame([result]).to_csv(args.output,index=False)
    print(f"Riaz: {result['matched_all_five_at_1e8']}/{result['n_patients']} patient scores matched at 1e-8")
    print('Historical origin must be verified independently, even when a candidate matches.')


if __name__=='__main__':
    main()
