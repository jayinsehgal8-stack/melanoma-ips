#!/usr/bin/env python3
"""New, explicitly specified nested cohort-holdout CP coefficient analysis.

Not a reproduction of historical learned-model AUROCs, tuning grids, or
bootstrap intervals. Writes only cohort aggregates; all patient data are local.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from audit_baselines import calculate, private_output_dir
from recalculate_perturbations import kernel

COHORTS=('Hugo','Riaz','Gide','Liu')
GRID=np.arange(-2.,2.000001,.25)
ALIASES={'IARS':'IARS1','DARS':'DARS1','SDPR':'CAVIN2'}
ROOT=Path(__file__).resolve().parents[1]
PUBLIC_PERTURBATIONS=ROOT/'results'/'tables'/'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv'
PUBLIC_ARCHIVED=ROOT/'results'/'tables'/'development_architecture_auroc_from_saved_pillars.csv'


def as_arrays(frame: pd.DataFrame) -> tuple[np.ndarray,np.ndarray,np.ndarray]:
    required=['response','MHC','CP','EC','SC']
    if not set(required).issubset(frame) or frame.empty:
        raise ValueError('Patient pillars and binary response are required')
    y=frame.response.to_numpy()
    cp=frame.CP.to_numpy(dtype=float)
    s0=frame[['MHC','EC','SC']].sum(axis=1).to_numpy(dtype=float)
    if len(np.unique(y))!=2 or not np.isin(y,[0,1]).all() or not np.isfinite(cp).all() or not np.isfinite(s0).all():
        raise ValueError('Each cohort needs both response classes and finite pillars')
    if 'original_IPS_rawAZ' in frame:
        np.testing.assert_allclose(s0+cp,frame.original_IPS_rawAZ.to_numpy(),atol=1e-8,rtol=0)
    return y.astype(int),s0,cp


def auroc_for_lambda(values: tuple[np.ndarray,np.ndarray,np.ndarray], lam: float) -> float:
    y,s0,cp=values
    return float(kernel(s0+lam*cp,y).mean())


def select_lambda(train: dict[str,tuple[np.ndarray,np.ndarray,np.ndarray]],
                  grid: np.ndarray = GRID) -> tuple[float,float]:
    """Inner leave-one-training-cohort-out evaluation of fixed lambda values.

    No patient or pillar from the outer held-out cohort may be passed here.
    Each inner validation cohort contributes equally to mean(AUC)-SD(AUC).
    """
    candidates=np.asarray(grid,dtype=float)
    if len(train)<2 or candidates.ndim!=1 or len(candidates)==0 or not np.isfinite(candidates).all() or len(np.unique(candidates))!=len(candidates):
        raise ValueError('Require >=2 training cohorts and distinct finite candidate lambdas')
    performance=np.array([[auroc_for_lambda(values,lam) for lam in candidates]
                          for values in train.values()])
    objective=performance.mean(axis=0)-performance.std(axis=0,ddof=0)
    best=np.flatnonzero(np.isclose(objective,objective.max(),atol=1e-12,rtol=0))
    chosen=min(best,key=lambda j:(abs(candidates[j]),candidates[j]))
    return float(candidates[chosen]),float(objective[chosen])


def outer_loco(cohorts: dict, *, grid: np.ndarray = GRID, scenario: str) -> pd.DataFrame:
    if set(cohorts)!=set(COHORTS):
        raise ValueError('Exactly four development cohorts are required')
    rows=[]
    for held in COHORTS:
        training={name:cohorts[name] for name in COHORTS if name!=held}
        lam,obj=select_lambda(training,grid)
        v=cohorts[held]
        rows.append(dict(scenario=scenario,cohort=held,n=len(v[0]),responders=int(v[0].sum()),
                         training_cohort_count=len(training),selected_lambda=lam,training_selection_score=obj,
                         heldout_selected_AUROC=auroc_for_lambda(v,lam),
                         heldout_original_AUROC=auroc_for_lambda(v,1.),
                         heldout_omission_AUROC=auroc_for_lambda(v,0.),
                         heldout_reversal_AUROC=auroc_for_lambda(v,-1.),
                         model_status='new_exploratory_protocol_not_historical_model'))
    return pd.DataFrame(rows)


def check_saved_baselines(saved: pd.DataFrame, public: pd.DataFrame) -> None:
    """Fail if the private archived pillars differ from published cohort aggregates."""
    for name in COHORTS:
        values=as_arrays(saved.loc[saved.cohort.eq(name)])
        rows=public.loc[public.cohort.eq(name)]
        if len(rows)!=1 or int(rows.n.iloc[0])!=len(values[0]) or int(rows.responders.iloc[0])!=int(values[0].sum()):
            raise ValueError(f'{name}: archived cohort size or response class differs')
        for lam,col in ((1.,'Splus_AUROC'),(0.,'S0_AUROC'),(-1.,'Sminus_AUROC')):
            if not np.isclose(auroc_for_lambda(values,lam),rows[col].iloc[0],atol=1e-9,rtol=0):
                raise ValueError(f'{name}: archived architecture baseline differs')


def source_riaz(saved: pd.DataFrame, source: pd.DataFrame, public: pd.DataFrame | None = None) -> pd.DataFrame:
    r=source.loc[source.reconstruction_variant.eq('primary_all22187')].copy()
    historical=saved.loc[saved.cohort.eq('Riaz')].set_index('patient')
    if (len(r)!=len(historical) or r.patient.duplicated().any()
        or set(r.patient)!=set(historical.index)):
        raise ValueError('Riaz source sensitivity must match all saved patient identifiers')
    r=r.set_index('patient').loc[historical.index]
    if not np.array_equal(r.response.to_numpy(dtype=int),historical.response.to_numpy(dtype=int)):
        raise ValueError('Riaz historical and source response labels differ')
    if not (r.universe_genes==22187).all() or not np.allclose(r[['MHC','CP','EC','SC']].sum(axis=1),r.S_plus,atol=1e-10,rtol=0):
        raise ValueError('Riaz source variant or score arithmetic differs')
    r['original_IPS_rawAZ']=r[['MHC','CP','EC','SC']].sum(axis=1)
    if public is not None:
        rows=public.loc[public.cohort.eq('Riaz')]
        values=as_arrays(r)
        if len(rows)!=40 or rows.Splus_AUROC.isna().any() or not np.allclose(rows.Splus_AUROC,auroc_for_lambda(values,1.),atol=1e-10,rtol=0):
            raise ValueError('Riaz new source S+ AUROC differs from published sensitivity')
    return r


def puch_source(expression: pd.DataFrame, clinical: pd.DataFrame,
                genes: pd.DataFrame, public: pd.DataFrame,
                *, representation: str = 'PUCH') -> tuple:
    if len(expression.columns)!=55 or not set(expression.columns).issubset(clinical.index):
        raise ValueError('Expected 55 matched PUCH source samples')
    if representation=='PUCH':
        frame=np.exp2(expression)-1
        transform='FPKM-to-TPM'
    elif representation=='PUCH_alt_sensitivity':
        frame=expression
        transform='already-log2'
    else:
        raise ValueError('Unknown PUCH expression representation')
    p,meta=calculate(frame,genes,list(expression.columns),transform,ALIASES)
    y=(clinical.loc[expression.columns,'response']>0).to_numpy(dtype=int)
    pub=public.loc[public.cohort.eq(representation)]
    if len(pub)!=40 or not (pub.n==len(y)).all() or not (pub.responders==y.sum()).all() or not np.isclose(auroc_for_lambda((y,p[['MHC','EC','SC']].sum(axis=1).to_numpy(),p.CP.to_numpy()),1.),pub.Splus_AUROC.iloc[0],atol=1e-10,rtol=0):
        raise ValueError('PUCH source baseline differs from public perturbation table')
    return y,p[['MHC','EC','SC']].sum(axis=1).to_numpy(),p.CP.to_numpy()


def analyze(saved: pd.DataFrame, *, riaz_new: pd.DataFrame | None = None,
            puch: dict[str,tuple] | None = None, grid: np.ndarray = GRID,
            public_source: pd.DataFrame | None = None) -> pd.DataFrame:
    if not {'cohort','patient'}.issubset(saved):
        raise ValueError('Saved score table must contain cohort and patient identifiers')
    if saved[['cohort','patient']].duplicated().any():
        raise ValueError('Repeated saved patient within cohort')
    archived={name:as_arrays(saved.loc[saved.cohort.eq(name)]) for name in COHORTS}
    scenarios={'historical_saved_pillars':archived}
    if riaz_new is not None:
        sensitivity=dict(archived)
        sensitivity['Riaz']=as_arrays(source_riaz(saved,riaz_new,public_source))
        scenarios['new_Riaz_source_sensitivity']=sensitivity
    all_rows=[]
    for label,cohorts in scenarios.items():
        outer=outer_loco(cohorts,grid=grid,scenario=label)
        all_rows.extend(outer.to_dict('records'))
        full_lambda,full_score=select_lambda(cohorts,grid)
        if puch is not None:
            for representation,values in puch.items():
                if representation not in ('PUCH_external_TPM','PUCH_alt_same_patients'):
                    raise ValueError('Unknown PUCH evaluation representation')
                y,s0,cp=values
                all_rows.append(dict(scenario=label,cohort=representation,n=len(y),responders=int(y.sum()),
                                     training_cohort_count=len(cohorts),selected_lambda=full_lambda,
                                     training_selection_score=full_score,
                                     heldout_selected_AUROC=auroc_for_lambda(values,full_lambda),
                                     heldout_original_AUROC=auroc_for_lambda(values,1.),
                                     heldout_omission_AUROC=auroc_for_lambda(values,0.),
                                     heldout_reversal_AUROC=auroc_for_lambda(values,-1.),
                                     model_status='new_exploratory_protocol_not_historical_model'))
    return pd.DataFrame(all_rows)


def main() -> None:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--saved',type=Path,required=True)
    parser.add_argument('--riaz-source-scores',type=Path)
    parser.add_argument('--puch-expression',type=Path)
    parser.add_argument('--puch-clinical',type=Path)
    parser.add_argument('--genes',type=Path)
    parser.add_argument('--public-perturbations',type=Path,default=PUBLIC_PERTURBATIONS)
    parser.add_argument('--public-archived',type=Path,default=PUBLIC_ARCHIVED)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    private_output_dir(args.output.parent)
    if args.puch_expression is not None and not all([args.puch_clinical,args.genes]):
        parser.error('PUCH requires expression, clinical, gene definitions, and public perturbation table')
    if args.puch_expression is None and any([args.puch_clinical,args.genes]):
        parser.error('PUCH options must be supplied together')
    saved=pd.read_csv(args.saved)
    check_saved_baselines(saved,pd.read_csv(args.public_archived))
    public=pd.read_csv(args.public_perturbations)
    puch=None
    if args.puch_expression is not None:
        expression=pd.read_csv(args.puch_expression,index_col=0)
        clinical=pd.read_csv(args.puch_clinical,index_col=0)
        genes=pd.read_csv(args.genes,sep='\t')
        puch={'PUCH_external_TPM':puch_source(expression,clinical,genes,public,representation='PUCH'),
              'PUCH_alt_same_patients':puch_source(expression,clinical,genes,public,
                                                   representation='PUCH_alt_sensitivity')}
    riaz=pd.read_csv(args.riaz_source_scores) if args.riaz_source_scores is not None else None
    result=analyze(saved,riaz_new=riaz,puch=puch,public_source=public)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    result.to_csv(args.output,index=False)
    print('Wrote',len(result),'scenario/cohort aggregate rows to',args.output)


if __name__=='__main__':
    main()
