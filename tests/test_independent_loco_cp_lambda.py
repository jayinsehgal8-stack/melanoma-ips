"""Synthetic cohort-holdout tests; no private patients or historical model claims."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from independent_loco_cp_lambda import analyze, as_arrays, auroc_for_lambda, outer_loco, select_lambda  # noqa: E402


def synthetic_cohorts():
    y=np.array([0,1,0,1,0,1])
    s0=np.array([0.,2.,1.,3.,1.,2.])
    cp=np.array([2.,-2.,2.,-2.,1.,-1.])
    return {c:(y.copy(),s0.copy(),cp.copy()) for c in ('Hugo','Riaz','Gide','Liu')}


def test_outer_selection_excludes_heldout_labels_and_scores():
    data=synthetic_cohorts()
    choices=np.array([-1.,0.,1.])
    baseline=outer_loco(data,grid=choices,scenario='fixture').set_index('cohort')
    changed=synthetic_cohorts()
    y,s0,cp=changed['Hugo']
    changed['Hugo']=(1-y, s0, cp)
    after=outer_loco(changed,grid=choices,scenario='fixture').set_index('cohort')
    assert baseline.loc['Hugo','selected_lambda']==after.loc['Hugo','selected_lambda']
    assert baseline.loc['Hugo','training_selection_score']==after.loc['Hugo','training_selection_score']
    assert baseline.loc['Hugo','heldout_selected_AUROC']!=after.loc['Hugo','heldout_selected_AUROC']
    assert (baseline.selected_lambda.isin(choices)).all()
    for cohort,values in data.items():
        assert baseline.loc[cohort,'heldout_original_AUROC']==pytest.approx(auroc_for_lambda(values,1.))
        assert baseline.loc[cohort,'heldout_reversal_AUROC']==pytest.approx(auroc_for_lambda(values,-1.))


def test_fixed_tie_break_and_saved_score_arithmetic():
    data=synthetic_cohorts()
    assert select_lambda({key:data[key] for key in ('Hugo','Riaz')},np.array([-1.,0.,1.]))[0] in (-1.,0.,1.)
    frame=pd.DataFrame({'response':[0,1,0,1],'MHC':[0,1,2,3],'EC':[0,0,0,0],
                        'SC':[0,0,0,0],'CP':[1,2,3,4],
                        'original_IPS_rawAZ':[1,3,5,7]})
    y,s0,cp=as_arrays(frame)
    assert len(y)==len(cp)==len(s0)==4
    with pytest.raises(AssertionError):
        as_arrays(frame.assign(original_IPS_rawAZ=[0,3,5,7]))


def test_puch_preprocessing_sensitivity_cannot_change_training_lambda():
    fixtures=synthetic_cohorts()
    records=[]
    for name,(y,s0,cp) in fixtures.items():
        for i in range(len(y)):
            records.append(dict(cohort=name,patient=f'{name}_{i}',response=y[i],
                                MHC=s0[i],EC=0.,SC=0.,CP=cp[i]))
    y,s0,cp=fixtures['Hugo']
    result=analyze(pd.DataFrame(records),puch={'PUCH_external_TPM':(y,s0,cp),
                                              'PUCH_alt_same_patients':(y,s0,-cp)},
                   grid=np.array([-1.,0.,1.]))
    pu=result.loc[result.cohort.str.startswith('PUCH')]
    assert len(pu)==2
    assert pu.selected_lambda.nunique()==1
    assert pu.training_selection_score.nunique()==1
    assert pu.heldout_original_AUROC.nunique()==2
