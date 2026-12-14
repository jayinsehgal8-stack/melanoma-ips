"""Synthetic historical-annotation audits must never fit genes to saved scores."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from audit_baselines import calculate  # noqa: E402
from audit_riaz_historical_candidate import candidate_audit  # noqa: E402


def fixture():
    patients=['Pt1','Pt2','Pt3']
    entrez=[str(i) for i in range(1,31)]
    expression=pd.DataFrame(np.arange(1,91,dtype=float).reshape(30,3) +
                            np.array([1.,8.,2.]),index=entrez,
                            columns=[f'{p}_Pre_aliquot' for p in patients])
    universe=pd.DataFrame({'EntrezID':entrez[:26]})
    mapping=pd.DataFrame({'EntrezID':entrez,'Symbol':[f'G{i}' for i in entrez]})
    groups=[f'feature_{i}' for i in range(26)]
    genes=pd.DataFrame({'GENE':[f'G{i}' for i in entrez[:26]],'NAME':groups,
                        'CLASS':['MHC']*10+['CP']*10+['EC']*4+['SC']*2,
                        'WEIGHT':[1]*10+[-1]*8+[1]*2+[1]*6})
    selected=expression.iloc[:26].copy()
    selected.columns=patients
    selected.index=genes.GENE
    tpm=selected.div(selected.sum(axis=0),axis=1)*1e6
    pillars,_=calculate(tpm,genes,patients,'direct-log2',{})
    saved=pillars[['MHC','CP','EC','SC']].copy()
    saved['original_IPS_rawAZ']=pillars['S+']
    saved['patient']=patients
    saved['cohort']='Riaz'
    saved['response']=[1,0,0]
    return expression,mapping,universe,genes,saved


def test_declared_universe_and_tpm_scope_have_explicit_results():
    e,m,u,g,s=fixture()
    correct=candidate_audit(e,m,u,g,s,tpm_denominator='selected-universe',
                            expected_patients=3,expected_universe=26)
    other=candidate_audit(e,m,u,g,s,tpm_denominator='full-source',
                          expected_patients=3,expected_universe=26)
    assert correct['matched_all_five_at_1e8']==3
    assert correct['max_pillar_abs_error']<1e-12
    assert other['matched_all_five_at_1e8']<3
    assert correct['candidate_universe_rows']==26


def test_unmapped_or_duplicate_candidate_annotation_refused():
    e,m,u,g,s=fixture()
    m.loc[m.EntrezID.eq('2'),'Symbol']='G1'
    with pytest.raises(ValueError,match='missing or duplicate'):
        candidate_audit(e,m,u,g,s,tpm_denominator='selected-universe',
                        expected_patients=3,expected_universe=26)
    with pytest.raises(ValueError,match='universe size'):
        candidate_audit(e,m,u.iloc[:-1],g,s,tpm_denominator='selected-universe',
                        expected_patients=3,expected_universe=26)
