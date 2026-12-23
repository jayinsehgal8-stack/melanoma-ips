"""Verify archive parity logic with wholly synthetic patient-score fixtures."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

FILE = Path(__file__).resolve().parents[1] / 'scripts' / 'verify_riaz_r_python_parity.py'
spec = importlib.util.spec_from_file_location('verify_riaz_r_python_parity', FILE)
parity = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parity)


def example():
    scores, contributions, perturbations = [], [], []
    for variant in parity.VARIANTS:
        for i in range(4):
            patient = f'synthetic_{i}'
            parts = [(-1 if g < 8 else 1) * (i + g + 1) / 1000
                     for g in range(10)]
            cp = sum(parts)
            scores.append({'reconstruction_variant': variant, 'patient': patient,
                           'response': int(i >= 2), 'MHC': i - cp,
                           'CP': cp, 'EC': 0, 'SC': 0, 'S_plus': float(i), 'S0': i-cp})
            for g, gene in enumerate(parity.GENES):
                w = -1 if g < 8 else 1
                contributions.append({'reconstruction_variant': variant,
                                      'patient': patient, 'response': int(i >= 2),
                                      'gene': gene, 'weight': w,
                                      'z': parts[g]*10/w,
                                      'contribution': parts[g], 'CP_pillar': cp})
        s = pd.DataFrame(scores).query('reconstruction_variant == @variant').sort_values('patient')
        y = s.response.to_numpy()
        for g, gene in enumerate(parity.GENES):
            weight = -1 if g < 8 else 1
            part = weight * (np.arange(4) + g + 1) / 1000
            splus, s0 = s.S_plus.to_numpy(), s.S0.to_numpy()
            modifications = (splus-part, splus-2*part, s0+part, s0-part)
            for mod, value in zip(parity.MODS, modifications):
                new = parity.credits(y,value)
                row = {'reconstruction_variant':variant, 'gene':gene,'modification':mod,
                       'n':4,'responders':2,'nonresponders':2,
                       'responder_nonresponder_pairs':4,'modified_AUROC':new.mean()}
                for name, original_score in [('Splus',splus),('S0',s0)]:
                    base = parity.credits(y,original_score)
                    delta = new - base
                    row[name+'_AUROC'] = base.mean()
                    row['delta_AUROC_vs_'+name] = new.mean()-base.mean()
                    row['pairs_improved_vs_'+name] = int((delta>0).sum())
                    row['pairs_worsened_vs_'+name] = int((delta<0).sum())
                    row['pairs_tied_vs_'+name] = int((delta==0).sum())
                perturbations.append(row)
    return pd.DataFrame(scores),pd.DataFrame(contributions),pd.DataFrame(perturbations)


def test_legacy_tied_header_means_unchanged_rankings_not_baseline_score_ties():
    scores, contributions, perturbations = example()
    assert perturbations.pairs_tied_vs_Splus.eq(4).all()
    assert (parity.credits(np.array([0,0,1,1]),np.array([0,1,2,3])) == 0.5).sum() == 0
    result = parity.verify(scores, contributions, perturbations, expected_patients=4)
    assert result['status'] == 'PASS'
    assert result['perturbations_checked'] == 80
    assert result['published_primary_rows_checked'] == 0


def test_rejects_wrong_pair_credit_and_wrong_cp_pillar():
    scores, contributions, perturbations = example()
    perturbations.loc[0,'pairs_tied_vs_Splus'] = 0
    with pytest.raises(ValueError, match='unchanged Splus'):
        parity.verify(scores, contributions, perturbations, expected_patients=4)
    scores, contributions, perturbations = example()
    contributions.loc[0,'CP_pillar'] = 123
    with pytest.raises(ValueError, match='inconsistent per-patient CP pillars'):
        parity.verify(scores, contributions, perturbations, expected_patients=4)


def test_accepts_corrected_r_pair_headers():
    scores, contributions, legacy = example()
    corrected = legacy.rename(columns={
        'pairs_tied_vs_Splus':'pairs_unchanged_vs_Splus',
        'pairs_tied_vs_S0':'pairs_unchanged_vs_S0',
    })
    assert parity.verify(scores, contributions, corrected,
                         expected_patients=4)['status'] == 'PASS'
