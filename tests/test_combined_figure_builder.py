"""Synthetic contract tests for the Riaz table adapter (no patient data)."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


SCRIPT = Path(__file__).resolve().parents[1] / 'scripts' / 'build_combined_figure_data.py'
spec = importlib.util.spec_from_file_location('build_combined_figure_data', SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

GENES = ('PDCD1', 'CTLA4', 'LAG3', 'TIGIT', 'HAVCR2', 'CD274',
         'PDCD1LG2', 'IDO1', 'CD27', 'ICOS')
MODS = ('ablation', 'reversal', 'S0_addition', 'S0_reversed_addition')
HISTORICAL_MODS = ('ablation', 'reversal', 'S0_plus_original', 'S0_plus_reversed')


def inputs():
    historical = pd.DataFrame([
        {'cohort': cohort, 'gene': gene, 'modification': mod,
         'modified_AUROC': np.nan if cohort == 'Riaz' else 0.5,
         'pairs_tied_vs_Splus': np.nan, 'pairs_tied_vs_S0': np.nan}
        for cohort in ('Hugo', 'Riaz', 'Gide', 'Liu', 'PUCH', 'PUCH_alt_sensitivity')
        for gene in GENES for mod in HISTORICAL_MODS
    ])
    riaz = pd.DataFrame([
        {'reconstruction_variant': 'primary_all22187', 'gene': gene,
         'modification': mod, 'responder_nonresponder_pairs': 390,
         'pairs_improved_vs_Splus': 7, 'pairs_worsened_vs_Splus': 3,
         'pairs_tied_vs_Splus': 380,
         'pairs_improved_vs_S0': 2, 'pairs_worsened_vs_S0': 4,
         'pairs_tied_vs_S0': 384, 'modified_AUROC': 0.5}
        for gene in GENES for mod in MODS
    ])
    contributions = pd.DataFrame([
        {'reconstruction_variant': 'primary_all22187', 'patient': f'fixture_{i}',
         'gene': gene, 'weight': -1 if j < 8 else 1, 'z': 0.1 * (i + j),
         'contribution': (-1 if j < 8 else 1) * 0.01 * (i + j),
         'CP_pillar': sum((-1 if k < 8 else 1) * 0.01 * (i + k)
                          for k in range(10))}
        for i in range(49) for j, gene in enumerate(GENES)
    ])
    return historical, riaz, contributions


def test_legacy_and_new_pair_headers_yield_same_correct_schema():
    historical, legacy, contributions = inputs()
    old = module.combined(historical, legacy, contributions)
    assert len(old) == 240
    assert old.loc[old.cohort.eq('Riaz'), 'pairs_unchanged_vs_Splus'].eq(380).all()
    assert old.loc[old.cohort.eq('Riaz'), 'pairs_unchanged_vs_S0'].eq(384).all()
    assert not any(col.startswith('pairs_tied_vs_') for col in old)
    assert old.loc[old.cohort.eq('Riaz'), 'CP_sum_max_abs'].max() < 1e-12
    updated = legacy.rename(columns={'pairs_tied_vs_Splus': 'pairs_unchanged_vs_Splus',
                                     'pairs_tied_vs_S0': 'pairs_unchanged_vs_S0'})
    fresh = module.combined(historical, updated, contributions)
    pd.testing.assert_frame_equal(old.sort_index(axis=1), fresh.sort_index(axis=1))


@pytest.mark.parametrize('change,match', [
    (lambda h, r, c: r.__setitem__('pairs_tied_vs_Splus', 389), 'pair counts'),
    (lambda h, r, c: c.__setitem__('CP_pillar', 5), 'sum to the original pillar'),
    (lambda h, r, c: c.__setitem__('contribution', 0), 'original weights'),
    (lambda h, r, c: c.__setitem__('weight', 1), 'signed weights'),
    (lambda h, r, c: r.__setitem__('gene', 'PDCD1'), '40 unique'),
    (lambda h, r, c: h.__setitem__('gene', 'PDCD1'), '240 unique'),
    (lambda h, r, c: h.__setitem__('modified_AUROC', 0.5), 'Historical Riaz'),
])
def test_rejects_inconsistent_inputs(change, match):
    h, r, c = inputs()
    change(h, r, c)
    with pytest.raises(ValueError, match=match):
        module.combined(h, r, c)


def test_rejects_disagreement_between_legacy_and_new_headers():
    h, r, c = inputs()
    r['pairs_unchanged_vs_Splus'] = 0
    with pytest.raises(ValueError, match='legacy and corrected'):
        module.combined(h, r, c)
