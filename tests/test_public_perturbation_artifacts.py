"""Guard the provenance boundary of the aggregate tables shipped publicly."""
from pathlib import Path

import numpy as np
import pandas as pd


TABLES = Path(__file__).resolve().parents[1] / 'results' / 'tables'
KEY = ['cohort', 'gene', 'modification']


def test_gated_and_source_based_tables_preserve_the_riaz_boundary():
    gated = pd.read_csv(TABLES / 'gene_perturbations_five_cohorts.csv')
    sensitivity = pd.read_csv(TABLES / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv')
    for table in (gated, sensitivity):
        assert len(table) == 240
        assert not table.duplicated(KEY).any()
        assert table.groupby('cohort').size().to_dict() == {
            'Hugo': 40, 'Riaz': 40, 'Gide': 40, 'Liu': 40,
            'PUCH': 40, 'PUCH_alt_sensitivity': 40,
        }
        assert set(table.modification) == {
            'ablation', 'reversal', 'S0_plus_original', 'S0_plus_reversed'
        }
        assert not {'patient', 'sample', 'response', 'sample_id', 'patient_id'} & set(table.columns)

    prior = gated.loc[gated.cohort.eq('Riaz')]
    current = sensitivity.loc[sensitivity.cohort.eq('Riaz')]
    assert set(prior.validation_status) == {'blocked_baseline'}
    assert prior.modified_AUROC.isna().all()
    assert set(current.validation_status) == {
        'new_source_reconstruction_historical_baseline_unverified'
    }
    assert current.modified_AUROC.notna().all()
    assert np.isclose(current.Splus_AUROC.iloc[0], 0.3974358974358974, atol=1e-14)
    assert not np.isclose(current.Splus_AUROC.iloc[0], 0.390, atol=0.001)
    for cohort in ('Hugo', 'Gide', 'Liu', 'PUCH', 'PUCH_alt_sensitivity'):
        a = gated.loc[gated.cohort.eq(cohort)].sort_values(KEY).reset_index(drop=True)
        b = sensitivity.loc[sensitivity.cohort.eq(cohort)].sort_values(KEY).reset_index(drop=True)
        for metric in ('Splus_AUROC', 'S0_AUROC', 'modified_AUROC',
                       'delta_AUROC_vs_Splus', 'delta_AUROC_vs_S0'):
            np.testing.assert_allclose(a[metric], b[metric], atol=1e-14, rtol=0)
    assert (sensitivity.CP_sum_max_abs.dropna() <= 1e-12).all()


def test_perturbation_aurocs_and_pair_counts_are_internally_consistent():
    table = pd.read_csv(TABLES / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv')
    assert table.groupby('cohort').agg(n=('n', 'nunique')).n.eq(1).all()
    assert (table.responders * table.nonresponders == table.responder_nonresponder_pairs).all()
    for baseline in ('Splus', 'S0'):
        auc = 'Splus_AUROC' if baseline == 'Splus' else 'S0_AUROC'
        np.testing.assert_allclose(table.modified_AUROC - table[auc],
                                   table['delta_AUROC_vs_' + baseline], atol=1e-12, rtol=0)
        counts = (table['pairs_improved_vs_' + baseline] +
                  table['pairs_worsened_vs_' + baseline] +
                  table['pairs_unchanged_vs_' + baseline])
        assert (counts == table.responder_nonresponder_pairs).all()
