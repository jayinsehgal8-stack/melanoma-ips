"""The public release check must fail if a provenance boundary is broken."""
from pathlib import Path
import shutil
import sys

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from check_public_release import check  # noqa: E402


def test_public_checkout_passes_with_remaining_scientific_work_visible():
    report = check()
    assert report['public_artifact_consistency'] == 'PASS'
    assert report['source_verified_development_baselines'] == 201
    assert report['source_perturbations_compared_to_prior'] == 200
    assert report['full_manuscript_reproduction'] == 'INCOMPLETE'


def test_preflight_rejects_accidental_historical_riaz_number(tmp_path):
    source = ROOT / 'results' / 'tables'
    for csv in source.glob('*.csv'):
        shutil.copy2(csv, tmp_path / csv.name)
    target = tmp_path / 'gene_perturbations_five_cohorts.csv'
    gated = pd.read_csv(target)
    gated.loc[gated.cohort.eq('Riaz').idxmax(), 'modified_AUROC'] = .5
    gated.to_csv(target, index=False)
    with pytest.raises(ValueError, match='Riaz historical NA'):
        check(data=tmp_path)


def test_preflight_rejects_misleading_legacy_pair_alias(tmp_path):
    source = ROOT / 'results' / 'tables'
    for csv in source.glob('*.csv'):
        shutil.copy2(csv, tmp_path / csv.name)
    target = tmp_path / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv'
    table = pd.read_csv(target)
    # The public table has legacy aliases. Ensure their values cannot silently
    # diverge from the accurately named unchanged-ranking fields.
    assert 'pairs_tied_vs_Splus' in table
    row = table.cohort.eq('Riaz').idxmax()
    table.loc[row, 'pairs_tied_vs_Splus'] += 1
    table.to_csv(target, index=False)
    with pytest.raises(ValueError, match='pair-credit aliases'):
        check(data=tmp_path)
