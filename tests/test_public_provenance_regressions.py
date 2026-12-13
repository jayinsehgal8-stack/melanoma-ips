"""Reject public tables that silently mix scoring provenance or misstate audit coverage."""
from pathlib import Path
import shutil
import sys

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from check_public_release import check  # noqa: E402


def isolated_tables(tmp_path):
    for source in (ROOT / 'results' / 'tables').glob('*.csv'):
        shutil.copy2(source, tmp_path / source.name)
    return tmp_path


def test_source_sensitivity_requires_explicit_unverified_label(tmp_path):
    data = isolated_tables(tmp_path)
    path = data / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv'
    table = pd.read_csv(path)
    table.loc[table.cohort.eq('Riaz'), 'validation_status'] = 'verified'
    table.to_csv(path, index=False)
    with pytest.raises(ValueError, match='historical-baseline warning'):
        check(data=data)


def test_saved_pillar_baseline_must_match_public_perturbation_baseline(tmp_path):
    data = isolated_tables(tmp_path)
    path = data / 'development_architecture_auroc_from_saved_pillars.csv'
    table = pd.read_csv(path)
    table.loc[table.cohort.eq('Hugo'), 'Splus_AUROC'] += .01
    table.to_csv(path, index=False)
    with pytest.raises(ValueError, match='Hugo: gene perturbation baseline differs'):
        check(data=data)


def test_missing_prior_comparison_is_not_accepted_as_verified(tmp_path):
    data = isolated_tables(tmp_path)
    path = data / 'perturbation_prior_comparison_summary.csv'
    table = pd.read_csv(path)
    table.loc[table.index[0], 'matched_perturbations'] = 0
    table.to_csv(path, index=False)
    with pytest.raises(ValueError, match='Earlier aggregate perturbation cross-check'):
        check(data=data)
