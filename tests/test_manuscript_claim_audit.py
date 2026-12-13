from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from audit_manuscript_numbers import audit  # noqa: E402


def inputs():
    base = ROOT / 'results' / 'tables'
    return [pd.read_csv(base / name) for name in (
        'development_architecture_auroc_from_saved_pillars.csv',
        'puch_architecture_reproduced.csv',
        'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv',
    )]


def test_ledger_preserves_historical_riaz_and_flags_reported_only_results():
    original = audit(*inputs())
    assert len(original) == 41
    assert original.status.value_counts().to_dict() == {
        'matches_at_reported_3_decimals': 36,
        'reported_only_unverified': 4,
        'different_preprocessing_unresolved': 1,
    }
    riaz = original[original.claim.eq('Riaz historical versus new S+ discrepancy')].iloc[0]
    assert abs(riaz.manuscript_reported - 0.390) < 1e-12
    assert abs(riaz.independently_calculated - 0.3974358974358974) < 1e-12


def test_ledger_detects_changed_source_auroc_without_rewriting_the_claim():
    arch, puch, perturbations = inputs()
    puch.loc[puch.representation.eq('reconstructed_tpm'), 'auroc_splus'] += 0.01
    report = audit(arch, puch, perturbations)
    changed = report[report.claim.eq('PUCH S+')].iloc[0]
    assert changed.status == 'numerical_conflict'
