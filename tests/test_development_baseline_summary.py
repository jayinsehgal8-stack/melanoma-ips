"""Check that a wrong or missing historical pillar fails the aggregate gate."""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_baselines import calculate, private_output_dir  # noqa: E402
from reproduce_development_baselines import aggregate  # noqa: E402


def test_a_changed_patient_pillar_fails_without_disclosing_the_patient():
    samples = ['synthetic_A', 'synthetic_B', 'synthetic_C']
    gene_names = [f'g{i}' for i in range(26)]
    expression = pd.DataFrame({
        'synthetic_A': [float(i + 2) for i in range(26)],
        'synthetic_B': [float(30 - i) for i in range(26)],
        'synthetic_C': [float((i * 7) % 29 + 1) for i in range(26)],
    }, index=gene_names)
    classes = ['MHC'] * 10 + ['CP'] * 10 + ['EC'] * 4 + ['SC'] * 2
    genes = pd.DataFrame([(name, name, klass, -1 if klass == 'CP' else 1)
                          for name, klass in zip(gene_names, classes)],
                         columns=['GENE', 'NAME', 'CLASS', 'WEIGHT'])
    pillars, _ = calculate(expression, genes, samples, 'direct-log2', {})
    reference = pillars.rename(columns={'S+': 'original_IPS_rawAZ'}).reset_index(names='patient')
    reference.insert(0, 'cohort', 'Hugo')
    good = aggregate('Hugo', expression, genes, reference, source='synthetic')
    assert good['n_matching_all_four_pillars_and_Splus'] == 3
    assert good['max_pillar_abs_error'] < 1e-12
    assert not {'patient', 'response'} & good.keys()

    changed = reference.copy()
    changed.loc[0, 'CP'] += 0.01
    result = aggregate('Hugo', expression, genes, changed, source='synthetic')
    assert result['n_matching_all_four_pillars_and_Splus'] == 2


def test_patient_level_audit_cannot_write_to_public_repository_results(tmp_path):
    repository_root = Path(__file__).resolve().parents[1]
    with pytest.raises(ValueError, match='private'):
        private_output_dir(repository_root / 'results' / 'tables')
    assert private_output_dir(tmp_path) == tmp_path
    assert result['max_pillar_abs_error'] >= 0.01 - 1e-12

    missing = expression.drop(columns='synthetic_A')
    result = aggregate('Hugo', missing, genes, reference, source='synthetic')
    assert result['n_scored_patients'] == 2
    assert result['n_matching_all_four_pillars_and_Splus'] == 2
