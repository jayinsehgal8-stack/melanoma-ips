"""Figure labels must reflect the supplied table's Riaz baseline status."""
from pathlib import Path
import sys

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from render_heatmap import riaz_status, draw  # noqa: E402


def tables():
    base = ROOT / 'results' / 'tables'
    return (pd.read_csv(base / 'gene_perturbations_five_cohorts.csv'),
            pd.read_csv(base / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv'))


def test_historical_gated_caption_marks_riaz_na(tmp_path):
    gated, _ = tables()
    assert riaz_status(gated) == 'gated'
    draw(gated, ['Hugo', 'Riaz', 'Gide', 'Liu', 'PUCH'], tmp_path, 'gated', riaz_mode='gated')
    svg = (tmp_path / 'gated.svg').read_text()
    assert 'Riaz: NA because the historical saved patient-level baseline could not be reproduced.' in svg
    assert 'new source-based reconstruction using all 22,187' not in svg


def test_source_caption_marks_riaz_as_sensitivity(tmp_path):
    _, source = tables()
    assert riaz_status(source) == 'source'
    draw(source, ['Hugo', 'Riaz', 'Gide', 'Liu', 'PUCH'], tmp_path, 'source', riaz_mode='source')
    svg = (tmp_path / 'source.svg').read_text()
    assert 'new source-based reconstruction using all 22,187' in svg
    assert 'Riaz: NA because' not in svg


def test_partial_riaz_row_refused():
    _, source = tables()
    source.loc[source.cohort.eq('Riaz').idxmax(), 'delta_AUROC_vs_Splus'] = float('nan')
    with pytest.raises(ValueError, match='Riaz figure input mixes'):
        riaz_status(source)
