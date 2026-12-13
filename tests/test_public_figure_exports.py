"""The public figure exporter keeps the gated and source-based baselines separate."""
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from export_public_figures import export  # noqa: E402


def test_public_exports_have_both_riaz_captions_and_vector_formats(tmp_path):
    paths = export(tmp_path)
    assert len(paths) == 9
    assert all(p.stat().st_size > 1000 for p in paths)
    assert {p.suffix for p in paths} == {'.png', '.pdf', '.svg'}
    assert all(p.read_bytes().startswith(b'%PDF-') for p in paths if p.suffix == '.pdf')
    assert all(p.read_bytes().startswith(b'\x89PNG\r\n\x1a\n') for p in paths if p.suffix == '.png')
    assert len([p for p in paths if 'historical_gated_Riaz_NA' in str(p)]) == 3


def test_export_rejects_swapped_input_provenance(tmp_path):
    tables = ROOT / 'results' / 'tables'
    gated = tables / 'gene_perturbations_five_cohorts.csv'
    source = tables / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv'
    with pytest.raises(ValueError, match='Expected historical-gated and source-based'):
        export(tmp_path, gated_path=source, sensitivity_path=gated)
