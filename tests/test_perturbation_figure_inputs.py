"""Protect gene order and the distinct provenance of plotted Riaz estimates."""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from render_heatmap import COHORTS, GENES, grid  # noqa: E402


def test_original_ips_gene_order_and_gated_riaz_cells():
    assert GENES == ['PDCD1', 'CTLA4', 'LAG3', 'TIGIT', 'HAVCR2',
                     'CD274', 'PDCD1LG2', 'CD27', 'ICOS', 'IDO1']
    tables = ROOT / 'results' / 'tables'
    gated = pd.read_csv(tables / 'gene_perturbations_five_cohorts.csv')
    sensitivity = pd.read_csv(tables / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv')
    for modification in ('ablation', 'reversal'):
        a = grid(gated, COHORTS, modification)
        b = grid(sensitivity, COHORTS, modification)
        assert a.shape == b.shape == (5, 10)
        assert np.isnan(a[1]).all()
        assert np.isfinite(b[1]).all()
        np.testing.assert_array_equal(a[[0, 2, 3, 4]], b[[0, 2, 3, 4]])


def test_main_and_puch_sensitivity_figures_render_from_public_aggregates(tmp_path):
    cmd = [sys.executable, str(ROOT / 'scripts' / 'render_heatmap.py'),
           '--data', str(ROOT / 'results' / 'tables' /
                         'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv'),
           '--output', str(tmp_path)]
    subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=45)
    for stem in ('CP_gene_perturbation_heatmap', 'CP_gene_perturbation_PUCH_sensitivity'):
        for suffix in ('.png', '.pdf', '.svg'):
            assert (tmp_path / (stem + suffix)).stat().st_size > 1000
