#!/usr/bin/env python3
"""Export public-data CP figures as PNG, PDF and SVG with explicit Riaz provenance.

Run from any directory: python scripts/export_public_figures.py --output figure_exports
The historical-gated and source-based heatmaps are stored in distinct folders.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from render_heatmap import COHORTS, draw, grid, riaz_status

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / 'results' / 'tables'
FORMATS = ('png', 'pdf', 'svg')


def export(output: Path, gated_path: Path = TABLES / 'gene_perturbations_five_cohorts.csv',
           sensitivity_path: Path = TABLES / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv') -> list[Path]:
    gated = pd.read_csv(gated_path)
    sensitivity = pd.read_csv(sensitivity_path)
    if riaz_status(gated) != 'gated' or riaz_status(sensitivity) != 'source':
        raise ValueError('Expected historical-gated and source-based Riaz tables in that order')
    panels = [grid(sensitivity, COHORTS, mod) for mod in ('ablation', 'reversal')]
    panels += [grid(sensitivity, ['PUCH_alt_sensitivity'], mod) for mod in ('ablation', 'reversal')]
    limit = float(np.ceil(max(float(np.nanmax(np.abs(panel))) for panel in panels) * 100) / 100)
    source_dir = output / 'source_based_Riaz_sensitivity'
    gated_dir = output / 'historical_gated_Riaz_NA'
    source_dir.mkdir(parents=True, exist_ok=True)
    gated_dir.mkdir(parents=True, exist_ok=True)
    draw(sensitivity, COHORTS, source_dir, 'CP_gene_perturbation_heatmap', limit=limit, riaz_mode='source')
    draw(sensitivity, ['PUCH_alt_sensitivity'], source_dir, 'CP_gene_perturbation_PUCH_sensitivity',
         supplement=True, limit=limit)
    draw(gated, COHORTS, gated_dir, 'CP_gene_perturbation_heatmap', limit=limit, riaz_mode='gated')
    expected = [directory / f'{stem}.{ext}' for directory, stem in (
        (source_dir, 'CP_gene_perturbation_heatmap'),
        (source_dir, 'CP_gene_perturbation_PUCH_sensitivity'),
        (gated_dir, 'CP_gene_perturbation_heatmap'),
    ) for ext in FORMATS]
    for path in expected:
        if not path.is_file() or path.stat().st_size <= 1000:
            raise RuntimeError(f'Figure export missing or too small: {path}')
    source_caption = (source_dir / 'CP_gene_perturbation_heatmap.svg').read_text()
    gated_caption = (gated_dir / 'CP_gene_perturbation_heatmap.svg').read_text()
    if 'new source-based reconstruction using all 22,187' not in source_caption:
        raise RuntimeError('Source-based Riaz caption missing')
    if 'Riaz: NA because the historical saved patient-level baseline could not be reproduced.' not in gated_caption:
        raise RuntimeError('Historical-gated Riaz caption missing')
    return expected


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    paths = export(args.output)
    for path in paths:
        print(path)


if __name__ == '__main__':
    main()
