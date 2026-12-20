#!/usr/bin/env python3
"""Check a clean checkout's published aggregate evidence without private inputs.

Success means that the *public artifacts are internally consistent*. It does
not certify complete reproduction of every manuscript claim or clinical use.
"""
from __future__ import annotations

import argparse
import json
import struct
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'results' / 'tables'
FIGURES = ROOT / 'results' / 'figures'
COHORTS = ('Hugo', 'Gide', 'Liu')
NOT_YET_REPRODUCED = (
    'Riaz historical 20,716-gene annotation and patient-level IPS baseline',
    'Archived PUCH patient-level pillar reference and original quantification provenance',
    'Learned-model LOCO code and all held-out predictions',
    'Complete response-gene multiplicity and published biomarker comparison reruns',
    'Third-party source code/data redistribution permissions and full manuscript displays',
)


def inspect_png(path: Path):
    with path.open('rb') as handle:
        header = handle.read(24)
    if len(header) != 24 or header[:8] != b'\x89PNG\r\n\x1a\n' or header[12:16] != b'IHDR':
        raise ValueError(f'{path.name}: invalid PNG header')
    width, height = struct.unpack('>II', header[16:24])
    if width < 1000 or height < 300 or path.stat().st_size < 10_000:
        raise ValueError(f'{path.name}: invalid published image dimensions or size')
    return {'width': width, 'height': height}


def check(data: Path = DATA, figures: Path = FIGURES):
    baseline = pd.read_csv(data / 'development_baseline_reconstruction_summary.csv').set_index('cohort')
    package = pd.read_csv(data / 'ips_package_source_parity_summary.csv').set_index('cohort')
    if set(baseline.index) != set(package.index) or set(baseline.index) != set(COHORTS):
        raise ValueError('Development baseline and package cohort sets disagree')
    if int(baseline.n_reference_patients.sum()) != int(package.n_reference_patients.sum()) != 201:
        raise ValueError('Expected 201 independently audited development patients')
    if not (baseline.n_reference_patients == baseline.n_matching_all_four_pillars_and_Splus).all():
        raise ValueError('Cohort-specific baseline verification failed')
    if not (package.n_reference_patients == package.n_matching_all_four_pillars_and_raw_Splus).all():
        raise ValueError('Public Python package baseline verification failed')
    if not (package.n_reference_patients == baseline.n_reference_patients).all():
        raise ValueError('Baseline audit and package patient counts disagree')
    for left, right in [('max_pillar_abs_error','max_pillar_abs_error'),
                        ('max_Splus_abs_error','max_raw_Splus_abs_error')]:
        np.testing.assert_allclose(baseline[left], package[right], atol=1e-12, rtol=0)
    if not (baseline.max_pillar_abs_error <= 1e-8).all():
        raise ValueError('A saved pillar differs beyond the original absolute gate')

    gated = pd.read_csv(data / 'gene_perturbations_five_cohorts.csv')
    sensitivity = pd.read_csv(data / 'gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv')
    keys = ['cohort','gene','modification']
    for table in (gated,sensitivity):
        if len(table) != 240 or table.duplicated(keys).any():
            raise ValueError('Perturbation table has missing or repeated keys')
        if {'patient','patient_id','sample_id','sample','response'} & set(table.columns):
            raise ValueError('A public perturbation table contains patient-level columns')
        if table.loc[table.cohort.ne('Riaz'), 'responder_nonresponder_pairs'].isna().any():
            raise ValueError('Non-Riaz perturbation lacks pair count')
        available = table.loc[table.responder_nonresponder_pairs.notna()]
        if not (available.responders * available.nonresponders == available.responder_nonresponder_pairs).all():
            raise ValueError('Responder/nonresponder pair count does not match classes')
        if not (table.CP_sum_max_abs.dropna() <= 1e-12).all():
            raise ValueError('Original CP contribution arithmetic failed')
    old = gated[gated.cohort.eq('Riaz')]
    new = sensitivity[sensitivity.cohort.eq('Riaz')]
    if len(old) != 40 or len(new) != 40 or old.modified_AUROC.notna().any() or new.modified_AUROC.isna().any():
        raise ValueError('Riaz historical NA and source sensitivity were mixed')
    if new.responder_nonresponder_pairs.isna().any():
        raise ValueError('New Riaz source sensitivity lacks pair counts')
    if set(new.validation_status) != {'new_source_reconstruction_historical_baseline_unverified'}:
        raise ValueError('New Riaz sensitivity lacks its historical-baseline warning')
    for baseline in ('Splus', 'S0'):
        legacy = 'pairs_tied_vs_' + baseline
        correct = 'pairs_unchanged_vs_' + baseline
        if legacy in sensitivity.columns:
            if correct not in sensitivity.columns or not np.array_equal(
                new[legacy].to_numpy(), new[correct].to_numpy()
            ):
                raise ValueError('Legacy Riaz pair-credit aliases must equal unchanged rankings')
        elif correct not in sensitivity.columns:
            raise ValueError('Riaz unchanged-ranking counts are missing')
    if not np.isclose(new.Splus_AUROC.iloc[0], .3974358974358974, atol=1e-12):
        raise ValueError('Source-based Riaz original AUROC has changed')

    old_auroc = pd.read_csv(data / 'development_architecture_auroc_from_saved_pillars.csv').set_index('cohort')
    puch = pd.read_csv(data / 'puch_architecture_reproduced.csv').set_index('representation')
    for cohort in COHORTS:
        splus = gated[gated.cohort.eq(cohort)].Splus_AUROC
        if not np.allclose(splus, old_auroc.loc[cohort, 'Splus_AUROC'], atol=1e-9, rtol=0):
            raise ValueError(f'{cohort}: gene perturbation baseline differs from saved pillars')
    for cohort, rep in [('PUCH','reconstructed_tpm'),
                        ('PUCH_alt_sensitivity','provided_log2_fpkm_plus1')]:
        if not np.allclose(gated.loc[gated.cohort.eq(cohort),'Splus_AUROC'],
                           puch.loc[rep,'auroc_splus'],atol=1e-9,rtol=0):
            raise ValueError(f'{cohort}: perturbation baseline differs from source PUCH')

    comparison = pd.read_csv(data / 'perturbation_prior_comparison_summary.csv')
    if comparison.matched_perturbations.sum() != 200 or not comparison.point_and_pair_counts_match.all():
        raise ValueError('Earlier aggregate perturbation cross-check is incomplete')
    if comparison.max_abs_AUROC_or_delta_difference.max() > 1e-10:
        raise ValueError('Modified AUROCs differ from archived aggregate comparator')
    claims = pd.read_csv(data / 'manuscript_numerical_claim_audit.csv')
    if len(claims) != 41 or claims.status.eq('numerical_conflict').any():
        raise ValueError('Manuscript numerical ledger needs review')
    if claims.status.eq('reported_only_unverified').sum() != 4 or claims.status.eq('different_preprocessing_unresolved').sum() != 1:
        raise ValueError('Reported-only and Riaz discrepancy labels have changed')

    image_names = ('CP_gene_perturbation_heatmap.png',
                   'CP_gene_perturbation_PUCH_sensitivity.png',
                   'CP_gene_perturbation_Riaz_new_reconstruction.png',
                   'Riaz_reconstruction_provenance.png')
    images = {name: inspect_png(figures / name) for name in image_names}
    return {
        'public_artifact_consistency': 'PASS',
        'source_verified_development_baselines': 201,
        'source_perturbations_compared_to_prior': 200,
        'released_figures_checked': images,
        'manuscript_claims_checked': len(claims),
        'full_manuscript_reproduction': 'INCOMPLETE',
        'outstanding': list(NOT_YET_REPRODUCED),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, help='Optional local JSON report; use a private/ignored directory')
    args = p.parse_args()
    report = check()
    serialized = json.dumps(report, indent=2) + '\n'
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(serialized)
    print(serialized)


if __name__ == '__main__':
    main()
