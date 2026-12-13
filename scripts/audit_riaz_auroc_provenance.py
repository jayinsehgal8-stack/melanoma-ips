#!/usr/bin/env python3
"""Compare archived and source-reconstructed Riaz scores; publish aggregates only."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def pair_credits(scores: np.ndarray, labels: np.ndarray) -> np.ndarray:
    positive = scores[labels == 1]
    negative = scores[labels == 0]
    return (positive[:, None] > negative) + 0.5 * (positive[:, None] == negative)


def audit(archived: pd.DataFrame, reconstructed: pd.DataFrame) -> dict:
    old = archived.loc[archived.cohort == 'Riaz'].set_index('patient')
    new = reconstructed.loc[reconstructed.reconstruction_variant == 'primary_all22187'].set_index('patient')
    if len(old) != 49 or len(new) != 49 or old.index.has_duplicates or new.index.has_duplicates or set(old.index) != set(new.index):
        raise ValueError('Riaz must have exactly 49 matched unique patients')
    new = new.loc[old.index]
    y = old.response.to_numpy(dtype=int)
    if not np.array_equal(y, new.response.to_numpy(dtype=int)) or set(y) != {0, 1} or y.sum() != 10:
        raise ValueError('Riaz labels must agree: 10 responders and 39 nonresponders')
    before = pair_credits(old.original_IPS_rawAZ.to_numpy(dtype=float), y)
    after = pair_credits(new.S_plus.to_numpy(dtype=float), y)
    delta = after - before
    errors = np.abs(old[['MHC','CP','EC','SC']].to_numpy() - new[['MHC','CP','EC','SC']].to_numpy())
    totals = np.abs(old.original_IPS_rawAZ.to_numpy() - new.S_plus.to_numpy())
    old_s0 = old[['MHC','EC','SC']].sum(axis=1).to_numpy()
    new_s0 = new[['MHC','EC','SC']].sum(axis=1).to_numpy()
    n_pairs = int(before.size)
    result = dict(
        cohort='Riaz', patients=len(old), responders=int(y.sum()), nonresponders=int(len(y)-y.sum()),
        responder_nonresponder_pairs=n_pairs, archived_Splus_pair_credits=float(before.sum()),
        source_Splus_pair_credits=float(after.sum()), archived_Splus_AUROC=float(before.mean()),
        source_Splus_AUROC=float(after.mean()), source_minus_archived_AUROC=float(delta.mean()),
        improved_pairs=int((delta > 0).sum()), worsened_pairs=int((delta < 0).sum()),
        unchanged_pairs=int((delta == 0).sum()),
        archived_S0_AUROC=float(pair_credits(old_s0, y).mean()),
        source_S0_AUROC=float(pair_credits(new_s0, y).mean()),
        archived_reversed_AUROC=float(pair_credits(2*old_s0-old.original_IPS_rawAZ.to_numpy(), y).mean()),
        source_reversed_AUROC=float(pair_credits(2*new_s0-new.S_plus.to_numpy(), y).mean()),
        patients_matching_all_pillars_and_Splus_at_1e8=int(((errors <= 1e-8).all(axis=1) & (totals <= 1e-8)).sum()),
        max_pillar_abs_difference=float(errors.max()), max_Splus_abs_difference=float(totals.max()),
        provenance='archived scores versus new source preprocessing; historical source baseline unverified',
    )
    if n_pairs != 390 or not np.isclose(result['archived_Splus_AUROC'], 152/390, atol=1e-12) or not np.isclose(result['source_Splus_AUROC'], 155/390, atol=1e-12):
        raise ValueError('Input scores do not match the documented Riaz comparison')
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archived', type=Path, required=True, help='Private archived patient-level score CSV')
    parser.add_argument('--reconstructed', type=Path, required=True, help='Private source-derived patient-level score CSV')
    parser.add_argument('--output', type=Path, required=True, help='Aggregate output CSV only')
    args = parser.parse_args()
    result = audit(pd.read_csv(args.archived), pd.read_csv(args.reconstructed))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([result]).to_csv(args.output, index=False)
    print(f"Riaz: {result['archived_Splus_AUROC']:.6f} archived; {result['source_Splus_AUROC']:.6f} reconstructed; {result['improved_pairs']} improved pairs")


if __name__ == '__main__':
    main()
