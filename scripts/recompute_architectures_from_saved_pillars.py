#!/usr/bin/env python3
"""Recompute architecture AUROCs from a local patient-level pillar table.

This checks the arithmetic and cohort-level AUROCs conditional on saved
MHC/CP/EC/SC values. It does not regenerate those pillars from expression.
Only aggregate results and an input SHA-256 are written.
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from melanoma_ips.ips import architecture_scores
from melanoma_ips.statistics import binary_auroc


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, required=True,
                        help="local CSV with cohort, patient, response, MHC, CP, EC, SC, original_IPS_rawAZ")
    parser.add_argument("--output", type=Path,
                        default=Path("results/tables/development_architecture_auroc_from_saved_pillars.csv"))
    args = parser.parse_args()

    required = {"cohort", "patient", "response", "MHC", "CP", "EC", "SC", "original_IPS_rawAZ"}
    data = pd.read_csv(args.scores)
    if not required.issubset(data.columns):
        raise ValueError(f"Input must contain columns {sorted(required)}")
    if data[["cohort", "patient"]].isna().any().any():
        raise ValueError("Cohort and patient identifiers must be present")
    if data.duplicated(["cohort", "patient"]).any():
        raise ValueError("Patient identifiers must be unique within cohort")
    data["response"] = pd.to_numeric(data["response"], errors="raise")
    if not data["response"].isin([0, 1]).all():
        raise ValueError("Response labels must be binary 0/1")
    score_columns = ["MHC", "CP", "EC", "SC", "original_IPS_rawAZ"]
    data[score_columns] = data[score_columns].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(data[score_columns].to_numpy()).all():
        raise ValueError("Pillar and saved raw scores must be finite")

    input_sha256 = hashlib.sha256(args.scores.read_bytes()).hexdigest()
    rows = []
    for cohort, group in data.groupby("cohort", sort=True):
        indexed = group.set_index("patient")
        pillars = indexed[["MHC", "CP", "EC", "SC"]]
        scores = architecture_scores(pillars)
        y = indexed["response"].astype(int)
        rows.append({
            "cohort": cohort,
            "n": int(len(group)),
            "responders": int(y.sum()),
            "nonresponders": int(len(y) - y.sum()),
            "Splus_AUROC": binary_auroc(y, scores["Splus"]),
            "S0_AUROC": binary_auroc(y, scores["S0"]),
            "Sminus_AUROC": binary_auroc(y, scores["Sminus"]),
            "max_abs_Splus_vs_saved_rawAZ": float((scores["Splus"] - indexed["original_IPS_rawAZ"]).abs().max()),
            "source_sha256": input_sha256,
            "source_status": "recomputed_from_saved_patient_level_pillars",
        })

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.output, index=False, float_format="%.10g")
    print(f"Wrote {len(rows)} aggregate cohort rows to {args.output}; no patient identifiers were written.")


if __name__ == "__main__":
    main()
