# Development-cohort architecture AUROCs from saved pillars

The supplied local `final_patient_level_scores_all_cohorts.csv` contains saved
MHC, CP, EC, and SC values for 250 patients across Hugo, Riaz, Gide, and Liu.
The script below recomputes S+, S0, and S− from those saved pillars and
calculates cohort AUROCs. It also checks that recomputed S+ agrees with the
file's `original_IPS_rawAZ` column.

```bash
python -m pip install -e ".[dev]"
python scripts/recompute_architectures_from_saved_pillars.py \
  --scores /path/to/final_patient_level_scores_all_cohorts.csv \
  --output results/tables/development_architecture_auroc_from_saved_pillars.csv
```

The checked-in table contains aggregate cohort results and the input file's
SHA-256 only. The patient-level score table is not included. Recomputed S+
matches the stored raw score to a maximum absolute difference below `9e-16`
within each cohort, and all three AUROCs match the reported table to three
decimal places.

This is a **conditional reaggregation**, not a full cohort reproduction: it
does not regenerate patient-level pillars from expression, validate sample
eligibility, or establish the provenance of the saved pillar values. Riaz's
historical score discrepancy therefore remains unresolved.
