# Independent one-parameter CP coefficient LOCO rerun

The original learned-model scripts, fold predictions, tuning grids and bootstrap procedure are not in the supplied archives. [`independent_loco_cp_lambda.py`](../scripts/independent_loco_cp_lambda.py) therefore defines a **new, reproducible exploratory analysis**, not a reproduction of the manuscript's reported learned-model AUROCs, nested ridge fits or confidence intervals.

The candidate score is `S(λ) = MHC + EC + SC + λ × CP`. The **fixed, prespecified** λ grid is −2 to +2 in increments of 0.25 (17 candidates); λ = +1 is original IPS, λ = 0 is CP omission and λ = −1 is reversal. The four development cohorts are Hugo, Riaz, Gide and Liu. In each outer leave-one-cohort-out (LOCO) split, only the other three cohorts enter selection. For each grid value, each of those three cohorts serves as a separate inner validation cohort; the selection criterion is the equal-cohort mean AUROC minus the population standard deviation across the three AUROCs. Since each candidate is a fixed formula, there are no inner-fitted patient parameters. Ties choose the candidate closest to zero, then the lower λ. The selected formula is scored once on the untouched outer cohort. A final four-cohort training selection is optionally evaluated in the **55 original PUCH patients**, without PUCH contributing to selection. It evaluates both reconstructed TPM (primary) and supplied log2(FPKM+1) (alternate) representations with the **same selected λ**; these are the same patients, not two cohorts.

Run the full local audit using permitted private inputs:

```bash
python scripts/independent_loco_cp_lambda.py \
  --saved /private/final_patient_level_scores_all_cohorts.csv \
  --riaz-source-scores /private/riaz_new_patient_scores.csv \
  --puch-expression /private/mel_puch_exp_data.csv \
  --puch-clinical /private/mel_puch_cli_data.csv \
  --genes /private/IPS_genes.txt \
  --output /private/results/independent_loco_cp_lambda.csv
```

The `--riaz-source-scores` and PUCH input group can be omitted for an archived-pillar-only four-cohort development run. The script checks the saved S+ arithmetic and all four saved cohort architecture AUROCs against checked-in aggregates; the new Riaz 49-patient sensitivity must match the existing public source-based S+ AUROC; PUCH source expression must match its public baseline. Historical and new-source Riaz variants are **separate scenarios**, not independent patient cohorts. Only cohort-level aggregates are written and the output is restricted to a private directory.

The local full run completed both development scenarios and both PUCH representations, yielding 12 scenario/cohort aggregate rows; reported fixed-formula baselines matched the public tables. The selected lambda and AUROCs are **new post hoc outcomes** and are not committed. This run does not replace the original manuscript's missing ridge/elastic-net results, and training choices are not independent of the history that motivated CP reversal. Historical Riaz preprocessing, original learned-model code/predictions, and full-model selection uncertainty remain unresolved. Do not interpret any apparent holdout differences as prospective validation, biological mechanism, or clinical utility.
