# Independent arithmetic check of archived Riaz R results

The source-based Riaz analysis writes patient scores, ten CP contributions per
patient, and 40 perturbations per scoring-universe variant to a **private**
local output directory. The Python verifier reads these outputs and, using a
separate positive–negative pair-credit calculation, derives all modified-score
AUROCs, both baseline deltas and improved/worsened/unchanged pair counts. It
also verifies the CP denominator, signed weights and patient-level pillar sum.

From the repository root, with the extracted R bundle **outside the checkout**:

```bash
python scripts/verify_riaz_r_python_parity.py \
  --scores /path/to/riaz_r_codex_bundle/outputs/riaz_new_patient_scores.csv \
  --contributions /path/to/riaz_r_codex_bundle/outputs/riaz_new_CP_gene_contributions.csv \
  --perturbations /path/to/riaz_r_codex_bundle/outputs/riaz_new_gene_perturbations.csv \
  --public results/tables/gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv
```

Omit `--public` to check only the two local R variants. The optional public
check compares the 40 **new source-based primary** Riaz rows with the already
released aggregate table; it does not substitute historical Riaz scores.
Successful output is an aggregate JSON report with only the check count,
maximum absolute numerical difference and explicit historical-baseline warning.
The verifier does **not** print patient identifiers, response labels or scores.

This check establishes arithmetic consistency of archived R outputs and their
agreement with the checked-in source-based Riaz aggregates. It cannot certify
the R preprocessing from original expression or recover the historical
20,716-gene universe. Bootstrap interval limits are not checked because
resampling streams can differ across R and Python. Keep all three input files
outside the public Git tree; never commit the local output directory.
