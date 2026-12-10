# Reproducibility status

This page records what this repository has actually verified. A reported
number or archived output alone is not evidence of independent reproduction.

| Analysis/component | Status | Evidence and remaining work |
| --- | --- | --- |
| IPS feature/pillar scorer | Partial reproduction | Python implementation follows the supplied R scoring logic; synthetic tests and PUCH aggregate checks pass. Verify full feature behavior against original source and all cohorts. |
| PUCH architecture AUROCs | Reproduced for supplied inputs | Both supplied log2(FPKM+1) and reconstructed log2(TPM+1) aggregates regenerate. S+/S− and paired DeLong results match the supplied audit to three decimals. Original RSEM source and transformation provenance remain unresolved. |
| PUCH input provenance | Partially verified | Uploaded expression and clinical files match the authors' public-repository Git blobs. That repository has no declared license; original quantification provenance is still not verified. |
| PUCH response mapping | Partial | 55 matched pretreatment samples map to 14 responders and 41 nonresponders under 1=CR/PR, 0=PD, −1=SD. Confirm against original clinical source before confirmatory claims. |
| Paired AUROC and ranking utilities | Synthetic tests passed in CI | AUROC, paired difference, DeLong inference, bootstrap interval, and ranking decomposition are tested on synthetic fixtures. These are statistical primitives, not a full clinical analysis pipeline. |
| Four-cohort architecture AUROCs | Reaggregated from saved patient-level pillars | The script reproduces S+, S0, and S− AUROCs and verifies S+ against the saved raw score to <9e-16. Pillars have not been regenerated from expression; their provenance and eligibility rules remain unverified. |
| Riaz historical IPS | Unresolved | Historical sample-wise gene universe and annotation are not reconciled. Keep alternate reconstruction separate as a sensitivity analysis. |
| Hugo/Gide/Liu gene perturbations | Archived/reported, not reproduced | Recover the source predictions and historical analysis code; re-run all genes and cohorts. |
| Response-gene tests (50-test family) | Archived/reported, not audited | Recover full effects, p-values, eligible samples, and multiplicity code. |
| Inflammation-marker associations | Archived/reported, not audited | Recover exact testing family, covariates, and adjusted outputs. |
| LOCO ridge and learned CP coefficient | Historical summary only | Recover executable model code, nested tuning boundaries, seeds, and predictions; rerun all held-out cohorts. |
| Published biomarker benchmarking | Partial/archived | Definitions, cohort input compatibility, and selected discrepancies remain unresolved. |
| Figures and manuscript displays | Not reproduced | No figure-generation scripts or approved figure set are in this repository. |

## Integrity requirements

1. Do not infer preprocessing choices from a desired score.
2. Verify at patient level; a matching AUROC is not sufficient evidence of
   matching scores.
3. Keep exploratory sensitivity results separate from reference-matched
   primary results.
4. Record scripts, versions, input hashes, seeds, tolerances, and corrections.
5. Do not claim a full manuscript reproduction until a clean checkout regenerates
   every published numerical display from documented inputs.
