# Aggregate cross-check against the archived perturbation table

[`perturbation_prior_comparison_summary.csv`](../results/tables/perturbation_prior_comparison_summary.csv) compares **source-recalculated** estimates in the historical-gated public CSV against the earlier aggregate `gene_perturbations(1).csv`. The archived CSV is used solely as a comparator, not as a substitute for computing new AUROCs from patient-level source inputs. It is not redistributed here.

For each of Hugo, Gide, Liu, PUCH primary and PUCH alternate, the script matches ten CP genes by four single-gene modifications (40 rows per cohort/representation; 200 total). Each of the five point metrics (S+ AUROC, S0 AUROC, modified AUROC, and the two deltas) agrees to floating precision; responder/nonresponder pair-transition counts agree exactly. The two PUCH rows represent different preprocessing of **the same 55 patients**, not independent cohorts.

The largest difference in a reported percentile-bootstrap interval limit is about 0.00871. Those limits used fresh class-stratified paired draws with seed 20261207, so matching the prior interval endpoints was not required. These differences do not establish multiplicity-adjusted gene-level inference.

The historical Riaz rows remain NA and have no estimable point values to compare. The new Riaz source-based sensitivity is evaluated separately against an independent R analysis under both 22,187-row and 22,065-mapped-row universes. Its historical 49-person baseline does not reproduce.

## Recompute the comparison locally

```bash
python scripts/compare_prior_perturbations.py \
  --current results/tables/gene_perturbations_five_cohorts.csv \
  --prior /path/to/gene_perturbations_original.csv \
  --output /path/to/aggregate-only-comparison.csv
```

The script fails if any new key lacks an archived comparison, a point estimate or pair count changes beyond 1e-10, or an expected cohort has fewer than 40 modified estimates. Source-expression reproduction remains the primary verification gate.
