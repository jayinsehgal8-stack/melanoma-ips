# Reproducibility status

This page records what this repository has actually verified. A reported
number or archived output alone is not evidence of independent reproduction.

| Analysis/component | Status | Evidence and remaining work |
| --- | --- | --- |
| IPS feature/pillar scorer | Partial reproduction | Python implementation follows the supplied R scoring logic; synthetic tests and PUCH aggregate checks pass. The upstream ICBI repository's BSD-3-Clause license is identified and documented. Direct R execution and full feature-behavior verification remain outstanding. |
| PUCH architecture AUROCs | Reproduced for supplied inputs | Both supplied log2(FPKM+1) and reconstructed log2(TPM+1) aggregates regenerate. S+/S− and paired DeLong results match the supplied audit to three decimals. Original RSEM source and transformation provenance remain unresolved. |
| PUCH input provenance | Partially verified | Uploaded expression and clinical files match the authors' public-repository Git blobs, whose repository has no declared license. The paper reports STAR/RSEM FPKM, log2 transformation, and additional housekeeping-gene normalization; the public loader's quantile-normalization docstring conflicts with its implementation. The supplied matrix's full processing provenance remains unresolved. |
| PUCH response mapping | Partial | 55 matched pretreatment samples map to 14 responders and 41 nonresponders under 1=CR/PR, 0=PD, −1=SD. Confirm against original clinical source before confirmatory claims. |
| Paired AUROC and ranking utilities | Synthetic tests passed in CI | AUROC, paired difference, DeLong inference, bootstrap interval, and ranking decomposition are tested on synthetic fixtures. These are statistical primitives, not a full clinical analysis pipeline. |
| Four-cohort architecture AUROCs | Reaggregated from saved patient-level pillars | The script reproduces S+, S0, and S− AUROCs; Hugo, Gide, and Liu pillars are also independently reproduced from source expression within 1e-8. Riaz historical pillars do not reproduce. |
| CP versus S0 correlations | Reported three-decimal values numerically rechecked | Source-verified Hugo/Gide/Liu, archived Riaz pillars, and primary PUCH TPM reproduce all five displayed correlations locally. Riaz's new reconstruction is reported separately; no private-input aggregate table is published. See [CP correlation audit](cp_s0_correlation_audit.md). |
| Riaz historical IPS | Unresolved; source-based sensitivity independently reproduced | Historical sample-wise gene universe and annotation are not reconciled. The public Riaz Table S6A script documents Entrez-to-symbol annotation for differential-expression result rows, not the historical IPS scoring map or 20,716-gene universe. A Python script matches the separately supplied R sensitivity analysis on all 80 source-based AUROC/delta rows to floating precision; neither new variant passes the 49-person saved-score gate. |
| Hugo/Gide/Liu gene perturbations | Reproduced from source expression | All ten CP contributions sum to CP, and 40 modified AUROCs per cohort match archived aggregate results; 10,000 fresh bootstrap draws have different interval bounds. See [CP audit](CP_perturbation_reproduction.md). |
| Response-gene tests (50-test family) | New source-based reanalysis script available; historical claim not verified | A script computes all 50 gene/cohort tests on two fixed expression scales and checks baseline IPS provenance. Its local aggregate results, original historical testing code, and original per-test p-values are not included; no manuscript association claim is newly certified. See [association rerun](cp_gene_association_reanalysis.md). |
| Inflammation-marker associations | New source-based reanalysis script available; historical claim not verified | A fixed 40-test checkpoint/marker family with two expression scales, Spearman estimates, permutation checks and BH correction can be rerun locally. The original family, per-test outputs and code remain missing; the private-input aggregate results are not in the public repository. See [correlation rerun](inflammation_association_reanalysis.md). |
| LOCO ridge and learned CP coefficient | Historical summary only; new one-parameter CP LOCO rerun available | An independently specified, leakage-checked one-parameter grid and four-cohort holdout script evaluates archived and new-Riaz sensitivity scenarios, with optional PUCH scoring. It does not reconstruct the manuscript's missing ridge/elastic-net code, predictions, or historical tuned coefficient. See [independent LOCO rerun](independent_cp_lambda_loco.md). |
| Published biomarker benchmarking | Partial/archived | Definitions, cohort input compatibility, and selected discrepancies remain unresolved. |
| CP perturbation figures | Generated exploratory figures | Three heatmaps and an aggregate Riaz provenance diagram are present with figure scripts; the Riaz provenance diagram requires local patient-level difference data. These are not the complete manuscript display set. |

## Integrity requirements

1. Do not infer preprocessing choices from a desired score.
2. Verify at patient level; a matching AUROC is not sufficient evidence of
   matching scores.
3. Keep exploratory sensitivity results separate from reference-matched
   primary results.
4. Record scripts, versions, input hashes, seeds, tolerances, and corrections.
5. Do not claim a full manuscript reproduction until a clean checkout regenerates
   every published numerical display from documented inputs.

The identifier-free [development baseline summary](../results/tables/development_baseline_reconstruction_summary.csv) can be regenerated locally using [the source-expression audit script](../scripts/reproduce_development_baselines.py); patient-level reference scores are never written to the public output. Riaz is excluded from this verified baseline gate.

The [aggregate prior-analysis cross-check](../results/tables/perturbation_prior_comparison_summary.csv) covers 200 modified source-derived estimates across Hugo, Gide, Liu and two PUCH representations. Point AUROCs and pair transitions agree; fresh bootstrap limits can differ. This comparison does not make Riaz's historical baseline reproducible.

The [manuscript display inventory](manuscript_display_inventory.md) distinguishes available aggregate figure scripts from reported-only learned-model and comparator tables.

A [Python package audit](../results/tables/ips_package_source_parity_summary.csv) independently matches all four saved pillars plus raw S+ for Hugo 26/26, Gide 73/73 and Liu 102/102 from original expression. [Reference-code structural checks](ips_reference_implementation_audit.md) also distinguish the original R positional group layout, the project's alias correction and the original 0–10 display map. The original R script was reviewed but not executed during this audit. A [draft manuscript claim ledger](../results/tables/manuscript_numerical_claim_audit.csv) checks selected reported numbers; it does not verify the learned-model and biomarker-comparator analyses.

On 2026-12-17, the source baseline and package scorer were freshly rerun from
the supplied local Hugo, Gide, and Liu matrices: all 201 saved pillar sets
matched within absolute 1e-8. The ten-gene perturbation rerun reproduced all
200 archived point-estimate comparisons across those three cohorts and both
PUCH representations (maximum absolute differences were zero at printed
precision); bootstrap intervals used new draws. The 100-test CP gene/response
and 80-row checkpoint/marker exploratory panels also reran with 100,000 shared
permutations per cohort and expression scale (Holm families of 50 and BH
families of 40 tests per scale, respectively) and aggregate-only private outputs. Their historical
test-family definitions and manuscript-level p-values remain unreconciled. A
four-cohort fixed-grid CP LOCO exploratory run completed from saved pillars; it
is not the manuscript's learned ridge/elastic-net analysis. The Python source
Riaz reconstruction freshly failed the historical score gate (0/49 patients
matching all five saved quantities) and remains sensitivity-only. These local
derived outputs are not committed. In this workspace `pytest` and `Rscript`
were unavailable, so the test suite and repository-adapted R workflow were not
freshly run here; the archived R log is not represented as a fresh execution.

The [clean-checkout preflight](clean_checkout_preflight.md) runs in CI using checked-in aggregate data and figure files, and reports the scientific tasks still incomplete. Passing it does not establish full manuscript reproduction.
