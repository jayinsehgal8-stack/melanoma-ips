# Riaz source-based sensitivity analysis

The attached `JAYIN LOOK ITS RIAZ` archive supplies a current NCBI gene annotation file, the Riaz expression matrix, and an R analysis bundle. This enables a **new source-based sensitivity analysis**. It does not recover the historical gene universe or reproduce the saved historical Riaz scores.

## What this adds

- A base-R implementation of the source-based Riaz reconstruction and ten-gene perturbation calculations.
- An input SHA-256 manifest and integrity checks in the local bundle.
- Two explicitly labeled scoring universes: all rows in the source matrix and mapped rows only.
- A comparison against the saved Riaz patient scores that preserves a failed historical-match gate rather than tuning preprocessing to force agreement.

The archive does **not** contain the historical 20,716-gene scoring list or the original Entrez-to-symbol mapping/filtering procedure. The current NCBI annotation is not a substitute for that historical mapping. Treat these results as a separately labeled sensitivity analysis and keep them out of reference-matched primary cohort summaries.

## What the public Riaz analysis code establishes

The authors' public [`rnaseq/TableS6.A.R`](https://github.com/riazn/bms038_analysis/blob/137111c38a32f8626ee6a436e14ac667bd31b1e7/rnaseq/TableS6.A.R)
script documents a related differential-expression workflow. It uses
`org.Hs.eg.db::mapIds` with `multiVals="first"` when annotating differential-
expression result rows, applies count/variance filters for that analysis, and
excludes four pretreatment samples from that differential-expression run. This
is useful provenance for that specific RNA-seq analysis, but it does **not**
establish the mapping, gene universe, or eligibility used for the historical
IPS patient scores. The 20,716-gene scoring universe remains unrecovered.

## Run locally

Unzip `JAYIN LOOK ITS RIAZ.zip`, then extract its nested `riaz_ips_r_project.zip`. The nested `riaz_r_codex_bundle` directory is the input root. Run from a repository checkout:

```bash
Rscript --vanilla scripts/riaz_source_sensitivity/run_analysis.R /path/to/riaz_r_codex_bundle
```

The local bundle needs its `SHA256_manifest.csv`, `source/`, `reference/`, and `ips/IPS_genes.txt` files. The script writes patient-level scores, sample mappings, contribution tables, and audit outputs into `outputs/` inside that bundle. Keep the input bundle and its generated outputs outside the Git checkout and do not commit them.

Requirements: R 4.3 or newer and `sha256sum`. The supplied archive includes a previous run log; the repository-adapted script was not rerun in this environment because R is unavailable.

## The other archive

`ips_analysis_bundle.zip` contains a Python perturbation workflow, methods, figures, and generated tables. It is useful as an audit/reference bundle, but its results overlap substantially with scripts and analyses already in this repository. Its generated outputs are not copied here. It does not include the missing historical LOCO/ridge model implementation or predictions.

## Inputs deliberately kept local

The Riaz bundle includes expression data, clinical labels, patient-level score references, sample mappings, and generated patient-level results. The published repository contains only the reusable analysis code and this documentation. The supplied IPS definition and original IPS R implementation also remain local because their redistribution terms have not been established.
