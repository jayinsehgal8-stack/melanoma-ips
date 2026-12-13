# Source manifest and upload policy

This repository contains original scoring utilities, synthetic tests, public
aggregate outputs, and documentation. Available research materials were
reviewed locally. Expression matrices, clinical records, patient-level scores,
workbooks, and third-party source files are not copied into this public repo.

## Files used for the PUCH reproduction

| Local input | Role | Repository treatment |
| --- | --- | --- |
| `mel_puch_exp_data.csv` | 20,293-gene expression matrix with 55 samples | Not committed; exact content matches the blob in the authors' public data repo |
| `mel_puch_cli_data.csv` | 60 sample-level response/treatment records; 55 match the matrix | Not committed; exact content matches the blob in the authors' public data repo |
| `IPS_genes.txt` | 162-row reference table defining 160 unique genes and 26 features | Not committed; original redistribution terms were not supplied |
| `IPS.R` | Original ICBI reference implementation | Not committed; source header identifies ICBI copyright and no license was supplied |

The authors' data repository is linked from [`data/README.md`](../data/README.md).
Its GitHub metadata has no declared license. Public access does not establish
redistribution rights. SHA-256 hashes of the local PUCH inputs used for the
aggregate output are included in `results/tables/puch_architecture_reproduced.csv`.

## Other supplied materials, retained locally

The available local project files also include a patient-level all-cohort score CSV, a
clinical/project workbook, QC and erratum summaries, a Riaz/Hugo expression
matrix, GSE91061 and GSE78220 files, Gide-related supplementary matrices, and
additional supplementary clinical/biomarker tables. Several contain sample
identifiers, individual expression values, or clinical attributes. Those raw
files were not committed. The patient-level score CSV was used locally to
recompute cohort-level architecture AUROCs; only the aggregate table and its
input hash were committed. The aggregate QC and erratum summaries were
excerpted into the results and correction-history documents with explicit
reported-not-reproduced labels. Hugo, Gide and Liu expression inputs now reproduce all 201 saved patient-level original IPS baselines under documented preprocessing. Riaz does not; broader reuse-term and historical-input review remains open.

The local `FINAL_AUDIT_REPORT` references supporting scripts and files that
were not present in the provided archives, including the historical
perturbation pipeline, full prediction files, and expression-conversion
verification records. Its PUCH numbers were independently re-run here from the
provided local matrix, metadata, and gene table; other claims in that report
remain archived claims until their inputs and code are recovered.

## Reproduction priorities

1. Complete source and licensing review before distributing any original IPS
   code, gene definitions, or cohort data.
2. Recover full cohort input manifests and eligibility/matching rules.
3. Keep Hugo/Gide/Liu source-expression baseline checks reproducible, and recover Riaz's historical 20,716-gene annotation/filtering before claiming its saved scores agree; maintain Riaz's new mapping as sensitivity-only.
4. Preserve the 200 source-recalculated perturbation cross-checks; recover and execute original LOCO, comparator, and association analysis implementations.
5. Regenerate manuscript tables and figures from documented inputs and scripts.
6. Add only outputs cleared for redistribution; never upload patient-level
   expression, labels, or predictions to this public repository.
