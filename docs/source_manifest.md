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

## Riaz source-based sensitivity input manifest

These inputs are from the private `riaz_r_codex_bundle`; files and patient-level
outputs remain outside the repository. The listed digests identify the exact
inputs.

| Input | Version/units and role | SHA-256 |
| --- | --- | --- |
| `source/riaz_hg19_fpkm.csv.gz` | Supplied hg19 Entrez FPKM matrix; 22,187 rows × 109 columns | `987c7637e72ff5ad9c9630b0ee959064713cd8f57348d05003fb85a2f4cc43d5` |
| `source/Homo_sapiens.gene_info.gz` | Current NCBI annotation, not historical Riaz mapping | `fe3b04f84ee1b7fb77bdc452f0bc3253b0715d718cb5dc7f273ed6a518ef9d33` |
| `reference/final_patient_level_scores_all_cohorts.csv` | Saved patient scores and response labels | `265236ea3ef7cba956827f52eb7782f8f6541939e40a9bc42526abbf8fdb2a12` |
| `ips/IPS_genes.txt` | Supplied 162-row IPS feature definition | `fe55970b3d0e9db813ff7849b0a29b2db05353ba1f60b0c9bf3b01b5d7f5ab56` |

The 49 Riaz records with labels were matched to one unique pretreatment
expression column containing the patient identifier and `_Pre_`. Of 51 such
columns, 49 matched uniquely; 10 labels were CR/PR and 39 SD/PD. This is the
available analysis set, not a recovered original eligibility procedure.
Transformations were FPKM to TPM per sample over all 22,187 rows, then
`log2(TPM + 1)` and within-sample z-scores. The primary standardization uses all
rows; the sensitivity standardizes the 22,065 currently mapped rows while
retaining the original TPM denominator. The local SHA manifest covers all 13
input and code files and was verified; it is not committed because the bundle
includes patient-level materials.
