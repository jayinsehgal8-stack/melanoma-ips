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
| `IPS_genes.txt` | 162-row reference table defining 160 unique genes and 26 features; exact match to upstream ICBI at commit `ac95e6f573a8d3138a161c99e806316065b42faf` | Not committed; upstream repository contains a BSD-3-Clause license; preserve its notices and disclaimer if redistributing |
| `IPS.R` | Original ICBI reference implementation at the same upstream commit | Not committed; upstream repository contains a BSD-3-Clause license; preserve its notices and disclaimer if redistributing |

The upstream [ICBI license](https://github.com/icbi-lab/Immunophenogram/blob/ac95e6f573a8d3138a161c99e806316065b42faf/LICENSE)
is BSD-3-Clause; the supplied [IPS gene table](https://github.com/icbi-lab/Immunophenogram/blob/ac95e6f573a8d3138a161c99e806316065b42faf/IPS_genes.txt)
matches that commit byte-for-byte. This is separate from the authors' PUCH
[`ims_gene_signature` data repository](../data/README.md), whose GitHub metadata
has no declared license. Public access does not establish redistribution
rights for those cohort files. SHA-256 hashes of the local PUCH inputs used for
the aggregate output are included in `results/tables/puch_architecture_reproduced.csv`.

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

## All-cohort source files and local verification

The following are the exact files supplied in the current workspace and used
for the fresh source-expression checks. File sizes and SHA-256 values identify
these particular copies; they do not establish upstream version, redistribution
rights, or historical eligibility. The files and all patient-level references
remain outside this repository.

| Cohort/source file | Supplied units and applied transformation | Local matching result | Bytes | SHA-256 |
| --- | --- | --- | ---: | --- |
| Hugo `GSE78220_PatientFPKM.xlsx` | FPKM; per-biopsy TPM; average the two Pt27 biopsy TPM profiles; `log2(TPM+1)` | 26/26 saved-reference patients scored; original selection/eligibility rule not independently recovered | 7,145,318 | `ae3b044f23a0a4cd2859da36726a220856c35216a169c17f93dfc3bd20b04de6` |
| Gide `cancercell_normalized_counts_genenames.txt` | Supplied normalized counts; duplicate gene rows averaged; `log2(expression+1)` | 73/73 saved-reference patients scored; original sample eligibility not independently recovered | 23,989,026 | `dcee931b0927a9dd3cd20a8778ef62aa1661790befe4aa55ee7e0dd364a34cf6` |
| Liu `41591_2019_654_MOESM3_ESM.txt` | Supplied expression matrix; `log2(expression+1)` | 102/102 saved-reference patients scored; original sample eligibility not independently recovered | 35,614,392 | `80d3a6e6ec7a2c89101ed9f1c9078dda32c2f7152fb20d0e24edcadf37871553` |
| PUCH `mel_puch_exp_data.csv` | Supplied log2(FPKM+1); inverse transform to FPKM, per-sample TPM, then `log2(TPM+1)` for primary reconstruction; supplied log2 representation retained as sensitivity | 55/55 expression samples matched to the supplied clinical table; response mapping follows the documented local `response > 0` rule; original quantification and eligibility remain unverified | 16,844,340 | `c0a0899b754d22de017e145156ab43acaa342f124dd9e19b1d8ec5add44a5065` |
| PUCH `mel_puch_cli_data.csv` | Clinical/response metadata; not an expression unit | 55 expression samples matched; the 60-row clinical table contains records beyond the expression set | 1,351 | `5e85f403aec37c180842cc40184a08f6ca2964080abc2b398d8601926aaec56d` |

The exact supplied IPS feature table used by these audits is 3,153 bytes,
SHA-256 `fe55970b3d0e9db813ff7849b0a29b2db05353ba1f60b0c9bf3b01b5d7f5ab56`.
It defines 160 unique genes and 26 feature groups and matches the upstream ICBI
file at the commit above. The upstream BSD-3-Clause terms are separate from
this project's MIT license. The all-cohort manifest is still incomplete:
upstream version identifiers, author-defined inclusion and
exclusion criteria, original quantification provenance, and licensing/permission
evidence are not available for every cohort. Riaz's current-annotation sensitivity
inputs are documented separately below and must not be used as a substitute for
its missing historical mapping and 20,716-gene universe.

## Public Riaz analysis source

NCBI GEO describes GSE91061 as 109 samples (51 pretreatment and 58 on-treatment),
with an hg19 Entrez-ID matrix and normalized FPKM produced using DESeq2 1.12.4.
The public [Riaz Table S6A script](https://github.com/riazn/bms038_analysis/blob/137111c38a32f8626ee6a436e14ac667bd31b1e7/rnaseq/TableS6.A.R)
uses `org.Hs.eg.db::mapIds(..., multiVals="first")` to annotate differential-
expression results and applies count/variance filters for that analysis. It
also excludes four pretreatment samples for that analysis. These details
document a related RNA-seq workflow, not the IPS scoring mapping or eligibility
rules: the script does not supply the historical 20,716-gene IPS universe or
show that its DEG filters were used for IPS scoring. See the
[GSE91061 record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061)
and keep this evidence separate from the Riaz source-based sensitivity.

## PUCH processing provenance discrepancy

The PUCH paper reports GRCh37 alignment with STAR, gene-level FPKM quantification
with RSEM, log2 transformation, and a further normalization that subtracts the
mean of 20 housekeeping-gene log2 values. The public
[`load_data.py`](https://github.com/xmuyulab/ims_gene_signature/blob/275be3c340e4cba698d085bc1a875b92dd45602c/src/load_data.py)
docstring describes the input as quantile-normalized, but its loader does not
perform quantile normalization; it conditionally applies `log2(x+1)` when the
loaded values exceed its threshold. The available paper documentation and
loader therefore do not fully reconcile how the supplied matrix relates to
the paper's housekeeping normalization. The local TPM reconstruction remains a
separately specified sensitivity and does not resolve that provenance question.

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
