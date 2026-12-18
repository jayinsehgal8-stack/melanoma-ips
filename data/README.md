# Data access and handling

Raw expression matrices and sample-level clinical records are intentionally
not distributed in this repository. The analysis uses local copies of the
PUCH expression/clinical files, IPS reference files, other cohort expression
files, supplementary tables, a project workbook, and patient-level score
material. Those inputs were screened for sample-level content; only the
aggregate PUCH reproduction table is included in the public repository.

## PUCH reproduction inputs

The PUCH expression and clinical files match the files in the authors'
[`xmuyulab/ims_gene_signature` data directory](https://github.com/xmuyulab/ims_gene_signature/tree/main/data):

- `mel_puch_exp_data.csv`
- `mel_puch_cli_data.csv`

The original IPS gene definitions are a separate required input. The supplied
`IPS_genes.txt` is an exact match to the file in the upstream
[`icbi-lab/Immunophenogram` repository](https://github.com/icbi-lab/Immunophenogram/tree/ac95e6f573a8d3138a161c99e806316065b42faf),
which contains a BSD-3-Clause license. The original file is not bundled here;
any future reuse must preserve the separate upstream license notices and
disclaimer. This does not change the licensing status of the PUCH authors'
`ims_gene_signature` data repository, which has no declared license. Public
availability alone is not permission to redistribute those cohort data.

To reproduce the aggregate table, obtain permitted copies locally and run the
command in [PUCH reproduction](../docs/PUCH_reproduction.md). The command
records SHA-256 hashes and outputs aggregate metrics only. Do not add source
matrices, clinical records, or patient-level predictions to Git.

## Other supplied research material

The uploaded archives also contain expression or supplementary materials
associated with GSE91061, GSE78220, Gide et al., and additional melanoma
biomarker cohorts, along with clinical workbooks and saved patient-level
scores. They remain local-only. Their cohort mapping, eligibility rules,
redistribution permissions, and ability to reproduce the saved historical
scores have not yet been verified in this repository.

The PUCH response codes used by the current script are `1 = CR/PR`, `0 = PD`,
and `-1 = SD` (both nonresponse codes map to 0). Verify this mapping against
the original clinical source before confirmatory use. Record each source URL,
access date, file checksum, permissions, transformation, measured gene
universe, and patient-matching rule for future cohort migrations.
