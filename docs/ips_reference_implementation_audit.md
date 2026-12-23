# Original IPS feature and score audit

The supplied 2016 `IPS.R` and `IPS_genes.txt` were inspected locally and match files in the upstream [ICBI Immunophenogram repository at commit `ac95e6f573a8d3138a161c99e806316065b42faf`](https://github.com/icbi-lab/Immunophenogram/tree/ac95e6f573a8d3138a161c99e806316065b42faf). That repository contains a BSD-3-Clause license. The original files are not redistributed here; any future redistribution must preserve the upstream license notices and disclaimer. This page describes the checks applied to the Python implementation without claiming that the published R script was executed in this repository.

## Structural comparison

| IPS step in supplied R script | Public Python behavior | Evidence / qualification |
| --- | --- | --- |
| Read gene-expression matrix with unique HGNC row names; inputs described as `log2(TPM+1)` | `score_pillars` accepts a gene-by-sample matrix already on its scoring scale | Study-specific inputs are converted separately. Gide author-normalized counts and PUCH inferred TPM are not independently certified TPM. |
| Per patient, `mean(GE)` and R `sd(GE)` | `within_sample_zscores` uses the full measured gene universe and sample `ddof=1` | Missing/nonfinite expression is rejected explicitly in Python. |
| Feature order is `unique(IPSG$NAME)`; gene-level mean omits missing values; feature weight is the mean of its gene weights | `score_pillars` groups in file order, averages present gene z-scores and multiplies by mean feature weight | `validate_reference_definition` guards the original positional feature layout and constant within-feature weights. A fully absent feature propagates missingness to the pillar. |
| Positional groups 1–10 MHC, 11–20 CP, 21–24 EC, 25–26 SC | Four pillars aggregate the same 10/10/4/2 groups | Supplied reference table has 162 rows, 160 distinct genes, 26 feature groups; HLA-DPA1 and HLA-DPB1 occur twice in *different* groups. |
| CP contains 8 negative and 2 positive single-gene groups | Original signed gene contributions use a denominator of ten | In the supplied file the CP rows are `PDCD1, CTLA4, LAG3, TIGIT, HAVCR2, CD274, PDCD1LG2, CD27, ICOS, IDO1`. Its **file order puts IDO1 last**, even though some draft figure labels list it before CD27/ICOS. |
| `AZ = sum(MHC, CP, EC, SC)` | `architecture_scores` uses raw four-pillar sums | Published analysis uses raw AZ for AUROC, avoiding extra ranking ties from the displayed integer score. |
| `ipsmap`: ≤0 maps to 0; ≥3 maps to 10; otherwise `round(10×AZ/3, 0)` | `ips_display_score` uses the same clamping and nearest-even integer rounding | This displayed scale is **not** the raw score used for manuscript AUROC. No patient-level archived displayed IPS reference was supplied for an additional direct comparison. |

The original R code performs exact symbol lookup; it does **not** perform alias fallback. This project's historical erratum added `IARS→IARS1`, `DARS→DARS1`, and `SDPR→CAVIN2` only when the original symbol is absent. In the 201-patient Hugo/Gide/Liu source audit, `SDPR→CAVIN2` was used in Liu; neither of the other two aliases was needed in these three cohorts. This difference should be identified as a documented preprocessing correction rather than attributed to unmodified `IPS.R`.

The independently implemented package scorer, separate from the earlier cohort-specific audit function, matches saved MHC, CP, EC, SC, and raw S+ values in Hugo **26/26**, Gide **73/73**, and Liu **102/102** at absolute tolerance 1e-8. The [aggregate package audit](../results/tables/ips_package_source_parity_summary.csv) reports maximum errors and identifier-free alias usage. Regenerate it with:

```bash
python -m pip install -e '.[analysis]'
python scripts/verify_package_scorer.py \
  --hugo-fpkm /path/to/GSE78220_PatientFPKM.xlsx \
  --gide-counts /path/to/cancercell_normalized_counts_genenames.txt \
  --liu-expression /path/to/41591_2019_654_MOESM3_ESM.txt \
  --genes /path/to/IPS_genes.txt \
  --reference /path/to/final_patient_level_scores_all_cohorts.csv \
  --output /path/to/identifier-free-summary.csv
```

An R runtime was unavailable during this audit. These tests compare the original script's logic, the supplied definition's layout, and independent Python results against historical saved patient scores; they do not constitute a fresh side-by-side execution of `IPS.R` or a solution to Riaz's unrecovered historical 20,716-gene universe.
