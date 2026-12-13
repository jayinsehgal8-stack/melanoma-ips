# Methodological notes

## Original IPS reference

The historical IPS algorithm was defined by Charoentong et al. (2017), including a signed 4-pillar aggregate (MHC, CP, EC, SC) built from 26 immune features and a broader gene list. The **raw four-pillar score** is used for ranking comparisons here; it is distinct from the original bounded displayed IPS scale.

The supplied reference R script standardizes expression **within each patient** using the measured expression vector's mean and sample standard deviation (`sd`, denominator `n-1`), aggregates within feature names, weights features, then averages features by pillar. Missing-gene behavior must reproduce the R implementation, including when an entire feature is absent.

## CP perturbations

For a properly reconstructed signed contribution `c_j` from CP gene `j`, keeping all other terms fixed:
- Ablation: `S+ - c_j`
- Reversal: `S+ - 2*c_j`
- Addition to CP omission: `S0 + c_j`
- Reversed addition to CP omission: `S0 - c_j`

The CP pillar includes eight negative and two positive contributions: PDCD1, CTLA4, LAG3, TIGIT, HAVCR2, CD274, PDCD1LG2, IDO1 (negative); CD27 and ICOS (positive). Their **entire** signs reverse under whole-pillar reversal.

Statistical inference should use the same eligible patients for paired AUROC contrasts. Development-cohort architecture selection makes those comparisons exploratory. Single-gene perturbation confidence intervals are pointwise unless multiplicity adjustments are explicitly performed.

## Cohort-specific qualifications

- Riaz: alternate Entrez-to-symbol / scoring-universe reconstruction does not reproduce historical patient-level pillars.
- Gide: normalized counts must not be mislabeled as TPM.
- PUCH: reconstructed TPM depends on interpreting the supplied matrix as log2(FPKM+1) across 20,293 available genes; original RSEM files were not independently verified.

## Scope of included software

The Python package implements sample-wise standardization, IPS feature-group and pillar aggregation from a supplied gene-definition table, alias fallback, and auditable score perturbation/statistics primitives. Synthetic tests cover these functions. The PUCH workflow reproduces aggregate results from supplied local files, but does not replace the original R implementation or establish full multi-cohort reproduction.


## Reference implementation comparison

The original R IPS score has two outputs of interest: the raw four-pillar sum `AZ` used for the AUROC analysis and the clipped/rounded 0–10 IPS display map. The Python package now implements and tests both. The original R script has exact symbol lookup; the limited alias fallback used to reproduce corrected project scores is an explicitly separate preprocessing correction. [Read the reference implementation audit](ips_reference_implementation_audit.md) before claiming score parity or interpreting gene-coverage counts.
