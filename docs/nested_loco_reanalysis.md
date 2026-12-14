# Exploratory nested LOCO IPS reanalysis

## Scope and provenance

This note records the four-cohort IPS reweighting analysis described in the
user-supplied `melanoma ici project.md` conversation export. The cohort
AUROCs for the original IPS and checkpoint-sign correction were independently
reaggregated from the supplied `final_patient_level_scores_all_cohorts.csv`
in this workspace. The learned-model AUROCs, confidence intervals, coefficient
stability, and training-only selection scores below are transcribed from that
analysis record; the underlying model code and prediction archive were not
included in the current workspace.

The conclusions are exploratory. Candidate B was motivated by earlier results
on these cohorts, so this is not independent validation or evidence of
superiority in a new population.

## Working analysis rules

- **Primary endpoint:** objective response, CR/PR versus SD/PD.
- **Hugo:** baseline samples only; exclude the single on-treatment Pt16 sample;
  convert Pt27A and Pt27B to TPM separately, average their TPM profiles, then
  score one patient profile. The saved analysis includes 26 patients.
- **Riaz:** pretreatment samples only; exclude unknown response labels. The
  saved analysis includes 49 patients. Its historical gene universe and
  annotation mapping remain a separate provenance issue.
- **Gide:** eligible pretreatment samples from both therapy arms; CR/PR is
  response and SD/PD is nonresponse. The saved analysis includes 73 patients.
  Anti-PD-1 monotherapy alone (N=35) is a sensitivity population.
- **Liu:** pretreatment samples before PD-1 therapy; CR/PR versus SD/PD. Exclude
  mixed response (MR), whose class is not established by the supplied source
  records. The saved primary analysis includes 102 patients; the historical
  N=103 analysis is a separate sensitivity comparison.
- **IPS preprocessing:** log2(TPM + 1), then within-sample z-scores across the
  measured gene universe using the sample standard deviation. Pillar
  construction and gene directions follow the official IPS reference files;
  aliases and missing-gene handling are recorded in
  [`correction_history.md`](correction_history.md).

## Candidate definitions

| Candidate | Definition |
| --- | --- |
| A. Original IPS | `MHC + CP + EC + SC` |
| B. Checkpoint-sign correction | `MHC - CP + EC + SC` |
| C. Constrained ridge | Learned constrained weights on the four pillars |
| D. Elastic net | Learned elastic-net weights on the four pillars |
| E. Robust ridge | Weights selected to optimize cross-cohort robustness |

The recorded validation design is nested leave-one-cohort-out. Scaling,
hyperparameter tuning, and model selection use training cohorts only. Candidate
selection uses the mean inner-fold AUROC minus its across-cohort standard
deviation, averaged over outer folds. Outer held-out performance is not used
for selection. The context reports 300 bootstrap iterations for refit-aware
confidence intervals.

## Results

| Candidate | Hugo | Riaz | Gide | Liu | Mean AUROC | Mean Δ vs A (95% CI) |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| A. Original IPS | 0.667 | 0.390 | 0.298 | 0.497 | 0.463 | — |
| B. Checkpoint-sign correction | 0.637 | 0.600 | 0.827 | 0.529 | 0.648 | +0.185 (0.094, 0.277) |
| C. Constrained ridge | 0.452 | 0.674 | 0.805 | 0.527 | 0.615 | +0.152 (0.029, 0.275) |
| D. Elastic net | 0.411 | 0.649 | 0.809 | 0.527 | 0.599 | +0.136 (−0.017, 0.289) |
| E. Robust ridge | 0.435 | 0.646 | 0.800 | 0.546 | 0.607 | +0.144 (−0.027, 0.315) |

The locally reaggregated original and checkpoint-sign corrected AUROCs match
the reported table at the displayed precision. The remaining candidates and
the refit-aware intervals are retained as results from the supplied analysis
record. The recorded training-only selection scores were A 0.309, B 0.528,
C 0.455, D 0.463, and E 0.425; B was selected as the simplest candidate with
the highest training-only score.

## Interpretation recorded in the analysis

- Every alternative scored lower than the original IPS in Hugo.
- Learned models had lower mean AUROC than candidate B; reported intervals for
  those comparisons included zero.
- Learned pillar coefficients were unstable. SC, MHC, and EC changed sign or
  were set to zero across folds; CP was negative in most folds for D and all
  folds for E.
- The selected model is the fixed candidate B formula. A learned elastic-net
  refit was also saved as not selected; its in-sample performance is not
  validation.
- A later correction restored three mapped genes (`IARS`, `DARS`, `SDPR`),
  changing an earlier IPS summary from ΔAUROC +0.146 to +0.142 without changing
  its interpretation. Use the corrected values in
  [`correction_history.md`](correction_history.md), not the superseded report.

## Remaining artifacts for a clean rerun

The conversation export names a `Part2_rerun_all_files.zip` containing the
frozen model JSON, cohort-specific results, coefficient stability, nested-LOCO
patient predictions, final scores, QC, and code. That archive is not present
in this workspace. To make this analysis executable from a clean checkout,
add the newly authored analysis script/configuration, software versions,
fold assignments, tuning grid and selection details, bootstrap procedure,
frozen coefficients, and permitted aggregate outputs. Do not add patient-level
clinical or expression records to the public repository.

## Separate executable one-parameter rerun

A [newly specified fixed-grid CP-coefficient LOCO script](independent_cp_lambda_loco.md) is available using locally held saved pillars and optional source-based Riaz/PUCH sensitivity inputs. It uses its own documented grid and criterion; its outputs do not reproduce or replace the historical learned-model rows and bootstrap intervals listed above.
