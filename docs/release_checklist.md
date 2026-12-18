# Manuscript-level reproduction and release checklist

This checklist tracks the additional work required to reproduce the full
manuscript and prepare a publication release. It is not a measure of whether
the scoped exploratory analysis package described in the README is useful or
runnable. Unchecked items remain open and must not be represented as completed.


- [x] Create the initial code and documentation scaffold.
- [x] Add synthetic tests for standardization, CP weights, fixed architectures,
  gene-perturbation algebra, AUROC, paired DeLong inference, bootstrap, and
  ranking decomposition.
- [x] Run CI on the synthetic test suite.
- [x] Reproduce PUCH S+, S0, and S− AUROCs from the supplied local inputs under
  supplied-expression and reconstructed-TPM representations; publish aggregate
  output only.
- [x] Document PUCH response mapping, transformation assumptions, and remaining
  source-provenance uncertainty.
- [x] Recompute development-cohort architecture AUROCs from the saved pillar
  table and check S+ arithmetic; keep the patient-level table local.
- [x] Choose MIT terms for newly authored repository code.
  Third-party code, datasets, IPS definitions, and results are excluded unless
  separately cleared; the broader redistribution-rights review remains open.
  The upstream ICBI IPS repository's separate BSD-3-Clause license is now
  documented; it does not change this project's MIT scope or cohort-data rights.
- [ ] Verify complete IPS feature hierarchy, gene aliases, weights, and missing
  feature handling against the original reference implementation.
  Structural gene/feature/pillar and score-map checks are now documented, and
  the public Python scorer agrees with 201 saved patient-level pillar sets.
  The upstream source repository's BSD-3-Clause license is now identified.
  Direct execution of the original R script and review of required third-party
  notices remain pending.
- [ ] Record complete source manifests, checksums, expression units, patient
  matching, and eligibility criteria for all cohorts.
  Riaz sensitivity inputs and processing are now recorded; the all-cohort
  manifest remains incomplete.
- [ ] Reproduce Hugo, Riaz, Gide, and Liu patient-level pillars against saved
  references; retain Riaz's alternative reconstruction as sensitivity-only.
  Hugo 26/26, Gide 73/73 and Liu 102/102 now pass the source-expression
  baseline gate. Riaz historical pillars still fail and remain sensitivity-only.
  The supplied bundle contains a prior R 4.3.3 run; this environment lacked
  Rscript, so the repository-adapted script was not freshly executed.
- [ ] Validate the original ten-gene perturbation analysis end to end.
  Hugo/Gide/Liu and both PUCH preprocessing variants have been source-recalculated
  and compared against all 200 matching archived point estimates and pair
  transitions; bootstrap CI limits use new draws. The historical Riaz baseline
  remains unresolved, so the full item is still open.
- [ ] Audit gene-response and inflammation-marker multiplicity families.
  New, separately specified 50-test gene–response and 40-test inflammation-marker
  scripts rerun from locally held source expression, with documented multiplicity
  correction and permutation sensitivity. The original manuscript test rules,
  per-test outputs, and reconciliation remain unavailable.
- [ ] Recover and execute LOCO ridge/model-selection code and published
  biomarker comparator analyses. A new, explicitly distinct fixed-grid one-parameter
  CP LOCO rerun now has executable code and synthetic leakage checks, but the
  historical trained-model implementations and held-out predictions are still missing.
- [ ] Add reproducible figure-generation scripts and approved figures.
  CP heatmaps regenerate from aggregate tables with CI checks; the full
  manuscript display set and the reported-only learned models still require audit.
- [ ] Audit manuscript tables and claims against regenerated outputs.
  A targeted ledger now checks 41 selected draft numbers: 36 agree at the
  reported precision, four remain reported-only, and Riaz's historical versus
  new-source baseline is explicitly inconsistent by provenance. The remaining
  manuscript claims and learned-model comparisons still need review.
- [x] Add a clean-checkout preflight for tracked aggregate results, figure integrity,
  and Riaz provenance; CI runs it without private patient files. This check
  explicitly reports that full manuscript reproduction remains incomplete.
- [ ] Publish a numbered software release after permissions and reproducibility
  checks are complete; archive it with Zenodo if appropriate.

Do not describe the project as fully reproduced until a clean checkout can
regenerate the manuscript's numerical results from documented permitted inputs.
