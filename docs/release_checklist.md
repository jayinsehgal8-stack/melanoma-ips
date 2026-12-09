# Pre-publication and manuscript reproducibility checklist

- [x] Initial public repository scaffold created.
- [x] Synthetic tests of sample standardization, CP weights, fixed-score formulas, and gene perturbation algebra executed locally.
- [x] Historical AUROC summary archived with explicit provenance caveat.
- [ ] Verify complete IPS R feature hierarchy and aliases against a faithfully reproduced Python implementation.
- [ ] Obtain and record all necessary input manifests, checksums, expression units, and eligibility criteria.
- [ ] Recover or independently rebuild approved PUCH patient-level pillar outputs and confirm their source transformations.
- [ ] Reconcile Riaz's historical scoring universe and annotation or retain sensitivity-only reporting.
- [ ] Validate original gene perturbation script end to end on all eligible cohorts.
- [ ] Audit all gene-by-cohort multiple-comparison families and exact association outputs.
- [ ] Recover LOCO ridge model fitting, regularization selection, and saved predictions.
- [ ] Verify strong-score comparator implementations and input compatibility.
- [ ] Add reproducible figure-generation scripts and approved figures.
- [ ] Review third-party code licenses and select a suitable license for newly authored code.
- [ ] Confirm that source/patient-level data and output records are permitted for redistribution.
- [ ] Publish a numbered release and, if appropriate, archive it with Zenodo.

Do not describe the project as fully reproduced until a clean checkout regenerates the paper's numerical results.
