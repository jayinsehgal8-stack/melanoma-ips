# Initial source manifest and upload policy

This repository is a first public **scaffold**, not a complete migration of the analysis directory. Research materials were inspected locally for existence and relevance, but not all had verified reuse/redistribution rights. To avoid accidentally publishing third-party code or patient-level data, the initial commit contains only newly written infrastructure, synthetic tests, and aggregate manuscript-level reported numbers.

## Research materials not yet migrated

- Original IPS scoring reference: `IPS.R` and `IPS_genes.txt`. Preserve source attribution, original file contents and original license constraints before redistribution.
- Historical analysis script: `run_ips_perturbation(1).py`. Depends on several local `upload/` files, including unavailable PUCH predictions. Needs dependency and input-path cleanup before claiming turnkey reproduction.
- Archived single-gene results: `gene_perturbations(1).csv`. Contains aggregate cohort/gene results; verify generation script, provenance, and output before adding as a reproduced result.
- Riaz sensitivity package: `JAYIN LOOK ITS RIAZ.zip`. Contains alternative reconstructions, gene contribution and patient-level files. Do not publish the ZIP wholesale; screen every file, separate aggregated findings from patient-level outputs, and document historical mismatch.
- `final_patient_level_scores_all_cohorts.csv` and expression/clinical matrices: not uploaded to the public repository. Review authorization, source licenses and individual-record identifiability.
- Figures and red-edited manuscript: not yet migrated; figure accuracy, source generation and preprint status require review.

## Reproduction priorities

1. Obtain and document rights to source data and reference scoring code.
2. Restore full preprocessing input manifests and scripts with the original within-sample feature universe.
3. Reproduce development and PUCH patient-level pillars against archived references.
4. Keep Riaz alternate reconstruction explicitly sensitivity-only.
5. Execute perturbation and figure regeneration from documented inputs.
6. Independently verify all statistical tables before using a release in a manuscript.

No patient-level data or original third-party matrices were deliberately uploaded in this initial commit.
