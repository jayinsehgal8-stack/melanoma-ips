# Checkpoint-gene perturbation: reproduction and provenance

This is an exploratory, post hoc analysis of ten genes in the original IPS checkpoint (CP) pillar. It does not validate gene selection, clinical utility, or biological causality.

## Public outputs

- `results/tables/gene_perturbations_five_cohorts.csv`: 240 cohort/gene/modification rows. The 40 historical Riaz rows contain `NA` estimates because the archived patient scores cannot be reproduced at the prespecified 1e-8 tolerance. Hugo, Gide, and Liu passed the saved-score gate; PUCH lacks archived patient-level pillar references, though source-based AUROCs agree with the earlier aggregate analysis. `PUCH_alt_sensitivity` reuses the same patients.
- `results/tables/gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv`: replaces only the Riaz `NA` rows with 40 estimates from a **new source-based reconstruction**, tagged `new_source_reconstruction_historical_baseline_unverified`. These are not reconstructions of the historical saved Riaz baseline. The additional all-variant Riaz analysis and patient-level comparison are retained locally and are not public inputs to this repository.
- `results/figures/CP_gene_perturbation_heatmap.png` uses the second CSV. `CP_gene_perturbation_PUCH_sensitivity.png` and `CP_gene_perturbation_Riaz_new_reconstruction.png` show preprocessing sensitivity. `Riaz_reconstruction_provenance.png` illustrates the patient-level mismatch without publishing patient identifiers. See `docs/CP_figure_captions.md`.

## Method and gate

For each gene, its signed original CP contribution is `c_j = w_j z_j / 10`. The original sample-wide z-score is calculated over the full expression universe before the 26 feature groups are combined into MHC, CP, EC, and SC. The scripts assert `CP = sum(c_j)` before calculating `S+ - c_j`, `S+ - 2*c_j`, `S0 + c_j`, and `S0 - c_j`. They report AUROC relative to `S+` and `S0`, pair-order transitions, and percentile intervals from 10,000 paired, class-stratified patient bootstraps (Python seed 20261207). These intervals are unadjusted for the number of genes, outcomes, and analysis choices.

Hugo 26/26, Gide 73/73, and Liu 102/102 reconstructed pillar and raw S+ values agree with saved values at absolute tolerance 1e-8. Riaz 0/49: the primary new reconstruction uses 22,187 hg19 Entrez expression rows, 22,065 current mapped symbols and 122 unmapped rows retained for standardization. The historical saved universe was reportedly 20,716 genes; its exact annotation/filtering is unavailable. Its largest pillar difference is 0.070521 and largest raw S+ difference is 0.037159. Source-based Riaz original AUROC is approximately 0.397, versus the historically reported 0.390. Excluding unmapped rows also fails the patient-level gate. Do not combine the new Riaz scores with historical reported model outputs as though they share a baseline.

## Rerun with local permitted inputs

Raw expression, clinical data, reference patient-level scores, original IPS gene definitions, and the historical annotation sources are **not included** in this public repository. Refer to `data/README.md` before obtaining them. The scripts look for the named source files inside one local input directory; consult `scripts/audit_baselines.py` for its exact filename globs. Use a private output directory because the audit includes patient IDs.

```bash
python -m pip install -e '.[analysis]'
python scripts/audit_baselines.py --inputs /path/to/local-inputs --output /path/to/private-output
python scripts/recalculate_perturbations.py --inputs /path/to/local-inputs --output /path/to/private-output
python scripts/render_heatmap.py --data results/tables/gene_perturbations_five_cohorts_with_Riaz_reconstruction.csv --output /path/to/private-output
```

To independently reconstruct Riaz aggregate estimates from the local, permitted hg19 FPKM, current NCBI gene-info mapping, IPS gene definitions and saved reference table, run:

```bash
python scripts/reconstruct_riaz_source.py --expression /path/to/GSE91061_hg19_FPKM.csv.gz --gene-info /path/to/Homo_sapiens.gene_info.gz --genes /path/to/IPS_genes.txt --reference /path/to/final_patient_level_scores_all_cohorts.csv --output /path/to/private-output/riaz_source_perturbations.csv
```

The script writes 80 aggregate rows (40 per gene universe) and an anonymous JSON audit. Its 80 AUROC and delta results were checked against the separately supplied R analysis to floating-point precision; its independently drawn bootstrap intervals can differ. The sensitivity variant first computes TPM on **all** 22,187 rows, then removes the 122 currently unmapped rows only from the standardization universe. The historical baseline fails the patient-level gate under both universes.

To rebuild the Riaz-inclusive table from the archived R perturbation and CP-contribution CSVs:

```bash
python scripts/build_combined_figure_data.py --historical /path/to/private-output/gene_perturbations_five_cohorts.csv --riaz /path/to/private-output/riaz_new_gene_perturbations.csv --contributions /path/to/private-output/riaz_new_CP_gene_contributions.csv --output /path/to/private-output/combined.csv
```

The table-building script consumes Riaz analysis results and 49-by-10 CP contributions from the R sensitivity pipeline; it checks their CP sum and derives `CP_sum_max_abs` from those contributions. Archived R output labels unchanged pair rankings `pairs_tied_vs_Splus` and `pairs_tied_vs_S0`. These names do **not** count actual score ties. The builder accepts those legacy input headers and emits only `pairs_unchanged_vs_*`. The already published combined CSV retains two legacy `pairs_tied_vs_*` columns alongside the accurate `pairs_unchanged_vs_*` columns; treat the legacy names as aliases for **unchanged**, never as score ties. Correcting these names changes no numeric counts or AUROCs. Publishing a regenerated aggregate CSV remains pending separate authorization. The independently generated Python aggregate export lacks the contribution rows required by this builder. Riaz source inputs are not bundled with this public repo. The original published Riaz confidence intervals came from an independently seeded R bootstrap, so re-running the Python script can yield different interval limits even though AUROC point estimates match. Full byte-for-byte clean-checkout reproduction of every public figure is therefore **not established**. Patient-level comparison data needed by `render_riaz_provenance.py` must also be obtained locally. Review each CSV's `validation_status` and the figure captions before reuse.

For a separate arithmetic check of all archived R perturbation point estimates and ranking counts from its local patient scores and CP contributions, run the [R–Python parity verifier](riaz_r_python_parity.md). This does not recover the historical Riaz IPS baseline.
