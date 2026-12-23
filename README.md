# Checkpoint-Pillar Weighting and IPS Transportability in Melanoma Immunotherapy

Computational research code and reproducibility materials for an **exploratory, retrospective** evaluation of the Charoentong Immunophenoscore (IPS) in melanoma immune-checkpoint inhibitor cohorts.

**Repository status:** an exploratory reproducibility audit with source-verified Hugo/Gide/Liu IPS baselines, aggregate PUCH reconstructions, and provenance-labeled gene-perturbation results. **This is not a full reproduction of the manuscript.** Do not use the scores for clinical decision-making. See the [manuscript-level release checklist](docs/release_checklist.md).

## Research question

Does changing the signed checkpoint/immunomodulator (CP) pillar alter IPS discrimination of objective response (CR/PR versus SD/PD)?

The evaluated raw-score architectures are:
- Original: `S+ = MHC + CP + EC + SC`
- CP omission: `S0 = MHC + EC + SC`
- CP reversal: `S- = MHC - CP + EC + SC`

### Cohort-level AUROCs and verification status

| Cohort | n | S+ AUROC | S0 AUROC | S- AUROC |
| --- | ---: | ---: | ---: | ---: |
| Hugo | 26 | 0.667 | 0.702 | 0.637 |
| Riaz | 49 | 0.390 | 0.562 | 0.600 |
| Gide | 73 | 0.298 | 0.802 | 0.827 |
| Liu | 102 | 0.497 | 0.522 | 0.529 |
| PUCH (reconstructed TPM) | 55 | 0.453 | 0.662 | 0.713 |

The four development-cohort AUROCs have been recomputed from saved patient-level pillars. Hugo, Gide, and Liu pillars have also been independently regenerated from source expression at the 1e-8 patient-level tolerance. The historical Riaz baseline remains unresolved; the Riaz row above records historical reported estimates, while the new source-based Riaz original AUROC is approximately 0.397. PUCH is an exploratory external evaluation with preprocessing uncertainty. The supplied-expression and reconstructed-TPM AUROCs have been independently regenerated from matching source files; the reconstructed-TPM reversal-versus-omission difference was +0.051 (95% CI -0.029 to +0.130), so additional benefit from reversal was **not established**. See [development-score reaggregation](docs/development_score_reproduction.md) and [PUCH reproduction](docs/PUCH_reproduction.md).

## Getting started

Requires Python 3.10 or newer.

```bash
python -m pip install -e ".[dev,analysis]"
python -m pytest
```

`src/melanoma_ips/ips.py` implements within-sample standardization, feature-group/pillar scoring from a supplied IPS gene table, gene-alias fallback, and the three fixed architectures. Synthetic tests cover the scorer, the original positional IPS definition, and the discrete 0–10 display map. The implementation reproduced PUCH aggregate AUROCs from the supplied source matrix; the separate expression-audit script reproduces Hugo, Gide, and Liu pillars at the patient level. Historical Riaz preprocessing remains unresolved. See [reproducibility status](docs/reproducibility_status.md).

The package also provides synthetic-tested binary AUROC, paired DeLong inference, stratified bootstrap intervals, and positive-negative pair ranking decomposition; these are analysis primitives, not evidence of full cohort reproduction. See [statistical utilities](docs/statistical_utilities.md).

The [clean-checkout public artifact check](docs/clean_checkout_preflight.md) runs without private patient records: `python scripts/check_public_release.py`. It verifies published aggregate consistency and explicitly reports remaining blockers to a complete manuscript reproduction.

A [new CP gene–response association rerun](docs/cp_gene_association_reanalysis.md) computes 50 tests on two defined expression scales from locally held inputs and checks the source-based IPS baselines. The historical manuscript p-value procedure and private-input aggregate results are not published here; the rerun is exploratory.

An [independent inflammation-marker correlation rerun](docs/inflammation_association_reanalysis.md) uses the same source expression and verifies a fixed four-gene × two-marker × five-cohort testing family with Benjamini–Hochberg correction. Its private-input aggregate outputs are not checked in.

The [CP versus S0 correlation audit](docs/cp_s0_correlation_audit.md) independently rechecks all five displayed manuscript correlations, keeping historical Riaz pillars separate from its new source-based sensitivity.

The [public figure export command](docs/public_figure_exports.md) rebuilds the two provenance-labeled main heatmaps and the PUCH sensitivity plot as PNG, PDF and SVG from checked-in aggregate tables. Its CI workflow provides a downloadable vector-format bundle; the private-input Riaz discrepancy and two-universe figures are outside that bundle.

## Data and reproducibility

No patient-level clinical data, third-party gene-expression matrices, or controlled-access sequencing files are included. See [data access](data/README.md) and [methods](docs/methodology.md). Existing manuscript outputs should be independently regenerated and audited before journal submission.

## Reproduce the PUCH aggregate table

After obtaining permitted local copies of the PUCH expression matrix, clinical metadata, and reference IPS gene definitions, run:

```bash
python scripts/reproduce_puch_ips.py \
  --expression /path/to/mel_puch_exp_data.csv \
  --metadata /path/to/mel_puch_cli_data.csv \
  --genes /path/to/IPS_genes.txt \
  --output results/tables/puch_architecture_reproduced.csv
```

The script evaluates the supplied and reconstructed-TPM representations and writes aggregate results plus input checksums. It does not write patient-level predictions. See [data access](data/README.md) and [analysis details](docs/PUCH_reproduction.md).

The source-expression patient-level baseline audit for Hugo, Gide, and Liu is summarized in [development baseline source audit](docs/development_baseline_source_audit.md). All 200 released Hugo/Gide/Liu/PUCH modified point estimates were [cross-checked against the earlier aggregate analysis](docs/aggregate_perturbation_crosscheck.md). The exploratory single-gene checkpoint perturbation results, separately labeled Riaz reconstruction, figures, and reproduction status are described in [the CP perturbation audit](docs/CP_perturbation_reproduction.md). `scripts/reconstruct_riaz_source.py` independently regenerates source-based Riaz aggregate estimates from permitted local inputs and records anonymous checksums and patient-level mismatch summaries. No patient-level audit or third-party source data are committed.

The four development-cohort architecture AUROCs can be recomputed from the
local saved pillar table with [`recompute_architectures_from_saved_pillars.py`](scripts/recompute_architectures_from_saved_pillars.py). This checks score arithmetic and AUROC aggregation; it does not regenerate the pillars from expression.

See [the original IPS implementation audit](docs/ips_reference_implementation_audit.md) for the R-to-Python feature comparison and the [manuscript claim reconciliation](docs/manuscript_claim_reconciliation.md) for checked draft numbers and unresolved claims. [Copy-ready manuscript corrections](docs/manuscript_replacement_passages.md) address the specific conflicting passages while preserving historical Riaz provenance. See [manuscript display inventory](docs/manuscript_display_inventory.md) for which draft tables and figures are independently reproducible and which remain reported-only.

A [new one-parameter CP coefficient LOCO rerun](docs/independent_cp_lambda_loco.md) uses training-cohort-only selection and separate historical versus new-source Riaz sensitivity. It is a defined exploratory rerun; original ridge/elastic-net predictions and model code have not been recovered.

## Scientific limitations

- Riaz has an alternative reconstruction and perturbation sensitivity analysis, but historical patient-level pillar agreement remains unresolved. The original historical AUROC is 0.390, whereas the newly reconstructed original AUROC is approximately 0.397; these must remain provenance-labeled.
- PUCH TPM was reconstructed from values interpreted as log2(FPKM+1); original RSEM gene-level outputs were not directly verified.
- Single-gene perturbations, expression associations, and cross-cohort architectural comparisons are exploratory.
- Correlations in bulk tumor RNA do not establish cell-specific protein function or causal mechanisms.

## Citation

See [CITATION.cff](CITATION.cff) for a provisional software citation. No manuscript DOI or publication is claimed. The original IPS is attributable to Charoentong et al., *Cell Reports* (2017), 18:248–262.

## Release and permissions

This repository is currently **public**. Do not commit source clinical records, unlicensed third-party code/data, or identifiable patient-level outputs. The root [MIT license](LICENSE) covers newly authored repository code and documentation only. The original IPS files have separate upstream BSD-3-Clause terms; cohort datasets and patient-level records require separate rights review. See [license scope](docs/license_scope.md).

