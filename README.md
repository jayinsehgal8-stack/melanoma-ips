# Checkpoint-Pillar Weighting and IPS Transportability in Melanoma Immunotherapy

Computational research code and reproducibility materials for an **exploratory, retrospective** evaluation of the Charoentong Immunophenoscore (IPS) in melanoma immune-checkpoint inhibitor cohorts.

**Repository status:** initial reproducibility scaffold. **Not a fully reproduced manuscript release.** Do not use the scores for clinical decision-making.

## Research question

Does changing the signed checkpoint/immunomodulator (CP) pillar alter IPS discrimination of objective response (CR/PR versus SD/PD)?

The evaluated raw-score architectures are:
- Original: `S+ = MHC + CP + EC + SC`
- CP omission: `S0 = MHC + EC + SC`
- CP reversal: `S- = MHC - CP + EC + SC`

### Reported study-level results (not independently reproduced by this repository)

| Cohort | n | S+ AUROC | S0 AUROC | S- AUROC |
| --- | ---: | ---: | ---: | ---: |
| Hugo | 26 | 0.667 | 0.702 | 0.637 |
| Riaz | 49 | 0.390 | 0.562 | 0.600 |
| Gide | 73 | 0.298 | 0.802 | 0.827 |
| Liu | 102 | 0.497 | 0.522 | 0.529 |
| PUCH (reconstructed TPM) | 55 | 0.453 | 0.662 | 0.713 |

The four development cohorts informed architecture selection. PUCH is an exploratory external evaluation with preprocessing uncertainty. In PUCH the reported paired reversal-versus-omission AUROC difference was +0.051 (95% CI -0.029 to +0.130); additional benefit from reversal was **not established**.

## Getting started

Requires Python 3.10 or newer.

```bash
python -m pip install -e ".[dev]"
python -m pytest
```

`src/melanoma_ips/ips.py` offers explicit within-sample standardization and fixed architecture calculations, with **synthetic** verification tests. It does **not** claim to reproduce all historical preprocessing, cohort results, or the complete published IPS feature hierarchy. See [reproducibility status](docs/reproducibility_status.md) before reuse.

The package also provides synthetic-tested helpers for binary AUROC, paired AUROC differences, stratified bootstrap intervals, and positive-negative pair ranking decomposition. These utilities do not reproduce cohort-level manuscript results; see [statistical utilities](docs/statistical_utilities.md).

## Data and reproducibility

No patient-level clinical data, third-party gene-expression matrices, or controlled-access sequencing files are included. See [data access](data/README.md) and [methods](docs/methodology.md). Existing manuscript outputs should be independently regenerated and audited before journal submission.

## Scientific limitations

- Riaz has an alternative reconstruction and perturbation sensitivity analysis, but historical patient-level pillar agreement remains unresolved.
- PUCH TPM was reconstructed from values interpreted as log2(FPKM+1); original RSEM gene-level outputs were not directly verified.
- Single-gene perturbations, expression associations, and cross-cohort architectural comparisons are exploratory.
- Correlations in bulk tumor RNA do not establish cell-specific protein function or causal mechanisms.

## Citation

See [CITATION.cff](CITATION.cff) for a provisional software citation. No manuscript DOI or publication is claimed. The original IPS is attributable to Charoentong et al., *Cell Reports* (2017), 18:248–262.

## Release and permissions

This repository is currently **public**. Do not commit source clinical records, unlicensed third-party code/data, or identifiable patient-level outputs. A license for newly authored code will be chosen after reviewing provenance and third-party permissions.
