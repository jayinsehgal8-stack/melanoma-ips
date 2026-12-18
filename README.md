# Checkpoint-Pillar Weighting in Melanoma Immunotherapy

This repository contains Python analysis tools and an exploratory reproducibility audit of the Immunophenoscore (IPS) in melanoma immune-checkpoint inhibitor cohorts.

**Scoped deliverable:** a tested scoring/statistics package, source-based checks for cohorts where matching reference scores are available, aggregate PUCH analyses, exploratory perturbation analyses, and a clean-checkout public-artifact check. **This is not a full reproduction of the manuscript.** The remaining manuscript-level work is summarized in the [reproduction checklist](docs/release_checklist.md).

## What is included

- IPS pillar scoring, fixed architecture comparisons, and statistical utilities, with synthetic tests.
- Patient-level agreement with saved IPS pillars for Hugo (26/26), Gide (73/73), and Liu (102/102), within an absolute tolerance of `1e-8`.
- Aggregate PUCH architecture AUROCs from supplied-expression and reconstructed-TPM representations.
- Source-based gene-perturbation and association workflows, clearly labeled exploratory where original manuscript methods or reference outputs are missing.
- CI checks for tests, public aggregate artifacts, and figure exports.

## Architecture results

| Cohort / scenario | n | S+ | S0 | S− | Evidence status |
| --- | ---: | ---: | ---: | ---: | --- |
| Hugo | 26 | 0.667 | 0.702 | 0.637 | Source-based pillars match saved reference |
| Riaz, historical reported values | 49 | 0.390 | 0.562 | 0.600 | Historical patient-level scoring not reproduced |
| Gide | 73 | 0.298 | 0.802 | 0.827 | Source-based pillars match saved reference |
| Liu | 102 | 0.497 | 0.522 | 0.529 | Source-based pillars match saved reference |
| PUCH, reconstructed TPM | 55 | 0.453 | 0.662 | 0.713 | Aggregate source-based reconstruction |

The separate Riaz source-based sensitivity has S+ AUROC approximately `0.397`; it is not a replacement for the historical `0.390` result. PUCH is an exploratory external evaluation with unresolved preprocessing provenance. These analyses are not for clinical decision-making. See [results and provenance](docs/reproducibility_status.md).

## Run the public checks

Requires Python 3.10 or newer.

```bash
python -m pip install -e ".[dev,analysis]"
python -m pytest -q
python scripts/check_public_release.py
```

The preflight checks public aggregate tables and figures without patient-level inputs. Source-expression analyses require permitted local files; raw expression, clinical records, patient identifiers, and patient-level predictions are not included in this repository. See [data access](data/README.md) and the [source manifest](docs/source_manifest.md).

To regenerate the aggregate PUCH table, obtain permitted local copies of the expression matrix, clinical metadata, and IPS feature table, then run:

```bash
python scripts/reproduce_puch_ips.py \
  --expression /path/to/mel_puch_exp_data.csv \
  --metadata /path/to/mel_puch_cli_data.csv \
  --genes /path/to/IPS_genes.txt \
  --output results/tables/puch_architecture_reproduced.csv
```

## Limits and next research steps

The historical Riaz 20,716-gene mapping and scoring universe remain unavailable. The manuscript’s learned-model predictions and complete biomarker/association specifications have not been recovered. A complete audit of every manuscript table and figure also requires the editable manuscript and remaining source materials. Until those are available, describe this work as an **exploratory reproducibility audit**, not a full study reproduction.

See the [reproducibility status](docs/reproducibility_status.md), [manuscript claim reconciliation](docs/manuscript_claim_reconciliation.md), and [display inventory](docs/manuscript_display_inventory.md) for details.

## Citation and license

See [CITATION.cff](CITATION.cff). The root [MIT license](LICENSE) applies to original repository code and documentation only. Third-party sources have separate terms; see [license scope](docs/license_scope.md). No manuscript DOI or publication is claimed.
