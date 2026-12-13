# Rebuild public CP figures and download vector files

Install the analysis dependencies and run this command from a clean checkout:

```bash
python -m pip install -e '.[analysis]'
python scripts/export_public_figures.py --output figure_exports
```

The command uses **only the two checked-in aggregate perturbation tables**. Its output folders make the Riaz provenance visible in filenames and figure captions:

| Output folder | Figures | Riaz row |
| --- | --- | --- |
| `figure_exports/source_based_Riaz_sensitivity/` | Main five-cohort CP heatmap and PUCH alternate-preprocessing sensitivity | New source-based reconstruction, explicitly marked as historically unverified |
| `figure_exports/historical_gated_Riaz_NA/` | Main five-cohort CP heatmap | NA because the saved patient-level baseline is not reproduced |

Each figure is exported as a high-resolution PNG, a vector PDF, and an SVG. The panels and PUCH sensitivity use the same zero-centered color limits, derived from the public source-based sensitivity table. The code checks that all nine exports exist and that the two main SVG captions identify their distinct Riaz status. These are alternative displays of the **same** cohorts; do not count the two Riaz rows or the PUCH alternate preprocessing as additional independent cohorts.

The GitHub Actions `figure-exports` job runs the same command on pull requests and pushes, then attaches a downloadable artifact named `public-cp-figure-exports` to its workflow run. Artifacts are temporary and are generated anew from versioned tables. PDF and SVG are deliberately not checked in as separate binary releases.

The Riaz patient-discrepancy diagram requires a private patient-level comparison input; it cannot be rebuilt from a public checkout. The Riaz two-universe sensitivity figure also requires a separate two-variant perturbation input, which is not part of the checked-in public aggregate tables. Existing PNGs for those two figures remain available, but the nine-file export bundle does **not** claim to reproduce them. See [figure captions](CP_figure_captions.md) and [reproducibility status](reproducibility_status.md) for the remaining data limitations. These exploratory figures do not establish a historical Riaz replication or clinical utility.
