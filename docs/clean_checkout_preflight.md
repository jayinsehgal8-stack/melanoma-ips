# Clean-checkout public artifact check

Run this command in a fresh checkout after installing the package's analysis dependencies:

```bash
python -m pip install -e '.[dev,analysis]'
python -m pytest -q
python scripts/check_public_release.py
```

The final command reads only the checked-in aggregate outputs and four PNG figures. It checks the independent Hugo/Gide/Liu package and source audit summaries (201 matching patients), Riaz's separate NA historical baseline versus new source-based sensitivity, all 200 prior perturbation point-estimate comparisons, consistency of the PUCH and development architecture baselines, the targeted 41-claim manuscript ledger, and basic image integrity. It fails if a tracked result silently mixes the historical Riaz score with its new source-based processing.

Successful exit means **the public artifacts are internally consistent**, not that a clean checkout regenerates the source-based clinical analysis. The command prints `"full_manuscript_reproduction": "INCOMPLETE"` and lists blockers: historical Riaz annotation, archived PUCH patient-level references and original quantification provenance, learned-model predictions, complete gene-association and biomarker-comparator reruns, and third-party redistribution permissions. The underlying expression/clinical files and historical saved patient-level pillars remain locally held and are intentionally absent from this public repo.

The release checklist should remain open until those inputs or their limitations are reviewed. Do not advertise the repository or a version tag as complete manuscript reproduction on the basis of this preflight alone.
