# Riaz sensitivity run record

The supplied archive and nested project bundle were unpacked in a private
workspace directory outside the Git checkout. No patient-level inputs or
outputs were added to the repository. All 13 files listed in the bundle's
SHA-256 manifest matched their recorded digests and byte counts.

The supplied outputs record an earlier R 4.3.3 run. Its log reports the
integrity checks passing with zero unexpected failures; both historical
baseline gates fail as expected under current annotation. It reports 49
uniquely matched patients (10 responders, 39 nonresponders), 22,187 source
rows, 22,065 current-annotation mappings, and 122 unmapped identifiers.

A fresh execution of the repository-adapted
`scripts/riaz_source_sensitivity/run_analysis.R` was not performed because
`Rscript` is unavailable in this workspace. The bundle remains outside the Git
checkout at the time of this verification. The archived run is therefore
not represented as a fresh rerun. To rerun when R 4.3 or later is available:

```sh
Rscript --vanilla scripts/riaz_source_sensitivity/run_analysis.R "/path/to/riaz_r_codex_bundle"
```

Keep these results labeled sensitivity-only;
the historical mapping and scoring universe remain unrecovered.

Existing manuscript claim and display audits distinguish reported-only numbers
from source-based reruns and historical Riaz results. The all-cohort source
manifest, editable manuscript, and supplementary figure sources still need
review. No release is authorized by this record.
