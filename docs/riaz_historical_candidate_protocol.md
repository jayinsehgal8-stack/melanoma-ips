# Audit a documented historical Riaz gene universe

The saved Riaz IPS pillars were computed using a stated 20,716-gene scoring universe. The original Entrez-to-symbol mapping and the **specific included Entrez IDs** are not in the supplied materials. The existing current-annotation source reconstruction retains 22,187 expression rows and fails the 49-person historical baseline gate. Its AUROC cannot establish patient-level equivalence.

[`audit_riaz_historical_candidate.py`](../scripts/audit_riaz_historical_candidate.py) provides a constrained way to test an *independently recovered* historical universe without tuning it to the saved results. Supply (1) the original hg19 knownGene FPKM matrix, (2) an annotation CSV with uniquely mapped columns `EntrezID,Symbol`, (3) a **predeclared 20,716-row** CSV of `EntrezID` values, (4) the privately held IPS gene definitions and saved patient pillars, and (5) a written provenance citation for both the annotation and selected universe. The exact list must be justified by dated source files, scripts or recorded release versions **before** opening saved score comparisons; it cannot be assembled by selecting genes to make scores agree. A dated Bioconductor annotation package alone does not establish which genes were filtered in the original study.

Specify the documented preprocessing choices: TPM denominator over `full-source` (22,187 rows) or `selected-universe` (declared rows), and either exact historical symbol lookup (default `--aliases none`) or the documented later alias correction (`--aliases documented-correction`). These options are **protocol declarations**, not candidates to rank by closeness to archived scores. Missing/duplicate gene symbols or unresolvable mapping entries cause a failure instead of silent dropping or collapsing. Standardization always uses all rows of the predeclared universe; the original 26 IPS features, four pillars, and ten CP contributions are recomputed. The script compares MHC, CP, EC, SC and S+ for all 49 matched pretreatment patients at 1e-8 and writes a single private cohort-level audit record.

```bash
python scripts/audit_riaz_historical_candidate.py \
  --expression /private/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz \
  --mapping /private/dated_entrez_symbol_map.csv \
  --universe /private/original_scoring_universe_entrez.csv \
  --genes /private/IPS_genes.txt \
  --saved /private/final_patient_level_scores_all_cohorts.csv \
  --mapping-provenance 'documented annotation release and source' \
  --universe-provenance 'documented historical filtering script or source' \
  --tpm-denominator full-source --aliases none \
  --output /private/results/riaz_historical_candidate_audit.csv
```

**Status:** This is an audit tool, not a recovered historical mapping or a solved Riaz baseline. No qualifying historical 20,716-ID universe was supplied, so no historical candidate has passed the 49-person score gate. Even if one does, its provenance must be checked independently before calling it a historical reproduction. The output derived from private patient scores is not included in this public repository.
