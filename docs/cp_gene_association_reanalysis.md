# Independent CP gene–response association rerun

The manuscript reports associations for ten checkpoint-pillar genes across five melanoma cohorts (50 tests). The archived testing code, expression-scale choice for this claim, and complete original p-value table were not supplied. [`recompute_cp_gene_associations.py`](../scripts/recompute_cp_gene_associations.py) implements a **new, explicitly specified exploratory rerun** from local source expression. It cannot certify reproduction of the historical manuscript p-values.

## Source and patient gates

- Hugo, Gide and Liu use the same eligible patients, expression transformations and sample-wide standardization as the independently verified IPS baselines. The script refuses to produce associations unless every saved MHC, CP, EC, SC and S+ value matches within absolute 1e-8.
- PUCH uses the same 55 matched samples, CR/PR versus SD/PD response mapping, and reconstructed TPM representation as the public primary perturbation table. Original quantification provenance remains uncertain.
- Riaz uses the new all-22,187-row FPKM-to-TPM source reconstruction, with current Entrez annotation. Its *historical* 20,716-gene IPS baseline remains unresolved, so this cohort is labeled a source-based sensitivity.
- All five cohorts' patient counts, class counts and baseline S+ AUROCs must match the published source-based perturbation aggregates before tests run. The ten CP gene z values are independently checked against the original signed contributions.

## Fixed analysis rules

For each cohort/gene, the script calculates the gene-only AUROC for response and a two-sided Spearman expression–response correlation. The primary expression scale is the **gene's within-sample IPS z-score**; log2 transformed source expression is a separate sensitivity. This scale choice can change gene rankings and significance, so both full ten-gene families are reported. A Spearman asymptotic p-value and a class-count-preserving, two-sided label-permutation p-value (100,000 draws; fixed seed) are calculated. Holm adjustment is applied separately across the **50 cohort × gene tests within each expression scale** and each p-value method. Two scales are sensitivity analyses and should not be counted as independent replication or used to select the more favorable significance result. The permutation p-values have simulation error and a finite resolution; the original manuscript test and adjustment procedure remain unknown.

Results are cohort/gene aggregates only (100 rows: 50 hypotheses on each of two expression scales), with no sample names, patient labels, or patient predictions in the output. Example with locally held, permitted inputs:

```bash
python -m pip install -e '.[analysis]'
python scripts/recompute_cp_gene_associations.py \
  --hugo-fpkm /private/GSE78220_PatientFPKM.xlsx \
  --gide-counts /private/cancercell_normalized_counts_genenames.txt \
  --liu-expression /private/41591_2019_654_MOESM3_ESM.txt \
  --riaz-fpkm /private/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz \
  --gene-info /private/Homo_sapiens.gene_info.gz \
  --puch-expression /private/mel_puch_exp_data.csv \
  --puch-clinical /private/mel_puch_cli_data.csv \
  --genes /private/IPS_genes.txt \
  --reference /private/final_patient_level_scores_all_cohorts.csv \
  --output /private/results/cp_gene_associations.csv \
  --permutations 100000 --seed 20261213
```

The script reads the checked-in source-based perturbation table to verify baseline consistency. The source files and derived association table are not included in the public checkout. To reconcile manuscript claims, recover its original per-test p-values, scale, test statistic, inclusion rules, multiplicity family, and code, then compare *all 50 tests*, not selected significant genes. This is a post hoc bulk-RNA analysis; expression associations do not establish checkpoint mechanism, biological causality, or clinical utility.
