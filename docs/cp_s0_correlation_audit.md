# Rechecking CP versus the remaining IPS pillars

The manuscript reports five cohort-level Spearman correlations between the original signed checkpoint pillar CP and `S0 = MHC + EC + SC`. [`audit_cp_s0_correlations.py`](../scripts/audit_cp_s0_correlations.py) recomputes this targeted numerical claim from the locally held inputs and writes only a private, cohort-level comparison.

For Hugo, Gide and Liu, the source-expression patient pillars first pass the historical saved-score gate at absolute 1e-8. The Riaz **historical** correlation uses its archived patient-level pillars because the original 20,716-gene expression preprocessing remains unavailable; the independently specified new all-22,187-row Riaz correlation is reported *separately* and may differ. PUCH uses the source-derived primary TPM representation. The script checks each source-derived cohort's original S+ AUROC and class counts against the checked-in perturbation table and refuses to report if a value differs.

A local rerun verified that all five manuscript values reproduce to the displayed **three decimal places** under those specified historical/PUCH representations. This verifies one descriptive claim; it does not reconcile historical Riaz source preprocessing or establish clinical or mechanistic meaning. In particular, similarity of correlations under two Riaz preprocessing variants does not show patient-level scores match.

Run with the same private cohort inputs as the [gene–response script](cp_gene_association_reanalysis.md), replacing the program with `scripts/audit_cp_s0_correlations.py` and the output path with `/private/results/cp_s0_correlation_audit.csv`. The aggregate table derived from private inputs is not checked into this public repository.
