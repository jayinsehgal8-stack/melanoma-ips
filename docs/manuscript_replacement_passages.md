# Copy-ready manuscript corrections

These edits address conflicts verified against the draft PDF and the public aggregate outputs. They are proposed replacement text for the **editable manuscript source**; the PDF itself is not the editable source. Preserve citation numbering, table numbers, and the journal's style when pasting. See [the numerical audit](../results/tables/manuscript_numerical_claim_audit.csv) and [provenance report](manuscript_claim_reconciliation.md).

## Title

Replace “Immunophernoscore” with **“Immunophenoscore.”**

## Abstract: Results paragraph

> Conventional reweighting did not establish Holm-adjusted superiority in the reported development analyses. Historical saved-score equal-cohort mean AUROCs for original IPS (S+), CP omission (S0), and CP reversal (S−) were 0.463, 0.647, and 0.648; the historical Riaz patient-level IPS baseline could not be reconstructed from the available source-expression mapping. In PUCH (55 patients; 14 responders) using reconstructed TPM, AUROCs were 0.453, 0.662, and 0.713, respectively. The reported paired AUROC difference for reversal versus original was +0.260 (95% DeLong CI +0.059 to +0.461; unadjusted p=0.011); reversal versus omission was +0.051 (95% DeLong CI −0.029 to +0.130; unadjusted p=0.211). Published-biomarker and CP-gene expression associations remain exploratory pending complete independent audit.

This preserves the verified IPS results and avoids presenting the reported-only TLS12 and Holm-adjusted gene-association results as independently reconstructed. If the journal requires the latter in the abstract, mark them explicitly **reported/provisional** and use **TLS12**, not “TLR PCA,” once its implementation is confirmed.

## Methods §2.3: IPS implementation

After the sentence describing the four pillar groups, insert:

> The original R implementation performs exact gene-symbol lookup and maps the raw four-pillar sum to a bounded integer IPS display. Our AUROC analyses used the raw sum to avoid ties introduced by the integer display mapping. A documented project-specific gene-symbol reconciliation was applied only when a historical symbol was absent; this alias fallback is a correction outside the unmodified R script. The Python scorer independently reproduced archived MHC, CP, EC, SC, and raw S+ for all 26 Hugo, 73 Gide, and 102 Liu patients within absolute 1e−8. The saved historical Riaz scores were not reproduced.

The supplied `IPS_genes.txt` places **IDO1 after CD27 and ICOS** in its CP row order. Display labels should either follow that file order or state explicitly that the columns were rearranged for presentation.

## Methods §2.9: replace the baseline-gate paragraph

> Hugo (n=26), Gide (n=73), and Liu (n=102) met the prespecified absolute 1e−8 patient-level agreement gate for all four original IPS pillars and raw S+ against their saved reference scores. PUCH (n=55) was evaluated from its supplied expression and response records under reconstructed-TPM and supplied-expression representations; its architecture AUROCs were independently regenerated, but saved patient-level PUCH pillars were unavailable for an equivalent gate. Riaz (n=49) did not meet the historical patient-level gate under the available mappings. Riaz single-gene estimates calculated using a newly specified source-based preprocessing procedure are labeled as a separate sensitivity analysis rather than a reproduction of historical IPS scores.

Keep the later methods sentence saying 95% gene-perturbation bootstrap intervals are **pointwise**, based on 10,000 paired class-stratified resamples, and unadjusted for multiplicity.

## Results §3.3: replace the opening comparison paragraph

> Using historical saved development-cohort pillars, original IPS, CP omission, and CP reversal had equal-cohort mean AUROCs of 0.463, 0.647, and 0.648. Reversal changed AUROC relative to original by −0.030 in Hugo, +0.210 in the historical Riaz scores, +0.529 in Gide, and +0.032 in Liu. These development comparisons are descriptive because their outcomes informed architecture selection. The historical Riaz baseline could not be reproduced from available source-expression preprocessing; its separately reconstructed sensitivity results should not be substituted into these historical means.

This also fixes the draft's “+0.210+” and “Li” errors.

## Results §3.9: replace the outdated pending-results paragraph

> Complete aggregate results for the ten single-gene CP ablation and reversal analyses are now available for Hugo, Gide, Liu, and PUCH, with separately labeled Riaz source-preprocessing sensitivities. These exploratory results are reported in §3.10 and the CP perturbation figure and table. The complete gene-expression association testing family, quantitative CP-to-inflammatory-signature panel, common-patient comparison across eligible published predictors, and learned-model source-level reruns have not all been independently audited. Consequently, no molecular mechanism, causal gene effect, multiplicity-adjusted gene-level superiority, or clinical utility is inferred from the current analyses.

## Results §3.10: replace the final Riaz sentence in “Single-gene perturbations”

> None of the 49 Riaz patients matched the saved historical IPS pillars under the newly specified source preprocessing. The Riaz estimates shown with a dagger in the main heatmap are therefore a **new source-based sensitivity**, not a historically verified fifth baseline; supplementary figures describe the annotation, gene universe, and mismatch. The primary historical-baseline-gated perturbation table retains Riaz estimates as unavailable (NA).

This matches the current five-row heatmap. If the authors choose a four-cohort primary heatmap instead, remove the Riaz row from that display and state its results are shown **only** in the supplementary sensitivity figures. The data and provenance of the two constructions must remain distinct.

## Discussion §4.7: add to limitations

> Although Hugo, Gide, and Liu original IPS patient-level scores were independently reconstructed, saved PUCH patient-level pillars were not available, and the Riaz historical annotation and reported 20,716-gene scoring universe remain unrecovered. Riaz new-reconstruction results therefore cannot validate its historical IPS baseline. Source-level reproduction of the reported learned-model and published-biomarker comparator results also remains incomplete; the study's post hoc gene analyses are not evidence of protein activity, biological causality, or clinical benefit.

## Editorial cleanup and placement

- Number the main architecture plot, PUCH paired plot, CP heatmap, and supplementary figures **once**, after inserting them into the manuscript. The current draft's “figure 7” and “figure 8” placeholders do not match the separately exported figures.
- If Table 8 retains the tertiary-lymphoid comparator, use the correctly sourced **TLS12** designation and explain its cohort-dependent PCA implementation. Do not change its numerical AUROC solely to reconcile the acronym.
- Correct “an reversal” → “a reversal,” “AUROc” → “AUROC,” “realtive” → “relative,” “pertubtaion” → “perturbation,” and “requir” → “require.” Proofread the full editable source for other extraction or typing errors.
- Do not silently change the reported Riaz S+ value **0.390** in the historical development table to the newly source-derived **approximately 0.397**; they represent different preprocessing histories. Neither version resolves the missing historical mapping.
