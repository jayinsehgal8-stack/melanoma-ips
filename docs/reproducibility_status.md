# Reproducibility status

This page records **what has and has not been verified in this repository**. The existence of saved outputs does not demonstrate independently executable reproduction.

| Component | Status | Limitations / next verification |
| --- | --- | --- |
| IPS architecture and sample standardization | Synthetic unit tests provided | Compare full feature/group hierarchy against original IPS.R and historical outputs |
| Four-cohort IPS reference table | Archived outside this public repository | Reconstruct patient-level MHC/CP/EC/SC and S+ against immutable references |
| Hugo/Gide/Liu/PUCH gene perturbations | Previously computed; not re-executed here | Recover cohort inputs/predictions and reproduce all 10-gene outputs |
| Riaz historical patient-level IPS | Unresolved | Original 20,716-gene universe and historical annotation not recovered |
| Riaz alternative reconstruction | Exploratory sensitivity analysis | Must remain separate from historically verified results |
| PUCH expression normalization | Partially reconstructed | Confirm original RSEM TPM/FPKM files, gene universe and log transformation |
| Gene-response Holm family (50 tests) | Reported, awaiting full independent audit | Recover all effects and adjusted p values |
| Inflammation-marker associations | Reported, awaiting full independent audit | Recover exact testing family and all adjusted results |
| LOCO ridge and learned CP coefficient | Historical summary only | Recover and execute original modeling source and train/test boundaries |
| Published comparator benchmarking | Partial | Some comparators and input representations remain unresolved |

## Integrity requirements

1. Do not infer original preprocessing decisions from a desired score.
2. Evaluate agreement at the patient level; a matching AUROC is insufficient.
3. Keep exploratory sensitivity results separate from reference-matched primary results.
4. Record scripts, versions, input hashes, seed, tolerances, and corrections.
5. Do not claim a full paper reproduction until a fresh environment regenerates every published display.
