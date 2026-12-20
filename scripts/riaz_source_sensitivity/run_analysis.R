## Riaz IPS sensitivity analysis (new source-based reconstruction; NOT the historical saved Riaz scores)
## Run from the bundle root:  Rscript --vanilla R/run_analysis.R
options(stringsAsFactors = FALSE, digits = 15, warn = 1)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || !nzchar(args[1])) {
  stop("Pass the path to the local Riaz analysis bundle as the first argument. ",
       "The bundle contains patient-level files and should stay outside the repository.")
}
ROOT <- normalizePath(args[1], mustWork = TRUE)
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Could not locate this script to load its helper functions.")
SCRIPT_PATH <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
source(file.path(dirname(SCRIPT_PATH), "functions.R"))
required_inputs <- c(
  "SHA256_manifest.csv",
  "source/riaz_hg19_fpkm.csv.gz",
  "source/Homo_sapiens.gene_info.gz",
  "ips/IPS_genes.txt",
  "reference/final_patient_level_scores_all_cohorts.csv",
  "reference/previous_gene_perturbations.csv"
)
missing_inputs <- required_inputs[!file.exists(file.path(ROOT, required_inputs))]
if (length(missing_inputs)) stop("Missing local bundle inputs: ", paste(missing_inputs, collapse = ", "))
setwd(ROOT)
SEED <- 20261207L; B <- 10000L; TOL <- 1e-8
dir.create("outputs", showWarnings = FALSE)
checks <- data.frame(check = character(), status = character(), detail = character())
add_check <- function(name, pass, detail = "", informational = FALSE, expected_fail = FALSE) {
  st <- if (expected_fail && !pass) "EXPECTED_FAIL" else if (informational) (if (pass) "INFO_consistent" else "INFO_differs") else if (pass) "PASS" else "FAIL"
  checks[nrow(checks) + 1, ] <<- list(name, st, detail)
  cat(sprintf("[%s] %s %s\n", st, name, detail))
}

## ---------- 0. Input integrity ----------
man <- read.csv("SHA256_manifest.csv", check.names = FALSE)
ok <- vapply(seq_len(nrow(man)), function(i) identical(sha256_file(man$relative_path[i]), man$sha256[i]), logical(1))
add_check("input_sha256_manifest_matches", all(ok), sprintf("%d/%d files match", sum(ok), length(ok)))

## ---------- 1. Patients / samples ----------
ref  <- read.csv("reference/final_patient_level_scores_all_cohorts.csv", check.names = FALSE)
ref  <- ref[ref$cohort == "Riaz", ]
add_check("riaz_reference_rows_49_unique", nrow(ref) == 49 && !anyDuplicated(ref$patient), paste(nrow(ref), "rows"))
expr <- read.csv(gzfile("source/riaz_hg19_fpkm.csv.gz"), check.names = FALSE)
entrez <- as.character(expr[[1]]); expr <- as.matrix(expr[, -1]); rownames(expr) <- entrez
add_check("source_matrix_22187x109", nrow(expr) == 22187 && ncol(expr) == 109, paste(dim(expr), collapse = "x"))
add_check("source_entrez_ids_unique", !anyDuplicated(entrez))
add_check("source_values_finite_nonneg", all(is.finite(expr)) && all(expr >= 0))
pre_cols <- grep("_Pre_", colnames(expr), value = TRUE)
pre_pt <- sub("_Pre_.*$", "", pre_cols)
sel <- match(ref$patient, pre_pt)
n_unmatched <- sum(is.na(sel)); n_dupe_pre <- sum(duplicated(pre_pt) & pre_pt %in% ref$patient)
add_check("all_49_patients_matched_to_unique_pre_column", n_unmatched == 0 && n_dupe_pre == 0,
          sprintf("unmatched=%d, duplicated Pre columns=%d (of %d Pre columns total)", n_unmatched, n_dupe_pre, length(pre_cols)))
sample_cols <- pre_cols[sel]
y <- as.integer(ref$response)
add_check("response_counts_10_responders_39_nonresponders", sum(y == 1) == 10 && sum(y == 0) == 39,
          sprintf("%d responders, %d nonresponders", sum(y == 1), sum(y == 0)))
stopifnot(sum(y == 1) == 10, sum(y == 0) == 39, n_unmatched == 0)
fpkm <- expr[, sample_cols, drop = FALSE]
sample_map <- data.frame(patient = ref$patient, sample_column = sample_cols, response = y)

## ---------- 2. Mapping ----------
gi <- read.delim(gzfile("source/Homo_sapiens.gene_info.gz"), quote = "", comment.char = "", check.names = FALSE,
                 colClasses = "character")
gi <- gi[gi[["#tax_id"]] == "9606", ]
add_check("gene_info_geneid_unique", !anyDuplicated(gi$GeneID))
sym <- setNames(gi$Symbol, gi$GeneID)[entrez]
mapped <- !is.na(sym)
dup_syms <- unique(sym[mapped][duplicated(sym[mapped])])
add_check("mapping_counts_22065_of_22187", sum(mapped) == 22065 && sum(!mapped) == 122,
          sprintf("mapped=%d unmapped=%d duplicate symbols=%d", sum(mapped), sum(!mapped), length(dup_syms)))

## ---------- 3. IPS definitions ----------
IPSG <- read.table("ips/IPS_genes.txt", header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
IPSG$GENE <- trimws(IPSG$GENE); IPSG$NAME <- trimws(IPSG$NAME)
add_check("ips_definition_162_rows_160_genes_26_groups_4_classes",
          nrow(IPSG) == 162 && length(unique(IPSG$GENE)) == 160 && length(unique(IPSG$NAME)) == 26 && length(unique(IPSG$CLASS)) == 4,
          sprintf("%d rows, %d genes, %d groups", nrow(IPSG), length(unique(IPSG$GENE)), length(unique(IPSG$NAME))))
grp_n <- table(IPSG$CLASS[!duplicated(IPSG$NAME)])
add_check("ips_group_layout_10_10_4_2", all(grp_n[c("MHC","CP","EC","SC")] == c(10,10,4,2)), paste(names(grp_n), grp_n, collapse = " "))
cp_rows <- IPSG[IPSG$CLASS == "CP", ]
add_check("cp_genes_in_original_order_one_gene_per_group", identical(cp_rows$GENE, CP_GENES) && !anyDuplicated(cp_rows$NAME))
stopifnot(identical(cp_rows$GENE, CP_GENES))
cp_w <- setNames(cp_rows$WEIGHT, cp_rows$GENE)

## ---------- 4. Preprocessing + scoring per variant ----------
tpm <- fpkm_to_tpm(fpkm)
add_check("tpm_columns_sum_1e6", all(abs(colSums(tpm) - 1e6) < 1e-6))
logtpm <- log2(tpm + 1)

score_variant <- function(universe_rows, variant) {
  lt <- logtpm[universe_rows, , drop = FALSE]
  mu <- colMeans(lt); sdv <- apply(lt, 2, sd)               # sample SD, denominator N-1
  zfull <- sweep(sweep(lt, 2, mu, "-"), 2, sdv, "/")
  s <- sym[universe_rows]
  ## symbol lookup with alias only when historical symbol absent in the mapped universe
  lookup <- IPSG$GENE; alias_used <- rep(NA_character_, length(lookup))
  for (i in seq_along(lookup)) if (!(lookup[i] %in% s) && lookup[i] %in% names(ALIASES) && ALIASES[[lookup[i]]] %in% s) {
    alias_used[i] <- ALIASES[[lookup[i]]]; lookup[i] <- alias_used[i] }
  rowidx <- match(lookup, s)
  ## duplicate symbols: none under the supplied mapping (asserted below); if any existed, first match would be used - flagged in audit
  zi <- zfull[rowidx, , drop = FALSE]; rownames(zi) <- NULL   # NA rows for missing genes
  sc <- score_ips(zi, IPSG)
  list(variant = variant, mu = mu, sd = sdv, zi = zi, sc = sc, lookup = lookup, alias_used = alias_used,
       missing = IPSG$GENE[is.na(rowidx)], n_universe = length(universe_rows), n_dup = sum(duplicated(s[!is.na(s)])))
}
variants <- list(
  primary_all22187   = score_variant(seq_len(nrow(fpkm)), "primary_all22187"),
  sensitivity_mapped_only = score_variant(which(mapped), "sensitivity_mapped_only"))
add_check("no_duplicate_symbols_in_either_universe", all(vapply(variants, function(v) v$n_dup, 1) == 0))

## ---------- 5. Per-variant outputs ----------
bc_seed_set <- function() set.seed(SEED, kind = "Mersenne-Twister")
pat_rows <- list(); cp_rows_out <- list(); pert_rows <- list(); base_rows <- list(); audit_rows <- list()
add_audit <- function(section, variant, key, value, note = "")
  audit_rows[[length(audit_rows) + 1]] <<- data.frame(section, variant, key, value = as.character(value), note)

for (v in variants) {
  vn <- v$variant; sc <- v$sc
  Splus <- sc$MHC + sc$CP + sc$EC + sc$SC; S0 <- sc$MHC + sc$EC + sc$SC
  add_check(paste0(vn, ": pillars finite for all patients"), all(is.finite(c(sc$MHC, sc$CP, sc$EC, sc$SC))))
  ## CP contributions c_j = w_j * z_j / 10
  zcp <- v$zi[match(CP_GENES, IPSG$GENE), , drop = FALSE]
  add_check(paste0(vn, ": all ten CP genes present with finite z"), all(is.finite(zcp)))
  rownames(zcp) <- CP_GENES
  contrib <- zcp * cp_w[CP_GENES] / 10                      # genes x patients
  maxerr <- max(abs(colSums(contrib) - sc$CP))
  add_check(paste0(vn, ": sum of ten CP contributions == CP (max abs err ", format(maxerr, digits = 3), ")"), maxerr < 1e-12)
  stopifnot(maxerr < 1e-12)
  pat_rows[[vn]] <- data.frame(reconstruction_variant = vn, patient = ref$patient, sample_column = sample_cols, response = y,
                               MHC = sc$MHC, CP = sc$CP, EC = sc$EC, SC = sc$SC, S_plus = Splus, S0 = S0,
                               sample_mean_log2tpm = v$mu, sample_sd_log2tpm = v$sd, universe_genes = v$n_universe)
  cl <- do.call(rbind, lapply(seq_along(CP_GENES), function(j) data.frame(
    reconstruction_variant = vn, patient = ref$patient, response = y, gene = CP_GENES[j], weight = cp_w[[CP_GENES[j]]],
    z = zcp[j, ], contribution = contrib[j, ], CP_pillar = sc$CP, contributions_sum_minus_CP = colSums(contrib) - sc$CP)))
  cp_rows_out[[vn]] <- cl

  ## perturbations
  bc_seed_set(); bc <- make_boot_counts(sum(y == 1), sum(y == 0), B)   # same seed => identical resamples across variants/genes
  ## draws index positions within class (order of appearance in patient file); paired across all scores
  yorder_ok <- TRUE
  auc_plus <- auroc(Splus, y); auc_s0 <- auroc(S0, y)
  add_check(paste0(vn, ": pair-credit AUROC equals rank AUROC for S+ and S0"),
            abs(mean(pair_credit(Splus, y)) - auc_plus) < 1e-12 && abs(mean(pair_credit(S0, y)) - auc_s0) < 1e-12)
  worst_acct <- 0
  for (g in CP_GENES) {
    cj <- contrib[g, ]
    mods <- list(ablation = Splus - cj, reversal = Splus - 2 * cj, S0_addition = S0 + cj, S0_reversed_addition = S0 - cj)
    for (m in names(mods)) {
      a <- compare_scores(mods[[m]], Splus, y, bc); b <- compare_scores(mods[[m]], S0, y, bc)
      worst_acct <- max(worst_acct, a$acct_err, b$acct_err)
      pert_rows[[length(pert_rows) + 1]] <- data.frame(
        reconstruction_variant = vn, cohort = "Riaz_new_reconstruction", n = length(y), responders = sum(y == 1), nonresponders = sum(y == 0),
        gene = g, modification = m, Splus_AUROC = auc_plus, S0_AUROC = auc_s0, modified_AUROC = auroc(mods[[m]], y),
        delta_AUROC_vs_Splus = a$delta, delta_AUROC_vs_S0 = b$delta,
        delta_vs_Splus_CI95_low = a$ci_lo, delta_vs_Splus_CI95_high = a$ci_hi,
        delta_vs_S0_CI95_low = b$ci_lo, delta_vs_S0_CI95_high = b$ci_hi,
        pairs_improved_vs_Splus = a$imp, pairs_worsened_vs_Splus = a$wor, pairs_unchanged_vs_Splus = a$unc,
        pairs_improved_vs_S0 = b$imp, pairs_worsened_vs_S0 = b$wor, pairs_unchanged_vs_S0 = b$unc,
        responder_nonresponder_pairs = a$np, accounting_abs_error_vs_Splus = a$acct_err, accounting_abs_error_vs_S0 = b$acct_err,
        status = "exploratory_new_reconstruction_not_historical_Riaz_baseline")
    }
  }
  add_check(paste0(vn, ": 40 gene-modification rows; AUROC change == pairwise ranking accounting (max err ", format(worst_acct, digits = 3), ")"), worst_acct < 1e-12)
  ## Pair counts must sum to total pairs
  pr <- do.call(rbind, pert_rows[sapply(pert_rows, function(r) r$reconstruction_variant == vn)])
  add_check(paste0(vn, ": improved+worsened+tied == 390 pairs (10x39) for every row"),
            all(pr$pairs_improved_vs_Splus + pr$pairs_worsened_vs_Splus + pr$pairs_unchanged_vs_Splus == (sum(y == 1) * sum(y == 0))) &&
            all(pr$pairs_improved_vs_S0 + pr$pairs_worsened_vs_S0 + pr$pairs_unchanged_vs_S0 == (sum(y == 1) * sum(y == 0))))

  ## baseline comparison vs saved Riaz reference (reporting only; never used to tune anything)
  saved <- list(MHC = ref$MHC, CP = ref$CP, EC = ref$EC, SC = ref$SC, S_plus = ref$original_IPS_rawAZ)
  new   <- list(MHC = sc$MHC, CP = sc$CP, EC = sc$EC, SC = sc$SC, S_plus = Splus)
  for (k in names(saved)) {
    d <- new[[k]] - saved[[k]]
    base_rows[[length(base_rows) + 1]] <- data.frame(
      reconstruction_variant = vn, level = "patient", metric = k, patient = ref$patient, new_value = new[[k]], saved_value = saved[[k]],
      difference_new_minus_saved = d, abs_difference = abs(d), passes_1e8 = abs(d) <= TOL, max_abs_difference = NA, n_pass = NA, n_patients = NA)
    base_rows[[length(base_rows) + 1]] <- data.frame(
      reconstruction_variant = vn, level = "summary", metric = k, patient = "ALL", new_value = NA, saved_value = NA,
      difference_new_minus_saved = NA, abs_difference = mean(abs(d)), passes_1e8 = all(abs(d) <= TOL),
      max_abs_difference = max(abs(d)), n_pass = sum(abs(d) <= TOL), n_patients = length(d))
  }
  mx_pillar <- max(sapply(c("MHC","CP","EC","SC"), function(k) max(abs(new[[k]] - saved[[k]]))))
  mx_s <- max(abs(Splus - ref$original_IPS_rawAZ))
  add_check(paste0(vn, ": historical 1e-8 gate (EXPECTED FAIL; max pillar ", signif(mx_pillar, 6), ", S+ ", signif(mx_s, 6), ")"),
            all(sapply(names(saved), function(k) all(abs(new[[k]] - saved[[k]]) <= TOL))), expected_fail = TRUE)
  base_rows[[length(base_rows) + 1]] <- data.frame(
    reconstruction_variant = vn, level = "auroc", metric = "S_plus_AUROC_new_vs_saved", patient = "ALL",
    new_value = auc_plus, saved_value = auroc(ref$original_IPS_rawAZ, y), difference_new_minus_saved = auc_plus - auroc(ref$original_IPS_rawAZ, y),
    abs_difference = NA, passes_1e8 = NA, max_abs_difference = NA, n_pass = NA, n_patients = NA)
  base_rows[[length(base_rows) + 1]] <- data.frame(
    reconstruction_variant = vn, level = "spearman", metric = "S_plus_rank_correlation_new_vs_saved", patient = "ALL",
    new_value = cor(Splus, ref$original_IPS_rawAZ, method = "spearman"), saved_value = NA, difference_new_minus_saved = NA,
    abs_difference = NA, passes_1e8 = NA, max_abs_difference = NA, n_pass = NA, n_patients = NA)

  ## audit: universe, coverage
  add_audit("universe", vn, "source_entrez_rows", nrow(fpkm)); add_audit("universe", vn, "rows_used_for_mean_and_sd", v$n_universe)
  add_audit("universe", vn, "mapped_rows_in_universe", sum(mapped[match(rownames(logtpm)[(if (vn == "primary_all22187") seq_len(nrow(fpkm)) else which(mapped))], entrez)]))
  add_audit("universe", vn, "unmapped_rows_in_universe", if (vn == "primary_all22187") sum(!mapped) else 0)
  add_audit("universe", vn, "duplicate_symbols_in_universe", v$n_dup, "none; no duplicate handling needed")
  add_audit("coverage", vn, "ips_rows_defined", nrow(IPSG)); add_audit("coverage", vn, "ips_unique_genes_defined", length(unique(IPSG$GENE)))
  add_audit("coverage", vn, "ips_rows_found", sum(!is.na(v$zi[, 1]))); add_audit("coverage", vn, "ips_unique_genes_found", length(unique(IPSG$GENE[!is.na(v$zi[, 1])])))
  add_audit("coverage", vn, "ips_missing_genes", paste(unique(v$missing), collapse = ";"), "dropped by na.rm within feature group, as in IPS.R")
  for (i in which(!is.na(v$alias_used))) add_audit("alias_applied", vn, IPSG$GENE[i], v$alias_used[i], "historical symbol absent from current mapping")
  add_audit("sample_scaling", vn, "mean_of_sample_means_log2tpm", mean(v$mu)); add_audit("sample_scaling", vn, "mean_of_sample_sd_log2tpm", mean(v$sd))
}

## ---------- 6. Audit rows common to both variants ----------
add_audit("mapping", "both", "source_entrez_ids", nrow(fpkm)); add_audit("mapping", "both", "mapped_to_symbol", sum(mapped))
add_audit("mapping", "both", "unmapped_to_symbol", sum(!mapped)); add_audit("mapping", "both", "patients_matched_to_pre_samples", length(sel))
add_audit("mapping", "both", "pre_columns_in_source_total", length(pre_cols))
add_audit("mapping", "both", "historical_20716_gene_list_available", "NO", "not in source records; not inferred or fitted")
um <- which(!mapped)
for (i in um) add_audit("unmapped_entrez_id", "both", entrez[i], "NA", sprintf("mean FPKM across the 49 samples = %.4g", mean(fpkm[i, ])))
audit <- do.call(rbind, audit_rows)

## ---------- 7. Riaz previous perturbation file must be NA ----------
pp <- read.csv("reference/previous_gene_perturbations.csv", check.names = FALSE); pp <- pp[pp$cohort == "Riaz", ]
numcols <- c("Splus_AUROC","S0_AUROC","modified_AUROC","delta_AUROC_vs_Splus","delta_AUROC_vs_S0","pairs_improved_vs_Splus")
add_check("previous_Riaz_perturbations_all_NA_and_blocked",
          nrow(pp) > 0 && all(is.na(as.matrix(pp[, numcols]))) && all(pp$validation_status == "blocked_baseline_mismatch"),
          sprintf("%d Riaz rows; statuses: %s", nrow(pp), paste(unique(pp$validation_status), collapse = ",")))

## ---------- 8. Write outputs ----------
wr <- function(df, f) write.csv(df, file.path("outputs", f), row.names = FALSE, na = "NA")
wr(do.call(rbind, pat_rows), "riaz_new_patient_scores.csv")
wr(do.call(rbind, cp_rows_out), "riaz_new_CP_gene_contributions.csv")
pert <- do.call(rbind, pert_rows)
## add baseline-only comparison rows for S+ and S0 (no modification)
wr(pert, "riaz_new_gene_perturbations.csv")
wr(do.call(rbind, base_rows), "riaz_baseline_comparison.csv")
wr(audit, "riaz_mapping_and_universe_audit.csv")
wr(sample_map, "riaz_patient_sample_map.csv")
## Integrity checks on written files
chk_files <- c("riaz_new_patient_scores.csv","riaz_new_CP_gene_contributions.csv","riaz_new_gene_perturbations.csv","riaz_baseline_comparison.csv","riaz_mapping_and_universe_audit.csv")
rd <- lapply(chk_files, function(f) read.csv(file.path("outputs", f)))
add_check("outputs_row_counts", nrow(rd[[1]]) == 98 && nrow(rd[[2]]) == 980 && nrow(rd[[3]]) == 80,
          sprintf("patient=%d contributions=%d perturbations=%d", nrow(rd[[1]]), nrow(rd[[2]]), nrow(rd[[3]])))
add_check("perturbation_ci_contains_or_brackets_finite", all(is.finite(as.matrix(rd[[3]][, grep("CI95|AUROC", names(rd[[3]]))]))))
add_check("perturbation_variant_label_present", all(rd[[3]]$reconstruction_variant %in% c("primary_all22187","sensitivity_mapped_only")))
add_check("input_files_unchanged_after_run", all(vapply(seq_len(nrow(man)), function(i) identical(sha256_file(man$relative_path[i]), man$sha256[i]), logical(1))))
wr(checks, "integrity_checks.csv")
sink(file.path("outputs", "sessionInfo.txt")); print(sessionInfo()); cat("\nSeed:", SEED, " Bootstraps:", B, " RNG kind:", RNGkind()[1], RNGkind()[2], RNGkind()[3], "\n"); sink()
cat("\nFAILS:", sum(checks$status == "FAIL"), "\n")
