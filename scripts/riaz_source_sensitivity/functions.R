## Helper functions for the Riaz IPS reconstruction (base R only)

CP_GENES <- c("PDCD1","CTLA4","LAG3","TIGIT","HAVCR2","CD274","PDCD1LG2","CD27","ICOS","IDO1")
ALIASES  <- c(IARS = "IARS1", DARS = "DARS1", SDPR = "CAVIN2")  # applied ONLY if the historical symbol is absent
MODS     <- c("ablation", "reversal", "S0_addition", "S0_reversed_addition")

## ---- SHA-256 (uses coreutils sha256sum; base R has no hash function) ----
sha256_file <- function(path) {
  out <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(out, " ")[[1]][1]
}

## ---- FPKM -> TPM per sample (columns) ----
fpkm_to_tpm <- function(m) sweep(m, 2, colSums(m), "/") * 1e6

## ---- AUROC with ties = 0.5 (Mann-Whitney) ----
auroc <- function(score, y) {
  r <- rank(score); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
## responder x nonresponder pair-credit matrix: 1 correct, 0.5 tied, 0 incorrect
pair_credit <- function(score, y) {
  sp <- score[y == 1]; sn <- score[y == 0]
  outer(sp, sn, function(a, b) (a > b) + 0.5 * (a == b))
}

## ---- IPS scoring, mirroring ips/IPS.R (without plots / 0-10 display map) ----
## z: matrix (rows = genes named by symbol, cols = samples) of ALREADY standardised values
## Returns list of pillar vectors, group-level mean z (MIG), group weights, and coverage info.
score_ips <- function(zmat_ips_rows, IPSG) {
  ## zmat_ips_rows: matrix with one row per IPSG row (NA where gene missing), cols = samples
  groups <- unique(as.vector(IPSG$NAME))
  W1 <- IPSG$WEIGHT
  nS <- ncol(zmat_ips_rows)
  MIG <- matrix(NA_real_, length(groups), nS, dimnames = list(groups, colnames(zmat_ips_rows)))
  WGT <- numeric(length(groups))
  for (k in seq_along(groups)) {
    idx <- which(as.vector(IPSG$NAME) == groups[k])
    MIG[k, ] <- colMeans(zmat_ips_rows[idx, , drop = FALSE], na.rm = TRUE)   # NaN if all missing, as in IPS.R
    WGT[k] <- mean(W1[idx])
  }
  WG <- MIG * WGT
  list(MHC = colMeans(WG[1:10, , drop = FALSE]), CP = colMeans(WG[11:20, , drop = FALSE]),
       EC  = colMeans(WG[21:24, , drop = FALSE]), SC = colMeans(WG[25:26, , drop = FALSE]),
       MIG = MIG, WEIGHT = WGT, groups = groups)
}

## ---- Paired class-stratified bootstrap machinery ----
## counts matrices let AUROC(resample) = rowSums((Cp %*% M) * Cn) / (n1*n0), M = pair-credit matrix
make_boot_counts <- function(n1, n0, B) {
  pd <- matrix(sample.int(n1, B * n1, replace = TRUE), B, n1)
  nd <- matrix(sample.int(n0, B * n0, replace = TRUE), B, n0)
  cnt <- function(d, n) { out <- matrix(0, nrow(d), n)
    for (j in seq_len(ncol(d))) out[cbind(seq_len(nrow(d)), d[, j])] <- out[cbind(seq_len(nrow(d)), d[, j])] + 1
    out }
  list(Cp = cnt(pd, n1), Cn = cnt(nd, n0), n1 = n1, n0 = n0)
}
boot_auc <- function(M, bc) rowSums((bc$Cp %*% M) * bc$Cn) / (bc$n1 * bc$n0)

## Compare modified score vs baseline score: AUROCs, delta, pair counts, bootstrap CI, exact accounting
compare_scores <- function(mod, base, y, bc) {
  Mm <- pair_credit(mod, y); Mb <- pair_credit(base, y); np <- length(Mm)
  d <- Mm - Mb
  imp <- sum(d > 0); wor <- sum(d < 0); unc <- sum(d == 0)
  delta <- auroc(mod, y) - auroc(base, y)
  acct  <- sum(d) / np                              # exact pairwise accounting of the AUROC change
  bd <- boot_auc(Mm, bc) - boot_auc(Mb, bc)
  ci <- unname(quantile(bd, c(0.025, 0.975), type = 7))
  list(delta = delta, acct_err = abs(delta - acct), ci_lo = ci[1], ci_hi = ci[2],
       imp = imp, wor = wor, unc = unc, np = np)
}
