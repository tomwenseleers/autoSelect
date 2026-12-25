# Flagship Stress Benchmarks for autoSelect:
#   (1) 1,000,000-variable dense Gaussian regression (n = 1,000, p = 1,000,000, s = 60)
#       matching L0glm's exact README simulation setup.
#   (2) 10,000 x 10,000 multichannel nonnegative Poisson identity-link GC/MS
#       deconvolution (1,000 overlapping peaks across m = 226 and m = 550 channels).
#   (3) Calibration & selective inference verification (500-rep exact selective ray
#       & split-sample universal FWER/FDR null check).

suppressPackageStartupMessages({
  library(autoSelect)
  library(Matrix)
})

dir.create("c:/Users/bherr/Documents/Github/autoSelect/benchmarks/results",
           recursive = TRUE, showWarnings = FALSE)
res_dir <- "c:/Users/bherr/Documents/Github/autoSelect/benchmarks/results"

metrics_support <- function(sel_idx, true_idx, p, tol_pos = 0L) {
  if (tol_pos == 0L) {
    tp <- length(intersect(sel_idx, true_idx))
    fp <- length(setdiff(sel_idx, true_idx))
    fn <- length(setdiff(true_idx, sel_idx))
  } else {
    matched_true <- vapply(true_idx, function(a) any(abs(sel_idx - a) <= tol_pos), logical(1))
    matched_sel  <- vapply(sel_idx,  function(a) any(abs(true_idx - a) <= tol_pos), logical(1))
    tp <- sum(matched_true)
    fn <- sum(!matched_true)
    fp <- sum(!matched_sel)
  }
  tn <- max(0, p - tp - fp - fn)
  prec <- if (tp + fp > 0) tp / (tp + fp) else 0
  rec  <- if (tp + fn > 0) tp / (tp + fn) else 0
  f1   <- if (prec + rec > 0) 2 * prec * rec / (prec + rec) else 0
  den  <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc  <- if (den > 0) (as.numeric(tp) * tn - as.numeric(fp) * fn) / den else 0
  c(TP = tp, FP = fp, FN = fn, F1 = f1, MCC = mcc)
}

cat("=================================================================\n")
cat("BENCHMARK 1: 1,000,000-VARIABLE DENSE GAUSSIAN (n=1000, s=60)\n")
cat("=================================================================\n")
set.seed(123)
n <- 1000L
p <- 1000000L
X <- matrix(rnorm(n * p), n, p)
active <- sort(sample.int(p, 60L))
beta <- numeric(p)
beta[active] <- runif(60L, -0.8, 0.8)
set.seed(1)
y <- as.numeric(X[, active] %*% beta[active]) + rnorm(n)
set.seed(2)
X_te <- matrix(rnorm(500L * 60L), 500L, 60L)
mu_te <- as.numeric(X_te %*% beta[active])

mill_rows <- list()
for (crit in c("prediction", "support", "fdr", "gic")) {
  gc(FALSE)
  t0 <- proc.time()[3L]
  fit <- gselect(X, y, family = gaussian(), intercept = FALSE,
                 ic = crit, max_groups = 120L, screen_k = 200L,
                 max_isis = 4L, pair_swaps = FALSE, keep_data = FALSE,
                 ncores = 8L)
  el <- proc.time()[3L] - t0
  m_sup <- metrics_support(fit$support, active, p)
  b_hat <- as.numeric(coef(fit)[, 1L])
  beta_err <- sqrt(sum((b_hat - beta)^2))
  b_shr <- as.numeric(coef(fit, shrink = TRUE)[, 1L])
  beta_err_shr <- sqrt(sum((b_shr - beta)^2))
  cat(sprintf("autoSelect %-10s | %.2fs | TP=%2d FP=%2d FN=%2d F1=%.3f MCC=%.3f | ||b-b*||=%.3f (shr=%.3f)\n",
              crit, el, m_sup["TP"], m_sup["FP"], m_sup["FN"],
              m_sup["F1"], m_sup["MCC"], beta_err, beta_err_shr))
  mill_rows[[crit]] <- data.frame(
    method = paste0("autoSelect (", crit, ")"),
    seconds = round(el, 3),
    TP = m_sup["TP"], FP = m_sup["FP"], FN = m_sup["FN"],
    F1 = round(m_sup["F1"], 4), MCC = round(m_sup["MCC"], 4),
    beta_l2 = round(beta_err, 4), beta_l2_shrunk = round(beta_err_shr, 4),
    stringsAsFactors = FALSE
  )
}

# Compare directly against L0glm on the identical 8GB matrix!
if (requireNamespace("L0glm", quietly = TRUE)) {
  gc(FALSE)
  t0 <- proc.time()[3L]
  fit_l0 <- L0glm::l0glmFit(X, y, family = gaussian(), intercept = FALSE, ncores = 8L)
  el_l0 <- proc.time()[3L] - t0
  b_l0 <- as.numeric(coef(fit_l0))
  sel_l0 <- which(abs(b_l0) > 0)
  m_l0 <- metrics_support(sel_l0, active, p)
  err_l0 <- sqrt(sum((b_l0 - beta)^2))
  cat(sprintf("L0glm GIC+ISIS        | %.2fs | TP=%2d FP=%2d FN=%2d F1=%.3f MCC=%.3f | ||b-b*||=%.3f\n",
              el_l0, m_l0["TP"], m_l0["FP"], m_l0["FN"], m_l0["F1"], m_l0["MCC"], err_l0))
  mill_rows[["L0glm"]] <- data.frame(
    method = "L0glm (GIC + ISIS)",
    seconds = round(el_l0, 3),
    TP = m_l0["TP"], FP = m_l0["FP"], FN = m_l0["FN"],
    F1 = round(m_l0["F1"], 4), MCC = round(m_l0["MCC"], 4),
    beta_l2 = round(err_l0, 4), beta_l2_shrunk = NA_real_,
    stringsAsFactors = FALSE
  )
}
rm(X); gc(FALSE)
mill_df <- do.call(rbind, mill_rows)
write.csv(mill_df, file.path(res_dir, "million_benchmark.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("BENCHMARK 2: 10,000 x 10,000 MULTICHANNEL POISSON DECONVOLUTION\n")
cat("=================================================================\n")
deconv_rows <- list()

# 2A: L0glm exact GC/MS benchmark (n = p = 10,000, k = 1,000, m = 226 library spectra)
if (requireNamespace("L0glm", quietly = TRUE)) {
  cat("Generating L0glm::simul(method=4L, n=10000, p=10000, n_nonzero=1000, seed=2L) (m=226)...\n")
  multi226 <- L0glm::simul(method = 4L, n = 10000L, p = 10000L, n_nonzero = 1000L, seed = 2L)
  true226 <- which(Matrix::rowSums(multi226$beta_true) > 0)
  for (crit in c("support", "prediction", "fdr")) {
    gc(FALSE)
    t0 <- proc.time()[3L]
    f_d <- gselect(multi226$X, multi226$y, family = poisson("identity"),
                   intercept = FALSE, nonnegative = TRUE, ic = crit, ncores = 8L)
    el <- proc.time()[3L] - t0
    m_ex <- metrics_support(f_d$support, true226, 10000L, tol_pos = 0L)
    m_t1 <- metrics_support(f_d$support, true226, 10000L, tol_pos = 1L)
    # Channel-wise correlation on recovered spectra
    common <- intersect(f_d$support, true226)
    spec_r <- if (length(common) > 0L) {
      cor(as.numeric(f_d$coefficients[common, ]), as.numeric(multi226$beta_true[common, ]))
    } else NA_real_
    cat(sprintf("m=226 autoSelect %-10s | %.2fs | Exact: TP=%3d FP=%2d F1=%.4f | +-1: TP=%3d F1=%.4f | spec_r=%.4f\n",
                crit, el, m_ex["TP"], m_ex["FP"], m_ex["F1"], m_t1["TP"], m_t1["F1"], spec_r))
    deconv_rows[[paste0("m226_", crit)]] <- data.frame(
      setup = "GC/MS 10k x 10k x 226 (1000 peaks)",
      method = paste0("autoSelect (", crit, ")"),
      seconds = round(el, 3),
      TP = m_ex["TP"], FP = m_ex["FP"], FN = m_ex["FN"],
      F1 = round(m_ex["F1"], 4), MCC = round(m_ex["MCC"], 4),
      TP_tol1 = m_t1["TP"], F1_tol1 = round(m_t1["F1"], 4),
      spectral_r = round(spec_r, 4),
      stringsAsFactors = FALSE
    )
  }
  rm(multi226); gc(FALSE)
}

# 2B: Full 550-channel GC/MS benchmark (n = p = 10,000, k = 1,000, m = 550 mass channels!)
cat("Generating full 10,000 x 10,000 x 550 multichannel Poisson GC/MS (1,000 peaks)...\n")
if (requireNamespace("L0glm", quietly = TRUE)) {
  multi550 <- L0glm::simul(method = 4L, n = 10000L, p = 10000L, n_nonzero = 1000L, m = 550L, seed = 2L)
  X550 <- multi550$X; Y550 <- multi550$y; B550 <- multi550$beta_true
  true550 <- which(Matrix::rowSums(B550) > 0)
} else {
  multi550 <- sim_deconv(n = 10000L, p = 10000L, k = 1000L, m = 550L, seed = 2L)
  X550 <- multi550$X; Y550 <- multi550$Y; B550 <- multi550$beta_true
  true550 <- multi550$active
}
for (crit in c("support", "prediction")) {
  gc(FALSE)
  t0 <- proc.time()[3L]
  f_550 <- gselect(X550, Y550, family = poisson("identity"),
                   intercept = FALSE, nonnegative = TRUE, ic = crit, ncores = 8L)
  el <- proc.time()[3L] - t0
  m_ex <- metrics_support(f_550$support, true550, 10000L, tol_pos = 0L)
  m_t1 <- metrics_support(f_550$support, true550, 10000L, tol_pos = 1L)
  common <- intersect(f_550$support, true550)
  spec_r <- if (length(common) > 0L) {
    cor(as.numeric(f_550$coefficients[common, ]), as.numeric(B550[common, ]))
  } else NA_real_
  cat(sprintf("m=550 autoSelect %-10s | %.2fs | Exact: TP=%3d FP=%2d F1=%.4f | +-1: TP=%3d F1=%.4f | spec_r=%.4f\n",
              crit, el, m_ex["TP"], m_ex["FP"], m_ex["F1"], m_t1["TP"], m_t1["F1"], spec_r))
  deconv_rows[[paste0("m550_", crit)]] <- data.frame(
    setup = "GC/MS 10k x 10k x 550 (1000 peaks)",
    method = paste0("autoSelect (", crit, ")"),
    seconds = round(el, 3),
    TP = m_ex["TP"], FP = m_ex["FP"], FN = m_ex["FN"],
    F1 = round(m_ex["F1"], 4), MCC = round(m_ex["MCC"], 4),
    TP_tol1 = m_t1["TP"], F1_tol1 = round(m_t1["F1"], 4),
    spectral_r = round(spec_r, 4),
    stringsAsFactors = FALSE
  )
}
# Also run exact Poisson count-thinning confirmation on the 550-channel chromatogram!
gc(FALSE)
t0 <- proc.time()[3L]
ct550 <- confirm_thinning(X550, Y550, train_frac = 0.5, family = poisson("identity"),
                          intercept = FALSE, nonnegative = TRUE, ic = "support",
                          control = "FWER", alpha = 0.05, ncores = 8L)
el_ct <- proc.time()[3L] - t0
conf_idx <- match(ct550$confirmed, colnames(X550))
m_ct <- metrics_support(conf_idx, true550, 10000L, tol_pos = 0L)
cat(sprintf("m=550 Count-Thinning FWER   | %.2fs | Confirmed=%3d | Exact TP=%3d FP=%2d F1=%.4f\n",
            el_ct, length(conf_idx), m_ct["TP"], m_ct["FP"], m_ct["F1"]))
deconv_rows[["m550_thinning"]] <- data.frame(
  setup = "GC/MS 10k x 10k x 550 (1000 peaks)",
  method = "autoSelect Count-Thinning (FWER 5%)",
  seconds = round(el_ct, 3),
  TP = m_ct["TP"], FP = m_ct["FP"], FN = m_ct["FN"],
  F1 = round(m_ct["F1"], 4), MCC = round(m_ct["MCC"], 4),
  TP_tol1 = NA_integer_, F1_tol1 = NA_real_, spectral_r = NA_real_,
  stringsAsFactors = FALSE
)
rm(X550, Y550, B550, multi550); gc(FALSE)
deconv_df <- do.call(rbind, deconv_rows)
write.csv(deconv_df, file.path(res_dir, "deconv_benchmark.csv"), row.names = FALSE)
cat("Saved flagship benchmark CSVs cleanly.\n")
