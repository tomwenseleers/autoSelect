test_that("2-bit PLINK .bed/.bim/.fam I/O and out-of-core multilocus GWAS work cleanly", {
  set.seed(2026)
  n <- 350L
  p <- 600L
  maf <- stats::runif(p, 0.08, 0.45)
  G <- matrix(stats::rbinom(n * p, 2L, rep(maf, each = n)), n, p)
  colnames(G) <- paste0("rs", seq_len(p))
  rownames(G) <- paste0("ID", seq_len(n))
  # Inject 3% missing genotypes
  G_na <- G
  miss_idx <- sample.int(length(G_na), round(0.03 * length(G_na)))
  G_na[miss_idx] <- NA_real_

  pref <- tempfile("as_plink_gwas_")
  on.exit(unlink(paste0(pref, c(".bed", ".bim", ".fam"))), add = TRUE)

  # Population covariate (ancestry proportion) + 4 causal SNPs
  pop_cov <- cbind(PC1 = stats::rnorm(n))
  causal <- c(25L, 140L, 310L, 520L)
  beta_true <- c(1.1, -1.0, 0.95, -1.15)
  y_quant <- 1.5 + 1.2 * pop_cov[, 1L] + as.numeric(G[, causal] %*% beta_true) + stats::rnorm(n, 0, 1.0)
  fam_df <- data.frame(FID = rownames(G), IID = rownames(G), PID = 0L, MID = 0L, SEX = 1L, PHENO = y_quant)
  write_plink(G_na, pref, fam = fam_df)

  # 1. Exact bit-for-bit round-trip (dense + sparse + mean imputation)
  G_raw <- read_plink(pref, sparse = FALSE, impute = "none")
  expect_true(all(is.na(G_raw) == is.na(G_na)))
  expect_true(all(G_raw[!is.na(G_na)] == G_na[!is.na(G_na)]))
  G_imp <- read_plink(pref, sparse = FALSE, impute = "mean")
  expect_false(anyNA(G_imp))
  G_sp <- read_plink(pref, sparse = TRUE, impute = "none")
  expect_s4_class(G_sp, "dgCMatrix")
  expect_equal(as.integer(attr(G_sp, "n_missing")), length(miss_idx))

  # 2. Direct out-of-core 2-bit streaming quantitative multilocus GWAS (Gaussian, FDR)
  fit_q <- gselect(paste0(pref, ".bed"), y = y_quant, covariates = pop_cov,
                   family = stats::gaussian(), ic = "fdr", alpha = 0.05,
                   ncores = 2L)
  expect_s3_class(fit_q, "autoSelect")
  expect_equal(fit_q$engine, "plink_isis_splicing")
  expect_true(all(paste0("rs", causal) %in% fit_q$selected))
  expect_lte(length(fit_q$selected), 6L)
  expect_equal(nrow(fit_q$bim_selected), length(fit_q$selected))

  # 3. Auto-reading phenotype from .fam column 6 when y = NULL
  fit_fam <- gselect(pref, covariates = pop_cov, ic = "support", alpha = 0.05, ncores = 2L)
  expect_true(all(paste0("rs", causal) %in% fit_fam$selected))

  # 4. Direct case-control binary GWAS (Binomial logit) with missing phenotypes
  eta_bin <- -0.8 + 0.8 * pop_cov[, 1L] + as.numeric(G[, causal[1:2]] %*% c(1.6, -1.6))
  y_bin <- stats::rbinom(n, 1L, stats::plogis(eta_bin))
  y_bin[c(1L, 10L)] <- NA_real_
  fit_bin <- gselect(paste0(pref, ".bed"), y = y_bin, covariates = pop_cov,
                     family = stats::binomial(), ic = "fdr", alpha = 0.10,
                     ncores = 2L)
  expect_equal(fit_bin$engine, "plink_isis_splicing")
  expect_true(all(paste0("rs", causal[1:2]) %in% fit_bin$selected))
  expect_equal(length(fit_bin$fitted.values), n)

  # 5. Direct 10x Genomics .mtx.gz directory & 10x .h5 sparse count I/O + gselect(dir, y)
  Y_sc <- Matrix::Matrix(matrix(stats::rpois(120 * 50, 0.4), 120, 50), sparse = TRUE)
  rownames(Y_sc) <- paste0("Cell", seq_len(120))
  colnames(Y_sc) <- paste0("Gene", seq_len(50))
  d10x <- tempfile("as_10x_")
  on.exit(unlink(d10x, recursive = TRUE), add = TRUE)
  write_10x(Y_sc, d10x, format = "mtx", gzip = TRUE)
  Y_sc_rt <- read_10x(d10x)
  expect_s4_class(Y_sc_rt, "dgCMatrix")
  expect_equal(sum(abs(Y_sc_rt - Y_sc)), 0)
  y_sc <- 1.0 + 1.5 * as.numeric(Y_sc[, 5L]) - 1.4 * as.numeric(Y_sc[, 20L]) + stats::rnorm(120, 0, 0.5)
  fit_sc <- gselect(d10x, y_sc, ic = "support", ncores = 2L)
  expect_true(all(c("Gene5", "Gene20") %in% fit_sc$selected))
  if (requireNamespace("rhdf5", quietly = TRUE)) {
    h5_f <- tempfile("as_10x_", fileext = ".h5")
    on.exit(unlink(h5_f), add = TRUE)
    write_10x(Y_sc, h5_f, format = "h5")
    expect_equal(sum(abs(read_10x(h5_f) - Y_sc)), 0)
  }
})
