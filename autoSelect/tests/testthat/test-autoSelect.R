test_that("Gaussian univariate and grouped best subset selection recovers exact support", {
  sim <- sim_select(n = 240L, p = 30L, s = 4L, family = gaussian(), signal = 1.2, seed = 101L)
  fit_p <- gselect(sim$X, sim$y, ic = "prediction", ncores = 2L)
  fit_s <- gselect(sim$X, sim$y, ic = "support", ncores = 2L)
  fit_f <- gselect(sim$X, sim$y, ic = "fdr", ncores = 2L)
  expect_s3_class(fit_p, "autoSelect")
  expect_setequal(fit_p$selected, sim$active_groups)
  expect_setequal(fit_s$selected, sim$active_groups)
  expect_setequal(fit_f$selected, sim$active_groups)
  expect_true(all(is.finite(predict(fit_p, sim$X, shrink = TRUE))))

  # Grouped predictors (10 groups of 3 cols each)
  simg <- sim_select(n = 260L, p = 30L, s = 3L, group_size = 3L, signal = 0.9, seed = 102L)
  fg <- gselect(simg$X, simg$y, group = simg$group, ic = "support", ncores = 2L)
  expect_setequal(fg$selected, simg$active_groups)
})

test_that("Multichannel grouped vs independent selection and always terms work cleanly", {
  set.seed(202L)
  n <- 220L; p <- 10L
  X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", 1:p)))
  Y <- cbind(y1 = 1.4 * X[, 1] + 0.9 * X[, 3] + rnorm(n),
             y2 = -1.3 * X[, 2] + 0.8 * X[, 3] + rnorm(n))
  fit_joint <- gselect(X, Y, grouped = TRUE, ic = "support", ncores = 2L)
  expect_setequal(fit_joint$selected, c("x1", "x2", "x3"))

  fit_sep <- gselect(X, Y, grouped = FALSE, ic = "support", ncores = 2L)
  expect_setequal(fit_sep$selected_by_response$y1, c("x1", "x3"))
  expect_setequal(fit_sep$selected_by_response$y2, c("x2", "x3"))

  # Always term must stay in model unpenalised
  fit_alw <- gselect(X, Y[, 1], always = "x5", ic = "support", ncores = 2L)
  expect_false("x5" %in% fit_alw$selected)
  expect_true(abs(coef(fit_alw)["x5", 1]) > 0)
})

test_that("All GLM, NB2, Multinomial CLR, and Cox families recover signal", {
  # Binomial logistic
  sb <- sim_select(n = 400L, p = 20L, s = 3L, family = binomial(), signal = 1.1, seed = 301L)
  fb <- gselect(sb$X, sb$y, family = binomial(), ic = "support", ncores = 2L)
  expect_setequal(fb$selected, sb$active_groups)

  # Poisson log
  sp <- sim_select(n = 300L, p = 20L, s = 3L, family = poisson(), signal = 0.5, seed = 302L)
  fp <- gselect(sp$X, sp$y, family = poisson(), ic = "support", ncores = 2L)
  expect_setequal(fp$selected, sp$active_groups)

  # Negative Binomial NB2 (auto theta)
  sn <- sim_select(n = 320L, p = 18L, s = 3L, family = select_nb(theta = 4), signal = 0.55, seed = 303L)
  fn <- gselect(sn$X, sn$y, family = select_nb(), ic = "support", ncores = 2L)
  expect_setequal(fn$selected, sn$active_groups)
  expect_true(is.finite(fn$theta) && fn$theta > 0)

  # Gamma log
  sg <- sim_select(n = 300L, p = 18L, s = 3L, family = Gamma("log"), signal = 0.5, seed = 304L)
  fg <- gselect(sg$X, sg$y, family = Gamma("log"), ic = "support", ncores = 2L)
  expect_setequal(fg$selected, sg$active_groups)

  # Multinomial CLR (3 classes)
  sm <- sim_select(n = 450L, p = 15L, s = 3L, m = 3L, family = select_multinom(), signal = 1.1, seed = 305L)
  fm <- gselect(sm$X, sm$y, family = select_multinom(), ic = "support", ncores = 2L)
  expect_setequal(fm$selected, sm$active_groups)
  probs <- predict(fm, sm$X, type = "response")
  expect_equal(rowSums(probs), rep(1, nrow(sm$X)), tolerance = 1e-6)
  expect_true(all(predict(fm, sm$X, type = "class") %in% levels(sm$y)))

  # Cox proportional hazards
  sc <- sim_select(n = 350L, p = 18L, s = 3L, family = select_cox(), signal = 0.85, seed = 306L)
  fc <- gselect(sc$X, sc$y, family = select_cox(), ic = "support", ncores = 2L)
  expect_setequal(fc$selected, sc$active_groups)
})

test_that("Nonnegativity constraints, weights, offsets, and formula interface work", {
  set.seed(401L)
  n <- 200L; p <- 15L
  X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", 1:p)))
  y <- 1.5 * X[, 1] + 1.2 * X[, 3] + rnorm(n)
  fnn <- gselect(X, y, nonnegative = TRUE, ic = "support", ncores = 2L)
  expect_true(all(coef(fnn)[-1, 1] >= -1e-10))
  expect_setequal(fnn$selected, c("x1", "x3"))

  # Formula interface groups factor contrasts cleanly
  df <- data.frame(y = y, f = factor(rep(letters[1:4], length.out = n)), x1 = X[, 1], x2 = X[, 2])
  df$y <- df$y + c(0, 1.5, -1.5, 0.5)[as.integer(df$f)]
  ff <- gselect_formula(y ~ f + x1 + x2, data = df, ic = "support", ncores = 2L)
  expect_setequal(ff$selected, c("f", "x1"))
  expect_length(predict(ff, newdata = df[1:5, ]), 5L)
})

test_that("Phylogenetic GLS (Pagel lambda) and clustered/phylogenetic GEE work cleanly", {
  skip_if_not_installed("ape")
  set.seed(501L)
  n <- 80L; p <- 12L
  tr <- ape::rcoal(n)
  V <- phylo_cov(tr, model = "lambda", param = 0.8)
  L <- t(chol(V))
  X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("t", 1:p)))
  y <- as.numeric(1.2 * X[, 1] - 1.1 * X[, 2] + L %*% rnorm(n, sd = 0.8))

  f_pgls <- gselect(X, y, phylo = tr, phylo_model = "lambda", ic = "support", ncores = 2L)
  expect_true(f_pgls$is_gls)
  expect_true(is.finite(f_pgls$phylo_lambda) && f_pgls$phylo_lambda > 0.2)
  expect_setequal(f_pgls$selected, c("t1", "t2"))

  # Clustered GEE (exchangeable Gaussian + sandwich inference)
  cl <- rep(1:20, each = 4)
  re <- rnorm(20, sd = 1.0)[cl]
  y_gee <- 1.5 * X[, 1] - 1.4 * X[, 3] + re + rnorm(n, sd = 0.6)
  f_gee <- gselect(X, y_gee, cluster = cl, corstr = "exchangeable",
                   ic = "support", keep_data = TRUE, ncores = 2L)
  expect_true(f_gee$is_gee)
  expect_true(f_gee$rho > 0.2)
  expect_setequal(f_gee$selected, c("t1", "t3"))
  sw <- sandwich_inference(f_gee, control = "FWER")
  expect_true(all(sw$tests$confirmed))

  # Phylogenetic GEE for binary trait
  y_bin <- rbinom(n, 1, plogis(1.4 * X[, 1] + as.numeric(L %*% rnorm(n, sd = 0.7))))
  f_pgee <- gselect(X, y_bin, family = binomial(), phylo = tr, ic = "prediction", ncores = 2L)
  expect_true(f_pgee$is_gee)
  expect_true("t1" %in% f_pgee$selected)
})

test_that("High-dimensional ISIS and sparse multichannel Poisson deconvolution work", {
  # High-dimensional dense ISIS (p = 3000, n = 150)
  sim_hd <- sim_select(n = 150L, p = 3000L, s = 5L, signal = 1.2, seed = 601L)
  f_hd <- gselect(sim_hd$X, sim_hd$y, ic = "support", ncores = 2L)
  expect_equal(f_hd$engine, "isis_splicing")
  expect_setequal(f_hd$selected, sim_hd$active_groups)

  # Sparse multichannel nonnegative Poisson deconvolution (n = p = 400, m = 12, k = 15 peaks)
  sdv <- sim_deconv(n = 400L, p = 400L, k = 15L, m = 12L, mean_height = 4000, seed = 602L)
  f_dv <- gselect(sdv$X, sdv$Y, family = poisson("identity"),
                  intercept = FALSE, nonnegative = TRUE, ic = "support", ncores = 2L)
  expect_equal(f_dv$engine, "sparse_deconv")
  # Allow +/-1 scan peak match
  matched <- sum(vapply(sdv$active, function(a) any(abs(f_dv$support - a) <= 1L), logical(1)))
  expect_gte(matched, 13L)
  expect_lte(length(f_dv$support), 18L)

  # Sparse deconvolution with unnamed X + named mandatory background columns + n x m weights
  B <- cbind(bg1 = rep(1, nrow(sdv$X)), bg2 = seq(0, 1, length.out = nrow(sdv$X)))
  X_aug <- cbind(unname(sdv$X), B)
  Y_bg <- sdv$Y + matrix(20, nrow(sdv$Y), ncol(sdv$Y))
  W_mat <- matrix(1, nrow(sdv$Y), ncol(sdv$Y))
  f_bg <- gselect(X_aug, Y_bg, family = poisson("identity"), weights = W_mat,
                  intercept = FALSE, nonnegative = TRUE,
                  always = ncol(sdv$X) + seq_len(ncol(B)),
                  ic = "gic", ncores = 2L)
  expect_equal(f_bg$engine, "sparse_deconv")
  expect_true(all(Matrix::rowSums(f_bg$coefficients[ncol(sdv$X) + seq_len(ncol(B)), , drop = FALSE]) > 0))
  matched_bg <- sum(vapply(sdv$active, function(a) any(abs(f_bg$support - a) <= 1L), logical(1)))
  expect_gte(matched_bg, 12L)

  # Tight overlapping asymmetric peaks (exercises 3-to-2 bracket collapse & coupled pair shifts)
  set.seed(603L)
  n_t <- 200L
  x_k <- seq(-12, 12)
  g_asym <- ifelse(x_k <= 0, dnorm(x_k, 0, 1.5), dnorm(x_k, 0, 3.0))
  g_asym <- g_asym / sum(g_asym)
  i_idx <- integer(); j_idx <- integer(); v_idx <- numeric()
  for (col in seq_len(n_t)) {
    rows <- col + x_k
    ok <- rows >= 1L & rows <= n_t
    i_idx <- c(i_idx, rows[ok]); j_idx <- c(j_idx, rep(col, sum(ok))); v_idx <- c(v_idx, g_asym[ok])
  }
  X_asym <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = v_idx, dims = c(n_t, n_t))
  true_loc <- c(25L, 28L, 60L, 62L, 95L, 97L, 140L, 142L, 170L, 173L)
  B_true <- matrix(0, n_t, 3L)
  B_true[true_loc, ] <- matrix(runif(length(true_loc) * 3L, 800, 3000), length(true_loc), 3L)
  mu_asym <- as.matrix(X_asym %*% B_true)
  Y_asym <- matrix(rpois(length(mu_asym), mu_asym), n_t, 3L)
  f_asym <- gselect(X_asym, Y_asym, family = poisson("identity"),
                    intercept = FALSE, nonnegative = TRUE, ic = "gic", ncores = 2L)
  expect_equal(f_asym$engine, "sparse_deconv")
  exact_hits <- sum(true_loc %in% f_asym$support)
  expect_gte(exact_hits, 9L)
  expect_lte(length(f_asym$support), 11L)
})

test_that("Universal split validation, exact selective ray, data fission, and count thinning work", {
  set.seed(701L)
  n <- 160L; p <- 8L
  X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", 1:p)))
  y <- 1.3 * X[, 1] - 1.1 * X[, 2] + rnorm(n)
  X_val <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", 1:p)))
  y_val <- 1.3 * X_val[, 1] - 1.1 * X_val[, 2] + rnorm(n)

  # Exact enumeration + conditional selective inference (known and unknown scale)
  f_ex <- gselect(X, y, exact = TRUE, dispersion = 1, ic = "support", keep_data = TRUE, ncores = 2L)
  expect_equal(f_ex$status, "enumerated")
  sel <- selective_inference(f_ex, target = "selected", control = "FWER")
  expect_true(all(sel$confirmed))

  f_ex_unk <- gselect(X, y, exact = TRUE, ic = "support", keep_data = TRUE, ncores = 2L)
  sel_unk <- selective_inference(f_ex_unk, target = "selected", control = "FWER")
  expect_true(all(sel_unk$confirmed))

  # Split-sample universal inference (FWER & FDR, subspace & scale)
  v_fwer <- validate_groups(f_ex, X_val, y_val, null = "subspace", control = "FWER")
  v_fdr  <- validate_groups(f_ex, X_val, y_val, null = "scale", control = "FDR")
  expect_true(all(v_fwer$confirmed))
  expect_true(all(v_fdr$confirmed))

  # Data fission (works for arbitrary p)
  fis <- select_fission(X, y, dispersion = 1, gamma = 0.8, seed = 7L, control = "FWER", ncores = 2L)
  expect_setequal(fis$confirmed, c("x1", "x2"))

  # Poisson count thinning (single and pooled)
  sdv <- sim_deconv(n = 250L, p = 250L, k = 8L, m = 6L, mean_height = 6000, seed = 702L)
  ct <- confirm_thinning(sdv$X, sdv$Y, train_frac = 0.5, intercept = FALSE,
                         nonnegative = TRUE, ic = "support", ncores = 2L)
  expect_gte(length(ct$confirmed), 6L)
})
