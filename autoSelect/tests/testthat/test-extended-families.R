test_that("select_zip and select_zinb recover true predictors under excess zeros", {
  set.seed(101)
  n <- 240; p <- 20
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("x", seq_len(p))
  beta_true <- rep(0, p); beta_true[c(2, 7, 14)] <- c(0.85, -0.75, 0.70)
  mu <- exp(1.3 + as.numeric(X %*% beta_true))

  # Zero-Inflated Poisson (35% structural zeros)
  z_zip <- rbinom(n, 1, 0.35)
  y_zip <- ifelse(z_zip == 1, 0, rpois(n, mu))
  fit_zip <- gselect(X, y_zip, family = select_zip(), ic = "support", ncores = 1L)
  expect_s3_class(fit_zip, "autoSelect")
  expect_true(all(c("x2", "x7", "x14") %in% fit_zip$selected))
  expect_true(fit_zip$pi0 > 0.15 && fit_zip$pi0 < 0.60)

  # Zero-Inflated Negative Binomial (35% structural zeros, theta = 3)
  z_zinb <- rbinom(n, 1, 0.35)
  y_zinb <- ifelse(z_zinb == 1, 0, rnbinom(n, mu = mu, size = 3))
  fit_zinb <- gselect(X, y_zinb, family = select_zinb(), ic = "support", ncores = 1L)
  expect_s3_class(fit_zinb, "autoSelect")
  expect_true(all(c("x2", "x7", "x14") %in% fit_zinb$selected))
  expect_true(fit_zinb$pi0 > 0.15 && fit_zinb$pi0 < 0.60)
})

test_that("select_dm recovers true drivers of overdispersed Dirichlet-Multinomial counts", {
  set.seed(102)
  n <- 180; p <- 15; m <- 6
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("x", seq_len(p))
  B <- matrix(0, p, m)
  B[1, ] <- c(0.9, -0.8, 0.5, -0.5, 0.2, -0.3)
  B[4, ] <- c(-0.7, 0.8, -0.4, 0.6, -0.3, 0.2)
  alpha_mat <- exp(1.2 + X %*% B)
  Y <- matrix(0, n, m)
  for (i in seq_len(n)) {
    g <- rgamma(m, shape = alpha_mat[i, ], rate = 1)
    p_i <- g / sum(g)
    Y[i, ] <- as.numeric(rmultinom(1, size = 400, prob = p_i))
  }
  fit_dm <- gselect(X, Y, family = select_dm(), ic = "support", ncores = 1L)
  expect_s3_class(fit_dm, "autoSelect")
  expect_true(all(c("x1", "x4") %in% fit_dm$selected))
  expect_equal(dim(fit_dm$fitted.values), c(n, m))
  expect_true(all(abs(rowSums(fit_dm$fitted.values) - 1) < 1e-6))
})

test_that("select_student_t resists gross outliers and select_tobit handles LOD censoring", {
  set.seed(103)
  n <- 200; p <- 18
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("x", seq_len(p))
  beta_true <- rep(0, p); beta_true[c(3, 9)] <- c(1.6, -1.4)
  eta <- 1.0 + as.numeric(X %*% beta_true)

  # 8% gross outliers
  y_out <- eta + rnorm(n, 0, 0.6)
  out_idx <- sample.int(n, 16)
  y_out[out_idx] <- y_out[out_idx] + sample(c(-1, 1), 16, TRUE) * runif(16, 18, 28)
  fit_t <- gselect(X, y_out, family = select_student_t(df = 4), ic = "support", ncores = 1L)
  expect_s3_class(fit_t, "autoSelect")
  expect_setequal(fit_t$selected, c("x3", "x9"))

  # Left-censored Tobit at LOD = 0
  y_lat <- eta + rnorm(n, 0, 0.6)
  y_tob <- pmax(0, y_lat)
  fit_tob <- gselect(X, y_tob, family = select_tobit(lod = 0), ic = "support", ncores = 1L)
  expect_s3_class(fit_tob, "autoSelect")
  expect_setequal(fit_tob$selected, c("x3", "x9"))
  expect_true(cor(as.numeric(fit_tob$eta), eta) > 0.94)
})

test_that("gselect handles native NA values in univariate and multichannel responses", {
  set.seed(104)
  n <- 160; p <- 15
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("x", seq_len(p))
  beta <- rep(0, p); beta[c(1, 5, 10)] <- c(1.5, -1.3, 1.1)
  y <- 0.5 + as.numeric(X %*% beta) + rnorm(n, 0, 0.7)
  y_na <- y
  y_na[sample.int(n, 24)] <- NA_real_

  fit_u <- gselect(X, y_na, family = gaussian(), ic = "support", ncores = 1L)
  expect_true(fit_u$has_na)
  expect_equal(nrow(fit_u$fitted.values), n)
  expect_setequal(fit_u$selected, c("x1", "x5", "x10"))

  # Multichannel entrywise NA (15% missing cells across 4 outcomes)
  m <- 4
  B <- matrix(0, p, m)
  B[c(2, 6), ] <- matrix(c(1.4, -1.2, 1.1, -1.5, -1.3, 1.2, 1.4, -1.1), 2, m)
  Y_mc <- 1.0 + X %*% B + matrix(rnorm(n * m, 0, 0.6), n, m)
  Y_mc_na <- Y_mc
  Y_mc_na[sample.int(length(Y_mc), round(0.15 * length(Y_mc)))] <- NA_real_
  fit_mc <- gselect(X, Y_mc_na, family = gaussian(), grouped = TRUE, ic = "support", ncores = 1L)
  expect_true(fit_mc$has_na)
  expect_equal(dim(fit_mc$fitted.values), c(n, m))
  expect_setequal(fit_mc$selected, c("x2", "x6"))
})
