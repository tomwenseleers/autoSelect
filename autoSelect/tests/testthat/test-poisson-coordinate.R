test_that("a single Poisson trace agrees with repeated channels on a fixed support path", {
  # Exercise the cached single-channel products against the general solver.
  set.seed(171117)
  n <- 96L
  time <- seq_len(n)
  x <- outer(time, c(15, 17, 26, 42, 44, 58, 60, 71, 73, 82), "-")
  x <- exp(-0.5 * (x / 1.8)^2)
  x[x < 1e-5] <- 0
  X <- Matrix::Matrix(cbind(1, x), sparse = TRUE)
  mu <- 10 + 3e3 * x[, 2] + 8e3 * x[, 4] + 5e3 * x[, 7] + 2e3 * x[, 9]
  y <- rpois(n, mu)
  wt <- seq(.5, 1.5, length.out = n)
  wt[seq(8, n, by = 12)] <- 0
  run <- function(m, obs = y) {
    sparse_deconv_cpp(X@p, X@i, X@x, matrix(as.double(obs), n, m),
      matrix(.01, n, m), rep(wt, m), 1L, rep(1, m), rep(1, m),
      c(0, rep(20 * m, ncol(x))), rep(0, ncol(X)), 1L, TRUE, 12L, 1e-6, 1L)
  }
  one <- run(1L)
  pair <- run(2L)
  expect_true(length(one$support) > 0L)
  expect_identical(one$support, pair$support)
  expect_equal(pair$nz_x, rep(one$nz_x, each = 2L), tolerance = 1e-11)
  expect_equal(pair$objective, 2 * one$objective, tolerance = 1e-11)
  expect_length(run(1L, numeric(n))$support, 0L)
})
