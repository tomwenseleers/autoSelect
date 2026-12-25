#' Simulate Sparse Regression & Grouped Best-Subset Benchmarks
#'
#' Fast self-contained data generator for univariate and multichannel GLMs,
#' multinomial, and Cox models with optional AR(1) predictor correlation and
#' predictor groups.
#'
#' @param n Observations.
#' @param p Predictors.
#' @param s Number of active groups.
#' @param m Number of response channels (or classes for multinomial).
#' @param group_size Number of columns per predictor group (default \code{1L}).
#' @param family Family specification (same as \code{\link{gselect}}).
#' @param rho AR(1) predictor correlation in \code{[0, 1)}.
#' @param signal Signal amplitude scale for active coefficients.
#' @param sigma Gaussian error SD.
#' @param seed Random seed.
#' @return A list with \code{X}, \code{y}, \code{beta_true}, \code{group},
#'   \code{active_groups}, and \code{family}.
#' @export
sim_select <- function(n = 200L, p = 100L, s = 5L, m = 1L, group_size = 1L,
                       family = stats::gaussian(), rho = 0.0, signal = 1.0,
                       sigma = 1.0, seed = 1L) {
  set.seed(seed)
  fspec <- .parse_family(family)
  G <- ceiling(p / group_size)
  X <- matrix(stats::rnorm(n * p), n, p)
  if (rho > 0 && p > 1L) {
    sc <- sqrt(1 - rho^2)
    for (j in 2L:p) X[, j] <- rho * X[, j - 1L] + sc * X[, j]
  }
  colnames(X) <- paste0("x", seq_len(p))
  if (group_size == 1L) {
    group <- colnames(X)
    active_g <- sort(sample.int(p, min(s, p)))
    active_labels <- colnames(X)[active_g]
    active_cols <- active_g
  } else {
    group <- paste0("g", rep(seq_len(G), each = group_size)[seq_len(p)])
    active_g <- sort(sample.int(G, min(s, G)))
    active_labels <- paste0("g", active_g)
    active_cols <- which(group %in% active_labels)
  }
  m_out <- if (fspec$id == 7L) 1L else m
  B <- matrix(0, p, m_out, dimnames = list(colnames(X), paste0("y", seq_len(m_out))))
  for (j in active_cols) {
    B[j, ] <- sample(c(-1, 1), m_out, replace = TRUE) * stats::runif(m_out, 0.7 * signal, 1.3 * signal)
  }
  if (fspec$id == 6L) {
    # Centre CLR rows
    B <- B - rowMeans(B)
  }
  eta <- X %*% B
  if (fspec$id == 0L) {
    y <- eta + matrix(stats::rnorm(n * m_out, sd = sigma), n, m_out)
  } else if (fspec$id == 1L) {
    y <- matrix(stats::rpois(n * m_out, exp(pmin(6, 0.5 + eta))), n, m_out)
  } else if (fspec$id == 2L) {
    y <- matrix(stats::rbinom(n * m_out, 1L, stats::plogis(eta)), n, m_out)
  } else if (fspec$id == 5L) {
    y <- matrix(stats::rnbinom(n * m_out, mu = exp(pmin(6, 0.5 + eta)), size = fspec$theta), n, m_out)
  } else if (fspec$id == 3L) {
    mu <- exp(pmin(5, 0.5 + eta))
    y <- matrix(stats::rgamma(n * m_out, shape = 5, scale = mu / 5), n, m_out)
  } else if (fspec$id == 6L) {
    P <- fspec$f$linkinv(eta)
    cls <- apply(P, 1L, function(pr) sample.int(m_out, 1L, prob = pr))
    y <- factor(paste0("C", cls), levels = paste0("C", seq_len(m_out)))
  } else if (fspec$id == 7L) {
    h <- exp(as.numeric(eta))
    t_ev <- stats::rexp(n, rate = h)
    t_ce <- stats::rexp(n, rate = 0.25)
    y <- cbind(time = pmin(t_ev, t_ce), status = as.numeric(t_ev <= t_ce))
  } else {
    y <- eta + matrix(stats::rnorm(n * m_out, sd = sigma), n, m_out)
  }
  if (is.matrix(y) && ncol(y) == 1L && fspec$id != 7L) y <- as.numeric(y)
  list(X = X, y = y, beta_true = B, group = group,
       active_groups = active_labels, family = family)
}

#' Simulate Sparse Multichannel Nonnegative Spike-Train Deconvolution (GC/MS)
#'
#' Generates a blurred sparse multichannel spike train with a known Gaussian
#' point spread function (PSF) directly as a sparse \code{dgCMatrix} design
#' without dense \eqn{n \times p} intermediates.
#'
#' @param n Number of time/retention scans.
#' @param p Number of candidate peak positions.
#' @param k Number of true peaks.
#' @param m Number of spectral channels (e.g., 550 mass channels).
#' @param psf_sd Gaussian PSF standard deviation in scans (default \code{2.5}).
#' @param mean_height Median total peak intensity across channels.
#' @param channel_sparsity Fraction of zero channels per peak spectrum.
#' @param baseline Constant baseline count per scan-channel.
#' @param seed Random seed.
#' @return A list with sparse \code{X}, dense \code{Y} (\code{n x m}),
#'   sparse \code{beta_true}, and \code{active} peak indices.
#' @export
sim_deconv <- function(n = 2000L, p = n, k = 100L, m = 20L, psf_sd = 2.5,
                       mean_height = 5000, channel_sparsity = 0.7,
                       baseline = 0.0, seed = 1L) {
  set.seed(seed)
  half_w <- ceiling(4.5 * psf_sd)
  u_grid <- seq(1, n, length.out = p)
  # Build banded sparse PSF matrix directly via triplets
  rows_list <- vector("list", p)
  cols_list <- vector("list", p)
  vals_list <- vector("list", p)
  for (j in seq_len(p)) {
    uj <- u_grid[j]
    lo <- max(1L, floor(uj - half_w))
    hi <- min(n, ceiling(uj + half_w))
    idx <- lo:hi
    v <- exp(-0.5 * ((idx - uj) / psf_sd)^2)
    keep <- v > 1e-4
    rows_list[[j]] <- idx[keep]
    cols_list[[j]] <- rep.int(j, sum(keep))
    vals_list[[j]] <- v[keep]
  }
  X <- Matrix::sparseMatrix(
    i = unlist(rows_list), j = unlist(cols_list), x = unlist(vals_list),
    dims = c(n, p), dimnames = list(NULL, paste0("peak", seq_len(p)))
  )
  active <- sort(sample.int(p, min(k, p)))
  heights <- exp(stats::rnorm(length(active), log(mean_height), 0.7))
  # Build sparse nonnegative mass spectra
  S_mat <- matrix(0, length(active), m)
  for (a in seq_along(active)) {
    nz <- which(stats::runif(m) > channel_sparsity)
    if (!length(nz)) nz <- sample.int(m, 1L)
    w <- stats::rexp(length(nz))
    S_mat[a, nz] <- heights[a] * (w / sum(w))
  }
  nz_s <- which(S_mat > 0, arr.ind = TRUE)
  B_true <- Matrix::sparseMatrix(
    i = active[nz_s[, 1L]], j = nz_s[, 2L], x = S_mat[nz_s],
    dims = c(p, m), dimnames = list(colnames(X), paste0("mz", seq_len(m)))
  )
  mu <- baseline + as.matrix(X %*% B_true)
  Y <- matrix(stats::rpois(n * m, as.numeric(mu)), n, m,
              dimnames = list(NULL, paste0("mz", seq_len(m))))
  list(X = X, Y = Y, mu_true = mu, beta_true = B_true, active = active)
}
