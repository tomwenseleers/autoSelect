#' Build Phylogenetic Covariance Matrix from a Tree
#'
#' Converts an \code{ape::phylo} object into a positive-definite phylogenetic
#' variance-covariance matrix under Brownian motion, Pagel's \eqn{\lambda},
#' Grafen's branch-length scaling, or Ornstein--Uhlenbeck (\code{"ou"}) decay.
#'
#' @param tree An \code{ape::phylo} phylogenetic tree.
#' @param model One of \code{"lambda"} (Pagel's \eqn{\lambda}, default),
#'   \code{"brownian"}, or \code{"ou"}.
#' @param param Model parameter: Pagel's \eqn{\lambda \in [0, 1]} for
#'   \code{"lambda"} (default \code{1}, pure Brownian motion), or selection
#'   strength \eqn{\alpha \ge 0} for \code{"ou"}.
#' @param corr Logical; rescale to a unit-diagonal correlation matrix
#'   (default \code{TRUE}).
#' @return A symmetric positive-definite numeric matrix with tip-label row and
#'   column names.
#' @export
phylo_cov <- function(tree, model = c("lambda", "brownian", "ou"),
                      param = 1.0, corr = TRUE) {
  model <- match.arg(model)
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("Package 'ape' is required to compute phylogenetic covariance matrices.")
  }
  if (!inherits(tree, "phylo")) stop("tree must be an 'ape::phylo' object.")
  V <- ape::vcv(tree, corr = corr)
  if (model == "lambda") {
    lam <- max(0.0, min(1.0, as.numeric(param)))
    d <- diag(V)
    V <- V * lam
    diag(V) <- d
  } else if (model == "ou") {
    a <- max(0.0, as.numeric(param))
    if (a > 0) {
      # Distance matrix d_ij = V_ii + V_jj - 2 V_ij
      d <- diag(V)
      D <- outer(d, d, "+") - 2.0 * V
      V <- exp(-a * pmax(0, D))
      if (!corr) V <- V * sqrt(outer(d, d))
    }
  }
  # Ensure strict positive definiteness against ultrametric ties
  n <- nrow(V)
  ev_min <- tryCatch(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values),
                     error = function(e) 0)
  if (!is.finite(ev_min) || ev_min < 1e-8) {
    diag(V) <- diag(V) + (1e-6 - min(0, ev_min))
  }
  V
}

# Profile Pagel's lambda in [0, 1] by exact Gaussian REML on a baseline design X0 (intercept + always)
.profile_phylo_lambda <- function(tree, X0, Y, corr = TRUE) {
  V_bm <- phylo_cov(tree, model = "brownian", corr = corr)
  n <- nrow(V_bm)
  d_bm <- diag(V_bm)
  Y <- as.matrix(Y)
  if (ncol(X0) == 0L) X0 <- matrix(1, n, 1L)
  p0 <- ncol(X0)
  reml_obj <- function(lam) {
    V <- V_bm * lam
    diag(V) <- d_bm
    L <- tryCatch(t(chol(V)), error = function(e) NULL)
    if (is.null(L)) return(1e30)
    logdetV <- 2.0 * sum(log(diag(L)))
    Xw <- forwardsolve(L, X0)
    Yw <- forwardsolve(L, Y)
    qrX <- qr(Xw)
    if (qrX$rank < p0) return(1e30)
    R <- qr.resid(qrX, Yw)
    rss <- colSums(R^2)
    if (any(rss <= 1e-16)) return(1e30)
    XtX <- crossprod(Xw)
    logdetXtX <- as.numeric(determinant(XtX, logarithm = TRUE)$modulus)
    df <- max(1, n - p0)
    0.5 * (ncol(Y) * (logdetV + logdetXtX) + df * sum(log(rss / df)))
  }
  opt <- stats::optimize(reml_obj, interval = c(0, 1), tol = 1e-4)
  lam <- opt$minimum
  V <- phylo_cov(tree, model = "lambda", param = lam, corr = corr)
  list(lambda = lam, cov = V)
}

# Compute Cholesky whitening operator L^{-1} for GLS (cov = L L', or prec = U' U)
.build_whitener <- function(n, cov = NULL, prec = NULL, phylo = NULL,
                            phylo_model = "lambda", phylo_param = NULL,
                            X0 = NULL, Y = NULL) {
  if (!is.null(phylo)) {
    if (identical(phylo_model, "lambda") && is.null(phylo_param)) {
      prof <- .profile_phylo_lambda(phylo, X0, Y)
      cov <- prof$cov
      est_lambda <- prof$lambda
    } else {
      cov <- phylo_cov(phylo, model = phylo_model,
                       param = if (is.null(phylo_param)) 1.0 else phylo_param)
      est_lambda <- if (identical(phylo_model, "lambda")) {
        if (is.null(phylo_param)) 1.0 else phylo_param
      } else NA_real_
    }
  } else {
    est_lambda <- NA_real_
  }
  if (!is.null(cov)) {
    cov <- as.matrix(cov)
    stopifnot(nrow(cov) == n, ncol(cov) == n)
    L <- t(chol(cov)) # lower triangular: cov = L %*% t(L)
    apply_fn <- function(M) {
      if (is.null(M)) return(NULL)
      if (inherits(M, "sparseMatrix")) {
        forwardsolve(L, as.matrix(M))
      } else {
        forwardsolve(L, M)
      }
    }
    return(list(active = TRUE, L = L, cov = cov, phylo_lambda = est_lambda,
                apply = apply_fn))
  }
  if (!is.null(prec)) {
    prec <- as.matrix(prec)
    stopifnot(nrow(prec) == n, ncol(prec) == n)
    U <- chol(prec) # upper triangular: prec = t(U) %*% U -> whiten by U %*% M
    apply_fn <- function(M) {
      if (is.null(M)) return(NULL)
      U %*% as.matrix(M)
    }
    return(list(active = TRUE, U = U, prec = prec, phylo_lambda = est_lambda,
                apply = apply_fn))
  }
  list(active = FALSE, phylo_lambda = NA_real_, apply = function(M) M)
}

# Estimate GEE working correlation parameter rho (exchangeable or AR(1)) via
# method-of-moments on standardised Pearson residuals of a working-independence pilot.
.estimate_gee_rho <- function(X, Y, O, wt, fspec, cl_id, corr_type) {
  if (corr_type == 0L) return(0.0)
  n <- nrow(X)
  cl_sizes <- tabulate(cl_id)
  M <- max(cl_sizes)
  if (M < 2L) return(0.0)
  # Use baseline or low-rank ridge pilot if p >= 0.8*n
  Xd <- if (inherits(X, "sparseMatrix")) as.matrix(X) else X
  use_full <- ncol(Xd) < 0.8 * n && ncol(Xd) <= 250L
  top <- 0.0; bot <- 0.0
  q <- ncol(Y)
  for (c in seq_len(q)) {
    wc <- wt[, min(c, ncol(wt))]
    if (use_full && fspec$id <= 5L) {
      fit0 <- suppressWarnings(tryCatch(
        stats::glm.fit(Xd, Y[, c], weights = wc, offset = O[, c],
                       family = fspec$f, intercept = FALSE),
        error = function(e) NULL
      ))
      mu <- if (!is.null(fit0) && fit0$converged) fit0$fitted.values else rep(mean(Y[, c]), n)
    } else {
      mu <- rep(max(1e-6, stats::weighted.mean(Y[, c], wc)), n)
    }
    vm <- pmax(1e-12, fspec$f$variance(mu))
    e <- (Y[, c] - mu) * sqrt(wc / vm)
    s <- sqrt(mean(e^2))
    if (!is.finite(s) || s <= 1e-12) next
    e <- e / s
    if (corr_type == 1L) {
      s_cl <- as.numeric(rowsum(e, cl_id, reorder = FALSE))
      top <- top + sum(s_cl^2) - sum(e^2)
      bot <- bot + sum((cl_sizes[cl_id] - 1) * e^2)
    } else if (corr_type == 2L) {
      idx <- which(diff(cl_id) == 0L)
      if (length(idx) > 0L) {
        top <- top + 2.0 * sum(e[idx] * e[idx + 1L])
        bot <- bot + sum(e[idx]^2 + e[idx + 1L]^2)
      }
    }
  }
  if (bot <= 1e-12) return(0.0)
  rho <- top / bot
  lower <- if (corr_type == 1L) -1.0 / (M - 1.0) + 1e-4 else -0.98
  max(lower, min(0.98, rho))
}

# Estimate GEE cluster sandwich variance inflation factor per group via
# working-independence pilot score covariance (Satterthwaite trace ratio).
# Uses full-model pilot residuals when p < 0.7 * n so unmodelled strong signals
# do not inflate empirical cluster variance!
.estimate_cluster_inflation <- function(X, Y, O, wt, fspec, cl_id, group_id, G, phi) {
  n <- nrow(X)
  K <- max(cl_id)
  if (K <= 3L || G == 0L) return(rep(1.0, G))
  q <- ncol(Y)
  m_w <- ncol(wt)
  Xd <- if (inherits(X, "sparseMatrix")) NULL else X
  use_full <- !is.null(Xd) && ncol(Xd) < 0.7 * n && ncol(Xd) <= 200L && fspec$id <= 5L
  R_mat <- matrix(0, n, q)
  W_mat <- matrix(0, n, q)
  for (c in seq_len(q)) {
    wc <- wt[, min(c, m_w)]
    if (use_full) {
      fit0 <- suppressWarnings(tryCatch(
        stats::glm.fit(Xd, Y[, c], weights = wc, offset = O[, c],
                       family = fspec$f, intercept = FALSE),
        error = function(e) NULL
      ))
      if (!is.null(fit0) && fit0$converged) {
        mu <- fit0$fitted.values
        ec <- fit0$linear.predictors
      } else {
        m0 <- max(1e-6, stats::weighted.mean(Y[, c], wc))
        if (fspec$id == 2L) m0 <- max(0.02, min(0.98, m0))
        mu <- rep(m0, n); ec <- fspec$f$linkfun(mu)
      }
    } else {
      m0 <- max(1e-6, stats::weighted.mean(Y[, c], wc))
      if (fspec$id == 2L) m0 <- max(0.02, min(0.98, m0))
      mu <- rep(m0, n); ec <- fspec$f$linkfun(mu)
    }
    vm <- pmax(1e-12, fspec$f$variance(mu))
    dm <- fspec$f$mu.eta(ec)
    R_mat[, c] <- wc * (Y[, c] - mu) * dm / (phi[c] * vm)
    W_mat[, c] <- wc * (dm * dm) / (phi[c] * vm)
  }
  infl <- rep(1.0, G)
  for (g in seq_len(G)) {
    cols <- which(group_id == g)
    if (!length(cols)) next
    Xg <- if (is.null(Xd)) as.matrix(X[, cols, drop = FALSE]) else Xd[, cols, drop = FALSE]
    num <- 0.0; den <- 0.0
    for (c in seq_len(q)) {
      U_i <- Xg * R_mat[, c]
      U_cl <- rowsum(U_i, cl_id, reorder = FALSE)
      emp <- sum(U_cl^2) * (K / max(1, K - 1)) * (n / max(1, n - if (use_full) ncol(Xd) else 1))
      mod <- sum((Xg^2) * W_mat[, c])
      num <- num + emp
      den <- den + mod
    }
    if (den > 1e-12) infl[g] <- max(1.0, num / den)
  }
  infl
}
