# Internal multiplicity adjuster supporting both p-values and universal e-values
.adjust_decisions <- function(labels, p_val, method, target, control, alpha,
                              log_e = NULL, weights = NULL) {
  control <- match.arg(control, c("FWER", "FDR"))
  m <- length(labels)
  if (m == 0L) {
    out <- data.frame(group = character(0), stat = numeric(0),
                      p_value = numeric(0), adjusted = numeric(0),
                      confirmed = logical(0), method = character(0),
                      target = character(0), control = character(0),
                      stringsAsFactors = FALSE)
    if (!is.null(log_e)) out$log_e <- numeric(0)
    return(out)
  }
  w <- if (is.null(weights)) rep(1 / m, m) else as.numeric(weights) / sum(weights)
  if (!is.null(log_e)) {
    # Exact universal e-value multiplicity:
    # FWER: weighted Bonferroni (w_j * E_j >= 1/alpha -> adj_p = min(1, 1 / (w_j * E_j)))
    # FDR : weighted e-BH (Wang & Ramdas 2022)
    ord <- order(log_e + log(pmax(1e-300, w)), decreasing = TRUE)
    if (control == "FWER") {
      adj <- exp(pmin(0, -log_e - log(pmax(1e-300, w))))
      adj_name <- "weighted e-Bonferroni"
    } else {
      # Weighted e-BH: threshold e_{(k)} >= m / (k * alpha) -> adj_{(k)} = min_{r>=k} m / (r * e_{(r)})
      # Using weighted e-values e_w = m * w * E
      le_w <- log(m) + log(pmax(1e-300, w)) + log_e
      ord <- order(le_w, decreasing = TRUE)
      raw_adj <- log(m) - log(seq_len(m)) - le_w[ord]
      adj <- numeric(m)
      adj[ord] <- exp(pmin(0, rev(cummin(rev(raw_adj)))))
      adj_name <- "weighted e-BH"
    }
    p_val <- exp(pmin(0, -log_e))
  } else {
    adj_name <- if (control == "FWER") "Holm" else "Benjamini-Yekutieli"
    adj <- stats::p.adjust(p_val, method = if (control == "FWER") "holm" else "BY")
  }
  out <- data.frame(
    group = as.character(labels),
    p_value = as.numeric(p_val),
    adjusted = as.numeric(adj),
    confirmed = as.logical(adj <= alpha),
    method = rep(method, m),
    target = rep(target, m),
    control = rep(paste0(control, " (", adj_name, ")"), m),
    stringsAsFactors = FALSE
  )
  if (!is.null(log_e)) out$log_e <- as.numeric(log_e)
  out
}

#' Split-Sample Universal Inference for Selected Groups
#'
#' Computes exact finite-sample likelihood-ratio e-values on an independent
#' validation sample \code{(X_val, y_val)} for every group selected in
#' \code{fit}, controlling exact finite-sample FWER (weighted Bonferroni) or
#' FDR (weighted e-BH; Wang & Ramdas 2022) under arbitrary inter-test dependence
#' and without regularity or post-selection conditioning assumptions.
#'
#' @param fit A fitted \code{"autoSelect"} object trained on independent data.
#' @param X_val Validation design matrix matching \code{fit}'s predictor columns.
#' @param y_val Validation response matching \code{fit}'s outcome format.
#' @param offset_val Optional validation offset.
#' @param weights_val Optional validation observation weights.
#' @param null Composite null hypothesis for each tested group \eqn{g}:
#'   \code{"fixed"} (frozen deleted predictive density \eqn{p_{-g}}),
#'   \code{"scale"} (profiled unknown Gaussian variance under deletion), or
#'   \code{"subspace"} (profiled refit of surviving active groups + mandatory
#'   terms on validation data, yielding exact universal e-values under
#'   \eqn{\beta_g = 0} with free amplitudes on surviving groups).
#' @param control Error rate to control: \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param weights Optional positive prior test weights (normalised to sum to 1).
#' @return A data frame of tested groups with \code{gain} (signed validation
#'   deviance improvement), \code{log_e}, \code{p_value}, \code{adjusted}, and
#'   \code{confirmed}.
#' @export
validate_groups <- function(fit, X_val, y_val, offset_val = NULL,
                            weights_val = NULL,
                            null = c("subspace", "fixed", "scale"),
                            control = c("FWER", "FDR"), alpha = 0.05,
                            weights = NULL) {
  stopifnot(inherits(fit, "autoSelect"))
  null <- match.arg(null)
  control <- match.arg(control)
  supp <- fit$support
  if (!length(supp)) {
    return(.adjust_decisions(character(0), numeric(0), "universal-LRT", null, control, alpha, numeric(0)))
  }

  is_sp <- inherits(X_val, "sparseMatrix")
  if (!is_sp && !is.matrix(X_val)) X_val <- as.matrix(X_val)
  n <- nrow(X_val)
  m <- fit$m
  fspec <- fit$fspec
  Xw <- if (fit$intercept) {
    if (is_sp) cbind(Matrix::Matrix(1.0, n, 1L, sparse = TRUE), X_val) else cbind(1.0, X_val)
  } else X_val
  if (is_sp && !inherits(Xw, "dgCMatrix")) Xw <- methods::as(Xw, "dgCMatrix")

  if (fspec$id == 7L) {
    Yv <- if (inherits(y_val, "Surv")) as.matrix(y_val)[, 1:2, drop = FALSE] else as.matrix(y_val)
  } else if (fspec$id == 6L && (is.factor(y_val) || is.character(y_val))) {
    yf <- factor(y_val, levels = colnames(fit$coefficients))
    Yv <- matrix(0, n, m)
    Yv[cbind(seq_len(n), as.integer(yf))] <- 1.0
  } else {
    Yv <- if (is.matrix(y_val)) y_val else matrix(as.numeric(y_val), n, 1L)
  }
  Ov <- if (is.null(offset_val)) matrix(0, n, m) else if (is.matrix(offset_val)) offset_val else matrix(rep_len(as.numeric(offset_val), n), n, m)
  if (fspec$id == 1L && fspec$link_id == 0L && is.null(offset_val)) Ov <- matrix(1e-8, n, m)
  wv <- if (is.null(weights_val)) matrix(1, n, 1L) else if (is.matrix(weights_val)) weights_val else matrix(rep_len(as.numeric(weights_val), n), n, 1L)

  # Evaluate frozen full-model scaled deviance on validation set
  eval_dev_mat <- function(eta_mat, phi_vec) {
    if (fspec$id == 7L) {
      ord <- order(Yv[, 1L], decreasing = TRUE)
      e <- pmax(-25, pmin(25, eta_mat[ord, 1L]))
      ex <- wv[ord, 1L] * exp(e - max(e))
      S0 <- cumsum(ex)
      rle_t <- rle(Yv[ord, 1L]); ends <- cumsum(rle_t$lengths)
      S0 <- rep(S0[ends], rle_t$lengths)
      ev <- Yv[ord, 2L] > 0.5
      return(-2.0 * sum(wv[ord, 1L][ev] * (e[ev] - max(e) - log(pmax(1e-30, S0[ev])))))
    }
    if (fspec$id == 6L) {
      mx <- apply(eta_mat, 1L, max)
      E <- exp(eta_mat - mx); P <- E / rowSums(E)
      return(-2.0 * sum(wv[, 1L] * ifelse(Yv > 0, Yv * log(pmax(1e-15, P)), 0)))
    }
    tot <- 0.0
    for (c in seq_len(m)) {
      wc <- wv[, min(c, ncol(wv))]
      ec <- as.numeric(eta_mat[, c])
      if (fspec$link_id == 0L && fspec$id %in% c(1L, 3L, 4L, 5L)) ec <- pmax(1e-10, ec)
      mu <- fspec$f$linkinv(ec)
      if (fspec$id == 2L) mu <- pmax(1e-12, pmin(1 - 1e-12, mu))
      if (fspec$id %in% c(1L, 3L, 4L, 5L)) mu <- pmax(1e-12, mu)
      dc <- if (fspec$id == 5L) {
        th <- fit$theta[c]
        2.0 * sum(wc * (ifelse(Yv[, c] > 0, Yv[, c] * log(Yv[, c] / mu), 0) -
                        (Yv[, c] + th) * log((Yv[, c] + th) / (mu + th))))
      } else {
        sum(fspec$f$dev.resids(Yv[, c], mu, wc))
      }
      tot <- tot + dc / phi_vec[c]
    }
    tot
  }

  B_hat <- fit$coefficients
  eta_full <- Ov + as.matrix(Xw %*% B_hat)
  phi_tr <- fit$dispersion
  dev_full <- eval_dev_mat(eta_full, phi_tr)

  K_test <- length(supp)
  log_e <- numeric(K_test)
  gain <- numeric(K_test)
  gid <- fit$group_id

  for (idx in seq_len(K_test)) {
    g <- supp[idx]
    if (null == "fixed" || null == "scale") {
      g_cols <- which(gid == g)
      if (null == "fixed" && is_sp && fspec$id <= 5L) {
        # O(nnz) fast sparse deletion: only rows touched by group g change!
        Xg <- Xw[, g_cols, drop = FALSE]
        Bg <- as.matrix(B_hat[g_cols, , drop = FALSE])
        nz_rows <- sort(unique(Xg@i + 1L))
        if (!length(nz_rows)) {
          gain[idx] <- 0.0; log_e[idx] <- 0.0; next
        }
        delta_eta <- as.matrix(Xg[nz_rows, , drop = FALSE] %*% Bg)
        ef_sub <- eta_full[nz_rows, , drop = FALSE]
        ed_sub <- ef_sub - delta_eta
        if (fspec$link_id == 0L && fspec$id %in% c(1L, 3L, 4L, 5L)) {
          ef_sub <- pmax(1e-10, ef_sub); ed_sub <- pmax(1e-10, ed_sub)
        }
        mf_sub <- matrix(fspec$f$linkinv(as.numeric(ef_sub)), length(nz_rows), m)
        md_sub <- matrix(fspec$f$linkinv(as.numeric(ed_sub)), length(nz_rows), m)
        Yv_sub <- Yv[nz_rows, , drop = FALSE]
        wv_sub <- wv[nz_rows, , drop = FALSE]
        d_diff <- 0.0
        if (fspec$id == 1L) {
          # Vectorised Poisson deviance difference across all m channels simultaneously!
          mf_sub <- pmax(1e-12, mf_sub); md_sub <- pmax(1e-12, md_sub)
          w_mat <- if (ncol(wv_sub) == 1L) as.numeric(wv_sub[, 1L]) else wv_sub
          dd_mat <- 2.0 * w_mat * (ifelse(Yv_sub > 0, Yv_sub * log(mf_sub / md_sub), 0.0) - (mf_sub - md_sub))
          d_diff <- sum(colSums(dd_mat) / phi_tr)
        } else {
          for (c in seq_len(m)) {
            wc <- wv_sub[, min(c, ncol(wv_sub))]
            d_f <- sum(fspec$f$dev.resids(Yv_sub[, c], pmax(1e-12, mf_sub[, c]), wc))
            d_d <- sum(fspec$f$dev.resids(Yv_sub[, c], pmax(1e-12, md_sub[, c]), wc))
            d_diff <- d_diff + (d_d - d_f) / phi_tr[c]
          }
        }
        gain[idx] <- d_diff
        log_e[idx] <- 0.5 * d_diff
        next
      }
      B_del <- B_hat
      B_del[g_cols, ] <- 0.0
      eta_del <- Ov + as.matrix(Xw %*% B_del)
      if (null == "scale" && fspec$id == 0L && fspec$link_id == 0L) {
        le_g <- 0.0
        gn_g <- 0.0
        for (c in seq_len(m)) {
          wc <- wv[, min(c, ncol(wv))]
          r_f <- sum(wc * (Yv[, c] - eta_full[, c])^2)
          r_d <- sum(wc * (Yv[, c] - eta_del[, c])^2)
          gn_g <- gn_g + (r_d - r_f) / phi_tr[c]
          le_g <- le_g + 0.5 * n * (1.0 + log(max(1e-15, r_d) / (n * phi_tr[c]))) - 0.5 * r_f / phi_tr[c]
        }
        log_e[idx] <- le_g
        gain[idx] <- gn_g
      } else {
        dev_del <- eval_dev_mat(eta_del, phi_tr)
        gain[idx] <- dev_del - dev_full
        log_e[idx] <- 0.5 * (dev_del - dev_full)
      }
    } else {
      # null == "subspace": exact profile ML over all surviving active groups + always on validation data!
      surv_cols <- which(gid == 0L | (gid %in% setdiff(supp, g)))
      Xs <- if (length(surv_cols) > 0L) as.matrix(Xw[, surv_cols, drop = FALSE]) else matrix(0, n, 0L)
      if (fspec$id == 0L && fspec$link_id == 0L) {
        # Exact Gaussian orthogonal projection (with unknown-scale profile when dispersion was estimated)
        le_g <- 0.0; gn_g <- 0.0
        for (c in seq_len(m)) {
          wc <- wv[, min(c, ncol(wv))]
          sw <- sqrt(wc)
          r_f <- sum(wc * (Yv[, c] - eta_full[, c])^2)
          if (ncol(Xs) > 0L) {
            qrS <- qr(Xs * sw)
            r_d <- sum(qr.resid(qrS, (Yv[, c] - Ov[, c]) * sw)^2)
          } else {
            r_d <- sum(wc * (Yv[, c] - Ov[, c])^2)
          }
          gn_g <- gn_g + (r_d - r_f) / phi_tr[c]
          if (!is.null(fit$data) && isFALSE(fit$data$known_phi)) {
            le_g <- le_g + 0.5 * n * (1.0 + log(max(1e-15, r_d) / (n * phi_tr[c]))) - 0.5 * r_f / phi_tr[c]
          } else {
            le_g <- le_g + 0.5 * (r_d - r_f) / phi_tr[c]
          }
        }
        log_e[idx] <- le_g
        gain[idx] <- gn_g
      } else {
        # Exact refit of surviving support on validation data using compiled active_splicing_cpp (fixed_support=TRUE)
        g_loc <- integer(ncol(Xs))
        ref_v <- active_splicing_cpp(
          X_dense_or_null = Xs, sp_p = integer(0), sp_i = integer(0), sp_x = numeric(0),
          n = n, p = ncol(Xs),
          Y = if (fspec$id == 7L) Yv[order(Yv[, 1L], decreasing = TRUE), , drop = FALSE] else Yv,
          O = if (fspec$id == 7L) Ov[order(Yv[, 1L], decreasing = TRUE), , drop = FALSE] else Ov,
          wt = if (fspec$id == 7L) wv[order(Yv[, 1L], decreasing = TRUE), , drop = FALSE] else wv,
          group_id = g_loc, G = 0L, fid = fspec$id, lid = fspec$link_id,
          phi = phi_tr, theta = if (is.null(fit$theta)) rep(1, m) else fit$theta,
          nonnegative = FALSE, corr_type = 0L, rho = 0.0, cl_sizes = rep(1L, n),
          unit_price = numeric(0), size_cost = 0.0, max_groups = 0L,
          start_support = integer(0), fixed_support = TRUE, exact_enum = FALSE,
          screen_width = 1L, pair_swaps = FALSE, max_moves = 1L, max_irls = 25L,
          tol = 1e-8, ncores = 1L
        )
        dev_del <- ref_v$deviance
        gain[idx] <- dev_del - dev_full
        log_e[idx] <- 0.5 * (dev_del - dev_full)
      }
    }
  }

  out <- .adjust_decisions(fit$selected, exp(pmin(0, -log_e)),
                           "split-universal-LRT", null, control, alpha,
                           log_e = log_e, weights = weights)
  out$gain <- gain
  out[, c("group", "gain", "log_e", "p_value", "adjusted", "confirmed", "method", "target", "control")]
}

# Quadratic ray intersection helper for exact conditional selective inference:
# Intersect union of intervals R with { t >= 0 : a t^2 + b t + c >= 0 }
.trim_ray <- function(R, a, b, c) {
  if (!nrow(R)) return(R)
  clip_int <- function(mat, lo, hi) {
    res <- cbind(pmax(mat[, 1L], lo), pmin(mat[, 2L], hi))
    res[res[, 2L] > res[, 1L] + 1e-12, , drop = FALSE]
  }
  eps <- 1e-11
  if (abs(a) < eps) {
    if (abs(b) < eps) return(if (c >= -1e-8) R else R[0, , drop = FALSE])
    return(if (b > 0) clip_int(R, max(0, -c / b), Inf) else clip_int(R, 0, max(0, -c / b)))
  }
  disc <- b * b - 4 * a * c
  if (disc <= 0) return(if (a > 0) R else R[0, , drop = FALSE])
  s <- sqrt(disc)
  roots <- sort(c((-b - s) / (2 * a), (-b + s) / (2 * a)))
  if (a < 0) {
    return(clip_int(R, max(0, roots[1L]), max(0, roots[2L])))
  }
  rbind(clip_int(R, 0, max(0, roots[1L])), clip_int(R, max(0, roots[2L]), Inf))
}

.ray_logmass <- function(R, df, nu) {
  if (!nrow(R)) return(-Inf)
  log_sf <- if (is.null(nu)) {
    function(x, low) stats::pchisq(x * x, df, lower.tail = low, log.p = TRUE)
  } else {
    function(x, low) stats::pbeta(pmin(1, x * x), df / 2, nu / 2, lower.tail = low, log.p = TRUE)
  }
  a <- log_sf(R[, 1L], FALSE)
  b <- log_sf(R[, 2L], FALSE)
  swap <- a > log(0.5)
  if (any(swap)) {
    a[swap] <- log_sf(R[swap, 2L], TRUE)
    b[swap] <- log_sf(R[swap, 1L], TRUE)
  }
  ok <- is.finite(a)
  if (!any(ok)) return(-Inf)
  vals <- a[ok] + log(-expm1(pmin(0, b[ok] - a[ok])))
  mx <- max(vals)
  mx + log(sum(exp(vals - mx)))
}

#' Exact Conditional Selective Inference for Gaussian and GLS Best Subset Fits
#'
#' Computes exact post-selection conditional \eqn{p}-values for each selected
#' group in an enumerated signed Gaussian or GLS (including Phylogenetic GLS)
#' \code{\link{gselect}} fit by conditioning on the exact quadratic-ray
#' selection event \eqn{\{\widehat S(y) = S_{\mathrm{obs}}\}}.
#'
#' For high-dimensional Gaussian/GLS fits where exhaustive enumeration is
#' infeasible, see \code{\link{select_fission}} (data fission) or
#' \code{\link{validate_groups}} (split-sample universal inference).
#'
#' @param fit A fitted \code{"autoSelect"} object obtained with
#'   \code{exact = TRUE} (or automatically enumerated) and \code{keep_data = TRUE}
#'   on a signed Gaussian or GLS/Phylogenetic GLS model.
#' @param target Testing target: \code{"selected"} (partial effect within the
#'   selected model) or \code{"full"} (partial effect within the full design).
#' @param control Multiplicity control: \code{"FWER"} (Holm) or \code{"FDR"}
#'   (Benjamini--Yekutieli).
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @return A data frame of exact conditional selective \eqn{p}-values,
#'   F/chi-square statistics, adjusted values, and confirmation flags.
#' @export
selective_inference <- function(fit, target = c("selected", "full"),
                                control = c("FWER", "FDR"), alpha = 0.05) {
  stopifnot(inherits(fit, "autoSelect"))
  target <- match.arg(target)
  control <- match.arg(control)
  if (fit$fspec$id != 0L || fit$fspec$link_id != 0L || fit$nonnegative || fit$is_gee ||
      fit$status != "enumerated" || is.null(fit$data)) {
    stop("Exact quadratic-ray selective_inference() requires an enumerated signed Gaussian/GLS fit with keep_data = TRUE. For larger p, use select_fission() or validate_groups().")
  }
  supp <- fit$support
  if (!length(supp)) {
    return(.adjust_decisions(character(0), numeric(0), "exact-selective-ray", target, control, alpha))
  }
  d <- fit$data
  X <- as.matrix(d$X_work)
  Y <- as.matrix(d$Y_fit - d$O_fit)
  sw <- sqrt(d$wt[, 1L])
  X <- X * sw; Y <- Y * sw
  n <- nrow(X); p <- ncol(X); m <- ncol(Y)
  unknown <- !isTRUE(d$known_phi)
  nu <- if (unknown) d$nu_df else NULL
  if (unknown && (!is.finite(nu) || nu <= 0)) {
    stop("Unknown-scale selective inference requires full-rank design with positive residual df.")
  }
  # Standardise responses by training dispersion scale
  Ys <- sweep(Y, 2L, sqrt(fit$dispersion), "/")
  gid <- fit$group_id
  G <- fit$G

  # Enumerate all candidate models in the selection event
  models <- list(integer(0))
  for (k in seq_len(min(fit$max_groups, G))) {
    cm <- utils::combn(G, k, simplify = FALSE)
    models <- c(models, cm)
  }
  pen_fn <- function(s) sum(fit$unit_price[s]) + fit$size_cost[length(s) + 1L]
  obs_idx <- which(vapply(models, identical, logical(1), as.integer(supp)))
  if (length(obs_idx) != 1L) stop("Could not locate observed support in enumerated model list.")
  runners <- models[-obs_idx]

  # Precompute projector helpers for any subset s
  proj_mat <- function(s) {
    cols <- which(gid == 0L | gid %in% s)
    if (!length(cols)) return(matrix(0, n, 0L))
    qr.Q(qr(X[, cols, drop = FALSE]))
  }
  Q_obs <- proj_mat(supp)
  Q_runners <- lapply(runners, proj_mat)
  pen_obs <- pen_fn(supp)
  pen_runners <- vapply(runners, pen_fn, 0.0)
  Q_full <- if (unknown) qr.Q(qr(X)) else NULL

  pvals <- numeric(length(supp))
  stats_out <- numeric(length(supp))
  for (j in seq_along(supp)) {
    g <- supp[j]
    active_cols <- if (target == "full") rep(TRUE, p) else (gid == 0L | gid %in% supp)
    test_cols <- (gid == g)
    X0 <- X[, active_cols & !test_cols, drop = FALSE]
    Xg <- X[, test_cols, drop = FALSE]
    Xg_perp <- if (ncol(X0) > 0L) qr.resid(qr(X0), Xg) else Xg
    Qg <- qr.Q(qr(Xg_perp))
    df_g <- ncol(Qg) * m

    # Decompose Ys = y_perp + t_obs * u_dir along the ray of Qg' Ys
    U_obs <- Qg %*% crossprod(Qg, Ys)
    t_obs <- sqrt(sum(U_obs^2))
    if (t_obs <= 1e-12) { pvals[j] <- 1.0; next }
    u_dir <- U_obs / t_obs
    y_perp <- Ys - U_obs

    if (!unknown) {
      # Known dispersion: Y(t) = y_perp + t * u_dir, t >= 0, t ~ chi_{df_g}
      R <- matrix(c(0, Inf), 1L, 2L)
      # Projection norm ||Q_s' (y_perp + t u_dir)||_F^2 = c0 + 2 c1 t + c2 t^2
      a0 <- sum(crossprod(Q_obs, u_dir)^2)
      b0 <- 2.0 * sum(crossprod(Q_obs, u_dir) * crossprod(Q_obs, y_perp))
      c0 <- sum(crossprod(Q_obs, y_perp)^2) - pen_obs
      for (r in seq_along(runners)) {
        Qr <- Q_runners[[r]]
        ar <- sum(crossprod(Qr, u_dir)^2)
        br <- 2.0 * sum(crossprod(Qr, u_dir) * crossprod(Qr, y_perp))
        cr <- sum(crossprod(Qr, y_perp)^2) - pen_runners[r]
        R <- .trim_ray(R, a0 - ar, b0 - br, c0 - cr)
        if (!nrow(R)) break
      }
      R_tail <- .trim_ray(R, 0, 1, -t_obs) # t >= t_obs
      lm_all <- .ray_logmass(R, df_g, NULL)
      lm_tail <- .ray_logmass(R_tail, df_g, NULL)
      pvals[j] <- if (is.finite(lm_all) && is.finite(lm_tail)) min(1.0, exp(min(0, lm_tail - lm_all))) else 1.0
      stats_out[j] <- t_obs^2
    } else {
      # Unknown dispersion (univariate exact Beta ray): condition on R_tot^2 = t_obs^2 + ||e_full||^2
      # Parameter s = t / R_tot in [0, 1], with s^2 ~ Beta(df_g/2, nu/2) under H0!
      e_full <- Ys - Q_full %*% crossprod(Q_full, Ys)
      e_norm <- sqrt(sum(e_full^2))
      R_tot <- sqrt(t_obs^2 + e_norm^2)
      s_obs <- t_obs / R_tot
      e_dir <- e_full / max(1e-15, e_norm)
      # On unit ray, residual variance scales as (1 - s^2) * R_tot^2 / nu;
      # Selection compares ||Q_s' Y(s)||^2 >= ||Q_r' Y(s)||^2 + (pen_s - pen_r) * phi(s)
      # Since Q_s' e_full = 0 for every s (as col(X_s) subset col(X)), ||Q_s' Y(s)||^2 is quadratic in s!
      R <- matrix(c(0, 1), 1L, 2L)
      y_base <- y_perp - e_full # lies in col(X) orthogonal to u_dir
      a0 <- R_tot^2 * sum(crossprod(Q_obs, u_dir)^2)
      b0 <- 2.0 * R_tot * sum(crossprod(Q_obs, u_dir) * crossprod(Q_obs, y_base))
      c0 <- sum(crossprod(Q_obs, y_base)^2)
      scale_fac <- (R_tot^2) / nu
      for (r in seq_along(runners)) {
        Qr <- Q_runners[[r]]
        ar <- R_tot^2 * sum(crossprod(Qr, u_dir)^2)
        br <- 2.0 * R_tot * sum(crossprod(Qr, u_dir) * crossprod(Qr, y_base))
        cr <- sum(crossprod(Qr, y_base)^2)
        dpen <- pen_obs - pen_runners[r]
        # (a0 - ar) s^2 + (b0 - br) s + (c0 - cr) - dpen * scale_fac * (1 - s^2) >= 0
        R <- .trim_ray(R, (a0 - ar) + dpen * scale_fac, b0 - br, (c0 - cr) - dpen * scale_fac)
        if (!nrow(R)) break
      }
      R_tail <- .trim_ray(R, 0, 1, -s_obs)
      lm_all <- .ray_logmass(R, df_g, nu)
      lm_tail <- .ray_logmass(R_tail, df_g, nu)
      pvals[j] <- if (is.finite(lm_all) && is.finite(lm_tail)) min(1.0, exp(min(0, lm_tail - lm_all))) else 1.0
      stats_out[j] <- (t_obs^2 / df_g) / (e_norm^2 / nu)
    }
  }

  out <- .adjust_decisions(fit$selected, pvals,
                           if (unknown) "exact-selective-Beta-ray" else "exact-selective-chi-ray",
                           target, control, alpha)
  out$stat <- stats_out
  out[, c("group", "stat", "p_value", "adjusted", "confirmed", "method", "target", "control")]
}

#' Exact Gaussian/GLS Data-Fission Selective Inference (Arbitrary Dimension p)
#'
#' Performs exact post-selection inference on a single Gaussian or GLS dataset
#' of \emph{any} dimension (including \eqn{p \gg n}) via Gaussian data fission
#' (Leiner et al. 2023; Neufeld et al. 2024): splitting \eqn{Y} into two
#' exactly independent noisy copies \eqn{Y_{\mathrm{tr}} = Y + \gamma Z} and
#' \eqn{Y_{\mathrm{val}} = Y - \gamma^{-1} Z} with \eqn{Z \sim N(0, \phi I)},
#' selecting groups on \eqn{Y_{\mathrm{tr}}}, and running exact universal
#' validation on \eqn{Y_{\mathrm{val}}}.
#'
#' @param X Design matrix (\code{n x p}).
#' @param y Gaussian response vector or matrix.
#' @param dispersion Known noise variance \eqn{\phi} (scalar or length-\code{m}).
#' @param gamma Fission tuning parameter (\code{gamma = 1} splits Fisher
#'   information 50/50 between selection and inference; smaller \code{gamma}
#'   gives higher selection power and larger \code{gamma} gives higher
#'   inference power).
#' @param seed Random seed for reproducible fission noise.
#' @param control Error control: \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param ... Additional arguments passed to \code{\link{gselect}}.
#' @return A list with \code{fit} (selected on \eqn{Y_{\mathrm{tr}}}),
#'   \code{tests} (data frame of exact \eqn{p}-values and universal e-values),
#'   and \code{confirmed} group names.
#' @export
select_fission <- function(X, y, dispersion, gamma = 1.0, seed = 1L,
                           control = c("FWER", "FDR"), alpha = 0.05, ...) {
  control <- match.arg(control)
  Y <- if (is.matrix(y)) y else matrix(as.numeric(y), nrow(X), 1L)
  n <- nrow(Y); m <- ncol(Y)
  phi <- rep_len(as.numeric(dispersion), m)
  stopifnot(all(phi > 0), gamma > 0)
  set.seed(seed)
  Z <- matrix(stats::rnorm(n * m), n, m)
  Z <- sweep(Z, 2L, sqrt(phi), "*")
  Y_tr <- Y + gamma * Z
  Y_val <- Y - (1.0 / gamma) * Z
  phi_tr <- phi * (1.0 + gamma^2)
  phi_val <- phi * (1.0 + 1.0 / gamma^2)
  fit_tr <- gselect(X, Y_tr, family = stats::gaussian(), dispersion = phi_tr, ...)
  # Exact conditional universal / F-style test on independent Y_val (known variance phi_val)
  fit_val_proxy <- fit_tr
  fit_val_proxy$dispersion <- phi_val
  tests <- validate_groups(fit_val_proxy, X, Y_val, null = "subspace",
                           control = control, alpha = alpha)
  list(fit = fit_tr, tests = tests, confirmed = tests$group[tests$confirmed],
       gamma = gamma, control = control, alpha = alpha)
}

#' Exact Poisson Count-Thinning Selective Confirmation
#'
#' Performs exact finite-sample post-selection confirmation on a single
#' Poisson count matrix (such as a \eqn{10{,}000 \times 550} GC/MS chromatogram
#' or single-cell RNA-seq count matrix where splitting rows breaks peak support)
#' via binomial count thinning (Neufeld et al. 2024): drawing
#' \eqn{Y_{\mathrm{tr}} \sim \mathrm{Binomial}(Y, \rho)} and holding out the
#' exactly independent complement \eqn{Y_{\mathrm{val}} = Y - Y_{\mathrm{tr}}}.
#' Passing a vector of \code{train_frac} values pools e-values across multiple
#' independent thinnings with exact finite-sample FWER/FDR control!
#'
#' @param X Design matrix (dense or sparse \code{dgCMatrix}).
#' @param y Nonnegative integer Poisson count vector or matrix.
#' @param train_frac Training count fraction in \code{(0, 1)} (scalar or vector
#'   for multi-thinning e-value pooling).
#' @param offset Optional baseline Poisson mean offset (identity link) or log
#'   exposure offset (log link).
#' @param family Poisson family (default \code{poisson("identity")}).
#' @param seed Random seed.
#' @param control Error control: \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param ... Additional arguments passed to \code{\link{gselect}}.
#' @return A list with \code{fit}, \code{tests}, and \code{confirmed} group names.
#' @export
confirm_thinning <- function(X, y, train_frac = 0.5, offset = NULL,
                             family = stats::poisson("identity"), seed = 1L,
                             control = c("FWER", "FDR"), alpha = 0.05, ...) {
  control <- match.arg(control)
  Y <- if (is.matrix(y)) y else matrix(as.numeric(y), nrow(X), 1L)
  if (any(Y < 0) || any(Y != floor(Y))) stop("Count thinning requires nonnegative integer Poisson counts.")
  n <- nrow(Y); m <- ncol(Y)
  fspec <- .parse_family(family)
  if (fspec$id != 1L) stop("confirm_thinning() requires a Poisson family.")

  if (length(train_frac) > 1L) {
    # Multi-thinning e-value pooling: average (E_{b,g} / |S_b|) across splits b = 1..B
    B <- length(train_frac)
    runs <- lapply(seq_len(B), function(b) {
      confirm_thinning(X, Y, train_frac = train_frac[b], offset = offset,
                       family = family, seed = seed + 1009L * (b - 1L),
                       control = control, alpha = alpha, ...)
    })
    all_g <- unique(unlist(lapply(runs, function(r) r$tests$group)))
    if (!length(all_g)) {
      empty <- .adjust_decisions(character(0), numeric(0), "pooled-thinning-e", "fixed", control, alpha, numeric(0))
      return(list(fits = lapply(runs, `[[`, "fit"), tests = empty, confirmed = character(0)))
    }
    le_pool <- vapply(all_g, function(g) {
      terms <- vapply(runs, function(r) {
        idx <- match(g, r$tests$group)
        if (is.na(idx)) return(-Inf)
        r$tests$log_e[idx] - log(max(1L, nrow(r$tests)))
      }, 0.0)
      mx <- max(terms)
      if (!is.finite(mx)) return(-Inf)
      mx + log(sum(exp(terms - mx))) - log(B)
    }, 0.0)
    # Pooled e-values already incorporate per-split 1/|S_b| weights -> sum E_0 <= 1!
    tests <- .adjust_decisions(all_g, exp(pmin(0, -le_pool)), "pooled-thinning-e",
                               "fixed", control, alpha, log_e = le_pool,
                               weights = rep(1.0, length(all_g)))
    return(list(fits = lapply(runs, `[[`, "fit"), tests = tests,
                confirmed = tests$group[tests$confirmed]))
  }

  stopifnot(train_frac > 0, train_frac < 1)
  set.seed(seed)
  Y_tr <- matrix(stats::rbinom(n * m, as.integer(Y), train_frac), n, m, dimnames = dimnames(Y))
  Y_val <- Y - Y_tr
  ratio <- (1.0 - train_frac) / train_frac

  off_tr <- if (is.null(offset)) NULL else if (fspec$link_id == 0L) offset * train_frac else offset + log(train_frac)
  off_val <- if (is.null(offset)) NULL else if (fspec$link_id == 0L) offset * (1.0 - train_frac) else offset + log(1.0 - train_frac)

  fit_tr <- gselect(X, Y_tr, family = family, offset = off_tr, ...)
  # Rescale frozen training coefficients to validation count scale (exact for Poisson!)
  fit_scaled <- fit_tr
  if (fspec$link_id == 0L) {
    fit_scaled$coefficients <- fit_tr$coefficients * ratio
  } else if (fspec$link_id == 1L) {
    if (is.null(off_val)) off_val <- matrix(log(ratio), n, m)
    else off_val <- off_val + log(ratio)
  }
  tests <- validate_groups(fit_scaled, X, Y_val, offset_val = off_val,
                           null = "fixed", control = control, alpha = alpha)
  tests$method <- "poisson-thinning-LRT"
  list(fit = fit_tr, tests = tests, confirmed = tests$group[tests$confirmed],
       train_frac = train_frac, control = control, alpha = alpha)
}

#' Cluster-Robust Liang--Zeger Sandwich Wald Inference
#'
#' Computes cluster-robust (GEE / Phylogenetic GEE) or HC-robust sandwich
#' covariance matrices, Wald chi-square tests, and confidence intervals on the
#' selected support of a fitted \code{"autoSelect"} model.
#'
#' @param fit A fitted \code{"autoSelect"} object with \code{keep_data = TRUE}.
#' @param control Multiplicity adjustment: \code{"FWER"} (Holm) or \code{"FDR"}
#'   (Benjamini--Yekutieli).
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @return A list with \code{tests} (group-level sandwich Wald table) and
#'   \code{coefficients} (per-coefficient estimate, sandwich SE, and CI).
#' @export
sandwich_inference <- function(fit, control = c("FWER", "FDR"), alpha = 0.05) {
  stopifnot(inherits(fit, "autoSelect"))
  control <- match.arg(control)
  if (is.null(fit$data)) stop("Refit with keep_data = TRUE to run sandwich_inference().")
  supp <- fit$support
  if (!length(supp)) {
    return(list(tests = .adjust_decisions(character(0), numeric(0), "sandwich-Wald", "selected", control, alpha),
                coefficients = data.frame()))
  }
  d <- fit$data
  gid <- fit$group_id
  act_cols <- which(gid == 0L | gid %in% supp)
  Xa <- as.matrix(d$X_work[, act_cols, drop = FALSE])
  n <- nrow(Xa); k <- ncol(Xa); m <- fit$m
  fspec <- fit$fspec
  cl <- d$cl_id
  K <- max(cl)
  Ba <- as.matrix(fit$coefficients[act_cols, , drop = FALSE])
  eta_a <- d$O_fit + Xa %*% Ba

  # Compute bread (X' W X)^{-1} and clustered meat sum_c U_c U_c' per response channel
  p_grp <- rep(1.0, length(supp))
  stat_grp <- numeric(length(supp))
  coef_rows <- list()
  z_cut <- stats::qnorm(1 - alpha / 2)

  for (c in seq_len(m)) {
    wc <- d$wt[, min(c, ncol(d$wt))]
    yc <- d$Y_fit[, c]
    ec <- as.numeric(eta_a[, c])
    mu <- fspec$f$linkinv(ec)
    if (fspec$id == 2L) mu <- pmax(1e-8, pmin(1 - 1e-8, mu))
    if (fspec$id %in% c(1L, 3L, 4L, 5L)) mu <- pmax(1e-8, mu)
    dm <- fspec$f$mu.eta(ec)
    vm <- pmax(1e-12, fspec$f$variance(mu))
    w_irls <- wc * dm^2 / (fit$dispersion[c] * vm)
    r_sc <- wc * (yc - mu) * dm / (fit$dispersion[c] * vm)
    H <- crossprod(Xa, Xa * w_irls) + diag(1e-10, k)
    bread <- chol2inv(chol(H))
    U <- Xa * r_sc
    U_cl <- rowsum(U, cl, reorder = FALSE)
    scale_cl <- (K / max(1, K - 1)) * ((n - 1) / max(1, n - k))
    meat <- crossprod(U_cl) * scale_cl
    V_sw <- bread %*% meat %*% bread
    se <- sqrt(pmax(0, diag(V_sw)))
    coef_rows[[c]] <- data.frame(
      predictor = rownames(Ba),
      outcome = colnames(Ba)[c],
      estimate = Ba[, c],
      std_error = se,
      lower = Ba[, c] - z_cut * se,
      upper = Ba[, c] + z_cut * se,
      stringsAsFactors = FALSE
    )
    for (j in seq_along(supp)) {
      loc <- which(gid[act_cols] == supp[j])
      bj <- Ba[loc, c]
      Vj <- V_sw[loc, loc, drop = FALSE]
      wj <- as.numeric(crossprod(bj, solve(Vj + diag(1e-12, length(loc)), bj)))
      stat_grp[j] <- stat_grp[j] + wj
    }
  }
  df_grp <- fit$group_sizes[supp] * m
  p_grp <- stats::pchisq(stat_grp, df = df_grp, lower.tail = FALSE)
  tests <- .adjust_decisions(fit$selected, p_grp, "sandwich-Wald", "selected", control, alpha)
  tests$stat <- stat_grp
  tests$df <- df_grp
  tests <- tests[, c("group", "stat", "df", "p_value", "adjusted", "confirmed", "method", "target", "control")]
  list(tests = tests, coefficients = do.call(rbind, coef_rows))
}
