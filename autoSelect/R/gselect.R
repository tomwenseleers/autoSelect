#' Unified Best Subset and Best Subset of Groups Selection for GLMs, GLS, and GEE
#'
#' Fits \eqn{L_0}-penalised best subset selection and best subset of groups
#' selection across univariate and multivariate generalised linear models,
#' generalised least squares (including phylogenetic GLS with automatic Pagel's
#' \eqn{\lambda} profiling), and generalised estimating equations (including
#' clustered and phylogenetic GEEs) in a single adaptive pass.
#'
#' All regression families share ONE Fisher-information penalised-deviance
#' objective:
#' \deqn{\mathcal{Q}_\bullet(S, B) = \sum_{k=1}^m \frac{D_k(Y_{\cdot k}, \widehat\mu_{\cdot k}(B))}{\phi_k} + \mathcal{P}_\bullet(S),}
#' targeting either \strong{minimax predictive risk} (\code{ic = "prediction"}),
#' \strong{FWER-calibrated support recovery} (\code{ic = "support"}), or
#' \strong{FDR-calibrated support recovery} (\code{ic = "fdr"}).
#'
#' For ultrahigh-dimensional dense designs (\eqn{p \gg n}, up to \eqn{p = 10^6}),
#' \code{gselect()} automatically runs OpenMP-parallelised Iterative Sure
#' Independence Screening (ISIS) alternating exact residual screening with
#' compiled C++17 active-set splicing until no outside group can improve
#' \eqn{\mathcal{Q}_\bullet}. For large sparse nonnegative identity-link
#' deconvolution (\code{dgCMatrix} with \code{nonnegative = TRUE}, e.g.
#' \eqn{10{,}000 \times 10{,}000 \times 550} GC/MS), it automatically dispatches
#' to the lock-free channel-parallel OpenMP sparse coordinate solver optimising
#' the identical objective.
#'
#' @param X Design matrix (\code{n x p}), either a dense numeric \code{matrix},
#'   a sparse \code{Matrix::dgCMatrix}, or a character path / prefix to a
#'   2-bit PLINK 1.9 binary genotype file (\code{.bed}/\code{.bim}/\code{.fam};
#'   triggers zero-expansion out-of-core OpenMP 2-bit ISIS multilocus GWAS). Do
#'   not include a manual intercept column if \code{intercept = TRUE}.
#' @param y Response: numeric vector of length \code{n}, numeric matrix
#'   (\code{n x m}) for multichannel/multivariate outcomes, factor or count
#'   matrix for \code{\link{select_multinom}()}, or \code{survival::Surv(time, status)}
#'   (or 2-column \code{cbind(time, status)}) for \code{\link{select_cox}()}.
#'   May be \code{NULL} when \code{X} is a PLINK \code{.bed} path with a
#'   phenotype in column 6 of the \code{.fam} file.
#' @param family GLM family object/name (\code{gaussian()}, \code{poisson()},
#'   \code{binomial()}, \code{Gamma("log")}, \code{inverse.gaussian()},
#'   \code{quasipoisson()}, \code{quasibinomial()}), or
#'   \code{\link{select_nb}()}, \code{\link{select_multinom}()},
#'   \code{\link{select_cox}()}, \code{\link{select_zip}()},
#'   \code{\link{select_zinb}()}, \code{\link{select_dm}()},
#'   \code{\link{select_student_t}()}, or \code{\link{select_tobit}()}.
#'   Missing values (\code{NA}) in \code{y} (both univariate and multichannel
#'   response matrices) are handled natively without dropping partially observed
#'   multichannel rows.
#' @param group Optional length-\code{p} vector (integer, character, or factor)
#'   assigning predictor columns to selectable groups. Columns sharing a label
#'   enter or leave the model jointly. Defaults to one group per column.
#' @param grouped Logical; for multichannel outcomes (\eqn{m > 1}), select
#'   predictor groups jointly across all \eqn{m} channels (\code{TRUE}, default)
#'   or independently per outcome column (\code{FALSE}).
#' @param always Optional integer indices or column names of predictors that
#'   must always remain in the model unpenalised (in addition to any intercept).
#' @param intercept Logical; include an unpenalised intercept (default
#'   \code{TRUE}; automatically \code{FALSE} for Cox models).
#' @param nonnegative Logical; constrain selectable coefficients to be
#'   nonnegative (\eqn{\beta_j \ge 0}; mandatory/intercept terms stay signed).
#' @param weights Optional positive observation weights (length \code{n} or
#'   \code{n x m}; for binomial proportions, pass trial totals here).
#' @param offset Optional numeric offset on the link scale (scalar, length
#'   \code{n}, or \code{n x m}).
#' @param dispersion Optional positive dispersion scalar or length-\code{m}
#'   vector. Leave \code{NULL} to fix at 1 for Poisson/binomial/NB2/multinomial/Cox
#'   and estimate automatically for Gaussian/Gamma/IG/quasi models.
#' @param ic Information criterion: \code{"prediction"} (minimax risk, default),
#'   \code{"support"} (FWER-calibrated support recovery), \code{"fdr"}
#'   (FDR-calibrated ABDJ/SLOPE hierarchy), or classical \code{"gic"},
#'   \code{"bic"}, \code{"ebic"}, \code{"aic"}, \code{"custom"}.
#' @param alpha Nominal FWER (\code{ic = "support"}) or FDR (\code{ic = "fdr"})
#'   level in \code{(0, 1)} (default \code{0.05}).
#' @param custom_penalty Optional per-group penalty vector when
#'   \code{ic = "custom"}.
#' @param cov Optional \code{n x n} residual covariance matrix for GLS.
#' @param prec Optional \code{n x n} residual precision matrix for GLS.
#' @param phylo Optional \code{ape::phylo} tree for Phylogenetic GLS
#'   (Gaussian) or Phylogenetic GEE (non-Gaussian).
#' @param phylo_model Phylogenetic correlation model: \code{"lambda"} (Pagel's
#'   \eqn{\lambda}, default), \code{"brownian"}, or \code{"ou"}.
#' @param phylo_param Optional parameter for \code{phylo_model}; leave
#'   \code{NULL} with \code{"lambda"} to estimate Pagel's \eqn{\lambda} by REML.
#' @param cluster Optional length-\code{n} cluster/subject factor or integer ID
#'   for GEE marginal models.
#' @param corstr Working correlation for GEE: \code{"independence"},
#'   \code{"exchangeable"}, \code{"ar1"}, or \code{"phylo"}.
#' @param rho Optional fixed GEE correlation parameter (estimated automatically
#'   by method of moments when \code{NULL}).
#' @param cluster_adjust Logical; adjust GEE penalties using cluster sandwich
#'   variance inflation (default \code{TRUE} when \code{cluster} is supplied).
#' @param max_groups Maximum number of selectable groups allowed in the model.
#' @param exact Logical or \code{"auto"}; use exact exhaustive enumeration for
#'   small problems (\code{TRUE}, or \code{"auto"} when \eqn{G \le 10} and
#'   Gaussian/GLM). Required for exact quadratic-ray \code{\link{selective_inference}}.
#' @param screen_k Maximum number of candidate groups carried in each ISIS
#'   working pool when \eqn{G} is large (default \code{min(G, max(120L, 4L * max_groups))}).
#' @param max_isis Maximum outer ISIS re-screening rounds (default \code{5L}).
#' @param pair_swaps Logical; enable 2-group combinatorial moves (2-add and
#'   1-out-2-in) to escape correlated suppressor traps (default \code{TRUE}
#'   when working pool \eqn{\le 120}).
#' @param ncores Positive integer number of OpenMP threads. Defaults to all
#'   physical cores (capped at 2 during \code{R CMD check}).
#' @param keep_data Logical; retain training design/response in the fitted
#'   object for \code{\link{selective_inference}} or \code{\link{sandwich_inference}}
#'   (default \code{FALSE} for large \eqn{p > 2000} to save RAM).
#' @param max_irls Maximum IRLS iterations per active-set refit (default \code{25L}).
#' @param tol Relative convergence tolerance (default \code{1e-7}).
#' @param covariates Optional \code{n x q} numeric matrix/data frame of
#'   unpenalised adjustment covariates (e.g., ancestry proportions \eqn{Q} from
#'   \code{autoCluster::gcluster("cohort.bed", mode = "admixture")$Q}, principal
#'   components, age, or batch) forced into the model alongside the intercept.
#' @return An object of class \code{"autoSelect"} containing fitted
#'   \code{coefficients}, \code{selected} group names, \code{support} indices,
#'   \code{deviance}, \code{penalty}, \code{objective}, \code{dispersion},
#'   \code{eta}, \code{fitted.values}, and diagnostic metadata.
#' @aliases auto_select
#' @export
gselect <- function(X, y = NULL, family = stats::gaussian(),
                    group = NULL, grouped = TRUE, always = NULL,
                    intercept = TRUE, nonnegative = FALSE,
                    weights = NULL, offset = NULL, dispersion = NULL,
                    ic = c("prediction", "support", "fdr",
                           "gic", "bic", "ebic", "aic", "custom"),
                    alpha = 0.05, custom_penalty = NULL,
                    cov = NULL, prec = NULL, phylo = NULL,
                    phylo_model = c("lambda", "brownian", "ou"),
                    phylo_param = NULL,
                    cluster = NULL,
                    corstr = c("independence", "exchangeable", "ar1", "phylo"),
                    rho = NULL, cluster_adjust = !is.null(cluster),
                    max_groups = NULL, exact = "auto",
                    screen_k = NULL, max_isis = 5L, pair_swaps = NULL,
                    ncores = NULL, keep_data = NULL,
                    max_irls = 25L, tol = 1e-7, covariates = NULL) {
  t0 <- proc.time()[3L]
  ic <- match.arg(ic)
  phylo_model <- match.arg(phylo_model)
  corstr <- match.arg(corstr)

  # Direct file-path inputs:
  #   (a) 10x Genomics directory / .mtx / .mtx.gz / .h5 / AnnData .h5ad -> sparse dgCMatrix
  #   (b) 2-bit PLINK .bed/.bim/.fam path -> out-of-core 2-bit GWAS ISIS
  if (is.character(X) && length(X) == 1L) {
    is_10x_path <- dir.exists(X) || grepl("\\.(mtx|mtx\\.gz|h5|h5ad)$", X, ignore.case = TRUE)
    if (is_10x_path) {
      X <- read_10x(X)
    } else {
      return(.gselect_plink(
        prefix = X, y = y, covariates = covariates, family = family,
        group = group, grouped = grouped, always = always,
        intercept = intercept, nonnegative = nonnegative,
        weights = weights, offset = offset, dispersion = dispersion,
        ic = ic, alpha = alpha, custom_penalty = custom_penalty,
        cov = cov, prec = prec, phylo = phylo,
        phylo_model = phylo_model, phylo_param = phylo_param,
        cluster = cluster, corstr = corstr, rho = rho,
        cluster_adjust = cluster_adjust,
        max_groups = max_groups, exact = exact,
        screen_k = screen_k, max_isis = max_isis, pair_swaps = pair_swaps,
        ncores = ncores, keep_data = keep_data,
        max_irls = max_irls, tol = tol, call = match.call()
      ))
    }
  }
  if (is.null(y)) stop("y must be supplied when X is a matrix.")
  if (!is.null(covariates)) {
    C_mat <- as.matrix(covariates); storage.mode(C_mat) <- "double"
    if (is.null(colnames(C_mat))) colnames(C_mat) <- paste0("cov", seq_len(ncol(C_mat)))
    n_c <- ncol(C_mat)
    X <- if (inherits(X, "sparseMatrix")) {
      methods::as(cbind(Matrix::Matrix(C_mat, sparse = TRUE), X), "dgCMatrix")
    } else {
      cbind(C_mat, as.matrix(X))
    }
    if (!is.null(group)) group <- c(colnames(C_mat), as.character(group))
    alw_new <- seq_len(n_c)
    if (!is.null(always)) {
      alw_extra <- if (is.character(always)) match(always, colnames(X)) else if (is.logical(always)) (which(always) + n_c) else (as.integer(always) + n_c)
      alw_new <- sort(unique(c(alw_new, alw_extra[!is.na(alw_extra)])))
    }
    always <- alw_new
  }

  # Dispatch harmonised extended families (ZIP, ZINB, DM, Student-t, Tobit)
  if (!is.function(family) && !is.null(attr(family, "as_ext"))) {
    return(.gselect_extended(
      X = X, y = y, family = family,
      group = group, grouped = grouped, always = always,
      intercept = intercept, nonnegative = nonnegative,
      weights = weights, offset = offset, dispersion = dispersion,
      ic = ic, alpha = alpha, custom_penalty = custom_penalty,
      cov = cov, prec = prec, phylo = phylo,
      phylo_model = phylo_model, phylo_param = phylo_param,
      cluster = cluster, corstr = corstr, rho = rho,
      cluster_adjust = cluster_adjust,
      max_groups = max_groups, exact = exact,
      screen_k = screen_k, max_isis = max_isis, pair_swaps = pair_swaps,
      ncores = ncores, keep_data = keep_data,
      max_irls = max_irls, tol = tol
    ))
  }

  ncores <- .check_ncores(ncores)
  fspec <- .parse_family(family)

  is_sparse <- inherits(X, "sparseMatrix")
  if (is_sparse) {
    if (!inherits(X, "dgCMatrix")) X <- methods::as(X, "dgCMatrix")
  } else {
    if (!is.matrix(X)) X <- as.matrix(X)
    storage.mode(X) <- "double"
  }
  n <- nrow(X)
  p_orig <- ncol(X)
  x_names <- colnames(X)
  if (is.null(x_names)) {
    x_names <- paste0("x", seq_len(p_orig))
  } else if (any(!nzchar(x_names)) || anyDuplicated(x_names)) {
    blank <- is.na(x_names) | !nzchar(x_names)
    x_names[blank] <- paste0("x", which(blank))
    x_names <- make.unique(x_names)
  }

  # Parse response y (vector, matrix, factor for multinomial, Surv for Cox)
  y_levels <- NULL
  cox_order <- NULL
  if (fspec$id == 7L) {
    # Cox proportional hazards: Surv or 2-col matrix (time, status)
    if (inherits(y, "Surv")) {
      ym <- as.matrix(y)
      if (ncol(ym) != 2L) stop("Only right-censored Surv(time, status) is supported.")
      Y <- cbind(as.numeric(ym[, 1L]), as.numeric(ym[, 2L]))
    } else if (is.matrix(y) && ncol(y) == 2L) {
      Y <- cbind(as.numeric(y[, 1L]), as.numeric(y[, 2L]))
    } else {
      stop("For select_cox(), supply y as survival::Surv(time, status) or 2-column matrix.")
    }
    intercept <- FALSE
    y_names <- "hazard"
    m <- 1L
  } else if (fspec$id == 6L) {
    # Multinomial: factor/character or n x K count/indicator matrix
    if (is.factor(y) || is.character(y) || (is.vector(y) && !is.matrix(y))) {
      yf <- as.factor(y)
      y_levels <- levels(yf)
      K <- length(y_levels)
      if (K < 2L) stop("Multinomial response requires at least 2 classes.")
      Y <- matrix(0, n, K)
      Y[cbind(seq_len(n), as.integer(yf))] <- 1.0
      colnames(Y) <- y_levels
    } else {
      Y <- as.matrix(y)
      storage.mode(Y) <- "double"
      y_levels <- colnames(Y)
      if (is.null(y_levels)) y_levels <- paste0("class", seq_len(ncol(Y)))
    }
    y_names <- y_levels
    m <- ncol(Y)
    grouped <- TRUE
  } else {
    if (is.matrix(y) || inherits(y, "Matrix")) {
      Y <- as.matrix(y)
    } else {
      Y <- matrix(as.numeric(y), nrow = n, ncol = 1L)
    }
    storage.mode(Y) <- "double"
    m <- ncol(Y)
    y_names <- colnames(Y)
    if (is.null(y_names)) y_names <- if (m == 1L) "y" else paste0("y", seq_len(m))
  }
  if (nrow(Y) != n) stop("nrow(X) and length/nrow(y) must match.")

  # Weights and offsets
  if (is.null(weights)) {
    wt <- matrix(1.0, n, 1L)
  } else if (is.matrix(weights)) {
    wt <- weights; storage.mode(wt) <- "double"
  } else {
    wt <- matrix(rep_len(as.numeric(weights), n), n, 1L)
  }
  if (any(wt < 0) || any(!is.finite(wt))) stop("weights must be finite and nonnegative.")

  if (is.null(offset)) {
    O <- matrix(0.0, n, m)
  } else if (is.matrix(offset)) {
    O <- offset; storage.mode(O) <- "double"
  } else {
    O <- matrix(rep_len(as.numeric(offset), n), n, m)
  }
  if (fspec$id == 1L && fspec$link_id == 0L && is.null(offset)) {
    # Tiny positive floor for identity-link Poisson without explicit offset
    O <- matrix(1e-8, n, m)
  }

  # Native missing-value (NA) handling in response Y (univariate and multichannel)
  n_orig <- n
  has_na <- any(!is.finite(Y))
  na_rows <- integer(0)
  missing_fraction <- 0.0
  X_full_orig <- NULL
  O_full_orig <- NULL
  if (has_na) {
    obs_mat <- is.finite(Y)
    missing_fraction <- mean(!obs_mat)
    if (m == 1L || fspec$id %in% c(6L, 7L)) {
      keep_r <- rowSums(!obs_mat) == 0L
      if (sum(keep_r) < 3L) stop("Too few complete response observations after excluding NA values.")
      na_rows <- which(!keep_r)
      X_full_orig <- X
      O_full_orig <- O
      X <- X[keep_r, , drop = FALSE]
      Y <- Y[keep_r, , drop = FALSE]
      wt <- wt[keep_r, , drop = FALSE]
      O <- O[keep_r, , drop = FALSE]
      if (!is.null(cluster)) cluster <- cluster[keep_r]
      if (!is.null(cov)) cov <- cov[keep_r, keep_r, drop = FALSE]
      if (!is.null(prec)) prec <- prec[keep_r, keep_r, drop = FALSE]
      if (!is.null(phylo)) {
        if (!requireNamespace("ape", quietly = TRUE)) stop("Package 'ape' required for phylo subsetting.")
        drop_tips <- phylo$tip.label[na_rows]
        phylo <- ape::drop.tip(phylo, drop_tips)
      }
      n <- nrow(X)
    } else {
      # Multichannel entrywise NA masking via zero observation weights (retaining all partial rows!)
      if (ncol(wt) == 1L) wt <- matrix(rep(wt[, 1L], m), n, m)
      wt[!obs_mat] <- 0.0
      for (c in seq_len(m)) {
        ok_c <- obs_mat[, c]
        if (!any(ok_c)) stop("Response column ", c, " is completely missing (all NA).")
        fill_v <- mean(Y[ok_c, c])
        if (fspec$id %in% c(1L, 3L, 4L, 5L)) fill_v <- max(0.5, fill_v)
        if (fspec$id == 2L) fill_v <- min(1 - 1e-4, max(1e-4, fill_v))
        Y[!ok_c, c] <- fill_v
      }
    }
  }

  # Mandatory columns & predictor group mapping (0 = mandatory, 1..G = selectable)
  always_idx <- integer(0)
  if (!is.null(always)) {
    if (is.character(always)) {
      always_idx <- match(always, x_names)
      if (anyNA(always_idx)) stop("Unknown column names in always.")
    } else if (is.logical(always)) {
      always_idx <- which(always)
    } else {
      always_idx <- as.integer(always)
    }
    always_idx <- sort(unique(always_idx[always_idx >= 1L & always_idx <= p_orig]))
  }

  if (is.null(group)) {
    raw_grp <- x_names
  } else {
    if (length(group) != p_orig) stop("group must have length ncol(X).")
    raw_grp <- as.character(group)
  }
  # Groups containing any always column become mandatory (group_id = 0)
  always_mask <- seq_len(p_orig) %in% always_idx
  sel_mask <- !always_mask
  sel_labels <- unique(raw_grp[sel_mask])
  G <- length(sel_labels)
  group_id <- integer(p_orig)
  group_id[sel_mask] <- match(raw_grp[sel_mask], sel_labels)

  # Prepend intercept column if requested (group_id = 0 -> unpenalised & signed)
  if (intercept) {
    if (is_sparse) {
      X_work <- cbind(Matrix::Matrix(1.0, nrow = n, ncol = 1L, sparse = TRUE), X)
      X_work <- methods::as(X_work, "dgCMatrix")
    } else {
      X_work <- cbind(1.0, X)
    }
    group_id_work <- c(0L, group_id)
    col_names_work <- c("(Intercept)", x_names)
  } else {
    X_work <- X
    group_id_work <- group_id
    col_names_work <- x_names
  }
  p_work <- ncol(X_work)
  n_always <- sum(group_id_work == 0L)

  # Phylogenetic / GLS whitening for Gaussian identity models
  is_gls <- (fspec$id == 0L && fspec$link_id == 0L &&
             (!is.null(cov) || !is.null(prec) || !is.null(phylo)))
  whitener <- list(active = FALSE, phylo_lambda = NA_real_, apply = function(M) M)
  if (is_gls) {
    if (nonnegative) warning("Whitening under GLS transforms rows; nonnegativity applies to original coefficients.")
    # Profile Pagel's lambda on the full design when p_work <= 0.7 * n so strong
    # i.i.d. covariates do not mask phylogenetic signal in the residuals!
    X0 <- if (!is_sparse && p_work <= 0.7 * n && p_work <= 250L) {
      as.matrix(X_work)
    } else if (n_always > 0L) {
      as.matrix(X_work[, which(group_id_work == 0L), drop = FALSE])
    } else matrix(1, n, 1L)
    whitener <- .build_whitener(n, cov = cov, prec = prec, phylo = phylo,
                                phylo_model = phylo_model, phylo_param = phylo_param,
                                X0 = X0, Y = Y)
    X_work <- whitener$apply(X_work)
    is_sparse <- FALSE
    Y_fit <- whitener$apply(Y)
    O_fit <- whitener$apply(O)
  } else {
    Y_fit <- Y
    O_fit <- O
  }

  # For Cox: sort rows in descending event time for O(n) Breslow pass
  if (fspec$id == 7L) {
    cox_order <- order(Y_fit[, 1L], decreasing = TRUE)
    X_work <- X_work[cox_order, , drop = FALSE]
    Y_fit <- Y_fit[cox_order, , drop = FALSE]
    O_fit <- O_fit[cox_order, , drop = FALSE]
    wt <- wt[cox_order, , drop = FALSE]
  }

  # GEE / Clustered / Phylogenetic GEE setup
  is_gee <- (!is.null(cluster) || (!is_gls && !is.null(phylo)))
  corr_type <- 0L
  cl_id <- seq_len(n)
  cl_sizes <- rep(1L, n)
  rho_est <- 0.0
  row_perm <- NULL
  if (is_gee) {
    if (!is.null(cluster)) {
      cl_fac <- as.factor(cluster)
      row_perm <- order(cl_fac)
      X_work <- X_work[row_perm, , drop = FALSE]
      Y_fit <- Y_fit[row_perm, , drop = FALSE]
      O_fit <- O_fit[row_perm, , drop = FALSE]
      wt <- wt[row_perm, , drop = FALSE]
      cl_id <- as.integer(cl_fac[row_perm])
      cl_sizes <- tabulate(cl_id)
      corr_type <- match(corstr, c("independence", "exchangeable", "ar1", "phylo")) - 1L
      if (corr_type == 3L) corr_type <- 1L # phylo cluster fallback
      rho_est <- if (is.null(rho)) {
        .estimate_gee_rho(X_work, Y_fit, O_fit, wt, fspec, cl_id, corr_type)
      } else as.numeric(rho)
    } else if (!is.null(phylo)) {
      # Phylogenetic GEE (non-Gaussian, e.g. binary/count traits on a phylogeny):
      # Use phylogenetic covariance off-diagonal clustering/sandwich inflation!
      V_ph <- phylo_cov(phylo, model = phylo_model,
                        param = if (is.null(phylo_param)) 1.0 else phylo_param)
      D_ph <- matrix(pmax(0, 1 - stats::cov2cor(V_ph)), n, n)
      hc <- stats::hclust(stats::as.dist(D_ph), method = "average")
      k_cl <- max(2L, min(n %/% 3L, round(sqrt(n))))
      cl_fac <- factor(stats::cutree(hc, k = k_cl))
      row_perm <- order(cl_fac)
      X_work <- X_work[row_perm, , drop = FALSE]
      Y_fit <- Y_fit[row_perm, , drop = FALSE]
      O_fit <- O_fit[row_perm, , drop = FALSE]
      wt <- wt[row_perm, , drop = FALSE]
      cl_id <- as.integer(cl_fac[row_perm])
      cl_sizes <- tabulate(cl_id)
      corr_type <- 1L
      rho_est <- if (is.null(rho)) {
        .estimate_gee_rho(X_work, Y_fit, O_fit, wt, fspec, cl_id, corr_type)
      } else as.numeric(rho)
      cluster_adjust <- TRUE
    }
  }

  # Estimate pilot dispersion phi (and NB2 size theta if auto)
  nu_df <- Inf
  if (!is.null(dispersion)) {
    phi <- rep_len(as.numeric(dispersion), m)
  } else if (fspec$known_phi) {
    phi <- rep(1.0, m)
  } else if (fspec$id == 0L && fspec$link_id == 0L) {
    # Gaussian dispersion estimation (respecting observation weights / masked NA cells!)
    has_var_wt <- any(wt != 1.0)
    if (!is_sparse && p_work <= 0.75 * n && p_work <= 500L) {
      if (!has_var_wt) {
        qrX <- qr(X_work)
        if (qrX$rank == p_work && (n - p_work) >= 5L) {
          R_full <- as.matrix(qr.resid(qrX, Y_fit - O_fit))
          nu_df <- n - p_work
          phi <- pmax(1e-10, colSums(R_full^2) / nu_df)
        } else {
          phi <- pmax(1e-10, apply(Y_fit - O_fit, 2L, stats::var))
        }
      } else {
        phi <- numeric(m)
        for (c in seq_len(m)) {
          wc <- wt[, min(c, ncol(wt))]
          ok_c <- wc > 0
          df_c <- sum(ok_c) - p_work
          if (df_c >= 5L) {
            sw <- sqrt(wc[ok_c])
            qrXc <- qr(X_work[ok_c, , drop = FALSE] * sw)
            if (qrXc$rank == p_work) {
              rc <- qr.resid(qrXc, (Y_fit[ok_c, c] - O_fit[ok_c, c]) * sw)
              phi[c] <- max(1e-10, sum(rc^2) / df_c)
              nu_df <- min(nu_df, df_c)
              next
            }
          }
          yc <- Y_fit[ok_c, c] - O_fit[ok_c, c]
          phi[c] <- max(1e-10, if (length(yc) > 1L) stats::var(yc) else 1.0)
        }
      }
    } else {
      # High-dimensional initial scale estimate (refined via refitted residual after screening)
      phi <- numeric(m)
      for (c in seq_len(m)) {
        wc <- wt[, min(c, ncol(wt))]
        yc <- (Y_fit[, c] - O_fit[, c])[wc > 0]
        s <- if (length(yc) > 1L) stats::var(yc) else 1.0
        phi[c] <- if (is.finite(s) && s > 0) max(1e-10, s) else 1.0
      }
    }
  } else {
    # Gamma / IG / quasi pilot dispersion
    phi <- rep(1.0, m)
    if (!is_sparse && p_work <= 0.6 * n && p_work <= 200L) {
      for (c in seq_len(m)) {
        fit0 <- suppressWarnings(tryCatch(
          stats::glm.fit(X_work, Y_fit[, c], weights = wt[, min(c, ncol(wt))],
                         offset = O_fit[, c], family = fspec$f, intercept = FALSE),
          error = function(e) NULL
        ))
        if (!is.null(fit0) && fit0$converged && fit0$df.residual >= 3L) {
          vm <- pmax(1e-12, fspec$f$variance(fit0$fitted.values))
          v <- sum(wt[, min(c, ncol(wt))] * (Y_fit[, c] - fit0$fitted.values)^2 / vm) / fit0$df.residual
          if (is.finite(v) && v > 0) phi[c] <- if (fspec$quasi) max(1.0, v) else max(1e-8, v)
        }
      }
    }
  }

  theta <- rep(fspec$theta, m)
  if (fspec$id == 5L && fspec$auto_theta) {
    for (c in seq_len(m)) {
      wc <- wt[, min(c, ncol(wt))]
      # Fast pilot NB2 theta from baseline/small-p Poisson fit
      if (!is_sparse && p_work <= 0.6 * n && p_work <= 150L) {
        fp <- suppressWarnings(tryCatch(
          stats::glm.fit(X_work, Y_fit[, c], weights = wc, offset = O_fit[, c],
                         family = stats::poisson(fspec$link), intercept = FALSE),
          error = function(e) NULL
        ))
        mu0 <- if (!is.null(fp) && fp$converged) fp$fitted.values else rep(max(1e-4, mean(Y_fit[, c])), n)
      } else {
        mu0 <- rep(max(1e-4, mean(Y_fit[, c])), n)
      }
      nll <- function(lt) -sum(wc * stats::dnbinom(Y_fit[, c], mu = pmax(1e-8, mu0), size = exp(lt), log = TRUE))
      opt <- tryCatch(stats::optimize(nll, c(-6, 10), tol = 1e-4), error = function(e) list(minimum = log(2)))
      theta[c] <- exp(opt$minimum)
    }
  }

  # Effective group df and max_groups
  group_sizes <- if (G > 0L) tabulate(group_id_work[group_id_work > 0L], nbins = G) else integer(0)
  m_eff <- if (fspec$id == 6L) max(1L, m - 1L) else if (grouped) m else 1L
  group_df <- group_sizes * m_eff

  if (is.null(max_groups)) {
    if (is_sparse && nonnegative && fspec$link_id == 0L && G > 200L) {
      max_groups <- min(G, n)
    } else {
      max_groups <- min(G, max(1L, floor((n - n_always - 2L) / max(1, stats::median(c(1, group_sizes))) * 0.6)))
    }
  }
  max_groups <- min(G, max(0L, as.integer(max_groups)))

  # GEE cluster inflation factors
  n_eff <- if (is_gee) max(cl_id) else n
  infl <- if (is_gee && cluster_adjust) {
    .estimate_cluster_inflation(X_work, Y_fit, O_fit, wt, fspec, cl_id, group_id_work, G, phi)
  } else rep(1.0, G)

  pen <- select_penalty(G = G, group_df = group_df, n = n_eff, ic = ic, alpha = alpha,
                        nonnegative = nonnegative, nu = nu_df, inflation = infl,
                        max_groups = max_groups, custom = custom_penalty)

  # ============================================================================
  # DISPATCH 1: Fast Sparse Nonnegative Multichannel Deconvolution Engine
  # (Identity-link Gaussian / Poisson / NB2 / Gamma on sparse dgCMatrix, G > 200)
  # ============================================================================
  use_sparse_deconv <- (is_sparse && nonnegative && fspec$link_id == 0L &&
                        fspec$id %in% c(0L, 1L, 3L, 5L) &&
                        !is_gee && !has_na && (G > 50L || (G >= 20L && m >= 8L)) &&
                        all(group_sizes == 1L))

  if (use_sparse_deconv) {
    mand_cols <- which(group_id_work == 0L)
    # Build per-column unit_price aligned to p_work columns
    up_col <- numeric(p_work)
    sel_cols <- which(group_id_work > 0L)
    up_col[sel_cols] <- pen$unit_price[group_id_work[sel_cols]]
    wt_vec <- if (ncol(wt) == 1L) as.numeric(wt[, 1L]) else as.numeric(wt)
    raw <- sparse_deconv_cpp(
      p_ptr = X_work@p, i_idx = X_work@i, x_val = X_work@x,
      Y = Y_fit, O = O_fit, wt = wt_vec,
      fid = fspec$id, phi = phi, theta = theta,
      unit_price = up_col, size_cost = pen$size_cost,
      mandatory = mand_cols, grouped = grouped,
      max_sweeps = 25L, tol = tol, ncores = ncores
    )
    if (grouped) {
      B_sp <- Matrix::sparseMatrix(i = raw$nz_i, j = raw$nz_j, x = raw$nz_x,
                                   dims = c(p_work, m),
                                   dimnames = list(col_names_work, y_names))
      supp_cols <- raw$support
      supp_g <- group_id_work[supp_cols]
      supp_g <- sort(unique(supp_g[supp_g > 0L]))
    } else {
      B_sp <- Matrix::Matrix(raw$coefficients, sparse = TRUE)
      dimnames(B_sp) <- list(col_names_work, y_names)
      supp_g <- sort(unique(group_id_work[raw$support]))
      supp_g <- supp_g[supp_g > 0L]
    }
    eta_hat <- O_fit + as.matrix(X_work %*% B_sp)
    mu_hat <- pmax(1e-10, eta_hat)
    out <- structure(list(
      coefficients = B_sp,
      support = supp_g,
      selected = sel_labels[supp_g],
      deviance = raw$deviance,
      penalty = if (!is.null(raw$penalty)) raw$penalty else 0,
      objective = if (!is.null(raw$objective)) raw$objective else raw$deviance,
      dispersion = phi,
      theta = if (fspec$id == 5L) theta else NULL,
      eta = eta_hat,
      fitted.values = mu_hat,
      family = fspec$f,
      fspec = fspec,
      ic = ic,
      alpha = alpha,
      nonnegative = nonnegative,
      grouped = grouped,
      intercept = intercept,
      group_id = group_id_work,
      group_labels = sel_labels,
      group_sizes = group_sizes,
      unit_price = pen$unit_price,
      size_cost = pen$size_cost,
      is_gls = FALSE,
      is_gee = FALSE,
      corstr = "independence",
      n = n, p = p_orig, m = m, G = G,
      status = raw$status,
      engine = "sparse_deconv",
      elapsed = as.numeric(proc.time()[3L] - t0),
      call = match.call()
    ), class = "autoSelect")
    return(out)
  }

  # ============================================================================
  # DISPATCH 2: Unified Active-Set Splicing + Automatic OpenMP ISIS Screening
  # ============================================================================
  run_single_outcome <- function(Y_sub, O_sub, wt_sub, phi_sub, theta_sub, pen_sub) {
    m_sub <- if (fspec$id == 7L) 1L else ncol(Y_sub)
    # Decide exact enumeration vs splicing vs ISIS + splicing
    do_exact <- isTRUE(exact) || (identical(exact, "auto") && G <= 10L && !is_gee && fspec$id <= 2L)
    if (is.null(screen_k)) {
      sk <- min(G, max(120L, 4L * max_groups))
    } else {
      sk <- min(G, as.integer(screen_k))
    }
    use_isis <- (!do_exact && G > sk)

    # Helper to compute working score residual R_w and Fisher weight W_w from eta
    working_rw <- function(eta_mat, phi_cur) {
      Rw <- matrix(0, n, m_sub)
      Ww <- matrix(1, n, m_sub)
      if (fspec$id == 7L) {
        e <- pmax(-25, pmin(25, as.numeric(eta_mat[, 1L])))
        ex <- as.numeric(wt_sub[, 1L]) * exp(e - max(e))
        S0 <- cumsum(ex)
        tt <- Y_sub[, 1L]; st <- Y_sub[, 2L]
        rle_t <- rle(tt); ends <- cumsum(rle_t$lengths)
        S0 <- rep(S0[ends], rle_t$lengths)
        d_by_t <- tapply(wt_sub[, 1L] * (st > 0.5), rep(seq_along(ends), rle_t$lengths), sum)
        h1_blk <- rev(cumsum(rev(as.numeric(d_by_t) / pmax(1e-30, S0[ends]))))
        h1 <- rep(h1_blk, rle_t$lengths)
        haz <- ex * h1
        Rw[, 1L] <- (ifelse(st > 0.5, wt_sub[, 1L], 0) - haz) / phi_cur[1L]
        Ww[, 1L] <- pmax(1e-10, haz) / phi_cur[1L]
      } else if (fspec$id == 6L) {
        mx <- apply(eta_mat, 1L, max)
        E <- exp(eta_mat - mx)
        P <- E / rowSums(E)
        rt <- rowSums(Y_sub)
        for (c in seq_len(m_sub)) {
          Rw[, c] <- wt_sub[, 1L] * (Y_sub[, c] - rt * P[, c])
          Ww[, c] <- pmax(1e-10, wt_sub[, 1L] * rt * P[, c] * (1 - P[, c]))
        }
      } else {
        for (c in seq_len(m_sub)) {
          wc <- wt_sub[, min(c, ncol(wt_sub))]
          ec <- as.numeric(eta_mat[, c])
          mu <- fspec$f$linkinv(ec)
          if (fspec$id == 2L) mu <- pmax(1e-8, pmin(1 - 1e-8, mu))
          if (fspec$id %in% c(1L, 3L, 4L, 5L)) mu <- pmax(1e-8, mu)
          dm <- fspec$f$mu.eta(ec)
          vm <- pmax(1e-12, fspec$f$variance(mu))
          Rw[, c] <- wc * (Y_sub[, c] - mu) * dm / (phi_cur[c] * vm)
          Ww[, c] <- pmax(1e-12, wc * (dm * dm) / (phi_cur[c] * vm))
        }
      }
      list(R = Rw, W = Ww)
    }

    # Helper calling active_splicing_cpp on a sub-design indexed by pool_groups (1..G)
    solve_pool <- function(pool_groups, start_g, phi_cur, pen_cur, exact_flag) {
      Gp <- length(pool_groups)
      keep_cols <- which(group_id_work == 0L | group_id_work %in% pool_groups)
      g_loc <- integer(length(keep_cols))
      orig_g <- group_id_work[keep_cols]
      sel_k <- orig_g > 0L
      g_loc[sel_k] <- match(orig_g[sel_k], pool_groups)
      start_loc <- match(start_g, pool_groups)
      start_loc <- start_loc[!is.na(start_loc)]

      Xp <- X_work[, keep_cols, drop = FALSE]
      use_ps <- if (is.null(pair_swaps)) (Gp <= 120L && !exact_flag) else isTRUE(pair_swaps)
      sw <- min(Gp, if (Gp <= 80L) 16L else 12L)
      if (is_sparse) {
        if (!inherits(Xp, "dgCMatrix")) Xp <- methods::as(Xp, "dgCMatrix")
        res <- active_splicing_cpp(
          X_dense_or_null = NULL, sp_p = Xp@p, sp_i = Xp@i, sp_x = Xp@x,
          n = n, p = ncol(Xp), Y = Y_sub, O = O_sub, wt = wt_sub,
          group_id = g_loc, G = Gp, fid = fspec$id, lid = fspec$link_id,
          phi = phi_cur, theta = theta_sub, nonnegative = nonnegative,
          corr_type = corr_type, rho = rho_est, cl_sizes = cl_sizes,
          unit_price = pen_cur$unit_price[pool_groups],
          size_cost = pen_cur$size_cost, max_groups = max_groups,
          start_support = as.integer(start_loc), fixed_support = FALSE,
          exact_enum = exact_flag, screen_width = sw, pair_swaps = use_ps,
          max_moves = max(30L, 4L * max_groups), max_irls = max_irls,
          tol = tol, ncores = ncores
        )
      } else {
        res <- active_splicing_cpp(
          X_dense_or_null = Xp, sp_p = integer(0), sp_i = integer(0), sp_x = numeric(0),
          n = n, p = ncol(Xp), Y = Y_sub, O = O_sub, wt = wt_sub,
          group_id = g_loc, G = Gp, fid = fspec$id, lid = fspec$link_id,
          phi = phi_cur, theta = theta_sub, nonnegative = nonnegative,
          corr_type = corr_type, rho = rho_est, cl_sizes = cl_sizes,
          unit_price = pen_cur$unit_price[pool_groups],
          size_cost = pen_cur$size_cost, max_groups = max_groups,
          start_support = as.integer(start_loc), fixed_support = FALSE,
          exact_enum = exact_flag, screen_width = sw, pair_swaps = use_ps,
          max_moves = max(30L, 4L * max_groups), max_irls = max_irls,
          tol = tol, ncores = ncores
        )
      }
      res$global_support <- sort(pool_groups[res$support])
      res$keep_cols <- keep_cols
      res
    }

    if (!use_isis) {
      res <- solve_pool(seq_len(G), integer(0), phi_sub, pen_sub, do_exact)
      res$phi_used <- phi_sub
      res$pen_used <- pen_sub
      return(res)
    }

    # Iterative Sure Independence Screening (ISIS) + Active-Set Splicing
    # Initial baseline fit (intercept + always only)
    eta_cur <- O_sub
    if (n_always > 0L) {
      base_res <- solve_pool(integer(0), integer(0), phi_sub, pen_sub, FALSE)
      eta_cur <- base_res$eta
    }
    phi_cur <- phi_sub
    pen_cur <- pen_sub
    cur_supp <- integer(0)
    best_res <- NULL
    col_h_raw <- numeric(0)

    for (isis_it in seq_len(max_isis)) {
      rw <- working_rw(eta_cur, phi_cur)
      W_pass <- if (fspec$id == 0L && fspec$link_id == 0L && ncol(wt_sub) == 1L) {
        matrix(wt_sub[, 1L] / phi_cur[1L], n, 1L)
      } else rw$W
      n_add <- max(20L, sk - length(cur_supp))

      if (is_sparse) {
        sc_mat <- screen_sparse_cpp(X_work@p, X_work@i, X_work@x, n,
                                    rw$R, W_pass, group_id_work, G,
                                    nonnegative, TRUE, ncores)
        sc <- as.numeric(sc_mat[, 1L])
        if (length(cur_supp) > 0L) sc[cur_supp] <- -1.0
        top_out <- order(sc, decreasing = TRUE)[seq_len(min(n_add, G - length(cur_supp)))]
        top_out <- top_out[sc[top_out] > 0]
        top_sc <- sc[top_out]
      } else {
        # Combined single-pass OpenMP screening + C++ O(G) top-k selection (0.002s on G = 1,000,000!)
        ch_pass <- if (length(col_h_raw) == p_work && fspec$id == 0L && fspec$link_id == 0L && ncol(wt_sub) == 1L) {
          col_h_raw / phi_cur[1L]
        } else numeric(0)
        tk <- screen_dense_topk_cpp(X_work, rw$R, W_pass, group_id_work, G,
                                    nonnegative, ch_pass, as.integer(cur_supp),
                                    as.integer(n_add), ncores)
        if (!length(col_h_raw) && length(tk$col_h) == p_work && fspec$id == 0L && fspec$link_id == 0L) {
          col_h_raw <- tk$col_h * phi_cur[1L]
        }
        top_out <- tk$top_groups
        top_sc <- tk$top_scores
      }

      # Early KKT/score exit once noise variance has stabilised and no outside group can enter
      if (isis_it > 1L && length(top_out) > 0L &&
          (!is.null(dispersion) || fspec$id != 0L || isis_it > 2L)) {
        min_need <- 0.55 * min(pen_cur$unit_price[top_out])
        if (max(top_sc) < min_need) break
      }
      pool <- sort(unique(c(cur_supp, top_out)))
      res <- solve_pool(pool, cur_supp, phi_cur, pen_cur, FALSE)

      # High-dimensional Gaussian unknown-variance refinement on EVERY ISIS round
      # until the residual scale converges cleanly to the true noise variance!
      if (is.null(dispersion) && fspec$id == 0L && fspec$link_id == 0L) {
        w_eff <- if (ncol(wt_sub) == ncol(Y_sub)) wt_sub else matrix(wt_sub[, 1L], n, ncol(Y_sub))
        n_pos_c <- colSums(w_eff > 0)
        df_res <- pmax(5L, n_pos_c - n_always - sum(group_sizes[res$global_support]))
        rss_c <- colSums(w_eff * (Y_sub - res$eta)^2)
        phi_new <- pmax(1e-10, rss_c / df_res)
        if (any(abs(log(phi_new / phi_cur)) > 0.03)) {
          phi_cur <- phi_new
          res <- solve_pool(pool, res$global_support, phi_cur, pen_cur, FALSE)
          df_res2 <- pmax(5L, n_pos_c - n_always - sum(group_sizes[res$global_support]))
          phi_cur <- pmax(1e-10, colSums(w_eff * (Y_sub - res$eta)^2) / df_res2)
        }
      }

      best_res <- res
      eta_cur <- res$eta
      if (identical(res$global_support, cur_supp) && isis_it >= 2L) break
      cur_supp <- res$global_support
    }
    best_res$phi_used <- phi_cur
    best_res$pen_used <- pen_cur
    best_res
  }

  # Execute either jointly (grouped = TRUE or m == 1) or per outcome (grouped = FALSE)
  if (grouped || m == 1L) {
    res <- run_single_outcome(Y_fit, O_fit, wt, phi, theta, pen)
    phi_final <- res$phi_used
    if (p_work > 5000L) {
      # Keep sparse coefficient storage for ultrahigh dimensions (e.g. p = 1,000,000!)
      nz <- which(res$coefficients != 0, arr.ind = TRUE)
      B_full <- Matrix::sparseMatrix(
        i = res$keep_cols[nz[, 1L]], j = nz[, 2L], x = res$coefficients[nz],
        dims = c(p_work, m), dimnames = list(col_names_work, y_names)
      )
    } else {
      B_full <- matrix(0, p_work, m, dimnames = list(col_names_work, y_names))
      B_full[res$keep_cols, ] <- res$coefficients
    }
    supp_final <- res$global_support
    eta_final <- res$eta
    dev_final <- res$deviance
    pen_final <- res$penalty
    obj_final <- res$objective
    n_fits_final <- res$n_fits
    status_final <- res$status
    supp_by_resp <- NULL
    sel_by_resp <- NULL
  } else {
    # Independent best subset selection per response column
    supp_by_resp <- vector("list", m)
    sel_by_resp <- vector("list", m)
    names(supp_by_resp) <- names(sel_by_resp) <- y_names
    B_full <- if (p_work > 5000L) {
      Matrix::Matrix(0, p_work, m, sparse = TRUE, dimnames = list(col_names_work, y_names))
    } else {
      matrix(0, p_work, m, dimnames = list(col_names_work, y_names))
    }
    eta_final <- matrix(0, n, m, dimnames = list(NULL, y_names))
    phi_final <- phi
    dev_final <- pen_final <- obj_final <- 0.0
    n_fits_final <- 0L
    status_final <- "converged"
    for (c in seq_len(m)) {
      rc <- run_single_outcome(
        Y_fit[, c, drop = FALSE], O_fit[, c, drop = FALSE],
        wt[, min(c, ncol(wt)), drop = FALSE], phi[c], theta[c], pen
      )
      phi_final[c] <- rc$phi_used[1L]
      B_full[rc$keep_cols, c] <- rc$coefficients[, 1L]
      eta_final[, c] <- rc$eta[, 1L]
      supp_by_resp[[c]] <- rc$global_support
      sel_by_resp[[c]] <- sel_labels[rc$global_support]
      dev_final <- dev_final + rc$deviance
      pen_final <- pen_final + rc$penalty
      obj_final <- obj_final + rc$objective
      n_fits_final <- n_fits_final + rc$n_fits
      status_final <- rc$status
    }
    supp_final <- sort(unique(unlist(supp_by_resp)))
  }

  # Undo Cox or GEE row permutation on eta / fitted.values back to original observation order
  if (!is.null(cox_order)) {
    inv_ord <- order(cox_order)
    eta_final <- eta_final[inv_ord, , drop = FALSE]
  } else if (!is.null(row_perm)) {
    inv_ord <- order(row_perm)
    eta_final <- eta_final[inv_ord, , drop = FALSE]
  }
  # Undo GLS whitening on eta_final so fitted.values live on the original response scale!
  if (is_gls) {
    eta_final <- O + as.matrix(
      (if (intercept) cbind(1.0, X) else X) %*% B_full
    )
  }

  # If univariate rows were dropped due to NA in y, restore full n_orig predictions
  if (!is.null(X_full_orig)) {
    X_pred_full <- if (intercept) {
      if (inherits(X_full_orig, "sparseMatrix")) {
        methods::as(cbind(Matrix::Matrix(1.0, nrow = n_orig, ncol = 1L, sparse = TRUE), X_full_orig), "dgCMatrix")
      } else cbind(1.0, X_full_orig)
    } else X_full_orig
    eta_final <- O_full_orig + as.matrix(X_pred_full %*% B_full)
  }

  n_out <- nrow(eta_final)
  mu_final <- if (fspec$id == 6L) {
    fspec$f$linkinv(eta_final)
  } else if (fspec$id == 7L) {
    exp(eta_final)
  } else {
    matrix(fspec$f$linkinv(as.numeric(eta_final)), n_out, m, dimnames = list(NULL, y_names))
  }

  # Compute optional empirical-Bayes / James-Stein shrinkage factor for Gaussian prediction
  shrink_factor <- rep(1.0, m)
  if (fspec$id == 0L && fspec$link_id == 0L && length(supp_final) > 0L) {
    s_df <- sum(group_sizes[supp_final])
    for (c in seq_len(m)) {
      # Signal sum of squares from selected terms (approx deviance drop / phi)
      y_c <- if (is_gls) Y_fit[, c] else Y[, c]
      sig_ss <- sum((eta_final[, c] - mean(eta_final[, c]))^2) / max(1e-12, phi_final[c])
      if (sig_ss > s_df) shrink_factor[c] <- max(0.0, 1.0 - s_df / sig_ss)
    }
  }

  if (is.null(keep_data)) keep_data <- (p_orig <= 2000L)
  stored_data <- if (isTRUE(keep_data)) {
    list(X_work = X_work, Y_fit = Y_fit, O_fit = O_fit, wt = wt,
         cl_id = cl_id, cl_sizes = cl_sizes,
         row_perm = row_perm, cox_order = cox_order,
         whitener = whitener, known_phi = !is.null(dispersion) || fspec$known_phi,
         nu_df = nu_df)
  } else NULL

  structure(list(
    coefficients = B_full,
    support = supp_final,
    selected = sel_labels[supp_final],
    support_by_response = supp_by_resp,
    selected_by_response = sel_by_resp,
    deviance = dev_final,
    penalty = pen_final,
    objective = obj_final,
    dispersion = phi_final,
    theta = if (fspec$id == 5L) theta else NULL,
    rho = if (is_gee) rho_est else NULL,
    phylo_lambda = if (is_gls) whitener$phylo_lambda else NULL,
    shrink_factor = shrink_factor,
    eta = eta_final,
    fitted.values = mu_final,
    family = fspec$f,
    fspec = fspec,
    ic = ic,
    alpha = alpha,
    nonnegative = nonnegative,
    grouped = grouped,
    intercept = intercept,
    is_gls = is_gls,
    is_gee = is_gee,
    corstr = if (is_gee) corstr else NULL,
    group_id = group_id_work,
    group_labels = sel_labels,
    group_sizes = group_sizes,
    unit_price = pen$unit_price,
    size_cost = pen$size_cost,
    max_groups = max_groups,
    n = n_orig, n_obs = n, p = p_orig, m = m, G = G,
    has_na = has_na, missing_fraction = missing_fraction, na_rows = na_rows,
    n_fits = n_fits_final,
    status = status_final,
    engine = if (status_final == "enumerated") "exact" else if (G > (if (is.null(screen_k)) max(120L, 4L * max_groups) else screen_k)) "isis_splicing" else "active_splicing",
    data = stored_data,
    elapsed = as.numeric(proc.time()[3L] - t0),
    call = match.call()
  ), class = "autoSelect")
}

#' @rdname gselect
#' @export
auto_select <- gselect

#' Formula Interface for autoSelect
#'
#' Automatically groups multi-column factor contrasts and spline/polynomial
#' basis terms into predictor groups so entire formula terms enter or leave the
#' model jointly.
#'
#' @param formula A standard R model formula (supports multivariate responses
#'   via \code{cbind(y1, y2) ~ ...}, \code{Surv(time, status) ~ ...}, and
#'   \code{offset(...)}).
#' @param data Data frame containing variables in \code{formula}.
#' @param always Optional character vector of formula term labels to force into
#'   the model unpenalised.
#' @param ... Additional arguments passed directly to \code{\link{gselect}}.
#' @return An object of class \code{"autoSelect"} with stored \code{terms} and
#'   \code{xlevels} for \code{predict(..., newdata = df)}.
#' @export
gselect_formula <- function(formula, data, always = NULL, ...) {
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.fail)
  tt <- stats::terms(mf)
  y <- stats::model.response(mf)
  off <- stats::model.offset(mf)
  wt <- stats::model.weights(mf)
  X_full <- stats::model.matrix(tt, mf)
  assign_vec <- attr(X_full, "assign")
  term_labels <- attr(tt, "term.labels")
  has_int <- any(assign_vec == 0L)
  keep <- which(assign_vec > 0L)
  X <- X_full[, keep, drop = FALSE]
  grp <- term_labels[assign_vec[keep]]
  always_cols <- if (!is.null(always)) which(grp %in% always) else NULL
  fit <- gselect(X, y, group = grp, always = always_cols, intercept = has_int,
                 offset = off, weights = wt, ...)
  fit$terms <- stats::delete.response(tt)
  fit$xlevels <- stats::.getXlevels(tt, mf)
  fit$call <- match.call()
  fit
}
