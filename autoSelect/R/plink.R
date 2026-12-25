#' Read and Write 2-Bit PLINK 1.9 Binary Genotype Files (.bed/.bim/.fam)
#'
#' Fast, zero-dependency C++17 reader and writer for standard SNP-major 2-bit
#' PLINK binary files (\code{.bed}, \code{.bim}, \code{.fam}), 100\% compatible
#' with PLINK 1.9, \code{ADMIXTURE}, \code{fastmixture}, \code{Neural ADMIXTURE},
#' and \code{autoCluster}. Minor-allele homozygotes (\code{00}) decode to
#' \code{2}, heterozygotes (\code{10}) to \code{1}, major-allele homozygotes
#' (\code{11}) to \code{0}, and missing calls (\code{01}) to \code{NA} (or
#' per-SNP mean \eqn{2 \times \mathrm{MAF}} when \code{impute = "mean"}).
#'
#' For large-scale multilocus GWAS, you can also pass a \code{.bed} path or
#' PLINK prefix directly to \code{\link{gselect}("cohort.bed", y, covariates = Q,
#' ic = "fdr")}. \code{gselect()} then runs \strong{zero-expansion out-of-core
#' 2-bit OpenMP ISIS screening} directly over the packed \code{.bed} bytes
#' without ever expanding the full genotype matrix into RAM, extracting only the
#' top screened candidate loci for exact genome-wide \eqn{L_0} active-set
#' splicing under Gaussian, Binomial case-control, Poisson/NB2 count, or Cox
#' survival models.
#'
#' @param prefix File path prefix (with or without the \code{.bed} extension).
#' @param sparse Logical; return a sparse \code{Matrix::dgCMatrix} (default
#'   \code{FALSE} for dense GWAS matrices; set \code{TRUE} for compact sparse
#'   storage).
#' @param impute Missing-genotype handling: \code{"none"} keeps \code{NA}
#'   (default), \code{"mean"} replaces missing calls with the per-SNP observed
#'   mean genotype (\eqn{2 \times \mathrm{MAF}}), and \code{"zero"} fills with 0.
#' @param G Numeric matrix or sparse \code{dgCMatrix} of diploid genotypes in
#'   \code{\{0, 1, 2\}} (with optional \code{NA}s).
#' @param fam Optional 6-column \code{.fam} data frame; auto-generated if \code{NULL}.
#' @param bim Optional 6-column \code{.bim} data frame; auto-generated if \code{NULL}.
#' @return \code{read_plink()} returns a labelled \code{matrix} (or
#'   \code{dgCMatrix}) with attributes \code{fam}, \code{bim}, and
#'   \code{n_missing}. \code{write_plink()} invisibly returns the output prefix.
#' @examples
#' set.seed(1)
#' G <- matrix(rbinom(30 * 40, 2, 0.25), 30, 40)
#' G[1, 3] <- NA
#' pref <- tempfile("gwas_plink_")
#' write_plink(G, pref)
#' G2 <- read_plink(pref, impute = "mean")
#' dim(G2)
#' unlink(paste0(pref, c(".bed", ".bim", ".fam")))
#' @export
read_plink <- function(prefix, sparse = FALSE, impute = c("none", "mean", "zero")) {
  impute <- match.arg(impute)
  imp_mode <- match(impute, c("none", "mean", "zero")) - 1L
  pref <- sub("\\.bed$", "", prefix, ignore.case = TRUE)
  bed_f <- paste0(pref, ".bed")
  bim_f <- paste0(pref, ".bim")
  fam_f <- paste0(pref, ".fam")
  if (!file.exists(bed_f)) stop("PLINK .bed file not found: ", bed_f)
  if (!file.exists(bim_f)) stop("PLINK .bim file not found: ", bim_f)
  if (!file.exists(fam_f)) stop("PLINK .fam file not found: ", fam_f)

  fam <- utils::read.table(fam_f, header = FALSE, stringsAsFactors = FALSE, comment.char = "")
  bim <- utils::read.table(bim_f, header = FALSE, stringsAsFactors = FALSE, comment.char = "")
  n <- nrow(fam); p <- nrow(bim)
  rn <- as.character(fam[[2L]])
  cn <- as.character(bim[[2L]])

  raw <- read_plink_bed_cpp(bed_f, n, p, isTRUE(sparse), imp_mode)
  if (isTRUE(sparse)) {
    G <- methods::new("dgCMatrix",
                      Dim = c(as.integer(n), as.integer(p)),
                      p = raw$p, i = raw$i, x = raw$x,
                      Dimnames = list(rn, cn))
  } else {
    G <- raw$dense
    dimnames(G) <- list(rn, cn)
  }
  attr(G, "fam") <- fam
  attr(G, "bim") <- bim
  attr(G, "n_missing") <- raw$n_missing
  G
}

#' @rdname read_plink
#' @export
write_plink <- function(G, prefix, fam = NULL, bim = NULL) {
  pref <- sub("\\.bed$", "", prefix, ignore.case = TRUE)
  n <- nrow(G); p <- ncol(G)
  rn <- rownames(G); if (is.null(rn)) rn <- paste0("Ind", seq_len(n))
  cn <- colnames(G); if (is.null(cn)) cn <- paste0("SNP", seq_len(p))

  if (inherits(G, "sparseMatrix")) {
    Gsp <- if (inherits(G, "dgCMatrix")) G else methods::as(G, "dgCMatrix")
    write_plink_bed_cpp(paste0(pref, ".bed"), NULL, Gsp@p, Gsp@i, Gsp@x, n, p)
  } else {
    Gd <- as.matrix(G); storage.mode(Gd) <- "double"
    write_plink_bed_cpp(paste0(pref, ".bed"), Gd, integer(0), integer(0), numeric(0), n, p)
  }

  if (is.null(fam)) {
    fam <- data.frame(FID = rn, IID = rn, PID = 0L, MID = 0L, SEX = 0L, PHENO = -9L)
  }
  if (is.null(bim)) {
    bim <- data.frame(CHR = 1L, SNP = cn, CM = 0L, BP = seq_len(p) * 100L, A1 = "A", A2 = "G")
  }
  utils::write.table(fam, paste0(pref, ".fam"), row.names = FALSE, col.names = FALSE, quote = FALSE, sep = " ", eol = "\n")
  utils::write.table(bim, paste0(pref, ".bim"), row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t", eol = "\n")
  invisible(pref)
}

# Zero-expansion out-of-core 2-bit PLINK .bed streaming ISIS GWAS solver
.gselect_plink <- function(prefix, y = NULL, covariates = NULL,
                           family = stats::gaussian(),
                           group = NULL, grouped = TRUE, always = NULL,
                           intercept = TRUE, nonnegative = FALSE,
                           weights = NULL, offset = NULL, dispersion = NULL,
                           ic = "prediction", alpha = 0.05, custom_penalty = NULL,
                           cov = NULL, prec = NULL, phylo = NULL,
                           phylo_model = "lambda", phylo_param = NULL,
                           cluster = NULL, corstr = "independence",
                           rho = NULL, cluster_adjust = !is.null(cluster),
                           max_groups = NULL, exact = "auto",
                           screen_k = NULL, max_isis = 5L, pair_swaps = NULL,
                           ncores = NULL, keep_data = NULL,
                           max_irls = 25L, tol = 1e-7, call = NULL) {
  t0 <- proc.time()[3L]
  pref <- sub("\\.bed$", "", prefix, ignore.case = TRUE)
  bed_f <- paste0(pref, ".bed")
  bim_f <- paste0(pref, ".bim")
  fam_f <- paste0(pref, ".fam")
  if (!file.exists(bed_f)) stop("PLINK .bed file not found: ", bed_f)
  if (!file.exists(bim_f)) stop("PLINK .bim file not found: ", bim_f)
  if (!file.exists(fam_f)) stop("PLINK .fam file not found: ", fam_f)

  fam <- utils::read.table(fam_f, header = FALSE, stringsAsFactors = FALSE, comment.char = "")
  bim <- utils::read.table(bim_f, header = FALSE, stringsAsFactors = FALSE, comment.char = "")
  colnames(bim)[seq_len(min(6L, ncol(bim)))] <- c("CHR", "SNP", "CM", "BP", "A1", "A2")[seq_len(min(6L, ncol(bim)))]
  n_bed <- nrow(fam)
  p_bed <- nrow(bim)
  snp_names <- as.character(bim[[2L]])

  # Auto-load phenotype from .fam column 6 when y is omitted
  if (is.null(y)) {
    if (ncol(fam) < 6L) stop("y is NULL and .fam file has fewer than 6 columns.")
    y_raw <- suppressWarnings(as.numeric(fam[[6L]]))
    y_raw[y_raw == -9] <- NA_real_
    if (!is.function(family) && is.null(attr(family, "as_ext"))) {
      fs_tmp <- tryCatch(.parse_family(family), error = function(e) NULL)
      if (!is.null(fs_tmp) && fs_tmp$id == 2L) {
        u <- sort(unique(y_raw[is.finite(y_raw)]))
        if (length(u) == 2L && all(u %in% c(1, 2))) y_raw <- y_raw - 1.0
      }
    }
    y <- y_raw
  }

  # Special cases (extended families, GLS/phylo, GEE, SNP groups, multichannel) -> dense fallback
  is_ext <- !is.function(family) && !is.null(attr(family, "as_ext"))
  is_multi_y <- (is.matrix(y) && !inherits(y, "Surv") && ncol(y) > 1L)
  fspec <- if (!is_ext) .parse_family(family) else NULL
  can_stream <- (!is_ext && !is_multi_y && is.null(group) && is.null(cov) &&
                 is.null(prec) && is.null(phylo) && is.null(cluster) &&
                 !(fspec$id == 6L))

  if (!can_stream) {
    G_mat <- read_plink(pref, sparse = FALSE, impute = "mean")
    if (!is.null(covariates)) {
      C_mat <- as.matrix(covariates); storage.mode(C_mat) <- "double"
      if (is.null(colnames(C_mat))) colnames(C_mat) <- paste0("cov", seq_len(ncol(C_mat)))
      X_comb <- cbind(C_mat, G_mat)
      n_c <- ncol(C_mat)
      alw <- seq_len(n_c)
      if (!is.null(always)) {
        alw_extra <- if (is.character(always)) match(always, colnames(X_comb)) else (as.integer(always) + n_c)
        alw <- sort(unique(c(alw, alw_extra[!is.na(alw_extra)])))
      }
      grp_comb <- if (!is.null(group)) c(colnames(C_mat), as.character(group)) else NULL
    } else {
      X_comb <- G_mat
      alw <- always
      grp_comb <- group
    }
    fit <- gselect(
      X = X_comb, y = y, family = family, group = grp_comb, grouped = grouped,
      always = alw, intercept = intercept, nonnegative = nonnegative,
      weights = weights, offset = offset, dispersion = dispersion,
      ic = ic, alpha = alpha, custom_penalty = custom_penalty,
      cov = cov, prec = prec, phylo = phylo,
      phylo_model = phylo_model, phylo_param = phylo_param,
      cluster = cluster, corstr = corstr, rho = rho, cluster_adjust = cluster_adjust,
      max_groups = max_groups, exact = exact, screen_k = screen_k,
      max_isis = max_isis, pair_swaps = pair_swaps, ncores = ncores,
      keep_data = keep_data, max_irls = max_irls, tol = tol
    )
    fit$bim_selected <- bim[bim$SNP %in% fit$selected, , drop = FALSE]
    if (!is.null(call)) fit$call <- call
    return(fit)
  }

  # Zero-expansion out-of-core 2-bit PLINK streaming ISIS engine
  ncores <- .check_ncores(ncores)
  cox_order <- NULL
  if (fspec$id == 7L) {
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
  } else {
    Y <- matrix(as.numeric(y), nrow = n_bed, ncol = 1L)
    y_names <- "y"
  }
  if (nrow(Y) != n_bed) stop("Length/nrow of y (", nrow(Y), ") must match .fam rows (", n_bed, ").")

  wt <- if (is.null(weights)) matrix(1.0, n_bed, 1L) else matrix(rep_len(as.numeric(weights), n_bed), n_bed, 1L)
  O <- if (is.null(offset)) matrix(0.0, n_bed, 1L) else matrix(rep_len(as.numeric(offset), n_bed), n_bed, 1L)
  if (fspec$id == 1L && fspec$link_id == 0L && is.null(offset)) O <- matrix(1e-8, n_bed, 1L)

  C_mat <- NULL
  cov_names <- character(0)
  if (!is.null(covariates)) {
    C_mat <- as.matrix(covariates)
    storage.mode(C_mat) <- "double"
    if (nrow(C_mat) != n_bed) stop("nrow(covariates) must match .fam rows (", n_bed, ").")
    cov_names <- colnames(C_mat)
    if (is.null(cov_names)) cov_names <- paste0("cov", seq_len(ncol(C_mat)))
  }

  # Handle missing phenotype (or covariate) rows cleanly
  obs_ok <- rowSums(!is.finite(Y)) == 0L
  if (!is.null(C_mat)) obs_ok <- obs_ok & (rowSums(!is.finite(C_mat)) == 0L)
  has_na <- any(!obs_ok)
  na_rows <- which(!obs_ok)
  missing_fraction <- mean(!obs_ok)
  keep_idx <- which(obs_ok) # 1-based into 1..n_bed
  n_obs <- length(keep_idx)
  if (n_obs < 5L) stop("Too few complete phenotype rows in PLINK cohort.")

  Y_fit <- Y[keep_idx, , drop = FALSE]
  wt_fit <- wt[keep_idx, , drop = FALSE]
  O_fit <- O[keep_idx, , drop = FALSE]
  C_fit <- if (!is.null(C_mat)) C_mat[keep_idx, , drop = FALSE] else NULL

  if (fspec$id == 7L) {
    cox_order <- order(Y_fit[, 1L], decreasing = TRUE)
    keep_idx <- keep_idx[cox_order]
    Y_fit <- Y_fit[cox_order, , drop = FALSE]
    wt_fit <- wt_fit[cox_order, , drop = FALSE]
    O_fit <- O_fit[cox_order, , drop = FALSE]
    if (!is.null(C_fit)) C_fit <- C_fit[cox_order, , drop = FALSE]
  }

  keep_rows_0based <- as.integer(keep_idx - 1L)
  row_map <- rep(-1L, n_bed)
  row_map[keep_idx] <- seq_len(n_obs) - 1L

  # Resolve optional mandatory SNPs in `always`
  always_snps <- integer(0)
  if (!is.null(always)) {
    if (is.character(always)) {
      always_snps <- match(always, snp_names)
      if (anyNA(always_snps)) stop("Unknown SNP names in always.")
    } else if (is.logical(always)) {
      always_snps <- which(always)
    } else {
      always_snps <- as.integer(always)
    }
    always_snps <- sort(unique(always_snps[always_snps >= 1L & always_snps <= p_bed]))
  }

  # Mandatory matrix: optional intercept + covariates + always SNPs
  mand_list <- list()
  mand_names <- character(0)
  if (intercept) {
    mand_list[[length(mand_list) + 1L]] <- matrix(1.0, n_obs, 1L)
    mand_names <- c(mand_names, "(Intercept)")
  }
  if (!is.null(C_fit)) {
    mand_list[[length(mand_list) + 1L]] <- C_fit
    mand_names <- c(mand_names, cov_names)
  }
  if (length(always_snps) > 0L) {
    X_alw <- extract_plink_cols_cpp(bed_f, n_bed, p_bed, always_snps, keep_rows_0based, TRUE)
    mand_list[[length(mand_list) + 1L]] <- X_alw
    mand_names <- c(mand_names, snp_names[always_snps])
  }
  X_mand <- if (length(mand_list) > 0L) do.call(cbind, mand_list) else matrix(0.0, n_obs, 0L)
  n_mand <- ncol(X_mand)

  # Selectable SNP mapping (1..G_sel -> 1..p_bed)
  sel_mask <- rep(TRUE, p_bed)
  if (length(always_snps) > 0L) sel_mask[always_snps] <- FALSE
  sel_snp_idx <- which(sel_mask)
  G_sel <- length(sel_snp_idx)
  sel_labels <- snp_names[sel_snp_idx]
  snp_to_sel <- integer(p_bed)
  snp_to_sel[sel_snp_idx] <- seq_len(G_sel)

  if (is.null(max_groups)) {
    max_groups <- min(G_sel, max(1L, floor((n_obs - n_mand - 2L) * 0.5)))
  }
  max_groups <- min(G_sel, max(0L, as.integer(max_groups)))

  # Pilot dispersion & NB2 theta
  if (!is.null(dispersion)) {
    phi <- as.numeric(dispersion)[1L]
  } else if (fspec$known_phi) {
    phi <- 1.0
  } else if (fspec$id == 0L && fspec$link_id == 0L) {
    yc <- Y_fit[, 1L] - O_fit[, 1L]
    s <- stats::var(yc)
    phi <- if (is.finite(s) && s > 0) max(1e-10, s) else 1.0
  } else {
    phi <- 1.0
  }
  theta <- fspec$theta
  if (fspec$id == 5L && fspec$auto_theta) {
    mu0 <- rep(max(1e-4, mean(Y_fit[, 1L])), n_obs)
    nll <- function(lt) -sum(wt_fit[, 1L] * stats::dnbinom(Y_fit[, 1L], mu = mu0, size = exp(lt), log = TRUE))
    opt <- tryCatch(stats::optimize(nll, c(-6, 10), tol = 1e-4), error = function(e) list(minimum = log(2)))
    theta <- exp(opt$minimum)
  }

  # Exact genome-wide penalty calibrated for ALL G_sel SNPs!
  pen <- select_penalty(G = G_sel, group_df = rep(1L, G_sel), n = n_obs,
                        ic = ic, alpha = alpha, nonnegative = nonnegative,
                        nu = Inf, inflation = rep(1.0, G_sel),
                        max_groups = max_groups, custom = custom_penalty)

  sk <- if (is.null(screen_k)) min(G_sel, max(120L, 4L * max_groups)) else min(G_sel, as.integer(screen_k))

  working_rw <- function(eta_mat, phi_cur) {
    Rw <- numeric(n_obs); Ww <- rep(1.0, n_obs)
    if (fspec$id == 7L) {
      e <- pmax(-25, pmin(25, as.numeric(eta_mat[, 1L])))
      ex <- as.numeric(wt_fit[, 1L]) * exp(e - max(e))
      S0 <- cumsum(ex)
      tt <- Y_fit[, 1L]; st <- Y_fit[, 2L]
      rle_t <- rle(tt); ends <- cumsum(rle_t$lengths)
      S0 <- rep(S0[ends], rle_t$lengths)
      d_by_t <- tapply(wt_fit[, 1L] * (st > 0.5), rep(seq_along(ends), rle_t$lengths), sum)
      h1_blk <- rev(cumsum(rev(as.numeric(d_by_t) / pmax(1e-30, S0[ends]))))
      h1 <- rep(h1_blk, rle_t$lengths)
      haz <- ex * h1
      Rw <- (ifelse(st > 0.5, wt_fit[, 1L], 0) - haz) / phi_cur[1L]
      Ww <- pmax(1e-10, haz) / phi_cur[1L]
    } else {
      ec <- as.numeric(eta_mat[, 1L])
      mu <- fspec$f$linkinv(ec)
      if (fspec$id == 2L) mu <- pmax(1e-8, pmin(1 - 1e-8, mu))
      if (fspec$id %in% c(1L, 3L, 4L, 5L)) mu <- pmax(1e-8, mu)
      dm <- fspec$f$mu.eta(ec)
      vm <- pmax(1e-12, fspec$f$variance(mu))
      Rw <- as.numeric(wt_fit[, 1L]) * (Y_fit[, 1L] - mu) * dm / (phi_cur[1L] * vm)
      Ww <- pmax(1e-12, as.numeric(wt_fit[, 1L]) * (dm * dm) / (phi_cur[1L] * vm))
    }
    list(R = Rw, W = Ww)
  }

  solve_plink_pool <- function(pool_snps, start_snps, phi_cur) {
    Gp <- length(pool_snps)
    Xp_snps <- if (Gp > 0L) {
      extract_plink_cols_cpp(bed_f, n_bed, p_bed, as.integer(pool_snps), keep_rows_0based, TRUE)
    } else matrix(0.0, n_obs, 0L)
    Xp <- cbind(X_mand, Xp_snps)
    g_loc <- c(rep(0L, n_mand), seq_len(Gp))
    start_loc <- match(start_snps, pool_snps)
    start_loc <- start_loc[!is.na(start_loc)]
    up_pool <- if (Gp > 0L) pen$unit_price[snp_to_sel[pool_snps]] else numeric(0)
    use_ps <- if (is.null(pair_swaps)) (Gp <= 120L) else isTRUE(pair_swaps)
    sw <- min(Gp, if (Gp <= 80L) 16L else 12L)
    res <- active_splicing_cpp(
      X_dense_or_null = Xp, sp_p = integer(0), sp_i = integer(0), sp_x = numeric(0),
      n = n_obs, p = ncol(Xp), Y = Y_fit, O = O_fit, wt = wt_fit,
      group_id = g_loc, G = Gp, fid = fspec$id, lid = fspec$link_id,
      phi = phi_cur, theta = theta, nonnegative = nonnegative,
      corr_type = 0L, rho = 0.0, cl_sizes = rep(1L, n_obs),
      unit_price = up_pool, size_cost = pen$size_cost,
      max_groups = max_groups, start_support = as.integer(start_loc),
      fixed_support = FALSE, exact_enum = FALSE,
      screen_width = sw, pair_swaps = use_ps,
      max_moves = max(30L, 4L * max_groups), max_irls = max_irls,
      tol = tol, ncores = ncores
    )
    res$global_snps <- sort(pool_snps[res$support])
    res$pool_snps <- pool_snps
    res
  }

  # Initial baseline fit (intercept + covariates + always SNPs)
  eta_cur <- O_fit
  if (n_mand > 0L) {
    base_res <- solve_plink_pool(integer(0), integer(0), phi)
    eta_cur <- base_res$eta
  }
  phi_cur <- phi
  cur_snps <- integer(0)
  best_res <- NULL

  for (isis_it in seq_len(max_isis)) {
    rw <- working_rw(eta_cur, phi_cur)
    W_pass <- if (fspec$id == 0L && fspec$link_id == 0L) as.numeric(wt_fit[, 1L]) / phi_cur[1L] else rw$W
    n_add <- max(20L, sk - length(cur_snps))
    excl_all <- unique(c(always_snps, cur_snps))

    tk <- screen_plink_topk_cpp(bed_f, n_bed, p_bed, rw$R, W_pass, row_map,
                                as.integer(excl_all), nonnegative, as.integer(n_add), ncores)
    top_out <- tk$top_snps
    top_sc <- tk$top_scores

    if (isis_it > 1L && length(top_out) > 0L &&
        (!is.null(dispersion) || fspec$id != 0L || isis_it > 2L)) {
      min_need <- 0.55 * min(pen$unit_price[snp_to_sel[top_out]])
      if (max(top_sc) < min_need) break
    }
    pool_snps <- sort(unique(c(cur_snps, top_out)))
    res <- solve_plink_pool(pool_snps, cur_snps, phi_cur)

    if (is.null(dispersion) && fspec$id == 0L && fspec$link_id == 0L) {
      df_res <- max(5L, n_obs - n_mand - length(res$global_snps))
      rss <- sum(wt_fit[, 1L] * (Y_fit[, 1L] - res$eta[, 1L])^2)
      phi_new <- max(1e-10, rss / df_res)
      if (abs(log(phi_new / phi_cur)) > 0.03) {
        phi_cur <- phi_new
        res <- solve_plink_pool(pool_snps, res$global_snps, phi_cur)
        df_res2 <- max(5L, n_obs - n_mand - length(res$global_snps))
        phi_cur <- max(1e-10, sum(wt_fit[, 1L] * (Y_fit[, 1L] - res$eta[, 1L])^2) / df_res2)
      }
    }

    best_res <- res
    eta_cur <- res$eta
    if (identical(res$global_snps, cur_snps) && isis_it >= 2L) break
    cur_snps <- res$global_snps
  }

  # Assemble sparse coefficient vector aligned to [intercept?, covariates?, all p_bed SNPs]
  n_cov <- if (!is.null(C_mat)) ncol(C_mat) else 0L
  prefix_names <- c(if (intercept) "(Intercept)", cov_names)
  n_pref <- length(prefix_names)
  p_total_work <- n_pref + p_bed
  all_col_names <- c(prefix_names, snp_names)

  # Map best_res$coefficients rows back to global indices
  pool_global_rows <- c(
    if (n_pref > 0L) seq_len(n_pref),
    if (length(always_snps) > 0L) n_pref + always_snps,
    if (length(best_res$pool_snps) > 0L) n_pref + best_res$pool_snps
  )
  b_vec <- as.numeric(best_res$coefficients[, 1L])
  nz <- which(b_vec != 0)
  B_full <- Matrix::sparseMatrix(
    i = pool_global_rows[nz], j = rep(1L, length(nz)), x = b_vec[nz],
    dims = c(p_total_work, 1L), dimnames = list(all_col_names, y_names)
  )

  # Compute full-cohort eta_final (restoring original row order / NA phenotype rows)
  eta_obs <- best_res$eta
  if (!is.null(cox_order)) {
    eta_obs <- eta_obs[order(cox_order), , drop = FALSE]
  }
  if (has_na) {
    eta_final <- matrix(NA_real_, n_bed, 1L, dimnames = list(NULL, y_names))
    eta_final[obs_ok, 1L] <- eta_obs[, 1L]
    # Predict missing phenotype rows too using selected SNPs + covariates
    sel_nz_snps <- sort(unique(c(always_snps, best_res$global_snps)))
    X_miss_parts <- list()
    b_miss <- numeric(0)
    if (intercept) {
      X_miss_parts[[length(X_miss_parts) + 1L]] <- matrix(1.0, length(na_rows), 1L)
      b_miss <- c(b_miss, as.numeric(B_full[1L, 1L]))
    }
    if (n_cov > 0L) {
      X_miss_parts[[length(X_miss_parts) + 1L]] <- C_mat[na_rows, , drop = FALSE]
      b_miss <- c(b_miss, as.numeric(B_full[(if (intercept) 2L else 1L):n_pref, 1L]))
    }
    if (length(sel_nz_snps) > 0L) {
      X_ms <- extract_plink_cols_cpp(bed_f, n_bed, p_bed, as.integer(sel_nz_snps), as.integer(na_rows - 1L), TRUE)
      X_miss_parts[[length(X_miss_parts) + 1L]] <- X_ms
      b_miss <- c(b_miss, as.numeric(B_full[n_pref + sel_nz_snps, 1L]))
    }
    if (length(X_miss_parts) > 0L) {
      eta_final[na_rows, 1L] <- O[na_rows, 1L] + as.numeric(do.call(cbind, X_miss_parts) %*% b_miss)
    }
  } else {
    eta_final <- eta_obs
    colnames(eta_final) <- y_names
  }

  mu_final <- if (fspec$id == 7L) exp(eta_final) else matrix(fspec$f$linkinv(as.numeric(eta_final)), n_bed, 1L, dimnames = list(NULL, y_names))
  supp_sel <- sort(snp_to_sel[best_res$global_snps])
  sel_rsids <- sel_labels[supp_sel]

  shrink_factor <- 1.0
  if (fspec$id == 0L && fspec$link_id == 0L && length(supp_sel) > 0L) {
    sig_ss <- sum((eta_obs[, 1L] - mean(eta_obs[, 1L]))^2) / max(1e-12, phi_cur[1L])
    if (sig_ss > length(supp_sel)) shrink_factor <- max(0.0, 1.0 - length(supp_sel) / sig_ss)
  }

  group_id_full <- c(rep(0L, n_pref), snp_to_sel)
  structure(list(
    coefficients = B_full,
    support = supp_sel,
    selected = sel_rsids,
    bim_selected = bim[best_res$global_snps, , drop = FALSE],
    support_by_response = NULL,
    selected_by_response = NULL,
    deviance = best_res$deviance,
    penalty = best_res$penalty,
    objective = best_res$objective,
    dispersion = phi_cur,
    theta = if (fspec$id == 5L) theta else NULL,
    rho = NULL,
    phylo_lambda = NULL,
    shrink_factor = shrink_factor,
    eta = eta_final,
    fitted.values = mu_final,
    family = fspec$f,
    fspec = fspec,
    ic = ic,
    alpha = alpha,
    nonnegative = nonnegative,
    grouped = TRUE,
    intercept = intercept,
    is_gls = FALSE,
    is_gee = FALSE,
    corstr = NULL,
    group_id = group_id_full,
    group_labels = sel_labels,
    group_sizes = rep(1L, G_sel),
    unit_price = pen$unit_price,
    size_cost = pen$size_cost,
    max_groups = max_groups,
    n = n_bed, n_obs = n_obs, p = n_cov + p_bed, m = 1L, G = G_sel,
    has_na = has_na, missing_fraction = missing_fraction, na_rows = na_rows,
    n_fits = best_res$n_fits,
    status = best_res$status,
    engine = "plink_isis_splicing",
    plink_prefix = pref,
    data = NULL,
    elapsed = as.numeric(proc.time()[3L] - t0),
    call = if (!is.null(call)) call else match.call()
  ), class = "autoSelect")
}
