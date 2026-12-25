#' @keywords internal
#' @useDynLib autoSelect, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom Matrix Matrix sparseMatrix crossprod tcrossprod colSums rowSums
#' @importFrom stats gaussian poisson binomial Gamma inverse.gaussian
#'   quasipoisson quasibinomial model.matrix model.response model.offset
#'   model.weights terms delete.response qchisq pchisq qf pf pbeta pnorm
#'   qnorm qt p.adjust rbinom rnorm optimize dnbinom var sd coef fitted
#'   predict residuals
"_PACKAGE"

.default_ncores <- function() {
  n <- suppressWarnings(tryCatch(parallel::detectCores(logical = FALSE),
                                 error = function(e) 1L))
  if (is.na(n) || n < 1L) {
    n <- suppressWarnings(tryCatch(parallel::detectCores(), error = function(e) 1L))
  }
  if (is.na(n) || n < 1L) return(1L)
  k <- max(1L, as.integer(n))
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))) k <- min(k, 2L)
  k
}

.check_ncores <- function(ncores) {
  if (is.null(ncores)) return(.default_ncores())
  if (!is.numeric(ncores) || length(ncores) != 1L || !is.finite(ncores) ||
      ncores < 1 || ncores != floor(ncores)) {
    stop("ncores must be a positive integer.")
  }
  as.integer(ncores)
}
