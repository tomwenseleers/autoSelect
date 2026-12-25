#' Negative-binomial family for autoSelect
#'
#' Constructs a Negative Binomial (NB2) exponential-dispersion family with
#' variance \eqn{\mathrm{Var}(Y) = \mu + \mu^2 / \theta}. Leave
#' \code{theta = NULL} to estimate a profile-ML pilot size parameter
#' automatically.
#'
#' @param theta Positive NB2 size parameter, or \code{NULL} to estimate from
#'   a provisional pilot fit.
#' @param link Link function accepted by \code{\link[MASS]{negative.binomial}}
#'   (typically \code{"log"} or \code{"identity"}).
#' @return A tagged GLM family object for use with \code{\link{gselect}}.
#' @export
select_nb <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) {
    if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) || theta <= 0) {
      stop("theta must be a single positive finite number or NULL.")
    }
  }
  f <- MASS::negative.binomial(if (is.null(theta)) 2 else theta, link = link)
  attr(f, "as_auto_theta") <- is.null(theta)
  attr(f, "as_theta") <- if (is.null(theta)) 2 else as.numeric(theta)
  f
}

#' Joint multinomial logistic family (centred log-ratio parametrisation)
#'
#' Fits joint multi-class logistic regression with class-symmetric centred
#' log-ratio (CLR) coefficients (\eqn{\sum_{k=1}^K \beta_{jk} = 0}) via exact
#' multinomial softmax log-likelihood inside \code{\link{gselect}}. Includes a
#' gentle scale-invariant Jeffreys/Gelman separation-guard ridge (\code{ridge},
#' default \code{0.5} on the deviance scale) on selectable predictors to prevent
#' infinite coefficients and uncalibrated probabilities under complete
#' separation in small-\eqn{n} omics datasets; set \code{ridge = 0} for
#' unpenalised maximum likelihood.
#'
#' @param ridge Nonnegative separation-guard \eqn{L_2} penalty on the deviance
#'   scale applied to standardised selectable slopes (default \code{0.5}).
#' @return A tagged family object of class \code{c("select_multinom", "family")}.
#' @export
select_multinom <- function(ridge = 0.5) {
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0) {
    stop("ridge must be a single finite nonnegative number.")
  }
  f <- structure(
    list(
      family = "multinomial",
      link = "softmax",
      linkfun = function(mu) log(pmax(mu, 1e-12)),
      linkinv = function(eta) {
        if (is.matrix(eta)) {
          mx <- apply(eta, 1L, max)
          e <- exp(eta - mx)
          e / rowSums(e)
        } else {
          e <- exp(eta - max(eta))
          e / sum(e)
        }
      },
      variance = function(mu) mu * (1 - mu),
      dev.resids = function(y, mu, wt) -2 * wt * ifelse(y > 0, y * log(pmax(mu, 1e-15)), 0)
    ),
    class = c("select_multinom", "family")
  )
  attr(f, "as_ridge") <- as.numeric(ridge)
  f
}

#' Cox proportional hazards family (Breslow partial likelihood)
#'
#' Fits right-censored Cox proportional hazards regression with Breslow tie
#' handling inside \code{\link{gselect}}. Supply \code{y} as a
#' \code{survival::Surv(time, status)} object or a 2-column numeric matrix
#' \code{cbind(time, status)}.
#'
#' @return A tagged family object of class \code{c("select_cox", "family")}.
#' @export
select_cox <- function() {
  structure(
    list(
      family = "cox",
      link = "log",
      linkfun = log,
      linkinv = exp,
      variance = function(mu) mu,
      dev.resids = function(y, mu, wt) numeric(length(mu))
    ),
    class = c("select_cox", "family")
  )
}

# Internal family parser mapping any R family / special family to integer codes
# C++ family ids:
#   0 = gaussian, 1 = poisson/quasipoisson, 2 = binomial/quasibinomial,
#   3 = Gamma, 4 = inverse.gaussian, 5 = NB2, 6 = multinomial, 7 = cox
# C++ link ids:
#   0 = identity, 1 = log, 2 = logit, 3 = probit, 4 = cloglog,
#   5 = sqrt, 6 = inverse, 7 = 1/mu^2, 8 = softmax
.parse_family <- function(family) {
  if (is.character(family) && length(family) == 1L) {
    family <- switch(tolower(family),
      gaussian = stats::gaussian(),
      poisson = stats::poisson(),
      binomial = stats::binomial(),
      gamma = stats::Gamma(link = "log"),
      inverse.gaussian = stats::inverse.gaussian(),
      quasipoisson = stats::quasipoisson(),
      quasibinomial = stats::quasibinomial(),
      nb = select_nb(),
      multinomial = select_multinom(),
      cox = select_cox(),
      stop("Unknown family name: ", family)
    )
  }
  if (is.function(family)) family <- family()
  if (!inherits(family, "family")) {
    stop("Supply a GLM family object, family name, select_nb(), select_multinom(), or select_cox().")
  }
  fname <- family$family
  lname <- family$link
  auto_theta <- FALSE
  theta <- 1.0
  quasi <- FALSE

  if (inherits(family, "select_multinom") || identical(fname, "multinomial")) {
    rdg <- attr(family, "as_ridge")
    if (is.null(rdg)) rdg <- 0.5
    return(list(f = family, name = "multinomial", id = 6L, link = "softmax",
                link_id = 8L, quasi = FALSE, known_phi = TRUE,
                auto_theta = FALSE, theta = as.numeric(rdg)))
  }
  if (inherits(family, "select_cox") || identical(fname, "cox")) {
    return(list(f = family, name = "cox", id = 7L, link = "log",
                link_id = 1L, quasi = FALSE, known_phi = TRUE,
                auto_theta = FALSE, theta = 1.0))
  }
  if (grepl("^negative binomial", tolower(fname))) {
    auto_theta <- isTRUE(attr(family, "as_auto_theta"))
    if (!is.null(attr(family, "as_theta"))) {
      theta <- as.numeric(attr(family, "as_theta"))
    } else if (is.function(family$getTheta)) {
      auto_theta <- isTRUE(family$n.theta > 0)
      theta <- as.numeric(family$getTheta(TRUE))
    } else if (exists(".Theta", envir = environment(family$variance), inherits = FALSE)) {
      theta <- as.numeric(get(".Theta", envir = environment(family$variance), inherits = FALSE))
    }
    id <- 5L
    known_phi <- TRUE
  } else {
    quasi <- startsWith(fname, "quasi")
    id <- match(fname, c("gaussian", "poisson", "binomial", "Gamma", "inverse.gaussian"), 0L) - 1L
    if (fname == "quasipoisson") id <- 1L
    if (fname == "quasibinomial") id <- 2L
    if (id < 0L) stop("Unsupported family: ", fname)
    known_phi <- (!quasi) && (id %in% c(1L, 2L, 5L))
  }
  link_id <- match(lname, c("identity", "log", "logit", "probit", "cloglog",
                            "sqrt", "inverse", "1/mu^2", "softmax"), 0L) - 1L
  if (link_id < 0L) stop("Unsupported link function: ", lname)
  list(f = family, name = fname, id = id, link = lname, link_id = link_id,
       quasi = quasi, known_phi = known_phi, auto_theta = auto_theta, theta = theta)
}
