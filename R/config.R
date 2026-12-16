# Constructors and validation for sampler settings. Every setting has a
# default; unknown names are an error; nothing is read from the global
# environment.

#' @noRd
merge_defaults <- function(defaults, user, what) {
  unknown <- setdiff(names(user), names(defaults))
  if (length(unknown)) {
    stop("Unknown ", what, ": ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  utils::modifyList(defaults, user, keep.null = TRUE)
}

#' @noRd
check_scalar <- function(x, name, lower = -Inf, upper = Inf, strict_lower = FALSE) {
  ok <- is.numeric(x) && length(x) == 1 && is.finite(x) &&
    (if (strict_lower) x > lower else x >= lower) && x <= upper
  if (!ok) {
    stop(sprintf("'%s' must be a finite number %s %s%s", name,
                 if (strict_lower) ">" else ">=", lower,
                 if (is.finite(upper)) paste0(" and <= ", upper) else ""),
         call. = FALSE)
  }
}

#' @noRd
check_flag <- function(x, name) {
  if (!(is.logical(x) && length(x) == 1 && !is.na(x))) {
    stop(sprintf("'%s' must be TRUE or FALSE", name), call. = FALSE)
  }
}

#' Model hyperparameters
#'
#' Creates the hyperparameter list for `jd_mix()`. Every argument except `D`
#' has a default; unknown names are an error. The defaults assume centred and
#' scaled data, like the GE location prior (centred at 0) and the identity
#' scale of the inverse-Wishart prior.
#'
#' @param D Dimension of the data (number of columns of `y`).
#' @param ... Named values overriding the defaults:
#'   * `alpha` (1): JDir concentration (a in the paper). A vector with one
#'     value per component gives an asymmetric Dirichlet (fixed M and
#'     `gamma = 0` only).
#'   * `gamma` (1): weight repulsion of the JDir, fixed; 0 gives Dirichlet weights.
#'   * `zeta` (1): location repulsion of the GE prior, fixed; one value for
#'     every coordinate or one per coordinate. Ignored for iid locations.
#'   * `lambda` (3): rate of the shifted Poisson prior, M - 1 ~ Poisson(lambda).
#'   * `p_b` (0.5): probability of proposing a birth.
#'   * `repulsive_locations` (TRUE): GE prior per coordinate if TRUE;
#'     iid N(`mu_prior_mean`, `mu_prior_Sigma`) if FALSE.
#'   * `mu_prior_mean`, `mu_prior_Sigma` (0 and the identity): iid location prior.
#'   * `Sigma_prior_df`, `Sigma_prior_scale` (D + 2 and the identity):
#'     inverse-Wishart prior IW(df, scale) on each covariance.
#'
#' @return A list of class `jd_hyperparameters`, including `D`.
#' @export
#' @examples
#' jd_hyperparameters(D = 2, alpha = 0.5, gamma = 2, repulsive_locations = FALSE)
jd_hyperparameters <- function(D, ...) {
  if (missing(D) || !(is.numeric(D) && length(D) == 1 && D >= 1 && D == round(D))) {
    stop("'D' must be a positive whole number (the number of columns of y)", call. = FALSE)
  }
  D <- as.integer(D)
  defaults <- list(
    alpha = 1, gamma = 1, zeta = 1,
    lambda = 3, p_b = 0.5,
    repulsive_locations = TRUE,
    mu_prior_mean = rep(0, D),          # iid locations: N(0, I) for standardised data
    mu_prior_Sigma = diag(D),
    Sigma_prior_df = D + 2,             # covariances: IW(D + 2, I)
    Sigma_prior_scale = diag(D)
  )
  hp <- merge_defaults(defaults, list(...), "hyperparameter(s)")
  # alpha: one value (symmetric prior), or one value per component for an
  # asymmetric Dirichlet (fixed M and gamma = 0 only; checked in validate_setup)
  if (!is.numeric(hp$alpha) || length(hp$alpha) < 1 || any(!is.finite(hp$alpha)) ||
      any(hp$alpha <= 0)) {
    stop("'alpha' must be positive", call. = FALSE)
  }
  check_scalar(hp$gamma, "gamma", 0)
  if (!is.numeric(hp$zeta) || !(length(hp$zeta) %in% c(1, D)) || any(!is.finite(hp$zeta)) ||
      any(hp$zeta <= 0)) {
    stop("'zeta' must be positive, one value or one per coordinate", call. = FALSE)
  }
  hp$zeta <- rep_len(hp$zeta, D)
  check_scalar(hp$lambda, "lambda", 0, strict_lower = TRUE)
  check_scalar(hp$p_b, "p_b", 0, 1, strict_lower = TRUE)
  if (hp$p_b == 1) stop("'p_b' must be < 1", call. = FALSE)
  check_flag(hp$repulsive_locations, "repulsive_locations")

  # same types for every D: a vector for the mean, matrices for the covariances
  hp$mu_prior_mean <- as.numeric(hp$mu_prior_mean)
  hp$mu_prior_Sigma <- as.matrix(hp$mu_prior_Sigma)
  hp$Sigma_prior_scale <- as.matrix(hp$Sigma_prior_scale)
  if (length(hp$mu_prior_mean) != D) stop("'mu_prior_mean' must have length D = ", D, call. = FALSE)
  if (!all(dim(hp$mu_prior_Sigma) == D)) stop("'mu_prior_Sigma' must be D x D", call. = FALSE)
  if (!all(dim(hp$Sigma_prior_scale) == D)) stop("'Sigma_prior_scale' must be D x D", call. = FALSE)
  check_scalar(hp$Sigma_prior_df, "Sigma_prior_df", D - 1, strict_lower = TRUE)

  hp$D <- D
  structure(hp, class = "jd_hyperparameters")
}

#' Starting values for the sampler
#'
#' k-means with `M_a` clusters gives the allocated components; `M_na` empty
#' components are added with locations and covariances drawn from the prior.
#'
#' @param y Data matrix, N x D (a vector is treated as D = 1).
#' @param hp Hyperparameters from [jd_hyperparameters()].
#' @param M_a Number of initially allocated components.
#' @param M_na Number of initially non-allocated components.
#'
#' @return A list with elements `z`, `w`, `mu` and `Sigma`.
#' @export
#' @examples
#' y <- matrix(rnorm(40), 20, 2)
#' sv <- jd_starting_values(y, jd_hyperparameters(D = 2))
jd_starting_values <- function(y, hp, M_a = 3, M_na = 1) {
  y <- as.matrix(y)
  N <- nrow(y)
  D <- ncol(y)
  M_a <- min(M_a, N)
  km <- stats::kmeans(y, centers = M_a, nstart = 5)
  z <- as.integer(km$cluster)
  n <- tabulate(z, M_a)
  mu_na <- if (hp$repulsive_locations) {
    matrix(stats::rnorm(D * M_na, 0, 1 / sqrt(hp$zeta)), D, M_na)
  } else {
    matrix(hp$mu_prior_mean, D, M_na) +
      t(chol(hp$mu_prior_Sigma)) %*% matrix(stats::rnorm(D * M_na), D, M_na)
  }
  Sigma <- array(NA_real_, dim = c(D, D, M_a + M_na))
  for (m in seq_len(M_a)) {
    S <- if (n[m] > D) stats::cov(y[z == m, , drop = FALSE]) else hp$Sigma_prior_scale
    Sigma[, , m] <- S + 1e-6 * diag(D)
  }
  for (m in seq_len(M_na)) {
    Sigma[, , M_a + m] <- rinvwishart(hp$Sigma_prior_df, hp$Sigma_prior_scale)
  }
  list(
    z = z,
    w = rdirichlet1(c(hp$alpha + n, rep(hp$alpha, M_na))),
    mu = cbind(t(km$centers), mu_na),
    Sigma = Sigma
  )
}

#' Check that data, hyperparameters and starting values fit together
#' @noRd
validate_setup <- function(y, hp, sv, fixed_M, likelihood) {
  N <- nrow(y)
  D <- ncol(y)
  M <- length(sv$w)
  fail <- function(...) stop(..., call. = FALSE)

  if (hp$D != D) {
    fail("hyperparameters were created for D = ", hp$D, ", but y has ", D, " columns")
  }
  if (N < 1) fail("y must contain at least one observation")
  if (anyNA(y)) fail("y contains missing values")

  if (length(sv$z) != N) fail("starting allocations must have length N = ", N)
  M_a <- length(unique(sv$z))
  if (!setequal(unique(sv$z), seq_len(M_a))) {
    fail("allocated components must be labelled 1..M_a (allocated first)")
  }
  if (M < M_a) fail("fewer weights than allocated components")
  if (any(sv$w <= 0) || abs(sum(sv$w) - 1) > 1e-8) {
    fail("starting weights must be positive and sum to 1")
  }
  if (!all(dim(sv$mu) == c(D, M))) fail("starting mu must be D x M")
  if (!all(dim(sv$Sigma) == c(D, D, M))) fail("starting Sigma must be D x D x M")
  for (m in seq_len(M)) {
    if (inherits(try(chol(sv$Sigma[, , m]), silent = TRUE), "try-error")) {
      fail("starting Sigma[, , ", m, "] is not positive definite")
    }
  }
  if (length(hp$alpha) > 1) {
    if (length(hp$alpha) != M) fail("a vector alpha needs one value per component (M = ", M, ")")
    if (!fixed_M || hp$gamma != 0) {
      fail("a vector alpha (asymmetric Dirichlet) requires fixed M and gamma = 0")
    }
  }
  if (hp$repulsive_locations && likelihood &&
      any(abs(colMeans(y)) > apply(y, 2, stats::sd))) {
    warning("The GE location prior is centred at 0; consider centring/scaling y.", call. = FALSE)
  }
  invisible(TRUE)
}
