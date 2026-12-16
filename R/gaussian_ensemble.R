#' The Gaussian ensemble
#'
#' Normalising constant, log density and exact draws of the Gaussian ensemble GE(zeta, M)
#' on R^M (Cremaschi et al., 2024), used as the repulsive prior on each
#' coordinate of the component means:
#' \deqn{p(x) = G^{-1} \prod_{m=1}^M e^{-\zeta x_m^2 / 2} \prod_{i < j} |x_i - x_j|^{\zeta},}
#' \deqn{G = \zeta^{-M/2 - \zeta M (M - 1)/4} (2\pi)^{M/2}
#'   \prod_{j=0}^{M-1} \frac{\Gamma(1 + (j + 1)\zeta / 2)}{\Gamma(1 + \zeta / 2)}.}
#'
#' @param M Number of points.
#' @param zeta Repulsion parameter, `zeta > 0`.
#' @param x Numeric vector of M points.
#' @param n Number of draws.
#'
#' @return `log_G_ge()`: the log normalising constant. `ldge()`: the log
#'   density at `x`. `rge()`: an `n` x `M` matrix of exact draws, one per row.
#'
#' @details `rge()` draws exactly, by the tridiagonal (Dumitriu-Edelman)
#'   representation of the beta-Hermite ensemble: with \eqn{T} symmetric
#'   tridiagonal with \eqn{T_{ii} \sim N(0, 2)} and
#'   \eqn{T_{i+1,i} \sim \chi_{\zeta(M - i)}}, the eigenvalues of
#'   \eqn{T / \sqrt 2} follow the beta-Hermite ensemble with
#'   \eqn{\beta = \zeta}, and divided by \eqn{\sqrt\zeta} they follow GE. Each
#'   draw is randomly permuted.
#'
#' @name gaussian_ensemble
#' @examples
#' log_G_ge(3, zeta = 1)
#' ldge(c(-1, 0, 1), zeta = 1)
#' x <- rge(100, M = 3, zeta = 1)
NULL

#' @rdname gaussian_ensemble
#' @export
log_G_ge <- function(M, zeta) {
  j <- 0:(M - 1)
  (-M / 2 - zeta * M * (M - 1) / 4) * log(zeta) + M / 2 * log(2 * pi) +
    sum(lgamma(1 + (j + 1) * zeta / 2) - lgamma(1 + zeta / 2))
}

#' @rdname gaussian_ensemble
#' @export
ldge <- function(x, zeta) {
  -zeta / 2 * sum(x^2) + zeta * log_pwd(x) - log_G_ge(length(x), zeta)
}

#' @rdname gaussian_ensemble
#' @export
rge <- function(n, M, zeta) {
  check_scalar(n, "n", 1)
  check_scalar(M, "M", 1)
  check_scalar(zeta, "zeta", 0, strict_lower = TRUE)
  draws <- matrix(NA_real_, nrow = n, ncol = M)
  for (s in seq_len(n)) {
    T_matrix <- matrix(0, M, M)
    for (i in seq_len(M)) {
      T_matrix[i, i] <- stats::rnorm(1, mean = 0, sd = sqrt(2))
    }
    for (i in seq_len(M - 1)) {
      off_diagonal <- sqrt(stats::rchisq(1, df = zeta * (M - i)))
      T_matrix[i + 1, i] <- off_diagonal
      T_matrix[i, i + 1] <- off_diagonal
    }
    hermite <- eigen(T_matrix / sqrt(2), symmetric = TRUE, only.values = TRUE)$values
    locations <- hermite / sqrt(zeta)                  # rescale to the paper's GE
    draws[s, ] <- locations[sample.int(M)]             # random labelling
  }
  draws
}
