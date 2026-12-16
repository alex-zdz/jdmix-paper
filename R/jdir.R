#' The Jacobi-Dirichlet distribution
#'
#' Normalising constant, log density and exact draws for the
#' Jacobi-Dirichlet distribution JDir(alpha, gamma, M) on the (M - 1)-simplex,
#' \deqn{p(w) = Z^{-1} \prod_{m=1}^M w_m^{\alpha - 1} \prod_{i < j} |w_i - w_j|^{2\gamma},}
#' where all M weights enter the Vandermonde term and
#' \deqn{Z = \frac{\prod_{j=0}^{M-1} \Gamma(\alpha + j\gamma) \prod_{k=1}^{M} \Gamma(1 + k\gamma)}
#'   {\Gamma(1 + \gamma)^M \, \Gamma(M\alpha + \gamma M (M - 1))}.}
#' Setting `gamma = 0` gives the symmetric Dirichlet(alpha) distribution.
#'
#' @param M Number of weights (the functions take M directly, with no M - 1 offset).
#' @param alpha Concentration parameter, `alpha > 0`.
#' @param gamma Repulsion parameter, `gamma >= 0`.
#' @param w A point on the simplex: positive weights summing to one.
#' @param n Number of draws.
#'
#' @return `log_Z_jdir()`: the log normalising constant. `ldjdir()`: the log
#'   density at `w`. `rjdir()`: an `n` x `M` matrix of exact draws, one per
#'   row.
#'
#' @details `rjdir()` draws exactly, by the tridiagonal (Dumitriu-Edelman)
#'   representation of the beta-Laguerre ensemble: with \eqn{B} lower
#'   bidiagonal with independent entries
#'   \eqn{B_{ii} \sim \chi_{2\alpha + 2\gamma(M - i)}} and
#'   \eqn{B_{i+1,i} \sim \chi_{2\gamma(M - i)}}, the eigenvalues of
#'   \eqn{BB^\top / 2} follow the Selberg Gamma distribution, and divided by
#'   their sum they follow JDir. The eigenvalues come out sorted, so each draw is
#'   randomly permuted. With `gamma = 0` this is the Gamma construction of the
#'   Dirichlet.
#'
#' @name jdir
#' @examples
#' log_Z_jdir(3, alpha = 1, gamma = 1)
#' ldjdir(c(0.2, 0.3, 0.5), alpha = 1, gamma = 1)
#' w <- rjdir(100, M = 3, alpha = 1, gamma = 1)
NULL

#' @rdname jdir
#' @export
log_Z_jdir <- function(M, alpha, gamma) {
  if (M <= 1) return(0)
  j <- 0:(M - 1)
  k <- 1:M
  sum(lgamma(alpha + j * gamma)) + sum(lgamma(1 + k * gamma)) -
    M * lgamma(1 + gamma) - lgamma(M * alpha + gamma * M * (M - 1))
}

#' @rdname jdir
#' @export
ldjdir <- function(w, alpha, gamma) {
  M <- length(w)
  if (M <= 1) return(0)
  rep_term <- if (gamma > 0) 2 * gamma * log_pwd(w) else 0
  (alpha - 1) * sum(log(w)) + rep_term - log_Z_jdir(M, alpha, gamma)
}

#' @rdname jdir
#' @export
rjdir <- function(n, M, alpha, gamma) {
  check_scalar(n, "n", 1)
  check_scalar(M, "M", 1)
  check_scalar(alpha, "alpha", 0, strict_lower = TRUE)
  check_scalar(gamma, "gamma", 0)
  draws <- matrix(NA_real_, nrow = n, ncol = M)
  for (s in seq_len(n)) {
    B <- matrix(0, M, M)
    for (i in seq_len(M)) {
      B[i, i] <- sqrt(stats::rchisq(1, df = 2 * alpha + 2 * gamma * (M - i)))
    }
    for (i in seq_len(M - 1)) {
      B[i + 1, i] <- sqrt(stats::rchisq(1, df = 2 * gamma * (M - i)))
    }
    selberg_gamma <- svd(B, nu = 0, nv = 0)$d^2 / 2    # eigenvalues of B B' / 2
    weights <- selberg_gamma / sum(selberg_gamma)
    draws[s, ] <- weights[sample.int(M)]               # random labelling
  }
  draws
}
