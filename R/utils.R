# Small numerical helpers used across the package. Internal; base R only.

#' Log-sum-exp of a numeric vector
#' @noRd
logsumexp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

#' Row-wise log-sum-exp of a matrix
#' @noRd
row_logsumexp <- function(L) {
  m <- L[cbind(seq_len(nrow(L)), max.col(L, ties.method = "first"))] # faster than m <- apply(L, 1, max), finds the max in each row
  m + log(rowSums(exp(L - m)))
}

#' Sum of log absolute pairwise differences, sum_{i<j} log|x_i - x_j|
#'
#' Returns 0 for fewer than two elements and -Inf if two elements tie.
#' @noRd
log_pwd <- function(x) {
  if (length(x) < 2) return(0)
  sum(log(as.numeric(stats::dist(x))))
}

#' Dirichlet draw that is stable for small shape parameters
#'
#' Uses G = G' * U^(1/a) with G' ~ Gamma(a + 1), on the log scale.
#' @noRd
rdirichlet1 <- function(alpha) {
  lg <- log(stats::rgamma(length(alpha), shape = alpha + 1)) +
    log(stats::runif(length(alpha))) / alpha
  exp(lg - logsumexp(lg))
}

#' Inverse-Wishart draw
#'
#' Sigma ~ IW(nu, S) with density proportional to
#' |Sigma|^{-(nu + D + 1)/2} exp(-tr(S Sigma^{-1}) / 2); mean S / (nu - D - 1).
#' @noRd
rinvwishart <- function(nu, S) {
  W <- stats::rWishart(1, df = nu, Sigma = chol2inv(chol(S)))[, , 1]
  chol2inv(chol(as.matrix(W)))
}

#' Multivariate normal log density for the rows of Y (N x D)
#'
#' R is the upper Cholesky factor of Sigma (Sigma = R'R).
#' @noRd
dmvn_log <- function(Y, mu, R) {
  Z <- backsolve(R, t(Y) - mu, transpose = TRUE)
  -0.5 * colSums(Z^2) - sum(log(diag(R))) - 0.5 * ncol(Y) * log(2 * pi)
}

#' Append a D x D matrix to a D x D x M array
#' @noRd
array_append <- function(A, S) {
  D <- dim(A)[1]
  array(c(A, S), dim = c(D, D, dim(A)[3] + 1))
}
