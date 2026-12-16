# Building blocks of the sampler. Each block takes exactly the quantities its
# full conditional depends on, and returns the updated parameter.
#
# Parameters (as used throughout):
#   z      allocations, integer vector of length N; allocated components are
#          labelled 1..M_a, empty components come after them
#   w      weights, length M
#   mu     locations, D x M matrix (one column per component)
#   Sigma  covariances, D x D x M array
#   gamma  weight repulsion (0: Dirichlet weights)
#   zeta   location repulsion, length D
# M is always length(w). `hyperparams` is the output of jd_hyperparameters().
#
# Return values: a single parameter, except for
#   * the random-walk location update (update_mu_ge), which also returns the
#     number of accepted moves, used to tune its step sizes;
#   * update_mu_ge_conjugate(), which also returns the numbers of accepted and
#     proposed moves;
#   * reorder_components() and birth_death(), which change several parameters.

# ---- 1. allocations --------------------------------------------------------

#' Draw z_i from p(z_i = m | ...) proportional to w_m N(y_i | mu_m, Sigma_m)
#' (w_m alone when the likelihood is off). Returns z.
#' @noRd
draw_allocations <- function(w, mu, Sigma, y, likelihood = TRUE) {
  N <- nrow(y)
  M <- length(w)
  L <- matrix(rep(log(w), each = N), N, M)          # row i: log w_1, ..., log w_M
  if (likelihood) {
    for (m in seq_len(M)) {
      L[, m] <- L[, m] + dmvn_log(y, mu[, m], chol(Sigma[, , m]))
    }
  }
  P <- exp(L - row_logsumexp(L))                     # allocation probabilities; rows sum to 1
  cumP <- P %*% upper.tri(diag(M), diag = TRUE)      # cumulative probabilities per row
  pmin(rowSums(cumP < stats::runif(N)) + 1L, M)     # inverse-CDF draw per observation
}

#' Permute components so that allocated ones come first (order kept within
#' each group) and relabel z accordingly. A valid move because the target is
#' symmetric in the component labels. Returns list(z, w, mu, Sigma).
#' @noRd
reorder_components <- function(z, w, mu, Sigma) {
  n <- tabulate(z, length(w))
  perm <- c(which(n > 0), which(n == 0))
  list(z = order(perm)[z],
       perm = perm,
       w = w[perm],
       mu = mu[, perm, drop = FALSE],
       Sigma = Sigma[, , perm, drop = FALSE])
}

# ---- 2. covariances ----------------------------------------------------------

#' Sigma_m | z, mu, y ~ IW(nu0 + n_m, V0 + sum (y_i - mu_m)(y_i - mu_m)');
#' prior draw for empty components or when the likelihood is off. Returns Sigma.
#' @noRd
update_sigma <- function(Sigma, z, mu, y, hyperparams, likelihood = TRUE) {
  nu0 <- hyperparams$Sigma_prior_df
  V0 <- hyperparams$Sigma_prior_scale
  n <- tabulate(z, dim(Sigma)[3])
  for (m in seq_len(dim(Sigma)[3])) {
    if (likelihood && n[m] > 0) {
      centred <- sweep(y[z == m, , drop = FALSE], 2, mu[, m])
      Sigma[, , m] <- rinvwishart(nu0 + n[m], V0 + crossprod(centred))
    } else {
      Sigma[, , m] <- rinvwishart(nu0, V0)
    }
  }
  Sigma
}

# ---- 3. locations ------------------------------------------------------------

#' Log-likelihood of a component's data at mean vector m_vec, up to terms that
#' do not depend on the mean. P = Sigma^{-1}, s = sum of the component's y.
#' @noRd
loglik_mean <- function(m_vec, P, s, n, likelihood = TRUE) {
  if (n == 0 || !likelihood) return(0)
  -0.5 * (n * drop(crossprod(m_vec, P %*% m_vec)) - 2 * drop(crossprod(m_vec, P %*% s)))
}

#' GE locations: mu | z, Sigma, zeta, y by coordinate-wise random-walk MH,
#' components in turn, with the current-state density computed at the time of
#' each update. The step for coordinate d of component m is
#' step_scale[d] * 2.4 / sqrt(p_md), with p_md = n_m (Sigma_m^-1)_dd + zeta_d
#' the precision of the normal part of its conditional, so that allocated
#' components (narrow conditionals) and empty ones (width about 1/sqrt(zeta_d))
#' each get a step of their own size. step_scale has length D and is tuned
#' during burn-in.
#' Returns list(mu, accepted), accepted = number of accepted moves per dimension.
#' @noRd
update_mu_ge <- function(mu, z, Sigma, zeta, y, step_scale, likelihood = TRUE) {
  D <- nrow(mu)
  M <- ncol(mu)
  n <- tabulate(z, M)

  # per component: precision matrix and sum of its data
  Prec <- array(NA_real_, dim = c(D, D, M))
  S_y <- matrix(0, D, M)
  for (m in seq_len(M)) {
    Prec[, , m] <- chol2inv(chol(Sigma[, , m]))
    if (n[m] > 0) S_y[, m] <- colSums(y[z == m, , drop = FALSE])
  }
  ll <- vapply(seq_len(M), function(m) loglik_mean(mu[, m], Prec[, , m], S_y[, m], n[m], likelihood), 0)

  accepted <- numeric(D)
  for (d in seq_len(D)) {
    for (m in seq_len(M)) {
      cur <- mu[d, m]
      others <- mu[d, -m]
      log_cur <- -zeta[d] / 2 * cur^2 + zeta[d] * sum(log(abs(cur - others))) + ll[m]
      precision_md <- zeta[d] + (if (likelihood) n[m] * Prec[d, d, m] else 0)
      step <- step_scale[d] * 2.4 / sqrt(precision_md)
      prop <- cur + stats::rnorm(1, 0, step)
      mu_prop <- mu[, m]
      mu_prop[d] <- prop
      ll_prop <- loglik_mean(mu_prop, Prec[, , m], S_y[, m], n[m], likelihood)
      log_prop <- -zeta[d] / 2 * prop^2 + zeta[d] * sum(log(abs(prop - others))) + ll_prop
      if (log(stats::runif(1)) < log_prop - log_cur) {
        mu[d, m] <- prop
        ll[m] <- ll_prop
        accepted[d] <- accepted[d] + 1
      }
    }
  }
  list(mu = mu, accepted = accepted)
}

#' GE locations: MH step with the conjugate normal proposal.
#'
#' The conditional of the locations is
#'   pi(mu) prop. to prod_m N(mu_m | c_m, V_m) * prod_d |Delta(mu_d)|^zeta_d,
#' V_m = (n_m Sigma_m^-1 + diag(zeta))^-1, c_m = V_m Sigma_m^-1 (sum of the
#' component's y): the likelihood and the Gaussian factor of the GE prior give
#' the normal part. Proposing from the normal part leaves only the Vandermonde
#' factors in the acceptance ratio. For an empty component (or with the
#' likelihood off) c_m = 0 and V_m = diag(1 / zeta), the birth proposal.
#'
#' Each component in turn: mu_m ~ N(c_m, V_m), accepted with the Vandermonde
#' terms of the pairs involving m.
#' Returns list(mu, accepted, proposed).
#' @noRd
update_mu_ge_conjugate <- function(mu, z, Sigma, zeta, y, likelihood = TRUE) {
  D <- nrow(mu)
  M <- ncol(mu)
  n <- tabulate(z, M)

  # normal part of each component's conditional: centre c_m and Cholesky factor of V_m
  centres <- matrix(0, D, M)
  chol_V <- array(NA_real_, dim = c(D, D, M))
  for (m in seq_len(M)) {
    prec_lik <- chol2inv(chol(Sigma[, , m]))
    if (likelihood && n[m] > 0) {
      sum_y <- colSums(y[z == m, , drop = FALSE])
      V <- chol2inv(chol(n[m] * prec_lik + diag(zeta, D)))
      centres[, m] <- V %*% prec_lik %*% sum_y
    } else {
      V <- diag(1 / zeta, D)
    }
    chol_V[, , m] <- chol(V)                      # upper triangular, t(R) %*% R = V
  }

  accepted <- 0
  proposed <- 0
  for (m in seq_len(M)) {
    mu_prop <- centres[, m] + drop(stats::rnorm(D) %*% chol_V[, , m])
    log_r <- 0
    for (d in seq_len(D)) {
      others <- mu[d, -m]
      log_r <- log_r + zeta[d] * (sum(log(abs(mu_prop[d] - others))) -
                                    sum(log(abs(mu[d, m] - others))))
    }
    if (is.nan(log_r)) log_r <- -Inf
    proposed <- proposed + 1
    if (log(stats::runif(1)) < log_r) {
      mu[, m] <- mu_prop
      accepted <- accepted + 1
    }
  }
  list(mu = mu, accepted = accepted, proposed = proposed)
}

#' iid N(m0, S0) locations: mu_m | z, Sigma, y by a conjugate normal draw for
#' each component. Returns mu.
#' @noRd
update_mu_iid <- function(mu, z, Sigma, y, hyperparams, likelihood = TRUE) {
  D <- nrow(mu)
  M <- ncol(mu)
  n <- tabulate(z, M)
  m0 <- hyperparams$mu_prior_mean
  S0_inv <- chol2inv(chol(hyperparams$mu_prior_Sigma))
  for (m in seq_len(M)) {
    P <- chol2inv(chol(Sigma[, , m]))
    s_y <- if (n[m] > 0) colSums(y[z == m, , drop = FALSE]) else numeric(D)
    lik_prec <- if (likelihood) n[m] * P else matrix(0, D, D)
    lik_lin <- if (likelihood) P %*% s_y else numeric(D)
    post_cov <- chol2inv(chol(S0_inv + lik_prec))
    post_mean <- post_cov %*% (S0_inv %*% m0 + lik_lin)
    mu[, m] <- drop(post_mean + t(chol(post_cov)) %*% stats::rnorm(D))
  }
  mu
}

# ---- 4. weights --------------------------------------------------------------

#' w | z, gamma: independence MH with the Dirichlet(alpha + n) proposal; the
#' acceptance ratio reduces to the ratio of the repulsion terms. The step is
#' repeated n_rep times (n_rep = 1: a single step). Returns w.
#' The bump sampler, update_weights_bump(), is in R/weights_bump.R.
#' @noRd
update_weights <- function(w, z, gamma, hyperparams, n_rep = 1) {
  if (length(w) < 2) return(w)
  n <- tabulate(z, length(w))
  for (rep in seq_len(n_rep)) {
    w_prop <- rdirichlet1(hyperparams$alpha + n)
    log_r <- if (gamma > 0) 2 * gamma * (log_pwd(w_prop) - log_pwd(w)) else 0
    if (log(stats::runif(1)) < log_r) w <- w_prop
  }
  w
}

# ---- 5. birth-death ----------------------------------------------------------
#
# Birth: a new non-allocated component with weight u ~ Beta(alpha, M alpha + N),
# the Dirichlet full conditional of an empty component's weight; the existing
# weights are scaled by (1 - u), so their spacing is kept (Richardson and Green,
# 1997); the new location from N(0, 1/zeta_d) per coordinate (GE) or N(m0, S0)
# (iid); the new covariance from its IW prior. Death: a uniformly chosen
# non-allocated component k is removed and the remaining weights are divided by
# (1 - w_k). The death is the reverse of a birth, and its log ratio is minus the
# birth log ratio of that reverse move, so the pair is exactly balanced.
# n is the vector of component counts, tabulate(z, M).

#' Random part of a birth. Returns list(u, w_new, mu_new, Sigma_new).
#' @noRd
propose_birth <- function(n, w, zeta, hyperparams) {
  D <- hyperparams$D
  u <- stats::rbeta(1, hyperparams$alpha, hyperparams$alpha * length(w) + sum(n))
  w_new <- c(w * (1 - u), u)
  if (hyperparams$repulsive_locations) {
    mu_new <- stats::rnorm(D, 0, 1 / sqrt(zeta))
  } else {
    mu_new <- drop(hyperparams$mu_prior_mean + t(chol(hyperparams$mu_prior_Sigma)) %*% stats::rnorm(D))
  }
  Sigma_new <- rinvwishart(hyperparams$Sigma_prior_df, hyperparams$Sigma_prior_scale)
  list(u = u, w_new = w_new, mu_new = mu_new, Sigma_new = Sigma_new)
}

#' Weights-and-M part of the log birth ratio: from weights w (counts n) to
#' w_new = c(w * (1 - u), u). Shared by the birth and, negated, the death.
#' @noRd
log_ratio_birth_weights <- function(n, w, u, w_new, gamma, hyperparams) {
  M <- length(w)
  M_na <- sum(n == 0)
  N <- sum(n)
  alpha <- hyperparams$alpha
  log(hyperparams$lambda) - log(M) +                                  # prior on M
    log(M + 1) - log(M_na + 1) +                                      # counting factor
    log_Z_jdir(M, alpha, gamma) - log_Z_jdir(M + 1, alpha, gamma) +   # JDir normalising constants
    (alpha - 1) * (M * log1p(-u) + log(u)) +                          # Dirichlet part of the JDir prior
    (if (gamma > 0) 2 * gamma * (log_pwd(w_new) - log_pwd(w)) else 0) +   # Vandermonde part
    N * log1p(-u) -                                                   # allocations: prod w^n gains (1 - u)^N
    stats::dbeta(u, alpha, alpha * M + N, log = TRUE) +               # proposal of u
    (M - 1) * log1p(-u) +                                             # Jacobian of the rescaling
    log(1 - hyperparams$p_b) - (if (M_na == 0) 0 else log(hyperparams$p_b))   # move-type probabilities
}

#' Log acceptance ratio of a birth, given the proposal
#' @noRd
log_ratio_birth <- function(n, w, mu, gamma, zeta, proposal, hyperparams) {
  M <- length(w)
  log_r <- log_ratio_birth_weights(n, w, proposal$u, proposal$w_new, gamma, hyperparams)
  if (hyperparams$repulsive_locations) {
    for (d in seq_len(nrow(mu))) {
      log_r <- log_r + log_G_ge(M, zeta[d]) - log_G_ge(M + 1, zeta[d]) +
        zeta[d] * sum(log(abs(proposal$mu_new[d] - mu[d, ]))) +
        0.5 * (log(2 * pi) - log(zeta[d]))
    }
  }
  log_r
}

#' Random part of a death: a non-allocated component k, and the remaining
#' weights renormalised. Returns list(k, u, w_new).
#' @noRd
propose_death <- function(n, w, hyperparams) {
  M_a <- sum(n > 0)
  M_na <- length(n) - M_a
  k <- M_a + sample.int(M_na, 1)
  list(k = k, u = w[k], w_new = w[-k] / (1 - w[k]))
}

#' Log acceptance ratio of a death, given the proposal: minus the log ratio of
#' the birth that would add component k back.
#' @noRd
log_ratio_death <- function(n, w, mu, gamma, zeta, proposal, hyperparams) {
  M <- length(w)
  k <- proposal$k
  keep <- seq_len(M)[-k]
  log_r <- -log_ratio_birth_weights(n[keep], proposal$w_new, proposal$u, c(w[keep], w[k]),
                                    gamma, hyperparams)
  if (hyperparams$repulsive_locations) {
    for (d in seq_len(nrow(mu))) {
      log_r <- log_r + log_G_ge(M, zeta[d]) - log_G_ge(M - 1, zeta[d]) -
        zeta[d] * sum(log(abs(mu[d, k] - mu[d, keep]))) +
        0.5 * (log(zeta[d]) - log(2 * pi))
    }
  }
  log_r
}

#' One birth-or-death step on the non-allocated components.
#' Returns list(w, mu, Sigma, type, accepted); z is unchanged.
#' @noRd
birth_death <- function(z, w, mu, Sigma, gamma, zeta, hyperparams) {
  n <- tabulate(z, length(w))
  M_na <- sum(n == 0)
  is_birth <- if (M_na == 0) TRUE else stats::runif(1) < hyperparams$p_b

  if (is_birth) {
    proposal <- propose_birth(n, w, zeta, hyperparams)
    log_r <- log_ratio_birth(n, w, mu, gamma, zeta, proposal, hyperparams)
    accepted <- is.finite(log_r) && log(stats::runif(1)) < log_r
    if (accepted) {
      w <- proposal$w_new
      mu <- cbind(mu, proposal$mu_new, deparse.level = 0)   # newborn appended last
      Sigma <- array_append(Sigma, proposal$Sigma_new)
    }
  } else {
    proposal <- propose_death(n, w, hyperparams)
    log_r <- log_ratio_death(n, w, mu, gamma, zeta, proposal, hyperparams)
    accepted <- is.finite(log_r) && log(stats::runif(1)) < log_r
    if (accepted) {
      keep <- seq_along(w)[-proposal$k]
      w <- proposal$w_new
      mu <- mu[, keep, drop = FALSE]
      Sigma <- Sigma[, , keep, drop = FALSE]
    }
  }
  list(w = w, mu = mu, Sigma = Sigma, type = if (is_birth) "birth" else "death", accepted = accepted)
}
