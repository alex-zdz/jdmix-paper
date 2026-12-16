# ---- 7b. marginal birth-death: allocations summed out ------------------------
#
# An alternative to birth_death() in R/blocks.R, chosen with
# jd_repulsive_options(M_method = "marginal"). birth_death() keeps the
# allocations z fixed, so a newborn component is empty and gets a weight of
# order alpha / (N + M alpha); with a large alpha the JDir prior on such a small
# weight blocks the move (acceptance about ((M + 1) alpha / (N + M alpha))^alpha).
# Here the move acts on (w, mu, Sigma) with the allocations summed out: its
# acceptance ratio uses the mixture likelihood
#   prod_i sum_k w_k N(y_i | mu_k, Sigma_k),
# so a component can be born with a sizeable weight where the data need one, and
# any component, allocated or not, can die. After an accepted move z is redrawn
# from p(z | w, mu, Sigma), which keeps the joint posterior invariant.
#
# Each attempt follows a uniform random relabelling (the target is symmetric in
# the labels). A birth appends the new component; a death removes component k,
# chosen with probability proportional to 1 / w_k. The death is the reverse of a
# birth, and its log ratio is minus the birth log ratio of that reverse move.
#
# Birth proposal: u ~ Beta(1, M), the old weights scaled by (1 - u) (Jacobian
# (1 - u)^(M - 1)). With probability 1/2, (mu*, Sigma*) come from the prior
# (GE: N(0, 1 / zeta_d) per coordinate; iid: N(m0, S0); Sigma*: the IW prior).
# Otherwise mu* = y_i + N(0, kernel_sd^2 I) at a data point y_i chosen with
# probability proportional to f(y_i)^(-power), f the current mixture density
# (points the mixture explains badly are chosen more often), and
# Sigma* ~ IW(df, (df - D - 1) Sigma_bar), centred at the mean Sigma_bar of the
# existing covariances. The prior half keeps every kind of component proposable,
# so that deaths of satellites and of broad components are not blocked.

#' Inverse-Wishart log density, IW(nu, S) as in rinvwishart()
#' @noRd
log_dinvwishart <- function(Sigma, nu, S) {
  D <- nrow(S)
  R_Sigma <- chol(Sigma)
  log_det_S <- 2 * sum(log(diag(chol(S))))
  log_det_Sigma <- 2 * sum(log(diag(R_Sigma)))
  log_multigamma <- D * (D - 1) / 4 * log(pi) + sum(lgamma(nu / 2 + (1 - seq_len(D)) / 2))
  nu / 2 * log_det_S - nu * D / 2 * log(2) - log_multigamma -
    (nu + D + 1) / 2 * log_det_Sigma - 0.5 * sum(S * chol2inv(R_Sigma))
}

#' One block of birth-death attempts on the mixture likelihood.
#' Returns list(z, w, mu, Sigma, n_birth_proposed, n_birth_accepted,
#' n_death_proposed, n_death_accepted).
#' @noRd
birth_death_marginal <- function(z, w, mu, Sigma, gamma, zeta, y, hyperparams, options,
                                likelihood = TRUE) {
  N <- nrow(y)
  D <- ncol(y)
  alpha <- hyperparams$alpha
  nu0 <- hyperparams$Sigma_prior_df
  V0 <- hyperparams$Sigma_prior_scale
  kernel_sd <- options$birth_kernel_sd
  df <- if (is.null(options$birth_df)) D + 3 else options$birth_df
  if (df <= D + 1) stop("'birth_df' must be larger than D + 1", call. = FALSE)

  # location prior: log density ratio of adding mu_new to mu, and the prior proposal
  log_location_prior_ratio <- function(mu, mu_new) {
    if (hyperparams$repulsive_locations) {
      log_r <- 0
      for (d in seq_len(D)) log_r <- log_r + ldge(c(mu[d, ], mu_new[d]), zeta[d]) - ldge(mu[d, ], zeta[d])
      log_r
    } else {
      dmvn_log(matrix(mu_new, 1), hyperparams$mu_prior_mean, chol(hyperparams$mu_prior_Sigma))
    }
  }
  draw_prior_location <- function() {
    if (hyperparams$repulsive_locations) {
      stats::rnorm(D, 0, 1 / sqrt(zeta))
    } else {
      drop(hyperparams$mu_prior_mean + t(chol(hyperparams$mu_prior_Sigma)) %*% stats::rnorm(D))
    }
  }
  log_prior_location_proposal <- function(mu_new) {
    if (hyperparams$repulsive_locations) {
      sum(stats::dnorm(mu_new, 0, 1 / sqrt(zeta), log = TRUE))
    } else {
      dmvn_log(matrix(mu_new, 1), hyperparams$mu_prior_mean, chol(hyperparams$mu_prior_Sigma))
    }
  }

  # birth proposal; Sigma_others and log_f (per-point log mixture density): the state the
  # birth starts from
  log_point_probabilities <- function(log_f) {
    log_p <- -options$targeting_power * log_f
    log_p - logsumexp(log_p)
  }
  draw_birth <- function(M, Sigma_others, log_f) {
    u <- stats::rbeta(1, 1, M)
    if (stats::runif(1) < 0.5) {
      return(list(u = u, mu = draw_prior_location(), Sigma = rinvwishart(nu0, V0)))
    }
    i <- sample.int(N, 1, prob = exp(log_point_probabilities(log_f)))
    Sigma_bar <- apply(Sigma_others, 1:2, mean)
    mu_new <- y[i, ] + kernel_sd * stats::rnorm(D)
    list(u = u, mu = mu_new, Sigma = rinvwishart(df, (df - D - 1) * Sigma_bar))
  }
  log_birth_density <- function(birth, M, Sigma_others, log_f) {
    log_prior_part <- log_prior_location_proposal(birth$mu) + log_dinvwishart(birth$Sigma, nu0, V0)
    log_u <- stats::dbeta(birth$u, 1, M, log = TRUE)
    log_kernel <- -0.5 * colSums((t(y) - birth$mu)^2) / kernel_sd^2 - D * log(kernel_sd) -
      D / 2 * log(2 * pi)
    log_location <- logsumexp(log_point_probabilities(log_f) + log_kernel)
    Sigma_bar <- apply(Sigma_others, 1:2, mean)
    log_data_part <- log_location + log_dinvwishart(birth$Sigma, df, (df - D - 1) * Sigma_bar)
    log_u + log(0.5) + logsumexp(c(log_prior_part, log_data_part))
  }
  # log of (M + 1) times the probability that a death picks the newborn (last in w_new)
  log_death_choice <- function(w_new) {
    log(length(w_new)) - log(w_new[length(w_new)]) - log(sum(1 / w_new))
  }
  # log acceptance ratio of a birth from (w, mu, Sigma) with M components
  log_birth_ratio <- function(birth, w, mu, Sigma, log_f) {
    M <- length(w)
    u <- birth$u
    w_new <- c(w * (1 - u), u)
    log_r <- log(hyperparams$lambda) - log(M) +                            # prior on M
      ldjdir(w_new, alpha, gamma) - ldjdir(w, alpha, gamma) +               # JDir prior
      log_location_prior_ratio(mu, birth$mu) +                              # location prior
      log_dinvwishart(birth$Sigma, nu0, V0) +                               # covariance prior
      log(1 - hyperparams$p_b) - (if (M == 1) 0 else log(hyperparams$p_b)) +   # move types
      log_death_choice(w_new) -                                             # which death
      log_birth_density(birth, M, Sigma, log_f) +                           # birth proposal
      (M - 1) * log1p(-u)                                                   # Jacobian
    if (likelihood) {                                                       # mixture likelihood
      new_part <- log(u) + dmvn_log(y, birth$mu, chol(birth$Sigma))
      old_part <- log1p(-u) + log_f
      log_r <- log_r + sum(pmax(old_part, new_part) + log1p(exp(-abs(old_part - new_part)))) -
        sum(log_f)
    }
    log_r
  }

  log_density <- matrix(NA_real_, N, length(w))
  for (m in seq_along(w)) log_density[, m] <- dmvn_log(y, mu[, m], chol(Sigma[, , m]))
  n_birth_proposed <- 0; n_birth_accepted <- 0
  n_death_proposed <- 0; n_death_accepted <- 0

  for (attempt in seq_len(options$M_n_rep)) {
    # uniform random relabelling
    M <- length(w)
    perm <- sample.int(M)
    w <- w[perm]
    mu <- mu[, perm, drop = FALSE]
    Sigma <- Sigma[, , perm, drop = FALSE]
    log_density <- log_density[, perm, drop = FALSE]
    z <- order(perm)[z]
    log_f <- row_logsumexp(log_density + rep(log(w), each = N))

    if (M == 1 || stats::runif(1) < hyperparams$p_b) {
      n_birth_proposed <- n_birth_proposed + 1
      birth <- draw_birth(M, Sigma, log_f)
      if (birth$u <= 0 || birth$u >= 1) next
      log_r <- log_birth_ratio(birth, w, mu, Sigma, log_f)
      if (is.finite(log_r) && log(stats::runif(1)) < log_r) {
        n_birth_accepted <- n_birth_accepted + 1
        w <- c(w * (1 - birth$u), birth$u)
        mu <- cbind(mu, birth$mu, deparse.level = 0)
        Sigma <- array_append(Sigma, birth$Sigma)
        log_density <- cbind(log_density, dmvn_log(y, birth$mu, chol(birth$Sigma)),
                             deparse.level = 0)
      }
    } else {
      n_death_proposed <- n_death_proposed + 1
      k <- sample.int(M, 1, prob = 1 / w)
      w_reduced <- w[-k] / (1 - w[k])
      log_density_reduced <- log_density[, -k, drop = FALSE]
      log_f_reduced <- row_logsumexp(log_density_reduced + rep(log(w_reduced), each = N))
      birth <- list(u = w[k], mu = mu[, k], Sigma = Sigma[, , k])
      log_r <- -log_birth_ratio(birth, w_reduced, mu[, -k, drop = FALSE],
                                Sigma[, , -k, drop = FALSE], log_f_reduced)
      if (is.finite(log_r) && log(stats::runif(1)) < log_r) {
        n_death_accepted <- n_death_accepted + 1
        w <- w_reduced
        mu <- mu[, -k, drop = FALSE]
        Sigma <- Sigma[, , -k, drop = FALSE]
        log_density <- log_density_reduced
      }
    }
  }

  # a changed M leaves z out of date: redraw it given the new components
  if (n_birth_accepted + n_death_accepted > 0) {
    z <- draw_allocations(w, mu, Sigma, y, likelihood)
  }
  list(z = z, w = w, mu = mu, Sigma = Sigma,
       n_birth_proposed = n_birth_proposed, n_birth_accepted = n_birth_accepted,
       n_death_proposed = n_death_proposed, n_death_accepted = n_death_accepted)
}
