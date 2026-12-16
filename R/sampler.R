# jd_mix() keeps every parameter in its own variable and calls the building
# blocks in R/blocks.R in the order of one sweep: allocations (with
# relabelling), covariances, locations, weights, birth-death (R/blocks.R, or
# R/birth_death_marginal.R with M_method = "marginal"). It also tunes the
# random-walk step sizes of the locations during burn-in and stores the draws.

#' Fit a Jacobi-Dirichlet repulsive mixture model
#'
#' MCMC for a Gaussian mixture with a random number of components M,
#' Jacobi-Dirichlet weights and, optionally, Gaussian-ensemble repulsive
#' locations:
#' \deqn{y_i \mid z_i \sim N_D(\mu_{z_i}, \Sigma_{z_i}), \quad z_i \mid w \sim \mathrm{Cat}(w),
#'   \quad w \mid M \sim \mathrm{JDir}(\alpha, \gamma, M),}
#' with \eqn{\mu_{1:M, d} \sim \mathrm{GE}(\zeta_d, M)} for each coordinate d
#' (or iid normal locations), \eqn{\Sigma_m \sim \mathrm{IW}(\nu_0, V_0)} and
#' \eqn{M - 1 \sim \mathrm{Poisson}(\lambda)}. The repulsion parameters
#' \eqn{\gamma} and \eqn{\zeta_d} are fixed (set in [jd_hyperparameters()]);
#' \eqn{\gamma = 0} gives Dirichlet weights.
#'
#' @param y Data matrix, N x D (a vector is treated as D = 1). With GE
#'   locations the data should be centred and scaled, since the GE prior is
#'   centred at 0.
#' @param hyperparameters Output of [jd_hyperparameters()], created for the dimension of `y`.
#' @param starting_values A list with elements `z`, `w`, `mu` and `Sigma`
#'   (allocated components labelled first), e.g. from [jd_starting_values()];
#'   NULL for the defaults of [jd_starting_values()].
#' @param fixed_M If TRUE, M stays at the number of starting components (no
#'   birth-death moves).
#' @param repulsive_options Output of [jd_repulsive_options()]: how the JDir
#'   weights are updated and which birth-death move changes M.
#' @param n_save Number of saved iterations.
#' @param n_burn Number of burn-in iterations (step sizes are tuned here only).
#' @param n_thin Thinning interval.
#' @param seed Optional random seed.
#' @param store_params Store weights, means and covariances of every saved
#'   iteration.
#' @param likelihood If FALSE, the data are ignored and the chain targets the
#'   prior (used to check the sampler).
#' @param verbose Print progress every `verbose` iterations; 0 for none.
#'
#' @return A list of class `jd_mix_fit` with the saved draws `M`, `M_a`,
#'   `z` (n_save x N allocations), and, if `store_params`, lists `w`, `mu`
#'   and `Sigma`; plus `acceptance` rates (random-walk and conjugate location
#'   steps, births, deaths, and the share of iterations in which the weights
#'   changed), the final `tuning` step sizes and the full `config` used.
#' @export
#' @examples
#' set.seed(1)
#' y <- rbind(matrix(rnorm(40, -2), 20, 2), matrix(rnorm(40, 2), 20, 2))
#' fit <- jd_mix(scale(y), jd_hyperparameters(D = 2), n_save = 100, n_burn = 100)
#' table(fit$M_a)
jd_mix <- function(y,
                   hyperparameters,
                   starting_values = NULL,
                   fixed_M = FALSE,
                   repulsive_options = jd_repulsive_options(),
                   n_save = 1000, n_burn = 1000, n_thin = 1,
                   seed = NULL,
                   store_params = TRUE,
                   likelihood = TRUE,
                   verbose = 0) {

  if (!is.null(seed)) set.seed(seed)
  y <- as.matrix(y)
  storage.mode(y) <- "double"
  N <- nrow(y)
  D <- ncol(y)
  if (!inherits(hyperparameters, "jd_hyperparameters")) {
    stop("hyperparameters must be created with jd_hyperparameters(D = ...)", call. = FALSE)
  }
  if (!inherits(repulsive_options, "jd_repulsive_options")) {
    stop("repulsive_options must be created with jd_repulsive_options()", call. = FALSE)
  }
  check_flag(fixed_M, "fixed_M")
  check_flag(likelihood, "likelihood")
  hyperparams <- hyperparameters
  if (is.null(starting_values)) starting_values <- jd_starting_values(y, hyperparams)
  validate_setup(y, hyperparams, starting_values, fixed_M, likelihood)

  # ---- parameters, each in its own variable ---------------------------------
  z <- as.integer(starting_values$z)
  w <- starting_values$w
  mu <- starting_values$mu
  Sigma <- starting_values$Sigma
  gamma <- hyperparams$gamma        # fixed
  zeta <- hyperparams$zeta          # fixed, length D

  # ---- random-walk step sizes of the locations, tuned during burn-in only -----
  step_scale_mu <- rep(1, D)      # multiplies 2.4 / sqrt(conditional precision), see update_mu_ge()
  adapt_every <- 50          # iterations between adjustments
  batch <- 0                 # number of adjustments made so far

  # acceptance counters: reset after each adjustment and at the end of burn-in
  n_accepted_mu <- numeric(D);   n_proposed_mu <- numeric(D)
  n_accepted_mu_conjugate <- 0;  n_proposed_mu_conjugate <- 0
  n_weights_moved <- 0;          n_weights_updates <- 0
  n_birth_proposed <- 0;         n_birth_accepted <- 0
  n_death_proposed <- 0;         n_death_accepted <- 0

  # ---- storage --------------------------------------------------------------
  n_iter <- n_burn + n_save * n_thin
  out <- list(
    M = integer(n_save), M_a = integer(n_save),
    z = matrix(NA_integer_, n_save, N)
  )
  if (store_params) {
    out$w <- vector("list", n_save)
    out$mu <- vector("list", n_save)
    out$Sigma <- vector("list", n_save)
  }
  # asymmetric Dirichlet: alpha moves with its component, so store it per draw
  if (length(hyperparams$alpha) > 1) out$alpha <- vector("list", n_save)

  for (iter in seq_len(n_iter)) {

    # 1. allocations, then allocated components first
    z <- draw_allocations(w, mu, Sigma, y, likelihood)
    reordered <- reorder_components(z, w, mu, Sigma)
    z <- reordered$z
    w <- reordered$w
    mu <- reordered$mu
    Sigma <- reordered$Sigma
    # an asymmetric Dirichlet's alpha moves with its component
    if (length(hyperparams$alpha) > 1) hyperparams$alpha <- hyperparams$alpha[reordered$perm]

    # 2. covariances
    Sigma <- update_sigma(Sigma, z, mu, y, hyperparams, likelihood)

    # 3. locations: GE (conjugate normal proposal, then coordinate-wise random walk) or iid
    if (hyperparams$repulsive_locations) {
      conjugate_update <- update_mu_ge_conjugate(mu, z, Sigma, zeta, y, likelihood)
      mu <- conjugate_update$mu
      n_accepted_mu_conjugate <- n_accepted_mu_conjugate + conjugate_update$accepted
      n_proposed_mu_conjugate <- n_proposed_mu_conjugate + conjugate_update$proposed
      mu_update <- update_mu_ge(mu, z, Sigma, zeta, y, step_scale_mu, likelihood)
      mu <- mu_update$mu
      n_accepted_mu <- n_accepted_mu + mu_update$accepted
      n_proposed_mu <- n_proposed_mu + ncol(mu)
    } else {
      mu <- update_mu_iid(mu, z, Sigma, y, hyperparams, likelihood)
    }

    # 4. weights
    w_before <- w
    if (repulsive_options$weights_method == "bump") {
      w <- update_weights_bump(w, z, gamma, hyperparams, repulsive_options$weights_n_rep,
                               nu = repulsive_options$bump_df)
    } else {
      w <- update_weights(w, z, gamma, hyperparams, repulsive_options$weights_n_rep)
    }
    n_weights_moved <- n_weights_moved + !identical(w, w_before)
    n_weights_updates <- n_weights_updates + 1

    # 5. birth or death: of a non-allocated component ("empty"), or of any
    #    component with the allocations summed out ("marginal", R/birth_death_marginal.R)
    if (!fixed_M && repulsive_options$M_method == "marginal") {
      move <- birth_death_marginal(z, w, mu, Sigma, gamma, zeta, y, hyperparams,
                                  repulsive_options, likelihood)
      z <- move$z
      w <- move$w
      mu <- move$mu
      Sigma <- move$Sigma
      n_birth_proposed <- n_birth_proposed + move$n_birth_proposed
      n_birth_accepted <- n_birth_accepted + move$n_birth_accepted
      n_death_proposed <- n_death_proposed + move$n_death_proposed
      n_death_accepted <- n_death_accepted + move$n_death_accepted
    } else if (!fixed_M) {
      move <- birth_death(z, w, mu, Sigma, gamma, zeta, hyperparams)
      w <- move$w
      mu <- move$mu
      Sigma <- move$Sigma
      if (move$type == "birth") {
        n_birth_proposed <- n_birth_proposed + 1
        n_birth_accepted <- n_birth_accepted + move$accepted
      } else {
        n_death_proposed <- n_death_proposed + 1
        n_death_accepted <- n_death_accepted + move$accepted
      }
    }

    # tune the step sizes (burn-in only)
    if (iter <= n_burn && iter %% adapt_every == 0) {
      batch <- batch + 1
      step_scale_mu <- adapt_step_size(step_scale_mu, n_accepted_mu, n_proposed_mu, batch)
      n_accepted_mu[] <- 0;  n_proposed_mu[] <- 0
    }
    if (iter == n_burn) {    # report acceptance rates for the saved iterations only
      n_accepted_mu[] <- 0;  n_proposed_mu[] <- 0
      n_birth_proposed <- 0; n_birth_accepted <- 0
      n_death_proposed <- 0; n_death_accepted <- 0
      n_accepted_mu_conjugate <- 0; n_proposed_mu_conjugate <- 0
      n_weights_moved <- 0; n_weights_updates <- 0
    }

    # save
    if (iter > n_burn && (iter - n_burn) %% n_thin == 0) {
      s <- (iter - n_burn) / n_thin
      out$M[s] <- length(w)
      out$M_a[s] <- sum(tabulate(z, length(w)) > 0)
      out$z[s, ] <- z
      if (length(hyperparams$alpha) > 1) out$alpha[[s]] <- hyperparams$alpha
      if (store_params) {
        out$w[[s]] <- w
        out$mu[[s]] <- mu
        out$Sigma[[s]] <- Sigma
      }
    }
    if (verbose > 0 && iter %% verbose == 0) {
      message(sprintf("iter %d  M = %d  M_a = %d", iter, length(w), sum(tabulate(z, length(w)) > 0)))
    }
  }

  rate <- function(accepted, proposed) ifelse(proposed > 0, accepted / proposed, NA_real_)
  out$acceptance <- list(
    mu = rate(n_accepted_mu, n_proposed_mu),
    mu_conjugate = rate(n_accepted_mu_conjugate, n_proposed_mu_conjugate),
    weights = rate(n_weights_moved, n_weights_updates),
    birth = rate(n_birth_accepted, n_birth_proposed),
    death = rate(n_death_accepted, n_death_proposed)
  )
  out$tuning <- list(step_scale_mu = step_scale_mu)
  out$config <- list(hyperparameters = hyperparams, starting_values = starting_values,
                     fixed_M = fixed_M, likelihood = likelihood,
                     repulsive_options = repulsive_options,
                     n_save = n_save, n_burn = n_burn, n_thin = n_thin, seed = seed,
                     session = utils::sessionInfo())
  class(out) <- "jd_mix_fit"
  out
}

#' Adjust a random-walk step size towards an acceptance rate of 0.44
#'
#' Multiplies the step size by exp(+delta) if the acceptance rate since the
#' last adjustment was above 0.44 and by exp(-delta) if it was below, with
#' delta = min(0.05, 1 / sqrt(batch)) shrinking over the adjustments.
#' Step sizes with no proposals are left unchanged.
#' @noRd
adapt_step_size <- function(step_size, n_accepted, n_proposed, batch) {
  delta <- min(0.05, 1 / sqrt(batch))
  rate <- n_accepted / pmax(n_proposed, 1)
  ifelse(n_proposed > 0, step_size * exp(delta * sign(rate - 0.44)), step_size)
}
