# Bump sampler for the weights (the "mode sampler" of the paper's Supplementary
# Material): an independence MH step whose proposal is a mixture of multivariate
# t "bumps", one per plausible ordering of the weights.
#
# Target (heterogeneous JDir): pi(w) prop. to prod_k w_k^(c_k - 1) |Delta(w)|^(2 gamma),
# c_k = alpha + n_k. For gamma > 0 the ties w_i = w_j split the simplex into M!
# ordering regions, with one mode in each.
#
# The bumps live in log-ratio coordinates, logratio_k = log(w_k / w_M),
# k = 1..M-1 (called z in jdir_posterior.qmd; renamed here because z denotes
# the allocations in the package). Including the Jacobian prod_k w_k, the log
# target in these coordinates is
#   f(logratio) = sum_k c_k log w_k + 2 gamma sum_{i<j} log|w_i - w_j| + const.
#
# Empty components all have c_k = alpha, so the target is symmetric in their
# labels and every ordering among them is a mode region. Rather than one bump
# per such ordering, the proposal is symmetrised: a draw from the bump mixture
# is followed by a uniformly chosen permutation of the empty components' labels,
# from all permutations if there are at most 4 empty components and from the
# cyclic shifts otherwise (both sets are groups, which the density below needs).

#' @noRd
weights_from_logratio <- function(logratio) {
  e <- exp(c(logratio, 0) - max(c(logratio, 0)))
  e / sum(e)
}

#' @noRd
logratio_from_weights <- function(w) {
  M <- length(w)
  log(w[seq_len(M - 1)] / w[M])
}

#' f(logratio) up to a constant, computed from w directly
#' @noRd
log_target_weights <- function(w, counts, alpha, gamma) {
  sum((alpha + counts) * log(w)) + 2 * gamma * log_pwd(w)
}

#' Gradient and Hessian of f in the M - 1 log-ratio coordinates
#' @noRd
gradient_hessian_logratio <- function(logratio, counts, alpha, gamma) {
  w <- weights_from_logratio(logratio)
  M <- length(w)
  c_k <- alpha + counts
  total <- sum(c_k) + gamma * M * (M - 1)
  free <- seq_len(M - 1)

  g <- c_k[free] - total * w[free]
  H <- -total * (diag(w[free], M - 1) - outer(w[free], w[free]))
  for (i in 1:(M - 1)) {
    for (j in (i + 1):M) {
      a_ij <- w[i] / (w[i] - w[j])
      a_ji <- w[j] / (w[j] - w[i])
      b_ij <- w[i] * w[j] / (w[i] - w[j])^2
      g[i] <- g[i] + 2 * gamma * a_ij
      H[i, i] <- H[i, i] - 2 * gamma * b_ij
      if (j < M) {
        g[j] <- g[j] + 2 * gamma * a_ji
        H[j, j] <- H[j, j] - 2 * gamma * b_ij
        H[i, j] <- H[i, j] + 2 * gamma * b_ij
        H[j, i] <- H[j, i] + 2 * gamma * b_ij
      }
    }
  }
  list(g = g, H = H)
}

#' TRUE if the weights at logratio follow `ordering` (component indices from
#' largest to smallest weight) strictly
#' @noRd
in_ordering_region <- function(logratio, ordering) {
  w <- weights_from_logratio(logratio)
  all(diff(w[ordering]) < 0)
}

#' Mode of f within one ordering region by damped Newton steps, and the
#' covariance (-Hessian)^-1 there. Returns NULL if no usable mode is found.
#' @noRd
find_bump_mode <- function(ordering, counts, alpha, gamma, tol = 1e-6, max_iter = 50) {
  M <- length(counts)
  start_values <- sort((alpha + counts) / sum(alpha + counts), decreasing = TRUE)
  start_values <- start_values * (1 + 1e-3 * (M:1))       # make the values distinct
  w <- numeric(M)
  w[ordering] <- start_values / sum(start_values)
  logratio <- logratio_from_weights(w)
  f_current <- log_target_weights(w, counts, alpha, gamma)

  for (iteration in seq_len(max_iter)) {
    derivatives <- gradient_hessian_logratio(logratio, counts, alpha, gamma)
    if (sqrt(sum(derivatives$g^2)) < tol) break
    direction <- tryCatch(-solve(derivatives$H, derivatives$g), error = function(e) NULL)
    if (is.null(direction) || any(!is.finite(direction))) return(NULL)
    step <- 1
    repeat {
      logratio_new <- logratio + step * direction
      if (in_ordering_region(logratio_new, ordering)) {
        f_new <- log_target_weights(weights_from_logratio(logratio_new), counts, alpha, gamma)
        if (is.finite(f_new) && f_new > f_current) break
      }
      step <- step / 2
      if (step < 1e-10) {
        logratio_new <- logratio
        f_new <- f_current
        break
      }
    }
    logratio <- logratio_new
    f_current <- f_new
  }

  H <- gradient_hessian_logratio(logratio, counts, alpha, gamma)$H
  Sigma <- tryCatch(solve(-H), error = function(e) NULL)
  if (is.null(Sigma)) return(NULL)
  Sigma <- (Sigma + t(Sigma)) / 2
  chol_Sigma <- tryCatch(chol(Sigma), error = function(e) NULL)    # NULL if not positive definite
  if (is.null(chol_Sigma)) return(NULL)
  list(ordering = ordering, mode = logratio, f_mode = f_current,
       chol_Sigma = chol_Sigma, log_det_Sigma = 2 * sum(log(diag(chol_Sigma))))
}

#' Orderings that get a bump: the rank order of the counts (ties broken by
#' index) and every neighbouring swap whose probability under the Dirichlet
#' approximation exceeds `threshold`. Swaps between two empty components are
#' left out: the symmetrisation over the empty labels covers them.
#' @noRd
bump_orderings <- function(counts, alpha, threshold = 1e-3) {
  c_k <- alpha + counts
  total <- sum(c_k)
  m <- c_k / total
  rank_ordering <- order(-counts, seq_along(counts))
  orderings <- list(rank_ordering)
  for (r in seq_len(length(counts) - 1)) {
    a <- rank_ordering[r]
    b <- rank_ordering[r + 1]
    if (counts[a] == 0 && counts[b] == 0) next
    sd_difference <- sqrt((m[a] * (1 - m[a]) + m[b] * (1 - m[b]) + 2 * m[a] * m[b]) / (total + 1))
    p_swap <- stats::pnorm(-(m[a] - m[b]) / sd_difference)
    if (p_swap > threshold) {
      swapped <- rank_ordering
      swapped[c(r, r + 1)] <- swapped[c(r + 1, r)]
      orderings[[length(orderings) + 1]] <- swapped
    }
  }
  orderings
}

#' All permutations of a vector (for at most a few elements)
#' @noRd
all_permutations <- function(x) {
  if (length(x) <= 1) return(list(x))
  out <- list()
  for (i in seq_along(x)) {
    for (rest in all_permutations(x[-i])) out[[length(out) + 1]] <- c(x[i], rest)
  }
  out
}

#' Index vectors that permute the empty components' labels among themselves:
#' all permutations for at most 4 empty components, cyclic shifts otherwise.
#' The identity is included.
#' @noRd
empty_label_permutations <- function(counts) {
  M <- length(counts)
  empty <- which(counts == 0)
  if (length(empty) <= 1) return(list(seq_len(M)))
  if (length(empty) <= 4) {
    arrangements <- all_permutations(empty)
  } else {
    arrangements <- list()
    for (shift in 0:(length(empty) - 1)) {
      arrangements[[shift + 1]] <- empty[(seq_along(empty) + shift - 1) %% length(empty) + 1]
    }
  }
  out <- list()
  for (a in arrangements) {
    perm <- seq_len(M)
    perm[empty] <- a
    out[[length(out) + 1]] <- perm
  }
  out
}

#' Build the bump mixture for given counts: one bump per ordering from
#' bump_orderings() whose mode is found, weighted by its Laplace mass.
#' Returns NULL if no bump could be built.
#' @noRd
build_bumps <- function(counts, alpha, gamma, nu, threshold = 1e-3) {
  orderings <- bump_orderings(counts, alpha, threshold)
  bumps <- list()
  for (ordering in orderings) {
    bump <- find_bump_mode(ordering, counts, alpha, gamma)
    if (!is.null(bump)) bumps[[length(bumps) + 1]] <- bump
  }
  if (length(bumps) == 0) return(NULL)
  dim_free <- length(counts) - 1
  log_mass <- numeric(length(bumps))
  for (r in seq_along(bumps)) {
    log_mass[r] <- bumps[[r]]$f_mode + dim_free / 2 * log(2 * pi) + 0.5 * bumps[[r]]$log_det_Sigma
  }
  log_probability <- log_mass - logsumexp(log_mass)
  for (r in seq_along(bumps)) bumps[[r]]$log_probability <- log_probability[r]
  list(bumps = bumps, nu = nu, permutations = empty_label_permutations(counts))
}

#' log density of the (unsymmetrised) t mixture at a point in log-ratio coordinates
#' @noRd
log_bump_mixture <- function(logratio, mixture) {
  nu <- mixture$nu
  dim_free <- length(logratio)
  log_terms <- numeric(length(mixture$bumps))
  for (r in seq_along(mixture$bumps)) {
    bump <- mixture$bumps[[r]]
    standardised <- backsolve(bump$chol_Sigma, logratio - bump$mode, transpose = TRUE)
    distance2 <- sum(standardised^2)
    log_terms[r] <- bump$log_probability +
      lgamma((nu + dim_free) / 2) - lgamma(nu / 2) - dim_free / 2 * log(nu * pi) -
      0.5 * bump$log_det_Sigma - (nu + dim_free) / 2 * log(1 + distance2 / nu)
  }
  logsumexp(log_terms)
}

#' log density of the symmetrised proposal at w, in log-ratio coordinates and up
#' to a constant: the average of the mixture density over the permutations of
#' the empty labels. (The Jacobian to the simplex, 1 / prod_k w_k, is the same
#' for every permutation and cancels against the one in f.)
#' @noRd
log_bump_proposal <- function(w, mixture) {
  log_values <- numeric(length(mixture$permutations))
  for (p in seq_along(mixture$permutations)) {
    log_values[p] <- log_bump_mixture(logratio_from_weights(w[mixture$permutations[[p]]]), mixture)
  }
  logsumexp(log_values) - log(length(log_values))
}

#' Draw w from the symmetrised proposal
#' @noRd
draw_bump_proposal <- function(mixture) {
  probabilities <- exp(vapply(mixture$bumps, function(b) b$log_probability, 0))
  r <- sample.int(length(mixture$bumps), 1, prob = probabilities)
  bump <- mixture$bumps[[r]]
  dim_free <- length(bump$mode)
  logratio <- bump$mode +
    drop(stats::rnorm(dim_free) %*% bump$chol_Sigma) / sqrt(stats::rchisq(1, df = mixture$nu) / mixture$nu)
  w <- weights_from_logratio(logratio)
  perm <- mixture$permutations[[sample.int(length(mixture$permutations), 1)]]
  w[perm]
}

#' w | z, gamma by the bump sampler: the bumps are built from the current counts,
#' then n_rep independence MH steps are made with them. Falls back to the
#' Dirichlet step if gamma = 0 (where it is exact) or if no bump can be built.
#' Returns w.
#' @noRd
update_weights_bump <- function(w, z, gamma, hyperparams, n_rep = 1, nu = 5) {
  M <- length(w)
  if (M < 2) return(w)
  if (gamma == 0) return(update_weights(w, z, gamma, hyperparams, n_rep))
  counts <- tabulate(z, M)
  alpha <- hyperparams$alpha
  mixture <- build_bumps(counts, alpha, gamma, nu)
  if (is.null(mixture)) return(update_weights(w, z, gamma, hyperparams, n_rep))

  log_target_current <- log_target_weights(w, counts, alpha, gamma)
  log_proposal_current <- log_bump_proposal(w, mixture)
  for (rep in seq_len(n_rep)) {
    w_prop <- draw_bump_proposal(mixture)
    log_target_prop <- log_target_weights(w_prop, counts, alpha, gamma)
    log_proposal_prop <- log_bump_proposal(w_prop, mixture)
    log_r <- (log_target_prop - log_target_current) - (log_proposal_prop - log_proposal_current)
    if (is.nan(log_r)) log_r <- -Inf
    if (log(stats::runif(1)) < log_r) {
      w <- w_prop
      log_target_current <- log_target_prop
      log_proposal_current <- log_proposal_prop
    }
  }
  w
}
