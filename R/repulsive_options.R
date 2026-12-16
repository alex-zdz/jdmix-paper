#' Options for the weights update and the birth-death move
#'
#' Selects how `jd_mix()` updates the JDir weights and which move changes M.
#' Every option has a default; unknown names are an error.
#'
#' @param ... Named values overriding the defaults:
#'   * `weights_method` ("dirichlet"): "dirichlet" is the independence MH step
#'     with the \eqn{\mathrm{Dir}(\alpha + n)} proposal; "bump" is the mode
#'     sampler, the independence MH step with a mixture of multivariate t
#'     bumps, one per plausible ordering of the weights, rebuilt every
#'     iteration (see R/weights_bump.R). With \eqn{\gamma = 0} both are the
#'     exact Dirichlet draw.
#'   * `weights_n_rep` (1): number of times the weights step is repeated per
#'     iteration. For "bump" the bumps are built once and reused.
#'   * `bump_df` (5): degrees of freedom of the t bumps.
#'   * `M_method` ("empty"): the move that changes M. "empty" is the
#'     birth-death of non-allocated components conditional on z (the
#'     conditional move); "marginal" is the birth-death on the mixture
#'     likelihood with z integrated out (the partially marginal move, any
#'     component can die), needed for large alpha; see R/birth_death_marginal.R.
#'     The options below apply to the marginal move only.
#'   * `M_n_rep` (5): birth-death attempts per iteration.
#'   * `birth_kernel_sd` (0.2), `birth_df` (NULL: D + 3), `targeting_power`
#'     (0.5): the data part of the birth proposal, mu* = y_i + N(0, sd^2 I),
#'     Sigma* ~ IW(df, (df - D - 1) mean Sigma), y_i chosen with probability
#'     proportional to f(y_i)^(-power).
#'
#' @return A list of class `jd_repulsive_options`.
#' @export
#' @examples
#' jd_repulsive_options(weights_method = "bump", weights_n_rep = 3)
#' jd_repulsive_options(M_method = "marginal")
jd_repulsive_options <- function(...) {
  defaults <- list(
    weights_method = "dirichlet",
    weights_n_rep = 1,
    bump_df = 5,
    M_method = "empty",
    M_n_rep = 5,
    birth_kernel_sd = 0.2,
    birth_df = NULL,
    targeting_power = 0.5
  )
  opt <- merge_defaults(defaults, list(...), "repulsive option(s)")
  check_choice <- function(x, name, choices) {
    if (!(is.character(x) && length(x) == 1 && x %in% choices)) {
      stop(sprintf("'%s' must be one of: %s", name, paste0("\"", choices, "\"", collapse = ", ")),
           call. = FALSE)
    }
  }
  check_choice(opt$weights_method, "weights_method", c("dirichlet", "bump"))
  check_choice(opt$M_method, "M_method", c("empty", "marginal"))
  check_scalar(opt$weights_n_rep, "weights_n_rep", 1)
  if (opt$weights_n_rep != round(opt$weights_n_rep)) {
    stop("'weights_n_rep' must be a whole number", call. = FALSE)
  }
  check_scalar(opt$bump_df, "bump_df", 0, strict_lower = TRUE)
  check_scalar(opt$M_n_rep, "M_n_rep", 1)
  if (opt$M_n_rep != round(opt$M_n_rep)) stop("'M_n_rep' must be a whole number", call. = FALSE)
  check_scalar(opt$birth_kernel_sd, "birth_kernel_sd", 0, strict_lower = TRUE)
  check_scalar(opt$targeting_power, "targeting_power", 0)
  if (!is.null(opt$birth_df)) check_scalar(opt$birth_df, "birth_df", 0, strict_lower = TRUE)
  structure(opt, class = "jd_repulsive_options")
}
