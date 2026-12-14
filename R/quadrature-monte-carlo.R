# Monte Carlo integration over normal random effects.
#
# The adaptive rule of R/quadrature-multi.R approximates
#
#   L_i = |C_i| integral phi_q(t) [exp(h_i(u_hat + C_i t)) / phi_q(t)] dt
#
# by a sum over nodes t_m with weights w_m for the standard normal weight
# function. A product of Gauss-Hermite rules has n^q nodes, which stops at
# three dimensions. With t_m drawn from N(0, I) and w_m = 1 / M the same sum
# is importance sampling from the normal approximation of the unit's
# posterior (the Laplace importance sampler; Kuk, 1999; Skaug, 2002), with M
# nodes in any dimension. The draws are fixed by a seed and shared by every
# unit and every evaluation, so the approximate likelihood is a smooth
# function of the parameters, and they are antithetic (t and -t), which
# integrates every odd function of t exactly. When the posterior is normal
# the bracket is constant and the rule is exact, as the Gauss-Hermite one is.
#
# The rule has the fields `.agh_nodes()` and `.agh_integrate()` read, so it
# stands where an `.agh_rule()` does.
#
# Kuk, A. Y. C. (1999). Laplace importance sampling for generalized linear
# mixed models. Journal of Statistical Computation and Simulation, 63,
# 143-158.
# Skaug, H. J. (2002). Automatic differentiation to facilitate maximum
# likelihood estimation in nonlinear random effects models. Journal of
# Computational and Graphical Statistics, 11, 458-470.

#' A Monte Carlo rule for the standard normal weight
#'
#' @param n_draws Number of nodes, an even whole number of at least 2: half
#'   are drawn and half are their reflections.
#' @param n_random Number of dimensions q, a positive whole number.
#' @param seed A whole number: the draws are a function of it alone, and the
#'   caller's random-number stream is left as it was.
#' @return A list as `.agh_rule()` returns: `nodes` (an `n_draws x q` matrix
#'   of standard normal draws), `log_weight` (`-log(n_draws) - log
#'   phi_q(t_m)`), `n_points` and `n_random`, with `method = "montecarlo"`.
#' @noRd
.agh_rule_monte_carlo <- function(n_draws, n_random, seed) {
  stopifnot(
    "`n_draws` must be an even whole number of at least 2" =
      is.numeric(n_draws) && length(n_draws) == 1L && is.finite(n_draws) &&
      n_draws >= 2 && n_draws %% 2 == 0,
    "`n_random` must be a positive whole number" =
      is.numeric(n_random) && length(n_random) == 1L && is.finite(n_random) &&
      n_random >= 1 && n_random == floor(n_random),
    "`seed` must be a single whole number" =
      is.numeric(seed) && length(seed) == 1L && is.finite(seed) && seed == floor(seed))
  .latents_local_seed(seed)
  half <- matrix(stats::rnorm(n_draws / 2 * n_random), n_draws / 2, n_random)
  nodes <- rbind(half, -half)
  list(nodes = nodes,
       log_weight = -log(n_draws) - rowSums(stats::dnorm(nodes, log = TRUE)),
       n_points = as.integer(n_draws), n_random = as.integer(n_random),
       method = "montecarlo")
}
