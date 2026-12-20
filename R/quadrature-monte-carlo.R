# Monte Carlo integration over normal random effects.
#
# The adaptive rule of R/quadrature-multi.R approximates
#
#   L_i = |C_i| integral phi_q(t) [exp(h_i(u_hat + C_i t)) / phi_q(t)] dt
#
# by a sum over nodes t_m with weights w_m for the standard normal weight
# function. A product of Gauss-Hermite rules has n^q nodes, which stops at a
# few dimensions. With t_m drawn from a density q and the weights
# phi_q(t_m) / (M q(t_m)) the same sum is importance sampling around the
# mode of the unit's posterior (the Laplace importance sampler; Kuk, 1999;
# Skaug, 2002), with M nodes in any dimension.
#
# The proposal q is the multivariate Student t distribution with
# `.agh_monte_carlo_df()` degrees of freedom, not the normal approximation of
# the posterior itself. A posterior of random effects has, in the directions
# the data say little about, the tails of its normal prior, which are wider
# than those of its normal approximation at the mode (whose spread is the
# posterior's curvature there): the ratio of the two then grows without
# bound and the weights have no variance. On a Poisson growth mixture (150
# persons, a random intercept and slope) the log likelihood under normal
# draws had a standard deviation over seeds of 1.76 at 400 draws and 0.37 at
# 4000, and standard errors from 0.18 to 6.1 at 400 (2026-12-20). Against a
# t proposal a posterior with normal tails has bounded weights.
#
# The weights are normalized to sum to one (self-normalized importance
# sampling of the normal expectation). The draws are shared by the units, so
# without it the error of mean_m phi_q(t_m) / q(t_m) about one, which is the
# same for every unit, would enter the log likelihood once per unit: on the
# same data 400 draws had a standard error of 3.3 in the log likelihood, all
# of it this common factor, which does not depend on the parameters. With
# normalized weights a constant bracket is integrated exactly: when the
# posterior is normal the rule is exact, as the Gauss-Hermite one is.
#
# The draws are fixed by a seed and shared by every unit and every
# evaluation, so the approximate likelihood is a smooth function of the
# parameters, and they are antithetic (t and -t), which integrates every odd
# function of t exactly.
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

#' Degrees of freedom of the Student t proposal of the Monte Carlo rule
#'
#' Four: tails that dominate any normal's, at a modest cost where the
#' posterior is normal (the weights then have a finite variance for any
#' number of degrees of freedom above two).
#' @noRd
.agh_monte_carlo_df <- function() 4

#' A Monte Carlo rule for the standard normal weight
#'
#' @param n_draws Number of nodes, an even whole number of at least 2: half
#'   are drawn and half are their reflections.
#' @param n_random Number of dimensions q, a positive whole number.
#' @param seed A whole number: the draws are a function of it alone, and the
#'   caller's random-number stream is left as it was.
#' @return A list as `.agh_rule()` returns: `nodes` (an `n_draws x q` matrix
#'   of multivariate Student t draws), `log_weight` (`log w_m - log
#'   phi_q(t_m)`, with `w_m` proportional to `phi_q(t_m)` over the density of
#'   the draws and summing to one), `n_points` and `n_random`, with
#'   `weight` (the `w_m`) and `method = "montecarlo"`.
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
  df <- .agh_monte_carlo_df()
  normal <- matrix(stats::rnorm(n_draws / 2 * n_random), n_draws / 2, n_random)
  half <- normal / sqrt(stats::rchisq(n_draws / 2, df) / df)
  nodes <- rbind(half, -half)
  log_density <- lgamma((df + n_random) / 2) - lgamma(df / 2) -
    n_random / 2 * log(df * pi) - (df + n_random) / 2 * log1p(rowSums(nodes^2) / df)
  log_normal <- rowSums(stats::dnorm(nodes, log = TRUE))
  log_ratio <- log_normal - log_density
  log_w <- log_ratio - (max(log_ratio) + log(sum(exp(log_ratio - max(log_ratio)))))
  list(nodes = nodes, log_weight = log_w - log_normal,
       n_points = as.integer(n_draws), n_random = as.integer(n_random),
       weight = exp(log_w), method = "montecarlo")
}
