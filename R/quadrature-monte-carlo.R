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
# The draws are fixed by a seed and are the same at every evaluation (common
# random numbers), so the approximate likelihood is a smooth function of the
# parameters, and they are antithetic (t and -t), which integrates every odd
# function of t exactly.
#
# Two further things decide the size of the error (measured in
# equivalence/monte-carlo-integration, 2026-12-21).
#
# Whose draws. One sample shared by every unit gives the units' errors the
# same sign: standardized at their modes the posteriors look alike, so the
# sample that overstates one integral overstates most, and the error of the
# log likelihood grows with the number of units n, not with its square root.
# With `n_sets` sets of draws, one per unit, the errors are independent and
# average out.
#
# Which draws. A set is a randomized quasi-random one: the Halton sequence
# in q + 1 dimensions (Halton, 1960), shifted modulo one by a uniform vector
# of the set's own (Cranley & Patterson, 1976), which keeps the rule
# unbiased and each point uniform. Its first q coordinates become normal
# deviates through the normal quantile function and the last a chi-squared
# one, the two parts of a multivariate t deviate. Such points fill the cube
# evenly, and the error of a smooth integrand falls nearly as 1 / M where
# that of random draws falls as 1 / sqrt(M). The Halton points of high
# dimensions are poor in their first thousands (the coordinates of two large
# primes move together), so beyond `.agh_halton_dimensions()` dimensions the
# draws are pseudo-random.
#
# The rule has the fields `.agh_nodes()` and `.agh_integrate()` read, so it
# stands where an `.agh_rule()` does.
#
# Cranley, R., & Patterson, T. N. L. (1976). Randomization of number
# theoretic methods for multiple integration. SIAM Journal on Numerical
# Analysis, 13, 904-914.
# Halton, J. H. (1960). On the efficiency of certain quasi-random sequences
# of points in evaluating multi-dimensional integrals. Numerische
# Mathematik, 2, 84-90.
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

#' The first `n` points of the Halton sequence
#'
#' Coordinate j of point i is the radical inverse of i in the j-th prime
#' base: the digits of i in that base, mirrored about the point.
#' @param n Number of points.
#' @param n_dimensions Number of coordinates, at most
#'   `.agh_halton_dimensions()`.
#' @return An `n x n_dimensions` matrix of numbers in (0, 1).
#' @noRd
.agh_halton <- function(n, n_dimensions) {
  primes <- c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L, 23L, 29L, 31L, 37L)
  stopifnot(
    "`n` must be a positive whole number" =
      is.numeric(n) && length(n) == 1L && is.finite(n) && n >= 1 && n == floor(n),
    "`n_dimensions` must be a whole number from 1 to 12" =
      is.numeric(n_dimensions) && length(n_dimensions) == 1L &&
      n_dimensions %in% seq_along(primes))
  index <- seq_len(n)
  vapply(primes[seq_len(n_dimensions)], function(base) {
    # As many digits as the largest index has in this base.
    n_digits <- sum(base^(0:40) <= n)
    Reduce(`+`, lapply(seq_len(n_digits), function(digit) {
      (index %/% base^(digit - 1L)) %% base / base^digit
    }))
  }, numeric(n)) |> matrix(nrow = n)
}

#' Most dimensions the Halton sequence is used in
#' @noRd
.agh_halton_dimensions <- function() 12L

#' A Monte Carlo rule for the standard normal weight
#'
#' @param n_draws Number of nodes, an even whole number of at least 2: half
#'   are drawn and half are their reflections.
#' @param n_random Number of dimensions q, a positive whole number.
#' @param seed A whole number: the draws are a function of it alone, and the
#'   caller's random-number stream is left as it was.
#' @param n_sets Number of sets of draws, a positive whole number: 1 (the
#'   default) is one set for every unit; with more, unit i has set
#'   `(i - 1) %% n_sets + 1`.
#' @param sequence `"halton"` (the default) for randomly shifted Halton
#'   points, pseudo-random beyond `.agh_halton_dimensions()` dimensions, or
#'   `"random"` for pseudo-random draws.
#' @return A list as `.agh_rule()` returns: `nodes` (an `n_draws x q` matrix
#'   of multivariate Student t draws, those of the first set), `log_weight`
#'   (`log w_m - log phi_q(t_m)`, with `w_m` proportional to `phi_q(t_m)`
#'   over the density of the draws and summing to one), `n_points` and
#'   `n_random`, with `weight` (the `w_m`), `method = "montecarlo"`,
#'   `sequence` (what the draws are) and `seed`. With more than one set, `log_weight`
#'   and `weight` are `n_sets x n_draws` matrices and `unit_nodes` holds the
#'   draws of every set, a list of q such matrices, one per coordinate.
#' @noRd
.agh_rule_monte_carlo <- function(n_draws, n_random, seed, n_sets = 1L,
                                  sequence = c("halton", "random")) {
  sequence <- match.arg(sequence)
  stopifnot(
    "`n_draws` must be an even whole number of at least 2" =
      is.numeric(n_draws) && length(n_draws) == 1L && is.finite(n_draws) &&
      n_draws >= 2 && n_draws %% 2 == 0,
    "`n_random` must be a positive whole number" =
      is.numeric(n_random) && length(n_random) == 1L && is.finite(n_random) &&
      n_random >= 1 && n_random == floor(n_random),
    "`seed` must be a single whole number" =
      is.numeric(seed) && length(seed) == 1L && is.finite(seed) && seed == floor(seed),
    "`n_sets` must be a positive whole number" =
      is.numeric(n_sets) && length(n_sets) == 1L && is.finite(n_sets) &&
      n_sets >= 1 && n_sets == floor(n_sets))
  .latents_local_seed(seed)
  df <- .agh_monte_carlo_df()
  n_half <- n_draws / 2
  n_dimensions <- n_random + 1L
  if (identical(sequence, "halton") && n_dimensions > .agh_halton_dimensions()) {
    sequence <- "random"
  }
  # Uniform numbers, sets by draws, one matrix per dimension.
  uniform <- if (identical(sequence, "halton")) {
    points <- .agh_halton(n_half, n_dimensions)
    shift <- matrix(stats::runif(n_sets * n_dimensions), n_sets, n_dimensions)
    lapply(seq_len(n_dimensions), function(j) {
      shifted <- outer(shift[, j], points[, j], `+`) %% 1
      # A point on the edge of the cube has no finite deviate.
      pmin(pmax(shifted, .Machine$double.eps), 1 - .Machine$double.eps / 2)
    })
  } else {
    lapply(seq_len(n_dimensions), function(j) {
      matrix(stats::runif(n_sets * n_half), n_sets, n_half)
    })
  }
  scale <- sqrt(stats::qchisq(uniform[[n_dimensions]], df) / df)
  half <- lapply(uniform[seq_len(n_random)], function(u) stats::qnorm(u) / scale)
  unit_nodes <- lapply(half, function(t) cbind(t, -t))
  squared <- Reduce(`+`, lapply(unit_nodes, function(t) t^2))
  log_density <- lgamma((df + n_random) / 2) - lgamma(df / 2) -
    n_random / 2 * log(df * pi) - (df + n_random) / 2 * log1p(squared / df)
  log_normal <- -n_random / 2 * log(2 * pi) - squared / 2
  log_ratio <- log_normal - log_density
  log_w <- log_ratio - .latents_log_sum_exp(log_ratio)
  rule <- list(nodes = vapply(unit_nodes, function(t) t[1L, ], numeric(n_draws)) |>
                 matrix(nrow = n_draws),
               log_weight = log_w - log_normal,
               n_points = as.integer(n_draws), n_random = as.integer(n_random),
               weight = exp(log_w), method = "montecarlo", sequence = sequence,
               seed = seed)
  if (n_sets == 1L) {
    rule$log_weight <- rule$log_weight[1L, ]
    rule$weight <- rule$weight[1L, ]
    return(rule)
  }
  c(rule, list(unit_nodes = unit_nodes))
}
