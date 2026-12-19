# Adaptive quadrature over one normal random effect.
#
# A model with a standard normal random effect eta for each unit has the
# marginal likelihood
#
#   L_i = integral phi(eta) L_i(eta) d eta,
#
# where L_i(eta) is the likelihood of unit i with the effect held at eta: a
# likelihood the package already computes. This file does the integration and
# nothing else. A model supplies one function, `log_conditional(eta)`, which
# takes a units-by-columns matrix of values of the effect and returns the
# matrix of log L_i(eta) at them; the engine returns the marginal log
# likelihoods and, for each unit, the posterior weights of the nodes, which
# are what a score needs (Fisher's identity: the score of the marginal
# likelihood is the posterior-weighted mean of the conditional scores).
#
# The rule: equally spaced nodes, placed for each unit at its own posterior
# mean and spread by its own posterior standard deviation (Naylor and Smith,
# 1982; Rabe-Hesketh, Skrondal and Pickles, 2005), out to `reach` standard
# deviations on both sides, and twice as far (again and again) for a unit
# whose posterior still has mass at the ends: posteriors of a few binary
# responses have heavier tails than a normal one. The nodes never draw in
# past one that carries mass, so a small second mode far from the first is
# kept once a rule has seen it.
#
# Why not Gauss-Hermite nodes centred at the mode. With few responses per unit
# and a steep dependence on the effect, the integrand is far from normal: a
# plateau with edges as sharp as the steepest item, often with two modes. On
# the mood data of Muthen and Asparouhov (2022; loadings near 3 and 7) a rule
# centred at the mode and scaled by the curvature there was 7 log-likelihood
# units off at 15 nodes and 0.7 off at 31, and a fixed Gauss-Hermite rule was
# still 0.03 off at 101, because its nodes spread far into tails that hold
# nothing. The sum over equally spaced nodes converges geometrically for a
# smooth integrand that vanishes at both ends, at a rate set by the spacing
# against the narrowest feature (Trefethen and Weideman, 2014), and the
# posterior moments describe where the mass is whether or not it is normal.
#
# One dimension only. A second effect (an intercept and a slope) needs a
# product rule and a 2 x 2 scale per unit; `.quadrature_locate()` and
# `.quadrature_grid()` are the two functions that would change.

#' An equally spaced rule in standard units
#'
#' @param n_nodes Number of nodes, an odd whole number of at least 5, so that
#'   doubling the rule (`2 n - 1` nodes) keeps every node and halves the
#'   spacing.
#' @param reach The nodes run from `-reach` to `reach` posterior standard
#'   deviations.
#' @return A list with `nodes`, `spacing` and `reach`.
#' @references Trefethen, L. N., & Weideman, J. A. C. (2014). The
#'   exponentially convergent trapezoidal rule. SIAM Review, 56, 385-458.
#' @noRd
.quadrature_rule <- function(n_nodes, reach = 7) {
  stopifnot(
    "`n_nodes` must be a single odd whole number of at least 5" =
      is.numeric(n_nodes) && length(n_nodes) == 1L && is.finite(n_nodes) &&
      n_nodes == as.integer(n_nodes) && n_nodes >= 5 && n_nodes %% 2 == 1,
    "`reach` must be a single positive number" =
      is.numeric(reach) && length(reach) == 1L && is.finite(reach) && reach > 0)
  list(nodes = seq(-reach, reach, length.out = n_nodes),
       spacing = 2 * reach / (n_nodes - 1), reach = reach)
}

#' The same rule with twice the nodes over the same reach
#' @param rule Result of `.quadrature_rule()`.
#' @return A rule with `2 n - 1` nodes.
#' @noRd
.quadrature_double <- function(rule) {
  .quadrature_rule(2L * length(rule$nodes) - 1L, rule$reach)
}

#' The same rule with half the nodes over the same reach
#' @param rule Result of `.quadrature_rule()` with `2 n - 1` nodes.
#' @return A rule with `n` nodes, every one of them a node of `rule`.
#' @noRd
.quadrature_halve <- function(rule) {
  .quadrature_rule((length(rule$nodes) + 1L) %/% 2L, rule$reach)
}

#' Each unit's nodes and log weights
#'
#' With centre `m` and scale `s`, unit `i` has nodes `m + s z` and the weight
#' of each is the spacing `s h` times the normal density there. The log weight
#' holds everything of the integrand but the conditional likelihood.
#'
#' @param location A list with `centre` and `scale`, one value per unit.
#' @param rule Result of `.quadrature_rule()`.
#' @return A list with `eta` and `log_weight`, units-by-nodes matrices.
#' @noRd
.quadrature_grid <- function(location, rule) {
  stopifnot(
    "`location` must hold one finite centre and one positive scale per unit" =
      is.list(location) && length(location$centre) == length(location$scale) &&
      all(is.finite(location$centre)) && all(is.finite(location$scale)) &&
      all(location$scale > 0),
    "`rule` must be a quadrature rule" = is.list(rule) && is.numeric(rule$nodes))
  eta <- location$centre + outer(location$scale, rule$nodes)
  list(eta = eta,
       log_weight = log(location$scale * rule$spacing) + stats::dnorm(eta, log = TRUE))
}

#' Marginal log likelihoods and the nodes' posterior weights
#'
#' @param log_values Units-by-nodes matrix of conditional log likelihoods at
#'   `grid$eta`.
#' @param grid Result of `.quadrature_grid()`.
#' @return A list with `log_likelihood` (one value per unit) and `posterior`
#'   (units by nodes, each row summing to one): the posterior distribution of
#'   the effect over the unit's nodes.
#' @noRd
.quadrature_marginal <- function(log_values, grid) {
  stopifnot("`log_values` must match the grid" =
              is.matrix(log_values) && identical(dim(log_values), dim(grid$eta)))
  total <- log_values + grid$log_weight
  if (any(!is.finite(total))) {
    stop(errorCondition(
      "The conditional likelihood is not finite at a quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  log_likelihood <- .latents_log_sum_exp(total)
  list(log_likelihood = log_likelihood, posterior = exp(total - log_likelihood))
}

#' Place each unit's nodes at its posterior mean and standard deviation
#'
#' Starts from the effect's own distribution (centre 0, scale 1) or from an
#' earlier location, and repeats: integrate on the current nodes, read the
#' posterior mean and standard deviation off them, move the nodes there. A
#' unit whose posterior mass reaches an end of its nodes has them widened and
#' keeps the wider spread; a unit whose mass sits on one node has them
#' narrowed around it, and loses any earlier widening, until the peak is
#' resolved. The new nodes always span every node that carried more than
#' `1e-10` of the unit's posterior.
#'
#' The location only places the nodes. The sum is exact in the limit of many
#' nodes wherever they are centred, so an imprecise location costs accuracy
#' at a given number of nodes, never correctness.
#'
#' @param log_conditional A function of a units-by-columns matrix of effect
#'   values returning the matrix of conditional log likelihoods.
#' @param n_units Number of units.
#' @param rule Result of `.quadrature_rule()`.
#' @param start An earlier location, or `NULL`.
#' @param max_iter Maximum number of placements.
#' @return A list with `centre`, `scale` and `widen` (one value per unit),
#'   `iterations` and `converged`. A placement that has not converged is
#'   still a valid set of nodes; its accuracy is the caller's to check, by
#'   doubling the rule.
#' @references Naylor, J. C., & Smith, A. F. M. (1982). Applications of a
#'   method for the efficient computation of posterior distributions. Applied
#'   Statistics, 31, 214-225.
#'
#'   Rabe-Hesketh, S., Skrondal, A., & Pickles, A. (2005). Maximum likelihood
#'   estimation of limited and discrete dependent variable models with nested
#'   random effects. Journal of Econometrics, 128, 301-323.
#' @noRd
.quadrature_locate <- function(log_conditional, n_units, rule, start = NULL,
                               max_iter = 25L) {
  stopifnot(
    "`log_conditional` must be a function" = is.function(log_conditional),
    "`n_units` must be a single positive whole number" =
      is.numeric(n_units) && length(n_units) == 1L && is.finite(n_units) &&
      n_units >= 1,
    "`start` must be NULL or a location of these units" =
      is.null(start) || (is.list(start) && length(start$centre) == n_units))
  location <- list(centre = start$centre %||% numeric(n_units),
                   scale = start$scale %||% rep(1, n_units),
                   widen = start$widen %||% rep(1, n_units))
  n_nodes <- length(rule$nodes)
  iterations <- 0L
  converged <- FALSE
  # Units whose widening was dropped because it left the peak unresolved. They
  # are not widened again: a widened unit has its standard deviation at the
  # unresolved bound by construction, so a unit with edge mass just above the
  # threshold would otherwise alternate between the two states and never settle.
  dropped <- logical(n_units)
  # A fixed-point iteration: each placement starts from the last one.
  while (iterations < max_iter && !converged) {
    iterations <- iterations + 1L
    grid <- .quadrature_grid(location, rule)
    posterior <- .quadrature_marginal(log_conditional(grid$eta), grid)$posterior
    centre <- rowSums(posterior * grid$eta)
    deviation <- sqrt(pmax(rowSums(posterior * (grid$eta - centre)^2), 0))
    edge_mass <- pmax(posterior[, 1L], posterior[, n_nodes]) > 1e-10
    at_edge <- edge_mass & !dropped
    # A peak narrower than the spacing leaves all its mass on one node and a
    # standard deviation near zero: the nodes close in to half the spacing,
    # and a widening that an earlier, broader posterior needed is dropped.
    narrow <- deviation < location$scale * rule$spacing / 2
    unresolved <- !at_edge & narrow
    dropped <- dropped | (unresolved & location$widen > 1)
    widen <- ifelse(at_edge, 2 * location$widen,
                    ifelse(unresolved, 1, location$widen))
    proposal <- list(
      centre = centre,
      scale = ifelse(unresolved, location$scale * rule$spacing / 2, widen * deviation),
      widen = widen)
    # Nodes that carry mass stay covered. A second mode far from the first
    # can hold too little mass to keep the standard deviation open, and nodes
    # drawn in around the first would lose it for good: doubling the nodes
    # over the narrower range would never show it missing.
    carrying <- (posterior > 1e-10) + 0
    unit <- seq_len(n_units)
    lowest <- grid$eta[cbind(unit, max.col(carrying, ties.method = "first"))]
    highest <- grid$eta[cbind(unit, max.col(carrying, ties.method = "last"))]
    proposal$scale <- pmax(proposal$scale,
                           pmax(centre - lowest, highest - centre) / rule$reach)
    # A widened unit keeps its centre and takes twice its spread at once.
    proposal$centre[at_edge] <- location$centre[at_edge]
    proposal$scale[at_edge] <- 2 * location$scale[at_edge]
    moved <- abs(proposal$centre - location$centre) / location$scale
    spread <- abs(log(proposal$scale / location$scale))
    # A unit with mass on its outer nodes and a peak the nodes do not resolve
    # can be neither widened nor closed in: the placement has not settled.
    converged <- !any(at_edge) && !any(edge_mass & narrow) &&
      max(moved) < 0.05 && max(spread) < 0.05
    location <- proposal
  }
  c(location, list(iterations = iterations, converged = converged))
}
