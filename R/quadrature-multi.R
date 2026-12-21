# Multidimensional adaptive Gauss-Hermite quadrature over normal random
# effects.
#
# A unit with q standard normal random effects u (the model's own effects are
# b = L u for a Cholesky factor L of their covariance) has the marginal
# likelihood
#
#   L_i = integral phi_q(u) exp(l_i(u)) du,
#
# with l_i(u) the log likelihood of the unit's data given u. Adaptive
# Gauss-Hermite quadrature (Liu and Pierce, 1994; Pinheiro and Bates, 1995)
# moves the rule to the unit's own posterior: with u_hat the mode of
# h_i(u) = l_i(u) + log phi_q(u) and C_i a square root of the inverse of its
# curvature there (C_i C_i' = (-h_i'')^-1), the substitution u = u_hat + C_i t
# gives
#
#   L_i = |C_i| integral phi_q(t) [exp(h_i(u_hat + C_i t)) / phi_q(t)] dt
#       ~ |C_i| sum_m w_m exp(h_i(u_m) - log phi_q(t_m)),
#
# a product rule of n Gauss-Hermite nodes per dimension t_m with weights w_m
# for the standard normal weight function. When the posterior is normal the
# bracket is constant and one node is exact; the rule integrates exactly any
# polynomial of degree 2n - 1 in each coordinate times phi_q. Everything is in
# logs and summed by log-sum-exp, so no unit underflows.
#
# The one-dimensional rule of R/quadrature.R (equally spaced nodes at the
# posterior mean and standard deviation) serves the random-intercept latent
# transition model; this file serves the growth mixture models with random
# intercepts and slopes, q = 1 to 3, where a product of equally spaced rules
# would need far more nodes.
#
# References:
#   Golub, G. H., & Welsch, J. H. (1969). Calculation of Gauss quadrature
#     rules. Mathematics of Computation, 23, 221-230.
#   Liu, Q., & Pierce, D. A. (1994). A note on Gauss-Hermite quadrature.
#     Biometrika, 81, 624-629.
#   Pinheiro, J. C., & Bates, D. M. (1995). Approximations to the
#     log-likelihood function in the nonlinear mixed-effects model. Journal
#     of Computational and Graphical Statistics, 4, 12-35.

#' Gauss-Hermite nodes and weights for the standard normal weight
#'
#' The Golub-Welsch algorithm: the nodes are the eigenvalues of the Jacobi
#' matrix of the probabilists' Hermite polynomials (off-diagonal sqrt(k)),
#' and each weight is the squared first component of its eigenvector, so the
#' weights sum to one and `sum(w * f(t))` approximates `E f(T)`, T ~ N(0, 1).
#'
#' @param n_points Number of nodes, a whole number from 1 to 100.
#' @return A list with `nodes` (increasing) and `weights`.
#' @references Golub, G. H., & Welsch, J. H. (1969). Calculation of Gauss
#'   quadrature rules. Mathematics of Computation, 23, 221-230.
#' @noRd
.agh_hermite <- function(n_points) {
  stopifnot("`n_points` must be a single whole number from 1 to 100" =
              is.numeric(n_points) && length(n_points) == 1L &&
              is.finite(n_points) && n_points == round(n_points) &&
              n_points >= 1 && n_points <= 100)
  n_points <- as.integer(n_points)
  if (n_points == 1L) return(list(nodes = 0, weights = 1))
  jacobi <- matrix(0, n_points, n_points)
  off <- sqrt(seq_len(n_points - 1L))
  jacobi[cbind(seq_len(n_points - 1L), seq_len(n_points - 1L) + 1L)] <- off
  jacobi[cbind(seq_len(n_points - 1L) + 1L, seq_len(n_points - 1L))] <- off
  decomposition <- eigen(jacobi, symmetric = TRUE)
  order <- order(decomposition$values)
  nodes <- decomposition$values[order]
  # Symmetrize: the rule is exactly symmetric, the eigensolver only nearly.
  nodes <- (nodes - rev(nodes)) / 2
  weights <- decomposition$vectors[1L, order]^2
  weights <- (weights + rev(weights)) / 2
  list(nodes = nodes, weights = weights / sum(weights))
}

#' A product Gauss-Hermite rule in q dimensions
#'
#' @param n_points Nodes per dimension.
#' @param n_random Number of dimensions q: the rule has `n_points^q` nodes, so
#'   its callers bound q (`.gi_integration()`); beyond three dimensions the
#'   Monte Carlo rule of R/quadrature-monte-carlo.R is the practical one.
#' @param prune Relative weight below which a product node is dropped; 0
#'   (the default) keeps every node, the exact product rule. Only for a rule
#'   used where it stands, at the prior, on a bounded integrand: there a
#'   node's contribution is at most its weight, and dropping those below
#'   1e-12 of the largest costs at most that fraction of the integral. Never
#'   for an adaptive rule: moved to a unit's posterior, a node contributes
#'   w_m / phi(t_m) times the integrand, which grows towards the tails while
#'   w_m vanishes, and an integrand with tails heavier than its normal
#'   approximation (a cluster's product of mixtures) has real mass there.
#'   A rule of 40 points pruned at 1e-12 keeps 28, and was further from the
#'   integral than 19 whole points (review 2026-12-13).
#' @return A list with `nodes` (an `M x q` matrix of standard normal nodes),
#'   `log_weight` (log w_m - log phi_q(t_m), one per node), `n_points` and
#'   `n_random`.
#' @noRd
.agh_rule <- function(n_points, n_random, prune = 0) {
  stopifnot(
    "`n_random` must be a positive whole number" = is.numeric(n_random) &&
      length(n_random) == 1L && is.finite(n_random) && n_random >= 1 &&
      n_random == round(n_random),
    "`prune` must be a single number in [0, 1)" = is.numeric(prune) &&
      length(prune) == 1L && is.finite(prune) && prune >= 0 && prune < 1)
  base <- .agh_hermite(n_points)
  grid <- as.matrix(expand.grid(rep(list(base$nodes), n_random), KEEP.OUT.ATTRS = FALSE))
  log_w <- rowSums(as.matrix(expand.grid(rep(list(log(base$weights)), n_random),
                                         KEEP.OUT.ATTRS = FALSE)))
  keep <- log_w >= max(log_w) + log(prune)
  grid <- grid[keep, , drop = FALSE]
  log_w <- log_w[keep]
  dimnames(grid) <- NULL
  list(nodes = grid,
       log_weight = log_w - rowSums(stats::dnorm(grid, log = TRUE)),
       n_points = as.integer(n_points), n_random = as.integer(n_random))
}

#' Batched Cholesky factors of small symmetric positive definite matrices
#'
#' A matrix that is not positive definite, or not finite, has no factor: its
#' row of the result is the identity's and it is flagged in the `"failed"`
#' attribute, so one unit's failure does not stop the others'.
#'
#' @param matrices A `units x q^2` matrix: row i holds unit i's q x q matrix
#'   in column-major order.
#' @param q The dimension.
#' @return The lower Cholesky factors in the same layout (upper entries 0),
#'   with a logical attribute `"failed"`, one per unit.
#' @noRd
.agh_batch_cholesky <- function(matrices, q) {
  at <- function(a, b) a + (b - 1L) * q
  n_units <- nrow(matrices)
  failed <- rowSums(!is.finite(matrices)) > 0
  matrices[failed, ] <- rep(as.vector(diag(q)), each = sum(failed))
  # The recursion runs over the q (at most 3) columns of the factor: each
  # column needs the ones before it, so it is a fold, not a map.
  state <- Reduce(function(current, j) {
    factor <- current$factor
    previous <- seq_len(j - 1L)
    square <- matrices[, at(j, j)] - rowSums(factor[, at(j, previous), drop = FALSE]^2)
    # A pivot that is not positive ends the unit's factorization; it is held
    # at one so the remaining columns stay finite, and the unit is flagged.
    lost <- !(is.finite(square) & square > 0)
    square[lost] <- 1
    factor[, at(j, j)] <- sqrt(square)
    below <- if (j < q) seq.int(j + 1L, q) else integer()
    factor[, at(below, j)] <- vapply(below, function(i) {
      (matrices[, at(i, j)] - rowSums(factor[, at(i, previous), drop = FALSE] *
                                        factor[, at(j, previous), drop = FALSE])) /
        factor[, at(j, j)]
    }, numeric(n_units))
    list(factor = factor, failed = current$failed | lost)
  }, seq_len(q), list(factor = matrix(0, n_units, q * q), failed = failed))
  factor <- state$factor
  factor[state$failed, ] <- rep(as.vector(diag(q)), each = sum(state$failed))
  attr(factor, "failed") <- state$failed
  factor
}

#' Batched triangular solves with the factors of `.agh_batch_cholesky()`
#'
#' @param factor Lower factors R, `units x q^2`.
#' @param right Right-hand sides, `units x q`.
#' @param transpose `FALSE` solves R x = right; `TRUE` solves R' x = right.
#' @return The solutions, `units x q`.
#' @noRd
.agh_batch_solve <- function(factor, right, q, transpose = FALSE) {
  at <- function(a, b) a + (b - 1L) * q
  order <- if (transpose) rev(seq_len(q)) else seq_len(q)
  solution <- matrix(0, nrow(right), q)
  # Forward (or back) substitution over the q coordinates: each needs those
  # solved before it.
  Reduce(function(current, j) {
    done <- if (transpose) seq_len(q)[seq_len(q) > j] else seq_len(j - 1L)
    known <- if (transpose) factor[, at(done, j), drop = FALSE] else
      factor[, at(j, done), drop = FALSE]
    current[, j] <- (right[, j] - rowSums(known * current[, done, drop = FALSE])) /
      factor[, at(j, j)]
    current
  }, order, solution)
}

#' Each unit's posterior mode of standard normal random effects
#'
#' Damped Newton steps on h(u) = l(u) - u'u / 2 for every unit at once.
#' `derivatives(u)` returns the unit log likelihoods `value` at the
#' units-by-q matrix `u`, their gradients `gradient` (units x q) and a
#' positive semidefinite approximation `information` (units x q^2) of minus
#' their Hessian; an expected (Fisher) information is enough, since the mode
#' and the curvature only place the nodes, and with it the Newton direction
#' is always an ascent direction. Where minus the Hessian itself is not
#' positive semidefinite everywhere (a zero-inflated count), `information`
#' may be the exact one, for Newton's rate near the mode, with a positive
#' semidefinite `fallback` in the same layout: a unit whose I + information
#' has no Cholesky factor takes its step, and its nodes' spread, from the
#' fallback.
#'
#' Each unit has its own line search along its direction d: the full step is
#' halved until h rises by at least 1e-4 of the rise its slope predicts
#' (Armijo), and a full step that leaves the slope along d above a tenth of
#' what it was is doubled while h keeps rising. The doubling matters where
#' the likelihood is exponential in u (a zero count under a large mean):
#' there a Newton step has length one however far the mode is. A unit at
#' h = -Inf (a density that underflowed) takes its full steps until h is
#' finite.
#'
#' A unit has converged when its Newton step is below `tol` in every
#' coordinate. It has not when no step along its direction raises h (it then
#' stays where it is), when its curvature has no Cholesky factor (it is then
#' given the prior's, the identity: the rule stays a valid one, only less
#' well placed) or when `max_iter` steps did not suffice. `unit_converged`
#' reports each unit; the caller decides what a failure means.
#'
#' @param derivatives Function of `u` as above.
#' @param start Units-by-q starting values.
#' @param max_iter Maximum Newton steps.
#' @param tol Stop when every unit's Newton step is below this, in standard
#'   units.
#' @return A list with `mode` (units x q), `factor` (units x q^2, the lower
#'   Cholesky factor R of the curvature I + information at the mode),
#'   `objective` (h at the mode), `unit_converged` (one per unit),
#'   `converged` (all of them) and `iterations`.
#' @noRd
.agh_mode <- function(derivatives, start, max_iter = 500L, tol = 1e-8) {
  q <- ncol(start)
  n_units <- nrow(start)
  identity <- as.vector(diag(q))
  fields <- c("u", "value", "gradient", "information", "fallback", "objective", "force")
  evaluate <- function(u) {
    at <- derivatives(u)
    at$u <- u
    at$objective <- at$value - rowSums(u^2) / 2
    # The gradient of h: that of the likelihood less u.
    at$force <- at$gradient - u
    at[intersect(fields, names(at))]
  }
  # Rows `rows` of every field of `from` into `into`.
  take <- function(into, from, rows) {
    if (!any(rows)) return(into)
    into$u[rows, ] <- from$u[rows, ]
    into$gradient[rows, ] <- from$gradient[rows, ]
    into$information[rows, ] <- from$information[rows, ]
    if (!is.null(from$fallback)) into$fallback[rows, ] <- from$fallback[rows, ]
    into$force[rows, ] <- from$force[rows, ]
    into$value[rows] <- from$value[rows]
    into$objective[rows] <- from$objective[rows]
    into
  }
  newton <- function(state) {
    factor <- .agh_batch_cholesky(sweep(state$information, 2L, identity, "+"), q)
    lost <- attr(factor, "failed")
    if (any(lost) && !is.null(state$fallback)) {
      safe <- .agh_batch_cholesky(
        sweep(state$fallback[lost, , drop = FALSE], 2L, identity, "+"), q)
      factor[lost, ] <- safe
      lost[lost] <- attr(safe, "failed")
    }
    direction <- .agh_batch_solve(factor, state$force, q)
    direction <- .agh_batch_solve(factor, direction, q, transpose = TRUE)
    failed <- lost | rowSums(!is.finite(direction)) > 0
    direction[failed, ] <- 0
    list(factor = factor, direction = direction, failed = failed,
         size = apply(abs(direction), 1L, max))
  }
  # h must not be NaN, and must rise by `gain` (0 from h = -Inf, where any
  # step that is not NaN is taken).
  rises <- function(candidate, current, gain) {
    ok <- candidate >= current + gain - 1e-12 * (1 + abs(current))
    !is.na(ok) & ok
  }
  state <- evaluate(start)
  step <- newton(state)
  stuck <- rep(FALSE, n_units)
  iterations <- 0L
  # Newton's iteration: each step starts from the last.
  while (iterations < max_iter &&
         any(pending <- step$size >= tol & !step$failed & !stuck)) {
    iterations <- iterations + 1L
    direction <- step$direction * pending
    slope <- rowSums(state$force * direction)
    updated <- state
    waiting <- pending
    full <- rep(FALSE, n_units)
    scale <- rep(1, n_units)
    halvings <- 0L
    # Backtracking: every unit still waiting tries half its last step.
    while (any(waiting) && halvings <= 40L) {
      candidate <- evaluate(state$u + direction * (scale * waiting))
      accepted <- waiting & rises(candidate$objective, state$objective,
                                  1e-4 * scale * slope)
      updated <- take(updated, candidate, accepted)
      if (halvings == 0L) full <- accepted
      waiting <- waiting & !accepted
      scale[waiting] <- scale[waiting] / 2
      halvings <- halvings + 1L
    }
    stuck <- stuck | waiting
    # Forward tracking: a full step that hardly lowered the slope is doubled
    # while h keeps rising.
    growing <- full & is.finite(updated$objective) &
      rowSums(updated$force * direction) > 0.1 * slope
    scale <- rep(2, n_units)
    doublings <- 0L
    while (any(growing) && doublings < 60L) {
      candidate <- evaluate(state$u + direction * (scale * growing))
      better <- growing & !is.na(candidate$objective) &
        candidate$objective > updated$objective
      updated <- take(updated, candidate, better)
      growing <- better & rowSums(candidate$force * direction) > 0
      scale <- scale * 2
      doublings <- doublings + 1L
    }
    state <- updated
    step <- newton(state)
  }
  unit_converged <- step$size < tol & !step$failed & !stuck
  list(mode = state$u, factor = step$factor, objective = state$objective,
       unit_converged = unit_converged, converged = all(unit_converged),
       iterations = iterations)
}

#' The better of several mode searches, unit by unit
#'
#' A posterior with more than one mode (a zero-inflated count: the zeros
#' structural, or from a count part with a small mean) is searched from
#' several starting points; each unit keeps the search that ended highest.
#' @param derivatives As in `.agh_mode()`.
#' @param starts A list of units-by-q starting values.
#' @return As `.agh_mode()`.
#' @noRd
.agh_mode_best <- function(derivatives, starts) {
  found <- lapply(starts, function(start) .agh_mode(derivatives, start))
  if (length(found) == 1L) return(found[[1L]])
  objective <- vapply(found, function(f) {
    ifelse(is.na(f$objective), -Inf, f$objective)
  }, numeric(nrow(starts[[1L]]))) |> matrix(ncol = length(found))
  best <- max.col(objective, ties.method = "first")
  pick <- function(field) {
    Reduce(function(current, s) {
      rows <- best == s
      if (is.matrix(current)) current[rows, ] <- found[[s]][[field]][rows, ] else
        current[rows] <- found[[s]][[field]][rows]
      current
    }, seq_along(found)[-1L], found[[1L]][[field]])
  }
  factor <- pick("factor")
  attr(factor, "failed") <- NULL
  unit_converged <- pick("unit_converged")
  list(mode = pick("mode"), factor = factor, objective = pick("objective"),
       unit_converged = unit_converged, converged = all(unit_converged),
       iterations = max(vapply(found, `[[`, integer(1), "iterations")))
}

#' Each unit's adaptive nodes and their log weights
#'
#' Unit i's nodes are u_im = u_hat_i + C_i t_m with C_i = R_i^-T, so that
#' C_i C_i' = (R_i R_i')^-1, and its log weights are log |C_i| + log w_m -
#' log phi_q(t_m) + log phi_q(u_im): everything of the integrand but the
#' conditional likelihood.
#'
#' @param mode Units-by-q posterior modes.
#' @param factor Units-by-q^2 lower factors R of the posterior curvature.
#' @param rule Result of `.agh_rule()` or of `.agh_rule_monte_carlo()`.
#' @return A list with `u` (a list of q units-by-nodes matrices, one per
#'   coordinate) and `log_weight` (units by nodes).
#' @noRd
.agh_nodes <- function(mode, factor, rule) {
  q <- ncol(mode)
  n_units <- nrow(mode)
  n_nodes <- nrow(rule$nodes)
  at <- function(a, b) a + (b - 1L) * q
  log_det <- -rowSums(log(factor[, at(seq_len(q), seq_len(q)), drop = FALSE]))
  # C t for every unit and node: solve R' x = t node by node, coordinate-wise.
  # A rule with a set of nodes for each unit (`unit_nodes`, a Monte Carlo
  # rule) gives unit i the set (i - 1) %% n_sets + 1: the units of a mixture
  # are persons within classes, and a person has the same set in each.
  set <- if (!is.null(rule$unit_nodes)) {
    stopifnot("the units must be a multiple of the rule's sets of nodes" =
                n_units %% nrow(rule$weight) == 0L)
    (seq_len(n_units) - 1L) %% nrow(rule$weight) + 1L
  }
  standard <- function(m) {
    if (is.null(set)) return(matrix(rule$nodes[m, ], n_units, q, byrow = TRUE))
    vapply(rule$unit_nodes, function(t) t[set, m], numeric(n_units)) |>
      matrix(n_units, q)
  }
  offsets <- lapply(seq_len(n_nodes), function(m) {
    .agh_batch_solve(factor, standard(m), q, transpose = TRUE)
  })
  u <- lapply(seq_len(q), function(a) {
    mode[, a] + vapply(offsets, function(offset) offset[, a], numeric(n_units))
  }) |> lapply(matrix, nrow = n_units, ncol = n_nodes)
  log_phi <- Reduce(`+`, lapply(u, stats::dnorm, log = TRUE))
  list(u = u, log_weight = log_det + log_phi +
         (if (is.null(set)) matrix(rule$log_weight, n_units, n_nodes, byrow = TRUE)
          else rule$log_weight[set, , drop = FALSE]))
}

#' Marginal log likelihoods and the nodes' posterior weights
#'
#' @param log_values Units-by-nodes conditional log likelihoods at the nodes.
#' @param log_weight Units-by-nodes log weights from `.agh_nodes()`.
#' @return A list with `log_likelihood` (one per unit) and `posterior`
#'   (units by nodes, each row summing to one).
#' @noRd
.agh_marginal <- function(log_values, log_weight) {
  stopifnot("`log_values` must match the nodes" =
              is.matrix(log_values) && identical(dim(log_values), dim(log_weight)))
  total <- log_values + log_weight
  if (any(is.nan(total)) || any(total == Inf)) {
    stop(errorCondition(
      "The conditional likelihood is not finite at a quadrature node.",
      class = "latents_vanished_density", call = NULL))
  }
  log_likelihood <- .latents_log_sum_exp(total)
  # A unit whose density is zero at every node has no node posterior: its
  # weights are zero, not -Inf - -Inf.
  posterior <- exp(total - log_likelihood)
  posterior[!is.finite(log_likelihood), ] <- 0
  list(log_likelihood = log_likelihood, posterior = posterior)
}

#' Integrate a unit-wise log likelihood over normal random effects
#'
#' The whole rule in one call, for testing and for callers with a closed-form
#' conditional likelihood: modes, nodes, marginal.
#'
#' @param log_conditional Function of a list of q units-by-nodes matrices of
#'   standard normal effect values returning the units-by-nodes conditional
#'   log likelihoods.
#' @param derivatives Function of a units-by-q matrix as in `.agh_mode()`.
#' @param n_units Number of units.
#' @param rule Result of `.agh_rule()`.
#' @return The result of `.agh_marginal()`, with the `nodes` and the mode
#'   search's `unit_converged`.
#' @noRd
.agh_integrate <- function(log_conditional, derivatives, n_units, rule) {
  located <- .agh_mode(derivatives, matrix(0, n_units, rule$n_random))
  nodes <- .agh_nodes(located$mode, located$factor, rule)
  c(.agh_marginal(log_conditional(nodes$u), nodes$log_weight),
    list(nodes = nodes, unit_converged = located$unit_converged))
}
