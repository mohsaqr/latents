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
#' @param n_random Number of dimensions q (1 to 3).
#' @param prune Relative weight below which a product node is dropped; 0
#'   keeps every node (the exact product rule). Dropping nodes whose weight
#'   is below 1e-12 of the largest costs at most that fraction of the
#'   integral for an integrand bounded on the rule, and halves a 15-point
#'   rule in two dimensions.
#' @return A list with `nodes` (an `M x q` matrix of standard normal nodes),
#'   `log_weight` (log w_m - log phi_q(t_m), one per node), `n_points` and
#'   `n_random`.
#' @noRd
.agh_rule <- function(n_points, n_random, prune = 0) {
  stopifnot(
    "`n_random` must be 1, 2 or 3" = is.numeric(n_random) && length(n_random) == 1L &&
      n_random %in% 1:3,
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
#' @param matrices A `units x q^2` matrix: row i holds unit i's q x q matrix
#'   in column-major order.
#' @param q The dimension.
#' @return The lower Cholesky factors in the same layout (upper entries 0),
#'   or `NULL` when some matrix is not positive definite.
#' @noRd
.agh_batch_cholesky <- function(matrices, q) {
  at <- function(a, b) a + (b - 1L) * q
  factor <- matrix(0, nrow(matrices), q * q)
  # The recursion runs over the q (at most 3) columns of the factor: each
  # column needs the ones before it, so it is a fold, not a map.
  factor <- Reduce(function(current, j) {
    previous <- seq_len(j - 1L)
    square <- matrices[, at(j, j)] -
      rowSums(current[, at(j, previous), drop = FALSE]^2)
    if (any(!(square > 0))) return(NULL)
    current[, at(j, j)] <- sqrt(square)
    below <- if (j < q) seq.int(j + 1L, q) else integer()
    current[, at(below, j)] <- vapply(below, function(i) {
      (matrices[, at(i, j)] - rowSums(current[, at(i, previous), drop = FALSE] *
                                         current[, at(j, previous), drop = FALSE])) /
        current[, at(j, j)]
    }, numeric(nrow(matrices)))
    current
  }, seq_len(q), factor, accumulate = FALSE)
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
#' Newton's method on h(u) = l(u) - u'u / 2 for every unit at once, with the
#' step halved for a unit whose h would fall. `derivatives(u)` returns the
#' unit log likelihoods `value` at the units-by-q matrix `u`, their gradients
#' `gradient` (units x q) and a positive definite approximation `information`
#' (units x q^2) of minus their Hessian; an expected (Fisher) information is
#' enough, since the mode only places the nodes.
#'
#' @param derivatives Function of `u` as above.
#' @param start Units-by-q starting values.
#' @param max_iter Maximum Newton steps.
#' @param tol Stop when every step is below this, in standard units.
#' @return A list with `mode` (units x q), `factor` (units x q^2, the lower
#'   Cholesky factor R of the curvature I + information at the mode) and
#'   `converged`.
#' @noRd
.agh_mode <- function(derivatives, start, max_iter = 50L, tol = 1e-6) {
  q <- ncol(start)
  identity <- as.vector(diag(q))
  curvature <- function(info) sweep(info, 2L, identity, "+")
  objective <- function(at) at$value - rowSums(at$u^2) / 2
  evaluate <- function(u) c(list(u = u), derivatives(u))
  state <- evaluate(start)
  step_once <- function(state) {
    factor <- .agh_batch_cholesky(curvature(state$information), q)
    if (is.null(factor)) {
      stop(errorCondition("The curvature of a random-effect posterior is not positive definite.",
                          class = "latents_vanished_density", call = NULL))
    }
    direction <- .agh_batch_solve(factor, state$gradient - state$u, q)
    direction <- .agh_batch_solve(factor, direction, q, transpose = TRUE)
    current <- objective(state)
    # Step halving per unit: a unit keeps the largest of 1, 1/2, ... 1/2^10
    # that does not lower its objective, or stays where it is.
    scale <- rep(1, nrow(direction))
    pending <- rep(TRUE, nrow(direction))
    trial <- state
    halvings <- 0L
    while (any(pending) && halvings <= 10L) {
      candidate <- evaluate(state$u + direction * scale)
      better <- is.finite(objective(candidate)) &
        objective(candidate) >= current - 1e-12 * (1 + abs(current))
      accept <- pending & better
      trial$u[accept, ] <- candidate$u[accept, ]
      trial$value[accept] <- candidate$value[accept]
      trial$gradient[accept, ] <- candidate$gradient[accept, , drop = FALSE]
      trial$information[accept, ] <- candidate$information[accept, , drop = FALSE]
      pending <- pending & !better
      scale[pending] <- scale[pending] / 2
      halvings <- halvings + 1L
    }
    moved <- rowSums(abs(trial$u - state$u))
    list(state = trial, moved = max(moved))
  }
  iterations <- 0L
  converged <- FALSE
  while (iterations < max_iter && !converged) {
    iterations <- iterations + 1L
    result <- step_once(state)
    state <- result$state
    converged <- result$moved < tol
  }
  factor <- .agh_batch_cholesky(curvature(state$information), q)
  if (is.null(factor)) {
    stop(errorCondition("The curvature of a random-effect posterior is not positive definite.",
                        class = "latents_vanished_density", call = NULL))
  }
  list(mode = state$u, factor = factor, converged = converged)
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
#' @param rule Result of `.agh_rule()`.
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
  offsets <- lapply(seq_len(n_nodes), function(m) {
    .agh_batch_solve(factor, matrix(rule$nodes[m, ], n_units, q, byrow = TRUE), q,
                     transpose = TRUE)
  })
  u <- lapply(seq_len(q), function(a) {
    mode[, a] + vapply(offsets, function(offset) offset[, a], numeric(n_units))
  }) |> lapply(matrix, nrow = n_units, ncol = n_nodes)
  log_phi <- Reduce(`+`, lapply(u, stats::dnorm, log = TRUE))
  list(u = u, log_weight = log_det + log_phi +
         matrix(rule$log_weight, n_units, n_nodes, byrow = TRUE))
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
  list(log_likelihood = log_likelihood, posterior = exp(total - log_likelihood))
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
#' @return The result of `.agh_marginal()`, with the `nodes`.
#' @noRd
.agh_integrate <- function(log_conditional, derivatives, n_units, rule) {
  located <- .agh_mode(derivatives, matrix(0, n_units, rule$n_random))
  nodes <- .agh_nodes(located$mode, located$factor, rule)
  c(.agh_marginal(log_conditional(nodes$u), nodes$log_weight), list(nodes = nodes))
}
