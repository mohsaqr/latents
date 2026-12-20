# Independent reference for predictions of mixtures with random effects that
# are integrated numerically (tests of predict() in test-growth-integrated.R
# and test-growth-two-part.R): every integral over the random effects b = L u,
# u standard normal, is the trapezoidal sum over a fixed square grid of u.
# The grid is not placed at a person's mode and is not a Gauss-Hermite rule,
# so it shares neither the nodes nor the placement of latents' adaptive
# quadrature. Nothing here calls a function of latents.

#' A square grid of standard-normal coordinates with trapezoidal weights
#' @param n_effects Number of random effects.
#' @param half_width,step The grid is `seq(-half_width, half_width, by = step)`
#'   in every coordinate; the integrand is below 1e-14 of its peak at the edge.
#' @return A list with `nodes` (points by effects) and `weights` (the normal
#'   density times the cell volume; they sum to one within 1e-14).
dense_grid <- function(n_effects, half_width = 8, step = 0.1) {
  stopifnot("`n_effects` must be one positive whole number" =
              length(n_effects) == 1L && n_effects >= 1 && n_effects == floor(n_effects))
  axis <- seq(-half_width, half_width, by = step)
  nodes <- unname(as.matrix(expand.grid(rep(list(axis), n_effects))))
  list(nodes = nodes,
       weights = exp(rowSums(stats::dnorm(nodes, log = TRUE))) * step^n_effects)
}

#' One person in one class: marginal likelihood and posterior means on the grid
#' @param eta The rows' linear predictors at b = 0.
#' @param z The rows' random-effects design (rows by effects).
#' @param factor Lower-triangular Cholesky factor of the effects' covariance.
#' @param grid A [dense_grid()].
#' @param log_density Function of the rows-by-points linear predictors: the
#'   rows' log densities of the person's outcomes there (zero for a row
#'   without an outcome).
#' @param response Function of the same matrix: the means to average, any
#'   number of rows by points.
#' @return A list: `log_marginal`; `effects`, E(b | y); `conditional`,
#'   E(response | y); `marginal`, E(response) over the prior of b.
dense_person <- function(eta, z, factor, grid, log_density, response) {
  stopifnot("`z` must have one row per linear predictor" = nrow(z) == length(eta),
            "`factor` must be square, one row per column of `z`" =
              all(dim(factor) == ncol(z)))
  at <- eta + z %*% factor %*% t(grid$nodes)
  log_joint <- colSums(log_density(at)) + log(grid$weights)
  top <- max(log_joint)
  node_posterior <- exp(log_joint - top)
  total <- sum(node_posterior)
  node_posterior <- node_posterior / total
  means <- response(at)
  list(log_marginal = top + log(total),
       effects = drop(factor %*% crossprod(grid$nodes, node_posterior)),
       conditional = drop(means %*% node_posterior),
       marginal = drop(means %*% grid$weights))
}

#' Posterior class probabilities from log priors and log marginal likelihoods
#' @param log_joint Persons by classes: log prior plus log marginal likelihood.
#' @return The same shape, rows summing to one.
dense_posterior <- function(log_joint) {
  top <- apply(log_joint, 1L, max)
  weights <- exp(log_joint - top)
  weights / rowSums(weights)
}
