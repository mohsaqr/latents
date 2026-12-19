# Base-R references of the random-intercept latent transition model with
# binary items (Muthen & Asparouhov 2022), written from the model's
# definition and independent of the package:
#
#   logit P(u_itd = 1 | s_it = s, eta_i) = nu[s, d] + lambda[d] * eta_i,
#   eta_i ~ N(0, 1); s_i1 ~ initial; s_it | s_i,t-1 ~ transition (one matrix).
#
# The likelihood of a person is the integral over eta of the sum, over every
# sequence of states, of the sequence's probability times the probability of
# the person's responses along it. A missing response contributes a factor
# of one.

#' Gauss-Hermite nodes and weights for a standard normal (Golub & Welsch 1969)
#' @param n_nodes Number of nodes.
#' @return A list with `nodes` and `weights` (the weights sum to 1).
ri_normal_quadrature <- function(n_nodes) {
  stopifnot("`n_nodes` must be a single integer >= 2" =
              length(n_nodes) == 1L && is.finite(n_nodes) && n_nodes >= 2)
  index <- seq_len(n_nodes - 1L)
  jacobi <- matrix(0, n_nodes, n_nodes)
  jacobi[cbind(index, index + 1L)] <- sqrt(index)
  jacobi[cbind(index + 1L, index)] <- sqrt(index)
  decomposition <- eigen(jacobi, symmetric = TRUE)
  list(nodes = decomposition$values, weights = decomposition$vectors[1L, ]^2)
}

#' The distinct response patterns of a long data set, with their counts
#' @param data Data frame with `id`, `time` and the item columns (0/1/NA),
#'   every person at every occasion.
#' @param items Item names.
#' @param weights Optional name of a column with a weight per person.
#' @return A list: `responses`, a patterns x occasions x items array, and
#'   `count`, the (weighted) number of persons with each pattern.
ri_patterns <- function(data, items, weights = NULL) {
  ordered <- data[order(data$id, data$time), ]
  n_occasions <- length(unique(ordered$time))
  n_persons <- length(unique(ordered$id))
  stopifnot("every person must have every occasion" =
              nrow(ordered) == n_persons * n_occasions &&
              all(table(ordered$id) == n_occasions))
  # One row per person: occasion 1's items, then occasion 2's, ...
  wide <- matrix(t(as.matrix(ordered[items])), n_persons, byrow = TRUE)
  label <- apply(wide, 1L, paste, collapse = " ")
  distinct <- !duplicated(label)
  person_weight <- if (is.null(weights)) rep(1, n_persons) else
    ordered[[weights]][seq(1L, nrow(ordered), by = n_occasions)]
  list(responses = aperm(array(t(wide[distinct, , drop = FALSE]),
                               c(length(items), n_occasions, sum(distinct))), c(3L, 2L, 1L)),
       count = as.vector(tapply(person_weight, factor(label, levels = label[distinct]), sum)))
}

#' Log likelihood by a sum over every state sequence at each quadrature node
#' @param data,items,weights As in `ri_patterns()`.
#' @param nu States x items matrix of intercepts.
#' @param lambda Loadings of the person's intercept.
#' @param initial Initial state probabilities.
#' @param transition Transition matrix (rows sum to 1).
#' @param n_nodes Number of Gauss-Hermite nodes.
#' @return The log likelihood (weighted by `weights` when given).
ri_path_loglik <- function(data, items, nu, lambda, initial, transition, n_nodes = 801L,
                           weights = NULL) {
  patterns <- ri_patterns(data, items, weights)
  responses <- patterns$responses
  n_patterns <- dim(responses)[1L]
  n_occasions <- dim(responses)[2L]
  n_states <- nrow(nu)
  stopifnot(
    "`nu` must have one column per item" = ncol(nu) == length(items),
    "`lambda` must have one value per item" = length(lambda) == length(items),
    "`initial` must sum to 1" = isTRUE(all.equal(sum(initial), 1)),
    "`transition` rows must sum to 1" =
      isTRUE(all.equal(unname(rowSums(transition)), rep(1, n_states))))
  paths <- as.matrix(expand.grid(rep(list(seq_len(n_states)), n_occasions)))
  path_probability <- apply(paths, 1L, \(path) {
    initial[path[1L]] * prod(transition[cbind(path[-n_occasions], path[-1L])])
  })
  seen <- !is.na(responses)
  answered <- replace(responses, !seen, 0)
  # P(responses of occasion t | state s, eta) for every pattern.
  emission <- function(occasion, state, eta) {
    probability <- stats::plogis(nu[state, ] + lambda * eta)
    yes <- matrix(answered[, occasion, ], n_patterns)
    there <- matrix(seen[, occasion, ], n_patterns)
    cell <- ifelse(there, ifelse(yes == 1, rep(probability, each = n_patterns),
                                 rep(1 - probability, each = n_patterns)), 1)
    # The product over the items, as the exponential of a row sum.
    exp(rowSums(log(cell)))
  }
  at_node <- function(eta) {
    by_state <- lapply(seq_len(n_occasions), \(occasion) {
      vapply(seq_len(n_states), \(state) emission(occasion, state, eta), numeric(n_patterns))
    })
    along <- vapply(seq_len(nrow(paths)), \(row) {
      Reduce(`*`, lapply(seq_len(n_occasions), \(occasion) {
        matrix(by_state[[occasion]], n_patterns)[, paths[row, occasion]]
      }))
    }, numeric(n_patterns))
    as.vector(matrix(along, n_patterns) %*% path_probability)
  }
  quadrature <- ri_normal_quadrature(n_nodes)
  conditional <- vapply(quadrature$nodes, at_node, numeric(n_patterns))
  sum(patterns$count * log(as.vector(matrix(conditional, n_patterns) %*% quadrature$weights)))
}

#' A solution in canonical form
#'
#' State labels and the sign of the person's intercept are arbitrary. States
#' are renumbered by decreasing mean intercept (`rank1` has the highest) and
#' the loading vector is given a positive sum.
#' @param nu States x items intercepts; `lambda` loadings; `initial`,
#'   `transition` the chain; `items` the item names; `nu_se`, `lambda_se`
#'   standard errors.
#' @return Data frame (quantity, value, se): `nu[rank r,item]` and
#'   `lambda[item]` with standard errors, `initial_prob[rank r]` and
#'   `transition_prob[rank r->rank r']` without.
ri_canonical_table <- function(nu, lambda, initial, transition, items, nu_se, lambda_se) {
  n_states <- nrow(nu)
  states <- seq_len(n_states)
  ranking <- order(rowMeans(nu), decreasing = TRUE)
  moves <- expand.grid(from = states, to = states)
  rbind(
    data.frame(quantity = sprintf("nu[rank%d,%s]", rep(states, times = length(items)),
                                  rep(items, each = n_states)),
               value = as.vector(nu[ranking, , drop = FALSE]),
               se = as.vector(nu_se[ranking, , drop = FALSE])),
    data.frame(quantity = sprintf("lambda[%s]", items),
               value = if (sum(lambda) < 0) -lambda else lambda, se = lambda_se),
    data.frame(quantity = sprintf("initial_prob[rank%d]", states), value = initial[ranking],
               se = NA_real_),
    data.frame(quantity = sprintf("transition_prob[rank%d->rank%d]", moves$from, moves$to),
               value = transition[ranking, ranking, drop = FALSE][cbind(moves$from, moves$to)],
               se = NA_real_))
}

#' The parameter matrices of a fit, read from its accessors
#' @param fit A fit of `lta(random_intercept = TRUE)` with binary items.
#' @param type The covariance of `vcov()` the standard errors come from.
#' @return A list: `nu`, `lambda`, `initial`, `transition` and the standard
#'   errors `nu_se`, `lambda_se`.
ri_fit_parameters <- function(fit, type = "observed") {
  items <- fit$vars
  profiles <- seq_len(fit$n_profiles)
  estimate <- coef(fit)
  error <- sqrt(diag(vcov(fit, type = type)))
  cells <- sprintf("intercept.profile_%d.%s", rep(profiles, each = length(items)),
                   rep(items, times = length(profiles)))
  loadings <- sprintf("loading.%s", items)
  stopifnot("coef() and vcov() name every intercept and loading" =
              all(c(cells, loadings) %in% names(estimate)) &&
              all(c(cells, loadings) %in% names(error)))
  initial <- get_results(fit, "initial")
  moves <- get_results(fit, "transitions")
  transition <- matrix(0, length(profiles), length(profiles))
  transition[cbind(moves$from, moves$to)] <- moves$probability
  list(nu = matrix(estimate[cells], length(profiles), byrow = TRUE),
       nu_se = matrix(error[cells], length(profiles), byrow = TRUE),
       lambda = unname(estimate[loadings]), lambda_se = unname(error[loadings]),
       initial = initial$probability[match(profiles, initial$profile)], transition = transition)
}

#' A fit in canonical form
#' @inheritParams ri_fit_parameters
#' @return The table of `ri_canonical_table()`.
ri_canonical <- function(fit, type = "observed") {
  p <- ri_fit_parameters(fit, type)
  ri_canonical_table(p$nu, p$lambda, p$initial, p$transition, fit$vars, p$nu_se, p$lambda_se)
}
