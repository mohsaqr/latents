# Two-level growth mixtures with a cluster effect on the class logits and with
# classes of clusters, beside the cluster random intercept.
#
# Occasions within persons within clusters. Person i of cluster j in growth
# class k, the cluster in cluster class g:
#
#   y_ij = X_ij beta_k + Z_ij b_ij + (d_g + u_j) + e_ij,
#   b_ij ~ N(0, G_k),  e_ij ~ N(0, D_k),  u_j ~ N(0, tau2),
#   P(class k | x_ij, v_j) = softmax_k(w_ij' gamma_k + lambda_k v_j),  v_j ~ N(0, 1),
#   P(cluster class g | z_j) = softmax_g(z_j' delta_g),
#
# with gamma_1 = 0, lambda_1 = 0, d_1 = 0 and delta_1 = 0. `random_membership`
# frees the loadings lambda (with two classes lambda_2^2 is the variance of
# the class logit between clusters: Mplus User's Guide example 10.9);
# `n_group_classes` gives the clusters classes that shift the growth
# intercept, with `group_membership` their covariates (example 10.10). u and v
# are independent.
#
# Given u, the log density of person i in class k is the exact quadratic of
# R/growth-cluster-random.R, so a cluster's likelihood given (u, v) costs a
# sum over its persons and classes. The two effects are integrated by the
# product of two equally spaced rules (R/quadrature.R), each placed at the
# cluster's posterior mean and spread by its posterior standard deviation in
# that effect, separately for every cluster class. Left to the fit, the rule
# has 31 points an effect and is doubled while doubling still moves the log
# likelihood at the estimates by more than 1e-5: on User's Guide example
# 10.10 one cluster of the hundred is 6e-3 off at 31 points, and 61 points
# agree with a fixed grid of 401 by 401 to 1e-6. The search differentiates
# the likelihood on nodes held where the placement put them at the point of
# differentiation: on fixed nodes the likelihood is a smooth function of the
# parameters, with the gradient of `.gcc_score()`, and the nodes move again at
# every new point.
#
# Reference: Muthen, B., & Asparouhov, T. (2009). Multilevel regression
# mixture analysis. Journal of the Royal Statistical Society, Series A, 172,
# 639-657.

#' Whether the caller asks for the model of this file
#' @param arguments The evaluated arguments of [mixture_regression()].
#' @param supplied Names of the arguments the caller gave.
#' @return `TRUE` or `FALSE`.
#' @noRd
.gcc_requested <- function(arguments, supplied) {
  ("random_membership" %in% supplied && !isFALSE(arguments$random_membership)) ||
    ("n_group_classes" %in% supplied &&
       !identical(as.numeric(arguments$n_group_classes), 1))
}

#' The quadrature rule of each of the two cluster effects
#' @param integration_points `NULL` (31, the rule the fit starts from and
#'   refines) or an odd whole number from 5 to 101.
#' @return A rule of `.quadrature_rule()`; raises `latents_bad_argument`.
#' @noRd
.gcc_rule <- function(integration_points) {
  if (is.null(integration_points)) return(.quadrature_rule(31L))
  .gcr_rule(integration_points)
}

#' The design of the cluster classes: one row per cluster
#'
#' @param group_membership A one-sided formula, variable names or `NULL`.
#' @param rows The rows of the fit.
#' @param row_cluster Each row's cluster, `1..n_clusters`.
#' @return A clusters-by-terms matrix with an intercept column; raises
#'   `latents_bad_data` for a missing value or a term that varies within a
#'   cluster, `latents_bad_argument` for a variable `data` does not have.
#' @noRd
.gcc_group_design <- function(group_membership, rows, row_cluster) {
  n_clusters <- max(row_cluster)
  formula <- .mixture_as_formula(group_membership, "group_membership") %||% ~ 1
  .latents_require(
    "`group_membership` must be variable names or a one-sided formula" =
      inherits(formula, "formula") && length(formula) == 2L)
  absent <- setdiff(all.vars(formula), names(rows))
  if (length(absent)) {
    stop(errorCondition(sprintf(
      "`group_membership` names %s, which `data` does not have.",
      paste(sprintf("`%s`", absent), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  design <- stats::model.matrix(
    formula, stats::model.frame(formula, rows, na.action = stats::na.pass))
  if (anyNA(design)) {
    stop(errorCondition(
      "`group_membership` has missing values on rows of the fit.",
      class = "latents_bad_data", call = NULL))
  }
  first <- match(seq_len(n_clusters), row_cluster)
  by_cluster <- design[first, , drop = FALSE]
  varies <- colSums(abs(design - by_cluster[row_cluster, , drop = FALSE]) > 0) > 0
  if (any(varies)) {
    stop(errorCondition(sprintf(paste(
      "`group_membership` holds covariates of the clusters: %s varies within a",
      "cluster."), paste(sprintf("`%s`", colnames(design)[varies]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  rownames(by_cluster) <- NULL
  by_cluster
}

#' The parts of a coordinate vector
#'
#' @param model The model of `.gcc_fit()`.
#' @param par The coordinates: the growth engine's own, `log(tau)`, the free
#'   loadings, the free shifts and the cluster-class coefficients.
#' @return A list with `params` (the growth parameters), `tau`, `loadings`
#'   (one per class, the first 0), `shifts` (one per cluster class, the first
#'   0) and `group` (terms by cluster classes, the first column 0).
#' @noRd
.gcc_parts <- function(model, par) {
  index <- model$index
  n_group <- model$n_group
  group <- matrix(0, ncol(model$group_design), n_group)
  group[, -1L] <- par[index$group]
  list(params = .growth_unpack(model$spec, par[index$theta], model$template),
       tau = exp(par[[index$tau]]),
       loadings = replace(numeric(model$spec$n_classes),
                          if (length(index$loadings)) seq_len(model$spec$n_classes)[-1L] else
                            integer(0),
                          unname(par[index$loadings])),
       shifts = c(0, unname(par[index$shifts])),
       group = group)
}

#' The first placement of the nodes: each effect's own distribution
#' @param n_clusters Number of clusters.
#' @return A location: centre, scale, widening and the dropped flag of each
#'   effect, one value per cluster.
#' @noRd
.gcc_location <- function(n_clusters) {
  one <- list(centre = numeric(n_clusters), scale = rep(1, n_clusters),
              widen = rep(1, n_clusters), dropped = logical(n_clusters))
  list(u = one, v = one)
}

#' Each cluster's product nodes and log weights
#'
#' @param location A location of `.gcc_location()`.
#' @param rule Result of `.quadrature_rule()`.
#' @param active Whether the effect on the class logits is in the model; when
#'   it is not, its only node is 0 with weight 1.
#' @return A list with `u` and `v` (clusters by nodes of each effect), `iu`
#'   and `iv` (the node of each effect at every product node) and
#'   `log_weight` (clusters by product nodes).
#' @noRd
.gcc_grid <- function(location, rule, active) {
  first <- .quadrature_grid(location$u, rule)
  n <- ncol(first$eta)
  if (!active) {
    return(list(u = first$eta, v = matrix(0, nrow(first$eta), 1L), iu = seq_len(n),
                iv = rep(1L, n), log_weight = first$log_weight))
  }
  second <- .quadrature_grid(location$v, rule)
  iu <- rep(seq_len(n), times = n)
  iv <- rep(seq_len(n), each = n)
  list(u = first$eta, v = second$eta, iu = iu, iv = iv,
       log_weight = first$log_weight[, iu, drop = FALSE] +
         second$log_weight[, iv, drop = FALSE])
}

#' The persons-by-product-nodes terms of a block of persons
#'
#' @param pieces Result of `.gcr_pieces()`.
#' @param parts Result of `.gcc_parts()`.
#' @param shift The intercept shift of the cluster class.
#' @param grid Result of `.gcc_grid()`.
#' @param cluster_index Each person's cluster.
#' @param persons The persons of the block.
#' @return A list with `value` (the log likelihood of each person at each
#'   product node), `joint` (a list by class: the class's part of that
#'   likelihood, scaled by the person's reference), `total` (their sum),
#'   `effect` (the cluster's intercept effect at the nodes of the first
#'   effect, shift included), `u` and `v` (the persons' nodes of the two
#'   effects) and `prior` (a list by class: the class probabilities at the
#'   nodes of the second effect).
#' @noRd
.gcc_terms <- function(pieces, parts, shift, grid, cluster_index, persons) {
  classes <- seq_len(ncol(pieces$a))
  u <- grid$u[cluster_index[persons], , drop = FALSE]
  v <- grid$v[cluster_index[persons], , drop = FALSE]
  effect <- parts$tau * u + shift
  log_density <- lapply(classes, function(k) {
    pieces$a[persons, k] + pieces$b[persons, k] * effect - pieces$c[persons, k] * effect^2 / 2
  })
  scores <- lapply(classes, function(k) {
    pieces$log_prior[persons, k] + parts$loadings[[k]] * v
  })
  top_score <- do.call(pmax, scores)
  normalizer <- top_score +
    log(Reduce(`+`, lapply(scores, function(one) exp(one - top_score))))
  prior <- lapply(scores, function(one) exp(one - normalizer))
  # One reference per person: its largest log density over classes and nodes.
  top <- .multilpa_row_max(do.call(pmax, log_density))
  joint <- lapply(classes, function(k) {
    exp(log_density[[k]] - top)[, grid$iu, drop = FALSE] * prior[[k]][, grid$iv, drop = FALSE]
  })
  total <- Reduce(`+`, joint)
  list(value = log(total) + top, joint = joint, total = total, effect = effect, u = u, v = v,
       prior = prior)
}

#' Blocks of persons of at most two million cells a matrix
#'
#' A fine rule on many persons would otherwise hold several matrices of
#' gigabytes at once.
#' @param n_persons Number of persons.
#' @param n_nodes Number of product nodes.
#' @return A list of integer vectors: the persons of each block.
#' @noRd
.gcc_blocks <- function(n_persons, n_nodes) {
  size <- max(1L, as.integer(2e6 %/% n_nodes))
  unname(split(seq_len(n_persons), (seq_len(n_persons) - 1L) %/% size))
}

#' Cluster log likelihoods given the two effects, at the product nodes
#'
#' @param pieces Result of `.gcr_pieces()`.
#' @param parts Result of `.gcc_parts()`.
#' @param shift The intercept shift of the cluster class.
#' @param grid Result of `.gcc_grid()`.
#' @param cluster_index Each person's cluster.
#' @param detail Whether to return the persons' class terms as well.
#' @return A list with `cluster` (clusters by product nodes) and, with
#'   `detail`, `share` (a list by class of persons-by-product-nodes matrices:
#'   the person's class probabilities given the data and the two effects).
#' @noRd
.gcc_conditional <- function(pieces, parts, shift, grid, cluster_index, detail = FALSE) {
  n_clusters <- nrow(grid$u)
  n_persons <- length(cluster_index)
  if (detail) {
    found <- .gcc_terms(pieces, parts, shift, grid, cluster_index, seq_len(n_persons))
    return(list(cluster = unname(rowsum(found$value, cluster_index, reorder = TRUE)),
                share = lapply(found$joint, function(one) {
                  # A node where the person's likelihood vanished carries no weight.
                  ifelse(found$total > 0, one / found$total, 0)
                })))
  }
  sums <- lapply(.gcc_blocks(n_persons, length(grid$iu)), function(persons) {
    block <- rowsum(.gcc_terms(pieces, parts, shift, grid, cluster_index, persons)$value,
                    cluster_index[persons], reorder = TRUE)
    out <- matrix(0, n_clusters, ncol(block))
    out[as.integer(rownames(block)), ] <- block
    out
  })
  list(cluster = Reduce(`+`, sums), share = NULL)
}

#' Posterior moments of the persons in one cluster class, on held nodes
#'
#' What the derivatives of the log likelihood need (Fisher's identity): with
#' `w` the posterior weight of a product node (times the cluster's posterior
#' probability of the cluster class), `r` the person's class probabilities
#' given the data and the node, `e` the intercept effect and `u`, `v` the
#' standard effects at the node, and `p` the class probabilities given the
#' node alone.
#' @param pieces,parts,shift,grid,cluster_index As for `.gcc_conditional()`.
#' @param weight Clusters-by-product-nodes weights.
#' @return A list of persons-by-classes matrices: `r` (sum of `w r`), `e1`
#'   (`w r e`), `e2` (`w r e^2`), `u1` (`w r u`), `u2` (`w r e u`), `rv`
#'   (`w r v`), `p` (`w p`) and `pv` (`w p v`).
#' @noRd
.gcc_moments <- function(pieces, parts, shift, grid, cluster_index, weight) {
  classes <- seq_len(ncol(pieces$a))
  n_u <- ncol(grid$u)
  n_v <- ncol(grid$v)
  over_u <- function(values) rowSums(array(values, c(nrow(values), n_u, n_v)), dims = 2L)
  over_v <- function(values) {
    if (n_v == 1L) return(matrix(rowSums(values), ncol = 1L))
    rowSums(aperm(array(values, c(nrow(values), n_u, n_v)), c(1L, 3L, 2L)), dims = 2L)
  }
  weight_v <- over_v(weight)
  blocks <- lapply(.gcc_blocks(length(cluster_index), length(grid$iu)), function(persons) {
    found <- .gcc_terms(pieces, parts, shift, grid, cluster_index, persons)
    # A node where the person's likelihood vanished carries no weight.
    scaled <- weight[cluster_index[persons], , drop = FALSE] /
      ifelse(found$total > 0, found$total, Inf)
    node_v <- weight_v[cluster_index[persons], , drop = FALSE]
    by_class <- lapply(classes, function(k) {
      cell <- found$joint[[k]] * scaled
      first <- over_u(cell)
      second <- over_v(cell)
      c(r = list(rowSums(first)), e1 = list(rowSums(first * found$effect)),
        e2 = list(rowSums(first * found$effect^2)), u1 = list(rowSums(first * found$u)),
        u2 = list(rowSums(first * found$effect * found$u)),
        rv = list(rowSums(second * found$v)),
        p = list(rowSums(found$prior[[k]] * node_v)),
        pv = list(rowSums(found$prior[[k]] * node_v * found$v)))
    })
    lapply(stats::setNames(nm = names(by_class[[1L]])), function(name) {
      vapply(by_class, `[[`, numeric(length(persons)), name) |>
        matrix(length(persons), length(classes))
    })
  })
  lapply(stats::setNames(nm = names(blocks[[1L]])), function(name) {
    do.call(rbind, lapply(blocks, `[[`, name))
  })
}

#' The log likelihood and its derivatives on held nodes
#'
#' The derivative of the log likelihood in a coordinate is the posterior mean
#' of the derivative of the complete-data log likelihood (Fisher's identity).
#' The person's log density in class `k` at an intercept effect `e` is
#' `a + b e - c e^2 / 2` (R/growth-cluster-random.R), so the coordinates of the
#' growth engine enter through the derivatives of `a`, `b`, `c` and of the log
#' class probabilities: central differences of `.gcr_pieces()`, which needs no
#' quadrature, weighted by the moments of `.gcc_moments()`. The other
#' coordinates have closed forms.
#' @param model The model of `.gcc_fit()`.
#' @param par The coordinates.
#' @param location A list by cluster class of node placements, held.
#' @return A list with `log_likelihood` and `gradient` (of the log likelihood
#'   on those nodes, in the order of `par`).
#' @noRd
.gcc_score <- function(model, par, location) {
  parts <- .gcc_parts(model, par)
  spec <- model$spec
  pieces <- .gcr_pieces(spec, model$stats, parts$params)
  cluster_index <- model$cluster_index
  index <- model$index
  groups <- seq_len(model$n_group)
  log_group <- .mixture_log_softmax(model$group_design, parts$group)
  found <- lapply(groups, function(g) {
    .gcc_integrate(function(grid) {
      .gcc_conditional(pieces, parts, parts$shifts[[g]], grid, cluster_index)$cluster
    }, location[[g]], model$rule, model$active)
  })
  by_group <- log_group + vapply(found, `[[`, numeric(model$n_clusters), "log_likelihood")
  cluster <- .latents_log_sum_exp(by_group)
  group_posterior <- exp(by_group - cluster)
  moments <- lapply(groups, function(g) {
    .gcc_moments(pieces, parts, parts$shifts[[g]], found[[g]]$grid, cluster_index,
                 found[[g]]$posterior * group_posterior[, g])
  })
  total <- function(name) Reduce(`+`, lapply(moments, `[[`, name))
  responsibility <- total("r")
  first <- total("e1")
  second <- total("e2")
  beyond_prior <- responsibility - total("p")
  theta <- unname(par[index$theta])
  step <- 1e-5 * pmax(abs(theta), 1)
  pieces_at <- function(values) {
    .gcr_pieces(spec, model$stats, .growth_unpack(spec, values, model$template))
  }
  d_theta <- vapply(seq_along(theta), function(j) {
    up <- pieces_at(replace(theta, j, theta[[j]] + step[[j]]))
    down <- pieces_at(replace(theta, j, theta[[j]] - step[[j]]))
    sum(responsibility * (up$a - down$a) + first * (up$b - down$b) -
          second * (up$c - down$c) / 2 +
          beyond_prior * (up$log_prior - down$log_prior)) / (2 * step[[j]])
  }, numeric(1))
  # log(tau): the effect is tau u + shift.
  d_tau <- parts$tau * sum(pieces$b * total("u1") - pieces$c * total("u2"))
  d_loadings <- if (length(index$loadings)) colSums(total("rv") - total("pv"))[-1L]
  d_shifts <- vapply(groups[-1L], function(g) {
    sum(pieces$b * moments[[g]]$r - pieces$c * moments[[g]]$e1)
  }, numeric(1))
  d_group <- if (model$n_group > 1L) {
    as.vector(crossprod(model$group_design,
                        (group_posterior - exp(log_group))[, -1L, drop = FALSE]))
  }
  list(log_likelihood = sum(cluster),
       gradient = stats::setNames(c(d_theta, d_tau, d_loadings, d_shifts, d_group), names(par)))
}

#' Move one effect's nodes to its posterior mean and standard deviation
#'
#' One placement of `.quadrature_locate()`, for the marginal posterior of one
#' of the two effects.
#' @param posterior Clusters-by-nodes marginal posterior of the effect.
#' @param eta The nodes it sits on.
#' @param location The effect's `centre`, `scale`, `widen` and `dropped`.
#' @param rule Result of `.quadrature_rule()`.
#' @return A list with `location` (the proposal) and `settled`.
#' @noRd
.gcc_place <- function(posterior, eta, location, rule) {
  n_nodes <- ncol(posterior)
  centre <- rowSums(posterior * eta)
  deviation <- sqrt(pmax(rowSums(posterior * (eta - centre)^2), 0))
  edge_mass <- pmax(posterior[, 1L], posterior[, n_nodes]) > 1e-10
  at_edge <- edge_mass & !location$dropped
  narrow <- deviation < location$scale * rule$spacing / 2
  unresolved <- !at_edge & narrow
  dropped <- location$dropped | (unresolved & location$widen > 1)
  widen <- ifelse(at_edge, 2 * location$widen, ifelse(unresolved, 1, location$widen))
  scale <- ifelse(unresolved, location$scale * rule$spacing / 2, widen * deviation)
  carrying <- (posterior > 1e-10) + 0
  unit <- seq_len(nrow(posterior))
  lowest <- eta[cbind(unit, max.col(carrying, ties.method = "first"))]
  highest <- eta[cbind(unit, max.col(carrying, ties.method = "last"))]
  scale <- pmax(scale, pmax(centre - lowest, highest - centre) / rule$reach)
  centre[at_edge] <- location$centre[at_edge]
  scale[at_edge] <- 2 * location$scale[at_edge]
  moved <- abs(centre - location$centre) / location$scale
  spread <- abs(log(scale / location$scale))
  list(location = list(centre = centre, scale = scale, widen = widen, dropped = dropped),
       settled = !any(at_edge) && !any(edge_mass & narrow) &&
         max(moved) < 0.05 && max(spread) < 0.05)
}

#' Integrate one cluster class over the two effects
#'
#' @param conditional Function of a grid returning the clusters-by-product-
#'   nodes log likelihoods.
#' @param location The placement of the nodes.
#' @param rule Result of `.quadrature_rule()`.
#' @param active Whether the effect on the class logits is in the model.
#' @return A list with `grid`, `log_likelihood` (one per cluster) and
#'   `posterior` (clusters by product nodes); raises
#'   `latents_vanished_density`.
#' @noRd
.gcc_integrate <- function(conditional, location, rule, active) {
  grid <- .gcc_grid(location, rule, active)
  total <- conditional(grid) + grid$log_weight
  log_likelihood <- .latents_log_sum_exp(total)
  if (any(!is.finite(log_likelihood))) {
    stop(errorCondition(
      "The conditional likelihood of a cluster vanished at every quadrature point.",
      class = "latents_vanished_density", call = NULL))
  }
  list(grid = grid, log_likelihood = log_likelihood,
       posterior = exp(total - log_likelihood))
}

#' Place the product nodes of one cluster class
#'
#' The fixed-point iteration of `.quadrature_locate()` in each effect.
#' @param conditional,rule,active As for `.gcc_integrate()`.
#' @param start An earlier location.
#' @param max_iter Maximum number of placements.
#' @return The location with `converged`.
#' @noRd
.gcc_locate <- function(conditional, rule, active, start, max_iter = 25L) {
  location <- start[c("u", "v")]
  n <- length(rule$nodes)
  iterations <- 0L
  converged <- FALSE
  while (iterations < max_iter && !converged) {
    iterations <- iterations + 1L
    found <- .gcc_integrate(conditional, location, rule, active)
    if (active) {
      cells <- array(found$posterior, c(nrow(found$posterior), n, n))
      first <- .gcc_place(rowSums(cells, dims = 2L), found$grid$u, location$u, rule)
      second <- .gcc_place(rowSums(aperm(cells, c(1L, 3L, 2L)), dims = 2L), found$grid$v,
                           location$v, rule)
      location <- list(u = first$location, v = second$location)
      converged <- first$settled && second$settled
    } else {
      first <- .gcc_place(found$posterior, found$grid$u, location$u, rule)
      location$u <- first$location
      converged <- first$settled
    }
  }
  c(location, list(converged = converged))
}

#' The marginal log likelihood of the two-level growth mixture
#'
#' @param model The model of `.gcc_fit()`.
#' @param par The coordinates.
#' @param location A list by cluster class of node placements to integrate
#'   on as they are, or `NULL` to place the nodes.
#' @param start A list by cluster class of placements to start from.
#' @param rule The rule, by default the model's.
#' @param detail Whether to return the posterior quantities as well.
#' @return A list with `log_likelihood`, `cluster_log_likelihood`, `location`
#'   and `located`; with `detail` also `posterior` (persons by classes),
#'   `group_posterior` (clusters by cluster classes), `effect_mean`,
#'   `effect_sd` (the cluster intercept) and `logit_mean` (the standard normal
#'   effect on the class logits).
#' @noRd
.gcc_evaluate <- function(model, par, location = NULL, start = NULL, rule = model$rule,
                          detail = FALSE) {
  parts <- .gcc_parts(model, par)
  pieces <- .gcr_pieces(model$spec, model$stats, parts$params)
  cluster_index <- model$cluster_index
  groups <- seq_len(model$n_group)
  log_group <- .mixture_log_softmax(model$group_design, parts$group)
  conditional_of <- function(g) function(grid) {
    .gcc_conditional(pieces, parts, parts$shifts[[g]], grid, cluster_index)$cluster
  }
  placed <- lapply(groups, function(g) {
    if (!is.null(location)) return(location[[g]])
    .gcc_locate(conditional_of(g), rule, model$active,
                start[[g]] %||% .gcc_location(model$n_clusters))
  })
  found <- lapply(groups, function(g) {
    .gcc_integrate(conditional_of(g), placed[[g]], rule, model$active)
  })
  by_group <- log_group + vapply(found, `[[`, numeric(model$n_clusters), "log_likelihood")
  cluster <- .latents_log_sum_exp(by_group)
  out <- list(log_likelihood = sum(cluster), cluster_log_likelihood = cluster,
              location = placed,
              located = all(vapply(placed, function(one) isTRUE(one$converged), logical(1))))
  if (!detail) return(out)
  group_posterior <- exp(by_group - cluster)
  classes <- seq_len(model$spec$n_classes)
  moments <- lapply(groups, function(g) {
    grid <- found[[g]]$grid
    weight <- found[[g]]$posterior * group_posterior[, g]
    share <- .gcc_conditional(pieces, parts, parts$shifts[[g]], grid, cluster_index,
                              detail = TRUE)$share
    effect <- parts$tau * grid$u[, grid$iu, drop = FALSE]
    list(class = vapply(classes, function(k) {
           rowSums(share[[k]] * weight[cluster_index, , drop = FALSE])
         }, numeric(length(cluster_index))) |> matrix(length(cluster_index), length(classes)),
         first = rowSums(weight * effect), second = rowSums(weight * effect^2),
         logit = rowSums(weight * grid$v[, grid$iv, drop = FALSE]))
  })
  total <- function(name) Reduce(`+`, lapply(moments, `[[`, name))
  effect_mean <- total("first")
  c(out, list(posterior = total("class"), group_posterior = group_posterior,
              effect_mean = effect_mean,
              effect_sd = sqrt(pmax(total("second") - effect_mean^2, 0)),
              logit_mean = total("logit")))
}

#' Class shares with a normal effect on the class logits
#'
#' @param log_prior Persons-by-classes class scores at an effect of 0.
#' @param loadings One loading per class.
#' @return The mean over persons of the class probabilities, the effect
#'   integrated over its standard normal distribution.
#' @noRd
.gcc_shares <- function(log_prior, loadings) {
  if (all(loadings == 0)) {
    return(colMeans(exp(log_prior - .latents_log_sum_exp(log_prior))))
  }
  nodes <- seq(-8, 8, length.out = 129L)
  weights <- stats::dnorm(nodes)
  weights <- weights / sum(weights)
  Reduce(`+`, lapply(seq_along(nodes), function(index) {
    scores <- sweep(log_prior, 2L, loadings * nodes[[index]], "+")
    weights[[index]] * colMeans(exp(scores - .latents_log_sum_exp(scores)))
  }))
}

#' The reported parameters
#'
#' @param model The model of `.gcc_fit()`.
#' @param par The coordinates.
#' @return A data frame with `parameter`, `class`, `term` and `estimate`: the
#'   rows of `.gcr_natural()`, then the membership coefficients, the loadings
#'   and variances of the cluster effect on the class logits, and the shifts,
#'   coefficients and shares of the cluster classes.
#' @noRd
.gcc_natural <- function(model, par) {
  parts <- .gcc_parts(model, par)
  spec <- model$spec
  out <- .gcr_natural(spec, parts$params, parts$tau)
  scores <- spec$w %*% parts$params$gamma
  out$estimate[out$parameter == "class_share"] <- .gcc_shares(scores, parts$loadings)
  free <- seq_len(spec$n_classes)[-1L]
  rows <- function(parameter, class, term, estimate) {
    data.frame(parameter = rep(parameter, length(estimate)), class = as.character(class),
               term = term, estimate = as.numeric(estimate))
  }
  membership <- rows("membership", rep(free, each = ncol(spec$w)),
                     rep(colnames(spec$w), length(free)),
                     parts$params$gamma[, free, drop = FALSE])
  loading <- if (model$active) rbind(
    rows("membership_loading", free, rep("cluster", length(free)), parts$loadings[free]),
    rows("membership_variance", free, rep("cluster", length(free)), parts$loadings[free]^2))
  groups <- seq_len(model$n_group)[-1L]
  group <- if (length(groups)) rbind(
    rows("cluster_class_shift", groups, rep("(Intercept)", length(groups)),
         parts$shifts[groups]),
    rows("cluster_class_membership", rep(groups, each = ncol(model$group_design)),
         rep(colnames(model$group_design), length(groups)),
         parts$group[, groups, drop = FALSE]),
    rows("cluster_class_share", seq_len(model$n_group), rep("share", model$n_group),
         colMeans(exp(.mixture_log_softmax(model$group_design, parts$group)))))
  out <- rbind(out, membership, loading, group)
  rownames(out) <- NULL
  out
}

#' Whether the likelihood can be computed at a set of coordinates
#' @param model The model of `.gcc_fit()`.
#' @param par The coordinates.
#' @return `TRUE` or `FALSE`.
#' @noRd
.gcc_computable <- function(model, par) {
  if (!all(is.finite(par))) return(FALSE)
  parts <- .gcc_parts(model, par)
  # A loading of 50 puts every person of a cluster in one class; a shift a
  # thousand standard deviations of the outcome away has no likelihood.
  if (any(abs(parts$loadings) > 50) ||
      any(abs(parts$shifts) > 1e3 * sqrt(model$spread)) || any(abs(parts$group) > 1e3)) {
    return(FALSE)
  }
  .gcr_computable(model$stats, parts$params, parts$tau, model$spread)
}

#' Maximize the likelihood from one start
#'
#' Quasi-Newton (BFGS), restarted from its end until a restart gains nothing.
#' The value at a point is the likelihood on nodes placed there; its gradient
#' is that of the likelihood on those nodes, held (`.gcc_score()`): on held
#' nodes the likelihood is a smooth function of the coordinates.
#' `.gcc_polish()` finishes.
#' @param model The model of `.gcc_fit()`.
#' @param start Starting coordinates.
#' @param max_iter Largest number of quasi-Newton iterations.
#' @param tol Convergence tolerance.
#' @return A list with `par`, `value`, `stopped`, `iterations` and `location`
#'   (the last placement of the nodes).
#' @noRd
.gcc_maximize <- function(model, start, max_iter, tol) {
  state <- new.env(parent = emptyenv())
  state$location <- NULL
  state$par <- NULL
  placed <- function(par) {
    if (!.gcc_computable(model, par)) return(NULL)
    tryCatch(.gcc_evaluate(model, par, start = state$location),
             latents_vanished_density = function(e) NULL)
  }
  negative <- function(par) {
    found <- placed(par)
    if (is.null(found) || !is.finite(found$log_likelihood)) return(1e300)
    state$location <- found$location
    state$par <- par
    -found$log_likelihood
  }
  gradient <- function(par) {
    # The nodes of the last value, when it was taken at this point.
    location <- if (identical(par, state$par)) state$location else
      .gcc_evaluate(model, par, start = state$location)$location
    -.gcc_score(model, par, location)$gradient
  }
  run <- function(from) {
    stats::optim(from, negative, gradient, method = "BFGS",
                 control = list(maxit = max_iter, reltol = min(tol, 1e-10)))
  }
  found <- run(start)
  iterations <- unname(found$counts[["gradient"]])
  # The search can stop on a short step where its curvature estimate is poor,
  # short of a maximum (seen 0.06 below one). It is started again from where
  # it stopped, with a fresh curvature estimate, until a restart gains less
  # than 1e-8: at most five times, each from the end of the one before.
  restarts <- 0L
  gain <- Inf
  while (gain >= 1e-8 && restarts < 5L) {
    restarts <- restarts + 1L
    again <- run(found$par)
    iterations <- iterations + unname(again$counts[["gradient"]])
    gain <- found$value - again$value
    if (gain > 0) found <- again
  }
  # The nodes of the point returned.
  end <- placed(found$par)
  list(par = stats::setNames(found$par, names(start)), value = -found$value,
       stopped = found$convergence == 0L, iterations = iterations,
       location = if (is.null(end)) state$location else end$location)
}

#' Newton steps on the held-node likelihood, and its derivatives at the end
#'
#' The Hessian is the central difference of the gradient of `.gcc_score()` on
#' the nodes placed at the point: two gradients a coordinate. The steps use
#' the Hessian of the first point, which changes little so near the maximum;
#' the Hessian returned is that of the last point.
#' @param model The model of `.gcc_fit()`.
#' @param par The coordinates the quasi-Newton search returned.
#' @return A list with `par`, `value` (the log likelihood on the held nodes),
#'   `gradient`, `hessian` (of the negative log likelihood) and `decrement`
#'   (the Newton decrement, infinite where the Hessian is not positive
#'   definite).
#' @noRd
.gcc_polish <- function(model, par) {
  at <- function(point) {
    location <- .gcc_evaluate(model, point)$location
    score <- .gcc_score(model, point, location)
    list(par = point, value = -score$log_likelihood, gradient = -score$gradient,
         location = location)
  }
  hessian_at <- function(current) {
    step <- 1e-4 * pmax(abs(current$par), 1)
    columns <- vapply(seq_along(step), function(j) {
      moved <- function(sign) {
        .gcc_score(model, replace(current$par, j, current$par[[j]] + sign * step[[j]]),
                   current$location)$gradient
      }
      -(moved(1) - moved(-1)) / (2 * step[[j]])
    }, numeric(length(step)))
    unname((columns + t(columns)) / 2)
  }
  # The value on the nodes of a point, at another point.
  held <- function(current, point) {
    if (!.gcc_computable(model, point)) return(Inf)
    tryCatch(-.gcc_evaluate(model, point, location = current$location)$log_likelihood,
             latents_vanished_density = function(e) Inf)
  }
  current <- at(par)
  current$hessian <- hessian_at(current)
  first <- tryCatch(chol(current$hessian), error = function(e) NULL)
  # At most five steps, each taken only where the first Hessian is positive
  # definite and the step lowers the objective on the current nodes.
  steps <- 0L
  improving <- !is.null(first)
  while (improving && steps < 5L) {
    steps <- steps + 1L
    proposal <- stats::setNames(
      current$par - backsolve(first, forwardsolve(t(first), current$gradient)), names(par))
    gain <- current$value - held(current, proposal)
    improving <- is.finite(gain) && gain > 1e-12 * max(1, abs(current$value))
    if (is.finite(gain) && gain > 0) current <- at(proposal)
  }
  if (is.null(current$hessian)) current$hessian <- hessian_at(current)
  factor <- tryCatch(chol(current$hessian), error = function(e) NULL)
  current$decrement <- if (is.null(factor)) Inf else
    sum(backsolve(factor, current$gradient, transpose = TRUE)^2)
  current$value <- -current$value
  current$location <- NULL
  current
}

#' Starting coordinates with classes of clusters
#'
#' The clusters are ordered by their posterior mean intercept under the model
#' with one cluster class and cut into `n_group` equal parts: the parts' means
#' start the shifts (stretched by `stretch`), their spread the cluster
#' variance, their sizes the class logits.
#' @param model The model with the cluster classes.
#' @param single The coordinates of the model with one cluster class.
#' @param effects Its clusters' posterior mean intercepts.
#' @param stretch A factor on the distances between the parts' means.
#' @return Starting coordinates of `model`.
#' @noRd
.gcc_group_start <- function(model, single, effects, stretch) {
  n_group <- model$n_group
  part <- ceiling(rank(effects, ties.method = "first") * n_group / length(effects))
  means <- vapply(seq_len(n_group), function(g) mean(effects[part == g]), numeric(1))
  within <- sqrt(mean((effects - means[part])^2))
  shifts <- stretch * (means - means[[1L]])
  index <- model$index
  parts <- .gcc_parts(model, replace(numeric(model$n_parameters),
                                     c(index$theta, index$tau, index$loadings), single))
  # The clusters' mean effect stays where the single class put it.
  moved <- .gcr_shift(model$spec, parts$params, mean(effects) - mean(shifts[part]))
  group <- matrix(0, ncol(model$group_design), n_group - 1L)
  group[1L, ] <- log(tabulate(part, n_group)[-1L] / sum(part == 1L))
  start <- numeric(model$n_parameters)
  start[index$theta] <- .growth_pack(model$spec, moved)
  start[index$tau] <- log(max(within, 0.3 * parts$tau))
  start[index$loadings] <- single[index$loadings]
  start[index$shifts] <- shifts[-1L]
  start[index$group] <- as.vector(group)
  stats::setNames(start, model$names)
}

#' The same model with the cluster classes ordered and the loadings signed
#'
#' The cluster classes are numbered by their shift, the first with the lowest
#' intercept (shift 0); the largest loading is positive. Neither changes the
#' likelihood.
#' @param model The model of `.gcc_fit()`.
#' @param par The coordinates.
#' @return The coordinates of the same distribution in that labelling.
#' @noRd
.gcc_canonical <- function(model, par) {
  index <- model$index
  parts <- .gcc_parts(model, par)
  if (length(index$loadings)) {
    loadings <- par[index$loadings]
    par[index$loadings] <- loadings * if (loadings[[which.max(abs(loadings))]] < 0) -1 else 1
  }
  if (model$n_group > 1L) {
    order_of <- order(parts$shifts)
    lowest <- parts$shifts[[order_of[[1L]]]]
    par[index$theta] <- .growth_pack(model$spec,
                                     .gcr_shift(model$spec, parts$params, lowest))
    par[index$shifts] <- (parts$shifts[order_of] - lowest)[-1L]
    group <- parts$group[, order_of, drop = FALSE]
    par[index$group] <- as.vector((group - group[, 1L])[, -1L, drop = FALSE])
  }
  par
}

#' The model of a two-level growth mixture with a cluster effect on the class
#' logits or with classes of clusters
#'
#' Checks the arguments, fits the single-level growth mixture that starts the
#' search and lays out the coordinates.
#' @param arguments The evaluated arguments of the caller.
#' @param supplied Names of the arguments the caller gave.
#' @return A list with `model` (the model as asked for), `setup` (result of
#'   `.gcr_setup()`), `theta` (the coordinates of the single-level estimates)
#'   and `automatic` (whether the caller left the integration rule to the
#'   fit); raises `latents_bad_argument` or `latents_bad_data`.
#' @noRd
.gcc_model <- function(arguments, supplied) {
  random_membership <- arguments$random_membership
  .latents_require(
    "`random_membership` must be TRUE or FALSE" =
      isTRUE(random_membership) || isFALSE(random_membership),
    "`n_group_classes` must be a single positive whole number" =
      .mixture_is_count(arguments$n_group_classes))
  n_group <- as.integer(arguments$n_group_classes)
  .latents_require(
    "`group_membership` holds the covariates of the cluster classes: it needs `n_group_classes` above 1 with `cluster_random` (a cluster covariate of the class logits goes in `membership`)" =
      !"group_membership" %in% supplied || n_group > 1L)
  .latents_require(
    "`slope_on_intercept` needs `cluster_random = \"slope\"`" =
      !"slope_on_intercept" %in% supplied || isFALSE(arguments$slope_on_intercept))
  supplied <- setdiff(supplied, "slope_on_intercept")
  rule <- .gcc_rule(arguments$integration_points)
  setup <- .gcr_setup(arguments, supplied,
                      c("random_membership", "n_group_classes", "group_membership"))
  spec <- setup$spec
  cluster_index <- setup$cluster_index
  n_clusters <- length(setup$cluster_levels)
  .latents_require(
    "`random_membership = TRUE` needs at least two classes" =
      !random_membership || spec$n_classes >= 2L,
    "`n_group_classes` must leave at least 3 clusters a cluster class" =
      n_clusters >= 3L * n_group)
  rows <- arguments$data[spec$kept_rows, , drop = FALSE]
  group_design <- if (n_group > 1L) {
    .gcc_group_design(arguments$group_membership, rows, cluster_index[spec$group_index])
  } else {
    matrix(1, n_clusters, 1L, dimnames = list(NULL, "(Intercept)"))
  }
  theta <- .growth_pack(spec, setup$baseline$params)
  stopifnot("the single-level parameters must be finite" = all(is.finite(theta)))
  free <- seq_len(spec$n_classes)[-1L]
  groups <- seq_len(n_group)[-1L]
  counts <- c(theta = length(theta), tau = 1L,
              loadings = if (random_membership) length(free) else 0L,
              shifts = length(groups), group = length(groups) * ncol(group_design))
  ends <- cumsum(counts)
  index <- Map(function(count, end) seq_len(count) + end - count, counts, ends)
  names_of <- c(
    names(theta), "cluster.log_sd",
    if (random_membership) sprintf("membership_loading.class_%d", free),
    sprintf("cluster_class_shift.class_%d", groups),
    sprintf("cluster_class_membership.class_%d.%s", rep(groups, each = ncol(group_design)),
            rep(colnames(group_design), length(groups))))
  list(model = list(spec = spec, stats = setup$stats, template = setup$baseline$params,
                    cluster_index = cluster_index, n_clusters = n_clusters, rule = rule,
                    active = isTRUE(random_membership), n_group = n_group,
                    group_design = group_design, index = index,
                    n_parameters = unname(ends[["group"]]), names = names_of,
                    spread = stats::var(spec$y)),
       setup = setup, theta = theta, automatic = is.null(arguments$integration_points))
}

#' The same model with one class of clusters
#' @param model A model of `.gcc_model()`.
#' @return The model without the shifts and the coefficients of the cluster
#'   classes: its coordinates are the first of `model`'s.
#' @noRd
.gcc_single <- function(model) {
  kept <- length(unlist(model$index[c("theta", "tau", "loadings")]))
  utils::modifyList(model, list(
    n_group = 1L,
    group_design = matrix(1, model$n_clusters, 1L, dimnames = list(NULL, "(Intercept)")),
    index = replace(model$index, c("shifts", "group"), list(integer(0), integer(0))),
    n_parameters = kept, names = model$names[seq_len(kept)]))
}

#' Fit a two-level growth mixture with a cluster effect on the class logits
#' or with classes of clusters
#'
#' [mixture_regression()] with `cluster_random = "intercept"` and
#' `random_membership = TRUE`, `n_group_classes` above 1, or both.
#' @param arguments The evaluated arguments of the caller.
#' @param supplied Names of the arguments the caller gave.
#' @param call The caller's call.
#' @return A `latents_growth_cluster_random` fit.
#' @noRd
.gcc_fit <- function(arguments, supplied, call) {
  built <- .gcc_model(arguments, supplied)
  full <- built$model
  setup <- built$setup
  theta <- built$theta
  spec <- full$spec
  baseline <- setup$baseline
  cluster_index <- full$cluster_index
  n_clusters <- full$n_clusters
  n_group <- full$n_group
  rule <- full$rule
  random_membership <- full$active
  counts <- lengths(full$index)
  model <- .gcc_single(full)
  max_iter <- as.integer(arguments$max_iter %||% 1000L)
  tol <- arguments$tol %||% 1e-8
  value_at <- function(model, par) {
    if (!.gcc_computable(model, par)) return(-Inf)
    tryCatch(.gcc_evaluate(model, par)$log_likelihood,
             latents_vanished_density = function(e) -Inf)
  }
  # One cluster class first. Its start: the best of a few fractions of the
  # outcome's variance for the cluster variance and of two loadings, at the
  # single-level estimates.
  candidates <- expand.grid(
    log_sd = log(sqrt(c(0.02, 0.1, 0.3, 0.6) * model$spread)),
    loading = if (random_membership) c(0.3, 1) else 0)
  starts <- lapply(seq_len(nrow(candidates)), function(row) {
    stats::setNames(c(theta, candidates$log_sd[[row]],
                      rep(candidates$loading[[row]], counts[["loadings"]])), model$names)
  })
  values <- vapply(starts, function(start) value_at(model, start), numeric(1))
  .latents_require(
    "The likelihood of the two-level growth mixture cannot be computed at its starting values" =
      any(is.finite(values)))
  # Every search runs on a rule of 15 points first and is finished on the
  # model's own: the coarse rule costs a fraction and only supplies a start.
  coarse <- function(model) {
    if (length(rule$nodes) <= 15L) model else
      utils::modifyList(model, list(rule = .quadrature_rule(15L)))
  }
  search <- function(model, start) {
    first <- .gcc_maximize(coarse(model), start, max_iter, tol)
    .gcc_maximize(model, first$par, max_iter, tol)
  }
  best <- search(model, starts[[which.max(values)]])
  if (n_group > 1L) {
    # Then the cluster classes, from the clusters' posterior mean intercepts
    # under one class, at two distances between the classes.
    single <- .gcc_evaluate(model, best$par, start = best$location, detail = TRUE)
    model <- full
    found <- lapply(c(1, 2), function(stretch) {
      start <- .gcc_group_start(model, best$par, single$effect_mean, stretch)
      if (!is.finite(value_at(model, start))) return(NULL)
      .gcc_maximize(coarse(model), start, max_iter, tol)
    })
    found <- Filter(Negate(is.null), found)
    .latents_require(
      "The likelihood with classes of clusters cannot be computed at its starting values" =
        length(found) > 0L)
    # The better of the two on the coarse rule is finished on the model's own.
    best <- .gcc_maximize(
      model, found[[which.max(vapply(found, `[[`, numeric(1), "value"))]]$par, max_iter, tol)
  }
  # A rule too coarse for the data is refined: without `integration_points`
  # from the caller the rule is doubled (31, 61, 121 points an effect) and the
  # search continued on it, for as long as doubling moves the log likelihood
  # at the estimates by more than 1e-5. Each round needs the estimates of the
  # one before, hence the loop.
  if (built$automatic) {
    while (length(model$rule$nodes) < 121L &&
           isTRUE(abs(value_at(utils::modifyList(
             model, list(rule = .quadrature_double(model$rule))), best$par) -
               value_at(model, best$par)) > 1e-5)) {
      model <- utils::modifyList(model, list(rule = .quadrature_double(model$rule)))
      best <- .gcc_maximize(model, best$par, max_iter, tol)
    }
    rule <- model$rule
  }
  polished <- .gcc_polish(model, .gcc_canonical(model, best$par))
  par <- polished$par
  expectation <- .gcc_evaluate(model, par, detail = TRUE)
  finer <- .gcc_evaluate(model, par, rule = .quadrature_double(rule))$log_likelihood
  estimates <- .gcc_natural(model, par)
  estimates$se <- NA_real_
  parts <- .gcc_parts(model, par)
  tau <- parts$tau
  boundary <- tau^2 < 1e-6 * model$spread
  flat <- model$active && all(parts$loadings^2 < 1e-6)
  if (setup$with_errors && !boundary && !flat) {
    covariance <- tryCatch(chol2inv(chol(polished$hessian)), error = function(e) NULL)
    if (is.null(covariance)) {
      warning(warningCondition(paste(
        "The information matrix of the two-level growth mixture is not positive",
        "definite: no standard errors are reported."),
        class = "latents_singular_information", call = NULL))
    } else {
      jacobian <- .gcr_jacobian(function(point) .gcc_natural(model, point)$estimate, par)
      estimates$se <- sqrt(pmax(rowSums((jacobian %*% covariance) * jacobian), 0))
    }
  }
  if (boundary || flat) {
    warning(warningCondition(sprintf(paste(
      "The %s is on its boundary (zero): the model without it fits as well, and",
      "no standard errors are reported."),
      if (boundary) "cluster intercept variance" else
        "variance of the cluster effect on the class logits"),
      class = "latents_random_boundary", call = NULL))
  }
  converged <- isTRUE(best$stopped) && isTRUE(expectation$located) &&
    (boundary || flat || polished$decrement < 1e-6)
  if (!converged) {
    reason <- if (!isTRUE(expectation$located) && isTRUE(best$stopped) &&
                  (boundary || flat || polished$decrement < 1e-6)) {
      "the placement of the integration nodes did not settle at the estimates"
    } else {
      sprintf("Newton decrement %.3g after %d iterations", polished$decrement,
              best$iterations)
    }
    warning(warningCondition(sprintf(
      "The two-level growth mixture did not converge (%s).", reason),
      class = "latents_no_converge", call = NULL))
  }
  n_parameters <- model$n_parameters
  log_likelihood <- expectation$log_likelihood
  group_posterior <- expectation$group_posterior
  structure(list(
    call = call, formula = arguments$formula, id = setup$id, cluster = setup$cluster,
    n_classes = spec$n_classes, spec = spec, params = parts$params,
    cluster_sd = tau, cluster_variance = tau^2,
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    n_persons = spec$n_groups, n_clusters = n_clusters, n_rows = spec$n,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(spec$n_groups) * n_parameters,
    converged = converged, iterations = best$iterations, boundary = boundary,
    quadrature = list(points = length(rule$nodes),
                      error = abs(finer - log_likelihood)),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters),
    estimates = estimates, coordinates = par, posterior = expectation$posterior,
    person_values = spec$group_levels,
    person_cluster = setup$cluster_levels[cluster_index],
    cluster_values = setup$cluster_levels, cluster_effects = expectation$effect_mean,
    cluster_effect_sd = expectation$effect_sd, cluster_index = cluster_index,
    random_membership = model$active, membership_loadings = parts$loadings,
    membership_effects = if (model$active) expectation$logit_mean,
    n_group_classes = n_group, cluster_class_shifts = parts$shifts,
    cluster_class_posterior = if (n_group > 1L) group_posterior),
    class = "latents_growth_cluster_random")
}
