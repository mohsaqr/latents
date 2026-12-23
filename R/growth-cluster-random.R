# Two-level growth mixtures with a continuous cluster random intercept.
#
# Occasions within persons within clusters. Person i of cluster j in class k:
#
#   y_ij = X_ij beta_k + Z_ij b_ij + u_j + e_ij,
#   b_ij ~ N(0, G_k),  e_ij ~ N(0, sigma2_k I),  u_j ~ N(0, tau2),
#
# with tau2 common to the classes (Mplus User's Guide example 10.8 without the
# between-level class variable; Muthen and Asparouhov, 2009). The growth
# classes belong to the persons.
#
# The person random effects are integrated analytically by the released
# Gaussian growth engine. Given u, the persons of a cluster are independent,
# and u shifts the intercept of every class: the log density of person i in
# class k is an exact quadratic in u,
#
#   log f_ik(u) = a_ik + b_ik u - c_ik u^2 / 2,
#   b_ik = 1' V_ik^-1 r_ik,  c_ik = 1' V_ik^-1 1,
#
# so the engine is evaluated at three shifts of the intercept (0, h, -h) and
# the quadratic serves every quadrature node. The cluster effect is integrated
# by the adaptive rule of R/quadrature.R with u = tau * eta, eta standard
# normal; at tau = 0 the likelihood is the single-level growth mixture's.

#' Match `cluster_random`
#' @param cluster_random The caller's value.
#' @return `"none"`, `"intercept"` or `"slope"`; raises `latents_bad_argument`.
#' @noRd
.gcr_match <- function(cluster_random) {
  choices <- c("none", "intercept", "slope")
  .latents_require(
    "`cluster_random` must be \"none\", \"intercept\" or \"slope\"" =
      is.character(cluster_random) && length(cluster_random) >= 1L &&
      !anyNA(cluster_random) && all(cluster_random %in% choices))
  cluster_random[[1L]]
}

#' The quadrature rule of a cluster random intercept
#' @param integration_points `NULL` (31) or an odd whole number from 5 to 101.
#' @return A rule of `.quadrature_rule()`; raises `latents_bad_argument`.
#' @noRd
.gcr_rule <- function(integration_points) {
  .latents_require(
    "`integration_points` must be NULL or a single odd whole number from 5 to 101 with `cluster_random`" =
      is.null(integration_points) ||
      (is.numeric(integration_points) && length(integration_points) == 1L &&
         is.finite(integration_points) && integration_points == round(integration_points) &&
         integration_points >= 5 && integration_points <= 101 &&
         integration_points %% 2 == 1))
  .quadrature_rule(as.integer(integration_points %||% 31L))
}

#' Shift the intercept of every class
#' @param spec The growth specification.
#' @param params The parameter list.
#' @param shift A single number added to the intercept.
#' @return The parameter list with the intercept moved.
#' @noRd
.gcr_shift <- function(spec, params, shift) {
  in_class <- match("(Intercept)", colnames(spec$x))
  if (!is.na(in_class)) {
    params$beta[in_class, ] <- params$beta[in_class, ] + shift
    return(params)
  }
  in_common <- match("(Intercept)", colnames(spec$z))
  stopifnot("the fixed part must have an intercept" = !is.na(in_common))
  params$common[in_common] <- params$common[in_common] + shift
  params
}

#' The quadratic of each person-by-class log density in the cluster effect
#'
#' @param spec The growth specification.
#' @param stats Result of `.growth_statistics()`.
#' @param params The parameter list.
#' @return A list of persons-by-classes matrices: `a` (the log density at
#'   `u = 0`), `b` and `c` (linear and quadratic coefficients) and
#'   `log_prior` (log class probabilities).
#' @noRd
.gcr_pieces <- function(spec, stats, params) {
  # A step of the outcome's own size keeps the differences well conditioned.
  step <- max(stats::sd(spec$y), sqrt(.Machine$double.eps))
  density_at <- function(shift) {
    .growth_expectation(spec, stats, .gcr_shift(spec, params, shift))$log_density
  }
  centre <- density_at(0)
  up <- density_at(step)
  down <- density_at(-step)
  prior <- .growth_structure_terms(spec, params, centre * 0)$posterior
  stopifnot("class probabilities must be persons by classes" =
              is.matrix(prior) && identical(dim(prior), dim(centre)))
  list(a = centre, b = (up - down) / (2 * step),
       c = -(up + down - 2 * centre) / step^2, log_prior = log(prior))
}

#' Person log likelihoods and class posteriors given cluster effects
#'
#' @param pieces Result of `.gcr_pieces()`.
#' @param effect Persons-by-nodes matrix of values of the cluster effect `u`.
#' @return A list with `log_likelihood` (persons by nodes) and `joint` (a
#'   list by class of the persons-by-nodes log joint densities).
#' @noRd
.gcr_person <- function(pieces, effect) {
  joint <- lapply(seq_len(ncol(pieces$a)), function(k) {
    pieces$log_prior[, k] + pieces$a[, k] + pieces$b[, k] * effect -
      pieces$c[, k] * effect^2 / 2
  })
  top <- do.call(pmax, joint)
  total <- top + log(Reduce(`+`, lapply(joint, function(one) exp(one - top))))
  list(log_likelihood = matrix(total, nrow(effect), ncol(effect)), joint = joint)
}

#' The marginal log likelihood of a two-level growth mixture
#'
#' @param spec The growth specification (single level).
#' @param stats Result of `.growth_statistics()`.
#' @param params The parameter list.
#' @param tau Standard deviation of the cluster intercept (0 gives the
#'   single-level likelihood exactly).
#' @param cluster_index Each person's cluster, `1..n_clusters`.
#' @param rule Result of `.gcr_rule()`.
#' @return A list with `log_likelihood`, `cluster_log_likelihood`, `posterior`
#'   (persons by classes), `effect_mean` and `effect_sd` (posterior moments of
#'   the cluster effects) and `located` (whether the node placement settled).
#' @noRd
.gcr_evaluate <- function(spec, stats, params, tau, cluster_index, rule) {
  stopifnot("`tau` must be a single non-negative number" =
              is.numeric(tau) && length(tau) == 1L && is.finite(tau) && tau >= 0)
  pieces <- .gcr_pieces(spec, stats, params)
  n_clusters <- max(cluster_index)
  n_classes <- ncol(pieces$a)
  class_posterior <- function(person, weight) {
    vapply(seq_len(n_classes), function(k) {
      rowSums(exp(person$joint[[k]] - person$log_likelihood) * weight)
    }, numeric(nrow(pieces$a)))  |> matrix(nrow(pieces$a), n_classes)
  }
  if (tau == 0) {
    person <- .gcr_person(pieces, matrix(0, nrow(pieces$a), 1L))
    cluster <- as.vector(rowsum(person$log_likelihood[, 1L], cluster_index, reorder = TRUE))
    return(list(log_likelihood = sum(cluster), cluster_log_likelihood = cluster,
                posterior = class_posterior(person, 1),
                effect_mean = numeric(n_clusters), effect_sd = numeric(n_clusters),
                located = TRUE))
  }
  log_conditional <- function(eta) {
    person <- .gcr_person(pieces, tau * eta[cluster_index, , drop = FALSE])
    unname(rowsum(person$log_likelihood, cluster_index, reorder = TRUE))
  }
  location <- .quadrature_locate(log_conditional, n_clusters, rule)
  grid <- .quadrature_grid(location, rule)
  marginal <- .quadrature_marginal(log_conditional(grid$eta), grid)
  effect <- tau * grid$eta
  person <- .gcr_person(pieces, effect[cluster_index, , drop = FALSE])
  mean_effect <- rowSums(marginal$posterior * effect)
  list(log_likelihood = sum(marginal$log_likelihood),
       cluster_log_likelihood = marginal$log_likelihood,
       posterior = class_posterior(person, marginal$posterior[cluster_index, , drop = FALSE]),
       effect_mean = mean_effect,
       effect_sd = sqrt(pmax(rowSums(marginal$posterior * (effect - mean_effect)^2), 0)),
       located = location$converged)
}

#' Central-difference gradient
#'
#' The likelihood carries the quadrature's error (about 1e-8), so the steps
#' are wider than for an exact function: 1e-4 here, 1e-3 for second
#' differences.
#' @param fn Function of a numeric vector.
#' @param at The point.
#' @return The gradient of `fn` at `at`.
#' @noRd
.gcr_gradient <- function(fn, at) {
  step <- 1e-4 * pmax(abs(at), 1)
  vapply(seq_along(at), function(j) {
    (fn(replace(at, j, at[j] + step[j])) - fn(replace(at, j, at[j] - step[j]))) /
      (2 * step[j])
  }, numeric(1))
}

#' Central second-difference Hessian
#' @param fn Function of a numeric vector.
#' @param at The point.
#' @return The symmetric Hessian of `fn` at `at`.
#' @noRd
.gcr_hessian <- function(fn, at) {
  step <- 1e-3 * pmax(abs(at), 1)
  n <- length(at)
  moved <- function(i, j, a, b) {
    point <- at
    point[i] <- point[i] + a * step[i]
    point[j] <- point[j] + b * step[j]
    fn(point)
  }
  centre <- fn(at)
  pairs <- which(lower.tri(diag(n), diag = TRUE), arr.ind = TRUE)
  values <- vapply(seq_len(nrow(pairs)), function(index) {
    i <- pairs[index, 1L]
    j <- pairs[index, 2L]
    if (i == j) {
      return((moved(i, i, 1, 0) - 2 * centre + moved(i, i, -1, 0)) / step[i]^2)
    }
    (moved(i, j, 1, 1) - moved(i, j, 1, -1) - moved(i, j, -1, 1) + moved(i, j, -1, -1)) /
      (4 * step[i] * step[j])
  }, numeric(1))
  hessian <- matrix(0, n, n)
  hessian[pairs] <- values
  hessian[pairs[, c(2L, 1L), drop = FALSE]] <- values
  hessian
}

#' Central-difference Jacobian
#' @param fn Function of a numeric vector returning a numeric vector.
#' @param at The point.
#' @return The Jacobian, one row per element of `fn(at)`.
#' @noRd
.gcr_jacobian <- function(fn, at) {
  step <- 1e-5 * pmax(abs(at), 1)
  columns <- lapply(seq_along(at), function(j) {
    (fn(replace(at, j, at[j] + step[j])) - fn(replace(at, j, at[j] - step[j]))) /
      (2 * step[j])
  })
  matrix(unlist(columns), ncol = length(at))
}

#' The reported parameters as one named vector
#'
#' @param spec The growth specification.
#' @param params The parameter list.
#' @param tau Standard deviation of the cluster intercept.
#' @return A data frame with `parameter`, `class`, `term` and `estimate`.
#' @noRd
.gcr_natural <- function(spec, params, tau) {
  classes <- seq_len(spec$n_classes)
  random_names <- colnames(spec$random_design)
  pairs <- which(lower.tri(diag(length(random_names)), diag = TRUE), arr.ind = TRUE)
  covariances <- .growth_covariances(spec, params)
  shares <- colMeans(matrix(
    .growth_structure_terms(spec, params, matrix(0, spec$n_groups, spec$n_classes))$posterior,
    spec$n_groups, spec$n_classes))
  coefficient <- data.frame(
    parameter = "coefficient", class = rep(as.character(classes), each = ncol(spec$x)),
    term = rep(colnames(spec$x), spec$n_classes), estimate = as.vector(params$beta))
  common <- data.frame(
    parameter = rep("coefficient", ncol(spec$z)), class = rep("all", ncol(spec$z)),
    term = colnames(spec$z) %||% character(0),
    estimate = as.numeric(params$common %||% numeric(0)))
  residual <- if (.growth_is_occasion(spec)) {
    # One row per occasion and class (the same values in every class under
    # `variance = "occasion"`).
    occasions <- .growth_n_occasions(spec)
    data.frame(parameter = "residual_variance",
               class = rep(as.character(classes), each = occasions),
               term = rep(sprintf("%s=%s", spec$occasion_time,
                                  format(spec$occasion_levels, trim = TRUE)),
                          spec$n_classes),
               estimate = as.vector(matrix(params$occasion_variance, occasions,
                                           spec$n_classes)))
  } else {
    data.frame(parameter = "residual_variance", class = as.character(classes),
               term = "residual",
               estimate = rep_len(as.vector(params$sigma2), spec$n_classes))
  }
  random <- do.call(rbind, lapply(classes, function(k) {
    data.frame(parameter = ifelse(pairs[, 1L] == pairs[, 2L], "random_variance",
                                  "random_covariance"),
               class = as.character(k),
               term = ifelse(pairs[, 1L] == pairs[, 2L], random_names[pairs[, 1L]],
                             paste(random_names[pairs[, 2L]], random_names[pairs[, 1L]],
                                   sep = ":")),
               estimate = covariances[[k]][pairs])
  }))
  share <- data.frame(parameter = "class_share", class = as.character(classes),
                      term = "share", estimate = shares)
  cluster <- data.frame(parameter = "cluster_variance", class = "all",
                        term = "(Intercept)", estimate = tau^2)
  out <- rbind(coefficient, common, residual, random, share, cluster)
  rownames(out) <- NULL
  out
}

#' Whether the likelihood can be computed at a set of parameters
#'
#' A line search can step to coordinates whose variances are zero, infinite or
#' so far apart that `I + L' Z'Z L / sigma2` loses the identity to rounding:
#' its Cholesky factor then fails although the matrix is positive definite.
#' Such coordinates have no computable likelihood and the search rejects them.
#' The bound, a random-to-residual ratio of 1e12 on the scale of `Z'Z`, is far
#' beyond any ratio data can identify. A step can also land where a variance
#' is many orders of magnitude above the outcome's own: the integration over
#' the cluster intercept then returns a number that is not a likelihood, and
#' the search would take it for a gain. A variance component above 1e6 times
#' the outcome's variance is rejected: the likelihood only falls out there.
#' @param stats Result of `.growth_statistics()`.
#' @param params The parameter list.
#' @param tau Standard deviation of the cluster intercept.
#' @param spread Variance of the outcome.
#' @return `TRUE` or `FALSE`.
#' @noRd
.gcr_computable <- function(stats, params, tau, spread) {
  random <- unlist(params$random_covariance, use.names = FALSE)
  # Occasion-specific residual variances are held in their own matrix.
  residual <- as.vector(params$occasion_variance %||% params$sigma2)
  values <- c(tau, residual, random, params$random_scale,
              unlist(params$beta, use.names = FALSE))
  if (!all(is.finite(values)) || any(residual <= 0)) return(FALSE)
  largest <- max(tau^2, residual, max(abs(random)) * max(params$random_scale))
  if (largest > 1e6 * spread) return(FALSE)
  # The dense path of occasion variances keeps no per-pattern cross-products.
  ratio <- max(abs(random)) * max(params$random_scale) *
    max(abs(stats$pattern_zz %||% 1)) / min(residual)
  ratio < 1e12
}

#' Maximize the two-level likelihood from one start
#'
#' Quasi-Newton (BFGS) on the growth engine's own unconstrained coordinates
#' plus `log(tau)`, with central-difference gradients, then Newton steps on the
#' numerical Hessian.
#' @param objective Function of the coordinates returning the log likelihood.
#' @param start Starting coordinates.
#' @param max_iter Largest number of quasi-Newton iterations.
#' @param tol Convergence tolerance.
#' @return A list with `par`, `value`, `stopped` (the quasi-Newton search met
#'   its tolerance), `decrement` (the Newton decrement), `iterations`,
#'   `gradient` and `hessian` (of the negative log likelihood).
#' @noRd
.gcr_maximize <- function(objective, start, max_iter, tol) {
  negative <- function(par) {
    value <- tryCatch(-objective(par), latents_vanished_density = function(e) Inf)
    if (is.finite(value)) value else 1e300
  }
  found <- stats::optim(start, negative, function(par) .gcr_gradient(negative, par),
                        method = "BFGS",
                        control = list(maxit = max_iter, reltol = min(tol, 1e-10)))
  par <- found$par
  value <- found$value
  hessian <- .gcr_hessian(negative, par)
  gradient <- .gcr_gradient(negative, par)
  # Newton steps where the Hessian is positive definite (`chol()` fails
  # otherwise, and the step is skipped) and the step improves: at most five,
  # each accepted only on a lower objective.
  steps <- 0L
  improving <- TRUE
  while (improving && steps < 5L) {
    steps <- steps + 1L
    factor <- tryCatch(chol(hessian), error = function(e) NULL)
    improving <- FALSE
    if (!is.null(factor)) {
      proposal <- par - backsolve(factor, forwardsolve(t(factor), gradient))
      proposed <- negative(proposal)
      if (proposed < value) {
        improving <- value - proposed > 1e-12 * max(1, abs(value))
        par <- stats::setNames(proposal, names(start))
        value <- proposed
        gradient <- .gcr_gradient(negative, par)
        hessian <- .gcr_hessian(negative, par)
      }
    }
  }
  # The Newton decrement g' H^-1 g: twice the log likelihood a further Newton
  # step is expected to gain. Infinite where the Hessian is not positive definite.
  factor <- tryCatch(chol(hessian), error = function(e) NULL)
  decrement <- if (is.null(factor)) Inf else
    sum(backsolve(factor, gradient, transpose = TRUE)^2)
  list(par = par, value = -value, iterations = unname(found$counts[["gradient"]]),
       stopped = found$convergence == 0L, decrement = decrement,
       gradient = gradient, hessian = hessian)
}

#' Check and prepare a two-level growth mixture with a cluster random intercept
#'
#' Checks the arguments, fits the single-level growth mixture that starts the
#' search and indexes the clusters of the persons.
#' @param arguments The evaluated arguments of the caller.
#' @param supplied Names of the arguments the caller gave.
#' @param extra Further argument names the caller's model takes.
#' @param errors The values of `vcov_type` the caller's model takes.
#' @return A list with `baseline` (the single-level fit), `spec`, `stats`,
#'   `with_errors`, `cluster`, `id`, `cluster_levels`, `cluster_index` (each
#'   person's cluster) and `first_row` (each person's first row among the
#'   rows of the fit); raises `latents_bad_argument` or `latents_bad_data`.
#' @noRd
.gcr_setup <- function(arguments, supplied, extra = character(0),
                       errors = c("observed", "none")) {
  .mlr_check_supplied(
    supplied,
    c("formula", "data", "n_classes", "family", "id", "class_level", "cluster",
      "cluster_random", "common", "membership", "variance", "n_starts", "max_iter",
      "tol", "min_variance", "seed", "missing", "select_start", "random",
      "random_covariance", "random_diagonal", "integration_points", "search",
      "vcov_type", "residual_time", extra),
    "A growth mixture with a cluster random intercept (`cluster_random`)")
  cluster <- arguments$cluster
  id <- arguments$id
  data <- arguments$data
  .latents_require(
    "`cluster_random = \"intercept\"` needs `cluster`, the column of the clusters of the persons" =
      is.character(cluster) && length(cluster) == 1L && !is.na(cluster),
    "`cluster_random = \"intercept\"` needs `id` (the persons), `class_level = \"group\"` and `random`" =
      !is.null(id) && !is.null(arguments$random) &&
      "group" %in% arguments$class_level && "class_level" %in% supplied,
    "`cluster` must name a column of `data` other than `id`" =
      is.data.frame(data) && cluster %in% names(data) && !identical(cluster, id),
    "`cluster_random = \"intercept\"` is fitted for `family = \"gaussian\"`" =
      !"family" %in% supplied || identical(arguments$family, "gaussian"),
    "`vcov_type` must be \"observed\" or \"none\" with `cluster_random`" =
      !"vcov_type" %in% supplied || all(arguments$vcov_type %in% errors))
  with_errors <- !("vcov_type" %in% supplied && identical(arguments$vcov_type, "none"))
  # The model without the cluster effect: the single-level growth mixture, by
  # the released engine's own search.
  passed <- setdiff(supplied, c("cluster", "cluster_random", "integration_points",
                                "vcov_type", extra))
  baseline <- do.call(mixture_regression,
                      c(arguments[passed], list(vcov_type = "none")))
  spec <- baseline$spec
  stats <- .growth_statistics(spec)
  .latents_require(
    "`cluster_random = \"intercept\"` needs an intercept in `formula` or `common`" =
      "(Intercept)" %in% c(colnames(spec$x), colnames(spec$z)))
  reproduced <- .growth_expectation(spec, stats, baseline$params)$log_likelihood
  stopifnot("the single-level fit must be reproduced from its parameters" =
              abs(reproduced - baseline$log_likelihood) <
              1e-6 * max(1, abs(baseline$log_likelihood)))
  person <- spec$group_index
  first_row <- match(seq_len(spec$n_groups), person)
  values <- data[[cluster]][spec$kept_rows]
  if (anyNA(values)) {
    stop(errorCondition(sprintf(
      "`cluster` (`%s`) has missing values on rows of the fit.", cluster),
      class = "latents_bad_data", call = NULL))
  }
  varies <- vapply(split(values, person), function(one) length(unique(one)) > 1L,
                   logical(1))
  if (any(varies)) {
    stop(errorCondition(sprintf(paste(
      "The persons of `%s` are nested in the clusters of `%s`: every row of a",
      "person must have one cluster, and %d persons have several."), id, cluster,
      sum(varies)), class = "latents_bad_data", call = NULL))
  }
  cluster_levels <- sort(unique(values))
  cluster_index <- match(values[first_row], cluster_levels)
  .latents_require(
    "A cluster random intercept needs at least 3 clusters, one of them with several persons" =
      length(cluster_levels) >= 3L && length(cluster_levels) < spec$n_groups)
  list(baseline = baseline, spec = spec, stats = stats, with_errors = with_errors,
       cluster = cluster, id = id, cluster_levels = cluster_levels,
       cluster_index = cluster_index, first_row = first_row)
}

#' Fit a two-level growth mixture with a cluster random intercept
#'
#' [mixture_regression()] with `id` (the persons), `class_level = "group"`,
#' `random`, `cluster` (the clusters of the persons) and
#' `cluster_random = "intercept"`.
#' @param arguments The evaluated arguments of the caller.
#' @param supplied Names of the arguments the caller gave.
#' @param call The caller's call.
#' @return A `latents_growth_cluster_random` fit.
#' @noRd
.gcr_fit <- function(arguments, supplied, call) {
  # A cluster effect on the class logits, or classes of clusters, beside the
  # random intercept: the two-dimensional model of R/growth-cluster-classes.R.
  if (.gcc_requested(arguments, supplied)) return(.gcc_fit(arguments, supplied, call))
  .latents_require(
    "`slope_on_intercept` needs `cluster_random = \"slope\"`" =
      !"slope_on_intercept" %in% supplied || isFALSE(arguments$slope_on_intercept))
  supplied <- setdiff(supplied, "slope_on_intercept")
  rule <- .gcr_rule(arguments$integration_points)
  setup <- .gcr_setup(arguments, supplied)
  baseline <- setup$baseline
  spec <- setup$spec
  stats <- setup$stats
  with_errors <- setup$with_errors
  cluster <- setup$cluster
  id <- setup$id
  cluster_levels <- setup$cluster_levels
  cluster_index <- setup$cluster_index
  theta <- .growth_pack(spec, baseline$params)
  stopifnot("the single-level parameters must be finite" = all(is.finite(theta)))
  spread <- stats::var(spec$y)
  objective <- function(par) {
    params <- .growth_unpack(spec, par[-length(par)], baseline$params)
    tau <- exp(par[[length(par)]])
    if (!.gcr_computable(stats, params, tau, spread)) return(-Inf)
    .gcr_evaluate(spec, stats, params, tau, cluster_index, rule)$log_likelihood
  }
  max_iter <- as.integer(arguments$max_iter %||% 1000L)
  tol <- arguments$tol %||% 1e-8
  # The start of the cluster variance: the best of a few fractions of the
  # outcome's variance at the single-level estimates.
  candidates <- log(sqrt(c(0.02, 0.1, 0.3, 0.6) * spread))
  values_found <- vapply(candidates, function(log_sd) {
    objective(c(theta, log_sd))
  }, numeric(1))
  best <- .gcr_maximize(
    objective, c(theta, cluster.log_sd = candidates[[which.max(values_found)]]),
    max_iter, tol)
  n_theta <- length(theta)
  params <- .growth_unpack(spec, best$par[seq_len(n_theta)], baseline$params)
  tau <- exp(best$par[[n_theta + 1L]])
  expectation <- .gcr_evaluate(spec, stats, params, tau, cluster_index, rule)
  finer <- .gcr_evaluate(spec, stats, params, tau, cluster_index,
                         .quadrature_double(rule))$log_likelihood
  estimates <- .gcr_natural(spec, params, tau)
  estimates$se <- NA_real_
  boundary <- tau^2 < 1e-6 * spread
  if (with_errors && !boundary) {
    covariance <- tryCatch(chol2inv(chol(best$hessian)), error = function(e) NULL)
    if (is.null(covariance)) {
      warning(warningCondition(paste(
        "The information matrix of the two-level growth mixture is not positive",
        "definite: no standard errors are reported."),
        class = "latents_singular_information", call = NULL))
    } else {
      jacobian <- .gcr_jacobian(function(par) {
        .gcr_natural(spec, .growth_unpack(spec, par[seq_len(n_theta)], baseline$params),
                     exp(par[[n_theta + 1L]]))$estimate
      }, best$par)
      estimates$se <- sqrt(pmax(rowSums((jacobian %*% covariance) * jacobian), 0))
    }
  }
  if (boundary) {
    warning(warningCondition(paste(
      "The cluster intercept variance is on its boundary (zero): the fit is the",
      "single-level growth mixture, and no standard errors are reported."),
      class = "latents_random_boundary", call = NULL))
  }
  # On the boundary the Hessian is singular in log(tau): the search's own stop.
  converged <- isTRUE(best$stopped) && isTRUE(expectation$located) &&
    (boundary || best$decrement < 1e-6)
  if (!converged) {
    # The warning names what did not settle: the search itself, or the
    # placement of the integration nodes at the estimates it found.
    reason <- if (!isTRUE(expectation$located) && isTRUE(best$stopped) &&
                  (boundary || best$decrement < 1e-6)) {
      "the placement of the integration nodes did not settle at the estimates"
    } else {
      sprintf("Newton decrement %.3g after %d iterations", best$decrement, best$iterations)
    }
    warning(warningCondition(sprintf(
      "The two-level growth mixture did not converge (%s).", reason),
      class = "latents_no_converge", call = NULL))
  }
  n_parameters <- n_theta + 1L
  log_likelihood <- expectation$log_likelihood
  structure(list(
    call = call, formula = arguments$formula, id = id, cluster = cluster,
    n_classes = spec$n_classes, spec = spec, params = params,
    cluster_sd = tau, cluster_variance = tau^2,
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    n_persons = spec$n_groups, n_clusters = length(cluster_levels), n_rows = spec$n,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(spec$n_groups) * n_parameters,
    converged = converged, iterations = best$iterations, boundary = boundary,
    quadrature = list(points = length(rule$nodes),
                      error = abs(finer - log_likelihood)),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters),
    estimates = estimates, posterior = expectation$posterior,
    person_values = spec$group_levels, person_cluster = cluster_levels[cluster_index],
    cluster_values = cluster_levels, cluster_effects = expectation$effect_mean,
    cluster_effect_sd = expectation$effect_sd, cluster_index = cluster_index),
    class = "latents_growth_cluster_random")
}

#' Tables of a two-level growth mixture with a cluster random intercept
#'
#' @param x A `latents_growth_cluster_random` fit.
#' @param row.names,optional Unused.
#' @param what `"estimates"` (default; one row per parameter: `parameter`,
#'   `class`, `term`, `estimate`, `se`), `"persons"` (one row per person: the
#'   person, its cluster, `class` and one `probability_<k>` column per class),
#'   `"clusters"` (one row per cluster: `cluster`, `n_persons`, the posterior
#'   mean `effect` and its `sd`; with `cluster_random = "slope"` also
#'   `slope_effect` and `slope_sd`, those of the cluster's slope effect; with
#'   `random_membership` also
#'   `membership_effect`, the posterior mean of the standard normal effect on
#'   the class logits, and with classes of clusters `cluster_class` and one
#'   `cluster_class_probability_<g>` column per cluster class) or `"fit"` (one row: log likelihood,
#'   parameters, criteria, convergence, quadrature error).
#' @param ... Unused.
#' @return A data frame.
#' @noRd
as.data.frame.latents_growth_cluster_random <- function(x, row.names = NULL,
                                                        optional = FALSE,
                                                        what = c("estimates", "persons",
                                                                 "clusters", "fit"),
                                                        ...) {
  what <- match.arg(what)
  switch(
    what,
    estimates = x$estimates,
    persons = {
      probabilities <- as.data.frame(x$posterior)
      names(probabilities) <- sprintf("probability_%d", seq_len(x$n_classes))
      cbind(stats::setNames(data.frame(x$person_values, x$person_cluster),
                            c(x$id, x$cluster)),
            class = max.col(x$posterior, ties.method = "first"), probabilities)
    },
    clusters = {
      out <- data.frame(cluster = x$cluster_values,
                        n_persons = tabulate(x$cluster_index, x$n_clusters),
                        effect = x$cluster_effects, sd = x$cluster_effect_sd)
      # The models of R/growth-cluster-slope.R and R/growth-cluster-classes.R
      # add their own columns.
      if (!is.null(x$cluster_slope_effects)) {
        out$slope_effect <- x$cluster_slope_effects
        out$slope_sd <- x$cluster_slope_effect_sd
      }
      if (!is.null(x$membership_effects)) out$membership_effect <- x$membership_effects
      if (!is.null(x$cluster_class_posterior)) {
        probabilities <- as.data.frame(x$cluster_class_posterior)
        names(probabilities) <- sprintf("cluster_class_probability_%d",
                                        seq_len(x$n_group_classes))
        out <- cbind(out, cluster_class = max.col(x$cluster_class_posterior,
                                                  ties.method = "first"), probabilities)
      }
      out
    },
    fit = data.frame(
      n_classes = x$n_classes, n_persons = x$n_persons, n_clusters = x$n_clusters,
      log_likelihood = x$log_likelihood, n_parameters = x$n_parameters,
      aic = x$aic, bic = x$bic, converged = x$converged,
      cluster_variance = x$cluster_variance,
      single_level_log_likelihood = x$baseline$log_likelihood,
      integration_points = x$quadrature$points, quadrature_error = x$quadrature$error))
}

#' Print a two-level growth mixture with a cluster random intercept
#' @param x A `latents_growth_cluster_random` fit.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @noRd
print.latents_growth_cluster_random <- function(x, ...) {
  cat(sprintf(
    "Two-level growth mixture: %d class%s of %d persons (`%s`) in %d clusters (`%s`)\n",
    x$n_classes, if (x$n_classes == 1L) "" else "es", x$n_persons, x$id,
    x$n_clusters, x$cluster))
  cat(sprintf("Cluster random intercept: variance %.4f (sd %.4f), common to the classes\n",
              x$cluster_variance, x$cluster_sd))
  if (identical(x$cluster_random, "slope")) {
    cat(sprintf("Cluster random slope: variance %.4f, covariance with the intercept %.4f\n",
                x$cluster_covariance[2L, 2L], x$cluster_covariance[2L, 1L]))
  }
  if (isTRUE(x$slope_on_intercept)) {
    cat(sprintf("Slope on intercept within clusters, by cluster class: %s\n",
                paste(sprintf("%.4f", x$slope_regression), collapse = ", ")))
  }
  if (isTRUE(x$random_membership)) {
    cat(sprintf("Cluster effect on the class logits: loading%s %s (class 1: 0)\n",
                if (x$n_classes > 2L) "s" else "",
                paste(sprintf("%.4f", x$membership_loadings[-1L]), collapse = ", ")))
  }
  if (isTRUE(x$n_group_classes > 1L)) {
    cat(sprintf("Classes of clusters: %d, intercept shifts %s\n", x$n_group_classes,
                paste(sprintf("%.4f", x$cluster_class_shifts), collapse = ", ")))
    if (!is.null(x$cluster_class_slope_shifts)) {
      cat(sprintf("Slope shifts of the classes of clusters: %s\n",
                  paste(sprintf("%.4f", x$cluster_class_slope_shifts), collapse = ", ")))
    }
  }
  cat(sprintf("Log likelihood %.4f with %d parameters (single level: %.4f); BIC %.2f\n",
              x$log_likelihood, x$n_parameters, x$baseline$log_likelihood, x$bic))
  if (is.na(x$quadrature$points)) {
    cat(sprintf("Converged: %s; closed-form likelihood (no numerical integration)\n",
                if (x$converged) "yes" else "no"))
  } else {
    cat(sprintf("Converged: %s; %d integration points (error %.1e)\n",
                if (x$converged) "yes" else "no", x$quadrature$points, x$quadrature$error))
  }
  print(x$estimates, row.names = FALSE, digits = 4)
  cat("Tables: as.data.frame(x, what = \"estimates\" / \"persons\" / \"clusters\" / \"fit\")\n")
  invisible(x)
}

#' Log likelihood of a two-level growth mixture
#' @param object A `latents_growth_cluster_random` fit.
#' @param ... Unused.
#' @return A `logLik` object with `df` and `nobs` (the persons).
#' @noRd
logLik.latents_growth_cluster_random <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$n_persons,
            class = "logLik")
}
