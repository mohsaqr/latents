# Two-level growth models with a cluster random intercept and slope, classes
# of clusters and a regression of the persons' slope on their intercept.
#
# Occasions within persons within clusters. Person i of cluster j at time t,
# the cluster in cluster class g:
#
#   y_ijt = x_ijt' beta + (d_g0 + u_j0) + (d_g1 + u_j1) t + b_ij0 + b_ij1 t + e_ijt,
#   (u_j0, u_j1) ~ N(0, T),  e_ijt ~ N(0, sigma2),
#   P(cluster class g | z_j) = softmax_g(z_j' delta_g),
#
# with d_1 = 0 and delta_1 = 0. The persons' effects (b_ij0, b_ij1) are either
# N(0, G), or, with `slope_on_intercept`, the slope factor is regressed on the
# intercept factor within clusters, with a coefficient of each cluster class:
#
#   i_ij = w_ij' beta_w + b_ij0,           b_ij0 ~ N(0, psi_0),
#   s_ij = s_g i_ij + (direct effects) + r_ij,   r_ij ~ N(0, psi_1),
#
# where w_ij holds the fixed terms that are constant within a person and vary
# within a cluster: the predictors of the persons' intercept factor. In
# cluster class g the mean then gains s_g t w_ij' beta_w, and the persons'
# effects have variances psi_0 and s_g^2 psi_0 + psi_1 and covariance
# s_g psi_0 (Mplus User's Guide example 10.8: `s | sw ON iw` with the mean of
# s of each between-level class and its variance fixed at 0).
#
# Given the cluster class everything is normal, so a cluster's likelihood is
# closed form: with V the covariance of a person's occasions, Z their design
# of the two growth factors, r their residuals, b = sum Z' V^-1 r and
# H = sum Z' V^-1 Z over the cluster's persons,
#
#   log L_jg = sum log N(r; 0, V) - log|I + T H| / 2 + b' (I + T H)^-1 T b / 2.
#
# No numerical integration is involved.
#
# Reference: Muthen, B., & Asparouhov, T. (2009). Multilevel regression
# mixture analysis. Journal of the Royal Statistical Society, Series A, 172,
# 639-657.

#' Check `slope_on_intercept` and whether it is asked for
#' @param slope_on_intercept The caller's value.
#' @return `TRUE` or `FALSE`; raises `latents_bad_argument`.
#' @noRd
.gcs_match_regression <- function(slope_on_intercept) {
  .latents_require(
    "`slope_on_intercept` must be TRUE or FALSE" =
      isTRUE(slope_on_intercept) || isFALSE(slope_on_intercept))
  slope_on_intercept
}

#' Sum the rows of a matrix by cluster, one row per cluster
#' @param values A vector or matrix, one row per person.
#' @param cluster Each person's cluster.
#' @param n_clusters Number of clusters.
#' @return A clusters-by-columns matrix (zero for a cluster without persons).
#' @noRd
.gcs_by_cluster <- function(values, cluster, n_clusters) {
  sums <- rowsum(values, cluster, reorder = TRUE)
  out <- matrix(0, n_clusters, ncol(sums))
  out[as.integer(rownames(sums)), ] <- sums
  out
}

#' The model: designs, patterns of occasions and the layout of the coordinates
#'
#' @param setup Result of `.gcr_setup()`.
#' @param n_group Number of cluster classes.
#' @param group_design Clusters-by-terms design of the cluster classes.
#' @param regress Whether the slope factor is regressed on the intercept factor.
#' @return A list: `y`, `x` (rows by fixed terms), `slope` (the slope
#'   variable of each row), `intercept_column` and `slope_column` (of `x`),
#'   `within` (columns of `x` that predict the persons' intercept factor),
#'   `patterns` (a list: `design`, `rows` (persons by occasions), `cluster`
#'   and `count` (persons of each cluster)), `index`, `names`, `n_parameters`
#'   and the cluster bookkeeping.
#' @noRd
.gcs_model <- function(setup, n_group, group_design, regress) {
  spec <- setup$spec
  x <- cbind(spec$x, spec$z)
  random <- spec$random_design
  .latents_require(
    "`cluster_random = \"slope\"` needs `random` with an intercept and one slope (`random = ~ 1 + time`)" =
      is.matrix(random) && ncol(random) == 2L &&
      identical(colnames(random)[[1L]], "(Intercept)"),
    "`cluster_random = \"slope\"` is fitted with one residual variance (`variance` \"varying\" or \"equal\")" =
      !.growth_is_occasion(spec))
  slope_name <- colnames(random)[[2L]]
  .latents_require(
    "`cluster_random = \"slope\"` needs the intercept and the slope of `random` among the terms of `formula`" =
      all(c("(Intercept)", slope_name) %in% colnames(x)))
  person <- spec$group_index
  n_persons <- spec$n_groups
  n_clusters <- length(setup$cluster_levels)
  cluster_index <- setup$cluster_index
  rows_of <- split(seq_len(nrow(x)), person)
  key <- vapply(rows_of, function(rows) {
    paste(format(random[rows, 2L], digits = 15L), collapse = ",")
  }, character(1))
  pattern_of <- match(key, unique(key))
  patterns <- lapply(seq_len(max(pattern_of)), function(p) {
    persons <- which(pattern_of == p)
    rows <- matrix(unlist(rows_of[persons], use.names = FALSE), nrow = length(persons),
                   byrow = TRUE)
    list(design = random[rows[1L, ], , drop = FALSE], rows = rows,
         cluster = cluster_index[persons],
         count = tabulate(cluster_index[persons], n_clusters))
  })
  # The predictors of the persons' intercept factor: fixed terms constant
  # within a person that vary within a cluster.
  first_row <- setup$first_row
  row_cluster <- cluster_index[person]
  cluster_row <- match(seq_len(n_clusters), row_cluster)
  of_person <- colSums(abs(x - x[first_row[person], , drop = FALSE])) == 0
  of_cluster <- colSums(abs(x - x[cluster_row[row_cluster], , drop = FALSE])) == 0
  within <- which(of_person & !of_cluster)
  groups <- seq_len(n_group)[-1L]
  counts <- c(beta = ncol(x), sigma = 1L, random = if (regress) 2L else 3L,
              regression = if (regress) n_group else 0L, cluster = 3L,
              shifts = 2L * length(groups), group = length(groups) * ncol(group_design))
  ends <- cumsum(counts)
  index <- Map(function(count, end) seq_len(count) + end - count, counts, ends)
  names_of <- c(
    sprintf("coefficient.%s", colnames(x)), "residual.log_sd",
    if (regress) sprintf("random.log_sd.%s", colnames(random)) else
      c("random.chol_11", "random.chol_21", "random.chol_22"),
    if (regress) sprintf("slope_on_intercept.class_%d", seq_len(n_group)),
    c("cluster.chol_11", "cluster.chol_21", "cluster.chol_22"),
    sprintf("cluster_class_shift.class_%d.%s", rep(groups, each = 2L),
            rep(colnames(random), length(groups))),
    sprintf("cluster_class_membership.class_%d.%s", rep(groups, each = ncol(group_design)),
            rep(colnames(group_design), length(groups))))
  list(y = as.numeric(spec$y), x = x, slope = random[, 2L],
       random_names = colnames(random),
       intercept_column = match("(Intercept)", colnames(x)),
       slope_column = match(slope_name, colnames(x)), within = within,
       patterns = patterns, n_persons = n_persons, n_clusters = n_clusters,
       n_group = n_group, group_design = group_design, regress = regress,
       index = index, names = names_of, n_parameters = unname(ends[["group"]]),
       class_columns = ncol(spec$x), spread = stats::var(as.numeric(spec$y)))
}

#' A covariance matrix from its three Cholesky coordinates
#' @param values `log(l11)`, `l21`, `log(l22)`.
#' @return A 2 x 2 covariance matrix.
#' @noRd
.gcs_covariance <- function(values) {
  factor <- matrix(c(exp(values[[1L]]), values[[2L]], 0, exp(values[[3L]])), 2L, 2L)
  tcrossprod(factor)
}

#' The three Cholesky coordinates of a covariance matrix
#' @param covariance A positive definite 2 x 2 matrix.
#' @return `log(l11)`, `l21`, `log(l22)`.
#' @noRd
.gcs_cholesky <- function(covariance) {
  factor <- t(chol(covariance))
  c(log(factor[1L, 1L]), factor[2L, 1L], log(factor[2L, 2L]))
}

#' The parts of a coordinate vector
#'
#' @param model The model of `.gcs_model()`.
#' @param par The coordinates.
#' @return A list with `beta`, `sigma2`, `random` (a list by cluster class of
#'   the covariance of the persons' two effects), `regression` (the
#'   coefficient of each cluster class, or `NULL`), `variances` (with the
#'   regression: of the intercept factor and of the slope factor given it),
#'   `cluster` (the covariance of the cluster's two effects), `shifts`
#'   (cluster classes by two, the first row 0) and `group` (terms by cluster
#'   classes, the first column 0).
#' @noRd
.gcs_parts <- function(model, par) {
  index <- model$index
  par <- unname(par)
  n_group <- model$n_group
  if (model$regress) {
    variances <- exp(2 * par[index$random])
    regression <- par[index$regression]
    random <- lapply(regression, function(s) {
      matrix(c(variances[[1L]], s * variances[[1L]], s * variances[[1L]],
               s^2 * variances[[1L]] + variances[[2L]]), 2L, 2L)
    })
  } else {
    variances <- NULL
    regression <- NULL
    random <- rep(list(.gcs_covariance(par[index$random])), n_group)
  }
  shifts <- matrix(0, n_group, 2L)
  shifts[-1L, ] <- matrix(par[index$shifts], ncol = 2L, byrow = TRUE)
  group <- matrix(0, ncol(model$group_design), n_group)
  group[, -1L] <- par[index$group]
  list(beta = par[index$beta], sigma2 = exp(2 * par[[index$sigma]]), random = random,
       regression = regression, variances = variances,
       cluster = .gcs_covariance(par[index$cluster]), shifts = shifts, group = group)
}

#' The log likelihood, exactly
#'
#' @param model The model of `.gcs_model()`.
#' @param par The coordinates.
#' @param detail Whether to return the posterior quantities as well.
#' @return A list with `log_likelihood` and `cluster_log_likelihood`; with
#'   `detail` also `group_posterior` (clusters by cluster classes) and
#'   `effect_mean`, `effect_sd` (clusters by two: the posterior moments of the
#'   cluster's intercept and slope effects, the class shifts not included).
#' @noRd
.gcs_evaluate <- function(model, par, detail = FALSE) {
  parts <- .gcs_parts(model, par)
  n_clusters <- model$n_clusters
  groups <- seq_len(model$n_group)
  fixed <- as.vector(model$x %*% parts$beta)
  indirect <- if (model$regress && length(model$within)) {
    model$slope * as.vector(model$x[, model$within, drop = FALSE] %*% parts$beta[model$within])
  } else 0
  target <- parts$cluster
  by_class <- lapply(groups, function(g) {
    residual <- model$y - fixed - parts$shifts[g, 1L] - parts$shifts[g, 2L] * model$slope -
      (if (model$regress) parts$regression[[g]] else 0) * indirect
    constant <- numeric(n_clusters)
    b <- matrix(0, n_clusters, 2L)
    h <- matrix(0, n_clusters, 4L)
    for (pattern in model$patterns) { # each pattern adds to the clusters' sums
      design <- pattern$design
      covariance <- design %*% parts$random[[g]] %*% t(design)
      diag(covariance) <- diag(covariance) + parts$sigma2
      root <- chol(covariance)
      inverse <- chol2inv(root)
      values <- matrix(residual[pattern$rows], nrow(pattern$rows))
      weighted <- values %*% inverse
      person <- -0.5 * (ncol(values) * log(2 * pi) + rowSums(weighted * values)) -
        sum(log(diag(root)))
      constant <- constant + .gcs_by_cluster(person, pattern$cluster, n_clusters)[, 1L]
      b <- b + .gcs_by_cluster(weighted %*% design, pattern$cluster, n_clusters)
      h <- h + outer(pattern$count, as.vector(crossprod(design, inverse %*% design)))
    }
    # M = I + T H, a 2 x 2 matrix of each cluster; H is symmetric.
    m11 <- 1 + target[1L, 1L] * h[, 1L] + target[1L, 2L] * h[, 2L]
    m12 <- target[1L, 1L] * h[, 3L] + target[1L, 2L] * h[, 4L]
    m21 <- target[2L, 1L] * h[, 1L] + target[2L, 2L] * h[, 2L]
    m22 <- 1 + target[2L, 1L] * h[, 3L] + target[2L, 2L] * h[, 4L]
    determinant <- m11 * m22 - m12 * m21
    t1 <- target[1L, 1L] * b[, 1L] + target[1L, 2L] * b[, 2L]
    t2 <- target[2L, 1L] * b[, 1L] + target[2L, 2L] * b[, 2L]
    mean1 <- (m22 * t1 - m12 * t2) / determinant
    mean2 <- (m11 * t2 - m21 * t1) / determinant
    list(log_likelihood = constant - 0.5 * log(determinant) +
           0.5 * (b[, 1L] * mean1 + b[, 2L] * mean2),
         mean = cbind(mean1, mean2),
         variance = cbind((m22 * target[1L, 1L] - m12 * target[2L, 1L]) / determinant,
                          (m11 * target[2L, 2L] - m21 * target[1L, 2L]) / determinant))
  })
  log_group <- .mixture_log_softmax(model$group_design, parts$group)
  joint <- log_group + vapply(by_class, `[[`, numeric(n_clusters), "log_likelihood")
  cluster <- .latents_log_sum_exp(joint)
  out <- list(log_likelihood = sum(cluster), cluster_log_likelihood = cluster)
  if (!detail) return(out)
  posterior <- exp(joint - cluster)
  first <- Reduce(`+`, lapply(groups, function(g) posterior[, g] * by_class[[g]]$mean))
  second <- Reduce(`+`, lapply(groups, function(g) {
    posterior[, g] * (by_class[[g]]$variance + by_class[[g]]$mean^2)
  }))
  c(out, list(group_posterior = posterior, effect_mean = unname(first),
              effect_sd = unname(sqrt(pmax(second - first^2, 0)))))
}

#' The log likelihood at a set of coordinates, or `-Inf` where it has none
#' @param model The model of `.gcs_model()`.
#' @param par The coordinates.
#' @return A single number.
#' @noRd
.gcs_value <- function(model, par) {
  if (!all(is.finite(par)) || any(abs(par[model$index$group]) > 1e3)) return(-Inf)
  parts <- .gcs_parts(model, par)
  variances <- c(parts$sigma2, diag(parts$cluster),
                 unlist(lapply(parts$random, diag), use.names = FALSE))
  if (!all(is.finite(variances)) || parts$sigma2 < 1e-10 * model$spread ||
      max(variances) > 1e6 * model$spread) {
    return(-Inf)
  }
  value <- tryCatch(.gcs_evaluate(model, par)$log_likelihood, error = function(e) -Inf)
  if (is.finite(value)) value else -Inf
}

#' The reported parameters
#'
#' @param model The model of `.gcs_model()`.
#' @param par The coordinates.
#' @return A data frame with `parameter`, `class`, `term` and `estimate`.
#' @noRd
.gcs_natural <- function(model, par) {
  parts <- .gcs_parts(model, par)
  names_of <- model$random_names
  rows <- function(parameter, class, term, estimate) {
    data.frame(parameter = rep(parameter, length(estimate)), class = as.character(class),
               term = term, estimate = as.numeric(estimate))
  }
  terms <- colnames(model$x)
  coefficient <- rows("coefficient",
                      ifelse(seq_along(terms) <= model$class_columns, "1", "all"), terms,
                      parts$beta)
  residual <- rows("residual_variance", "1", "residual", parts$sigma2)
  pair <- paste(names_of[[1L]], names_of[[2L]], sep = ":")
  random <- if (model$regress) rbind(
    rows("random_variance", c("1", "1"), names_of, parts$variances),
    rows("slope_on_intercept", seq_len(model$n_group), rep(names_of[[2L]], model$n_group),
         parts$regression)) else rbind(
    rows("random_variance", c("1", "1"), names_of, diag(parts$random[[1L]])),
    rows("random_covariance", "1", pair, parts$random[[1L]][2L, 1L]))
  cluster <- rbind(
    rows("cluster_variance", c("all", "all"), names_of, diag(parts$cluster)),
    rows("cluster_covariance", "all", pair, parts$cluster[2L, 1L]))
  groups <- seq_len(model$n_group)
  group <- if (model$n_group > 1L) rbind(
    rows("cluster_class_mean", rep(groups, each = 2L), rep(names_of, model$n_group),
         as.vector(t(sweep(parts$shifts, 2L,
                           parts$beta[c(model$intercept_column, model$slope_column)], "+")))),
    rows("cluster_class_shift", rep(groups[-1L], each = 2L),
         rep(names_of, model$n_group - 1L), as.vector(t(parts$shifts[-1L, , drop = FALSE]))),
    rows("cluster_class_membership", rep(groups[-1L], each = ncol(model$group_design)),
         rep(colnames(model$group_design), model$n_group - 1L),
         parts$group[, -1L, drop = FALSE]),
    rows("cluster_class_share", groups, rep("share", model$n_group),
         colMeans(exp(.mixture_log_softmax(model$group_design, parts$group)))))
  out <- rbind(coefficient, residual, random, cluster, group)
  rownames(out) <- NULL
  out
}

#' The same model with the cluster classes ordered by their intercept
#'
#' The first cluster class has the lowest intercept (shifts 0).
#' @param model The model of `.gcs_model()`.
#' @param par The coordinates.
#' @return The coordinates of the same distribution in that labelling.
#' @noRd
.gcs_canonical <- function(model, par) {
  if (model$n_group == 1L) return(par)
  index <- model$index
  parts <- .gcs_parts(model, par)
  order_of <- order(parts$shifts[, 1L])
  lowest <- parts$shifts[order_of[[1L]], ]
  moved <- c(model$intercept_column, model$slope_column)
  par[index$beta[moved]] <- par[index$beta[moved]] + lowest
  shifts <- sweep(parts$shifts[order_of, , drop = FALSE], 2L, lowest, "-")
  par[index$shifts] <- as.vector(t(shifts[-1L, , drop = FALSE]))
  if (model$regress) par[index$regression] <- parts$regression[order_of]
  group <- parts$group[, order_of, drop = FALSE]
  par[index$group] <- as.vector((group - group[, 1L])[, -1L, drop = FALSE])
  par
}

#' The same model with one class of clusters
#' @param model A model of `.gcs_model()`.
#' @return The model without the shifts and the coefficients of the cluster
#'   classes, and with one regression coefficient.
#' @noRd
.gcs_single <- function(model) {
  counts <- c(lengths(model$index[c("beta", "sigma", "random")]),
              regression = if (model$regress) 1L else 0L, cluster = 3L, shifts = 0L,
              group = 0L)
  ends <- cumsum(counts)
  full <- model$index
  kept <- c(full$beta, full$sigma, full$random,
            if (model$regress) full$regression[[1L]], full$cluster)
  utils::modifyList(model, list(
    n_group = 1L,
    group_design = matrix(1, model$n_clusters, 1L, dimnames = list(NULL, "(Intercept)")),
    index = Map(function(count, end) seq_len(count) + end - count, counts, ends),
    n_parameters = unname(ends[["group"]]), names = model$names[kept]))
}

#' Starting coordinates with one class of clusters
#'
#' From the single-level estimates: a fraction of the persons' covariance is
#' given to the clusters.
#' @param model A model of `.gcs_single()`.
#' @param baseline The single-level fit.
#' @param fraction The clusters' part of the single-level covariance.
#' @return Starting coordinates of `model`.
#' @noRd
.gcs_single_start <- function(model, baseline, fraction) {
  spec <- baseline$spec
  params <- baseline$params
  covariance <- .growth_covariances(spec, params)[[1L]]
  floor_at <- 1e-4 * model$spread
  variances <- pmax(diag(covariance), floor_at)
  limit <- 0.95 * sqrt(prod(variances))
  covariance <- matrix(c(variances[[1L]], rep(max(min(covariance[2L, 1L], limit), -limit), 2L),
                         variances[[2L]]), 2L, 2L)
  persons <- (1 - fraction) * covariance
  random <- if (model$regress) {
    slope <- persons[2L, 1L] / persons[1L, 1L]
    c(log(persons[1L, 1L]) / 2, log(max(persons[2L, 2L] - slope^2 * persons[1L, 1L],
                                        floor_at)) / 2, slope)
  } else .gcs_cholesky(persons)
  sigma2 <- max(as.vector(params$sigma2)[[1L]], floor_at)
  start <- c(as.vector(params$beta[, 1L]), as.numeric(params$common %||% numeric(0)),
             log(sigma2) / 2, random, .gcs_cholesky(diag(fraction * variances)))
  stopifnot("one start per coordinate" = length(start) == model$n_parameters)
  stats::setNames(start, model$names)
}

#' Starting coordinates with classes of clusters
#'
#' The clusters are ordered along a direction of their posterior mean effects
#' under one cluster class and cut into equal parts: the parts' means start
#' the shifts (stretched by `stretch`), their spread the cluster covariance,
#' their sizes the class logits.
#' @param model The model with the cluster classes.
#' @param single The model with one cluster class.
#' @param par Its coordinates.
#' @param effects Its clusters' posterior mean effects (clusters by two).
#' @param direction Two weights on the standardized effects.
#' @param stretch A factor on the distances between the parts' means.
#' @return Starting coordinates of `model`.
#' @noRd
.gcs_group_start <- function(model, single, par, effects, direction, stretch) {
  n_group <- model$n_group
  scale <- pmax(apply(effects, 2L, stats::sd), sqrt(.Machine$double.eps))
  score <- as.vector(sweep(effects, 2L, scale, "/") %*% direction)
  part <- ceiling(rank(score, ties.method = "first") * n_group / length(score))
  means <- t(vapply(seq_len(n_group), function(g) {
    colMeans(effects[part == g, , drop = FALSE])
  }, numeric(2)))
  within <- colMeans((effects - means[part, , drop = FALSE])^2)
  shifts <- stretch * sweep(means, 2L, means[1L, ], "-")
  index <- model$index
  from <- single$index
  parts <- .gcs_parts(single, par)
  start <- numeric(model$n_parameters)
  start[index$beta] <- par[from$beta]
  moved <- c(model$intercept_column, model$slope_column)
  # The clusters' mean effect stays where the single class put it.
  start[index$beta[moved]] <- start[index$beta[moved]] + colMeans(effects) -
    colMeans(shifts[part, , drop = FALSE])
  start[index$sigma] <- par[from$sigma]
  start[index$random] <- par[from$random]
  if (model$regress) start[index$regression] <- par[[from$regression]]
  start[index$cluster] <- .gcs_cholesky(diag(pmax(within, 0.09 * diag(parts$cluster))))
  start[index$shifts] <- as.vector(t(shifts[-1L, , drop = FALSE]))
  group <- matrix(0, ncol(model$group_design), n_group - 1L)
  group[1L, ] <- log(tabulate(part, n_group)[-1L] / sum(part == 1L))
  start[index$group] <- as.vector(group)
  stats::setNames(start, model$names)
}

#' Fit a two-level growth model with a cluster random intercept and slope
#'
#' [mixture_regression()] with `id` (the persons), `class_level = "group"`,
#' `random = ~ 1 + time`, `cluster` and `cluster_random = "slope"`;
#' `n_group_classes` gives the clusters classes and `slope_on_intercept`
#' regresses the persons' slope factor on their intercept factor.
#' @param arguments The evaluated arguments of the caller.
#' @param supplied Names of the arguments the caller gave.
#' @param call The caller's call.
#' @return A `latents_growth_cluster_random` fit.
#' @noRd
.gcs_fit <- function(arguments, supplied, call) {
  regress <- .gcs_match_regression(arguments$slope_on_intercept)
  .latents_require(
    "`cluster_random = \"slope\"` is fitted with one growth class (`n_classes = 1`): its classes are those of the clusters (`n_group_classes`)" =
      identical(as.numeric(arguments$n_classes), 1),
    "`random_membership` does not apply with `cluster_random = \"slope\"`" =
      !"random_membership" %in% supplied || isFALSE(arguments$random_membership),
    "`integration_points` does not apply with `cluster_random = \"slope\"`: its likelihood is closed form" =
      !"integration_points" %in% supplied || is.null(arguments$integration_points),
    "`n_group_classes` must be a single positive whole number" =
      .mixture_is_count(arguments$n_group_classes),
    "`vcov_type` must be \"observed\", \"robust\" or \"none\" with `cluster_random = \"slope\"`" =
      !"vcov_type" %in% supplied ||
      (is.character(arguments$vcov_type) && length(arguments$vcov_type) == 1L &&
         arguments$vcov_type %in% c("observed", "robust", "none")))
  n_group <- as.integer(arguments$n_group_classes)
  .latents_require(
    "`group_membership` holds the covariates of the cluster classes: it needs `n_group_classes` above 1 with `cluster_random`" =
      !"group_membership" %in% supplied || n_group > 1L)
  robust <- "vcov_type" %in% supplied && identical(arguments$vcov_type, "robust")
  setup <- .gcr_setup(arguments, setdiff(supplied, c("random_membership", "integration_points")),
                      c("n_group_classes", "group_membership", "slope_on_intercept"),
                      errors = c("observed", "robust", "none"))
  spec <- setup$spec
  baseline <- setup$baseline
  cluster_index <- setup$cluster_index
  n_clusters <- length(setup$cluster_levels)
  .latents_require(
    "`n_group_classes` must leave at least 3 clusters a cluster class" =
      n_clusters >= 3L * n_group)
  rows <- arguments$data[spec$kept_rows, , drop = FALSE]
  group_design <- if (n_group > 1L) {
    .gcc_group_design(arguments$group_membership, rows, cluster_index[spec$group_index])
  } else {
    matrix(1, n_clusters, 1L, dimnames = list(NULL, "(Intercept)"))
  }
  full <- .gcs_model(setup, n_group, group_design, regress)
  max_iter <- as.integer(arguments$max_iter %||% 1000L)
  tol <- arguments$tol %||% 1e-8
  climb <- function(model, start) {
    negative <- function(par) {
      value <- .gcs_value(model, par)
      if (is.finite(value)) -value else 1e300
    }
    found <- stats::optim(start, negative, function(par) .gcr_gradient(negative, par),
                          method = "BFGS", control = list(maxit = max_iter, reltol = 1e-9))
    list(par = stats::setNames(found$par, names(start)), value = -found$value)
  }
  # One cluster class first, from the single-level estimates.
  model <- .gcs_single(full)
  starts <- lapply(c(0.1, 0.3), function(fraction) .gcs_single_start(model, baseline, fraction))
  values <- vapply(starts, function(start) .gcs_value(model, start), numeric(1))
  .latents_require(
    "The likelihood of the two-level growth model cannot be computed at its starting values" =
      any(is.finite(values)))
  found <- climb(model, starts[[which.max(values)]])
  if (n_group > 1L) {
    # Then the cluster classes: the clusters cut along directions of their
    # posterior mean effects under one class. The intercept, the slope and
    # their sum at two distances between the classes, then random directions
    # up to `n_starts` starts.
    single <- model
    effects <- .gcs_evaluate(single, found$par, detail = TRUE)$effect_mean
    n_starts <- as.integer(arguments$n_starts %||% 10L)
    fixed <- list(c(1, 0), c(0, 1), c(1, 1) / sqrt(2))
    drawn <- .mixture_with_seed(arguments$seed, lapply(seq_len(max(n_starts - 6L, 0L)),
                                                       function(i) stats::rnorm(2L)))
    plans <- c(lapply(fixed, function(d) list(direction = d, stretch = 1)),
               lapply(fixed, function(d) list(direction = d, stretch = 2)),
               lapply(drawn, function(d) list(direction = d, stretch = 1.5)))
    plans <- plans[seq_len(min(length(plans), max(n_starts, 1L)))]
    model <- full
    runs <- lapply(plans, function(plan) {
      start <- .gcs_group_start(model, single, found$par, effects, plan$direction,
                                plan$stretch)
      if (!is.finite(.gcs_value(model, start))) return(NULL)
      climb(model, start)
    })
    runs <- Filter(Negate(is.null), runs)
    .latents_require(
      "The likelihood with classes of clusters cannot be computed at its starting values" =
        length(runs) > 0L)
    found <- runs[[which.max(vapply(runs, `[[`, numeric(1), "value"))]]
  }
  best <- .gcr_maximize(function(par) .gcs_value(model, par),
                        .gcs_canonical(model, found$par), max_iter, tol)
  par <- best$par
  expectation <- .gcs_evaluate(model, par, detail = TRUE)
  parts <- .gcs_parts(model, par)
  estimates <- .gcs_natural(model, par)
  estimates$se <- NA_real_
  boundary <- any(diag(parts$cluster) < 1e-6 * model$spread)
  if (setup$with_errors && !boundary) {
    covariance <- tryCatch(chol2inv(chol(best$hessian)), error = function(e) NULL)
    if (is.null(covariance)) {
      warning(warningCondition(paste(
        "The information matrix of the two-level growth model is not positive",
        "definite: no standard errors are reported."),
        class = "latents_singular_information", call = NULL))
    } else {
      if (robust) {
        # The sandwich with the clusters as the independent units.
        scores <- .gcr_jacobian(function(point) {
          .gcs_evaluate(model, point)$cluster_log_likelihood
        }, par)
        covariance <- covariance %*% crossprod(scores) %*% covariance
      }
      jacobian <- .gcr_jacobian(function(point) .gcs_natural(model, point)$estimate, par)
      estimates$se <- sqrt(pmax(rowSums((jacobian %*% covariance) * jacobian), 0))
    }
  }
  if (boundary) {
    warning(warningCondition(paste(
      "A variance of the cluster effects is on its boundary (zero): no standard",
      "errors are reported."),
      class = "latents_random_boundary", call = NULL))
  }
  converged <- isTRUE(best$stopped) && (boundary || best$decrement < 1e-6)
  if (!converged) {
    warning(warningCondition(sprintf(
      "The two-level growth model did not converge (Newton decrement %.3g after %d iterations).",
      best$decrement, best$iterations),
      class = "latents_no_converge", call = NULL))
  }
  n_parameters <- model$n_parameters
  log_likelihood <- expectation$log_likelihood
  structure(list(
    call = call, formula = arguments$formula, id = setup$id, cluster = setup$cluster,
    n_classes = 1L, spec = spec, params = parts,
    cluster_sd = sqrt(parts$cluster[1L, 1L]), cluster_variance = parts$cluster[1L, 1L],
    cluster_covariance = parts$cluster,
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    n_persons = spec$n_groups, n_clusters = n_clusters, n_rows = spec$n,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(spec$n_groups) * n_parameters,
    converged = converged, iterations = best$iterations, boundary = boundary,
    quadrature = list(points = NA_integer_, error = 0),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters),
    estimates = estimates, coordinates = par,
    vcov_type = if (!setup$with_errors) "none" else if (robust) "robust" else "observed",
    posterior = matrix(1, spec$n_groups, 1L),
    person_values = spec$group_levels,
    person_cluster = setup$cluster_levels[cluster_index],
    cluster_values = setup$cluster_levels,
    cluster_effects = expectation$effect_mean[, 1L],
    cluster_effect_sd = expectation$effect_sd[, 1L],
    cluster_slope_effects = expectation$effect_mean[, 2L],
    cluster_slope_effect_sd = expectation$effect_sd[, 2L],
    cluster_index = cluster_index, cluster_random = "slope",
    slope_on_intercept = regress, slope_regression = parts$regression,
    n_group_classes = n_group, cluster_class_shifts = parts$shifts[, 1L],
    cluster_class_slope_shifts = parts$shifts[, 2L],
    cluster_class_posterior = if (n_group > 1L) expectation$group_posterior),
    class = "latents_growth_cluster_random")
}
