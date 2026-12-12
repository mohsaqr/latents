# Entry points of the cluster random-effect mixtures (R/multilevel-random.R):
# multilpa() and multilca() with `random_membership = TRUE`, and
# mixture_regression() with rows classified within clusters and `random` or
# `random_membership`.
#
# Each fit starts from the model without random effects, fitted by the
# entry point's own engine with the caller's starts: that model is the
# random-effect model at a variance of zero, so its maximum is a point of
# the larger model, and its log likelihood is kept beside the fit's.

#' Quadrature points of a cluster random-effect mixture
#' @param integration_points `NULL` or the caller's value.
#' @param n_random Number of random effects.
#' @return The points per random effect: 15 for one effect and 11 for two
#'   unless given.
#' @noRd
.mlr_points <- function(integration_points, n_random) {
  .latents_require(
    "`integration_points` must be NULL or a single whole number from 3 to 100" =
      is.null(integration_points) ||
      (is.numeric(integration_points) && length(integration_points) == 1L &&
         is.finite(integration_points) && integration_points == round(integration_points) &&
         integration_points >= 3 && integration_points <= 100))
  as.integer(integration_points %||% c(15L, 11L)[n_random])
}

#' Refuse the options a cluster random-effect mixture does not take
#' @param supplied Names of the arguments the caller gave.
#' @param accepted Names the model takes.
#' @param what The model, for the message.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.mlr_check_supplied <- function(supplied, accepted, what) {
  refused <- setdiff(supplied, accepted)
  if (length(refused) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(
    "%s takes %s. Not applicable: %s.", what,
    paste(sprintf("`%s`", accepted), collapse = ", "),
    paste(sprintf("`%s`", refused), collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Cluster-level covariates as a units-by-terms matrix
#' @param data The data frame, rows as the units.
#' @param columns Column names.
#' @param cluster Each unit's cluster index.
#' @param argument The argument, for the messages.
#' @return A numeric matrix, constant within clusters.
#' @noRd
.mlr_cluster_covariates <- function(data, columns, cluster, argument) {
  if (length(columns) == 0L) return(NULL)
  missing_columns <- setdiff(columns, names(data))
  .latents_require(
    "the covariates of the random effect must be columns of `data`" =
      length(missing_columns) == 0L, .class = "latents_bad_data")
  values <- vapply(columns, function(column) {
    if (!is.numeric(data[[column]]) || anyNA(data[[column]])) {
      stop(errorCondition(sprintf(
        "`%s` column `%s` must be numeric without missing values.", argument, column),
        class = "latents_bad_data", call = NULL))
    }
    as.numeric(data[[column]])
  }, numeric(nrow(data)))
  values <- matrix(values, nrow = nrow(data), dimnames = list(NULL, columns))
  varies <- vapply(columns, function(column) {
    any(tapply(values[, column], cluster, function(v) max(v) - min(v)) > 0)
  }, logical(1))
  if (any(varies)) {
    stop(errorCondition(sprintf(paste(
      "`%s` holds covariates of the clusters' random effect, constant within",
      "a cluster; %s varies within clusters."), argument,
      paste(sprintf("`%s`", columns[varies]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  values
}

#' Run the search of a cluster random-effect mixture and finish the fit
#' @param spec The specification.
#' @param base Packed vector of the model without random effects.
#' @param spread Starting standard deviations of the random effects.
#' @param settings A list with `n_starts`, `max_iter`, `tol` and `seed`.
#' @param baseline A list with the `log_likelihood` and `n_parameters` of the
#'   model without random effects and `theta`, its estimates in this model's
#'   coordinates (the random effects' standard deviations zero).
#' @param fields Further fields of the fit.
#' @return A `latents_multilevel_random` fit.
#' @noRd
.mlr_finish <- function(spec, base, spread, settings, baseline, fields) {
  found <- .mixture_with_seed(settings$seed, {
    starts <- .mlr_starts(spec, base, spread, settings$n_starts)
    .mlr_search(spec, starts, settings$tol, settings$max_iter)
  })
  fit <- .mlr_assemble(spec, found, 1e-3 * abs(spread))
  if (!fit$converged) {
    warning(warningCondition(sprintf(paste(
      "The fit did not converge: a Newton step would still gain %.3g in log",
      "likelihood%s. Raise `max_iter` or `n_starts`."), fit$gain,
      if (fit$modes_unconverged > 0L) sprintf(
        ", and the integrand's mode was not found in %d clusters",
        fit$modes_unconverged) else ""),
      class = "latents_no_converge", call = NULL))
  }
  fit$information <- if (fit$converged) .mlr_information(fit)
  n <- fields$n_informative
  q <- fit$n_parameters
  deviance <- -2 * fit$log_likelihood
  posterior <- fit$class_posterior[fields$informative, , drop = FALSE]
  entropy_sum <- -sum(ifelse(posterior > 0, posterior * log(posterior), 0))
  fit <- c(fit, fields, list(
    settings = settings, baseline = baseline,
    aic = deviance + 2 * q, bic = deviance + q * log(spec$n_clusters),
    bic_individual = deviance + q * log(n), sabic = deviance + q * log((n + 2) / 24),
    entropy_sum = entropy_sum,
    relative_entropy = if (spec$n_classes > 1L) {
      1 - entropy_sum / (n * log(spec$n_classes))
    } else NA_real_,
    classes = max.col(fit$class_posterior, ties.method = "first")))
  class(fit) <- "latents_multilevel_random"
  fit
}

#' Fit a latent class or profile model with a random effect on the class logits
#'
#' [multilpa()] and [multilca()] under `random_membership = TRUE`.
#' @inheritParams multilpa
#' @param call The caller's call.
#' @return A `latents_multilevel_random` fit of kind `"profiles"`.
#' @noRd
.mlr_profiles_fit <- function(data, vars, id, n_profiles, n_group_classes,
                              profile_covariates, group_covariates, variance_model,
                              n_starts, max_iter, tol, min_variance, seed, missing,
                              categorical, integration_points, call) {
  .latents_require(
    "`random_membership = TRUE` needs `id`, the column of the clusters" =
      is.character(id) && length(id) == 1L && !is.na(id),
    "`random_membership = TRUE` needs at least two profiles" =
      is.numeric(n_profiles) && length(n_profiles) == 1L && is.finite(n_profiles) &&
      n_profiles >= 2,
    "`group_covariates` are covariates of the clusters' random effect here and need `n_group_classes = 1`" =
      length(group_covariates) == 0L || n_group_classes == 1L)
  points <- .mlr_points(integration_points, 1L)
  # The model without the random effect, by the profile engine's own search.
  baseline <- multilpa(
    data = data, vars = vars, id = id, n_profiles = n_profiles,
    n_group_classes = n_group_classes, profile_covariates = profile_covariates,
    variance_model = variance_model, n_starts = n_starts, max_iter = max_iter, tol = tol,
    min_variance = min_variance, seed = seed, missing = missing,
    categorical = categorical)
  n_classes <- baseline$n_profiles
  n_groups <- baseline$n_group_classes
  cluster <- baseline$group_index
  classes <- seq_len(n_classes)
  blocks <- list()
  pieces <- list()
  if (length(baseline$categorical)) {
    blocks$categorical <- .mlr_block_categorical(
      baseline$categorical_data, baseline$categorical_levels, n_classes)
    pieces$categorical <- unlist(lapply(baseline$categorical, function(item) {
      probability <- baseline$response_probabilities[[item]]
      logit <- log(probability[, -1L, drop = FALSE]) - log(probability[, 1L])
      as.vector(pmin(pmax(logit, -25), 25))
    }))
  }
  if (length(baseline$continuous)) {
    values <- baseline$indicator_data[, baseline$continuous, drop = FALSE]
    blocks$gaussian <- .mlr_block_gaussian(values, n_classes, baseline$variance_model,
                                           baseline$min_variance)
    spread <- log(baseline$variances) / 2
    pieces$gaussian <- c(as.vector(baseline$means),
                         if (identical(baseline$variance_model, "varying")) {
                           as.vector(spread)
                         } else spread[1L, ])
  }
  covariates <- if (length(profile_covariates)) {
    baseline$profile_design[[1L]][, -seq_len(n_groups), drop = FALSE]
  }
  if (!is.null(covariates)) dimnames(covariates) <- list(NULL, profile_covariates)
  spec <- .mlr_spec(
    unname(blocks), cluster, n_classes, n_groups, covariates = covariates,
    factor_covariates = .mlr_cluster_covariates(data, group_covariates, cluster,
                                                "group_covariates"),
    random_membership = TRUE, integration_points = points, reference = n_classes)
  # The baseline's membership model in this model's coordinates: logits
  # against the last profile, group classes against the first.
  free <- spec$free
  if (length(profile_covariates)) {
    coefficients <- baseline$profile_coefficients
    intercepts <- coefficients[seq_len(n_groups), , drop = FALSE]
    slopes <- coefficients[-seq_len(n_groups), , drop = FALSE]
    group_logit <- c(drop(baseline$group_coefficients), 0)
  } else {
    probability <- matrix(baseline$profile_probabilities, n_groups)
    intercepts <- log(probability[, free, drop = FALSE]) - log(probability[, n_classes])
    slopes <- NULL
    group_logit <- log(baseline$group_probabilities)
  }
  base <- rep(0, length(spec$names))
  base[spec$index$group] <- (group_logit - group_logit[1L])[-1L]
  base[spec$index$intercepts] <- pmin(pmax(as.vector(intercepts), -25), 25)
  base[spec$index$slopes] <- as.vector(slopes)
  base[unlist(spec$index$blocks)] <- unlist(pieces[names(blocks)])
  .mlr_finish(
    spec, base, spread = rep(1, n_classes - 1L),
    settings = list(n_starts = as.integer(n_starts), max_iter = as.integer(max_iter),
                    tol = tol, seed = seed, integration_points = points),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters,
                    theta = stats::setNames(base, spec$names)),
    fields = list(
      kind = "profiles", class_noun = "profile", call = call, id = id,
      vars = vars, categorical = baseline$categorical, continuous = baseline$continuous,
      categorical_levels = baseline$categorical_levels,
      cluster_values = baseline$group_values, n_observations = baseline$n_observations,
      informative = baseline$informative, n_informative = baseline$n_informative,
      n_clusters = spec$n_clusters, n_classes = n_classes, n_group_classes = n_groups,
      profile_covariates = profile_covariates, group_covariates = group_covariates,
      variance_model = baseline$variance_model, missing = baseline$missing))
}

#' The arguments of multilpa() a random membership effect takes
#' @noRd
.mlr_profile_arguments <- function() {
  c("data", "vars", "id", "n_profiles", "n_group_classes", "profile_covariates",
    "group_covariates", "variance_model", "n_starts", "max_iter", "tol", "min_variance",
    "seed", "missing", "categorical", "random_membership", "integration_points")
}

#' Whether a regression call asks for a cluster random-effect mixture
#'
#' Rows classified within the units of `id` (`class_level = "observation"`)
#' with a random intercept of the units (`random`) or a random effect on the
#' class logits (`random_membership`).
#' @param random The caller's `random`, as a formula or `NULL`.
#' @param class_level The matched `class_level`.
#' @param random_membership The caller's value.
#' @param cluster The caller's `cluster`.
#' @return `TRUE` or `FALSE`; raises `latents_bad_argument` for a
#'   `random_membership` that is not `TRUE` or `FALSE`.
#' @noRd
.mlr_regression_requested <- function(random, class_level, random_membership, cluster) {
  .latents_require("`random_membership` must be TRUE or FALSE" =
                     isTRUE(random_membership) || isFALSE(random_membership))
  if (random_membership) return(TRUE)
  !is.null(random) && identical(class_level, "observation") && is.null(cluster)
}

#' Fit a two-level regression mixture with cluster random effects
#'
#' [mixture_regression()] with `id`, `class_level = "observation"` and
#' `random = "intercept"` and/or `random_membership = TRUE`.
#' @inheritParams mixture_regression
#' @param random One-sided formula or `NULL`.
#' @param random_membership Whether the class logits have a random effect.
#' @param supplied Names of the arguments the caller gave.
#' @param call The caller's call.
#' @return A `latents_multilevel_random` fit of kind `"regression"`.
#' @noRd
.mlr_regression_fit <- function(formula, data, n_classes, family, id, class_level,
                                n_group_classes, common, membership, group_membership,
                                variance, n_starts, max_iter, tol, min_variance, seed,
                                missing, random, random_membership, integration_points,
                                supplied, call) {
  .mlr_check_supplied(
    supplied,
    c("formula", "data", "n_classes", "family", "id", "class_level", "n_group_classes",
      "common", "membership", "group_membership", "variance", "n_starts", "max_iter",
      "tol", "min_variance", "seed", "missing", "random", "random_membership",
      "integration_points"),
    "A regression mixture with random effects of the units of `id`")
  random_intercept <- !is.null(random)
  group_terms <- attr(stats::terms(group_membership), "term.labels")
  .latents_require(
    "Random effects of the units need `id`, the column of the units (clusters)" =
      !is.null(id),
    "Random effects of the units need `class_level = \"observation\"`: rows classified within the units. For classes of the units themselves, `random` with `class_level = \"group\"` is the growth mixture" =
      identical(class_level, "observation"),
    "Random effects of the units are fitted for `family = \"gaussian\"`" =
      identical(family, "gaussian"),
    "`random` must be \"intercept\" (`~ 1`): the units' random intercept" =
      !random_intercept || (length(attr(stats::terms(random), "term.labels")) == 0L &&
                              attr(stats::terms(random), "intercept") == 1L),
    "`random_membership = TRUE` needs at least two classes" =
      !random_membership || n_classes >= 2L,
    "`variance` must be \"varying\" or \"equal\" with random effects of the units" =
      variance %in% c("varying", "equal"),
    "`group_membership` holds covariates of the units' random membership effect here: it needs `random_membership = TRUE` and `n_group_classes = 1`" =
      length(group_terms) == 0L || (random_membership && n_group_classes == 1L))
  n_random <- as.integer(random_intercept) + as.integer(random_membership)
  points <- .mlr_points(integration_points, n_random)
  # The model without random effects, by the regression engine's own search.
  baseline <- mixture_regression(
    formula = formula, data = data, n_classes = n_classes, family = family, id = id,
    class_level = class_level, n_group_classes = n_group_classes, common = common,
    membership = membership, variance = variance, n_starts = n_starts,
    max_iter = max_iter, tol = tol, min_variance = min_variance, seed = seed,
    missing = missing, vcov_type = "none")
  base_spec <- baseline$spec
  params <- baseline$params
  cluster <- base_spec$group_index
  n_units <- base_spec$n
  block <- .mlr_block_regression(base_spec$y, base_spec$x, base_spec$z, base_spec$offset,
                                 n_classes, variance, base_spec$min_variance)
  # The membership design carries its intercept column except in the
  # two-level engine, where the group classes' indicators replace it.
  two_level <- !is.null(params$class_logits)
  covariates <- if (two_level) base_spec$w else base_spec$w[, -1L, drop = FALSE]
  kept <- data[base_spec$kept_rows, , drop = FALSE]
  spec <- .mlr_spec(
    list(block), cluster, n_classes, n_group_classes,
    covariates = if (ncol(covariates)) covariates,
    factor_covariates = .mlr_cluster_covariates(kept, group_terms, cluster,
                                                "group_membership"),
    random_membership = random_membership, random_intercept = random_intercept,
    integration_points = points, reference = 1L)
  # The baseline's coefficients in this model's coordinates.
  logits <- params$class_logits %||% params$gamma
  n_intercepts <- if (two_level) n_group_classes else 1L
  base <- rep(0, length(spec$names))
  if (n_group_classes > 1L) base[spec$index$group] <- drop(params$delta)[-1L]
  base[spec$index$intercepts] <-
    as.vector(logits[seq_len(n_intercepts), spec$free, drop = FALSE])
  base[spec$index$slopes] <- as.vector(logits[-seq_len(n_intercepts), spec$free, drop = FALSE])
  sigma <- log(params$sigma2) / 2
  base[spec$index$blocks[[1L]]] <- c(
    as.vector(params$beta), params$common,
    if (identical(variance, "varying")) sigma else sigma[[1L]])
  # The residuals' spread between the units starts the random intercept.
  residual <- rowSums(block$residual(base[spec$index$blocks[[1L]]], NULL) *
                        baseline$expectation$tau)
  between <- stats::sd(tapply(residual, cluster, mean))
  spread <- c(if (random_membership) rep(1, n_classes - 1L),
              if (random_intercept) max(between, 0.1 * exp(min(sigma)), na.rm = TRUE))
  .mlr_finish(
    spec, base, spread,
    settings = list(n_starts = as.integer(n_starts), max_iter = as.integer(max_iter),
                    tol = tol, seed = seed, integration_points = points),
    baseline = list(log_likelihood = baseline$log_likelihood,
                    n_parameters = baseline$n_parameters,
                    theta = stats::setNames(base, spec$names)),
    fields = list(
      kind = "regression", class_noun = "class", call = call, id = id,
      formula = formula, response = base_spec$response_name,
      cluster_values = base_spec$group_levels, n_observations = n_units,
      informative = rep(TRUE, n_units), n_informative = n_units,
      kept_rows = base_spec$kept_rows,
      n_clusters = spec$n_clusters, n_classes = n_classes,
      n_group_classes = n_group_classes, variance = variance,
      random_intercept = random_intercept)) |>
    .latents_keep_data(data)
}
