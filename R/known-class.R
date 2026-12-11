# Known classes: an observed grouping variable as a class variable.
#
# Mplus's KNOWNCLASS (User's Guide examples 7.21, 8.8, 8.13). A known-class
# model has two class variables: the observed class `cg` (gender, country,
# cohort) and the latent class `c`. Its likelihood is
#
#   L = prod_i P(cg_i) sum_k P(c = k | cg_i) f(y_i | c = k, cg_i),
#
# with P(cg) the observed proportions, P(c | cg) free in every known class,
# and the measurement f equal across the known classes or not. Mplus includes
# the first factor, the multinomial likelihood of the known class, in its log
# likelihood and its one parameter per known class but the last in the
# parameter count; so does this file, so the two programs' numbers compare.
#
# A known class is a group class whose membership is observed. Every unit is
# its own group, and a group-level log density of 0 for the observed class and
# -Inf for the others fixes its group class: the existing two-level E-step,
# M-step, scores and information then fit the measurement-invariant model
# (`invariance = "measurement"`) without a parallel estimator. The other
# levels reduce to models the package already fits: `"full"` is one mixture of
# all units and `"none"` is a separate mixture in every known class (their
# parameters do not overlap, so the joint maximum is the separate maxima),
# each plus the multinomial term. Only `"means"`, measurement means shared and
# everything else free in every known class, needs an estimator of its own
# (an ECM, below).
#
# The fit is a `multilpa_known_class`: the joint quantities, and one ordinary
# single-level fit per known class (`views`) evaluated at the joint estimates,
# from which the classification tables, predictions and plots are read.

#' The invariance levels, from the most restricted to the most general
#' @return A character vector.
#' @noRd
.latents_known_levels <- function() c("full", "measurement", "means", "none")

#' The arguments a known-class fit takes through `...`
#' @return A character vector of argument names.
#' @noRd
.latents_known_arguments <- function() {
  c("variance_model", "covariance_model", "model", "volume", "shape",
    "orientation", "n_starts", "max_iter", "tol", "min_variance", "seed",
    "missing", "categorical", "ordinal", "count", "count_model",
    "count_dispersion", "min_probability", "select_start", "acceleration",
    "drop_empty", "cores", "search", "n_screen", "screen_iter", "boundary")
}

#' Refuse `invariance` without `known_class`
#' @param given Whether the caller gave `invariance`.
#' @return `NULL`, invisibly.
#' @noRd
.latents_known_unused <- function(given) {
  if (isTRUE(given)) {
    stop(errorCondition(paste(
      "`invariance` says what is equal across known classes, so it needs",
      "`known_class`."), class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' Validate the known-class column and index its classes
#'
#' The classes are the values the column takes: the levels of a factor that
#' occur, in level order, otherwise the sorted distinct values.
#'
#' @param data The caller's data frame.
#' @param vars The indicator names.
#' @param known_class The caller's `known_class`.
#' @return A list with `variable`, `levels` (character), `index` (one class
#'   number per row), `values` (the column as given), `counts` and
#'   `proportions`.
#' @noRd
.latents_known_classes <- function(data, vars, known_class) {
  .latents_require(
    "`known_class` must be the name of one column of `data`" =
      is.character(known_class) && length(known_class) == 1L &&
      !is.na(known_class) && nzchar(known_class))
  if (!known_class %in% names(data)) {
    stop(errorCondition(sprintf("`known_class` names `%s`, which `data` does not have.%s",
                                known_class, .latents_did_you_mean(known_class, names(data))),
                        class = "latents_bad_data", call = NULL))
  }
  if (known_class %in% vars) {
    stop(errorCondition(sprintf(
      "`known_class` (`%s`) is also an indicator in `vars`; a column is one or the other.",
      known_class), class = "latents_bad_data", call = NULL))
  }
  value <- data[[known_class]]
  if (!is.null(dim(value)) ||
      !(is.factor(value) || is.character(value) || is.numeric(value) ||
          is.logical(value))) {
    stop(errorCondition(sprintf(
      "`known_class` column `%s` must be a factor, character, logical or numeric vector.",
      known_class), class = "latents_bad_data", call = NULL))
  }
  if (anyNA(value)) {
    stop(errorCondition(sprintf(paste(
      "`known_class` column `%s` has %d missing values. Every unit's known class",
      "must be observed; drop those rows, or fit them without `known_class`."),
      known_class, sum(is.na(value))), class = "latents_bad_data", call = NULL))
  }
  levels <- if (is.factor(value)) intersect(levels(value), as.character(value)) else
    as.character(sort(unique(value)))
  if (length(levels) < 2L) {
    stop(errorCondition(sprintf(paste(
      "`known_class` column `%s` takes one value; a known class needs at least",
      "two."), known_class), class = "latents_bad_data", call = NULL))
  }
  index <- match(as.character(value), levels)
  counts <- tabulate(index, length(levels))
  stopifnot("every row has a known class" = !anyNA(index),
            "every known class has a row" = all(counts > 0L))
  list(variable = known_class, levels = levels, index = index, values = value,
       counts = stats::setNames(counts, levels),
       proportions = stats::setNames(counts / length(index), levels))
}

#' Refuse a categorical indicator with a category some known class lacks
#' @param data The caller's data.
#' @param categorical The categorical indicators.
#' @param known The known classes.
#' @return `NULL`, invisibly, or `latents_bad_data`.
#' @noRd
.latents_known_categories <- function(data, categorical, known) {
  short <- vapply(categorical, function(item) {
    value <- as.character(data[[item]])
    every <- unique(value[!is.na(value)])
    any(vapply(split(value, known$index), function(part) {
      !all(every %in% part)
    }, logical(1)))
  }, logical(1))
  if (any(short)) {
    stop(errorCondition(sprintf(paste(
      "%s %s a category that some known class never observes. With shared",
      "response probabilities every known class must observe every category;",
      "merge rare categories, or use `invariance = \"none\"`."),
      paste(sprintf("`%s`", categorical[short]), collapse = ", "),
      if (sum(short) == 1L) "has" else "have"), class = "latents_bad_data", call = NULL))
  }
  invisible(NULL)
}

#' The log likelihood of the known classes themselves
#'
#' The multinomial log likelihood of the observed classes at their maximum,
#' `sum_h n_h log(n_h / n)`, which Mplus adds to a known-class model's log
#' likelihood.
#' @param counts Units per known class.
#' @return A single number.
#' @noRd
.latents_known_log_likelihood <- function(counts) {
  stopifnot("`counts` must be positive counts" = is.numeric(counts) && all(counts > 0))
  sum(counts * log(counts / sum(counts)))
}

#' The group-level log density that fixes each unit's group class
#' @param index One class number per unit.
#' @param n_classes Number of known classes.
#' @return A units-by-classes matrix of 0 (the observed class) and -Inf.
#' @noRd
.latents_known_mask <- function(index, n_classes = max(index)) {
  mask <- matrix(-Inf, length(index), n_classes)
  mask[cbind(seq_along(index), index)] <- 0
  mask
}

#' A known-class start from a one-class start
#'
#' Every known class starts from the same profile probabilities, the class
#' proportions are the observed ones, and the mask fixes each unit's class.
#' @param initial Starting values with one group class.
#' @param index One class number per unit.
#' @return The starting values with one group class per known class.
#' @noRd
.latents_known_start <- function(initial, index) {
  n_classes <- max(index)
  initial$profile_probabilities <- matrix(initial$profile_probabilities[1L, ],
                                          n_classes, ncol(initial$profile_probabilities),
                                          byrow = TRUE)
  initial$group_probabilities <- tabulate(index, n_classes) / length(index)
  initial$group_log_density <- .latents_known_mask(index, n_classes)
  initial
}

#' Fit a model with known classes
#'
#' @param data The caller's data frame.
#' @param vars The indicator names.
#' @param n_profiles The number of latent classes.
#' @param extra `list(...)` as `lpa()` or `lca()` received it.
#' @param known_class The known-class column.
#' @param invariance The caller's `invariance`.
#' @param verb `"lpa"` or `"lca"`.
#' @param call The caller's call.
#' @return A `multilpa_known_class` fit.
#' @noRd
.latents_known_class_fit <- function(data, vars, n_profiles, extra, known_class,
                                     invariance, verb, call) {
  invariance <- .latents_match_arg(invariance, .latents_known_levels(), "invariance")
  given <- names(extra) %||% rep("", length(extra))
  # The Bayes constants' refusal carries its own class (review E10).
  if (.latents_is_bayes(extra[["prior"]])) {
    .latents_check_bayes_conflicts(c("known classes" = TRUE))
  }
  refused <- setdiff(given, .latents_known_arguments())
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`known_class` is not combined with %s. A known-class fit takes %s."),
      paste(ifelse(nzchar(refused), sprintf("`%s`", refused), "an unnamed argument"),
            collapse = ", "),
      paste(sprintf("`%s`", .latents_known_arguments()), collapse = ", ")),
      class = "latents_bad_argument", call = NULL))
  }
  .latents_require("`vars` must be a character vector of column names" =
                     is.character(vars) && length(vars) >= 1L && !anyNA(vars))
  known <- .latents_known_classes(data, vars, known_class)
  arguments <- c(list(vars = vars, id = NULL, n_profiles = n_profiles), extra)
  if (identical(verb, "lca")) {
    arguments$categorical <- .latents_lca_categorical(vars, extra)
  }
  discrete_other <- c(extra[["ordinal"]], extra[["count"]])
  if (length(discrete_other) > 0L && !identical(invariance, "none")) {
    stop(errorCondition(paste(
      "Ordinal and count indicators are fitted with known classes only under",
      "`invariance = \"none\"`."), class = "latents_bad_argument", call = NULL))
  }
  # A known class's single-level view (the tables, predictions) codes the
  # categories it observes, so with shared response probabilities every known
  # class must observe every category.
  if (!identical(invariance, "none")) {
    .latents_known_categories(data, arguments$categorical, known)
  }
  continuous <- setdiff(vars, c(arguments$categorical, discrete_other))
  if (identical(invariance, "means") && length(continuous) == 0L) {
    stop(errorCondition(paste(
      "`invariance = \"means\"` holds the means of continuous indicators equal",
      "across the known classes, and this model has none. Use \"measurement\"",
      "or \"none\"."), class = "latents_bad_argument", call = NULL))
  }
  arguments$.call <- call
  fit <- switch(invariance,
    full = .latents_known_full(data, arguments, known),
    measurement = .latents_known_measurement(data, arguments, known),
    means = .latents_known_means(data, arguments, known),
    none = .latents_known_none(data, arguments, known))
  fit$call <- call
  fit$verb <- verb
  fit$invariance <- invariance
  fit
}

#' Run the profile engine on a data set, or evaluate it at given values
#'
#' @param data The rows to fit.
#' @param arguments The engine's arguments, without `data`.
#' @param index `NULL`, or one known class per row for the masked model.
#' @param values `NULL`, or parameters (in data units, one group class) at
#'   which the model is evaluated without iterating.
#' @return A `multilpa` fit.
#' @noRd
.latents_known_engine <- function(data, arguments, index = NULL, values = NULL) {
  arguments$data <- data
  arguments$.known_index <- index
  if (!is.null(values)) {
    arguments[c("max_iter", "n_starts", "search", "n_screen", "screen_iter",
                "cores")] <- list(0L, 1L, "kmeans", NULL, NULL, 1L)
  }
  plan <- .multilpa_quiet_single_level(do.call(.multilpa_setup, arguments, quote = TRUE))
  if (!is.null(values)) {
    centred <- values
    if (length(plan$centers) > 0L) {
      centred$means <- sweep(values$means, 2L, plan$centers, "-")
    }
    plan$initial[[1L]] <- list(values = centred)
  }
  .multilpa_run_plan(plan, plan$cores)
}

#' The parameters of one known class, in data units
#' @param fit A fitted profile model (with one group class, or the masked
#'   model with one group class per known class).
#' @param class The known class's group class in `fit`.
#' @return A parameter list with one group class.
#' @noRd
.latents_known_parameters <- function(fit, class = 1L) {
  blocks <- intersect(c("means", "variances", "covariances", "response_probabilities"),
                      names(fit))
  parameters <- lapply(fit[blocks], function(block) {
    if (is.list(block)) lapply(block, unname) else unname(block)
  })
  parameters$profile_probabilities <-
    matrix(unname(fit$profile_probabilities[class, ]), 1L)
  parameters$group_probabilities <- 1
  parameters
}

#' The single-level view of every known class at the joint estimates
#'
#' Conditions the joint fit has already raised (a variance at its bound, a
#' small class) would be raised again by each view; they are muffled here, by
#' class, and no other condition is.
#' @param data The caller's data.
#' @param arguments The engine's arguments.
#' @param known The known classes.
#' @param parameters One parameter list per known class, in data units.
#' @return A named list of `multilpa` fits.
#' @noRd
.latents_known_views <- function(data, arguments, known, parameters) {
  repeated <- c("latents_boundary", "latents_small_classes", "latents_thin_profiles",
                "latents_unidentified")
  views <- lapply(seq_along(known$levels), function(class) {
    rows <- known$index == class
    withCallingHandlers(
      .latents_known_engine(data[rows, , drop = FALSE], arguments,
                            values = parameters[[class]]),
      warning = function(condition) {
        if (inherits(condition, repeated)) invokeRestart("muffleWarning")
      })
  })
  stats::setNames(views, known$levels)
}

#' The fields every known-class fit carries
#' @param views The per-class views.
#' @param known The known classes.
#' @param log_likelihood The joint log likelihood, known-class term included.
#' @param n_parameters Its free parameters, the known-class proportions
#'   included.
#' @param parameters One parameter list per known class, in data units.
#' @param estimation The fit or fits the estimates come from.
#' @param starts,converged,iterations,n_best_replicated The search record.
#' @param arguments The engine's arguments.
#' @return A `multilpa_known_class` object.
#' @noRd
.latents_known_object <- function(views, known, log_likelihood, n_parameters,
                                  parameters, estimation, starts, converged,
                                  iterations, n_best_replicated, arguments) {
  first <- views[[1L]]
  # The views partition the units, so their likelihoods add to the joint one
  # less the known classes' own term; anything else is a defect.
  parts <- sum(vapply(views, `[[`, numeric(1), "log_likelihood"))
  stopifnot("the views reproduce the joint log likelihood" =
              abs(parts + .latents_known_log_likelihood(known$counts) - log_likelihood) <=
              1e-6 * (1 + abs(log_likelihood)))
  n_informative <- as.integer(sum(vapply(views, `[[`, numeric(1), "n_informative")))
  entropy <- sum(vapply(views, function(view) {
    sum(view$classification_entropy_rows[view$informative], na.rm = FALSE)
  }, numeric(1)))
  structure(list(
    vars = first$vars, continuous = first$continuous,
    categorical = first$categorical, ordinal = first$ordinal, count = first$count,
    n_profiles = first$n_profiles, known_class = known,
    parameters = stats::setNames(parameters, known$levels),
    views = views, estimation = estimation,
    log_likelihood = log_likelihood,
    known_log_likelihood = .latents_known_log_likelihood(known$counts),
    n_parameters = as.integer(n_parameters),
    n_observations = length(known$index), n_informative = n_informative,
    entropy_sum = entropy,
    covariance_structure = if (length(first$continuous) > 0L)
      first$covariance_structure else NA_character_,
    variance_model = first$variance_model, covariance_model = first$covariance_model,
    missing = first$missing, min_variance = first$min_variance,
    starts = starts, converged = converged, iterations = iterations,
    n_best_replicated = n_best_replicated,
    arguments = arguments[setdiff(names(arguments), c(".call", "data"))]),
    class = "multilpa_known_class")
}

#' `invariance = "full"`: one mixture of every unit
#' @inheritParams .latents_known_views
#' @return A `multilpa_known_class` fit.
#' @noRd
.latents_known_full <- function(data, arguments, known) {
  pooled <- .latents_known_engine(data, arguments)
  shared <- .latents_known_parameters(pooled)
  parameters <- rep(list(shared), length(known$levels))
  views <- .latents_known_views(data, arguments, known, parameters)
  .latents_known_object(
    views, known, pooled$log_likelihood + .latents_known_log_likelihood(known$counts),
    pooled$n_parameters + length(known$levels) - 1L, parameters,
    list(pooled), pooled$starts, pooled$converged, pooled$iterations,
    pooled$n_best_replicated, arguments)
}

#' `invariance = "measurement"`: class sizes per known class, one measurement
#' @inheritParams .latents_known_views
#' @return A `multilpa_known_class` fit.
#' @noRd
.latents_known_measurement <- function(data, arguments, known) {
  joint <- .latents_known_engine(data, arguments, index = known$index)
  parameters <- lapply(seq_along(known$levels), function(class) {
    .latents_known_parameters(joint, class)
  })
  views <- .latents_known_views(data, arguments, known, parameters)
  .latents_known_object(views, known, joint$log_likelihood, joint$n_parameters,
                        parameters, list(joint), joint$starts, joint$converged,
                        joint$iterations, joint$n_best_replicated, arguments)
}

#' `invariance = "means"`: shared means, everything else per known class
#'
#' An ECM algorithm (Meng & Rubin, 1993): after each E-step, the shared means
#' are maximized given every known class's variances, the precision-weighted
#' mean of the classes' posterior-weighted sums, and then each known class's
#' variances, response probabilities and class sizes given those means, by the
#' profile engine's own M-step with the means held. Both are exact conditional
#' maximizations of the same expected complete-data log likelihood, so the
#' likelihood never decreases. Missing values enter through their conditional
#' expectations, as in the engine. The starts are the engine's starts for the
#' measurement-invariant model and that model's solution, from which the
#' means model is never worse.
#'
#' Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via the
#' ECM algorithm: A general framework. Biometrika, 80, 267-278.
#' @inheritParams .latents_known_views
#' @return A `multilpa_known_class` fit.
#' @noRd
.latents_known_means <- function(data, arguments, known) {
  setup <- arguments
  setup$data <- data
  setup$.known_index <- known$index
  plan <- .multilpa_quiet_single_level(do.call(.multilpa_setup, setup, quote = TRUE))
  context <- plan$context
  if (.multilpa_is_ellipsoidal(context$structure)) {
    stop(errorCondition(sprintf(paste(
      "`invariance = \"means\"` is fitted for the diagonal covariance structures",
      "(EII, VII, EEI, VEI, EVI, VVI); this model is %s."), context$structure),
      class = "latents_bad_argument", call = NULL))
  }
  # The measurement-invariant model is a start, not the result: its own
  # warnings describe a model the caller did not ask for, and the means model
  # raises its own below.
  stepping_stone <- c("latents_unconverged", "latents_boundary", "latents_small_classes",
                      "latents_thin_profiles", "latents_failed_starts")
  invariant <- withCallingHandlers(.multilpa_run_plan(plan, plan$cores),
    warning = function(condition) {
      if (inherits(condition, stepping_stone)) invokeRestart("muffleWarning")
    })
  n_classes <- length(known$levels)
  rows <- split(seq_along(known$index), known$index)
  x <- context$x
  codes <- context$codes
  part_of <- function(class) {
    list(x = x[rows[[class]], , drop = FALSE],
         codes = if (is.null(codes)) NULL else codes[rows[[class]], , drop = FALSE])
  }
  parts <- lapply(seq_len(n_classes), part_of)
  known_log_likelihood <- .latents_known_log_likelihood(known$counts)
  to_state <- function(values) {
    list(means = unname(values$means), classes = lapply(seq_len(n_classes), function(class) {
      Filter(Negate(is.null), list(
        variances = unname(values$variances),
        response_probabilities = values$response_probabilities,
        profile_probabilities = values$profile_probabilities[class, , drop = FALSE],
        group_probabilities = 1))
    }))
  }
  evaluate <- function(state) {
    expectations <- lapply(seq_len(n_classes), function(class) {
      .multilpa_expectation(parts[[class]]$x, seq_len(nrow(parts[[class]]$x)),
                            c(list(means = state$means), state$classes[[class]]),
                            parts[[class]]$codes)
    })
    list(log_likelihood = sum(vapply(expectations, `[[`, numeric(1), "log_likelihood")) +
           known_log_likelihood, parts = expectations)
  }
  n_profiles <- nrow(invariant$means)
  n_indicators <- ncol(x)
  maximize <- function(state, expectation) {
    # Given the variances, the shared means are precision-weighted sums.
    sums <- lapply(seq_len(n_classes), function(class) {
      part <- expectation$parts[[class]]
      posteriors <- part$subject_posteriors
      precision <- 1 / state$classes[[class]]$variances
      numerator <- t(matrix(vapply(seq_len(n_profiles), function(profile) {
        values <- part$gaussian_moments[[profile]]$expected %||% parts[[class]]$x
        colSums(values * posteriors[, profile])
      }, numeric(n_indicators)), n_indicators, n_profiles)) * precision
      list(numerator = numerator, denominator = precision * colSums(posteriors))
    })
    means <- Reduce(`+`, lapply(sums, `[[`, "numerator")) /
      Reduce(`+`, lapply(sums, `[[`, "denominator"))
    classes <- lapply(seq_len(n_classes), function(class) {
      updated <- .multilpa_maximization(
        parts[[class]]$x, expectation$parts[[class]], context$variance_model,
        context$min_variance, context$covariance_model, parts[[class]]$codes,
        context$n_categories, context$min_probability, held = list(means = means),
        structure = context$structure,
        previous = c(list(means = state$means), state$classes[[class]]))
      updated[intersect(c("variances", "response_probabilities",
                          "profile_probabilities", "group_probabilities"), names(updated))]
    })
    list(means = means, classes = classes)
  }
  n_observed <- .latents_observed_values(x, codes)
  run <- function(start_index, initial) {
    fit <- .latents_em(to_state(initial), evaluate, maximize, context$max_iter,
                       context$tol, settings = .latents_em_settings(stop_scale = n_observed))
    list(state = fit$state, expectation = fit$expectation, converged = fit$converged,
         iterations = fit$iterations)
  }
  centers <- plan$centers
  invariant_values <- list(
    means = sweep(unname(invariant$means), 2L, centers, "-"),
    variances = unname(invariant$variances),
    response_probabilities = if (is.null(invariant$response_probabilities)) NULL else
      lapply(invariant$response_probabilities, unname),
    profile_probabilities = unname(invariant$profile_probabilities))
  n_starts <- context$n_starts
  initial <- c(plan$initial[seq_len(n_starts)], list(list(values = invariant_values)))
  # `boundary = "exclude"` prefers starts with no variance at its bound, as
  # the engine does.
  interior <- if (isTRUE(context$exclude_boundary)) function(attempt) {
    !any(vapply(attempt$state$classes, .multilpa_covariance_boundary, logical(1),
                min_variance = context$min_variance))
  }
  found <- .latents_run_starts(length(initial), run, context$select_start,
                               interior = interior, initial = initial,
                               tie = context$tol * max(1, n_observed))
  best <- found$attempts[[found$best_start]]
  parameters <- lapply(seq_len(n_classes), function(class) {
    c(list(means = sweep(best$state$means, 2L, centers, "+")), best$state$classes[[class]])
  })
  starts <- data.frame(
    start = seq_along(initial),
    kind = c(vapply(seq_len(n_starts), .latents_start_kind_label, character(1),
                    n_starts = n_starts), "invariant"),
    log_likelihood = found$scores,
    converged = found$converged,
    iterations = vapply(found$attempts, function(attempt) {
      if (is.null(attempt$error)) as.integer(attempt$iterations) else NA_integer_
    }, integer(1)),
    error = vapply(found$attempts, function(attempt) attempt$error %||% NA_character_,
                   character(1)))
  views <- .latents_known_views(data, arguments, known, parameters)
  per_class <- views[[1L]]$n_parameters
  n_parameters <- n_classes * per_class - (n_classes - 1L) * n_profiles * n_indicators +
    n_classes - 1L
  log_likelihood <- best$expectation$log_likelihood
  replicated <- sum(found$valid & abs(found$scores - log_likelihood) <=
                      .latents_replication_tolerance(n_observed))
  if (any(!found$valid)) {
    warning(warningCondition(sprintf(
      "%d of %d starts failed; see get_results(fit, \"starts\").",
      sum(!found$valid), length(initial)), class = "latents_failed_starts", call = NULL))
  }
  if (!isTRUE(best$converged) && context$max_iter > 0L) {
    warning(warningCondition(
      "The best start did not converge; increase max_iter and see get_results(fit, \"starts\").",
      class = "latents_unconverged", call = NULL))
  }
  if (any(vapply(parameters, .multilpa_covariance_boundary, logical(1),
                 min_variance = context$min_variance))) {
    warning(warningCondition(
      "A variance reached min_variance; this is a bound-active constrained fit.",
      class = "latents_boundary", call = NULL))
  }
  .latents_known_object(views, known, log_likelihood, n_parameters, parameters,
                        list(invariant), starts, isTRUE(best$converged),
                        best$iterations, replicated, arguments)
}

#' `invariance = "none"`: a separate mixture in every known class
#' @inheritParams .latents_known_views
#' @return A `multilpa_known_class` fit.
#' @noRd
.latents_known_none <- function(data, arguments, known) {
  separate <- lapply(seq_along(known$levels), function(class) {
    .latents_known_engine(data[known$index == class, , drop = FALSE], arguments)
  })
  names(separate) <- known$levels
  starts <- do.call(rbind, lapply(seq_along(separate), function(class) {
    cbind(data.frame(known_class = known$levels[[class]]), separate[[class]]$starts)
  }))
  .latents_known_object(
    separate, known,
    sum(vapply(separate, `[[`, numeric(1), "log_likelihood")) +
      .latents_known_log_likelihood(known$counts),
    sum(vapply(separate, `[[`, numeric(1), "n_parameters")) + length(known$levels) - 1L,
    lapply(separate, .latents_known_parameters), separate, starts,
    all(vapply(separate, function(fit) isTRUE(fit$converged), logical(1))),
    sum(vapply(separate, `[[`, numeric(1), "iterations")),
    min(vapply(separate, `[[`, numeric(1), "n_best_replicated")), arguments)
}
