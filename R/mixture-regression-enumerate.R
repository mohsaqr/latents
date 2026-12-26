# Class enumeration for mixture regressions.

#' Enumerate mixture regression models
#'
#' @description
#' `enumerate_regressions()` fits mixture regression models across requested
#' numbers of latent classes and collects their comparison summaries.
#' Researchers use it to judge whether adding classes improves how the model
#' represents variation in outcome-predictor relationships.
#'
#' The outcome specification, predictors, and shared model settings stay fixed
#' across candidates, and supported two-level models can also vary group
#' classes. Fitted models stay stored in the returned object for later
#' inspection.
#'
#' @details
#' ## Comparing candidates and exclusions
#'
#' `best_bic` marks the smallest reported BIC among fitted rows without
#' filtering out unconverged fits. Read it alongside convergence, likelihood
#' replication, class sizes, and substantive regression meaning.
#'
#' `n_classes`, `n_group_classes`, and `vcov_type` cannot be passed in `...`.
#' Joint survival models, models with `known_class`, `replicate_weights` or
#' `random_membership`, and models with `random` whose classes are given per
#' row must be fitted directly.
#'
#' `cv` is not accepted with `weights`, `strata` or `fpc`, with several
#' outcomes, or with a transformed outcome.
#'
#' ## Bootstrap likelihood-ratio test
#'
#' When `bootstrap > 0`, the test compares `k - 1` against `k` classes at a
#' fixed `n_group_classes` by simulating outcomes from the smaller model and
#' refitting both models. The p-value is `(1 + b) / (1 + V)`, where `b` counts
#' valid replicate statistics at least as large as the observed statistic and
#' `V` is the valid replicate count.
#'
#' A replicate is invalid if a refit fails, does not converge, produces a
#' degenerate random-effect covariance or inaccurate quadrature warning, or
#' yields a negative likelihood-ratio statistic beyond numerical tolerance.
#' Separated classes and zero random-effect variances for non-Gaussian outcomes
#' remain valid, because dropping them would remove large statistics and make
#' the p-value too small.
#'
#' The p-value is `NA` when the observed fits fail validation or fewer than
#' half of the requested replicates are valid. Because excluding invalid
#' replicates conditions the reference distribution on successful estimation
#' and may affect calibration, report the invalid share and inspect refit
#' diagnostics.
#'
#' The bootstrap test is not available with sampling weights, multiple
#' outcomes, or `family = "two_part"`, and the outcome must be a plain column
#' name.
#'
#' @param formula A model formula `outcome ~ predictors` (supporting factors,
#'   interactions, and `offset()`), or a list of formulas for multivariate
#'   outcomes.
#' @param data A data frame containing the outcome, predictors, and any
#'   grouping or covariate columns.
#' @param n_classes Positive whole numbers of regression classes to fit,
#'   defaulting to `1:4`.
#' @param n_group_classes Positive whole numbers of group classes for two-level
#'   models, crossed with `n_classes`. They need `id` in `...`. The default is
#'   `1L`, meaning no group classes.
#' @param bootstrap Number of parametric bootstrap replicates for the
#'   likelihood-ratio test of `k - 1` against `k` classes. Setting `0L` skips the
#'   test; positive values add `blrt_` columns and increase runtime.
#' @param bootstrap_starts Number of random starts used for each bootstrap
#'   refit, defaulting to `3L`.
#' @param seed Optional integer seed for starts, bootstrap draws, and
#'   cross-validation folds; when supplied, the caller's random-number state is
#'   restored on exit.
#' @param ... Additional named arguments passed to every model fit, as
#'   arguments of [mixture_regression()]. The most used are:
#'   * `family`: `"gaussian"` (default), `"binomial"`, `"poisson"`,
#'     `"negative_binomial"`, `"zero_inflated_poisson"`,
#'     `"zero_inflated_negative_binomial"`, `"ordinal"`, `"censored_normal"`,
#'     `"nominal"`, or another family of [mixture_regression()], with `link` for
#'     a binomial or ordinal outcome.
#'   * `id` and `class_level`: `"observation"` (default) gives a class per row,
#'     and `"group"` gives a class per unit of `id`.
#'   * `variance`: `"varying"` (default) or `"equal"`, and for a growth mixture
#'     also `"occasion"` or `"occasion_by_class"`.
#'   * `common`, `membership`, `random`, and the other model arguments.
#'   * `n_starts`, `max_iter`, `tol`, and `missing` (`"error"` or `"omit"`).
#' @param cv Number of cross-validation folds (at least `2`) or `NULL` to skip
#'   cross-validation. The units (those of `id`, or the rows without `id`) are
#'   split into folds from `seed`. Every model is refitted on all folds but one,
#'   and the held-out units are scored under those estimates. A number of folds
#'   equal to the number of units is leave-one-out.
#' @return
#' An enumeration object whose table (from `as.data.frame()`, `summary()`, or
#' `get_results(x, "fit")`) contains one row per model:
#'
#' * `n_classes`, `n_group_classes`, `log_likelihood`, and `n_parameters`.
#' * `aic`, `bic`, `bic_rows` (using row count as sample size), `sabic`, and
#'   `icl`, where lower is better.
#' * `entropy` (scaled from `0` to `1`, higher means clearer classification)
#'   and `smallest_share` (the proportion of the smallest class).
#' * `converged`, `n_best_replicated` (the starts that reached the best log
#'   likelihood), `note` (why a model could not be fitted, with `NA` in its
#'   other columns), and `best_bic`.
#' * With `bootstrap > 0`: `blrt_statistic`, `blrt_p_value`, `blrt_replicates`
#'   (the valid replicates), `blrt_n_invalid`, and `blrt_flagged` (an alias for
#'   `blrt_n_invalid`). The test of a row compares it with the row that has one
#'   class fewer. The columns are `NA` when either model is missing or failed.
#' * With `cv`: `cv_log_likelihood` (the held-out log likelihood, marginal over
#'   the classes and summed over folds, higher is better), `cv_mean` (per
#'   unit), `cv_se` (the standard deviation of the per-unit means of the folds
#'   over the square root of the number of folds), and `cv_folds_converged`.
#' * With `cv`: `cv_absolute_error`, the cross-validation error of Nielsen et
#'   al. (2014). It is the mean absolute difference between a held-out outcome
#'   and the class means weighted by the held-out unit's posterior class
#'   probabilities, all under the training estimates. It is `NA` for binomial,
#'   ordinal, or nominal outcomes.
#'
#' `get_results(x, "model", n_classes = , n_group_classes = )` returns one
#' fitted model, `get_results(x, "tree")` returns the class tree, and
#' `get_results(x, "all")` returns both tables. `print()` shows the main table
#' columns, and `plot()` draws `aic`, `bic`, `sabic`, and `icl` across classes.
#' [plot_enumeration()] has its other views, and `plot_views(x)` lists them.
#' @examples
#' classes <- enumerate_regressions(score ~ hours, data = study_hours,
#'                                  n_classes = 1:3, n_starts = 3, seed = 1)
#' classes
#' get_results(classes, "model", n_classes = 2)
#' \donttest{
#' # With the bootstrap likelihood-ratio test of one against two classes.
#' # `bootstrap` is small so the example runs quickly; use many more
#' # replicates for inference.
#' with_test <- enumerate_regressions(score ~ hours, data = study_hours,
#'                                    n_classes = 1:2, variance = "equal",
#'                                    n_starts = 3, seed = 1, bootstrap = 4)
#' as.data.frame(with_test)
#' }
#' @export
enumerate_regressions <- function(formula, data, n_classes = 1:4,
                             n_group_classes = 1L, bootstrap = 0L,
                             bootstrap_starts = 3L, seed = NULL, ...,
                             cv = NULL) {
  data_expression <- substitute(data)
  .latents_require(
    "`n_classes` must be positive whole numbers" =
      is.numeric(n_classes) && length(n_classes) >= 1L &&
      all(vapply(n_classes, .mixture_is_count, logical(1))),
    "`n_group_classes` must be positive whole numbers" =
      is.numeric(n_group_classes) && length(n_group_classes) >= 1L &&
      all(vapply(n_group_classes, .mixture_is_count, logical(1))),
    "`bootstrap` must be a single non-negative whole number" =
      is.numeric(bootstrap) && length(bootstrap) == 1L && is.finite(bootstrap) &&
      bootstrap >= 0 && bootstrap == floor(bootstrap) && bootstrap <= .Machine$integer.max,
    "`bootstrap_starts` must be a single non-negative whole number" =
      is.numeric(bootstrap_starts) && length(bootstrap_starts) == 1L &&
      is.finite(bootstrap_starts) && bootstrap_starts >= 0 &&
      bootstrap_starts == floor(bootstrap_starts) && bootstrap_starts <= .Machine$integer.max
  )
  .multilpa_check_seed(seed)
  cv <- .latents_cv_check(cv)
  if (!is.null(cv)) .latents_cv_refuse(...names(), "enumerate_regressions()")
  arguments <- list(...)
  # A misspelt argument would fail every cell with base R's "unused argument"
  # error, whose call held mixture_regression()'s body and the data by value
  # (API-1); name it back instead, as enumerate_classes() does.
  supplied <- names(arguments) %||% rep("", length(arguments))
  unknown <- !nzchar(supplied) | !supplied %in% names(formals(mixture_regression))
  if (any(unknown)) {
    .multilpa_reject_extra_arguments(arguments[unknown], "enumerate_regressions()",
      "Its `...` takes named arguments of mixture_regression(), such as `family`, `id` or `common`.")
  }
  if (is.list(formula) && !inherits(formula, "formula") && .jsurv_is_joint(formula)) {
    stop(errorCondition(paste(
      "enumerate_regressions() does not enumerate joint models of a trajectory and",
      "a time to an event (a `Surv()` outcome in a list of formulas): its table,",
      "tree and bootstrap test read the fit of one outcome. Fit each number of",
      "classes with mixture_regression() and compare their get_results(fit,",
      "\"fit\")."), class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(arguments$known_class)) {
    stop(errorCondition(paste(
      "enumerate_regressions() does not enumerate fits with `known_class`: fit",
      "each number of classes with mixture_regression(known_class = ) and",
      "compare them with compare_models()."),
      class = "latents_bad_argument", call = NULL))
  }
  # Rows classified within units with random effects (R/multilevel-random.R)
  # have their own fit object and criteria.
  if (!isFALSE(arguments$random_membership %||% FALSE) ||
      (!is.null(arguments$random) && is.null(arguments$cluster) &&
         identical(.latents_match_arg(
           arguments$class_level %||% "observation", c("observation", "group"),
           "class_level"), "observation"))) {
    stop(errorCondition(paste(
      "enumerate_regressions() does not enumerate mixtures with random effects",
      "of the units of `id` (`random` with rows classified within the units, or",
      "`random_membership`): fit each number of classes with",
      "mixture_regression() and compare their",
      "get_results(fit, \"information_criteria\")."),
      class = "latents_bad_argument", call = NULL))
  }
  if (bootstrap > 0 && !is.null(arguments$weights)) {
    .latents_refuse_weights(paste(
      "the bootstrap likelihood ratio test: it draws samples from the fitted",
      "model, not from the sampling design. Compare weighted fits on BIC"))
  }
  # The test refits draws of the smaller model, and simulate() has none here.
  without_draws <- if (.mvr_is_multivariate(formula)) "several outcomes" else
    if (identical(arguments$family, "two_part")) "`family = \"two_part\"`"
  if (bootstrap > 0 && !is.null(without_draws)) {
    stop(errorCondition(sprintf(paste(
      "The bootstrap likelihood-ratio test is not implemented for %s: it draws",
      "samples from the fitted model, and draws of this model are not available.",
      "Leave `bootstrap` at 0 and compare the models on BIC."), without_draws),
      class = "latents_bad_argument", call = NULL))
  }
  if (!is.null(arguments$replicate_weights) || !is.null(arguments$replicate_scale)) {
    stop(errorCondition(paste(
      "enumerate_regressions() does not take `replicate_weights`: they give the",
      "covariance of one model's estimates, and the candidates are compared on",
      "their likelihoods. Pass them to mixture_regression() for the model chosen."),
      class = "latents_bad_argument", call = NULL))
  }
  if (any(c("n_classes", "n_group_classes", "vcov_type") %in% names(arguments))) {
    stop(errorCondition(paste(
      "Pass the class counts as `n_classes` and `n_group_classes` of",
      "enumerate_regressions() itself; `vcov_type` is not used here."),
      class = "latents_bad_argument", call = NULL))
  }
  grid <- expand.grid(n_classes = sort(unique(as.integer(n_classes))),
                      n_group_classes = sort(unique(as.integer(n_group_classes))))
  .mixture_with_seed(seed, {
    fits <- lapply(seq_len(nrow(grid)), function(row) {
      fit <- .mixture_try_fit(formula, data, grid$n_classes[row],
                              grid$n_group_classes[row], arguments)
      # A failed cell keeps its condition; a fit, regression or growth mixture,
      # records a call that names the data rather than holding it by value.
      if (inherits(fit, "condition")) return(fit)
      fit$call <- .latents_candidate_call("mixture_regression", data_expression,
        c(list(formula = formula, n_classes = grid$n_classes[row],
               n_group_classes = grid$n_group_classes[row],
               vcov_type = "none"), arguments))
      fit
    })
    # A defect of the data (a column that does not exist) fails every cell for
    # one reason no class count changes: it is raised, not tabulated (API-2).
    .latents_refuse_shared_data_error(fits)
    table <- do.call(rbind, Map(function(fit, row) {
      .mixture_enumeration_row(fit, grid$n_classes[row],
                              grid$n_group_classes[row])
    }, fits, seq_len(nrow(grid))))
    # When every cell failed there is no lowest BIC, and no row is marked.
    lowest <- if (all(is.na(table$bic))) NA_real_ else min(table$bic, na.rm = TRUE)
    table$best_bic <- !is.na(table$bic) & table$bic == lowest
    if (bootstrap > 0) {
      tests <- do.call(rbind, lapply(seq_len(nrow(grid)), function(row) {
        .mixture_blrt(fits, grid, row, as.integer(bootstrap),
                     as.integer(bootstrap_starts), arguments)
      }))
      table <- cbind(table, tests)
    }
    if (!is.null(cv)) {
      table <- cbind(table, .mixture_cross_validate(fits, grid, formula, data,
                                                    arguments, cv, seed))
    }
    structure(list(table = table, fits = fits, grid = grid),
              class = "latents_regression_enumeration")
  })
}

#' Fit one grid cell, keeping a failure as a note rather than an abort
#'
#' Only the conditions a fit legitimately raises for an unsupportable count
#' are caught; anything else is a defect and propagates. `do.call()` records
#' the arguments by value, so a propagating error is raised again with its
#' call bounded: it never carries the data (condition-calls.R).
#' @noRd
.mixture_try_fit <- function(formula, data, n_classes, n_group_classes,
                            arguments) {
  call_arguments <- c(list(formula = formula, data = data,
                           n_classes = n_classes,
                           n_group_classes = n_group_classes,
                           vcov_type = "none"), arguments)
  tryCatch(do.call(mixture_regression, call_arguments),
           latents_no_valid_start = .latents_bounded_condition,
           latents_bad_data = .latents_bounded_condition,
           error = function(condition) stop(.latents_bounded_condition(condition)))
}

#' One enumeration row
#' @noRd
.mixture_enumeration_row <- function(fit, n_classes, n_group_classes) {
  if (inherits(fit, "condition")) {
    return(data.frame(n_classes = n_classes, n_group_classes = n_group_classes,
                      log_likelihood = NA_real_, n_parameters = NA_integer_,
                      aic = NA_real_, bic = NA_real_, bic_rows = NA_real_,
                      sabic = NA_real_, icl = NA_real_, entropy = NA_real_,
                      smallest_share = NA_real_, converged = NA,
                      n_best_replicated = NA_integer_,
                      note = conditionMessage(fit)))
  }
  # A growth mixture fit has its own fit table with the same core columns.
  stats_row <- as.data.frame(get_results(fit, "fit"))
  data.frame(n_classes = n_classes, n_group_classes = n_group_classes,
             stats_row[c("log_likelihood", "n_parameters", "aic", "bic",
                         "bic_rows", "sabic", "icl", "entropy",
                         "smallest_share", "converged",
                         "n_best_replicated")],
             note = NA_character_)
}

#' Bootstrap likelihood-ratio test of the row against one class fewer
#' @noRd
.mixture_blrt <- function(fits, grid, row, replicates, starts, arguments) {
  empty <- data.frame(blrt_statistic = NA_real_, blrt_p_value = NA_real_,
                      blrt_replicates = NA_integer_, blrt_n_invalid = NA_integer_,
                      blrt_flagged = NA_integer_)
  k <- grid$n_classes[row]
  h <- grid$n_group_classes[row]
  smaller <- which(grid$n_classes == k - 1L & grid$n_group_classes == h)
  if (length(smaller) == 0L) return(empty)
  null_fit <- fits[[smaller]]
  alternative_fit <- fits[[row]]
  if (inherits(null_fit, "condition") ||
      inherits(alternative_fit, "condition")) return(empty)
  observed <- 2 * (alternative_fit$log_likelihood - null_fit$log_likelihood)
  response <- null_fit$spec$response_name
  base_data <- null_fit$spec$model_data
  if (!identical(make.names(response), response) ||
      !response %in% names(base_data)) {
    stop(errorCondition(paste(
      "The bootstrap test needs the outcome to be a plain column name, since",
      "it replaces that column with simulated values."),
      class = "latents_bad_argument", call = NULL))
  }
  refit_arguments <- arguments
  refit_arguments$n_starts <- starts
  refit_arguments$seed <- NULL
  refit_arguments$missing <- NULL
  tolerance <- 100 * (arguments$tol %||% 1e-8) *
    (1 + abs(null_fit$log_likelihood))
  if (!isTRUE(null_fit$converged) || !isTRUE(alternative_fit$converged) ||
      !is.finite(observed) || observed < -tolerance) {
    warning(warningCondition(
      "The observed fits failed validation, so blrt_p_value is NA.",
      class = "latents_failed_replicates", call = NULL))
    return(empty)
  }
  observed <- max(0, observed)
  # Replicate refits routinely meet unconverged or degenerate starts. Those
  # warnings mark the replicate invalid and are counted in `blrt_n_invalid`,
  # not repeated hundreds of times on the console. A boundary estimate (a
  # negative-binomial dispersion at the Poisson limit, an ordinal threshold
  # gap at zero) or a growth start that could not be built is a valid
  # replicate: its warning is not repeated either, and does not invalidate it.
  # A count outcome stored as one two-column column (Y <- cbind(s, f)) is
  # drawn as successes and refilled as successes and failures of the same
  # trials, so the refits keep their trial counts (review 2026-12-11).
  observed_response <- base_data[[response]]
  # A separated class has reached the limit of its likelihood, so the statistic
  # is that of the data drawn. Leaving those replicates out removed the larger
  # statistics: at 5% the test rejected 10.3% of datasets where 48% of the
  # replicates separated, and 4.3% with them kept (simulation of 2026-12-16).
  # With integrated random effects a variance of zero is likewise an ordinary
  # maximum.
  integrated <- inherits(null_fit, "latents_growth_integrated")
  statistics <- vapply(seq_len(replicates), function(b) {
    simulated <- base_data
    draw <- if (inherits(null_fit, "latents_growth_mixture")) {
      .growth_draw(null_fit)
    } else if (integrated) {
      .gi_draw(null_fit)
    } else .mixture_draw(null_fit)
    if (is.matrix(observed_response)) {
      counts <- observed_response
      counts[] <- cbind(draw, null_fit$spec$trials - draw)
      draw <- counts
    }
    simulated[[response]] <- draw
    warned <- FALSE
    refit <- function(n) {
      tryCatch(withCallingHandlers(
        .mixture_try_fit(null_fit$spec$formula, simulated, n, h,
                        refit_arguments),
        latents_unconverged = function(w) {
          warned <<- TRUE
          invokeRestart("muffleWarning")
        },
        latents_degenerate_start = function(w) invokeRestart("muffleWarning"),
        latents_boundary = function(w) invokeRestart("muffleWarning"),
        latents_failed_starts = function(w) invokeRestart("muffleWarning"),
        latents_separation = function(w) invokeRestart("muffleWarning"),
        latents_random_boundary = function(w) {
          if (!integrated) warned <<- TRUE
          invokeRestart("muffleWarning")
        },
        latents_quadrature_inaccurate = function(w) {
          warned <<- TRUE
          invokeRestart("muffleWarning")
        }), error = identity)
    }
    null_refit <- refit(k - 1L)
    alternative_refit <- refit(k)
    invalid <- warned || inherits(null_refit, "condition") ||
      inherits(alternative_refit, "condition") ||
      !isTRUE(null_refit$converged) || !isTRUE(alternative_refit$converged)
    statistic <- if (invalid) NA_real_ else
      2 * (alternative_refit$log_likelihood - null_refit$log_likelihood)
    if (!is.finite(statistic) || statistic < -tolerance) return(NA_real_)
    max(0, statistic)
  }, numeric(1))
  # An invalid replicate is part of the null distribution's behaviour (a
  # spurious class stalling), so the p-value is taken over the
  # valid replicates, and withheld only when fewer than half are valid.
  valid <- is.finite(statistics)
  n_valid <- sum(valid)
  n_invalid <- replicates - n_valid
  enough <- 2L * n_valid >= replicates && n_valid > 0L
  p_value <- if (enough) (1 + sum(statistics[valid] >= observed)) / (1 + n_valid) else
    NA_real_
  if (n_invalid > 0L) {
    warning(warningCondition(sprintf(paste(
      "%d of %d bootstrap replicates were invalid (a refit failed or did",
      "not converge)%s"), n_invalid, replicates,
      if (enough) sprintf("; the p-value uses the %d valid replicates.", n_valid) else
        "; fewer than half are valid, so blrt_p_value is NA."),
      class = "latents_failed_replicates", call = NULL))
  }
  data.frame(blrt_statistic = observed, blrt_p_value = p_value,
             blrt_replicates = n_valid, blrt_n_invalid = n_invalid,
             blrt_flagged = n_invalid)
}

#' @noRd
#' @export
as.data.frame.latents_regression_enumeration <-function(x, row.names = NULL,
                                                     optional = FALSE, ...) {
  x$table
}

#' @noRd
#' @export
get_results.latents_regression_enumeration <-function(x, what = "fit",
                                                   n_classes = NULL,
                                                   n_group_classes = 1L, ...) {
  what <- .multilpa_match_table(what, c("fit", "model", "tree"))
  if (identical(what, "tree")) {
    # The tree counts its classes as `n_profiles`, as every grid's tree does.
    extra <- list(...)
    if (!missing(n_classes)) extra$n_profiles <- n_classes
    if (!missing(n_group_classes)) extra$n_group_classes <- n_group_classes
    return(.latents_tree_results(x, extra))
  }
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "A regression grid's \"model\" takes `n_classes` and `n_group_classes`;",
    "its \"fit\" table takes no argument."))
  if (identical(what, "fit")) return(x$table)
  if (identical(what, "all")) {
    # The grid's tables; "model" is one fitted model, not a table.
    return(list(fit = x$table, tree = .latents_tree_results(x, list())))
  }
  .latents_require("`n_classes` must name one fitted class count" =
                     .mixture_is_count(n_classes %||% NA_real_))
  row <- which(x$grid$n_classes == n_classes &
                 x$grid$n_group_classes == n_group_classes)
  if (length(row) != 1L || inherits(x$fits[[row]], "condition")) {
    stop(errorCondition(sprintf(paste(
      "No fitted model with %s classes and %s group classes in this",
      "enumeration."), n_classes, n_group_classes),
      class = "latents_bad_argument", call = NULL))
  }
  fit <- x$fits[[row]]
  fit$inference <- if (inherits(fit, "latents_growth_mixture")) {
    .growth_resolve_inference(fit)
  } else if (inherits(fit, "latents_growth_integrated")) {
    .gi_resolve_inference(fit)
  } else if (inherits(fit, "latents_multivariate_regression")) {
    .mvr_resolve_inference(fit)
  } else .mixture_resolve_inference(fit, NULL)
  fit
}

#' @noRd
#' @export
summary.latents_regression_enumeration <-function(object, ...) {
  stopifnot("`object` must be a `latents_regression_enumeration` grid" =
              inherits(object, "latents_regression_enumeration"))
  .latents_warn_unused_arguments(list(...), "summary()",
                                 "A regression grid's summary is its table.")
  .subset2(object, "table")
}

#' @noRd
#' @export
plot.latents_regression_enumeration <-function(x, what = c("aic", "bic", "sabic",
                                                            "icl"),
                                                combine = TRUE, labels = TRUE,
                                                mark_minimum = TRUE, main = NULL,
                                                subtitle = NULL, cutoff = 0.8,
                                                using = "bic", ...) {
  stopifnot("`x` must be a `latents_regression_enumeration` grid" =
              inherits(x, "latents_regression_enumeration"))
  plot_enumeration(x, what = what, combine = combine, labels = labels,
                   mark_minimum = mark_minimum, main = main,
                   subtitle = subtitle, cutoff = cutoff, using = using, ...)
}

#' @noRd
#' @export
print.latents_regression_enumeration <-function(x, digits = NULL, ...) {
  cat("Mixture regression class enumeration\n\n")
  shown <- x$table[intersect(c("n_classes", "n_group_classes",
                               "log_likelihood", "n_parameters", "bic",
                               "icl", "entropy", "smallest_share",
                               "converged", "blrt_p_value", "blrt_n_invalid",
                               "best_bic"),
                             names(x$table))]
  print(.latents_result(shown), digits = digits, row.names = FALSE)
  failed <- !is.na(x$table$note)
  if (any(failed)) {
    cat(sprintf(paste("\n%s could not be fitted; the `note` column of",
                      "as.data.frame(x) gives the reason.\n"),
                .latents_n(sum(failed), "model")))
  }
  cat("\nOne model: get_results(x, \"model\", n_classes = ).\n")
  invisible(x)
}
