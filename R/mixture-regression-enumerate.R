# Class enumeration for mixture regressions.

#' Fit mixture regression models with different numbers of classes, and compare
#' them
#'
#' @description
#' `enumerate_regressions()` fits mixture regression models with different
#' numbers of latent classes and compares them. The same outcome model is fitted
#' across the requested class counts, so that researchers can assess whether
#' additional classes provide a useful representation of variation in
#' outcome-predictor relationships. The outcome distribution, predictors, and
#' other supplied model settings remain common across candidates.
#'
#' For supported two-level models, the function can also vary the number of
#' group classes and fit each requested combination of class counts. The
#' resulting table brings together information criteria, classification
#' measures, class sizes, convergence, and likelihood replication. Individual
#' fitted models are retained for examination of their coefficients,
#' predictions, and class assignments.
#'
#' An optional parametric bootstrap likelihood-ratio test compares models with
#' consecutive numbers of regression classes while holding the number of
#' group classes fixed. This provides additional evidence about whether the
#' improvement in likelihood supports the more complex specification.
#'
#' @section Interpretation:
#' The `best_bic` column identifies the smallest reported BIC among the fitted
#' candidates; it does not exclude unconverged fits. Model assessment should
#' therefore consider convergence and likelihood replication alongside
#' information criteria, class sizes, and the meaning of the estimated
#' regression relationships. Bootstrap results also require attention to
#' unsuccessful refits, whose exclusion can affect the test.
#'
#' @details
#' The optional parametric bootstrap likelihood-ratio test compares `k - 1`
#' with `k` classes at a fixed number of group classes. Outcomes are simulated under the smaller model,
#' and both models are refitted to each simulated dataset. The p-value is
#' `(1 + b) / (1 + V)`, where `b` is the number of valid replicate statistics
#' at least as large as the observed statistic and `V` is the number of valid
#' replicates.
#'
#' A replicate is invalid if a refit fails, does not converge, produces a
#' degenerate random-effect covariance or inaccurate quadrature warning, or
#' yields a negative likelihood-ratio statistic beyond numerical tolerance. A
#' separated class does not make a replicate invalid, nor does a random-effect
#' variance of zero for a non-Gaussian outcome: the likelihood is at its limit
#' or maximum, and leaving such replicates out would remove large statistics
#' and make the p-value too small. The p-value uses valid replicates only.
#' Both valid and invalid counts are reported, and
#' `latents_failed_replicates` warns when any replicate is invalid. The p-value
#' is `NA` when fewer than half of the requested replicates are valid.
#' Excluding invalid replicates conditions the reference distribution on
#' successful estimation and may affect calibration. Report the invalid
#' proportion and examine the refit diagnostics when interpreting the test.
#'
#' @inheritParams mixture_regression
#' @param n_classes Positive integer class counts to fit. Default `1:4`.
#' @param n_group_classes Positive integer group-class counts (two-level
#'   model; needs `id` in `...`), crossed with `n_classes`. Default 1, no
#'   group classes.
#' @param bootstrap Number of bootstrap replicates for the likelihood-ratio
#'   test of `k - 1` against `k` classes. `0` (the default) skips the test.
#'   A positive number adds the `blrt_` columns to the table; each replicate
#'   refits two models, so the run time grows with it. Not available with
#'   sampling weights, for several outcomes (a list of formulas) or for a
#'   two-part outcome.
#' @param bootstrap_starts Random starts for each bootstrap refit. Default 3.
#' @param seed Optional integer seed for the starts and the bootstrap; when
#'   given, the caller's random-number state is restored on exit.
#' @param ... Further arguments to [mixture_regression()], used for every
#'   model:
#'   * `family`: `"gaussian"` (default), `"binomial"`, `"poisson"`,
#'     `"negative_binomial"`, `"zero_inflated_poisson"`,
#'     `"zero_inflated_negative_binomial"`, `"ordinal"`, `"censored_normal"`
#'     or `"nominal"`, and `link` for a binomial or ordinal outcome;
#'   * `id` and `class_level`: `"observation"` (default, a class per row) or
#'     `"group"` (a class per unit of `id`);
#'   * `variance`: `"varying"` (default) or `"equal"`, and for a growth
#'     mixture `"occasion"` or `"occasion_by_class"`;
#'   * `common`, `membership`, `random` and the other model arguments;
#'   * `n_starts`, `max_iter`, `tol` and `missing` (`"error"` or `"omit"`).
#'
#'   `n_classes`, `n_group_classes` and `vcov_type` are not accepted here:
#'   the class counts are this function's own arguments, and the models are
#'   fitted without a stored covariance matrix. A name that is not an
#'   argument of `mixture_regression()` is refused.
#' @param cv `NULL` (default, no cross-validation) or a number of folds, 2
#'   or more. The units (the units of `id`, or the rows without `id`) are
#'   split into `cv` folds from `seed`; every model is refitted on all folds
#'   but one and the held-out units are scored under those estimates. The
#'   table gains `cv_log_likelihood` (the held-out log likelihood, marginal
#'   over the classes, summed over folds; higher is better), `cv_mean` (per
#'   unit), `cv_se` (the standard deviation of the per-unit means of the folds
#'   over the square root of the number of folds), `cv_folds_converged` and
#'   `cv_absolute_error` (the cross-validation error of Nielsen et al.,
#'   2014: the mean absolute difference between a held-out outcome and the
#'   class means weighted by the held-out unit's posterior class
#'   probabilities, all under the training estimates; `NA` for a binomial,
#'   ordinal or nominal outcome). `cv` equal to the
#'   number of units is leave-one-out. Not available with `weights`.
#' @return An object of class `latents_regression_enumeration`. Its table
#'   (from [as.data.frame()], `summary()` or `get_results(x, "fit")`) has
#'   one row per model, with these columns:
#'   * `n_classes`, `n_group_classes`, `log_likelihood`, `n_parameters`;
#'   * `aic`, `bic`, `bic_rows` (BIC with the number of rows as the sample
#'     size), `sabic` and `icl`: lower is better;
#'   * `entropy`: between 0 and 1, higher meaning clearer classification;
#'   * `smallest_share`: the proportion of the smallest class;
#'   * `converged` and `n_best_replicated` (the number of starts that
#'     reached the best log likelihood);
#'   * `note`: why a model could not be fitted; its other columns are `NA`;
#'   * `best_bic`: `TRUE` for the rows with the smallest reported BIC,
#'     without filtering on convergence;
#'   * with `bootstrap > 0`: `blrt_statistic`, `blrt_p_value`,
#'     `blrt_replicates` (the valid replicates), `blrt_n_invalid` (the
#'     failed, unconverged or otherwise invalid replicates; see Details)
#'     and `blrt_flagged` (a compatibility alias for `blrt_n_invalid`). The
#'     test of a row compares it with the row that has one class fewer.
#'     These columns are `NA` where the `k - 1` or `k` class model is
#'     missing or failed, and the p-value is `NA` when the observed fits
#'     fail validation or fewer than half of the requested replicates are
#'     valid.
#'
#'   `get_results(x, "model", n_classes = , n_group_classes = )` returns one
#'   fitted model (a `latents_mixture_regression`, `latents_growth_mixture`,
#'   `latents_growth_integrated` or `latents_multivariate_regression` fit), `get_results(x, "tree")` the class tree
#'   and `get_results(x, "all")` the named list of the `fit` and `tree`
#'   tables; any other `what` raises `latents_bad_argument`. `print()` shows
#'   the main columns of the table.
#'   `plot()` draws AIC, BIC, SABIC and ICL across the classes (see
#'   [plot_enumeration()] for its other views, and `plot_views(x)` for the
#'   views a regression grid offers).
#' @section Conditions:
#'   A model whose fit raises `latents_no_valid_start` or `latents_bad_data`
#'   at some count has a row of `NA` values with the condition message in `note`
#'   (and `print()` says how many); when every model fails with the same
#'   `latents_bad_data` error (a column that does not exist), that error is
#'   raised instead. Other errors stop the enumeration.
#'   `latents_bad_argument` for invalid `n_classes`, `n_group_classes`,
#'   `bootstrap` or `bootstrap_starts`, for an invalid `seed`, for an argument
#'   in `...` that [mixture_regression()] does not have, for `n_classes`,
#'   `n_group_classes` or `vcov_type` passed through `...`, for a bootstrap
#'   test whose outcome is not a plain column name, and from `get_results()`
#'   for a model that is not in the grid or could not be fitted.
#'   `latents_unsupported_weights` for a bootstrap test with sampling
#'   weights. `latents_failed_replicates` is warned, naming the count, when
#'   some replicates are invalid (the p-value then uses the valid ones), and
#'   when the observed fits fail validation or fewer than half of the
#'   replicates are valid (the p-value is then `NA`).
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
