# k-fold cross-validation of the candidates of an enumeration: every candidate
# is refitted on k - 1 folds of the units and the held-out fold's log
# likelihood is evaluated under those parameters (Smyth, 2000; Grimm, Mazza &
# Davoudzadeh, 2017).

#' Validate the number of folds
#'
#' @param cv `NULL`, or the number of folds.
#' @return `NULL` or the number of folds as an integer.
#' @noRd
.latents_cv_check <- function(cv) {
  if (is.null(cv)) return(NULL)
  if (!(is.numeric(cv) && length(cv) == 1L && is.finite(cv) && cv >= 2 &&
        cv == floor(cv) && cv <= .Machine$integer.max)) {
    stop(errorCondition(paste(
      "`cv` must be NULL (no cross-validation) or a single whole number of",
      "folds, 2 or more."), class = "latents_bad_argument", call = NULL))
  }
  as.integer(cv)
}

#' Refuse cross-validation where the folds cannot carry an argument
#'
#' @param supplied The names of the arguments the caller gave.
#' @param verb The verb's name, for the message.
#' @return `NULL`, invisibly.
#' @noRd
.latents_cv_refuse <- function(supplied, verb) {
  refused <- intersect(c("weights", "strata", "fpc"), supplied)
  if (length(refused) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "%s does not cross-validate with %s: the folds are drawn with equal",
    "probability and the held-out log likelihood is unweighted. Leave `cv`",
    "out, or fit without the sampling design."), verb,
    paste(sprintf("`%s`", refused), collapse = ", ")),
    class = "latents_bad_argument", call = NULL))
}

#' Assign units to folds
#'
#' Fold sizes differ by at most one. The assignment is a function of `seed`
#' and the number of units only; with `seed = NULL` it follows the caller's
#' random-number state.
#'
#' @param n_units The number of units.
#' @param folds The number of folds.
#' @param seed `NULL` or a seed, restored on exit.
#' @return An integer vector, the fold of each unit.
#' @noRd
.latents_cv_folds <- function(n_units, folds, seed = NULL) {
  if (folds > n_units) {
    stop(errorCondition(sprintf(paste(
      "`cv = %d` asks for more folds than there are units (%d). The largest",
      "value is the number of units, which is leave-one-out."), folds, n_units),
      class = "latents_bad_argument", call = NULL))
  }
  .latents_local_seed(seed)
  sample(rep_len(seq_len(folds), n_units))
}

#' The fold of each row of the data
#'
#' @param data The data frame.
#' @param id `NULL` (every row is a unit) or the grouping column.
#' @param folds The number of folds.
#' @param seed `NULL` or a seed.
#' @return A list with `row_fold`, the fold of each row, and `n_units`.
#' @noRd
.latents_cv_assignment <- function(data, id, folds, seed) {
  if (is.null(id)) {
    return(list(row_fold = .latents_cv_folds(nrow(data), folds, seed),
                n_units = nrow(data)))
  }
  if (!(is.character(id) && length(id) == 1L && id %in% names(data))) {
    stop(errorCondition(
      "Cross-validation needs `id` to name one column of `data`.",
      class = "latents_bad_argument", call = NULL))
  }
  units <- unique(data[[id]])
  unit_fold <- .latents_cv_folds(length(units), folds, seed)
  list(row_fold = unit_fold[match(data[[id]], units)], n_units = length(units))
}

#' Summarise the folds of one candidate
#'
#' @param held_out The held-out log likelihood of each fold.
#' @param sizes The number of units of each fold.
#' @param converged Whether each fold's training fit converged.
#' @return A one-row data frame: `cv_log_likelihood` (the sum over folds),
#'   `cv_mean` (per unit), `cv_se` (the standard deviation of the folds'
#'   per-unit means over the square root of the number of folds) and
#'   `cv_folds_converged`. A fold whose training fit failed makes the first
#'   three `NA`.
#' @noRd
.latents_cv_summary <- function(held_out, sizes, converged) {
  per_unit <- held_out / sizes
  data.frame(cv_log_likelihood = sum(held_out),
             cv_mean = sum(held_out) / sum(sizes),
             cv_se = stats::sd(per_unit) / sqrt(length(per_unit)),
             cv_folds_converged = sum(converged, na.rm = TRUE))
}

#' The cross-validation columns of a candidate that has none
#' @param absolute_error Whether the row carries `cv_absolute_error`.
#' @return A one-row data frame of `NA`s.
#' @noRd
.latents_cv_empty <- function(absolute_error = FALSE) {
  row <- data.frame(cv_log_likelihood = NA_real_, cv_mean = NA_real_,
                    cv_se = NA_real_, cv_folds_converged = NA_integer_)
  if (absolute_error) row$cv_absolute_error <- NA_real_
  row
}

#' Run every fold of one candidate
#'
#' A training fit's warnings are collected, not raised fold by fold; an error
#' is kept as that fold's failure, as a candidate's own failure is kept in the
#' grid.
#'
#' @param row_fold The fold of each row.
#' @param fold_fit A function of the training rows (a logical vector) that
#'   returns the training fit.
#' @param fold_score A function of the training fit and the held-out rows
#'   that returns a named numeric vector with `log_likelihood` first.
#' @param fold_converged A function of the training fit.
#' @return A list: `scores` (folds by statistics), `converged`, `sizes` and
#'   `warnings`, `errors` (messages).
#' @noRd
.latents_cv_run <- function(row_fold, fold_fit, fold_score, fold_converged) {
  collected <- new.env(parent = emptyenv())
  collected$warnings <- character()
  collected$errors <- character()
  one_fold <- function(fold) {
    held <- row_fold == fold
    withCallingHandlers(
      tryCatch({
        fit <- fold_fit(!held)
        list(score = fold_score(fit, held), converged = fold_converged(fit))
      }, error = function(condition) {
        collected$errors <- c(collected$errors, conditionMessage(condition))
        NULL
      }),
      warning = function(condition) {
        collected$warnings <- c(collected$warnings, conditionMessage(condition))
        invokeRestart("muffleWarning")
      },
      message = function(condition) invokeRestart("muffleMessage"))
  }
  results <- lapply(sort(unique(row_fold)), one_fold)
  list(results = results, warnings = collected$warnings,
       errors = collected$errors)
}

#' Report what the training fits of a cross-validation raised
#'
#' @param runs The `.latents_cv_run()` results of every candidate.
#' @return `NULL`, invisibly; warns with class `latents_cv_training` when a
#'   training fit warned or failed.
#' @noRd
.latents_cv_report <- function(runs) {
  warned <- unlist(lapply(runs, `[[`, "warnings"))
  failed <- unlist(lapply(runs, `[[`, "errors"))
  if (length(warned) + length(failed) == 0L) return(invisible(NULL))
  texts <- unique(c(failed, warned))
  warning(warningCondition(sprintf(paste(
    "Cross-validation: %d training fit(s) failed and %d warning(s) were",
    "raised by training fits. A candidate with a failed fold has `NA`",
    "cross-validation columns; `cv_folds_converged` counts the converged",
    "training fits. First message: %s"), length(failed), length(warned),
    texts[1L]), class = "latents_cv_training", call = NULL))
  invisible(NULL)
}

#' Held-out log likelihood of rows under a fitted profile or class model
#'
#' One term per unit: a row of a single-level fit, a group of a two-level fit
#' (marginal over its group class and over the profiles of its rows).
#'
#' @param fit A `multilpa` fit.
#' @param newdata The held-out rows.
#' @return The sum of the units' log likelihoods.
#' @noRd
.multilpa_holdout_log_likelihood <- function(fit, newdata) {
  prepared <- .multilpa_prediction_rows(fit, newdata)
  parameters <- .multilpa_prediction_parameters(fit, prepared)
  expectation <- .multilpa_expectation(prepared$x, prepared$group_index,
                                       parameters, prepared$codes,
                                       extra = prepared$extra)
  sum(expectation$group_log_likelihood)
}

#' Cross-validate the candidates of a profile or class grid
#'
#' @param result The `multilpa_enumeration` grid.
#' @param arguments The `multilpa()` arguments of every candidate.
#' @param folds The number of folds.
#' @param seed `NULL` or the seed of the fold assignment.
#' @return `result` with the cross-validation columns in its table and the
#'   number of folds in `cv`.
#' @noRd
.multilpa_cross_validate <- function(result, arguments, folds, seed) {
  data <- arguments[[1L]]$data
  assignment <- .latents_cv_assignment(data, arguments[[1L]]$id, folds, seed)
  row_fold <- assignment$row_fold
  sizes <- if (is.null(arguments[[1L]]$id)) tabulate(row_fold, folds) else
    vapply(seq_len(folds), function(fold) {
      length(unique(data[[arguments[[1L]]$id]][row_fold == fold]))
    }, integer(1))
  runs <- lapply(seq_along(arguments), function(i) {
    full <- result$fits[[i]]
    if (is.null(full)) return(NULL)
    # Membership covariates, known classes and the like have their own fit
    # classes, whose rows the plain E-step does not score.
    if (!identical(class(full), "multilpa")) {
      stop(errorCondition(sprintf(paste(
        "Cross-validation is implemented for profile and class models",
        "without covariates or known classes; this candidate is a `%s` fit."),
        class(full)[1L]), class = "latents_bad_argument", call = NULL))
    }
    .latents_cv_run(row_fold,
      fold_fit = function(training) {
        do.call(multilpa, replace(arguments[[i]], "data",
                                  list(data[training, , drop = FALSE])),
                quote = TRUE)
      },
      fold_score = function(fit, held) {
        c(log_likelihood = .multilpa_holdout_log_likelihood(
          fit, data[held, , drop = FALSE]))
      },
      fold_converged = function(fit) isTRUE(fit$converged))
  })
  rows <- lapply(runs, function(run) {
    if (is.null(run) || any(vapply(run$results, is.null, logical(1)))) {
      empty <- .latents_cv_empty()
      if (!is.null(run)) {
        empty$cv_folds_converged <- sum(vapply(run$results, function(fold) {
          !is.null(fold) && fold$converged
        }, logical(1)))
      }
      return(empty)
    }
    .latents_cv_summary(
      vapply(run$results, function(fold) fold$score[["log_likelihood"]], numeric(1)),
      sizes, vapply(run$results, `[[`, logical(1), "converged"))
  })
  result$table <- cbind(result$table, do.call(rbind, rows))
  result$cv <- folds
  .latents_cv_report(Filter(Negate(is.null), runs))
  result
}

#' Held-out log likelihood and absolute error under a fitted mixture regression
#'
#' The absolute error is the cross-validation error of Nielsen et al. (2014),
#' as their crimCV computes it: a held-out outcome against the class means
#' under the training estimates, weighted by the held-out unit's posterior
#' class probabilities under those estimates.
#'
#' @param fit A `latents_mixture_regression` or `latents_growth_mixture` fit.
#' @param newdata The held-out rows.
#' @return A named numeric vector: `log_likelihood` (marginal over the
#'   classes), `absolute_error` (the sum of the absolute differences between
#'   the outcome and its prediction; `NA` for an ordinal, nominal or binomial
#'   outcome) and `n_rows`.
#' @references Nielsen, J. D., Rosenthal, J. S., Sun, Y., Day, D. M.,
#'   Bevc, I., & Duchesne, T. (2014). Group-based criminal trajectory analysis
#'   using cross-validation criteria. *Communications in Statistics - Theory
#'   and Methods*, 43(20), 4337-4356.
#' @noRd
.mixture_holdout_scores <- function(fit, newdata) {
  growth <- inherits(fit, "latents_growth_mixture")
  if (!is.null(fit$link)) {
    # A fold's transformation is defined on its own outcomes' range only, and
    # the held-out likelihood would need its Jacobian (R/growth-link.R).
    stop(errorCondition(paste(
      "Cross-validation is not implemented for a transformed outcome",
      "(`link = \"beta\"` or splines)."), class = "latents_bad_argument", call = NULL))
  }
  if (growth) {
    spec <- .growth_new_spec(fit, newdata, TRUE)
    expectation <- .growth_fitted_expectation(fit, spec)
  } else {
    spec <- .mixture_prediction_data(.mixture_new_spec(fit, newdata, TRUE))
    if (identical(spec$family, "binomial")) {
      spec$trials <- .mixture_prediction_trials(fit, newdata, spec, NULL, TRUE)
    }
    expectation <- .mixture_expectation(spec, fit$params, weighted = FALSE)
  }
  has_mean <- !spec$family %in% c("ordinal", "nominal", "binomial")
  absolute_error <- if (has_mean) {
    means <- if (growth) .growth_class_means(spec, fit$params) else
      .mixture_class_means(spec, fit$params)
    posterior <- expectation$tau %||%
      expectation$posterior[spec$group_index, , drop = FALSE]
    stopifnot("the posteriors must have one row per held-out row" =
                identical(dim(posterior), dim(means)))
    sum(abs(spec$y - rowSums(posterior * means)))
  } else NA_real_
  c(log_likelihood = expectation$log_likelihood,
    absolute_error = absolute_error, n_rows = spec$n)
}

#' Cross-validate the models of a regression grid
#'
#' @param fits The grid's fits (a condition where a model failed).
#' @param grid The class counts of every model.
#' @param formula,data,arguments As `enumerate_regressions()` received them.
#' @param folds The number of folds.
#' @param seed `NULL` or the seed of the fold assignment.
#' @return A data frame of the cross-validation columns, one row per model.
#' @noRd
.mixture_cross_validate <- function(fits, grid, formula, data, arguments,
                                    folds, seed) {
  id <- arguments$id
  assignment <- .latents_cv_assignment(data, id, folds, seed)
  row_fold <- assignment$row_fold
  sizes <- if (is.null(id)) tabulate(row_fold, folds) else
    vapply(seq_len(folds), function(fold) {
      length(unique(data[[id]][row_fold == fold]))
    }, integer(1))
  runs <- lapply(seq_len(nrow(grid)), function(row) {
    full <- fits[[row]]
    if (inherits(full, "condition")) return(NULL)
    if (!class(full)[1L] %in% c("latents_mixture_regression",
                                "latents_growth_mixture")) {
      stop(errorCondition(sprintf(paste(
        "Cross-validation is implemented for mixture regressions and growth",
        "mixtures; this model is a `%s` fit."), class(full)[1L]),
        class = "latents_bad_argument", call = NULL))
    }
    .latents_cv_run(row_fold,
      fold_fit = function(training) {
        do.call(mixture_regression, c(
          list(formula = formula, data = data[training, , drop = FALSE],
               n_classes = grid$n_classes[row],
               n_group_classes = grid$n_group_classes[row],
               vcov_type = "none"), arguments))
      },
      fold_score = function(fit, held) {
        .mixture_holdout_scores(fit, data[held, , drop = FALSE])
      },
      fold_converged = function(fit) isTRUE(fit$converged))
  })
  rows <- lapply(runs, function(run) {
    if (is.null(run) || any(vapply(run$results, is.null, logical(1)))) {
      empty <- .latents_cv_empty(absolute_error = TRUE)
      if (!is.null(run)) {
        empty$cv_folds_converged <- sum(vapply(run$results, function(fold) {
          !is.null(fold) && fold$converged
        }, logical(1)))
      }
      return(empty)
    }
    scores <- vapply(run$results, `[[`, numeric(3), "score")
    summary <- .latents_cv_summary(
      scores["log_likelihood", ], sizes,
      vapply(run$results, `[[`, logical(1), "converged"))
    summary$cv_absolute_error <- sum(scores["absolute_error", ]) /
      sum(scores["n_rows", ])
    summary
  })
  .latents_cv_report(Filter(Negate(is.null), runs))
  do.call(rbind, rows)
}
