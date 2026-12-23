# The grid of enumerate_lpa(distribution = ): numbers of profiles crossed with
# covariance structures and with the distributions of the indicators within a
# profile (normal, t, skew-normal, skew-t). A skewed or heavy-tailed scale is
# fitted by normal profiles as several profiles (Bauer & Curran 2003); the grid
# shows whether the number of profiles the criteria prefer survives a
# distribution that allows skewness and heavy tails. Every cell is the direct
# lpa() fit of that cell: the grid estimates nothing of its own.

utils::globalVariables(c("n_profiles", "bic", "distribution", "model"))

#' The structures a grid over distributions crosses, as `lpa()` arguments
#'
#' The non-normal engines fit scale matrices that are diagonal or full, and
#' equal or varying across profiles: the four structures of `model = "basic"`.
#'
#' @param model `enumerate_lpa()`'s `model`.
#' @param model_given Whether the caller passed `model`.
#' @param dots The caller's `...`.
#' @return A data frame with `model`, `variance_model` and `covariance_model`,
#'   one row per structure.
#' @noRd
.lpa_distribution_structures <- function(model, model_given, dots) {
  known <- data.frame(model = c("EEI", "VVI", "EEE", "VVV"),
                      variance_model = c("equal", "varying", "equal", "varying"),
                      covariance_model = c("diagonal", "diagonal", "full", "full"))
  switches <- intersect(c("variance_model", "covariance_model"), names(dots))
  if (length(switches) > 0L) {
    if (model_given) {
      stop(errorCondition(paste(
        "Give the covariance structure as `model` or as `variance_model` and",
        "`covariance_model`, not both."), class = "latents_bad_argument", call = NULL))
    }
    variance <- .latents_match_arg(dots$variance_model, c("varying", "equal"), "variance_model")
    covariance <- .latents_match_arg(dots$covariance_model, c("diagonal", "full"),
                                     "covariance_model")
    return(known[known$variance_model == variance & known$covariance_model == covariance, ])
  }
  # No structure named: the one lpa() fits by default.
  if (is.null(model)) return(known[known$model == "VVI", ])
  .latents_require("`model` must be a character vector of covariance structures, or NULL" =
                     is.character(model) && length(model) >= 1L && !anyNA(model))
  codes <- if (identical(model, "basic")) known$model else unique(model)
  refused <- setdiff(codes, known$model)
  if (length(refused) > 0L) {
    stop(errorCondition(sprintf(paste(
      "A grid over distributions fits the structures %s (`model = \"basic\"` is all four);",
      "the t, skew-normal and skew-t profiles do not take %s."),
      paste(sprintf("\"%s\"", known$model), collapse = ", "),
      paste(sprintf("\"%s\"", refused), collapse = ", ")),
      class = c("latents_unsupported_distribution", "latents_bad_argument"), call = NULL))
  }
  known[match(codes, known$model), ]
}

#' Check the distributions of a grid
#'
#' @param distribution `enumerate_lpa()`'s `distribution`.
#' @return The distributions, without repeats, in the order given.
#' @noRd
.lpa_enumeration_distributions <- function(distribution) {
  choices <- .lpa_distribution_choices()
  valid <- is.character(distribution) && length(distribution) >= 1L && !anyNA(distribution) &&
    all(distribution %in% choices)
  if (!valid) {
    stop(errorCondition(sprintf(
      "`distribution` must be one or more of %s, not %s.",
      paste(sprintf("\"%s\"", choices), collapse = ", "),
      if (is.character(distribution) && !anyNA(distribution)) {
        paste(sprintf("\"%s\"", distribution), collapse = ", ")
      } else .latents_describe(distribution)),
      class = "latents_bad_argument", call = NULL))
  }
  unique(distribution)
}

#' The `lpa()` arguments of one cell of a grid over distributions
#'
#' A normal cell is fitted by the normal engine under the structure's code; a
#' non-normal one by its own engine under the two switches. `df` belongs to
#' the t and skew-t profiles and `min_variance` to the non-normal engines.
#'
#' @param cell One row of the grid: `n_profiles`, `distribution`, `model`,
#'   `variance_model`, `covariance_model`.
#' @param vars The indicators.
#' @param dots The caller's `...`, checked.
#' @return A named list of arguments, without `data`.
#' @noRd
.lpa_distribution_cell_arguments <- function(cell, vars, dots) {
  search <- dots[intersect(c("n_starts", "max_iter", "tol", "seed", "boundary"), names(dots))]
  base <- list(vars = vars, n_profiles = cell$n_profiles)
  if (identical(cell$distribution, "normal")) return(c(base, list(model = cell$model), search))
  c(base, list(distribution = cell$distribution, variance_model = cell$variance_model,
               covariance_model = cell$covariance_model),
    search, dots["min_variance"[!is.null(dots$min_variance)]],
    if (cell$distribution %in% c("t", "skew_t")) dots["df"[!is.null(dots$df)]])
}

#' One row of the candidates table of a grid over distributions
#'
#' The criteria are computed here from the log likelihood, the number of free
#' parameters and the number of rows, in one way for every distribution, so
#' that a normal cell and a skew-t cell are on the same scale.
#'
#' @param cell The cell (see `.lpa_distribution_cell_arguments()`).
#' @param fit The fitted model, or the condition that stopped it.
#' @param n The number of rows of the data.
#' @return A one-row data frame.
#' @noRd
.lpa_distribution_row <- function(cell, fit, n) {
  identity <- data.frame(candidate = cell$candidate, n_profiles = cell$n_profiles,
                         distribution = cell$distribution, model = cell$model)
  if (inherits(fit, "condition")) {
    return(cbind(identity, data.frame(
      log_likelihood = NA_real_, n_parameters = NA_integer_, aic = NA_real_, bic = NA_real_,
      sabic = NA_real_, entropy = NA_real_, smallest_profile = NA_real_, min_df = NA_real_,
      converged = NA, boundary = NA, n_best_replicated = NA_integer_,
      error = conditionMessage(fit))))
  }
  normal <- !inherits(fit, "latents_lpa_distribution")
  posteriors <- if (normal) .multilpa_reported_posteriors(fit) else fit$posteriors
  log_likelihood <- as.numeric(stats::logLik(fit))
  n_parameters <- as.integer(fit$n_parameters)
  entropy <- if (cell$n_profiles == 1L) NA_real_ else {
    1 + sum(posteriors * log(pmax(posteriors, .Machine$double.xmin))) /
      (n * log(cell$n_profiles))
  }
  # The starts that ended at the best log likelihood, by the package's rule.
  replicated <- if (normal) fit$n_best_replicated %||% NA_integer_ else {
    sum(is.finite(fit$starts$log_likelihood) & fit$starts$converged &
          abs(fit$starts$log_likelihood - fit$log_likelihood) <=
            1e-6 * max(1, abs(fit$log_likelihood)))
  }
  cbind(identity, data.frame(
    log_likelihood = log_likelihood, n_parameters = n_parameters,
    aic = -2 * log_likelihood + 2 * n_parameters,
    bic = -2 * log_likelihood + log(n) * n_parameters,
    sabic = -2 * log_likelihood + log((n + 2) / 24) * n_parameters,
    entropy = entropy, smallest_profile = min(colMeans(posteriors)),
    min_df = if (is.null(fit$parameters$df) || normal) NA_real_ else min(fit$parameters$df),
    converged = isTRUE(fit$converged), boundary = isTRUE(fit$boundary),
    n_best_replicated = as.integer(replicated),
    error = NA_character_))
}

#' Fit a grid of profile models over numbers of profiles, structures and
#' within-profile distributions
#'
#' @param data,vars,n_profiles As in [enumerate_lpa()].
#' @param model,model_given `enumerate_lpa()`'s `model`, and whether it was given.
#' @param distribution The distributions, checked.
#' @param dots The caller's `...`.
#' @param data_expression The caller's expression for `data`.
#' @param call The caller's call.
#' @return An object of class `latents_distribution_enumeration`.
#' @noRd
.lpa_distribution_enumerate <- function(data, vars, n_profiles, model, model_given,
                                        distribution, dots, data_expression, call) {
  accepted <- c("variance_model", "covariance_model", "n_starts", "max_iter", "tol", "seed",
                "df", "min_variance", "boundary")
  unknown <- setdiff(names(dots), accepted)
  if (length(dots) > 0L && (is.null(names(dots)) || length(unknown) > 0L)) {
    stop(errorCondition(sprintf(paste(
      "A grid over distributions takes %s only; it does not take %s yet."),
      paste(sprintf("`%s`", accepted), collapse = ", "),
      paste(sprintf("`%s`", if (is.null(names(dots))) "unnamed arguments" else unknown),
            collapse = ", ")),
      class = c("latents_unsupported_distribution", "latents_bad_argument"), call = NULL))
  }
  .latents_require(
    "`n_profiles` must be positive whole numbers" =
      is.numeric(n_profiles) && length(n_profiles) >= 1L && all(is.finite(n_profiles)) &&
        all(n_profiles >= 1) && all(n_profiles == round(n_profiles)),
    "`df` belongs to the \"t\" and \"skew_t\" distributions, and the grid has neither" =
      is.null(dots$df) || any(distribution %in% c("t", "skew_t")))
  structures <- .lpa_distribution_structures(model, model_given, dots)
  counts <- sort(unique(as.integer(n_profiles)))
  # Profiles vary fastest, then the distributions, then the structures.
  grid <- expand.grid(n_profiles = counts, distribution = distribution,
                      model = structures$model, stringsAsFactors = FALSE)
  grid <- cbind(grid, structures[match(grid$model, structures$model),
                                 c("variance_model", "covariance_model")])
  row.names(grid) <- NULL
  grid$candidate <- sprintf("profiles%d_%s_%s", grid$n_profiles, grid$model, grid$distribution)
  cells <- lapply(seq_len(nrow(grid)), function(row) as.list(grid[row, ]))
  fits <- lapply(cells, function(cell) {
    arguments <- .lpa_distribution_cell_arguments(cell, vars, dots)
    # A cell that cannot be estimated keeps its row; anything else is a defect
    # of the call and stops the grid.
    # A fit that ran out of iterations warns with the same class as a fit that
    # could not start: its warning is held back here, its row says `converged
    # = FALSE`, and the grid names every such candidate in one warning below.
    fit <- withCallingHandlers(
      tryCatch(do.call(lpa, c(list(data = data), arguments)),
               error = function(condition) {
                 bounded <- .latents_bounded_condition(condition)
                 if (inherits(condition, c("latents_no_converge", "latents_no_valid_start"))) {
                   return(bounded)
                 }
                 stop(bounded)
               }),
      latents_no_converge = function(condition) {
        if (inherits(condition, "warning")) invokeRestart("muffleWarning")
      })
    if (inherits(fit, "condition")) return(fit)
    # The call names the data instead of holding it, and can be run again.
    fit$call <- .latents_candidate_call("lpa", data_expression, arguments)
    fit
  })
  names(fits) <- grid$candidate
  table <- do.call(rbind, Map(.lpa_distribution_row, cells, fits, MoreArgs = list(n = nrow(data))))
  row.names(table) <- NULL
  unfinished <- table$candidate[!is.na(table$converged) & !table$converged]
  if (length(unfinished) > 0L) {
    warning(warningCondition(sprintf(paste(
      "%d of %d candidates did not converge within `max_iter` iterations and are left out of",
      "get_best(), whose `unfinished_below` names one that is lower than the candidate chosen",
      "all the same: %s. Raise `max_iter`."), length(unfinished), nrow(table),
      paste(unfinished, collapse = ", ")), class = "latents_no_converge", call = NULL))
  }
  structure(list(table = table, fits = fits, vars = vars, n_observations = nrow(data),
                 distributions = distribution, call = call),
            class = "latents_distribution_enumeration")
}

#' The candidate with the lowest value of each criterion
#'
#' Over the whole grid, and within each distribution: the second is the
#' over-extraction check, the number of profiles each distribution prefers.
#' The choice is among the converged candidates. A candidate that ran out of
#' iterations has a log likelihood below its maximum, so its criteria are
#' above their final values: when one is lower than the chosen value all the
#' same, the chosen candidate is not the best of its scope, and
#' `unfinished_below` names the lowest such candidate.
#'
#' @param x A `latents_distribution_enumeration`.
#' @return A data frame, one row per criterion and scope.
#' @noRd
.lpa_distribution_best <- function(x) {
  table <- x$table
  fitted <- !is.na(table$converged)
  usable <- table[fitted & table$converged, , drop = FALSE]
  pending <- table[fitted & !table$converged, , drop = FALSE]
  scopes <- c("all", x$distributions)
  criteria <- c("aic", "bic", "sabic")
  inside <- function(part, scope) {
    if (identical(scope, "all")) part else part[part$distribution == scope, , drop = FALSE]
  }
  rows <- lapply(scopes, function(scope) {
    within <- inside(usable, scope)
    open <- inside(pending, scope)
    do.call(rbind, lapply(criteria, function(criterion) {
      chosen <- if (nrow(within) == 0L) Inf else min(within[[criterion]])
      lower <- open[open[[criterion]] < chosen, , drop = FALSE]
      unfinished_below <- if (nrow(lower) == 0L) NA_character_ else {
        lower$candidate[[which.min(lower[[criterion]])]]
      }
      if (nrow(within) == 0L) {
        return(data.frame(criterion = criterion, among = scope, candidate = NA_character_,
                          n_profiles = NA_integer_, distribution = NA_character_,
                          model = NA_character_, value = NA_real_,
                          unfinished_below = unfinished_below))
      }
      at <- which.min(within[[criterion]])
      data.frame(criterion = criterion, among = scope, candidate = within$candidate[at],
                 n_profiles = within$n_profiles[at], distribution = within$distribution[at],
                 model = within$model[at], value = within[[criterion]][at],
                 unfinished_below = unfinished_below)
    }))
  })
  best <- do.call(rbind, rows)
  row.names(best) <- NULL
  best
}

#' One fitted candidate of a grid over distributions
#'
#' @param x A `latents_distribution_enumeration`.
#' @param n_profiles A candidate's name, or its number of profiles.
#' @param model A covariance structure, or `NULL`.
#' @param named Whether `n_profiles` was given.
#' @return The fit.
#' @noRd
.lpa_distribution_candidate <- function(x, n_profiles, model, named) {
  names_text <- paste(sprintf("\"%s\"", x$table$candidate), collapse = ", ")
  unknown <- function(text) {
    stop(errorCondition(sprintf("%s The candidates are %s.", text, names_text),
                        class = "latents_unknown_candidate", call = NULL))
  }
  if (!named) unknown("Name the candidate.")
  at <- if (is.character(n_profiles) && length(n_profiles) == 1L && !is.na(n_profiles)) {
    which(x$table$candidate == n_profiles)
  } else {
    .latents_require("`n_profiles` must be a candidate's name or a single number of profiles" =
                       is.numeric(n_profiles) && length(n_profiles) == 1L &&
                         is.finite(n_profiles))
    which(x$table$n_profiles == n_profiles & (is.null(model) | x$table$model %in% (model %||% "")))
  }
  if (length(at) == 0L) unknown("No such candidate in this grid.")
  if (length(at) > 1L) {
    unknown(sprintf("%d candidates have %s profiles; take one by its name.", length(at),
                    format(n_profiles)))
  }
  fit <- x$fits[[at]]
  if (inherits(fit, "condition")) {
    stop(errorCondition(sprintf("That candidate could not be fitted: %s", x$table$error[at]),
                        class = "latents_failed_candidate", call = NULL))
  }
  fit
}

#' @noRd
#' @export
as.data.frame.latents_distribution_enumeration <- function(x, row.names = NULL,
                                                           optional = FALSE, ...) {
  x$table
}

#' @noRd
#' @export
summary.latents_distribution_enumeration <- function(object, ...) {
  .latents_warn_unused_arguments(list(...), "summary()", paste(
    "The summary of a grid over distributions is the candidate each criterion prefers."))
  .latents_result(.lpa_distribution_best(object))
}

#' @noRd
#' @export
print.latents_distribution_enumeration <- function(x, digits = NULL, ...) {
  cat(sprintf("Latent profile enumeration over within-profile distributions: %s\n",
              paste(x$distributions, collapse = ", ")))
  cat(sprintf("%d observations, %d indicators, %d candidates\n\n", x$n_observations,
              length(x$vars), nrow(x$table)))
  shown <- x$table[c("candidate", "n_profiles", "distribution", "model", "log_likelihood",
                     "n_parameters", "bic", "entropy", "smallest_profile", "min_df",
                     "converged", if (any(x$table$boundary %in% TRUE)) "boundary",
                     "n_best_replicated")]
  print(.latents_result(shown), digits = digits, row.names = FALSE)
  best <- .lpa_distribution_best(x)
  best <- best[best$criterion == "bic", , drop = FALSE]
  open <- best[!is.na(best$unfinished_below), , drop = FALSE]
  best <- best[!is.na(best$candidate), , drop = FALSE]
  if (nrow(best) > 0L) {
    cat("\nLowest BIC:\n")
    cat(sprintf("  %-12s %s (%d profile%s, BIC %.2f)\n",
                ifelse(best$among == "all", "all", best$among), best$candidate, best$n_profiles,
                ifelse(best$n_profiles == 1L, "", "s"), best$value), sep = "")
  }
  if (nrow(open) > 0L) {
    cat("\nNot converged, and lower in BIC than the candidate chosen all the same",
        "(raise `max_iter`):\n")
    cat(sprintf("  %-12s %s\n", open$among, open$unfinished_below), sep = "")
  }
  failed <- !is.na(x$table$error)
  if (any(failed)) {
    cat(sprintf(paste("\n%s could not be fitted; the `error` column of",
                      "get_candidates(x) gives the reason.\n"),
                .latents_n(sum(failed), "candidate")))
  }
  cat("\nTables: get_candidates(x), get_best(x). One model: get_candidate(x, \"<name>\").\n")
  invisible(x)
}

#' @noRd
#' @export
plot.latents_distribution_enumeration <- function(x, ...) {
  .latents_warn_unused_arguments(list(...), "plot()", paste(
    "The plot of a grid over distributions is BIC against the number of profiles."))
  .gg_require()
  table <- x$table[!is.na(x$table$bic), , drop = FALSE]
  table$distribution <- factor(table$distribution, levels = x$distributions)
  ggplot2::ggplot(table, ggplot2::aes(n_profiles, bic, colour = distribution,
                                      group = distribution)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::facet_wrap(ggplot2::vars(model)) +
    ggplot2::scale_x_continuous(breaks = sort(unique(table$n_profiles))) +
    ggplot2::labs(x = "Number of profiles", y = "BIC", colour = "Distribution",
                  title = "BIC by number of profiles and within-profile distribution") +
    ggplot2::theme_minimal()
}
