# Multiple imputation of missing indicator values from a fitted latent class
# or profile model (`impute_from()`).
#
# Vermunt, van Ginkel, van der Ark and Sijtsma (2008): a latent class model is
# a flexible imputation model for the joint distribution of its indicators.
# Each imputation (1) draws the model's parameters, here by refitting the
# model to a nonparametric bootstrap sample of the rows, which is how Latent
# GOLD draws them; (2) draws every unit's class from its posterior under
# those parameters given the values it has; (3) draws each missing value from
# its distribution in that class. Under local independence step (3) needs no
# conditioning on the unit's observed values: given the class they carry no
# further information about the missing ones.

#' Impute missing indicator values from a fitted latent class or profile model
#'
#' @description
#' `impute_from()` returns completed copies of the dataset used to fit a latent
#' class or profile model. Each missing indicator value is drawn from the
#' fitted model so that the completed datasets match the format expected by
#' [pool_imputations()].
#'
#' For each imputation, the function refits the model to a bootstrap sample of
#' the rows. It then draws each row's latent class from the posterior
#' probabilities under the refitted parameters given the row's observed values,
#' and draws each missing value from that indicator's class-specific
#' distribution (Vermunt, van Ginkel, van der Ark and Sijtsma 2008). The
#' bootstrap refit carries parameter uncertainty into the imputations, while
#' the two draws carry class and value uncertainty.
#'
#' @details
#' ## Imputation model choices
#'
#' Treat the fitted model as an imputation model rather than an interpretive
#' model. Its imputed values reproduce the associations among the indicators
#' that the model represents. Because reproducing associations matters more
#' than class interpretability, an imputation model usually has more classes
#' than the model chosen for final reporting. Any variable whose association
#' with the indicators will be examined later should be included among the
#' model's indicators; otherwise its within-class association with the imputed
#' values is drawn as zero.
#'
#' ## Missing rows and untouched columns
#'
#' A row with no observed indicators has no posterior class probabilities, so
#' its class is drawn from the overall class proportions. Columns that are not
#' indicators are returned unchanged, including any missing values they
#' contain.
#'
#' ## Starting values and refits
#'
#' Every bootstrap refit starts from the original fitted solution. If a refit
#' fails, does not converge, or its sample lacks a category of a categorical
#' indicator, imputation stops with a failure message instead of substituting
#' another bootstrap sample. Replacing failed samples would favour samples that
#' are easier to fit.
#'
#' @param x A fitted model from [lpa()] or [lca()] estimated with
#'   `missing = "fiml"`. The model must be single-level and may include
#'   continuous indicators with diagonal within-class covariances, categorical
#'   (nominal) indicators, or both. Models with two-level structure, covariates,
#'   transitions, known classes, full within-class covariances, ordinal, count,
#'   or censored indicators, direct effects, joined items, a noise component,
#'   weights, centring, or scaling are not supported. At least one indicator
#'   value must be missing.
#' @param m The number of completed datasets to generate, given as a single
#'   whole number of at least `2`. The default is `5`. Changing `m` increases or
#'   decreases the number of imputed datasets returned and the number of
#'   bootstrap refits performed.
#' @param parameters Controls where each imputation's model parameters come
#'   from. The default is `"bootstrap"`, which refits the model to a bootstrap
#'   sample of the rows so the imputations are proper. Choosing `"estimates"`
#'   reuses the original fitted estimates in every imputation without refitting,
#'   which omits parameter uncertainty and produces pooled standard errors that
#'   are too small; use `"estimates"` for a quick check of the draws.
#' @param seed Either `NULL` or a single whole number used to make the
#'   imputations reproducible. The default is `NULL`. Supplying a seed fixes the
#'   random draws without altering the caller's random number stream.
#' @return
#' The function returns a list of `m` data frames, each matching the fitted
#' data in rows, columns, and column types, with no missing values remaining in
#' the indicators.
#'
#' * Printing the object reports how many values were imputed in each
#'   indicator.
#' * Calling `as.data.frame()` stacks the completed datasets into one table
#'   with one row per imputation and row of the data, under a first column
#'   `imputation`.
#' * Calling `as.data.frame(x, what = "imputed")` returns a summary table with
#'   one row per indicator containing `indicator`, `n_missing` (cells imputed
#'   in each dataset), and `share_missing`.
#' @references
#' Vermunt, J. K., van Ginkel, J. R., van der Ark, L. A., & Sijtsma, K. (2008).
#' Multiple imputation of incomplete categorical data using latent class
#' analysis. _Sociological Methodology_, 38(1), 369-397.
#'
#' Vidotto, D., Vermunt, J. K., & Kaptein, M. C. (2015). Multiple imputation of
#' missing categorical data using latent class models: State of the art.
#' _Psychological Test and Assessment Modeling_, 57(4), 542-576.
#' @seealso
#' [pool_imputations()] to fit a model to each completed dataset and pool the
#' results.
#' @examples
#' set.seed(3)
#' truth <- sample(2, 200, replace = TRUE)
#' example_data <- data.frame(
#'   a = rnorm(200, ifelse(truth == 2, 2, -2)),
#'   b = rnorm(200, ifelse(truth == 2, 2, -2)),
#'   c = rnorm(200, ifelse(truth == 2, 2, -2))
#' )
#' example_data <- transform(example_data, a = replace(a, seq_len(30), NA))
#' fit <- lpa(example_data, c("a", "b", "c"), n_profiles = 2, missing = "fiml",
#'            n_starts = 2, seed = 1)
#' completed <- impute_from(fit, m = 3, seed = 1)
#' completed
#' head(as.data.frame(completed))
#' @export
impute_from <- function(x, m = 5, parameters = c("bootstrap", "estimates"),
                        seed = NULL) {
  .impute_check_fit(x)
  parameters <- .latents_match_formal(parameters)
  .latents_require(
    "`m` must be a single whole number of at least 2" =
      is.numeric(m) && length(m) == 1L && is.finite(m) && m >= 2 && m == round(m))
  .multilpa_check_seed(seed)
  data <- x$data
  indicators <- x$vars
  absent <- is.na(data[indicators])
  if (!any(absent)) {
    stop(errorCondition(
      "No indicator value is missing in the fitted data, so there is nothing to impute.",
      class = "latents_nothing_to_impute", call = NULL))
  }
  .latents_local_seed(seed)
  n <- nrow(data)
  # Every imputation's rows are drawn before the first refit, so that
  # imputation `i` resamples the same rows whatever the refits consume.
  resamples <- if (identical(parameters, "bootstrap")) {
    lapply(seq_len(m), function(index) sample.int(n, n, replace = TRUE))
  }
  arguments <- if (identical(parameters, "bootstrap")) .impute_refit_arguments(x)
  completed <- lapply(seq_len(m), function(index) {
    model <- if (identical(parameters, "bootstrap")) {
      .impute_refit(x, data[resamples[[index]], , drop = FALSE], arguments, index)
    } else x
    .impute_once(model, data, indicators, absent)
  })
  structure(completed, class = c("latents_imputations", "list"),
            indicators = indicators, n_missing = colSums(absent),
            n_rows = n, parameters = parameters)
}

#' Require a fit whose missing values the imputation can draw
#'
#' @param x The `x` of [impute_from()].
#' @return `NULL`, invisibly; `latents_not_a_fit` or
#'   `latents_unsupported_imputation`.
#' @noRd
.impute_check_fit <- function(x) {
  if (!.multilpa_any_fit(x)) {
    stop(errorCondition(sprintf(
      "`x` must be a model fitted by `lpa()` or `lca()`, but it is %s.",
      .latents_describe(x)), class = "latents_not_a_fit", call = NULL))
  }
  reasons <- c(
    "a model other than a latent profile or class model"[
      !inherits(x, "multilpa") ||
        inherits(x, c("multilpa_covariates", "multilpa_transitions",
                      "multilpa_known_class", "multilpa_lta"))],
    "a two-level model"[!isTRUE(x$single_level) || isTRUE(x$n_group_classes > 1L)],
    "repeated occasions"[!is.null(x$time)],
    "a full covariance within classes"[
      !identical(x$covariance_model %||% "diagonal", "diagonal") ||
        !is.null(x$covariance_pattern) ||
        .latents_is_factor_structure(x$covariance_structure)],
    "ordinal, count or censored indicators"[
      length(c(x$ordinal, x$count, x$censored)) > 0L],
    "direct effects"[!is.null(x$extra_data$direct) || !is.null(x$extra_data$item_direct) ||
                       !is.null(x$extra_data$location_direct)],
    "joined (locally dependent) items"[!is.null(x$local_dependence)],
    "a noise component"[isTRUE(x$noise)],
    "sampling weights"[!is.null(x$weights)],
    "centred or scaled indicators"[
      !identical(x$centering %||% "none", "none") ||
        !identical(x$scaling %||% "none", "none")],
    "a fit made without `missing = \"fiml\"`"[!identical(x$missing, "fiml")],
    "a fit that does not carry its data"[!is.data.frame(x$data)])
  if (length(reasons) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`impute_from()` draws missing values from a single-level latent profile",
      "or class model fitted with `missing = \"fiml\"`; it is not available for %s."),
      paste(reasons, collapse = ", ")),
      class = "latents_unsupported_imputation", call = NULL))
  }
  invisible(NULL)
}

#' The `multilpa()` arguments of a bootstrap refit of the imputation model
#'
#' The refit is the model that was fitted, started from the fitted solution
#' (as the bootstrap of [goodness_of_fit()] starts its refits).
#' @param x The fit.
#' @return A named list of arguments for [multilpa()], without `data`.
#' @noRd
.impute_refit_arguments <- function(x) {
  controls <- .latents_refit_controls(x, n_starts = 1L)
  arguments <- utils::modifyList(.multilpa_refit_arguments(x), list(
    n_starts = controls$n_starts, max_iter = controls$max_iter, tol = controls$tol,
    search = controls$search, n_screen = controls$n_screen,
    screen_iter = controls$screen_iter, acceleration = controls$acceleration,
    select_start = controls$select_start, boundary = controls$boundary,
    start = starting_values(x)))
  fixed <- x$fixed %||% character()
  if (length(fixed) > 0L) arguments$fixed <- fixed
  # A single-level refit, as the fit was made: `id = NULL` gives every row of
  # the bootstrap sample its own unit, a row drawn twice being two units.
  arguments["id"] <- list(NULL)
  arguments
}

#' Refit the imputation model to one bootstrap sample
#'
#' @param x The fit.
#' @param sample The bootstrap sample of the data.
#' @param arguments The refit's arguments (`.impute_refit_arguments()`).
#' @param index The imputation's number, for the message.
#' @return The refitted model; `latents_imputation_failed` when the refit
#'   fails, does not converge or loses a category of an indicator.
#' @noRd
.impute_refit <- function(x, sample, arguments, index) {
  failed <- function(reason) {
    stop(errorCondition(sprintf(
      "The bootstrap refit of imputation %d failed: %s", index, reason),
      class = "latents_imputation_failed", call = NULL))
  }
  row.names(sample) <- NULL
  sample[[x$id]] <- NULL
  refit <- tryCatch(
    .multilpa_quiet_single_level(do.call(multilpa, c(list(data = sample), arguments))),
    error = function(error) {
      failed(sprintf("%s (%s)", conditionMessage(error), class(error)[1L]))
    })
  if (!isTRUE(refit$converged)) failed("it did not converge.")
  same_categories <- identical(lapply(refit$response_probabilities, dim),
                               lapply(x$response_probabilities, dim)) &&
    identical(refit$categorical_values, x$categorical_values)
  if (!same_categories) {
    failed("the bootstrap sample lacks a category of a categorical indicator.")
  }
  refit
}

#' One completed data set
#'
#' @param model The model whose parameters this imputation uses.
#' @param data The data to complete.
#' @param indicators The indicator columns.
#' @param absent A logical matrix, rows by indicators: the cells to impute.
#' @return `data` with every absent indicator cell drawn; observed cells and
#'   the other columns untouched.
#' @noRd
.impute_once <- function(model, data, indicators, absent) {
  n <- nrow(data)
  predicted <- stats::predict(model, newdata = data, type = "posterior")
  columns <- paste0("probability_profile_", seq_len(model$n_profiles))
  posterior <- as.matrix(predicted[columns])
  # A row with nothing observed has no posterior: its class has the class
  # sizes as its distribution.
  empty <- !stats::complete.cases(posterior)
  sizes <- drop(model$group_probabilities %*% model$profile_probabilities)
  posterior[empty, ] <- rep(sizes, each = sum(empty))
  class <- .latents_draw_rows(unname(posterior))
  model$n_observations <- n
  drawn <- .multilpa_draw_indicators(model, class)
  data[indicators] <- lapply(indicators, function(name) {
    column <- data[[name]]
    values <- .latents_simulated_column(drawn[[name]], column)
    column[absent[, name]] <- values[absent[, name]]
    column
  })
  data
}

#' @noRd
#' @export
print.latents_imputations <- function(x, ...) {
  table <- as.data.frame(x, what = "imputed")
  cat(sprintf("%d completed data sets (%d rows), parameters from the %s\n",
              length(x), attr(x, "n_rows"),
              if (identical(attr(x, "parameters"), "bootstrap")) {
                "bootstrap"
              } else "fitted estimates"))
  cat("Values imputed in each data set:\n")
  print(table, row.names = FALSE)
  invisible(x)
}

#' @noRd
#' @export
as.data.frame.latents_imputations <- function(x, row.names = NULL, optional = FALSE, ...,
                                              what = c("completed", "imputed")) {
  what <- .latents_match_arg(what, c("completed", "imputed"), "what")
  if (identical(what, "imputed")) {
    n_missing <- attr(x, "n_missing")
    return(data.frame(indicator = names(n_missing), n_missing = unname(n_missing),
                      share_missing = unname(n_missing) / attr(x, "n_rows"),
                      row.names = NULL, stringsAsFactors = FALSE))
  }
  sets <- unclass(x)
  stacked <- do.call(rbind, lapply(seq_along(sets), function(index) {
    cbind(imputation = index, sets[[index]], stringsAsFactors = FALSE)
  }))
  row.names(stacked) <- NULL
  stacked
}
