# predict() for fitted latent profile and class models.

#' @rdname latents-predict
#' @importFrom stats predict
#' @export
predict.multilpa <- function(object, newdata = NULL,
                             type = c("class", "posterior", "density"), ...) {
  # A bad `type` raised an unclassed match.arg() error, and a misnamed
  # argument (`data =` for `newdata =`) fell into `...` and returned the
  # fitted rows' predictions without a word (audit 2026-11-01).
  type <- .latents_match_arg(type, c("class", "posterior", "density"), "type")
  .latents_warn_unused_arguments(list(...), "predict()",
                                 "It takes `newdata` and `type`.")
  prepared <- if (is.null(newdata)) .multilpa_training_rows(object) else
    .multilpa_prediction_rows(object, newdata)
  parameters <- .multilpa_prediction_parameters(object, prepared)
  if (identical(type, "density")) {
    return(data.frame(row = prepared$rows,
                      log_density = .multilpa_row_log_density(
                        prepared, parameters)))
  }
  expectation <- .multilpa_expectation(prepared$x, prepared$group_index,
                                       parameters, prepared$codes,
                                       extra = prepared$extra)
  .latents_relabel(.multilpa_prediction_table(object, prepared, expectation,
                                              posteriors = identical(type, "posterior")),
                   object)
}

#' The fitted parameters the E-step takes for prepared rows
#' @param object A `multilpa` fit.
#' @param prepared The rows, from `.multilpa_training_rows()` or
#'   `.multilpa_prediction_rows()`.
#' @return The parameter list of `.multilpa_expectation()`.
#' @noRd
.multilpa_prediction_parameters <- function(object, prepared) {
  parameters <- object[intersect(c("means", "variances", "covariances",
                                   "profile_probabilities",
                                   "group_probabilities",
                                   "response_probabilities", "ordinal_intercepts",
                                   "ordinal_locations", "count_means",
                                   "count_dispersion", "count_inflation",
                                   "censored_means", "censored_variances",
                                   "direct_effects", "categorical_effects",
                                   "location_effects"),
                                 names(object))]
  if (isTRUE(object$noise)) {
    # The fit reports the noise share apart from the Gaussian profiles' shares
    # (together they sum to one); the E-step takes it as a last column.
    parameters$profile_probabilities <- cbind(parameters$profile_probabilities,
                                              noise = object$noise_probability)
    observed <- rowSums(!is.na(prepared$x))
    if (any(observed > 0L & observed < ncol(prepared$x))) {
      stop(errorCondition(paste(
        "Prediction with a noise component requires complete indicators or",
        "a row with every indicator missing. The fitted hypervolume does not",
        "define marginal noise densities for partially observed rows."),
        class = "latents_unsupported_noise", call = NULL))
    }
    # Integrating every indicator out gives density one for every component,
    # including noise; the full-space density is not an empty row's density.
    parameters$noise_log_density <- ifelse(observed == 0L, 0,
                                           -log(object$hypervolume))
  }
  parameters
}

#' @noRd
#' @export
predict.multilpa_covariates <-function(object, ...) {
  stop(errorCondition(paste(
    "predict() is not implemented for membership-covariate models yet: a new",
    "row's class probabilities depend on its covariates through the",
    "membership regression. The fitted rows' posteriors are",
    "get_results(x, \"posteriors\")."),
    class = "latents_unsupported_prediction", call = NULL))
}

#' @noRd
#' @export
predict.multilpa_transitions <-function(object, ...) {
  stop(errorCondition(paste(
    "predict() is not implemented for latent transition models yet: a row's",
    "class depends on the rest of its sequence. The fitted rows' posteriors",
    "are get_results(x, \"posteriors\")."),
    class = "latents_unsupported_prediction", call = NULL))
}

#' @noRd
#' @export
predict.multilpa_lta <- function(object, ...) {
  stop(errorCondition(paste(
    "predict() is not implemented for latent transition models yet: a row's",
    "class depends on the rest of its sequence. The fitted rows' posteriors",
    "are in get_results(x, \"assignments\")."),
    class = "latents_unsupported_prediction", call = NULL))
}

#' The fitted rows, prepared as the fit prepared them
#' @noRd
.multilpa_training_rows <- function(object) {
  prepared <- .multilpa_prediction_rows(object, .multilpa_fit_data(object),
                            contributing = if (is.null(object$sampling_weights)) NULL else
                              unname(object$sampling_weights)[object$group_index] > 0)
  prepared$informative <- .multilpa_reported_rows(object)
  prepared
}

#' The data frame a fit was made from, as it was handed in
#' @noRd
.multilpa_fit_data <- function(object) {
  data <- get_results(object, "data")
  if (!is.null(object$id) && !isTRUE(object$single_level) &&
      !object$id %in% names(data)) {
    data[[object$id]] <- object$group_values
  }
  data
}

#' Prepare new rows as the fit prepared its own
#'
#' @param object A `multilpa` fit.
#' @param newdata A data frame.
#' @param contributing Optional training-row mask; excluded training values may
#'   lack a modeled categorical response. New-data prediction checks every row.
#' @return A list of the continuous matrix `x`, categorical `codes` (or
#'   `NULL`), `group_index`, the group labels `groups`, and `rows`.
#' @noRd
.multilpa_prediction_rows <- function(object, newdata, contributing = NULL) {
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (!is.data.frame(newdata)) bad_data("`newdata` must be a data frame.")
  if (!is.null(object$local_dependence)) {
    newdata <- .latents_join_pairs(newdata, object$local_dependence, rebuild_existing = TRUE)
  }
  categorical <- object$categorical %||% character()
  continuous <- .multilpa_continuous_names(object)
  two_level <- !isTRUE(object$single_level) && !is.null(object$id)
  needed <- c(object$vars, if (two_level) object$id)
  absent <- setdiff(needed, names(newdata))
  if (length(absent) > 0L) {
    bad_data(sprintf("`newdata` lacks the column%s %s the fit uses.",
                     if (length(absent) > 1L) "s" else "",
                     paste(sprintf("`%s`", absent), collapse = ", ")))
  }
  n <- nrow(newdata)
  if (n == 0L) bad_data("`newdata` has no rows.")
  checked <- contributing %||% rep(TRUE, n)
  if (!all(vapply(newdata[continuous], function(value) {
    is.numeric(value) && is.null(dim(value))
  }, logical(1)))) {
    bad_data("Every continuous indicator in `newdata` must be a numeric vector.")
  }
  # A zero-column frame converts to a logical matrix; the E-step needs double.
  x <- matrix(as.numeric(as.matrix(newdata[continuous])), nrow = n,
              ncol = length(continuous), dimnames = list(NULL, continuous))
  codes <- if (length(categorical) == 0L) NULL else {
    matrix(vapply(categorical, function(indicator) {
      value <- newdata[[indicator]]
      code <- match(as.character(value), object$categorical_levels[[indicator]])
      # A half-observed pair row ("a::", ":::b") is a set of joint categories,
      # recorded by `.multilpa_attach_partial()` below, not an unseen one.
      paired <- indicator %in% object$local_dependence$name[
        object$local_dependence$kind == "categorical"]
      half <- paired & !is.na(value) & .latents_partial_levels(c(
        object$categorical_levels[[indicator]], as.character(value)))[
          -seq_along(object$categorical_levels[[indicator]])]
      unseen <- !is.na(value) & is.na(code) & !half & checked
      if (any(unseen)) {
        bad_data(sprintf(paste(
          "`%s` has the categor%s %s, which the fit never saw, so it has no",
          "estimated probability."), indicator,
          if (length(unique(value[unseen])) > 1L) "ies" else "y",
          paste(sprintf("`%s`", unique(as.character(value[unseen]))),
                collapse = ", ")))
      }
      code
    }, integer(n)), nrow = n, dimnames = list(NULL, categorical))
  }
  if (!is.null(codes)) {
    codes <- .multilpa_attach_partial(codes, newdata[categorical],
                                      object$categorical_levels[categorical])
  }
  # A training row of weight zero may hold an ordinal value, or a missing
  # one, that the fit never modelled: it is coded NA and not checked.
  extra <- .latents_prepare_extra_like(object, newdata, contributing = contributing)
  extra_values <- .latents_extra_matrix(extra)
  # Use the supplied indicator values: a half-observed joined categorical
  # pair has an NA code but still contributes an observed response.
  informative <- checked & (isFALSE(object$drop_empty) |
    rowSums(!is.na(newdata[object$vars])) > 0L)
  if (identical(object$missing %||% "error", "error") &&
      (anyNA(x[checked, , drop = FALSE]) || (!is.null(codes) && anyNA(codes[checked, , drop = FALSE])) ||
       (!is.null(extra_values) && anyNA(extra_values[checked, , drop = FALSE])))) {
    bad_data(paste(
      "`newdata` has missing indicator values, and the fit was made with",
      "`missing = \"error\"`. Refit with `missing = \"fiml\"` to classify",
      "incomplete rows."))
  }
  if (any(is.infinite(x))) bad_data("`newdata` has non-finite indicator values.")
  groups <- if (two_level) newdata[[object$id]] else seq_len(n)
  if (two_level && anyNA(groups)) bad_data("The `id` column has missing values.")
  group_levels <- unique(groups)
  group_index <- match(groups, group_levels)
  carrying <- if (is.null(contributing)) NULL else
    tabulate(group_index[checked], length(group_levels)) > 0L
  centering <- object$centering %||% "none"
  scaling <- object$scaling %||% "none"
  # Grand offsets and scales are the fit's own; person ones belong to each
  # unit, so the units in `newdata` are centred and scaled on themselves.
  # A fit with no continuous indicator was neither centred nor scaled.
  if (ncol(x) == 0L) {
    centering <- "none"
    scaling <- "none"
  }
  if (identical(centering, "grand")) {
    x <- sweep(x, 2L, object$centering_offsets[1L, continuous], "-")
  } else if (identical(centering, "person")) {
    x <- .multilpa_center_indicators(x, group_index, length(group_levels),
                                     "person", carrying = carrying)$x
  }
  if (identical(scaling, "grand")) {
    x <- sweep(x, 2L, object$scaling_factors[1L, continuous], "/")
  } else if (identical(scaling, "person")) {
    scales <- .multilpa_indicator_scales(x, group_index, length(group_levels),
                                         "person", carrying = carrying)
    x <- x / scales[group_index, , drop = FALSE]
  }
  list(x = x, codes = codes, extra = extra, group_index = group_index,
       groups = groups, rows = seq_len(n), two_level = two_level,
       informative = informative)
}

#' Log density of each row under the fitted mixture
#'
#' Marginal over the group classes: the profile shares are the group classes'
#' shares averaged with the group-class probabilities, which is the density
#' of a row from a group not yet seen.
#' @noRd
.multilpa_row_log_density <- function(prepared, parameters) {
  shares <- drop(parameters$group_probabilities %*%
                   parameters$profile_probabilities)
  single <- parameters
  single$profile_probabilities <- matrix(shares, nrow = 1L)
  single$group_probabilities <- 1
  expectation <- .multilpa_expectation(prepared$x,
                                       seq_len(nrow(prepared$x)), single,
                                       prepared$codes, extra = prepared$extra)
  expectation$group_log_likelihood
}

#' Tidy prediction table
#' @noRd
.multilpa_prediction_table <- function(object, prepared, expectation,
                                       posteriors) {
  posterior <- expectation$subject_posteriors
  noisy <- isTRUE(object$noise)
  modal <- max.col(posterior, ties.method = "first")
  n_profiles <- object$n_profiles
  table <- data.frame(row = prepared$rows)
  if (prepared$two_level) table[[object$id]] <- prepared$groups
  table$profile <- ifelse(noisy & modal == ncol(posterior), 0L, modal)
  table$posterior <- posterior[cbind(seq_len(nrow(posterior)), modal)]
  if (prepared$two_level && object$n_group_classes > 1L) {
    group_modal <- max.col(expectation$group_posteriors, ties.method = "first")
    table$group_class <- group_modal[prepared$group_index]
    table$group_posterior <- expectation$group_posteriors[
      cbind(prepared$group_index, table$group_class)]
    informative_groups <- rowsum(as.integer(prepared$informative),
                                  prepared$group_index, reorder = TRUE)[, 1L] > 0L
    excluded_groups <- !informative_groups[prepared$group_index]
    table$group_class[excluded_groups] <- NA_integer_
    table$group_posterior[excluded_groups] <- NA_real_
  }
  if (posteriors) {
    columns <- paste0("probability_profile_", seq_len(n_profiles))
    if (noisy) columns <- c(columns, "probability_noise")
    probability <- as.data.frame(posterior)
    names(probability) <- columns
    table <- cbind(table, probability)
  }
  excluded <- !prepared$informative
  table$profile[excluded] <- NA_integer_
  table$posterior[excluded] <- NA_real_
  if (posteriors) table[excluded, columns] <- NA_real_
  table
}
