# predict() on new data for membership-covariate fits and latent transition
# fits.
#
# A membership-covariate fit classifies a new row with the prior class
# probabilities its own covariates give (the multinomial logit of the fit)
# times the measurement density of its indicators. A latent transition fit
# classifies each occasion of a new sequence with the filtered probabilities
# (Rabiner 1989): the probability of each profile given the sequence's data
# up to and including that occasion, as a classification of incoming data
# would use; `get_filtered()` is the same table for the fitted sequences.

#' @noRd
#' @export
predict.multilpa_covariates <- function(object, newdata = NULL,
                                        type = c("class", "posterior"), ...) {
  type <- .latents_match_arg(type, c("class", "posterior"), "type")
  .latents_warn_unused_arguments(list(...), "predict()",
                                 "It takes `newdata` and `type`.")
  fitted_rows <- is.null(newdata)
  if (fitted_rows) newdata <- .multilpa_cov_stored_data(object)
  prepared <- .multilpa_prediction_rows(
    object, newdata,
    contributing = if (fitted_rows && !is.null(object$sampling_weights))
      unname(object$sampling_weights)[object$group_index] > 0 else NULL)
  if (fitted_rows) prepared$informative <- .multilpa_reported_rows(object)
  designs <- .predict_membership_designs(object, newdata, prepared$group_index)
  parameters <- object[intersect(c("means", "variances", "covariances",
                                   "response_probabilities", "ordinal_intercepts",
                                   "ordinal_locations", "count_means",
                                   "count_dispersion", "count_inflation",
                                   "censored_means", "censored_variances",
                                   "direct_effects", "categorical_effects",
                                   "location_effects"),
                                 names(object))]
  expectation <- .multilpa_cov_expectation(
    prepared$x, prepared$group_index, parameters, designs$profile_design,
    designs$group_design, object$profile_coefficients, object$group_coefficients,
    codes = prepared$codes, extra = prepared$extra)
  .latents_relabel(.multilpa_prediction_table(object, prepared, expectation,
                                              posteriors = identical(type, "posterior")),
                   object)
}

#' The membership designs of new rows, laid out as the fit laid out its own
#'
#' @param object A `multilpa_covariates` fit.
#' @param newdata A data frame holding the fit's membership covariates.
#' @param group_index Group of each row of `newdata`, `1..G` in order of first
#'   appearance.
#' @return A list with `profile_design` (one rows-by-terms matrix per group
#'   class: the group-class indicators, then the profile covariates, masked by
#'   group class under `profile_slopes = "group_class"`) and `group_design`
#'   (groups by terms: an intercept and the group covariates of each group's
#'   first row).
#' @noRd
.predict_membership_designs <- function(object, newdata, group_index) {
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  covariates <- unique(c(object$profile_covariates, object$group_covariates))
  absent <- setdiff(covariates, names(newdata))
  if (length(absent) > 0L) {
    bad_data(sprintf(
      "`newdata` lacks the membership covariate%s %s the fit uses.",
      if (length(absent) > 1L) "s" else "",
      paste(sprintf("`%s`", absent), collapse = ", ")))
  }
  usable <- vapply(newdata[covariates], function(column) {
    is.numeric(column) && is.null(dim(column)) && all(is.finite(column))
  }, logical(1))
  if (!all(usable)) {
    bad_data(sprintf(paste(
      "Every membership covariate in `newdata` must be a numeric vector",
      "without missing or infinite values; %s is not."),
      paste(sprintf("`%s`", covariates[!usable]), collapse = ", ")))
  }
  n_group_classes <- object$n_group_classes
  first_rows <- match(seq_len(max(group_index)), group_index)
  group_block <- as.matrix(newdata[object$group_covariates])
  # A group covariate describes the group: one value per group.
  if (ncol(group_block) > 0L &&
      !isTRUE(all.equal(group_block, group_block[first_rows[group_index], , drop = FALSE],
                        check.attributes = FALSE, tolerance = 0))) {
    bad_data("A group covariate in `newdata` varies within a group.")
  }
  z <- as.matrix(newdata[object$profile_covariates])
  profile_design <- lapply(seq_len(n_group_classes), function(group_class) {
    indicators <- matrix(as.numeric(seq_len(n_group_classes) == group_class),
                         nrow(newdata), n_group_classes, byrow = TRUE)
    slopes <- if (identical(object$profile_slopes, "group_class")) {
      do.call(cbind, lapply(seq_len(n_group_classes), function(block) {
        z * as.numeric(block == group_class)
      }))
    } else z
    unname(cbind(indicators, slopes))
  })
  stopifnot("the new profile design has the fit's terms" =
              ncol(profile_design[[1L]]) == nrow(object$profile_coefficients))
  list(profile_design = profile_design,
       group_design = unname(cbind(1, group_block[first_rows, , drop = FALSE])))
}

#' @noRd
#' @export
predict.multilpa_transitions <- function(object, newdata = NULL,
                                         type = c("class", "posterior"), ...) {
  type <- .latents_match_arg(type, c("class", "posterior"), "type")
  .latents_warn_unused_arguments(list(...), "predict()",
                                 "It takes `newdata` and `type`.")
  if (inherits(object, "multilpa_known_transitions")) {
    stop(errorCondition(paste(
      "predict() is not implemented for latent transition models with known",
      "classes yet. The fitted rows' filtered probabilities are",
      "get_filtered(x)."),
      class = "latents_unsupported_prediction", call = NULL))
  }
  chain_fit <- if (is.null(newdata)) object else .predict_transition_fit(object, newdata)
  filtered <- .predict_filtered_rows(chain_fit)
  modal <- max.col(filtered, ties.method = "first")
  table <- data.frame(row = seq_len(nrow(filtered)))
  table[[object$id]] <- chain_fit$group_values[chain_fit$group_index]
  table[[object$time]] <- chain_fit$time_values
  table$profile <- modal
  table$posterior <- filtered[cbind(seq_len(nrow(filtered)), modal)]
  if (identical(type, "posterior")) {
    probability <- as.data.frame(filtered)
    names(probability) <- paste0("probability_profile_", seq_len(ncol(filtered)))
    table <- cbind(table, probability)
  }
  attr(table, "latents_data_columns") <- c(object$id, object$time)
  .latents_relabel(table, object)
}

#' A transition fit's parameters on the sequences of new data
#'
#' @param object A `multilpa_transitions` fit.
#' @param newdata A data frame with the fit's indicators, `id` and `time`.
#' @return `object`, its data fields (`indicator_data`, `categorical_data`,
#'   `group_index`, `group_values`, `time_values`, `n_groups`) replaced by
#'   those of `newdata`, for `.lta_chain()`.
#' @noRd
.predict_transition_fit <- function(object, newdata) {
  bad_data <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (!is.data.frame(newdata)) bad_data("`newdata` must be a data frame.")
  if (!object$time %in% names(newdata)) {
    bad_data(sprintf("`newdata` lacks the time column `%s` the fit uses.",
                     object$time))
  }
  prepared <- .multilpa_prediction_rows(object, newdata)
  time_values <- newdata[[object$time]]
  if (anyNA(time_values)) bad_data("The `time` column has missing values.")
  if (anyDuplicated(data.frame(prepared$group_index, time_values)) > 0L) {
    bad_data("`newdata` has more than one row for a unit and occasion.")
  }
  object$indicator_data <- prepared$x
  object$categorical_data <- prepared$codes
  object$group_index <- prepared$group_index
  object$group_values <- unique(prepared$groups)
  object$time_values <- time_values
  object$n_groups <- max(prepared$group_index)
  object
}

#' Filtered profile probabilities, one row per row of the chain's data
#'
#' @param fit A transition fit (its data fields may be those of new data).
#' @return A rows-by-profiles matrix: the probability of each profile at the
#'   row's occasion given the unit's data up to and including it.
#' @noRd
.predict_filtered_rows <- function(fit) {
  chain <- .lta_chain(fit)
  forward <- .lta_forward_terms(chain)
  slot <- chain$layout$slot
  n_profiles <- chain$n_profiles
  filtered <- matrix(NA_real_, length(chain$group_index), n_profiles)
  # The joint of group class and state given the data so far, normalised
  # over both and summed over the classes, as `.lta_filtered_table()` does.
  states <- rep(chain$profile_of_state, length(forward$alpha))
  invisible(lapply(seq_len(chain$layout$n_occasions), function(t) {
    present <- which(!is.na(slot[, t]))
    if (length(present) == 0L) return(NULL)
    joint <- do.call(cbind, lapply(seq_along(forward$alpha), function(h) {
      forward$alpha[[h]][[t]][present, , drop = FALSE] + chain$log_prior[present, h]
    }))
    joint <- exp(joint - .latents_log_sum_exp(joint))
    filtered[slot[present, t], ] <<- vapply(seq_len(n_profiles), function(k) {
      rowSums(joint[, states == k, drop = FALSE])
    }, numeric(length(present)))
    NULL
  }))
  stopifnot("every row has filtered probabilities" = !anyNA(filtered))
  filtered
}
