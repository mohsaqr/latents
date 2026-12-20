# Replicate weights (survey::svrepdesign()). Mplus 9.1.1 takes REPWEIGHTS
# outside mixture models only ("Analysis with replicate weights is not allowed
# with TYPE=MIXTURE"), so the survey package is the reference.
#
# A replicate design gives, beside the full-sample weight, R columns of
# weights, each the weights of a perturbed sample (a half sample, a sample
# without one unit, a bootstrap sample). The model is fitted under each, and
# the covariance of the estimates is
#
#   V = sum_r scale_r (theta_r - theta)(theta_r - theta)'
#
# with theta the full-sample estimates and scale_r the constant of the
# replication method (Wolter 2007, ch. 3-4; Lumley 2010, sec. 2.3;
# Asparouhov & Muthen 2010, "Resampling methods in Mplus for complex survey
# data"). The classes of a replicate fit are matched to the fit's before the
# deviations are taken.

#' Check the replicate-weight arguments before a fit is made
#' @param replicate_weights,replicate_scale The arguments as given.
#' @param data The data frame.
#' @param strata,fpc,weights The fit's other design arguments, evaluated.
#' @return `NULL`, invisibly; raises `latents_bad_argument`.
#' @noRd
.latents_check_replicate_call <- function(replicate_weights, replicate_scale, data,
                                          strata, fpc, weights) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!is.character(replicate_weights) || length(replicate_weights) < 2L ||
      anyNA(replicate_weights) || anyDuplicated(replicate_weights) > 0L ||
      !all(replicate_weights %in% names(data))) {
    bad(paste("`replicate_weights` must name two or more columns of `data`, one",
              "set of sampling weights per replicate."))
  }
  if (!is.numeric(replicate_scale) || !length(replicate_scale) %in%
      c(1L, length(replicate_weights)) || any(!is.finite(replicate_scale)) ||
      any(replicate_scale <= 0)) {
    bad(paste(
      "`replicate_scale` must be given with `replicate_weights`: one positive",
      "number, or one per replicate, multiplying each replicate's squared",
      "deviation (1 / R for balanced repeated replication, (R - 1) / R for the",
      "delete-one jackknife; see ?multilpa)."))
  }
  if (is.null(weights)) {
    bad(paste("`replicate_weights` are perturbed copies of the full-sample",
              "weights; name those in `weights`."))
  }
  if (!is.null(strata) || !is.null(fpc)) {
    bad(paste("`replicate_weights` carry the sampling design; `strata` and `fpc`",
              "are not given with them."))
  }
  invisible(NULL)
}

#' Fit the replicates and attach them to the fit's design
#' @param fit The full-sample fit, with its `design`.
#' @param replicate_weights,replicate_scale The arguments, checked.
#' @param refit A function of one replicate's column name returning its fit.
#' @return The design, with `replicate_weights`, `replicate_scale` (one per
#'   replicate) and `replicates` (replicates by natural coefficients, the
#'   classes matched to the fit's); raises `latents_replicate_failed`.
#' @noRd
.latents_replicate_design <- function(fit, replicate_weights, replicate_scale, refit) {
  failed <- function(column, reason) {
    stop(errorCondition(sprintf(
      "The fit under the replicate weights `%s` %s; no replicate variance is formed.",
      column, reason), class = "latents_replicate_failed", call = NULL))
  }
  reference <- .multilpa_coefficients(fit, "natural")
  stopifnot("the coefficients of a fit have distinct names" =
              anyDuplicated(names(reference)) == 0L)
  estimates <- vapply(replicate_weights, \(column) {
    replicate <- tryCatch(refit(column), error = \(condition) {
      failed(column, sprintf("failed (%s)", conditionMessage(condition)))
    })
    if (!isTRUE(replicate$converged)) failed(column, "did not converge")
    values <- .multilpa_coefficients(.multilpa_align_labels(replicate, fit), "natural")
    if (!setequal(names(values), names(reference))) {
      failed(column, "has other parameters than the fit (a category without weight)")
    }
    unname(values[names(reference)])
  }, numeric(length(reference)))
  design <- fit[["design"]]
  design$replicate_weights <- replicate_weights
  design$replicate_scale <- rep_len(replicate_scale, length(replicate_weights))
  design$replicates <- structure(t(estimates), dimnames = list(replicate_weights,
                                                              names(reference)))
  design
}

#' Whether a fit carries replicate estimates
#' @param fit Any fit of the package.
#' @return `TRUE` or `FALSE`.
#' @noRd
.latents_has_replicates <- function(fit) {
  !is.null(.latents_fit_design(fit)$replicates)
}

#' The replicate covariance of a fit's natural coefficients
#' @param fit A fit with replicate estimates.
#' @return The covariance matrix, named by coefficient.
#' @noRd
.latents_replicate_covariance <- function(fit) {
  design <- .latents_fit_design(fit)
  point <- .multilpa_coefficients(fit, "natural")[colnames(design$replicates)]
  deviations <- sweep(design$replicates, 2L, point, "-")
  crossprod(deviations * sqrt(design$replicate_scale))
}

#' parameter_inference() of a fit with replicate weights
#'
#' The table of the Wald path, its standard errors from the replicate
#' covariance and its tests and intervals normal.
#' @param x The fit.
#' @param level Confidence level.
#' @param adjust The adjustment of the p-values.
#' @return A data frame, one row per free natural coefficient, with the
#'   attributes `covariance`, `level`, `method` (`"wald"`), `vcov_type`
#'   (`"replicate"`) and `replicates`.
#' @noRd
.latents_replicate_inference <- function(x, level, adjust) {
  free <- .multilpa_free_index(x, "natural")
  if (.latents_has_constraints(x)) {
    free <- setdiff(free, .latents_constraint_held_natural(x))
  }
  point <- .multilpa_coefficients(x, "natural")[free]
  covariance <- .latents_replicate_covariance(x)[names(point), names(point), drop = FALSE]
  error <- sqrt(diag(covariance))
  critical <- stats::qnorm((1 + level) / 2)
  statistic <- rep(NA_real_, length(point))
  testable <- is.finite(error) & error > 0
  statistic[testable] <- unname(point[testable] / error[testable])
  result <- data.frame(
    .multilpa_coefficient_labels(x, "natural")[free, , drop = FALSE],
    estimate = unname(point), standard_error = unname(error),
    statistic = statistic, p_value = 2 * stats::pnorm(-abs(statistic)),
    row.names = NULL, stringsAsFactors = FALSE)
  # Intervals and tests as the Wald table forms them: on the scale each
  # parameter is bounded on, and no test of a variance or a probability
  # against zero (R/inference.R).
  continuous <- .multilpa_continuous_names(x)
  bounds <- .multilpa_wald_bounds(
    result$estimate, result$standard_error,
    .multilpa_interval_kind(result$parameter, result$term, continuous), critical)
  result$conf_low <- bounds$low
  result$conf_high <- bounds$high
  bounded <- result$parameter %in% c("variance", "probability", "response",
                                      "count_mean", "count_dispersion",
                                      "count_inflation", "censored_variance") |
    (result$parameter == "covariance" &
       result$term %in% .latents_term(continuous, continuous))
  result$statistic[bounded] <- NA_real_
  result$p_value[bounded] <- NA_real_
  result <- .multilpa_adjust_p(result, adjust)
  attributes(result) <- c(attributes(result), list(
    covariance = covariance, level = level, method = "wald", vcov_type = "replicate",
    replicates = .latents_fit_design(x)$replicates[, names(point), drop = FALSE]))
  result
}
