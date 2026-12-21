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
#' @param estimates A function of a replicate's fit and the full-sample fit
#'   returning the replicate's estimates, its classes matched to the fit's
#'   and named as the fit's own (`estimates(fit, fit)`). The natural
#'   coefficients of a profile model by default.
#' @param slot The element of the fit holding its `latents_survey_design`.
#' @return The design, with `replicate_weights`, `replicate_scale` (one per
#'   replicate) and `replicates` (replicates by coefficients, the
#'   classes matched to the fit's); raises `latents_replicate_failed`.
#' @noRd
.latents_replicate_design <- function(fit, replicate_weights, replicate_scale, refit,
                                      estimates = .multilpa_replicate_estimates,
                                      slot = "design") {
  failed <- function(column, reason) {
    stop(errorCondition(sprintf(
      "The fit under the replicate weights `%s` %s; no replicate variance is formed.",
      column, reason), class = "latents_replicate_failed", call = NULL))
  }
  reference <- estimates(fit, fit)
  stopifnot("the coefficients of a fit have distinct names" =
              !is.null(names(reference)) && anyDuplicated(names(reference)) == 0L)
  drawn <- lapply(replicate_weights, \(column) {
    replicate <- tryCatch(refit(column), error = \(condition) {
      failed(column, sprintf("failed (%s)", conditionMessage(condition)))
    })
    if (!isTRUE(replicate$converged)) failed(column, "did not converge")
    values <- tryCatch(estimates(replicate, fit), error = \(condition) {
      failed(column, sprintf("could not be matched to the fit (%s)",
                             conditionMessage(condition)))
    })
    other <- attr(values, "unconstrained")
    if (!setequal(names(values), names(reference)) ||
        !setequal(names(other), names(attr(reference, "unconstrained")))) {
      failed(column, "has other parameters than the fit (a category without weight)")
    }
    list(values = unname(values[names(reference)]),
         unconstrained = unname(other[names(attr(reference, "unconstrained"))]))
  })
  bind <- function(element, names) {
    structure(do.call(rbind, lapply(drawn, `[[`, element)),
              dimnames = list(replicate_weights, names))
  }
  design <- fit[[slot]]
  stopifnot("the fit carries its sampling design" =
              inherits(design, "latents_survey_design"))
  design$replicate_weights <- replicate_weights
  design$replicate_scale <- rep_len(replicate_scale, length(replicate_weights))
  design$replicates <- bind("values", names(reference))
  # The same replicates on the estimation scale, where a fit has one beside
  # its natural parameters (a profile model).
  if (!is.null(attr(reference, "unconstrained"))) {
    design$replicates_unconstrained <- bind("unconstrained",
                                            names(attr(reference, "unconstrained")))
  }
  design
}

#' The coefficients of a profile model's replicate
#' @param replicate The fit under one set of replicate weights.
#' @param fit The full-sample fit.
#' @return The replicate's natural coefficients in the fit's labels, with
#'   the attribute `unconstrained`: the same on the estimation scale, `NULL`
#'   for a model whose estimation scale is not a vector of named
#'   coordinates (vcov() then says that it has the natural scale only).
#' @noRd
.multilpa_replicate_estimates <- function(replicate, fit) {
  aligned <- .multilpa_align_labels(replicate, fit)
  unconstrained <- tryCatch(.multilpa_coefficients(aligned, "unconstrained"),
                            error = \(condition) NULL)
  if (is.null(names(unconstrained)) || anyDuplicated(names(unconstrained)) > 0L) {
    unconstrained <- NULL
  }
  structure(.multilpa_coefficients(aligned, "natural"), unconstrained = unconstrained)
}

#' Refit under replicate weights without repeating the fit's notices
#'
#' A replicate is judged from its fit (converged, the same parameters), so
#' the warnings and messages of its starts, which the full-sample fit has
#' already given once, are not repeated once per replicate.
#' @param expression The refit.
#' @return Its value.
#' @noRd
.latents_replicate_quietly <- function(expression) {
  withCallingHandlers(expression,
                      warning = \(condition) invokeRestart("muffleWarning"),
                      message = \(condition) invokeRestart("muffleMessage"))
}

#' The replicate covariance of estimates
#' @param replicates Replicates by coefficients.
#' @param point The full-sample estimates, named as the columns.
#' @param scale One constant per replicate.
#' @return `sum_r scale_r (theta_r - theta)(theta_r - theta)'`.
#' @noRd
.latents_replicate_cross <- function(replicates, point, scale) {
  stopifnot("one estimate per replicated coefficient" =
              identical(names(point), colnames(replicates)),
            "one constant per replicate" = length(scale) == nrow(replicates))
  deviations <- sweep(replicates, 2L, point, "-")
  covariance <- crossprod(deviations * sqrt(scale))
  dimnames(covariance) <- list(names(point), names(point))
  covariance
}

#' Refuse what replicate weights do not support
#' @param what The option, as the caller should read it.
#' @return Never returns; raises `latents_bad_argument`.
#' @noRd
.latents_refuse_replicates <- function(what) {
  stop(errorCondition(sprintf(paste(
    "`replicate_weights` refit the model under every set of weights and match",
    "each refit's classes to the fit's, which is not supported with %s."), what),
    class = "latents_bad_argument", call = NULL))
}

#' The arguments of a call that replicate weights refuse
#' @param call,caller The verb's matched call and its caller's frame.
#' @param refused Named character vector: argument names and how to name
#'   them in the refusal.
#' @return `NULL`, invisibly; raises `latents_bad_argument` for the first
#'   refused argument whose value is not `NULL`, `FALSE`, `"none"` or empty.
#' @noRd
.latents_replicate_refuse_arguments <- function(call, caller, refused) {
  given <- Filter(\(name) {
    value <- eval(call[[name]], caller)
    length(value) > 0L && !identical(value, FALSE) && !identical(value, "none")
  }, names(refused))
  if (length(given) > 0L) .latents_refuse_replicates(refused[[given[[1L]]]])
  invisible(NULL)
}

#' Refuse a covariance other than the replicate one
#' @param fit A fit with replicate estimates.
#' @param vcov_type The requested type; `NULL` when left out.
#' @return `NULL`, invisibly; raises `latents_bad_argument` for a type other
#'   than `"robust"` (the design-based covariance, which the replicates give)
#'   or `"replicate"`.
#' @noRd
.latents_replicate_vcov_type <- function(fit, vcov_type = NULL) {
  if (is.null(vcov_type) || (is.character(vcov_type) && length(vcov_type) == 1L &&
                             vcov_type %in% c("robust", "replicate"))) {
    return(invisible(NULL))
  }
  stop(errorCondition(sprintf(paste(
    "This fit was made with `replicate_weights`: its covariance is the",
    "replicate covariance, and `%s` is not formed. Leave the covariance type",
    "at its default."), paste(deparse(vcov_type), collapse = " ")),
    class = "latents_bad_argument", call = NULL))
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
  # The estimation scale: the replicates' own covariance there, over the
  # coordinates the fit estimates freely. A fit with fixed or equal
  # parameters is estimated in another chart and has none.
  design <- .latents_fit_design(x)
  unconstrained <- if (!is.null(design$replicates_unconstrained) &&
                       !.latents_has_constraints(x)) {
    estimated <- .multilpa_coefficients(x, "unconstrained")[
      .multilpa_free_index(x, "unconstrained")]
    .latents_replicate_cross(
      design$replicates_unconstrained[, names(estimated), drop = FALSE], estimated,
      design$replicate_scale)
  }
  attributes(result) <- c(attributes(result), list(
    covariance = covariance, covariance_unconstrained = unconstrained, level = level,
    method = "wald", vcov_type = "replicate",
    replicates = design$replicates[, names(point), drop = FALSE]))
  result
}
