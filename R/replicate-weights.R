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
    # The fit is offered to the engine as the replicate's starting point
    # (`.latents_replicate_offer()`): one start from the full-sample
    # estimates, continued to convergence.
    started <- tryCatch(.latents_replicate_refit(fit, refit, column), error = \(condition) {
      failed(column, sprintf("failed (%s)", conditionMessage(condition)))
    })
    replicate <- started$fit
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
         unconstrained = unname(other[names(attr(reference, "unconstrained"))]),
         warm = started$warm, agreement = attr(values, "agreement") %||% NA_real_)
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
  # How the replicates were started: from the full-sample estimates, or with
  # the starts of the fit where its engine cannot be started from estimates.
  design$replicate_start <- stats::setNames(
    ifelse(vapply(drawn, `[[`, logical(1), "warm"), "estimates", "starts"), replicate_weights)
  # How far a replicate classifies the units as the fit does: the mean
  # overlap of their posterior class probabilities.
  design$replicate_agreement <- stats::setNames(
    vapply(drawn, `[[`, numeric(1), "agreement"), replicate_weights)
  far <- .latents_replicate_far(unname(design$replicate_agreement))
  design$replicates_far <- replicate_weights[far]
  if (any(far)) {
    warning(warningCondition(sprintf(paste(
      "%d of %d replicates ended far from the full-sample fit (%s): their",
      "posterior class probabilities of the units overlap the fit's by less",
      "than 0.85 on average. That is a switch of class labels or another",
      "maximum of the likelihood, and their deviations are in the replicate",
      "covariance, which is then too large; see `replicates` and",
      "`replicate_agreement` in the fit's design."),
      sum(far), length(far), .latents_some(replicate_weights[far])),
      class = "latents_replicate_far", call = NULL))
  }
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
  structure(.multilpa_coefficients(aligned, "natural"), unconstrained = unconstrained,
            agreement = .latents_posterior_overlap(fit$subject_posteriors,
                                                   aligned$subject_posteriors))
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

# The full-sample fit, while one of its replicates is being fitted: the one
# channel from `.latents_replicate_design()` to the engines' starts. No user
# argument carries it, and outside a replicate's fit it is empty.
.latents_replicate_state <- new.env(parent = emptyenv())

#' Fit one replicate, offering the full-sample fit as its starting point
#' @param fit The full-sample fit.
#' @param refit A function of the replicate's column name returning its fit.
#' @param column The column of replicate weights.
#' @return A list: `fit`, the replicate's fit, and `warm`, whether its engine
#'   started it from the full-sample estimates (and that start converged).
#' @noRd
.latents_replicate_refit <- function(fit, refit, column) {
  .latents_replicate_state$fit <- fit
  .latents_replicate_state$taken <- FALSE
  on.exit({
    .latents_replicate_state$fit <- NULL
    .latents_replicate_state$taken <- FALSE
  }, add = TRUE)
  replicate <- refit(column)
  warm <- isTRUE(.latents_replicate_state$taken)
  # One start can stop short where several would not (a search that ends
  # without its convergence test met): the replicate is then fitted with the
  # starts of the fit, as a model that takes no start from estimates is.
  if (warm && !isTRUE(replicate$converged)) {
    .latents_replicate_state$fit <- NULL
    replicate <- refit(column)
    warm <- FALSE
  }
  list(fit = replicate, warm = warm)
}

#' The full-sample fit a replicate may start from
#'
#' An engine asks for it where it builds its starts, and calls
#' `.latents_replicate_taken()` once it has made its one start from the fit:
#' a fit nested in the replicate's (a start from another model) then finds
#' nothing.
#'
#' A fit started from the estimates keeps the order of their classes: the
#' engine leaves out its ordering of the classes by size, so a class of the
#' refit is the class of the fit with the same number (two classes of nearly
#' equal size would otherwise change places from one refit to the next).
#' @param class The class a fit of this engine has first; several when the
#'   engine fits more than one kind of model.
#' @return The fit, or `NULL` outside a replicate's fit, after the offer was
#'   taken, or when the fit is another engine's.
#' @noRd
.latents_replicate_warm <- function(class) {
  fit <- .latents_replicate_state$fit
  if (is.null(fit) || isTRUE(.latents_replicate_state$taken) ||
      !class(fit)[1L] %in% class) return(NULL)
  fit
}

#' Record that the replicate was started from the full-sample estimates
#' @return `NULL`, invisibly.
#' @noRd
.latents_replicate_taken <- function() {
  .latents_replicate_state$taken <- TRUE
  invisible(NULL)
}

#' The replicates that ended far from the full-sample fit
#'
#' A replicate is far when its posterior class probabilities of the units
#' overlap the fit's by less than 0.85 on average (classes matched;
#' `.latents_posterior_overlap()`): a switch of labels that the matching did
#' not undo, or another maximum of the likelihood. Replicates started from
#' the fit's estimates had overlaps of 0.89 and more in identified models;
#' replicates at another maximum 0.60 to 0.73 and one 0.86 (a weakly
#' identified factor mixture), and those of a two-class model of three
#' binary items without classes 0.63 to 1 (mini-ci run
#' 20261222-002210-latents-p3-repw).
#' @param agreement Each replicate's mean overlap with the fit's posteriors,
#'   `NA` where the model's estimates do not report it.
#' @return A logical vector, one per replicate.
#' @noRd
.latents_replicate_far <- function(agreement) !is.na(agreement) & agreement < 0.85

#' Up to five names, for a message
#' @param names A character vector.
#' @return One string.
#' @noRd
.latents_some <- function(names) {
  paste(c(utils::head(names, 5L), if (length(names) > 5L) "..."), collapse = ", ")
}

#' A profile model's replicate start: the full-sample fit's estimates
#' @param vars,n_profiles,n_group_classes,factor The model being fitted: its
#'   indicators, its numbers of profiles and group classes, and whether it
#'   has a factor structure.
#' @param eligible Whether this model can be started from given estimates.
#' @param validate The engine's check of a starting list, returning it in
#'   the engine's form.
#' @return The starting list, or `NULL`: outside a replicate's fit, for a
#'   model that is not the fit's own, and where the fit's estimates are not
#'   a start the engine takes (a probability at zero); the replicate then
#'   has the starts of the fit.
#' @noRd
.multilpa_replicate_start <- function(vars, n_profiles, n_group_classes, factor, eligible,
                                      validate) {
  fit <- .latents_replicate_warm("multilpa")
  if (is.null(fit) || !eligible || !identical(fit$vars, vars) ||
      !identical(as.integer(fit$n_profiles), as.integer(n_profiles)) ||
      !identical(as.integer(fit$n_group_classes %||% 1L), as.integer(n_group_classes)) ||
      !identical(.latents_is_factor_structure(fit$covariance_structure), factor)) {
    return(NULL)
  }
  start <- tryCatch(validate(unclass(starting_values(fit))),
                    latents_bad_start = \(condition) NULL,
                    latents_bad_argument = \(condition) NULL)
  if (!is.null(start)) .latents_replicate_taken()
  start
}

#' How far two fits classify the same units alike
#'
#' The overlap of a unit's two posterior distributions over the classes is
#' `sum_k min(p_k, q_k)`, one minus their total variation distance: 1 when
#' they are equal, 0 when they share no class. A unit between two classes
#' that moves a little keeps its overlap, where its modal class would flip.
#' @param ours,theirs Units-by-classes posterior probabilities of the same
#'   units, the classes in the same order.
#' @return The mean overlap over the units, or `NA` when either is absent or
#'   their sizes differ.
#' @noRd
.latents_posterior_overlap <- function(ours, theirs) {
  if (is.null(ours) || is.null(theirs) || !identical(dim(ours), dim(theirs))) return(NA_real_)
  mean(rowSums(pmin(unname(ours), unname(theirs))), na.rm = TRUE)
}
