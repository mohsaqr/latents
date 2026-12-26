utils::globalVariables(c("estimate", "label", "source", "conf_low", "conf_high"))

# Fitting a model to multiply imputed data and pooling it with Rubin's rules.
#
# Missing indicators are integrated out by `missing = "fiml"`; missing
# covariates cannot be, because the model conditions on them and has no
# distribution to integrate over. Multiple imputation is the standard answer:
# impute the covariates (with the indicators in the imputation model), fit each
# completed data set, and pool. Pooling a mixture has one step a regression
# does not: the imputations label their profiles and group classes
# independently, so they are aligned to the first before anything is averaged.

#' Fit a profile or class model to each imputed data set and pool the results across the imputations
#'
#' @description
#' `pool_imputations()` fits the same profile or class model to each completed
#' data set and combines the results across imputations. This lets the pooled
#' standard errors include uncertainty from missing values. Researchers use it
#' for missing covariates, because the model cannot integrate them out as
#' `missing = "fiml"` does for missing indicators.
#'
#' Before pooling, `pool_imputations()` matches the profile and group class
#' labels of each fit to those of the first imputation's fit. Labels can differ
#' across mixture models even when the underlying profiles are similar. The
#' function then combines the aligned parameter estimates and covariance
#' matrices using Rubin's rules. The pooled estimate is the mean across
#' imputations, and its variance adds the average within-imputation sampling
#' variance to the between-imputation variance.
#'
#' The output contains pooled estimates, standard errors, confidence intervals,
#' and tests for eligible parameters, along with summaries of the individual
#' fits. You must supply completed data sets as a list or as a `mids` object
#' from mice. The function does not build the imputation model itself.
#'
#' @details
#' ## Pooling and intervals
#'
#' Pooling operates on the reported natural scale rather than a transformed
#' scale. The pooled estimate is the mean over imputations, and its total
#' variance equals the mean within-imputation variance plus `(1 + 1/m)` times
#' the between-imputation variance. Degrees of freedom follow Rubin's rules
#' assuming a large complete-data sample.
#'
#' Pooled intervals are symmetric t intervals, not the transformed Wald
#' intervals that [parameter_inference()] uses for bounded parameters.
#' Consequently, symmetric confidence intervals for probabilities or variances
#' can extend beyond their permissible ranges. A structural constant, such as a
#' probability of one for a single class, has zero within- and
#' between-imputation variance and zero missing information. When
#' within-imputation variance is zero and between-imputation variance is
#' positive, `riv` is infinite and `fmi` is one.
#'
#' ## Interpretation
#'
#' Valid pooling requires an imputation model that is compatible with the
#' analysis model, the missingness assumptions, and any grouping structure. The
#' number of classes and the other model specifications are the same for every
#' imputation. Every fit must also be one that [parameter_inference()] accepts,
#' without a parameter at a bound, and must report the same parameters. A
#' category missing from one completed data set therefore stops the pooling.
#' Label alignment resolves numbering differences, but it cannot show that very
#' different class solutions represent the same profiles.
#'
#' ## Choosing the imputation model
#'
#' Associations between covariates and indicators can be nonlinear because they
#' depend on latent class membership. An imputation model should represent
#' these nonlinear associations, account for clustering, include relevant
#' indicators and missingness predictors, and propagate uncertainty in its
#' estimated parameters. Imputing separately within modally assigned classes
#' omits classification uncertainty. Complete-case analysis can also alter
#' within-class indicator distributions when missingness depends on the
#' indicators.
#'
#' @param imputed Completed data sets passed either as a list of at least two
#'   data frames or as a `mids` object from the mice package, which must be
#'   installed and completes the data inside the function. Data frames in a list
#'   must have the same columns and rows in the same order.
#' @param vars Indicator column names passed to [multilpa()].
#' @param id Group identifier column name passed to [multilpa()].
#' @param n_profiles Number of profiles passed to [multilpa()]. Together with
#'   `vars` and `id`, this specifies the default profile or class model
#'   (`family = "profiles"`), with or without membership covariates. Other model
#'   families are not pooled.
#' @param ... Additional arguments forwarded to [multilpa()] for every
#'   imputation, such as `n_group_classes`, `profile_covariates`,
#'   `group_covariates`, `categorical`, `n_starts`, and `seed`.
#' @param level Confidence level for the pooled intervals, defaulting to
#'   `0.95`. Changing it alters the width of the pooled confidence intervals.
#' @param vcov_type Covariance estimator applied to each imputation's fit,
#'   matching [parameter_inference()]. The default is `"observed"` (inverse of
#'   the observed information), with `"robust"` (sandwich estimator over
#'   independent groups) and `"opg"` (inverse of the outer product of group
#'   scores) also available. When a fit uses sampling weights, person centring or
#'   scaling, or a sampling design (`strata` or `fpc`), the default becomes
#'   `"robust"` and other choices are not accepted.
#' @param adjust Multiplicity correction applied to pooled p-values to produce
#'   `p_adjusted`, using `stats::p.adjust()` methods. Per-imputation tables are
#'   not adjusted.
#'   * `"none"`: No adjustment is applied, so `p_adjusted` equals `p_value`
#'     (default).
#'   * `"holm"`: Controls the family-wise error rate.
#'   * `"hochberg"`: Controls the family-wise error rate.
#'   * `"hommel"`: Controls the family-wise error rate.
#'   * `"bonferroni"`: Controls the family-wise error rate.
#'   * `"BH"`: Benjamini-Hochberg procedure, which controls the false discovery
#'     rate (also available as `"fdr"`).
#'   * `"BY"`: Benjamini-Yekutieli procedure, which controls the false discovery
#'     rate under arbitrary dependence.
#' @return
#' The function returns pooled results containing the estimates, per-imputation
#' summaries, and fit metadata. Printing the result displays the pooled
#' estimates. Calling `summary()` returns a one-row data frame with the number
#' of imputations, convergence status, range of log likelihoods, count of
#' relabelled fits, and the largest and median fraction of missing information.
#' Calling `plot()` draws the pooled estimates and intervals over the single
#' imputations. Calling `coef()`, `vcov()`, and `confint()` returns the pooled
#' estimates, total covariance matrix, and pooled intervals.
#'
#' Extract the three result tables with [get_results()] or `as.data.frame()`
#' using the `what` argument, or pass `"all"` to [get_results()] to receive all
#' three as a named list:
#'
#' * `"estimates"`: One row per parameter (default).
#'   * `level`: Parameter level, as in [parameter_inference()].
#'   * `outcome`: Profile or group class the row is about.
#'   * `term`: Indicator, covariate or group class the parameter belongs to.
#'   * `parameter`: Kind of parameter, such as `"mean"` or `"coefficient"`.
#'   * `estimate`: Pooled estimate.
#'   * `standard_error`: Pooled standard error.
#'   * `statistic`: Test statistic, or `NA` where [parameter_inference()]
#'     reports no test (variances and probabilities).
#'   * `p_value`: Unadjusted p-value, or `NA` where there is no test.
#'   * `p_adjusted`: Multiplicity-adjusted p-value.
#'   * `conf_low`: Lower pooled confidence bound.
#'   * `conf_high`: Upper pooled confidence bound.
#'   * `df`: Rubin's degrees of freedom.
#'   * `within`: Within-imputation variance component.
#'   * `between`: Between-imputation variance component.
#'   * `riv`: Relative increase in variance due to missingness.
#'   * `fmi`: Fraction of missing information.
#' * `"imputations"`: Aligned estimates for each imputation, one row per
#'   imputation and parameter.
#'   * `imputation`: Imputation index.
#'   * `level`: Parameter level.
#'   * `outcome`, `term`, `parameter`: As in `"estimates"`.
#'   * `estimate`: Imputation-specific estimate.
#'   * `standard_error`: Imputation-specific standard error.
#' * `"fits"`: Fit summary for each imputation, one row per imputation.
#'   * `imputation`: Imputation index.
#'   * `log_likelihood`: Log likelihood of the fit.
#'   * `n_parameters`: Number of estimated parameters.
#'   * `converged`: Whether the fit converged.
#'   * `profile_order`: Label permutation that aligned profiles to the first
#'     imputation.
#'   * `group_order`: Label permutation that aligned group classes to the first
#'     imputation.
#' @examples
#' set.seed(1)
#' # Illustrative completed data sets for demonstrating the pooling interface.
#' # For an analysis, supply data generated by an appropriate imputation model.
#' completed <- lapply(seq_len(2), function(i) {
#'   within(subset(course_engagement, student <= 40),
#'          previous_grade <- previous_grade + rnorm(length(previous_grade), sd = 0.1))
#' })
#' pooled <- pool_imputations(completed, c("browse", "lectures", "forum_read"),
#'                            "student", n_profiles = 2, n_group_classes = 1,
#'                            profile_covariates = "previous_grade",
#'                            n_starts = 2, seed = 1)
#' pooled
#' get_results(pooled, "fits")
#' @export
pool_imputations <- function(imputed, vars, id, n_profiles, ..., level = 0.95,
                             vcov_type = c("observed", "robust", "opg"),
                             adjust = .multilpa_p_adjust_methods) {
  .latents_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1)
  vcov_defaulted <- missing(vcov_type)
  vcov_type <- .latents_match_formal(vcov_type)
  adjust <- .latents_match_formal(adjust)
  completed <- .multilpa_completed_data(imputed)
  call <- match.call()
  fits <- lapply(seq_along(completed), function(index) {
    .multilpa_pool_step(index, "fitting", {
      multilpa(completed[[index]], vars, id, n_profiles, ...)
    })
  })
  reference <- fits[[1L]]
  vcov_type <- .latents_weighted_vcov(.latents_is_weighted(reference), vcov_type,
                                      vcov_defaulted)
  # A person-centred or person-scaled fit, like a weighted one, has sandwich
  # errors only (`.multilpa_transformed_vcov()`).
  vcov_type <- .multilpa_transformed_vcov(reference, vcov_type, vcov_defaulted)
  # A sampling design (`strata`, `fpc`) has the sandwich only (review E8).
  vcov_type <- .latents_design_vcov(reference, vcov_type, vcov_defaulted)
  alignments <- lapply(fits, .multilpa_pool_align, reference = reference)
  aligned <- lapply(alignments, `[[`, "fit")
  tables <- lapply(seq_along(aligned), function(index) {
    .multilpa_pool_step(index, "inference", {
      .latents_inference(aligned[[index]], vcov_type = vcov_type,
                          adjust = "none")
    })
  })
  keys <- lapply(tables, .multilpa_pool_keys)
  if (!all(vapply(keys, identical, logical(1), keys[[1L]]))) {
    stop(errorCondition(paste(
      "The imputations' fits do not report the same parameters, so they cannot",
      "be pooled. This happens when a categorical indicator has a category in",
      "one completed data set that another lacks."),
      class = "latents_pooling_failed", call = NULL))
  }
  pooled <- .multilpa_rubin(tables, level, adjust)
  structure(list(
    estimates = pooled,
    imputations = .multilpa_pool_long(tables),
    fits = .multilpa_pool_fit_frame(fits, alignments),
    covariance = .multilpa_rubin_covariance(tables, aligned, vcov_type),
    m = length(completed), level = level, vcov_type = vcov_type,
    adjust = adjust, model = class(reference)[1L],
    n_profiles = reference$n_profiles,
    n_group_classes = reference$n_group_classes, call = call),
    class = "latents_pooled")
}

#' The completed data sets, as a checked list of data frames
#' @param imputed A list of data frames or a `mids` object.
#' @return A list of at least two data frames.
#' @noRd
.multilpa_completed_data <- function(imputed) {
  bad <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (inherits(imputed, "mids")) {
    if (!requireNamespace("mice", quietly = TRUE)) {
      stop(errorCondition(paste(
        "A `mids` object needs the mice package to be completed.",
        "Install it with install.packages(\"mice\")."),
        class = "latents_missing_package", call = NULL))
    }
    imputed <- mice::complete(imputed, action = "all")
  }
  if (!is.list(imputed) || is.data.frame(imputed) ||
      !all(vapply(imputed, is.data.frame, logical(1)))) {
    bad("`imputed` must be a list of completed data frames, or a `mids` object.")
  }
  if (length(imputed) < 2L) {
    bad("`imputed` must hold at least two completed data sets; one is not pooling.")
  }
  first <- imputed[[1L]]
  same_shape <- vapply(imputed, function(frame) {
    identical(names(frame), names(first)) && nrow(frame) == nrow(first)
  }, logical(1))
  if (!all(same_shape)) {
    bad(sprintf(paste(
      "Every completed data set must have the same columns and rows; set%s %s",
      "differ%s from the first."),
      if (sum(!same_shape) > 1L) "s" else "",
      paste(which(!same_shape), collapse = ", "),
      if (sum(!same_shape) > 1L) "" else "s"))
  }
  unname(imputed)
}

#' Run one imputation's step, naming the imputation if it fails
#'
#' Rubin's rules need every imputation, so a failure is not dropped: it is
#' raised again as `latents_pooling_failed`, with the imputation's number and
#' the original condition's class and message.
#' @param index The imputation's number.
#' @param stage `"fitting"` or `"inference"`.
#' @param expr The step.
#' @return The step's value.
#' @noRd
.multilpa_pool_step <- function(index, stage, expr) {
  tryCatch(expr, error = function(error) {
    stop(errorCondition(sprintf(
      "Imputation %d failed at %s (%s): %s", index, stage,
      class(error)[1L], conditionMessage(error)),
      class = "latents_pooling_failed", call = NULL))
  })
}

#' The identifying columns of an inference table, as one key per row
#' @param table A [parameter_inference()] table.
#' @return A character vector.
#' @noRd
.multilpa_pool_keys <- function(table) {
  paste(table$level, table$outcome, table$term, table$parameter, sep = "\r")
}

#' Pool inference tables with Rubin's rules
#'
#' Rubin's rules: the pooled estimate is the mean `Q`, the total variance
#' `T = U + (1 + 1/m) B` with `U` the mean within-imputation variance and `B`
#' the between-imputation variance, `r=(1 + 1/m) * B / U`, degrees of freedom
#' `(m - 1)(1 + 1/r)^2` (infinite when `B` is zero), and the fraction of
#' missing information `(r + 2 / (df + 3)) / (r + 1)`.
#'
#' @param tables Aligned [parameter_inference()] tables, one per imputation.
#' @param level Interval level.
#' @param adjust A [stats::p.adjust()] method for `p_adjusted`.
#' @return A data frame, one row per parameter.
#' @noRd
.multilpa_rubin <- function(tables, level, adjust = "none") {
  m <- length(tables)
  estimates <- vapply(tables, `[[`, numeric(nrow(tables[[1L]])), "estimate")
  variances <- vapply(tables, function(table) table$standard_error^2,
                      numeric(nrow(tables[[1L]])))
  estimates <- matrix(estimates, ncol = m)
  variances <- matrix(variances, ncol = m)
  pooled <- rowMeans(estimates)
  within <- rowMeans(variances)
  between <- apply(estimates, 1L, stats::var)
  total <- within + (1 + 1 / m) * between
  riv <- (1 + 1 / m) * between / within
  riv[!is.na(within) & !is.na(between) & within == 0 & between == 0] <- 0
  df <- ifelse(between > 0, (m - 1) * (1 + 1 / riv)^2, Inf)
  fmi <- ifelse(is.infinite(riv), 1, (riv + 2 / (df + 3)) / (riv + 1))
  standard_error <- sqrt(total)
  ## A test is reported only where the imputations' tables report one.
  tested <- !is.na(tables[[1L]]$statistic)
  statistic <- ifelse(tested, pooled / standard_error, NA_real_)
  p_value <- ifelse(tested, 2 * stats::pt(-abs(statistic), df), NA_real_)
  critical <- stats::qt((1 + level) / 2, df)
  data.frame(
    tables[[1L]][c("level", "outcome", "term", "parameter")],
    estimate = pooled, standard_error = standard_error,
    statistic = statistic, p_value = p_value,
    p_adjusted = stats::p.adjust(p_value, method = adjust),
    conf_low = pooled - critical * standard_error,
    conf_high = pooled + critical * standard_error,
    df = df, within = within, between = between, riv = riv, fmi = fmi,
    row.names = NULL, stringsAsFactors = FALSE)
}

#' Pool the imputations' covariance matrices
#'
#' A covariate-free inference table carries its covariance; a covariate fit's
#' comes from [vcov()] with the same `vcov_type`. Either way its diagonal must
#' reproduce the table's squared standard errors, which is what ties its rows
#' to the table's rows.
#' @param tables Aligned [parameter_inference()] tables.
#' @param fits The aligned fits the tables came from.
#' @param vcov_type As in [parameter_inference()].
#' @return The total covariance `U + (1 + 1/m) B`, named by parameter.
#' @noRd
.multilpa_rubin_covariance <- function(tables, fits, vcov_type) {
  m <- length(tables)
  covariances <- lapply(seq_len(m), function(index) {
    attr(tables[[index]], "covariance") %||%
      vcov(fits[[index]], vcov_type = vcov_type)
  })
  invisible(lapply(seq_len(m), function(index) {
    stopifnot("each covariance must match its inference table row for row" =
                isTRUE(all.equal(sqrt(diag(covariances[[index]])),
                                 tables[[index]]$standard_error,
                                 check.attributes = FALSE, tolerance = 1e-8)))
  }))
  within <- Reduce(`+`, covariances) / m
  estimates <- do.call(rbind, lapply(tables, `[[`, "estimate"))
  total <- within + (1 + 1 / m) * stats::cov(estimates)
  dimnames(total) <- dimnames(covariances[[1L]])
  total
}

#' Every imputation's aligned estimates, one row per imputation and parameter
#' @param tables Aligned [parameter_inference()] tables.
#' @return A data frame.
#' @noRd
.multilpa_pool_long <- function(tables) {
  do.call(rbind, lapply(seq_along(tables), function(index) {
    data.frame(imputation = index,
               tables[[index]][c("level", "outcome", "term", "parameter",
                                 "estimate", "standard_error")],
               row.names = NULL, stringsAsFactors = FALSE)
  }))
}

#' One row per imputation: its fit and the relabelling that aligned it
#' @param fits The unaligned fits.
#' @param alignments The alignments from `.multilpa_pool_align()`.
#' @return A data frame.
#' @noRd
.multilpa_pool_fit_frame <- function(fits, alignments) {
  data.frame(
    imputation = seq_along(fits),
    log_likelihood = vapply(fits, `[[`, numeric(1), "log_likelihood"),
    n_parameters = vapply(fits, function(fit) as.numeric(fit$n_parameters),
                          numeric(1)),
    converged = vapply(fits, function(fit) isTRUE(fit$converged), logical(1)),
    profile_order = vapply(alignments, function(alignment) {
      paste(alignment$profile_order, collapse = ",")
    }, character(1)),
    group_order = vapply(alignments, function(alignment) {
      paste(alignment$group_order, collapse = ",")
    }, character(1)),
    stringsAsFactors = FALSE)
}

#' @noRd
#' @export
get_results.latents_pooled <- function(x, what = c("estimates", "imputations", "fits"),
                                       ...) {
  # `what = "all"` was refused although ?get_results promises it for every
  # object, and an argument no table takes was dropped without a word, where
  # every other get_results() method refuses it (audit 2026-11-01).
  tables <- c("estimates", "imputations", "fits")
  what <- if (identical(what, "all")) "all" else .latents_match_formal(what)
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(unclass(x)[tables])
  x[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.latents_pooled <- function(x, row.names = NULL, optional = FALSE,
                                         what = "estimates", ...) {
  # One table: "all" is a list, which is get_results()'s to return.
  what <- .latents_match_arg(what, c("estimates", "imputations", "fits"), "what")
  .latents_unrounded(get_results.latents_pooled(x, what = what))
}

#' @noRd
#' @export
print.latents_pooled <- function(x, digits = NULL, rows = 20L, ...) {
  cat(sprintf(paste(
    "Pooled over %d imputations (Rubin's rules): %s, %d profiles,",
    "%d group classes\n"), x$m, x$model, x$n_profiles, x$n_group_classes))
  cat(sprintf("Largest fraction of missing information: %.3f\n",
              max(x$estimates$fmi)))
  shown <- utils::head(x$estimates[c("level", "outcome", "term", "parameter",
                                     "estimate", "standard_error", "conf_low",
                                     "conf_high", "fmi")], rows)
  print(.latents_result(shown), digits = digits, row.names = FALSE)
  if (nrow(x$estimates) > rows) {
    cat(sprintf("... %d more rows: as.data.frame(x)\n",
                nrow(x$estimates) - rows))
  }
  invisible(x)
}

#' @noRd
#' @export
summary.latents_pooled <- function(object, ...) {
  # A dropped argument used to vanish without a word (review 2026-10-27, API-4).
  .latents_warn_unused_arguments(list(...), "summary()", .multilpa_summary_advice())
  fits <- object$fits
  identity_profiles <- paste(seq_len(object$n_profiles), collapse = ",")
  identity_groups <- paste(seq_len(object$n_group_classes), collapse = ",")
  data.frame(
    m = object$m, model = object$model, n_profiles = object$n_profiles,
    n_group_classes = object$n_group_classes,
    all_converged = all(fits$converged),
    log_likelihood_min = min(fits$log_likelihood),
    log_likelihood_max = max(fits$log_likelihood),
    relabelled = sum(fits$profile_order != identity_profiles |
                       fits$group_order != identity_groups),
    fmi_max = max(object$estimates$fmi),
    fmi_median = stats::median(object$estimates$fmi),
    stringsAsFactors = FALSE)
}

#' @noRd
#' @export
vcov.latents_pooled <-function(object, ...) {
  # As coef() and confint() of a pooled result do: `type =` or `vcov_type =`
  # cannot change a covariance pooled once, and was dropped without a word.
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "The pooled covariance has no options.")
  object$covariance
}

#' The pooled estimates, named as [vcov()] names them
#'
#' Without it `coef()` fell to the default method and returned `NULL`
#' (review 2026-10-27, INF-7).
#' @param object A `latents_pooled` result.
#' @param ... Unused; warned about.
#' @return A named numeric vector, one element per pooled parameter, in the
#'   order of `vcov(object)`.
#' @noRd
#' @export
coef.latents_pooled <- function(object, ...) {
  .latents_warn_unused_arguments(list(...), "coef()",
                                 "The pooled estimates have no options.")
  stats::setNames(object$estimates$estimate, .multilpa_pooled_names(object))
}

#' The pooled t intervals, at any level
#'
#' Rubin's intervals `Q +/- t_df((1 + level) / 2) * sqrt(T)`, with each
#' parameter's own degrees of freedom, so `level = x$level` reproduces the
#' `conf_low` and `conf_high` of the estimates table. Without this method
#' `confint()` fell to the default and returned an empty matrix (review
#' 2026-10-27, INF-7).
#' @param object A `latents_pooled` result.
#' @param parm Parameters, as names (those of `coef()`) or positions; all by
#'   default.
#' @param level Confidence level.
#' @param ... Unused; warned about.
#' @return A matrix with one row per parameter and the lower and upper limits
#'   as columns, named as [stats::confint()] names them.
#' @noRd
#' @export
confint.latents_pooled <- function(object, parm, level = 0.95, ...) {
  .latents_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1)
  .latents_warn_unused_arguments(list(...), "confint()",
                                 "Choose the interval with `level =` and `parm =`.")
  estimates <- object$estimates
  names_all <- .multilpa_pooled_names(object)
  critical <- stats::qt((1 + level) / 2, estimates$df)
  intervals <- cbind(estimates$estimate - critical * estimates$standard_error,
                     estimates$estimate + critical * estimates$standard_error)
  dimnames(intervals) <- list(names_all, paste0(
    format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE), "%"))
  if (missing(parm)) return(intervals)
  ## The class confint.multilpa() raises for the same mistake.
  bad_parm <- function() {
    stop(errorCondition(
      "`parm` must identify existing parameters by name or index.",
      class = "latents_bad_argument", call = NULL))
  }
  if (is.numeric(parm)) {
    if (anyNA(parm) || any(!is.finite(parm)) || any(parm < 1) ||
        any(parm > length(names_all)) || any(parm != floor(parm))) {
      bad_parm()
    }
    parm <- names_all[parm]
  }
  if (!is.character(parm) || anyNA(parm) || !all(parm %in% names_all)) bad_parm()
  intervals[parm, , drop = FALSE]
}

#' Names of the pooled parameters, one per row of the estimates table
#'
#' The names `vcov()` carries, which `.multilpa_rubin_covariance()` checked
#' row for row against the tables the estimates were pooled from.
#' @param object A `latents_pooled` result.
#' @return A character vector.
#' @noRd
.multilpa_pooled_names <- function(object) {
  names_all <- rownames(object$covariance)
  stopifnot("the pooled covariance must name every pooled estimate" =
              length(names_all) == nrow(object$estimates))
  names_all
}

#' @noRd
#' @export
plot.latents_pooled <-function(x, level = c("profile", "group", "measurement"),
                                main = NULL, ..., what = NULL, subtitle = NULL) {
  stopifnot("`x` must be a `latents_pooled` result" = inherits(x, "latents_pooled"))
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Choose the parameters with `what`, and style the plot with ggplot2.")
  what <- .latents_former_argument(what, !is.null(what),
                                   if (missing(level)) NULL else level,
                                   c("what", "level"))
  # The default `level` is the vector of its choices: its first is the view.
  what <- .latents_match_arg(what %||% if (missing(level)) "profile" else level,
                             c("profile", "group", "measurement"), "what")
  estimates <- x$estimates[x$estimates$level %in% what, , drop = FALSE]
  imputations <- x$imputations[x$imputations$level %in% what, , drop = FALSE]
  if (nrow(estimates) == 0L) {
    stop(errorCondition(sprintf("This fit has no `%s` parameters to plot.", what),
                        class = "latents_bad_argument", call = NULL))
  }
  .gg_require()
  label <- function(table) paste(table$outcome, table$term, table$parameter)
  sources <- c("Pooled", "One imputation")
  rows <- rbind(
    data.frame(label = label(imputations), estimate = imputations$estimate,
               conf_low = NA_real_, conf_high = NA_real_, source = sources[2L]),
    data.frame(label = label(estimates), estimate = estimates$estimate,
               conf_low = estimates$conf_low, conf_high = estimates$conf_high,
               source = sources[1L]))
  # The first parameter at the top, as the tables list them.
  rows$label <- factor(rows$label, levels = rev(unique(label(estimates))))
  rows$source <- factor(rows$source, levels = sources)
  pooled <- rows[rows$source == sources[1L], , drop = FALSE]
  colours <- stats::setNames(.gg_okabe_ito[c(1L, 2L)], sources)
  drawn <- ggplot2::ggplot(rows, ggplot2::aes(estimate, label, colour = source,
                                     shape = source)) +
    ggplot2::geom_segment(data = pooled,
                          ggplot2::aes(x = conf_low, xend = conf_high,
                                       y = label, yend = label),
                          linewidth = 0.9, show.legend = FALSE) +
    ggplot2::geom_point(size = 2.6, stroke = 0.8) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_shape_manual(values = stats::setNames(c(16L, 1L), sources)) +
    .gg_theme() + .gg_top_legend() +
    ggplot2::labs(x = sprintf("Estimate with pooled %g%% interval", 100 * x$level),
                  y = NULL) +
    .gg_titles(main, subtitle, sprintf("Pooled over %d imputations", x$m),
               sprintf("%s%s parameters; open circles are the single imputations",
                       toupper(substr(what, 1L, 1L)), substring(what, 2L)))
  .gg_draw_on_call(drawn)
}
