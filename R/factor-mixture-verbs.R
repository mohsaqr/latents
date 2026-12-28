# The verbs every fit of fmm() takes. A factor mixture of continuous indicators
# is a `multilpa` fit and has the verbs of lpa(); the three other classes
# (`latents_fmm_structural`, `latents_fmm_categorical`,
# `latents_fmm_two_level`) have here the ones they lacked: predict(),
# confint(), parameter_inference() and compare_models(), with the arguments
# and the columns of the `multilpa` methods.

#' The classes of fmm() fit that are not `multilpa`
#' @return A character vector of class names.
#' @noRd
.fmm_own_classes <- function() {
  c("latents_fmm_structural", "latents_fmm_categorical", "latents_fmm_two_level")
}

#' The prediction table of rows and their posterior probabilities
#'
#' The columns of `predict()` on an [lpa()] fit: `row`, the most likely
#' `profile` and its `posterior` probability, and with `posteriors` one
#' `probability_profile_<k>` column per profile. A row without an observed
#' indicator has no posterior, and `NA` in every column but `row`.
#' @param rows The row numbers.
#' @param posterior Rows by profiles.
#' @param posteriors Whether to add the probability of every profile.
#' @return A data frame, one row per row of the data.
#' @noRd
.fmm_prediction_table <- function(rows, posterior, posteriors) {
  stopifnot("`posterior` must have one row per row of the data" =
              is.matrix(posterior) && nrow(posterior) == length(rows))
  known <- stats::complete.cases(posterior)
  modal <- rep(NA_integer_, length(rows))
  modal[known] <- max.col(posterior[known, , drop = FALSE], ties.method = "first")
  table <- data.frame(row = rows, profile = modal,
                      posterior = posterior[cbind(seq_along(rows), modal)])
  if (!posteriors) return(table)
  probability <- as.data.frame(unname(posterior))
  names(probability) <- paste0("probability_profile_", seq_len(ncol(posterior)))
  cbind(table, probability)
}

#' Check the `newdata` of predict() on a factor mixture fit
#' @param newdata The caller's `newdata`.
#' @param columns The columns the fit uses.
#' @return `NULL`, invisibly; raises `latents_bad_data`.
#' @noRd
.fmm_check_newdata <- function(newdata, columns) {
  problem <- function(...) {
    stop(errorCondition(sprintf(...), class = "latents_bad_data", call = NULL))
  }
  if (!is.data.frame(newdata)) problem("`newdata` must be a data frame.")
  absent <- setdiff(columns, names(newdata))
  if (length(absent) > 0L) {
    problem("`newdata` lacks the columns %s the fit uses.", .latents_name_list(absent))
  }
  if (nrow(newdata) == 0L) problem("`newdata` has no rows.")
  invisible(NULL)
}

#' Refuse missing indicators in `newdata` for a fit made without them
#' @param values The indicators of `newdata`, as a matrix.
#' @param fit The fit.
#' @return `NULL`, invisibly; raises `latents_bad_data`.
#' @noRd
.fmm_check_newdata_missing <- function(values, fit) {
  if (!anyNA(values) || identical(fit$missing, "fiml")) return(invisible(NULL))
  stop(errorCondition(paste(
    "`newdata` has missing indicator values, and the fit was made with",
    "`missing = \"error\"`. Refit with `missing = \"fiml\"` to classify incomplete rows."),
    class = "latents_bad_data", call = NULL))
}

#' The matched `type` of predict() on a factor mixture fit of its own class
#' @param type The caller's `type`.
#' @param extra The arguments in `...`.
#' @return `"class"` or `"posterior"`.
#' @noRd
.fmm_prediction_type <- function(type, extra) {
  .latents_warn_unused_arguments(extra, "predict()", "It takes `newdata` and `type`.")
  .latents_match_arg(type, c("class", "posterior"), "type")
}

#' Posterior profile membership of the rows of a factor mixture with covariates
#'
#' Without `newdata` the fitted rows. New rows are classified at the fit's
#' estimates from their indicators and covariates: the membership
#' probabilities their covariates give, times the density of their observed
#' indicators in each profile.
#' @param object A `latents_fmm_structural` fit.
#' @param newdata `NULL`, or a data frame with the indicators and covariates.
#' @param type `"class"` or `"posterior"`.
#' @param ... Unused.
#' @return A data frame: `row`, `profile`, `posterior` and, for
#'   `"posterior"`, one `probability_profile_<k>` column per profile.
#' @noRd
#' @export
predict.latents_fmm_structural <- function(object, newdata = NULL,
                                           type = c("class", "posterior"), ...) {
  type <- .fmm_prediction_type(type, list(...))
  if (is.null(newdata)) {
    return(.fmm_prediction_table(seq_len(nrow(object$posteriors)), object$posteriors,
                                 identical(type, "posterior")))
  }
  spec <- object$spec
  covariates <- unique(c(spec$covariates, spec$membership))
  .fmm_check_newdata(newdata, c(spec$vars, covariates))
  numeric <- vapply(newdata[c(spec$vars, covariates)], is.numeric, logical(1))
  if (!all(numeric)) {
    stop(errorCondition(sprintf(
      "`newdata` must hold numeric indicators and covariates; not numeric: %s.",
      .latents_name_list(c(spec$vars, covariates)[!numeric])),
      class = "latents_bad_data", call = NULL))
  }
  y <- as.matrix(newdata[spec$vars])
  storage.mode(y) <- "double"
  incomplete <- vapply(newdata[covariates], \(column) any(!is.finite(column)), logical(1))
  if (any(is.infinite(y)) || any(incomplete)) {
    stop(errorCondition(paste(
      "`newdata` needs finite indicators and complete, finite covariates."),
      class = "latents_bad_data", call = NULL))
  }
  .fmm_check_newdata_missing(y, object)
  observed <- rowSums(!is.na(y)) > 0L
  posterior <- matrix(NA_real_, nrow(y), spec$k)
  if (any(observed)) {
    frame <- .fms_data(y[observed, , drop = FALSE],
                       as.matrix(newdata[observed, spec$covariates, drop = FALSE]),
                       as.matrix(newdata[observed, spec$membership, drop = FALSE]))
    posterior[observed, ] <- .fms_evaluate(object$coefficients, spec, frame,
                                           gradient = FALSE)$posterior
  }
  .fmm_prediction_table(seq_len(nrow(y)), posterior, identical(type, "posterior"))
}

#' The codes of new responses, as the fit coded its own
#'
#' A binary or ordinal indicator is coded by the position of each response
#' among the categories the fit saw; a response it did not see cannot be
#' classified. A count stays the number it is.
#' @param object A `latents_fmm_categorical` fit.
#' @param newdata The new rows.
#' @return A numeric matrix, rows by indicators.
#' @noRd
.fmc_code_newdata <- function(object, newdata) {
  problem <- function(...) {
    stop(errorCondition(sprintf(...), class = "latents_bad_data", call = NULL))
  }
  coded <- vapply(seq_along(object$vars), function(item) {
    name <- object$vars[[item]]
    column <- newdata[[name]]
    if (!is.atomic(column) || !is.null(dim(column))) {
      problem("`%s` in `newdata` must be a vector.", name)
    }
    if (identical(object$family[[item]], "count")) {
      valid <- is.numeric(column) &&
        all(is.na(column) | (is.finite(column) & column >= 0 & column == floor(column)))
      if (!valid) problem("Count indicator `%s` in `newdata` must hold non-negative whole numbers.", name)
      return(as.numeric(column))
    }
    levels <- as.character(object$categorical_levels[[name]])
    code <- match(as.character(column), levels)
    unknown <- !is.na(column) & is.na(code)
    if (any(unknown)) {
      problem(paste("`%s` in `newdata` has the response %s, which the fit did not see",
                    "(its categories are %s)."), name,
              .latents_name_list(unique(as.character(column[unknown]))),
              .latents_name_list(levels))
    }
    as.numeric(code)
  }, numeric(nrow(newdata)))
  matrix(coded, nrow(newdata), length(object$vars), dimnames = list(NULL, object$vars))
}

#' Posterior profile membership under a factor mixture of categorical indicators
#'
#' Without `newdata` the fitted rows. New rows are classified at the fit's
#' estimates, their factors integrated by the fit's rule: its equally spaced
#' nodes (one factor), its Gauss-Hermite points per factor or its number of
#' Monte Carlo draws (several).
#' @param object A `latents_fmm_categorical` fit.
#' @param newdata `NULL`, or a data frame with the indicators, coded as the
#'   fit's were.
#' @param type `"class"` or `"posterior"`.
#' @param ... Unused.
#' @return A data frame, as for `predict.latents_fmm_structural()`.
#' @noRd
#' @export
predict.latents_fmm_categorical <- function(object, newdata = NULL,
                                            type = c("class", "posterior"), ...) {
  type <- .fmm_prediction_type(type, list(...))
  if (is.null(newdata)) {
    return(.fmm_prediction_table(seq_len(nrow(object$posteriors)), unname(object$posteriors),
                                 identical(type, "posterior")))
  }
  .fmm_check_newdata(newdata, object$vars)
  values <- .fmc_code_newdata(object, newdata)
  .fmm_check_newdata_missing(values, object)
  observed <- rowSums(!is.na(values)) > 0L
  posterior <- matrix(NA_real_, nrow(values), object$n_profiles)
  if (any(observed)) {
    design <- .fmc_design(values[observed, , drop = FALSE])
    # Several factors: the product rule of the fit's points per factor, or
    # Monte Carlo draws from the fit's seed, a set for each response pattern.
    rule <- if (!isTRUE(object$spec$multi)) .quadrature_rule(object$n_nodes) else {
      .fmq_rule(list(method = object$integration, points = object$n_nodes),
                object$spec$n_factors, object$seed, design$n_patterns)
    }
    at <- .fmc_at(object$coefficients, object$spec, design, rule, scores = FALSE)
    posterior[observed, ] <- at$evaluation$profile_posterior[design$pattern_of_row, ,
                                                             drop = FALSE]
  }
  .fmm_prediction_table(seq_len(nrow(values)), posterior, identical(type, "posterior"))
}

#' Posterior profile membership under a two-level factor mixture
#'
#' The fitted persons, with the row of the data each is. A person's profile
#' depends on the other members of the cluster, through the cluster's factor
#' or class, so new rows cannot be classified one at a time; `newdata` is
#' refused.
#' @param object A `latents_fmm_two_level` fit.
#' @param newdata `NULL`.
#' @param type `"class"` or `"posterior"`.
#' @param ... Unused.
#' @return A data frame, as for `predict.latents_fmm_structural()`, one row
#'   per person the model was fitted to.
#' @noRd
#' @export
predict.latents_fmm_two_level <- function(object, newdata = NULL,
                                          type = c("class", "posterior"), ...) {
  type <- .fmm_prediction_type(type, list(...))
  if (!is.null(newdata)) {
    stop(errorCondition(paste(
      "predict() does not classify new rows under a two-level factor mixture: a",
      "person's profile depends on the other members of the cluster. The fitted",
      "persons' posteriors are predict(fit), or get_results(fit, \"assignments\")."),
      class = "latents_unsupported_prediction", call = NULL))
  }
  .fmm_prediction_table(object$used %||% seq_len(nrow(object$posteriors)),
                        unname(object$posteriors), identical(type, "posterior"))
}

#' Wald confidence intervals of the estimates of a factor mixture fit
#'
#' The estimates of [coef()] with `estimate -/+ z * se`, the standard errors
#' from [vcov()].
#' @param object A fit of one of `.fmm_own_classes()`.
#' @param parm Names or positions of the estimates; all when missing.
#' @param level The confidence level.
#' @param vcov_type `NULL` for the fit's default, `"observed"` or `"robust"`.
#' @param extra The arguments in `...`.
#' @return A matrix with one row per estimate and the two bounds.
#' @noRd
.fmm_confint <- function(object, parm, level, vcov_type, extra) {
  .mixture_require_level(level)
  .latents_warn_unused_arguments(extra, "confint()",
                                 "It takes `parm`, `level` and `vcov_type`.")
  estimates <- stats::coef(object)
  covariance <- stats::vcov(object, vcov_type = vcov_type)
  chosen <- if (is.null(parm)) seq_along(estimates) else if (is.character(parm)) {
    match(parm, names(estimates))
  } else if (is.numeric(parm) && !anyNA(parm) && all(parm == floor(parm))) {
    ifelse(parm >= 1 & parm <= length(estimates), parm, NA)
  } else NA
  if (length(chosen) == 0L || anyNA(chosen)) {
    stop(errorCondition(paste(
      "`parm` must name estimates of coef(), or give their positions."),
      class = "latents_bad_argument", call = NULL))
  }
  error <- sqrt(pmax(diag(covariance), 0))
  error[!is.finite(error) | error <= 0] <- NA_real_
  tail <- (1 - level) / 2
  bounds <- cbind(estimates - stats::qnorm(1 - tail) * error,
                  estimates + stats::qnorm(1 - tail) * error)
  dimnames(bounds) <- list(names(estimates),
                           paste(format(100 * c(tail, 1 - tail), trim = TRUE,
                                        scientific = FALSE, digits = 3), "%"))
  bounds[chosen, , drop = FALSE]
}

#' @noRd
#' @param parm Names or positions of the estimates; all by default.
#' @param level The confidence level.
#' @param vcov_type `NULL`, `"observed"` or `"robust"`.
#' @export
confint.latents_fmm_structural <- function(object, parm, level = 0.95, ..., vcov_type = NULL) {
  .fmm_confint(object, if (missing(parm)) NULL else parm, level, vcov_type, list(...))
}

#' @noRd
#' @export
confint.latents_fmm_categorical <- confint.latents_fmm_structural

#' @noRd
#' @export
confint.latents_fmm_two_level <- confint.latents_fmm_structural

#' Wald inference of a factor mixture fit of its own class
#'
#' The fit's `"coefficients"` table: every estimate with its standard error,
#' test and interval. The bootstrap and the jackknife of the `multilpa`
#' method refit a model by its engine, which these classes do not have.
#' @param x A fit of one of `.fmm_own_classes()`.
#' @param data Unused: the fit carries its data.
#' @param level The confidence level.
#' @param step,adjust Unused, and reported with the other arguments this
#'   table does not use when given. They stand where the generic has them, so
#'   that the method's arguments are in the generic's order, which R CMD check
#'   compares.
#' @param vcov_type `"observed"` or `"robust"`; the fit's default when
#'   missing.
#' @param method `"wald"`.
#' @param ... The other arguments of [parameter_inference()], which this
#'   table does not use.
#' @return The `"coefficients"` table of the fit.
#' @noRd
#' @export
parameter_inference.latents_fmm_structural <- function(
    x, data = NULL, level = 0.95, step = 1e-4, vcov_type = NULL,
    adjust = .multilpa_p_adjust_methods, method = "wald", ...) {
  method <- .latents_match_arg(method, c("wald", "bootstrap", "jackknife"), "method")
  if (!identical(method, "wald")) {
    stop(errorCondition(sprintf(paste(
      "`method = \"%s\"` is not available for this factor mixture: its standard",
      "errors are Wald errors (`method = \"wald\"`), with `vcov_type = \"robust\"` for",
      "the sandwich."), method), class = "latents_unsupported_inference", call = NULL))
  }
  # `step` and `adjust` come first, as in the generic, whose order the
  # arguments of `...` already have.
  extra <- c(if (!missing(step)) list(step = step),
             if (!missing(adjust)) list(adjust = adjust),
             list(...), if (!is.null(data)) list(data = data))
  .latents_warn_unused_arguments(
    extra, "parameter_inference()",
    "For this factor mixture it takes `level` and `vcov_type`; the fit carries its data.")
  arguments <- c(list(x, "coefficients", level = level),
                 if (!is.null(vcov_type)) list(vcov_type = vcov_type))
  do.call(get_results, arguments)
}

#' @noRd
#' @export
parameter_inference.latents_fmm_categorical <- parameter_inference.latents_fmm_structural

#' @noRd
#' @export
parameter_inference.latents_fmm_two_level <- parameter_inference.latents_fmm_structural

#' Compare factor mixtures with covariates, or of categorical indicators
#'
#' On their information criteria, as two-level factor mixtures are compared
#' (`.ftl_compare()`): the fits must have the same indicators and rows.
#' @param fits Fits of one class.
#' @param labels Their names.
#' @param test The `test` of [compare_models()]; only `"none"`.
#' @return A `latents_comparison` table, one row per fit.
#' @noRd
.fmm_compare <- function(fits, labels, test) {
  signatures <- lapply(fits, function(fit) {
    if (inherits(fit, "latents_fmm_structural")) list(fit$vars, fit$frame$y) else
      list(fit$vars, fit$family, fit$informative, fit$design$values, fit$design$pattern_of_row)
  })
  .latents_compare_by_criteria(fits, labels, test, signatures, "Profiles", function(fit) {
    shares <- colMeans(fit$posteriors, na.rm = TRUE)
    data.frame(
      n_profiles = as.character(fit$n_profiles), n_parameters = fit$n_parameters,
      log_likelihood = fit$log_likelihood, aic = fit$aic, bic = fit$bic,
      entropy = fit$relative_entropy, smallest_share = min(shares),
      converged = fit$converged, n_best_replicated = fit$n_best_replicated)
  })
}

#' Warn of a factor mixture with more parameters than observations
#'
#' The search of such a model can end at a maximum with no variance at its
#' bound, so nothing else says that the data do not determine the estimates.
#' @param n_parameters The free parameters of the fit.
#' @param n_observations The rows that observe an indicator.
#' @return `NULL`, invisibly; a `latents_few_observations` warning.
#' @noRd
.fmm_warn_few_observations <- function(n_parameters, n_observations) {
  stopifnot(is.numeric(n_parameters), length(n_parameters) == 1L,
            is.numeric(n_observations), length(n_observations) == 1L)
  if (n_observations >= n_parameters) return(invisible(NULL))
  warning(warningCondition(sprintf(paste(
    "The model has %d free parameters and the data %d observations, fewer than the",
    "parameters: the estimates are not determined by the data. Fit fewer profiles or",
    "factors, or hold more parameters equal across the profiles."),
    as.integer(n_parameters), as.integer(n_observations)),
    class = "latents_few_observations", call = NULL))
}

#' Refuse more profiles than distinct rows
#'
#' The rule of the profile engine, for the engines that do not pass through
#' it: profiles beyond the distinct rows have nothing to describe.
#' @param values The indicators of the rows that observe one, as a matrix.
#' @param n_profiles The number of profiles.
#' @return `NULL`, invisibly; raises `latents_unidentified`.
#' @noRd
.fmm_check_profile_count <- function(values, n_profiles) {
  if (!is.numeric(n_profiles) || length(n_profiles) != 1L || is.na(n_profiles) ||
      n_profiles <= 1 || n_profiles <= nrow(unique(values))) {
    return(invisible(NULL))
  }
  stop(errorCondition(
    "n_profiles cannot exceed the number of distinct observed indicator rows.",
    class = "latents_unidentified", call = NULL))
}
