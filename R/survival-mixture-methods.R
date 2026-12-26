# Tables, accessors and S3 methods of continuous-time survival mixtures
# (mixture_regression(family = "exponential", "weibull", "lognormal",
# "loglogistic", "cox" or "piecewise_exponential")).

#' Mixtures of survival regressions
#'
#' @description
#' This model groups people into latent classes whose times to an event follow
#' different regressions when some observations are right-censored. You fit it
#' by calling [mixture_regression()] with a survival `family`. In `formula`,
#' you write the outcome as `Surv(time, event)`, where `event` is `1` or `TRUE`
#' for an event and `0` or `FALSE` for a right-censored time. For example, a
#' researcher can study whether students fall into distinct groups in how
#' quickly they graduate from a program after a coaching intervention.
#'
#' @section Arguments of mixture_regression() for these models:
#' This page documents survival families for [mixture_regression()]. See that
#' help page for the full argument list and defaults.
#'
#' * `formula`: Specifies the survival outcome `Surv(time, event)` and
#'   predictors. The symbol `.` stands for every column in `data` except those
#'   inside `Surv()`. The `offset()` term is supported, except by the
#'   discrete-time family.
#' * `membership`: Supplies covariates for class membership in a multinomial
#'   logit model, with class 1 as the reference. An `offset()` term is added to
#'   the logit of every class relative to class 1, except in the discrete-time
#'   family, which does not use it.
#' * `common`: Names predictors whose effects are shared across all classes
#'   rather than estimated separately for each class.
#' * `family`: Selects the survival model: `"weibull"`, `"exponential"`,
#'   `"lognormal"`, `"loglogistic"`, `"cox"`, `"piecewise_exponential"`, or
#'   `"discrete_survival"`.
#' * `variance`: For the `"weibull"`, `"lognormal"`, and `"loglogistic"`
#'   families, `"varying"` (the default) gives each class its own scale. The
#'   `"equal"` setting shares the scale across classes.
#' * `breaks`: Supplies cut points for the `"piecewise_exponential"` baseline
#'   hazard.
#'
#' @section When to use it:
#' Use this model when your data record time to an event or right-censoring and
#' you suspect unobserved subgroups have different timing patterns. A standard
#' survival regression assumes one shared regression equation for everyone. A
#' latent class survival model lets each class have its own regression, and it
#' also supports discrete time periods via `"discrete_survival"`.
#'
#' @section How to ask for it:
#' You switch on a survival mixture by passing a survival `family` to
#' [mixture_regression()], as in this example call:
#'
#' ```
#' fit <- mixture_regression(Surv(months, ended) ~ dose, data = followed,
#'                           n_classes = 2, family = "weibull",
#'                           n_starts = 2, seed = 1)
#' ```
#'
#' The options are described under Arguments.
#'
#' @section Reading the result:
#' Call [get_results()] to inspect the main tables. The `"coefficients"` table
#' has one row per class and term, with `estimate`, `std_error`, `statistic`,
#' `p_value`, `conf_low`, and `conf_high`. The `"survival"` table has one row
#' per class and time, with `survival`, `conf_low`, `conf_high`, and
#' `cumulative_hazard`.
#'
#' Other tables are `"scales"`, `"hazard_ratios"`, `"time_ratios"`,
#' `"baseline"`, `"classes"`, `"membership"`, `"fit"`, `"assignments"`, and
#' `"starts"`. In `"baseline"`, one row is an event time for `"cox"` and an
#' interval for `"piecewise_exponential"`. A `"discrete_survival"` fit has the
#' tables of a [mixture_regression()] fit, and `"hazards"` and `"survival"`
#' with one row per class and period.
#'
#' A coefficient in `"weibull"`, `"exponential"`, `"lognormal"`, and
#' `"loglogistic"` is a difference in log time. In `"cox"`, coefficients are
#' log hazard ratios, and a class `(Intercept)` is its log hazard relative to
#' class 1 at equal predictors.
#'
#' @section Requirements:
#' The package reads `Surv(time, event)` directly, so you do not need the
#' survival package installed. Every variable in the call must exist in `data`.
#' Times must be positive and finite.
#'
#' In `"cox"` fits, predictors cannot alias the baseline hazard, such as a
#' constant or `0 +` with a factor. For `"piecewise_exponential"`, every
#' interval in `breaks` must contain an event. A single-period discrete-time
#' mixture is not identified beyond one class.
#'
#' @section Technical details:
#' ## The model
#'
#' Class membership follows a multinomial logit model in the `membership`
#' covariates, with class 1 as the reference. Classes are numbered in order of
#' decreasing size. A fit with a nonzero `membership` offset keeps the order of
#' its start.
#'
#' The `"weibull"`, `"exponential"`, `"lognormal"`, and `"loglogistic"`
#' families are accelerated failure time models using the parametrization of
#' `survival::survreg()`. Each follows `log T = x' beta_k + sigma_k e`, where
#' `e` is standard extreme-value for Weibull, normal for lognormal, or logistic
#' for loglogistic. For the exponential family, `sigma` is fixed at `1`, and
#' there is no `"scales"` table. Setting `variance = "equal"` shares `sigma`
#' across classes.
#'
#' Each coefficient is a difference in log time.
#' `get_results(fit, "time_ratios")` exponentiates coefficients. For the
#' proportional-hazards families, `"weibull"` and `"exponential"`,
#' `"hazard_ratios"` returns `exp(-beta / sigma)` with a delta-method interval.
#' `"scales"` reports `sigma_k` and, for Weibull and loglogistic, the shape
#' `1 / sigma_k`.
#'
#' The `"cox"` family is a proportional hazards model with
#' `h_k(t | x) = h0(t) exp(alpha_k + x' beta_k)`, `alpha_1 = 0`, and a shared
#' non-parametric baseline hazard. Its cumulative hazard is a step function
#' with a jump at each distinct event time (Breslow), matching Mplus
#' (`SURVIVAL` with a non-parametric baseline, User's Guide example 7.30) and
#' `cox` in Latent GOLD. Coefficients are log hazard ratios, and `"baseline"`
#' returns the jumps.
#'
#' Separate class baselines are not offered: with the survival time as the only
#' outcome, maximizing that likelihood gives each event time's jump to one
#' class.
#'
#' The Cox log likelihood uses the step-function baseline. Mplus divides each
#' jump by the time since the previous distinct observed time, which changes
#' the log likelihood only by a constant of the data. Baseline jumps are
#' excluded from `n_parameters` and information criteria, as in Mplus and
#' Latent GOLD.
#'
#' The `"piecewise_exponential"` family is a proportional hazards model with a
#' parametric baseline hazard that is constant between cut points in `breaks`.
#' It uses `h0(t) = h_j` for `a_(j-1) < t <= a_j`, starting at zero and leaving
#' the last interval open-ended (Friedman, 1982). This matches
#' `SURVIVAL = t (...)` with `BASEHAZARD = ON` in Mplus and
#' `exponential upper = (...)` in Latent GOLD. Interval hazards are shared
#' across classes and counted among the parameters. `coef()` holds their logs
#' (`log_baseline:1`, and so on), and `"baseline"` returns one row per
#' interval. Without `breaks`, the baseline is one constant, matching the
#' exponential model in hazard form. The piecewise exponential model is
#' identified without predictors.
#'
#' The `"discrete_survival"` family is the discrete-time model of Muthen and
#' Masyn (2005), where time is the period (`1, 2, ...`) of the event or
#' censoring. Period `j` hazard follows `logit h_kj(x) = tau_kj + x' beta_k`
#' with free logits per class and period (`period1`, `period2`, and so on).
#'
#' The fit builds person-period rows automatically (like Mplus `DATA SURVIVAL`)
#' as a binomial mixture regression with one class per person, so its tables
#' apply. `"hazards"` and `"survival"` add class hazard and survival functions
#' by period. Predictors in `common` have shared effects (Mplus example 8.16).
#' `constraints` fixes hazard logits and effects (see [latents-constraints]).
#' `constraints` are supported by the discrete-time family only. Fixing period
#' logits at `-15` and effects at `0` for one class gives the
#' long-term-survivor class of Muthen and Masyn (2005), whose members never
#' have the event.
#'
#' ## Working with fits and predictions
#'
#' Predictors in `common` estimate one coefficient across all classes.
#' `get_results(fit, "survival", times = )` returns each class's survival
#' function at predictor and offset means, with an interval on the log
#' cumulative hazard. `plot(fit)` draws survival curves, including Cox step
#' functions. `plot(fit, what = "coefficients")`, [plot_trajectories()], and
#' [plot_coefficients()] also apply. `predict(fit, newdata, type = )` returns
#' the most likely `"class"` or the `"posterior"` probabilities of rows with a
#' time and an event indicator. With `type = "survival"` and `times`, it
#' returns the survival probabilities of persons with the rows' predictors,
#' over the classes and within each class.
#'
#' For discrete-time fits, `predict()` is that of the binomial regression of
#' person-period rows, and `times` selects periods for `"hazards"` and
#' `"survival"`.
#'
#' ## Unsupported features
#'
#' Sampling `weights`, `id` and `class_level` (several times per unit),
#' `random`, `known_class`, delayed entry, and interval censoring are not
#' supported.
#'
#' ## Starting values
#'
#' The discrete-time family is estimated as a binomial mixture regression. This
#' section and the first part of the next describe the other families.
#'
#' Predictors are centered and scaled during estimation, then estimates and
#' covariances are mapped back to the original scale so the fit does not depend
#' on the origin or the unit of a predictor. Expectation-maximization (EM)
#' alternates between assigning class weights and updating parameters. It runs
#' from `n_starts` random starts. It adds one start splitting rows on one-class
#' regression residuals when `search = "informed"`.
#'
#' Starts are set aside where a class empties or the scale drops below
#' `sqrt(min_variance)` times the standard deviation of log event times, where
#' the likelihood is unbounded.
#'
#' ## Convergence
#'
#' Each start runs up to 50 iterations. The three best starts continue until
#' the log-likelihood change per row is below `tol`, then finish with
#' quasi-Newton optimization using the exact gradient. Convergence requires the
#' quasi-Newton stopping rule and no standardized score coordinate per row
#' above `1e-5`. `select_start = "converged"` prioritizes starts that already
#' stopped in EM, and finishes others if none of the three converges.
#'
#' In Cox fits, the M-step maximizes weighted partial likelihood and updates
#' the baseline via the weighted Breslow estimator.
#'
#' ## Boundary fits
#'
#' Non-interior solutions trigger a boundary warning and, for continuous-time
#' families, appear in the `boundary` column of `"fit"`. This covers classes
#' with weighted event counts below one, slopes that run off with a flat
#' likelihood under separation (in Cox models, every event at one end of a
#' predictor), and discrete-time period hazards estimated at zero or one.
#' Boundary terms are reported where the search stopped without standard
#' errors, intervals, or tests. Other parameters use standard errors from
#' holding those terms fixed.
#'
#' ## Identification
#'
#' Identification relies on parametric forms or covariates. Cox and
#' discrete-time mixtures without predictors or membership covariates are not
#' identified and are refused: a non-parametric baseline, or a free hazard per
#' period, fits any survival curve with one class. With covariates,
#' identification can still be weak, so inspect the starts table and expect
#' wide intervals where classes overlap.
#'
#' ## Standard errors
#'
#' `vcov_type = "observed"` (the default) inverts the observed information
#' matrix. In Cox fits, this matrix includes the baseline jumps, and with one
#' class the coefficient covariance equals that of the partial likelihood.
#' `"robust"` uses the sandwich estimator from row scores and requires more
#' rows than structural parameters, excluding baseline jumps. `"opg"` is
#' available for parametric families.
#'
#' @return
#' The fitted mixture. Standard methods apply: `print()`, `summary()`,
#' `plot()`, `predict()`, `as.data.frame()`, `coef()`, `vcov()`, `confint()`,
#' `logLik()`, `nobs()`, and [label_profiles()].
#' @references
#' Asparouhov, T., Masyn, K., & Muthen, B. (2006). Continuous time survival in
#' latent variable models. Proceedings of the Joint Statistical Meeting, ASA
#' Section on Biometrics, 180-187.
#'
#' Breslow, N. E. (1972). Contribution to the discussion of the paper by D. R.
#' Cox. Journal of the Royal Statistical Society, Series B, 34, 216-217.
#'
#' Friedman, M. (1982). Piecewise exponential models for survival data with
#' covariates. The Annals of Statistics, 10(1), 101-113.
#'
#' Kalbfleisch, J. D., & Prentice, R. L. (2002). The statistical analysis of
#' failure time data (2nd ed.). Wiley.
#'
#' Muthen, B., & Masyn, K. (2005). Discrete-time survival mixture analysis.
#' Journal of Educational and Behavioral Statistics, 30(1), 27-58.
#' @seealso
#' [mixture_regression()] for the arguments.
#' @examples
#' \donttest{
#' set.seed(1)
#' late <- rbinom(300, 1, 0.5)
#' dose <- rnorm(300)
#' months <- rweibull(300, shape = 2, scale = exp(1 + 2 * late + 0.4 * dose))
#' followed <- data.frame(months = pmin(months, 30),
#'                        ended = as.numeric(months <= 30), dose = dose)
#' fit <- mixture_regression(Surv(months, ended) ~ dose, data = followed,
#'                           n_classes = 2, family = "weibull",
#'                           n_starts = 2, seed = 1)
#' fit
#' get_results(fit, "hazard_ratios")
#' get_results(fit, "survival", times = c(6, 12, 24))
#' }
#' @name survival-mixtures
NULL

utils::globalVariables(c("survival", "class_label", "conf_low", "conf_high", "period", "time",
                         "std_error"))

#' The table names of a survival mixture
#' @param x The fit.
#' @noRd
.survmix_tables <- function(x) {
  aft <- identical(x$spec$type, "aft")
  c("coefficients",
    if (aft && !identical(x$spec$family, "exponential")) "scales",
    if (!aft || x$spec$family %in% c("exponential", "weibull")) "hazard_ratios",
    if (aft) "time_ratios", "survival", if (!aft) "baseline",
    "classes", "membership", "fit", "assignments", "starts")
}

#' Inference at the requested covariance type, reusing the stored one
#' @noRd
.survmix_resolve_inference <- function(x, vcov_type = NULL) {
  if (is.null(vcov_type)) return(x$inference %||% .survmix_inference(x, "observed"))
  vcov_type <- .latents_match_arg(vcov_type, c("observed", "robust", "opg"), "vcov_type")
  if (identical(x$inference$vcov_type, vcov_type)) return(x$inference)
  .survmix_inference(x, vcov_type)
}

#' Class and term of the packed regression parameters, in table order
#'
#' The rows of the coefficient table: per class its intercept against class
#' 1 (Cox) and its own coefficients, then the coefficients shared by every
#' class.
#' @return A data frame: `position` (in the packed vector), `class`, `term`.
#' @noRd
.survmix_coefficient_rows <- function(x) {
  layout <- x$layout
  k <- x$spec$n_classes
  terms <- colnames(x$spec$x)
  own <- !x$spec$common
  by_class <- lapply(seq_len(k), function(class) {
    position <- c(layout$alpha[[class]], layout$beta[own, class])
    term <- c("(Intercept)", terms[own])
    data.frame(position = position, class = rep(paste0("class_", class), length(position)),
               term = term, stringsAsFactors = FALSE)
  })
  shared <- data.frame(position = layout$beta[!own, 1L],
                       class = rep("common", sum(!own)), term = terms[!own],
                       stringsAsFactors = FALSE)
  rows <- do.call(rbind, c(by_class, list(shared)))
  rows[rows$position > 0L, , drop = FALSE]
}

#' Wald table of a linear map of the structural estimates
#'
#' @param jacobian Rows by structural parameters.
#' @return `.inference_wald()` of `jacobian %*% theta`, `NA` standard errors
#'   where the covariance is not available.
#' @noRd
.survmix_wald <- function(estimate, jacobian, inference, level) {
  .inference_wald(estimate, .survmix_delta_se(jacobian, inference$vcov), level)
}

#' Delta-method standard errors that leave out what has no covariance
#'
#' A parameter held at a boundary has `NA` variance; a quantity that involves
#' it has no standard error, the others keep theirs.
#' @param jacobian Quantities by parameters.
#' @param covariance The parameters' covariance, `NA` rows and columns for
#'   those without one.
#' @return One standard error per row of `jacobian`.
#' @noRd
.survmix_delta_se <- function(jacobian, covariance) {
  known <- !is.na(diag(covariance))
  std_error <- rep(NA_real_, nrow(jacobian))
  usable <- rowSums(abs(jacobian[, !known, drop = FALSE]) > 0) == 0
  if (any(known) && any(usable) && !anyNA(covariance[known, known])) {
    std_error[usable] <- .inference_delta_se(jacobian[usable, known, drop = FALSE],
                                             covariance[known, known, drop = FALSE])
  }
  std_error
}

#' Coefficients: accelerated failure time scale, or log hazard ratios (Cox)
#' @noRd
.survmix_coefficient_table <- function(x, level, inference) {
  rows <- .survmix_coefficient_rows(x)
  jacobian <- diag(length(inference$theta))[rows$position, , drop = FALSE]
  cbind(rows[c("class", "term")],
        .survmix_wald(unname(inference$theta[rows$position]), jacobian, inference, level))
}

#' Scale of log time per class, and the shape it implies
#'
#' The scale `sigma` multiplies the error of log time; the Weibull and
#' log-logistic shape is `1 / sigma`. Intervals are taken on the log scale.
#' @noRd
.survmix_scale_table <- function(x, level, inference) {
  position <- unique(x$layout$scale)
  class <- if (x$spec$scale_shared) "common" else paste0("class_", seq_along(position))
  log_scale <- unname(inference$theta[position])
  std_error <- sqrt(pmax(diag(inference$vcov)[position], 0))
  critical <- stats::qnorm(1 - (1 - level) / 2)
  scale <- data.frame(class = class, parameter = "scale", estimate = exp(log_scale),
                      conf_low = exp(log_scale - critical * std_error),
                      conf_high = exp(log_scale + critical * std_error),
                      stringsAsFactors = FALSE)
  if (identical(x$spec$family, "lognormal")) return(scale)
  shape <- data.frame(class = class, parameter = "shape", estimate = exp(-log_scale),
                      conf_low = exp(-log_scale - critical * std_error),
                      conf_high = exp(-log_scale + critical * std_error),
                      stringsAsFactors = FALSE)
  rbind(scale, shape)
}

#' Hazard ratios
#'
#' For the Cox model the exponentiated coefficients (a class's intercept is
#' its hazard against class 1 at equal predictors). For the Weibull and
#' exponential models, whose hazards are proportional too, the log hazard
#' ratio of a term is `-beta / sigma`, with a delta-method standard error.
#' @noRd
.survmix_hazard_table <- function(x, level, inference) {
  rows <- .survmix_coefficient_rows(x)
  n_theta <- length(inference$theta)
  jacobian <- diag(n_theta)[rows$position, , drop = FALSE]
  estimate <- unname(inference$theta[rows$position])
  if (identical(x$spec$type, "aft")) {
    rows <- .survmix_ratio_rows(x, rows[rows$term != "(Intercept)", , drop = FALSE])
    scaled <- which(rows$scale_position > 0L)
    log_scale <- numeric(nrow(rows))
    log_scale[scaled] <- inference$theta[rows$scale_position[scaled]]
    estimate <- -unname(inference$theta[rows$position]) * exp(-log_scale)
    jacobian <- matrix(0, nrow(rows), n_theta)
    jacobian[cbind(seq_len(nrow(rows)), rows$position)] <- -exp(-log_scale)
    jacobian[cbind(scaled, rows$scale_position[scaled])] <- -estimate[scaled]
  }
  wald <- .survmix_wald(estimate, jacobian, inference, level)
  data.frame(class = rows$class, term = rows$term, log_hazard_ratio = wald$estimate,
             std_error = wald$std_error, hazard_ratio = exp(wald$estimate),
             conf_low = exp(wald$conf_low), conf_high = exp(wald$conf_high),
             p_value = wald$p_value, stringsAsFactors = FALSE, row.names = NULL)
}

#' The coefficient rows of the hazard ratios of a Weibull or exponential fit
#'
#' Each row with the position of the log scale its ratio divides by. A
#' coefficient shared by classes with scales of their own has one hazard
#' ratio per class.
#' @param rows Coefficient rows without the intercepts.
#' @return `rows` with `scale_position` (zero for the exponential).
#' @noRd
.survmix_ratio_rows <- function(x, rows) {
  scale <- x$layout$scale
  classes <- paste0("class_", seq_along(scale))
  expanded <- lapply(seq_len(nrow(rows)), function(row) {
    shared <- identical(rows$class[[row]], "common")
    split <- shared && length(unique(scale)) > 1L
    index <- if (split) seq_along(scale) else
      if (shared) 1L else match(rows$class[[row]], classes)
    data.frame(position = rows$position[[row]],
               class = if (split) classes else rows$class[[row]],
               term = rows$term[[row]], scale_position = scale[index],
               stringsAsFactors = FALSE)
  })
  if (length(expanded) == 0L) return(cbind(rows, scale_position = integer()))
  do.call(rbind, expanded)
}

#' Time ratios of an accelerated failure time model: `exp(beta)`
#' @noRd
.survmix_time_table <- function(x, level, inference) {
  rows <- .survmix_coefficient_rows(x)
  rows <- rows[rows$term != "(Intercept)", , drop = FALSE]
  jacobian <- diag(length(inference$theta))[rows$position, , drop = FALSE]
  wald <- .survmix_wald(unname(inference$theta[rows$position]), jacobian, inference, level)
  data.frame(class = rows$class, term = rows$term, log_time_ratio = wald$estimate,
             std_error = wald$std_error, time_ratio = exp(wald$estimate),
             conf_low = exp(wald$conf_low), conf_high = exp(wald$conf_high),
             p_value = wald$p_value, stringsAsFactors = FALSE, row.names = NULL)
}

#' Log cumulative hazard of each class at given times and predictor values
#'
#' @param theta The full packed vector (baseline included).
#' @param times The times.
#' @param at One row of the predictor design.
#' @return A vector, times within classes: `log(-log S_k(t))`.
#' @noRd
.survmix_log_cumulative <- function(spec, layout, theta, times, at) {
  params <- .survmix_unpack(layout, theta)
  # The offset of `formula` is part of the linear predictor; the curve is
  # drawn at its mean, as at the predictors' means.
  eta <- as.vector(at %*% params$beta) + params$alpha + mean(spec$offset)
  unlist(lapply(seq_len(spec$n_classes), function(class) {
    .survmix_class_log_cumulative(spec, params, class, times, eta[[class]])
  }))
}

#' Log cumulative hazard of one class at a linear predictor
#' @param class The class.
#' @param times Times, recycled against `eta`.
#' @param eta The class's linear predictor(s), offset and intercept included.
#' @return `log(-log S(t))`, of the longer of `times` and `eta`.
#' @noRd
.survmix_class_log_cumulative <- function(spec, params, class, times, eta) {
  if (identical(spec$type, "cox")) {
    cumulative <- c(0, cumsum(exp(params$log_hazard[, class])))
    return(log(cumulative[findInterval(times, spec$event_times) + 1L]) + eta)
  }
  if (identical(spec$type, "piecewise")) {
    cumulative <- .survmix_exposure(times, spec$breaks)$exposure %*%
      exp(params$log_hazard[, class])
    return(log(as.vector(cumulative)) + eta)
  }
  if (identical(spec$type, "discrete")) {
    # -log S after period j: the sum of log(1 + exp(tau_l + eta)), l <= j.
    logit <- params$log_hazard[, class]
    return(unname(mapply(function(time, eta) {
      through <- seq_len(min(floor(time), length(logit)))
      log(sum(-stats::plogis(-(logit[through] + eta), log.p = TRUE)))
    }, times, eta)))
  }
  standardized <- (log(times) - eta) / exp(params$log_scale[[class]])
  log_survival <- switch(spec$family,
    lognormal = stats::pnorm(standardized, lower.tail = FALSE, log.p = TRUE),
    loglogistic = stats::plogis(-standardized, log.p = TRUE),
    -exp(standardized))
  log(-log_survival)
}

#' Survival curve of each class
#'
#' The class's survival function at the given times, for a person whose
#' predictors are at `at` (the means of the design columns by default).
#' Intervals are taken on the log cumulative hazard and mapped back, so they
#' stay within 0 and 1; a time before the first event of a Cox model, where
#' the estimate is 1, has none.
#' @param times `NULL` for 50 times from zero to the largest observed time
#'   (accelerated failure time) or for zero, every event time and the largest
#'   observed time (Cox, whose curve is constant between event times).
#' @return A data frame: `class`, `time`, `survival`, `conf_low`,
#'   `conf_high`, `cumulative_hazard`.
#' @noRd
.survmix_survival_table <- function(x, level, inference, times = NULL) {
  spec <- x$spec
  times <- times %||% if (spec$type %in% c("cox", "discrete")) {
    unique(c(0, spec$event_times, max(spec$time)))
  } else {
    seq(0, max(spec$time), length.out = 50L)
  }
  .latents_require("`times` must be non-negative finite numbers" =
                     is.numeric(times) && length(times) > 0L && all(is.finite(times)) &&
                     all(times >= 0))
  at <- matrix(colMeans(spec$x), 1L)
  curve <- function(theta) .survmix_log_cumulative(spec, x$layout, theta, times, at)
  estimate <- curve(inference$full_theta)
  defined <- is.finite(estimate)
  std_error <- rep(NA_real_, length(estimate))
  working <- inference$working
  if (!all(is.na(working$vcov)) && any(defined)) {
    # Differentiated in the standardized coordinates of the fit, whose
    # covariance is well conditioned whatever the predictors' origin.
    jacobian <- .inference_numeric_jacobian(function(theta) {
      raw <- inference$full_theta + as.vector(working$map %*% (theta - working$theta))
      curve(raw)[defined]
    }, working$theta)
    std_error[defined] <- .survmix_delta_se(jacobian, working$vcov)
  }
  critical <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(class = rep(paste0("class_", seq_len(spec$n_classes)), each = length(times)),
             time = rep(times, spec$n_classes), survival = exp(-exp(estimate)),
             conf_low = exp(-exp(estimate + critical * std_error)),
             conf_high = exp(-exp(estimate - critical * std_error)),
             cumulative_hazard = exp(estimate), stringsAsFactors = FALSE)
}

#' Baseline hazard of a Cox mixture: one row per event time
#'
#' For a piecewise exponential mixture, one row per interval of the baseline.
#' @return A data frame: `time`, `n_events`, `hazard` (the jump),
#'   `cumulative_hazard` and `survival` (of class 1 at predictors zero). For
#'   the piecewise exponential: `interval`, `lower`, `upper`, `n_events`,
#'   `exposure` (the time at risk in the interval, summed over the rows),
#'   `hazard` (per unit of time) and its Wald interval, taken on the log
#'   scale, `cumulative_hazard` and `survival` at `upper` (at the largest
#'   observed time for the last interval).
#' @noRd
.survmix_baseline_table <- function(x, level = 0.95, inference = NULL) {
  if (identical(x$spec$type, "piecewise")) {
    return(.survmix_piecewise_table(x, level, inference))
  }
  if (identical(x$spec$type, "discrete")) {
    # One row per period: the hazard is a probability, the survival function
    # the product of its complements.
    logit <- x$params$log_hazard[, 1L]
    return(data.frame(period = x$spec$event_times,
                      at_risk = unname(colSums(x$spec$at_risk)),
                      n_events = tabulate(x$spec$event_index, x$spec$n_event_times),
                      logit = logit, hazard = stats::plogis(logit),
                      survival = cumprod(stats::plogis(-logit))))
  }
  hazard <- exp(x$params$log_hazard[, 1L])
  data.frame(time = x$spec$event_times,
             n_events = tabulate(x$spec$event_index, x$spec$n_event_times),
             hazard = hazard, cumulative_hazard = cumsum(hazard),
             survival = exp(-cumsum(hazard)))
}

#' Baseline hazard of a piecewise exponential mixture: one row per interval
#' @param inference The inference, or `NULL` (no standard errors).
#' @return A data frame, as described in `.survmix_baseline_table()`.
#' @noRd
.survmix_piecewise_table <- function(x, level, inference) {
  spec <- x$spec
  position <- x$layout$hazard[, 1L]
  log_hazard <- x$params$log_hazard[, 1L]
  std_error <- if (is.null(inference)) rep(NA_real_, length(position)) else
    sqrt(pmax(diag(inference$vcov)[position], 0))
  critical <- stats::qnorm(1 - (1 - level) / 2)
  lower <- c(0, spec$breaks)
  upper <- c(spec$breaks, Inf)
  width <- pmin(upper, max(spec$time)) - lower
  cumulative <- cumsum(exp(log_hazard) * pmax(width, 0))
  data.frame(interval = seq_along(position), lower = lower, upper = upper,
             n_events = tabulate(spec$event_index, spec$n_event_times),
             exposure = colSums(spec$exposure), hazard = exp(log_hazard),
             std_error = exp(log_hazard) * std_error,
             conf_low = exp(log_hazard - critical * std_error),
             conf_high = exp(log_hazard + critical * std_error),
             cumulative_hazard = cumulative, survival = exp(-cumulative))
}

#' Classes: share, expected count, rows assigned, mean posterior of those
#' @noRd
.survmix_class_table <- function(x) {
  k <- x$spec$n_classes
  assigned <- max.col(x$posterior, ties.method = "first")
  highest <- x$posterior[cbind(seq_len(x$spec$n), assigned)]
  data.frame(class = paste0("class_", seq_len(k)), share = colMeans(x$posterior),
             count = colSums(x$posterior), n_assigned = tabulate(assigned, k),
             mean_posterior = vapply(seq_len(k), function(class) {
               if (any(assigned == class)) mean(highest[assigned == class]) else NA_real_
             }, numeric(1)), stringsAsFactors = FALSE)
}

#' Membership logits against class 1
#' @noRd
.survmix_membership_table <- function(x, level, inference) {
  layout <- x$layout
  position <- as.vector(layout$gamma)
  k <- x$spec$n_classes
  terms <- colnames(x$spec$z)
  if (k == 1L) {
    # One class has no membership model: the table has its columns and no row.
    return(cbind(data.frame(model = character(), class = character(), term = character(),
                            reference = character(), stringsAsFactors = FALSE),
                 .inference_wald(numeric(), numeric(), level), odds_ratio = numeric()))
  }
  jacobian <- diag(length(inference$theta))[position, , drop = FALSE]
  wald <- .survmix_wald(unname(inference$theta[position]), jacobian, inference, level)
  term <- rep(terms, each = k - 1L)
  cbind(data.frame(model = rep("class", length(position)),
                   class = rep(paste0("class_", seq_len(k)[-1L]), length(terms)),
                   term = term, reference = rep("class_1", length(position)),
                   stringsAsFactors = FALSE),
        wald, odds_ratio = ifelse(term == "(Intercept)", NA_real_, exp(wald$estimate)))
}

#' Fit statistics
#'
#' The baseline jumps of a Cox model are not counted among the parameters of
#' the information criteria (as Mplus and Latent GOLD do not count them).
#' @noRd
.survmix_fit_table <- function(x) {
  spec <- x$spec
  n <- spec$n
  posterior <- x$posterior
  uncertainty <- -sum(ifelse(posterior > 0, posterior * log(posterior), 0))
  deviance <- -2 * x$log_likelihood
  out <- data.frame(
    family = spec$family, n_classes = spec$n_classes, n_observations = n,
    n_events = spec$n_events, log_likelihood = x$log_likelihood,
    n_parameters = x$n_parameters, aic = deviance + 2 * x$n_parameters,
    bic = deviance + log(n) * x$n_parameters,
    sabic = deviance + log((n + 2) / 24) * x$n_parameters,
    icl = deviance + log(n) * x$n_parameters + 2 * uncertainty,
    entropy = if (spec$n_classes > 1L) 1 - uncertainty / (n * log(spec$n_classes)) else
      NA_real_,
    smallest_share = min(colMeans(posterior)), converged = x$converged,
    iterations = x$iterations, n_starts = nrow(x$starts),
    n_best_replicated = x$n_best_replicated, boundary = length(x$boundary) > 0L,
    vcov_type = x$inference$vcov_type %||% "none", stringsAsFactors = FALSE)
  if (identical(spec$type, "cox")) out$n_event_times <- spec$n_event_times
  out
}

#' Most likely class of every fitted row
#' @noRd
.survmix_assignment_table <- function(x) {
  k <- x$spec$n_classes
  assigned <- max.col(x$posterior, ties.method = "first")
  probabilities <- as.data.frame(x$posterior)
  names(probabilities) <- paste0("probability_class_", seq_len(k))
  cbind(data.frame(row = x$spec$kept_rows, class = assigned,
                   posterior = x$posterior[cbind(seq_len(x$spec$n), assigned)]),
        probabilities)
}

#' One table of a survival mixture, with its printed layout
#' @noRd
.survmix_table <- function(x, what, level = 0.95, vcov_type = NULL, times = NULL) {
  # The hazards of a piecewise-constant baseline are parameters with errors.
  needs_inference <- what %in% c("coefficients", "scales", "hazard_ratios",
                                 "time_ratios", "survival", "membership") ||
    (identical(what, "baseline") && identical(x$spec$type, "piecewise"))
  inference <- if (needs_inference) .survmix_resolve_inference(x, vcov_type)
  table <- switch(what,
    coefficients = .survmix_coefficient_table(x, level, inference),
    scales = .survmix_scale_table(x, level, inference),
    hazard_ratios = .survmix_hazard_table(x, level, inference),
    time_ratios = .survmix_time_table(x, level, inference),
    survival = .survmix_survival_table(x, level, inference, times),
    baseline = .survmix_baseline_table(x, level, inference),
    classes = .survmix_class_table(x),
    membership = .survmix_membership_table(x, level, inference),
    fit = .survmix_fit_table(x),
    assignments = .survmix_assignment_table(x),
    starts = x$starts)
  .survmix_present(table, what, level, x)
}

#' Attach the printed layout of a table
#' @noRd
.survmix_present <- function(table, what, level, x) {
  column <- .latents_column
  percent <- format(100 * level)
  interval <- function(from) {
    column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"), "ci", from)
  }
  aft <- identical(x$spec$type, "aft")
  plan <- switch(what,
    coefficients = list(
      title = sprintf(if (aft) "Coefficients of log time (%s%% CI)" else
        "Log hazard ratios (%s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Estimate", "estimate"), interval("estimate"),
                     column("p", "p_value", "p"))),
    scales = list(
      title = sprintf("Scale of log time (%s%% CI)", percent),
      display = list(column("Class", "class", "label"),
                     column("Parameter", "parameter", "label"),
                     column("Estimate", "estimate"), interval("estimate"))),
    hazard_ratios = list(
      title = sprintf("Hazard ratios (%s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Hazard ratio", "hazard_ratio"), interval("hazard_ratio"),
                     column("p", "p_value", "p"))),
    time_ratios = list(
      title = sprintf("Time ratios (%s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Time ratio", "time_ratio"), interval("time_ratio"),
                     column("p", "p_value", "p"))),
    survival = list(
      title = sprintf("Class survival curves at the predictors' means (%s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Time", "time"),
                     column("Survival", "survival", "share"), interval("survival"))),
    classes = list(
      title = "Classes",
      display = list(column("Class", "class", "label"), column("Share", "share", "share"),
                     column("Expected", "count"),
                     column("Rows assigned", "n_assigned", "integer"),
                     column("Avg. posterior", "mean_posterior", "share"))),
    membership = list(
      title = sprintf("Class membership (log odds against Class 1, %s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Estimate", "estimate"), interval("estimate"),
                     column("p", "p_value", "p"))),
    baseline = list(title = if (identical(x$spec$type, "piecewise")) {
      "Baseline hazard per interval (class 1, predictors at zero)"
    } else {
      "Baseline hazard (class 1, predictors at zero)"
    },
                    display = NULL),
    fit = list(title = "Model fit", display = NULL),
    assignments = list(title = "Class assignments", display = NULL),
    starts = list(title = "Starts", display = NULL))
  .latents_table(table, level, plan$title, plan$display)
}

#' Tables of a survival mixture
#'
#' @param x A `latents_survival_mixture` fit.
#' @param what The table: `"coefficients"` (default), `"scales"`,
#'   `"hazard_ratios"`, `"time_ratios"`, `"survival"`, `"baseline"`,
#'   `"classes"`, `"membership"`, `"fit"`, `"assignments"`, `"starts"`, or
#'   `"all"`.
#' @param level Confidence level.
#' @param vcov_type `NULL` for the covariance stored with the fit, or
#'   `"observed"`, `"robust"` or `"opg"`.
#' @param times For `"survival"`: the times of the curves.
#' @param ... Unused.
#' @return A data frame (a list of them for `"all"`).
#' @noRd
#' @export
get_results.latents_survival_mixture <- function(x, what = "coefficients", level = 0.95,
                                                 vcov_type = NULL, times = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "A survival mixture's tables take `level`, `vcov_type` and `times`."))
  what <- .multilpa_match_table(what, .survmix_tables(x))
  .mixture_require_level(level)
  if (identical(what, "all")) {
    tables <- .survmix_tables(x)
    return(.latents_relabel(stats::setNames(lapply(tables, function(table) {
      .survmix_table(x, table, level, vcov_type, times)
    }), tables), x))
  }
  .latents_relabel(.survmix_table(x, what, level, vcov_type, times), x, what)
}

#' @noRd
#' @param row.names,optional Unused; for the generic.
#' @export
as.data.frame.latents_survival_mixture <- function(x, row.names = NULL, optional = FALSE,
                                                   what = "coefficients", ...) {
  .latents_unrounded(get_results.latents_survival_mixture(x, what = what, ...))
}

#' One-line description of the model
#' @noRd
.survmix_describe <- function(spec) {
  switch(spec$family,
    cox = "Cox regressions (non-parametric baseline hazard, proportional across classes)",
    piecewise_exponential = sprintf(paste(
      "piecewise exponential regressions (baseline hazard constant on %d interval%s,",
      "proportional across classes)"), spec$n_event_times,
      if (spec$n_event_times == 1L) "" else "s"),
    discrete_survival = paste("discrete-time hazard regressions (period logits shared",
                              "by the classes, proportional odds)"),
    sprintf("%s accelerated failure time regressions",
            c(exponential = "exponential", weibull = "Weibull", lognormal = "log-normal",
              loglogistic = "log-logistic")[[spec$family]]))
}

#' @noRd
#' @export
print.latents_survival_mixture <- function(x, digits = 4L, ...) {
  fit <- .survmix_fit_table(x)
  cat(sprintf("Mixture of %s: %d class%s\n", .survmix_describe(x$spec), fit$n_classes,
              if (fit$n_classes == 1L) "" else "es"))
  cat(paste(deparse(x$spec$formula), collapse = " "), "\n")
  cat(sprintf("%d rows, %d events | log likelihood %.4f | BIC %.2f%s\n",
              fit$n_observations, fit$n_events, fit$log_likelihood, fit$bic,
              if (fit$n_classes > 1L) sprintf(" | entropy %.3f", fit$entropy) else ""))
  cat(sprintf("Converged: %s | iterations: %d | best likelihood reached by %d of %d starts\n",
              fit$converged, fit$iterations, fit$n_best_replicated, fit$n_starts))
  cat("\n")
  print(get_results(x, "classes"))
  cat("\n")
  print(get_results(x, "coefficients"))
  cat("\nEvery table: get_results(x, what = ), e.g.",
      paste(sprintf("\"%s\"", setdiff(.survmix_tables(x),
                                       c("coefficients", "classes"))[1:3]),
            collapse = ", "), "\n")
  invisible(x)
}

#' @noRd
#' @param object A `latents_survival_mixture` fit.
#' @export
summary.latents_survival_mixture <- function(object, level = 0.95, vcov_type = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "summary()",
                                   "It takes `level` and `vcov_type`.")
  .mixture_require_level(level)
  tables <- setdiff(.survmix_tables(object),
                    c("survival", "baseline", "assignments", "starts", "time_ratios"))
  tables <- c("fit", "classes", setdiff(tables, c("fit", "classes")))
  structure(.latents_relabel(stats::setNames(lapply(tables, function(table) {
    .survmix_table(object, table, level, vcov_type)
  }), tables), object), class = "summary_latents_survival_mixture")
}

#' @noRd
#' @export
print.summary_latents_survival_mixture <- function(x, ...) {
  invisible(lapply(x, function(table) {
    print(table)
    cat("\n")
  }))
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_survival_mixture <- function(x, what = "coefficients", ...) {
  .mixture_summary_results(x, what, list(...))
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_survival_mixture <- function(x, row.names = NULL,
                                                           optional = FALSE, ...) {
  .mixture_summary_results(x, "coefficients", list(...), "as.data.frame()")
}

#' @noRd
#' @export
coef.latents_survival_mixture <- function(object, ...) {
  .survmix_pack(object$layout, object$params)[seq_len(object$layout$n_structural)]
}

#' @noRd
#' @param type As `vcov_type`.
#' @export
vcov.latents_survival_mixture <- function(object, type = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  .survmix_resolve_inference(object, type)$vcov
}

#' @noRd
#' @param parm Parameter names or positions; all by default.
#' @export
confint.latents_survival_mixture <- function(object, parm, level = 0.95, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()", paste(
    "It uses the covariance stored with the fit; for another, use",
    "get_results(x, \"coefficients\", vcov_type = )."))
  .mixture_require_level(level)
  inference <- .survmix_resolve_inference(object)
  table <- .inference_wald(unname(inference$theta),
                           sqrt(pmax(diag(inference$vcov), 0)), level)
  out <- data.frame(parameter = names(inference$theta),
                    table[c("estimate", "conf_low", "conf_high")],
                    stringsAsFactors = FALSE)
  if (missing(parm)) return(out)
  out <- out[.mixture_confint_rows(parm, names(inference$theta)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @noRd
#' @export
logLik.latents_survival_mixture <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$spec$n,
            class = "logLik")
}

#' @noRd
#' @export
nobs.latents_survival_mixture <- function(object, ...) object$spec$n

#' The rows of a step function's graph
#'
#' A Cox survival curve is constant between event times: each value is held
#' to the next time, where the curve drops. Every row but a class's last is
#' repeated at the next time, so a path through the rows is the staircase.
#' @param table A survival table: `class`, `time` and the curve's columns.
#' @return `table` with the held rows added, in drawing order.
#' @noRd
.survmix_stairs <- function(table) {
  stairs <- lapply(split(table, table$class), function(rows) {
    rows <- rows[order(rows$time), , drop = FALSE]
    n <- nrow(rows)
    if (n < 2L) return(rows)
    held <- rows[-n, , drop = FALSE]
    held$time <- rows$time[-1L]
    out <- rbind(rows, held)
    out[order(c(2L * seq_len(n), 2L * seq_len(n - 1L) + 1L)), , drop = FALSE]
  })
  out <- do.call(rbind, stairs)
  rownames(out) <- NULL
  out
}

#' Plots of a survival mixture
#'
#' `"survival"`: each class's survival function at the predictors' means,
#' with its confidence band; classes differ in colour and in line type. A Cox
#' curve is drawn as the step function it is, dropping at the event times.
#' `"coefficients"`: the estimates with their intervals.
#' @param x A `latents_survival_mixture` fit.
#' @param what `"survival"` (default) or `"coefficients"`.
#' @param times The times to draw at; by default 50 from zero to the largest
#'   observed time, and for a Cox fit every event time. Given `times`, a Cox
#'   curve still drops at the event times between the first and the last.
#' @param level Confidence level of the bands.
#' @param main,subtitle Titles; defaults describe the view.
#' @param ... Unused.
#' @return A ggplot object.
#' @noRd
#' @export
plot.latents_survival_mixture <- function(x, what = c("survival", "coefficients"),
                                          times = NULL, level = 0.95, main = NULL,
                                          subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  what <- .latents_match_formal(what)
  .mixture_require_level(level)
  key <- .survmix_class_key(x)
  if (identical(what, "coefficients")) {
    table <- as.data.frame(get_results(.latents_unlabelled(x), "coefficients", level = level))
    # An estimate at a boundary has no interval to draw.
    return(.growth_plot_coefficients(x, key, level, main, subtitle,
                                     table = subset(table, !is.na(std_error))))
  }
  cox <- identical(x$spec$type, "cox")
  if (cox && !is.null(times)) {
    .latents_require("`times` must be non-negative finite numbers" =
                       is.numeric(times) && length(times) > 0L && all(is.finite(times)) &&
                       all(times >= 0))
    events <- x$spec$event_times
    times <- sort(unique(c(times, events[events >= min(times) & events <= max(times)])))
  }
  table <- as.data.frame(.survmix_survival_table(x, level, .survmix_resolve_inference(x),
                                                 times))
  if (cox) table <- .survmix_stairs(table)
  table$class_label <- key$label[match(table$class, key$class)]
  banded <- table[!is.na(table$conf_low) & !is.na(table$conf_high), , drop = FALSE]
  ggplot2::ggplot(table, ggplot2::aes(time, survival, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_ribbon(data = banded,
                         ggplot2::aes(ymin = conf_low, ymax = conf_high, fill = class_label),
                         alpha = 0.15, colour = NA) +
    # The rows are in drawing order (the staircase of a Cox curve repeats times).
    ggplot2::geom_path(linewidth = 0.9) +
    # Colour, fill and line type; the curves have no points, so no shape scale.
    utils::head(.growth_scales(key, legend = TRUE), 3L) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = x$spec$time_name, y = "Survival probability", colour = "Class",
                  linetype = "Class", fill = "Class") +
    .gg_titles(main, subtitle, "Class survival curves",
               sprintf("Survival function of each class at the predictors' means, %s%% band",
                       format(100 * level))) +
    ggplot2::theme_minimal(base_size = 12)
}

#' Designs of a survival mixture for new rows
#'
#' @param object The fit.
#' @param newdata A data frame with the predictors and membership covariates.
#' @return A list: `x`, `offset`, `z`, `z_offset`, as in the specification.
#' @noRd
.survmix_new_design <- function(object, newdata) {
  spec <- object$spec
  .latents_check_data_frame(newdata)
  build <- function(terms, xlevels, contrasts) {
    frame <- tryCatch(
      stats::model.frame(stats::delete.response(terms), newdata, xlev = xlevels,
                         na.action = stats::na.pass),
      error = function(e) {
        stop(errorCondition(sprintf(
          "`newdata` does not give the model's variables: %s", conditionMessage(e)),
          class = "latents_bad_data", call = NULL))
      })
    design <- stats::model.matrix(stats::delete.response(terms), frame,
                                  contrasts.arg = contrasts)
    list(design = design, offset = stats::model.offset(frame) %||% rep(0, nrow(newdata)))
  }
  regression <- build(spec$terms, spec$xlevels, spec$contrasts)
  membership <- build(spec$membership_design$terms, spec$membership_design$xlevels,
                      spec$membership_design$contrasts)
  complete <- stats::complete.cases(regression$design, regression$offset,
                                    membership$design, membership$offset)
  if (!all(complete)) {
    stop(errorCondition(sprintf(
      "%d rows of `newdata` have a missing predictor or membership covariate.",
      sum(!complete)), class = "latents_missing_data", call = NULL))
  }
  list(x = regression$design[, colnames(spec$x), drop = FALSE],
       offset = as.numeric(regression$offset),
       z = membership$design[, colnames(spec$z), drop = FALSE],
       z_offset = as.numeric(membership$offset))
}

#' Predictions of a survival mixture
#'
#' @param object A `latents_survival_mixture` fit.
#' @param newdata `NULL` for the fitted rows, or a data frame with the
#'   predictors and membership covariates; `"posterior"` and `"class"` also
#'   need the time and the event indicator of `Surv()`.
#' @param type `"class"` (default): the most likely class of each row given
#'   its time and event; `"posterior"`: its posterior class probabilities;
#'   `"survival"`: the probability of no event by each of `times`, for a
#'   person with the row's predictors.
#' @param times For `"survival"`: the times, positive and finite.
#' @param ... Unused.
#' @return A data frame. `"class"`: `row`, `class`, `posterior`.
#'   `"posterior"`: `row` and `probability_class_1`, ... `"survival"`: one row
#'   per row and time, with `row`, `time`, `survival` (over the classes, each
#'   weighted by the row's membership probability, which uses the membership
#'   covariates and not the row's own time) and `survival_class_1`, ...
#'   `row` is the row of `data` (fitted rows) or of `newdata`.
#'   `latents_bad_data` when `newdata` lacks a variable, `latents_missing_data`
#'   when it has a missing value.
#' @noRd
#' @export
predict.latents_survival_mixture <- function(object, newdata = NULL,
                                             type = c("class", "posterior", "survival"),
                                             times = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "predict()",
                                   "It takes `newdata`, `type` and `times`.")
  type <- .latents_match_formal(type)
  spec <- object$spec
  k <- spec$n_classes
  fitted <- is.null(newdata)
  rows <- if (fitted) spec$kept_rows else seq_len(nrow(newdata))
  design <- if (fitted) spec[c("x", "offset", "z", "z_offset")] else
    .survmix_new_design(object, newdata)
  at <- utils::modifyList(spec, c(design, list(n = length(rows))))
  params <- object$params
  eta <- design$x %*% params$beta + design$offset +
    matrix(params$alpha, length(rows), k, byrow = TRUE)
  log_prior <- .survmix_log_prior(at, params)
  if (identical(type, "survival")) {
    .latents_require("`times` must be positive finite numbers (`type = \"survival\"`)" =
                       is.numeric(times) && length(times) > 0L && all(is.finite(times)) &&
                       all(times > 0))
    by_class <- vapply(seq_len(k), function(class) {
      exp(-exp(.survmix_class_log_cumulative(
        spec, params, class, rep(times, each = length(rows)),
        rep(eta[, class], length(times)))))
    }, numeric(length(rows) * length(times)))
    by_class <- matrix(by_class, ncol = k,
                       dimnames = list(NULL, paste0("survival_class_", seq_len(k))))
    prior <- exp(log_prior)[rep(seq_along(rows), length(times)), , drop = FALSE]
    return(data.frame(row = rep(rows, length(times)),
                      time = rep(times, each = length(rows)),
                      survival = rowSums(prior * by_class), by_class,
                      stringsAsFactors = FALSE))
  }
  posterior <- if (fitted) object$posterior else {
    response <- .survmix_response(spec$formula, newdata)
    usable <- !anyNA(response$time) && !anyNA(response$status) &&
      all(is.finite(response$time)) && all(response$time > 0)
    if (!usable) {
      stop(errorCondition(paste(
        "The times of `newdata` must be positive and finite and its event",
        "indicator complete to classify its rows."), class = "latents_bad_data",
        call = NULL))
    }
    # Class log densities up to a term the classes share: the Cox baseline's
    # jump at the row's time is the same in every class.
    log_density <- if (identical(spec$type, "cox")) {
      cumulative <- c(0, cumsum(exp(params$log_hazard[, 1L])))[
        findInterval(response$time, spec$event_times) + 1L]
      response$status * eta - cumulative * exp(eta)
    } else if (identical(spec$type, "piecewise")) {
      # The hazard of the row's interval is the same in every class too.
      cumulative <- as.vector(.survmix_exposure(response$time, spec$breaks)$exposure %*%
                                exp(params$log_hazard[, 1L]))
      response$status * eta - cumulative * exp(eta)
    } else {
      .survmix_pieces(utils::modifyList(at, list(log_time = log(response$time),
                                                 status = response$status)),
                      params)$log_density
    }
    joint <- log_prior + log_density
    top <- apply(joint, 1L, max)
    exp(joint - (top + log(rowSums(exp(joint - top)))))
  }
  if (identical(type, "posterior")) {
    colnames(posterior) <- paste0("probability_class_", seq_len(k))
    return(data.frame(row = rows, posterior, stringsAsFactors = FALSE))
  }
  class <- max.col(posterior, ties.method = "first")
  data.frame(row = rows, class = class,
             posterior = posterior[cbind(seq_along(rows), class)])
}

#' One row per class: share, label, colour, line type and shape
#' @noRd
.survmix_class_key <- function(x) {
  share <- colMeans(x$posterior)
  n_classes <- length(share)
  ordering <- order(-share, seq_len(n_classes))
  rank <- integer(n_classes)
  rank[ordering] <- seq_len(n_classes)
  label <- sprintf("%s (%s)",
                   .latents_names(x, "profiles", sprintf("Class %d", seq_len(n_classes))),
                   .gg_percent(share))
  data.frame(class = paste0("class_", seq_len(n_classes)), rank = rank, share = share,
             label = factor(label, levels = label[ordering]),
             colour = .latents_colours(x, "profiles",
                                       rep_len(.gg_class_palette, n_classes)[rank]),
             linetype = rep_len(c("solid", "dashed", "dotdash", "longdash", "twodash",
                                  "dotted"), n_classes)[rank],
             shape = rep_len(.gg_shapes, n_classes)[rank],
             stringsAsFactors = FALSE)
}
