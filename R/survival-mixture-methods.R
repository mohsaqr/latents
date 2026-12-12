# Tables, accessors and S3 methods of continuous-time survival mixtures
# (mixture_regression(family = "exponential", "weibull", "lognormal",
# "loglogistic" or "cox")).

#' Mixtures of survival regressions
#'
#' `mixture_regression()` with a survival `family` fits a latent class model
#' of a time to an event with right censoring: classes of persons whose
#' survival times follow different regressions. The outcome is written
#' `Surv(time, event)` in `formula`, the event indicator 1 (or `TRUE`) for an
#' event and 0 (or `FALSE`) for a right-censored time; the call is read by
#' latents, so the survival package is not needed.
#'
#' Class membership follows a multinomial logit in the `membership`
#' covariates, class 1 the reference. Within class \eqn{k}:
#' \describe{
#'   \item{`"weibull"`, `"exponential"`, `"lognormal"`, `"loglogistic"`}{An
#'     accelerated failure time model, \eqn{\log T = x'\beta_k + \sigma_k
#'     \epsilon}{log T = x' beta_k + sigma_k e}, with \eqn{\epsilon}{e}
#'     standard extreme-value (Weibull; \eqn{\sigma = 1} for the
#'     exponential), normal or logistic: the parametrization of
#'     `survival::survreg()`. `variance = "equal"` shares the scale
#'     \eqn{\sigma} between the classes. A coefficient is a difference in
#'     log time; `get_results(fit, "time_ratios")` exponentiates it, and for
#'     the Weibull and exponential families, whose hazards are proportional,
#'     `"hazard_ratios"` gives \eqn{\exp(-\beta / \sigma)}{exp(-beta / sigma)}
#'     with a delta-method interval. `"scales"` has \eqn{\sigma_k}{sigma_k}
#'     and the shape \eqn{1 / \sigma_k}{1 / sigma_k}.}
#'   \item{`"cox"`}{The hazard \eqn{h_k(t \mid x) = h_0(t) \exp(\alpha_k +
#'     x'\beta_k)}{h_k(t | x) = h0(t) exp(alpha_k + x' beta_k)}, with
#'     \eqn{\alpha_1 = 0}{alpha_1 = 0} and a non-parametric baseline hazard
#'     shared by the classes: its cumulative hazard is a step function with a
#'     jump at every distinct event time (Breslow), as in Mplus (`SURVIVAL`
#'     with a non-parametric baseline, User's Guide example 7.30) and Latent
#'     GOLD (`cox`). Coefficients are log hazard ratios; a class's
#'     `(Intercept)` is its log hazard against class 1 at equal predictors.
#'     `"baseline"` has the jumps. A baseline of its own for every class is
#'     not offered: with the survival time as the only outcome, that
#'     likelihood is maximized by giving each event time's jump to one class.}
#'   \item{`"discrete_survival"`}{The discrete-time model of Muthen and Masyn
#'     (2005): the time is the number of the period (1, 2, ...) of the event
#'     or the censoring, and the hazard of period \eqn{j} is \eqn{\mathrm{logit}\,
#'     h_{kj}(x) = \tau_{kj} + x'\beta_k}{logit h_kj(x) = tau_kj + x' beta_k},
#'     a free logit per class and period (terms `period1`, `period2`, ...).
#'     The fit builds the person-period rows itself (Mplus's `DATA SURVIVAL`)
#'     and is the binomial mixture regression of those rows with one class
#'     per person, so every table of that model applies; `"hazards"` and
#'     `"survival"` add each class's hazard and survival function per period.
#'     Name the predictors in `common` for effects shared by the classes
#'     (Mplus example 8.16).}
#' }
#' A predictor named in `common` has one coefficient for all classes.
#' `get_results(fit, "survival", times = )` gives each class's survival
#' function at the predictors' means, with an interval taken on the log
#' cumulative hazard, and `plot(fit)` draws it.
#'
#' @section Estimation:
#' EM from several starts (`n_starts` random ones and, under `search =
#' "informed"`, one that splits the rows on the residuals of the one-class
#' regression): every start runs 50 iterations, the three best run to
#' convergence (a change of the log likelihood below `tol` per row) and are
#' finished by a quasi-Newton search on the log likelihood with its exact
#' gradient. In the Cox model the M-step maximizes the weighted partial
#' likelihood and updates the baseline by the weighted Breslow estimator
#' (profile-likelihood EM). A start in which a class empties, or the scale
#' of a class falls under `sqrt(min_variance)` times the standard deviation
#' of the log event times (the likelihood is unbounded there), is set aside.
#' The log likelihood of a Cox fit is that of the step-function baseline, in
#' which each event contributes its jump; Mplus reports the same likelihood
#' with the jump divided by the time since the previous distinct observed
#' time, a constant of the data. The baseline jumps are not counted in
#' `n_parameters` or the information criteria (as in Mplus and Latent GOLD).
#'
#' @section Standard errors:
#' `vcov_type = "observed"` (default) inverts the observed information, the
#' negative Jacobian of the exact score. For the Cox model the information
#' includes the baseline jumps, and the covariance of the coefficients is
#' the corresponding block of its inverse; with one class this is the
#' covariance of the partial likelihood. `"robust"` is the sandwich with the
#' rows' scores; `"opg"` is available for the parametric families.
#'
#' @section Identification:
#' A mixture of survival regressions is identified through the parametric
#' form of the classes or through the predictors. A Cox or discrete-time
#' mixture without any predictor or membership covariate is refused
#' (`latents_not_identified`): a non-parametric baseline, or a free hazard
#' per period, fits any survival curve with one class. With predictors these
#' models are identified but often weakly: check the starts table, and
#' expect wide intervals where classes overlap.
#'
#' @section Not supported:
#' Sampling `weights`, `id` and `class_level` (several times per unit),
#' `random`, `known_class`, `constraints`, delayed entry and interval
#' censoring are refused with `latents_bad_argument`.
#'
#' @return A fit of class `latents_survival_mixture` (for the discrete-time
#'   family, `latents_discrete_survival`, which is also a
#'   `latents_mixture_regression`). [get_results()] returns its tables, each
#'   a data frame: `"coefficients"` (one row per class and term: `estimate`,
#'   `std_error`, `statistic`, `p_value`, `conf_low`, `conf_high`),
#'   `"scales"`, `"hazard_ratios"`, `"time_ratios"`, `"survival"` (one row
#'   per class and time: `survival`, `conf_low`, `conf_high`,
#'   `cumulative_hazard`), `"baseline"` (Cox: one row per event time),
#'   `"classes"`, `"membership"`, `"fit"`, `"assignments"` and `"starts"`.
#'   `print()`, `summary()`, `plot()`, `as.data.frame()`, `coef()`, `vcov()`,
#'   `confint()`, `logLik()` and `nobs()` apply.
#'
#' @references
#' Asparouhov, T., Masyn, K., & Muthen, B. (2006). Continuous time survival
#' in latent variable models. Proceedings of the Joint Statistical Meeting,
#' ASA Section on Biometrics, 180-187.
#'
#' Breslow, N. E. (1972). Contribution to the discussion of the paper by
#' D. R. Cox. Journal of the Royal Statistical Society, Series B, 34,
#' 216-217.
#'
#' Kalbfleisch, J. D., & Prentice, R. L. (2002). The statistical analysis of
#' failure time data (2nd ed.). Wiley.
#'
#' Muthen, B., & Masyn, K. (2005). Discrete-time survival mixture analysis.
#' Journal of Educational and Behavioral Statistics, 30(1), 27-58.
#'
#' @seealso [mixture_regression()] for the arguments.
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

utils::globalVariables(c("survival", "class_label", "conf_low", "conf_high", "period"))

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
  std_error <- if (anyNA(inference$vcov)) rep(NA_real_, length(estimate)) else
    .inference_delta_se(jacobian, inference$vcov)
  .inference_wald(estimate, std_error, level)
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
  eta <- as.vector(at %*% params$beta) + params$alpha
  per_class <- lapply(seq_len(spec$n_classes), function(class) {
    if (identical(spec$type, "cox")) {
      cumulative <- c(0, cumsum(exp(params$log_hazard[, class])))
      return(log(cumulative[findInterval(times, spec$event_times) + 1L]) + eta[[class]])
    }
    standardized <- (log(times) - eta[[class]]) / exp(params$log_scale[[class]])
    log_survival <- switch(spec$family,
      lognormal = stats::pnorm(standardized, lower.tail = FALSE, log.p = TRUE),
      loglogistic = stats::plogis(-standardized, log.p = TRUE),
      -exp(standardized))
    log(-log_survival)
  })
  unlist(per_class)
}

#' Survival curve of each class
#'
#' The class's survival function at the given times, for a person whose
#' predictors are at `at` (the means of the design columns by default).
#' Intervals are taken on the log cumulative hazard and mapped back, so they
#' stay within 0 and 1; a time before the first event of a Cox model, where
#' the estimate is 1, has none.
#' @param times `NULL` for 50 times from zero to the largest observed time.
#' @return A data frame: `class`, `time`, `survival`, `conf_low`,
#'   `conf_high`, `cumulative_hazard`.
#' @noRd
.survmix_survival_table <- function(x, level, inference, times = NULL) {
  spec <- x$spec
  times <- times %||% seq(0, max(spec$time), length.out = 50L)
  .latents_require("`times` must be non-negative finite numbers" =
                     is.numeric(times) && length(times) > 0L && all(is.finite(times)) &&
                     all(times >= 0))
  at <- matrix(colMeans(spec$x), 1L)
  curve <- function(theta) .survmix_log_cumulative(spec, x$layout, theta, times, at)
  estimate <- curve(inference$full_theta)
  defined <- is.finite(estimate)
  std_error <- rep(NA_real_, length(estimate))
  if (!anyNA(inference$full_vcov) && any(defined)) {
    jacobian <- .inference_numeric_jacobian(function(theta) curve(theta)[defined],
                                            inference$full_theta)
    std_error[defined] <- .inference_delta_se(jacobian, inference$full_vcov)
  }
  critical <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(class = rep(paste0("class_", seq_len(spec$n_classes)), each = length(times)),
             time = rep(times, spec$n_classes), survival = exp(-exp(estimate)),
             conf_low = exp(-exp(estimate + critical * std_error)),
             conf_high = exp(-exp(estimate - critical * std_error)),
             cumulative_hazard = exp(estimate), stringsAsFactors = FALSE)
}

#' Baseline hazard of a Cox mixture: one row per event time
#' @return A data frame: `time`, `n_events`, `hazard` (the jump),
#'   `cumulative_hazard` and `survival` (of class 1 at predictors zero).
#' @noRd
.survmix_baseline_table <- function(x) {
  hazard <- exp(x$params$log_hazard[, 1L])
  data.frame(time = x$spec$event_times,
             n_events = tabulate(x$spec$event_index, x$spec$n_event_times),
             hazard = hazard, cumulative_hazard = cumsum(hazard),
             survival = exp(-cumsum(hazard)))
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
    n_best_replicated = x$n_best_replicated,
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
  needs_inference <- what %in% c("coefficients", "scales", "hazard_ratios",
                                 "time_ratios", "survival", "membership")
  inference <- if (needs_inference) .survmix_resolve_inference(x, vcov_type)
  table <- switch(what,
    coefficients = .survmix_coefficient_table(x, level, inference),
    scales = .survmix_scale_table(x, level, inference),
    hazard_ratios = .survmix_hazard_table(x, level, inference),
    time_ratios = .survmix_time_table(x, level, inference),
    survival = .survmix_survival_table(x, level, inference, times),
    baseline = .survmix_baseline_table(x),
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
    baseline = list(title = "Baseline hazard (class 1, predictors at zero)",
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
  .latents_relabel(.survmix_table(x, what, level, vcov_type, times), x)
}

#' @noRd
#' @param row.names,optional Unused; for the generic.
#' @export
as.data.frame.latents_survival_mixture <- function(x, row.names = NULL, optional = FALSE,
                                                   what = "coefficients", ...) {
  get_results.latents_survival_mixture(x, what = what, ...)
}

#' One-line description of the model
#' @noRd
.survmix_describe <- function(spec) {
  switch(spec$family,
    cox = "Cox regressions (non-parametric baseline hazard, proportional across classes)",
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

#' Survival curves of the classes of a survival mixture
#'
#' Each class's survival function at the predictors' means, with its
#' confidence band. Classes differ in colour and in line type.
#' @param x A `latents_survival_mixture` fit.
#' @param times The times to draw at; 50 from zero to the largest observed
#'   time by default.
#' @param level Confidence level of the bands.
#' @param main,subtitle Titles; defaults describe the view.
#' @param ... Unused.
#' @return A ggplot object.
#' @noRd
#' @export
plot.latents_survival_mixture <- function(x, times = NULL, level = 0.95, main = NULL,
                                          subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  .mixture_require_level(level)
  key <- .survmix_class_key(x)
  table <- as.data.frame(.survmix_survival_table(x, level, .survmix_resolve_inference(x),
                                                 times))
  table$class_label <- key$label[match(table$class, key$class)]
  banded <- table[!is.na(table$conf_low) & !is.na(table$conf_high), , drop = FALSE]
  cox <- identical(x$spec$type, "cox")
  ggplot2::ggplot(table, ggplot2::aes(time, survival, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_ribbon(data = banded,
                         ggplot2::aes(ymin = conf_low, ymax = conf_high, fill = class_label),
                         alpha = 0.15, colour = NA) +
    (if (cox) ggplot2::geom_step(linewidth = 0.9) else ggplot2::geom_line(linewidth = 0.9)) +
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
