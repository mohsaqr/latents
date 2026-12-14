# Step three for a time to an event with right censoring (STEP-10): the
# class-specific survival regression of a distal time, corrected for the
# classification errors of step one.
#
# Within true class t the time follows an accelerated failure time model,
# log T = mu_t + sigma_t e, with e extreme-value (Weibull; sigma = 1 for the
# exponential), normal or logistic: the survival mixtures' parametrization
# (R/survival-mixture.R), without predictors. With l_i(theta_t) the log
# density of an event or the log survival function of a censored time:
#
#   weighted (BCH, proportional, modal)   theta_t maximizes
#       Q_t = sum_i w_it l_i(theta_t),
#     with w the method's weights. BCH weights can be negative (Vermunt,
#     2010; Bolck, Croon and Hagenaars, 2004): Q_t is then a difference of
#     log likelihoods and need not have a maximum, so the estimate is the
#     root of the weighted score, accepted only where the weighted events
#     are positive and the Hessian of Q_t is negative definite; otherwise
#     the correction is refused (`latents_inseparable_classes`). Standard
#     errors are the sandwich of that estimating equation.
#   ml   L = sum_i log sum_t pi_t D[t, W_i] exp(l_i(theta_t)), with the class
#     sizes pi and the classification errors D of step one held fixed, as for
#     a continuous outcome (Vermunt, 2010; Bakk, Tekle and Vermunt, 2013).
#   two_stage   L = sum_i log sum_t p_it exp(l_i(theta_t)), with p_it the
#     posterior of class t for unit i in the stage-one model. It is the joint
#     log likelihood of the stage-one model and the time with the stage-one
#     parameters held at their estimates, less a constant (the stage-one log
#     likelihood): the two-stage joint estimator of Proust-Lima et al. (2023),
#     lcmm::externVar(method = "twoStageJoint"), and the two-step estimator
#     of Bakk and Kuha (2018). Standard errors hold stage one fixed.
#
# References: Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent
# structure models with categorical variables: one-step versus three-step
# estimators. Political Analysis, 12, 3-27. Vermunt, J. K. (2010). Latent
# class modeling with covariates: two improved three-step approaches.
# Political Analysis, 18, 450-469. Bakk, Z., Tekle, F. B., & Vermunt, J. K.
# (2013). Estimating the association between latent class membership and
# external variables using bias-adjusted three-step approaches. Sociological
# Methodology, 43, 272-311. Bakk, Z., & Kuha, J. (2018). Two-step estimation
# of models between latent classes and external variables. Psychometrika, 83,
# 871-892. Proust-Lima, C., Saulnier, T., Philipps, V., et al. (2023).
# Describing complex disease progression using joint latent class models for
# multivariate longitudinal markers and clinical endpoints. Statistics in
# Medicine, 42, 3996-4014.

#' The survival families of step three
#' @noRd
.step3_survival_families <- c("weibull", "exponential", "lognormal", "loglogistic")

#' Check the arguments of a survival distal outcome
#'
#' @param data,outcome,event,family,method,covariates,confounders,step_one,known,missing,variance
#'   As in [three_step()].
#' @param measured The columns that defined the classes of step one.
#' @return A list: `family`, and `data` with the event indicator numeric;
#'   raises `latents_bad_argument`, `latents_bad_data`, `latents_bad_outcome`
#'   (with `multilpa_indicator_reused` for an event indicator that defined
#'   the classes) or `latents_unsupported_three_step`.
#' @noRd
.step3_survival_check <- function(data, outcome, event, family, method, covariates,
                                  confounders, step_one, known, missing,
                                  variance = "varying", measured = character()) {
  bad <- function(..., class = "latents_bad_argument") {
    stop(errorCondition(paste(...), class = class, call = NULL))
  }
  if (!is.character(event) || length(event) != 1L || is.na(event)) {
    bad("`event` must name the column of the event indicator.")
  }
  if (!event %in% names(data)) {
    bad(sprintf("`event` names `%s`, which `data` does not have.%s", event,
                .latents_did_you_mean(event, names(data))), class = "latents_bad_data")
  }
  if (identical(event, outcome)) bad("`event` cannot be the `outcome` column.")
  if (event %in% measured) {
    bad(sprintf(paste(
      "`%s` helped define the fitted classes, so it is not the event indicator of",
      "a distal time."), event),
      class = c("multilpa_indicator_reused", "latents_bad_outcome"))
  }
  if (identical(family, "cox")) {
    bad("Step three fits a parametric survival model per class (\"weibull\",",
        "\"exponential\", \"lognormal\", \"loglogistic\"): a Cox model with a baseline",
        "hazard shared by the classes is not available here. For it, fit the classes",
        "and the time together (see ?`joint-survival`).",
        class = "latents_unsupported_three_step")
  }
  family <- .latents_match_arg(family %||% "weibull", .step3_survival_families, "family")
  if (identical(family, "exponential") && identical(variance, "equal")) {
    bad("`variance = \"equal\"` shares the scale of log time between the classes, and",
        "the exponential model has none.")
  }
  if (length(covariates) > 0L || length(confounders) > 0L) {
    bad("`covariates` and `confounders` are not available with a time to an event",
        "(`event`) yet.", class = "latents_unsupported_three_step")
  }
  if (known || identical(step_one, "estimated") || identical(method, "lanza")) {
    bad("A time to an event (`event`) is available for `step_one = \"fixed\"`, the",
        "methods \"bch\", \"ml\", \"two_stage\", \"proportional\" and \"modal\", and fits without known",
        "classes.", class = "latents_unsupported_three_step")
  }
  time <- data[[outcome]]
  status <- data[[event]]
  coded <- is.logical(status) ||
    (is.numeric(status) && all(status[!is.na(status)] %in% c(0, 1)))
  if (!coded) {
    bad("The event indicator `event` must be logical or coded 0 (censored) and 1",
        "(event).", class = "latents_bad_data")
  }
  if (!is.numeric(time) || any(time[!is.na(time)] <= 0) ||
      any(!is.finite(time[!is.na(time)]))) {
    bad("With `event`, `outcome` is a time: every value must be positive and finite.",
        class = "latents_bad_outcome")
  }
  if (!identical(missing, "exclude") && anyNA(status)) {
    bad("`event` must not be missing; `missing = \"exclude\"` leaves the units",
        "without the time or its indicator out of step three.",
        class = "latents_bad_data")
  }
  data[[event]] <- as.numeric(status)
  list(family = family, data = data)
}

#' Log density of a possibly censored time and its derivatives
#'
#' @param family The family.
#' @param time,status The times and their event indicators.
#' @param theta `c(mu, log sigma)`; the exponential has `mu` only.
#' @return A list: `log_density` and `score` (units by the coordinates of
#'   `theta`).
#' @noRd
.step3_survival_terms <- function(family, time, status, theta) {
  shaped <- !identical(family, "exponential")
  scale <- if (shaped) exp(theta[[2L]]) else 1
  standardized <- (log(time) - theta[[1L]]) / scale
  error <- .survmix_error(family, standardized, status)
  list(log_density = error$log_density - status * (log(scale) + log(time)),
       score = cbind(-error$slope / scale,
                     if (shaped) -error$slope * standardized - status))
}

#' Is a log likelihood flat as a class's location of log time grows?
#'
#' A class without an event of its own has every time censored in effect:
#' its log likelihood rises towards a bound as the location grows, and a
#' search stops on the flat part with a small gradient, at no maximum. The
#' rule is that of the survival mixtures (`.survmix_boundary()`): moving the
#' location up by one (times longer by a factor e) lowers the log likelihood
#' by less than 0.001.
#' @param value_at The log likelihood as a function of the coordinates.
#' @param theta The coordinates where the search stopped.
#' @param location The position of the class's location in `theta`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.step3_survival_flat <- function(value_at, theta, location = 1L) {
  moved <- theta
  moved[[location]] <- moved[[location]] + 1
  further <- value_at(moved)
  is.finite(further) && further >= value_at(theta) - 1e-3
}

#' Refuse a class without an event of its own
#'
#' @param flat Per class: whether its log likelihood is flat in the location
#'   (`.step3_survival_flat()`).
#' @param events The (weighted) events of every class.
#' @param how The weights, in words: `"proportional weights"`.
#' @return `NULL`, invisibly, or `latents_boundary_fit`.
#' @noRd
.step3_survival_require_events <- function(flat, events, how) {
  without <- which(flat)
  if (length(without) == 0L) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "Class %s has no event of its own: under the %s its events sum to %s, and",
    "its log likelihood does not fall as the location of log time grows. Every",
    "time of the class is censored in effect, so the search stopped on a flat",
    "likelihood, not at a maximum: the class has no survival model, under any",
    "method. Its times are censored before its events occur, or the classes are",
    "too many for the events."),
    paste(without, collapse = ", "), how,
    paste(format(signif(events[without], 2L), trim = TRUE), collapse = ", ")),
    class = "latents_boundary_fit", call = NULL))
}

#' The survival model of every unit pooled
#'
#' @return `c(mu, log sigma)` (`mu` alone for the exponential), with the
#'   attribute `estimable`.
#' @noRd
.step3_survival_pooled <- function(family, time, status) {
  fit <- .step3_survival_weighted(
    family, time, status, rep(1, length(time)),
    c(mean(log(time)), if (!identical(family, "exponential")) 0))
  structure(fit$theta, estimable = fit$estimable)
}

#' Root of the weighted score of one class
#'
#' @param weights One weight per unit; BCH weights can be negative.
#' @param start Starting coordinates.
#' @return A list: `theta`, `information` (minus the Hessian of the weighted
#'   log density), `events` (the weighted events), `flat` (the weighted log
#'   density does not fall as the location grows: `.step3_survival_flat()`),
#'   `estimable` (the search stopped at a stationary point with a negative
#'   definite Hessian, the weighted events are positive and the weighted log
#'   density is not flat) and `scores` (units by coordinates, weighted).
#' @noRd
.step3_survival_weighted <- function(family, time, status, weights, start) {
  n <- length(time)
  gradient <- function(theta) {
    colSums(weights * .step3_survival_terms(family, time, status, theta)$score)
  }
  fitted <- stats::optim(
    start, function(theta) {
      value <- -sum(weights * .step3_survival_terms(family, time, status, theta)$log_density)
      if (is.finite(value)) value / n else 1e100
    }, function(theta) -gradient(theta) / n, method = "BFGS",
    control = list(maxit = 500L, reltol = 1e-14))
  theta <- fitted$par
  hessian <- .inference_score_information(gradient, theta, 1e-5, scheme = "central",
                                          h_rule = "plus1")
  # `.inference_score_information()` returns minus the Jacobian: positive
  # definite at a maximum of the weighted log density.
  values <- eigen(hessian, symmetric = TRUE, only.values = TRUE)$values
  stationary <- all(is.finite(theta)) &&
    max(abs(gradient(theta))) / n <= 1e-6 * max(1, max(abs(theta)))
  events <- sum(weights * status)
  flat <- all(is.finite(theta)) && .step3_survival_flat(function(point) {
    sum(weights * .step3_survival_terms(family, time, status, point)$log_density)
  }, theta)
  list(theta = theta, information = hessian, events = events, flat = flat,
       estimable = fitted$convergence == 0L && stationary && all(is.finite(values)) &&
         min(values) > 1e-8 * max(values) && events > 0 && !flat && sum(weights) > 0,
       scores = weights * .step3_survival_terms(family, time, status, theta)$score)
}

#' The weighted step-three estimates of every class
#'
#' @param weights Units by classes.
#' @param refuse Whether a class without an estimate is an error rather than
#'   `NULL`: `latents_boundary_fit` for a class whose weighted log density is
#'   flat in its location under weights that are not negative (a class
#'   without events), `latents_inseparable_classes` otherwise.
#' @return A list: `theta` (coordinates by classes) and `influence` (units by
#'   coordinates, class after class), or `NULL`.
#' @noRd
.step3_survival_by_class <- function(family, time, status, weights, method, refuse = TRUE) {
  pooled <- .step3_survival_pooled(family, time, status)
  fits <- lapply(seq_len(ncol(weights)), function(class) {
    .step3_survival_weighted(family, time, status, weights[, class], as.vector(pooled))
  })
  estimable <- vapply(fits, `[[`, logical(1), "estimable")
  if (!all(estimable)) {
    if (!refuse) return(NULL)
    # With weights that are not negative a flat weighted log density is a
    # class without events. Negative BCH weights can make it rise without
    # bound for another reason, so BCH keeps the refusal of its correction.
    if (!identical(method, "bch")) {
      .step3_survival_require_events(vapply(fits, `[[`, logical(1), "flat"),
                                     vapply(fits, `[[`, numeric(1), "events"),
                                     sprintf("%s weights", method))
    }
    stop(errorCondition(sprintf(paste(
      "The %s weights do not give class %s a survival model: its weighted events",
      "are not positive, or its weighted log likelihood has no maximum%s. Use",
      "`method = \"ml\"`, which keeps every class a distribution."), method,
      paste(which(!estimable), collapse = ", "),
      if (identical(method, "bch")) paste(
        " (BCH weights are negative for the units assigned to other classes, and",
        "the classes are too poorly separated for this correction)") else ""),
      class = "latents_inseparable_classes", call = NULL))
  }
  list(theta = vapply(fits, `[[`, numeric(length(pooled)), "theta") |>
         matrix(length(pooled)),
       influence = do.call(cbind, lapply(fits, function(fit) {
         fit$scores %*% solve(fit$information)
       })))
}

#' The ML step-three model of a time to an event
#'
#' @param fixed Units by classes: the class size times the probability of the
#'   unit's assigned class in that class.
#' @param start Coordinates by classes.
#' @param shared Whether the classes share the scale of log time.
#' @return A list: `theta` (coordinates by classes), `log_likelihood`, `flat`
#'   (per class, `.step3_survival_flat()` of the log likelihood),
#'   `converged`, `responsibilities`, `information` and `scores` (units by
#'   free parameters: the locations, then the log scales).
#' @noRd
.step3_survival_ml <- function(family, time, status, fixed, start, shared) {
  n <- length(time)
  k <- ncol(fixed)
  shaped <- !identical(family, "exponential")
  log_fixed <- log(fixed)
  read <- function(free) {
    rbind(free[seq_len(k)],
          if (shaped) if (shared) rep(free[[k + 1L]], k) else free[k + seq_len(k)])
  }
  evaluate <- function(free) {
    theta <- read(free)
    terms <- lapply(seq_len(k), function(class) {
      .step3_survival_terms(family, time, status, theta[, class])
    })
    joint <- log_fixed + vapply(terms, `[[`, numeric(n), "log_density")
    top <- apply(joint, 1L, max)
    log_marginal <- top + log(rowSums(exp(joint - top)))
    responsibilities <- exp(joint - log_marginal)
    location <- vapply(seq_len(k), function(class) {
      responsibilities[, class] * terms[[class]]$score[, 1L]
    }, numeric(n))
    scale <- if (shaped) vapply(seq_len(k), function(class) {
      responsibilities[, class] * terms[[class]]$score[, 2L]
    }, numeric(n))
    list(log_likelihood = sum(log_marginal), responsibilities = responsibilities,
         scores = cbind(location, if (shaped) if (shared) rowSums(scale) else scale))
  }
  free <- c(start[1L, ], if (shaped) if (shared) mean(start[2L, ]) else start[2L, ])
  fitted <- stats::optim(
    free, function(point) {
      value <- -evaluate(point)$log_likelihood
      if (is.finite(value)) value / n else 1e100
    }, function(point) -colSums(evaluate(point)$scores) / n, method = "BFGS",
    control = list(maxit = 2000L, reltol = 1e-15))
  at <- evaluate(fitted$par)
  information <- .inference_score_information(
    function(point) colSums(evaluate(point)$scores), fitted$par, 1e-5, scheme = "central",
    h_rule = "plus1")
  flat <- vapply(seq_len(k), function(class) {
    .step3_survival_flat(function(point) evaluate(point)$log_likelihood, fitted$par, class)
  }, logical(1))
  list(theta = read(fitted$par), free = fitted$par, log_likelihood = at$log_likelihood,
       flat = flat,
       converged = fitted$convergence == 0L &&
         max(abs(colSums(at$scores))) / n <= 1e-6 * max(1, max(abs(fitted$par))),
       responsibilities = at$responsibilities, information = information,
       scores = at$scores)
}

#' Step three for a time to an event
#'
#' @param pieces The classified units (`posteriors`, `modal`, `n_classes`).
#' @param time,status The times and event indicators, one per unit.
#' @param family The survival family.
#' @param method `"bch"`, `"ml"`, `"two_stage"`, `"proportional"` or `"modal"`.
#' @param level,ci_level,contrast,adjust,vcov_type,variance As in
#'   [three_step()].
#' @return A `latents_table`: one row per class and parameter (`"location"`,
#'   the intercept of log time; `"scale"`; `"median"`, the median time), or
#'   the contrasts of the locations.
#' @noRd
.step3_survival <- function(pieces, time, status, family, method, level, ci_level,
                            contrast, adjust, vcov_type, variance) {
  k <- pieces$n_classes
  n <- length(time)
  shaped <- !identical(family, "exponential")
  shared <- shaped && identical(variance, "equal")
  quantile <- stats::qnorm(1 - (1 - ci_level) / 2)
  if (sum(status) < 1) {
    stop(errorCondition("No event is observed: every time is censored.",
                        class = "latents_bad_outcome", call = NULL))
  }
  likelihood <- method %in% c("ml", "two_stage")
  if (likelihood) {
    fixed <- if (identical(method, "two_stage")) {
      # Stage two of the two-stage joint estimator: the class of a unit has
      # its stage-one posterior as prior (a posterior of exactly zero is kept
      # off the log's bound).
      pmax(pieces$posteriors, 1e-300)
    } else {
      errors <- .multilpa_error_matrix(pieces)
      t(errors[, pieces$modal, drop = FALSE]) *
        matrix(.multilpa_step_sizes(pieces), n, k, byrow = TRUE)
    }
    # Starts: the posterior-weighted fits and the BCH fits, where they exist;
    # where neither does, the pooled model in every class.
    starts <- list(
      .step3_survival_by_class(family, time, status, pieces$posteriors, "proportional",
                               refuse = FALSE),
      .step3_survival_by_class(family, time, status,
                               .multilpa_step_weights(pieces, "bch"), "bch",
                               refuse = FALSE))
    starts <- starts[!vapply(starts, is.null, logical(1))]
    if (length(starts) == 0L) {
      pooled <- .step3_survival_pooled(family, time, status)
      if (!isTRUE(attr(pooled, "estimable"))) {
        stop(errorCondition(sprintf(paste(
          "The %d events do not give the times a %s model: its log likelihood has",
          "no maximum over every unit."), as.integer(sum(status)), family),
          class = "latents_bad_outcome", call = NULL))
      }
      starts <- list(list(theta = matrix(as.vector(pooled), length(pooled), k)))
    }
    runs <- lapply(starts, function(start) {
      .step3_survival_ml(family, time, status, fixed, start$theta, shared)
    })
    fit <- runs[[which.max(vapply(runs, `[[`, numeric(1), "log_likelihood"))]]
    # A class the model gives no event has a flat likelihood in its location:
    # where the search stops is not an estimate, whatever its gradient.
    .step3_survival_require_events(
      fit$flat, colSums(fit$responsibilities * status),
      if (identical(method, "two_stage")) "two-stage joint model" else "ML step-three model")
    if (!fit$converged) {
      warning(warningCondition(paste(
        "The step-three survival model did not converge, so its estimates are not",
        "a maximum."), class = "latents_unconverged", call = NULL))
    }
    theta <- fit$theta
    inverse <- .mixture_invert(fit$information)
    # Free parameters to the coordinates of each class, class after class.
    at <- function(class) {
      c(class, if (shaped) if (shared) k + 1L else k + class)
    }
    columns <- unlist(lapply(seq_len(k), at))
    clustered <- if (identical(vcov_type, "observed")) {
      # A singular information (warned of by `.mixture_invert()`) leaves the
      # standard errors missing.
      root <- if (anyNA(inverse)) inverse else chol(inverse)
      root[, columns, drop = FALSE]
    } else {
      .multilpa_step_clusters((fit$scores %*% inverse)[, columns, drop = FALSE], pieces,
                              vcov_type)
    }
    effective <- colSums(fit$responsibilities)
    events <- colSums(fit$responsibilities * status)
  } else {
    weights <- .multilpa_step_weights(pieces, method)
    fitted <- .step3_survival_by_class(family, time, status, weights, method)
    theta <- fitted$theta
    clustered <- .multilpa_step_clusters(fitted$influence, pieces, vcov_type)
    effective <- colSums(weights)^2 / colSums(weights^2)
    events <- colSums(weights * status)
  }
  p <- nrow(theta)
  location <- (seq_len(k) - 1L) * p + 1L
  if (identical(contrast, "overall")) {
    return(.multilpa_step_overall(theta[1L, ], clustered[, location, drop = FALSE], k,
                                  level, method, vcov_type))
  }
  if (identical(contrast, "pairs")) {
    return(.multilpa_step_pairs(theta[1L, ], clustered[, location, drop = FALSE], level,
                                method, quantile, adjust, vcov_type))
  }
  # The median time: exp(mu + sigma q), q the median of the error.
  median_error <- if (family %in% c("weibull", "exponential")) log(log(2)) else 0
  rows <- do.call(rbind, lapply(seq_len(k), function(class) {
    own <- clustered[, (class - 1L) * p + seq_len(p), drop = FALSE]
    covariance <- crossprod(own)
    mu <- theta[1L, class]
    sigma <- if (shaped) exp(theta[2L, class]) else 1
    log_median <- mu + sigma * median_error
    jacobian <- c(1, if (shaped) sigma * median_error)
    error_log_median <- sqrt(max(sum(jacobian * (covariance %*% jacobian)), 0))
    error_location <- sqrt(covariance[1L, 1L])
    scale_row <- if (shaped) {
      error_log_scale <- sqrt(covariance[2L, 2L])
      data.frame(parameter = "scale", estimate = sigma,
                 standard_error = sigma * error_log_scale,
                 conf_low = sigma * exp(-quantile * error_log_scale),
                 conf_high = sigma * exp(quantile * error_log_scale))
    }
    cbind(class = class, rbind(
      data.frame(parameter = "location", estimate = mu, standard_error = error_location,
                 conf_low = mu - quantile * error_location,
                 conf_high = mu + quantile * error_location),
      scale_row,
      data.frame(parameter = "median", estimate = exp(log_median),
                 standard_error = exp(log_median) * error_log_median,
                 conf_low = exp(log_median - quantile * error_log_median),
                 conf_high = exp(log_median + quantile * error_log_median))),
      effective_n = effective[[class]], events = events[[class]])
  }))
  result <- cbind(level = level, method = method, family = family, rows,
                  stringsAsFactors = FALSE)
  rownames(result) <- NULL
  attr(result, "vcov_type") <- vcov_type
  attr(result, "family") <- family
  if (likelihood) {
    attr(result, "variance") <- variance
    attr(result, "log_likelihood") <- fit$log_likelihood
  }
  column <- .latents_column
  .latents_table(result, ci_level,
                 sprintf("Time to the event by class (%s, %s, %s%% CI)", method, family,
                         format(100 * ci_level)),
                 list(column("Class", "class", "integer"),
                      column("Parameter", "parameter", "label"),
                      column("Estimate", "estimate"),
                      column(sprintf("%s%% CI", format(100 * ci_level)),
                             c("conf_low", "conf_high"), "ci", "estimate"),
                      column("SE", "standard_error"),
                      column("Effective n", "effective_n"), column("Events", "events")))
}
