# Dropout models with classes for a growth mixture: not-missing-at-random
# sensitivity (ledger GRO-20, BEY-11). `mixture_regression(random =, dropout =)`
# keeps the fit it always returned, the model that treats missing occasions as
# missing at random, and adds a second model estimated jointly with
# discrete-time dropout indicators whose hazards differ by class (latent-class
# dropout, Roy 2003; Muthen, Asparouhov, Hunter and Leuchter 2011):
#
#   L_i = sum_k pi_k f_k(y_i) prod_{t at risk} h_kt^d_it (1 - h_kt)^(1 - d_it)
#
# with f_k the growth density of class k, d_it = 1 at the first occasion after
# the person's last observed one, and logit h_kt one free value per class and
# occasion (`"class"`) or a_k + b_k time_t (`"trend"`). The joint model starts
# from the missing-at-random fit and is maximized over the growth estimation
# vector (growth-mixture-inference.R) and the hazard logits together.
#
# `"selection"` is the Diggle and Kenward (1994) selection model with classes:
#
#   logit h_ikt = a_k + b_k time_t + c_k y_i,t-1 + d_k y_it
#
# where y_it is not observed at the occasion the person leaves. Given the
# class and the observed outcomes it is normal, with mean and variance from
# the posterior of the person's random effects, and the hazard is integrated
# over it by Gauss-Hermite quadrature.

#' The values of `dropout`
#' @noRd
.dropout_levels <- function() c("none", "class", "trend", "selection")

#' Check a request for a dropout model before anything is fitted
#'
#' @param dropout The matched value of `dropout`.
#' @param supported A named logical vector: each name says what the dropout
#'   model needs, `FALSE` where the call does not have it.
#' @return `NULL`, invisibly; a `latents_bad_argument` error otherwise.
#' @noRd
.dropout_check_arguments <- function(dropout, supported) {
  if (identical(dropout, "none") || all(supported)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "`dropout = \"%s\"` is a dropout model of a Gaussian growth mixture: it",
    "needs %s."), dropout, paste(names(supported)[!supported], collapse = "; ")),
    class = "latents_bad_argument", call = NULL))
}

#' The time variable whose distinct values are the occasions
#'
#' As for correlated residuals and trajectory plots: the first numeric
#' variable of `random`, or else of the formula's predictors.
#' @noRd
.dropout_time_name <- function(random, formula, data) {
  candidates <- unique(c(all.vars(random), all.vars(formula[[3L]])))
  numeric_ones <- candidates[vapply(candidates, function(v) is.numeric(data[[v]]),
                                    logical(1))]
  if (length(numeric_ones) == 0L) {
    stop(errorCondition(paste(
      "A dropout model reads its occasions from the time variable: the first",
      "numeric variable of `random`, or else of the formula's predictors.",
      "Neither has one."), class = "latents_bad_argument", call = NULL))
  }
  numeric_ones[1L]
}

#' Dropout indicators of the persons of a growth mixture
#'
#' Occasions are the sorted distinct times of the fitted rows. A person is at
#' risk at every occasion after the first up to the one after the last
#' observed, and drops out there when it exists. Occasions missing before the
#' last observed one are not dropout.
#'
#' @param group_index Person index of each fitted row.
#' @param times Time of each fitted row.
#' @param n_persons Number of persons.
#' @param dropout `"class"` or `"trend"`.
#' @return A list with `times` (occasions 2..T that are estimated), `event`
#'   and `at_risk` (persons by occasions, 0/1), `basis` (occasions by hazard
#'   coefficients) and `kind`.
#' @noRd
.dropout_design <- function(group_index, times, n_persons, dropout) {
  occasions <- sort(unique(times))
  n_occasions <- length(occasions)
  if (n_occasions < 2L) {
    stop(errorCondition("A dropout model needs at least two occasions.",
                        class = "latents_bad_argument", call = NULL))
  }
  last <- tapply(match(times, occasions), factor(group_index, seq_len(n_persons)), max) |>
    as.integer()
  later <- matrix(seq_len(n_occasions)[-1L], n_persons, n_occasions - 1L, byrow = TRUE)
  at_risk <- (later <= last + 1L) * 1
  event <- (later == last + 1L) * 1
  if (sum(event) == 0) {
    stop(errorCondition(paste(
      "No person drops out: every person is observed at the last occasion, so",
      "there is no dropout to model."), class = "latents_bad_data", call = NULL))
  }
  # With a logit per occasion, an occasion nobody leaves at has hazard zero
  # in every class: it is not a parameter.
  kept <- if (identical(dropout, "class")) colSums(event) > 0 else
    rep(TRUE, n_occasions - 1L)
  occasion_times <- occasions[-1L][kept]
  basis <- if (identical(dropout, "class")) diag(sum(kept)) else
    cbind(1, occasion_times)
  colnames(basis) <- if (identical(dropout, "class"))
    sprintf("occasion_%s", format(occasion_times, trim = TRUE)) else c("intercept", "time")
  list(times = occasion_times, event = event[, kept, drop = FALSE],
       at_risk = at_risk[, kept, drop = FALSE], basis = basis, kind = dropout,
       last = last, occasions = occasions)
}

#' Add what the selection model reads to a dropout design
#'
#' The outcome at the previous and at the current occasion of every occasion
#' a person stays at, and for the persons who leave: the last outcome and the
#' designs of the occasion they leave at (covariates other than time carried
#' forward from the last observed row).
#'
#' @param design The result of `.dropout_design()`.
#' @param fit The fitted growth mixture.
#' @param times Time of each fitted row.
#' @param time_name Name of the time column.
#' @param n_points Number of Gauss-Hermite nodes.
#' @return `design` with `previous`, `current`, `stay` (persons by occasions),
#'   `leavers` (their person index), `leaver_occasion`, `leaver_last`, the
#'   designs `x_new`, `z_new`, `random_new` and the quadrature `rule`.
#' @noRd
.dropout_selection_design <- function(design, fit, times, time_name, n_points = 21L) {
  spec <- fit$spec
  n_persons <- nrow(design$event)
  n_occasions <- length(design$occasions)
  outcome <- matrix(NA_real_, n_persons, n_occasions)
  outcome[cbind(spec$group_index, match(times, design$occasions))] <- spec$y
  seen <- !is.na(outcome)
  monotone <- rowSums(seen) == design$last
  if (!all(monotone) || anyDuplicated(cbind(spec$group_index, times)) > 0L) {
    stop(errorCondition(sprintf(paste(
      "`dropout = \"selection\"` reads the outcome at the previous occasion: every",
      "person must be observed once at every occasion up to the last one",
      "(%d of %d persons are not). `dropout = \"class\"` and `\"trend\"` allow",
      "occasions missing in between."), sum(!monotone), n_persons),
      class = "latents_bad_data", call = NULL))
  }
  if (any(spec$offset != 0) || .growth_is_occasion(spec)) {
    stop(errorCondition(paste(
      "`dropout = \"selection\"` needs a model without an offset and without",
      "occasion-specific residual variances."),
      class = "latents_bad_argument", call = NULL))
  }
  later <- seq_len(n_occasions)[-1L]
  stay <- design$at_risk - design$event
  previous <- outcome[, later - 1L, drop = FALSE]
  current <- outcome[, later, drop = FALSE]
  previous[design$at_risk == 0] <- 0
  current[stay == 0] <- 0
  leavers <- which(design$last < n_occasions)
  # The row of the occasion a person leaves at: the last observed row with
  # the time moved on.
  last_row <- match(paste(leavers, design$last[leavers]),
                    paste(spec$group_index, match(times, design$occasions)))
  new_rows <- spec$model_data[last_row, , drop = FALSE]
  new_rows[[time_name]] <- design$occasions[design$last[leavers] + 1L]
  new <- .growth_new_spec(fit, new_rows, FALSE)
  c(design, list(
    previous = previous, current = current, stay = stay, leavers = leavers,
    leaver_occasion = design$last[leavers],
    leaver_last = outcome[cbind(leavers, design$last[leavers])],
    x_new = new$x, z_new = new$z, random_new = new$random_design,
    rule = .agh_hermite(n_points)))
}

#' Names of the dropout coefficients, by class
#' @noRd
.dropout_terms <- function(design) {
  c(colnames(design$basis),
    if (identical(design$kind, "selection")) c("previous", "current"))
}

#' Log density of the dropout indicators under the selection model
#'
#' @param design A selection design.
#' @param psi Dropout coefficients, terms by classes: the hazard basis, then
#'   the slopes on the previous and on the current outcome.
#' @param params The growth parameters.
#' @param growth The growth E-step at `params` (posterior means and
#'   covariances of the random effects by class).
#' @param pattern Each person's random-design pattern.
#' @return A list with `log_density` (persons by classes) and `hazard`
#'   (a list by class: persons by occasions, the fitted hazard where at risk).
#' @noRd
.dropout_selection_terms <- function(design, psi, params, growth, pattern) {
  n_basis <- ncol(design$basis)
  n_random <- ncol(design$random_new)
  n_persons <- nrow(design$event)
  leavers <- design$leavers
  # z z' of each leaver, flattened to meet the flattened posterior covariance.
  cross <- design$random_new[, rep(seq_len(n_random), n_random), drop = FALSE] *
    design$random_new[, rep(seq_len(n_random), each = n_random), drop = FALSE]
  per_class <- lapply(seq_len(ncol(psi)), function(k) {
    intercept <- as.vector(design$basis %*% psi[seq_len(n_basis), k])
    slope_previous <- psi[n_basis + 1L, k]
    slope_current <- psi[n_basis + 2L, k]
    logits <- matrix(intercept, n_persons, length(intercept), byrow = TRUE) +
      slope_previous * design$previous + slope_current * design$current
    hazard <- stats::plogis(logits) * design$stay
    stayed <- rowSums(design$stay * stats::plogis(-logits, log.p = TRUE))
    # The outcome a leaver did not give: normal given the class and the
    # observed outcomes.
    mean_new <- as.vector(design$x_new %*% params$beta[, k]) +
      as.vector(design$z_new %*% params$common) +
      rowSums(design$random_new * growth$means[[k]][leavers, , drop = FALSE])
    covariance <- matrix(growth$covariances[[k]], n_random^2)[, pattern[leavers],
                                                             drop = FALSE]
    sd_new <- sqrt(rowSums(cross * t(covariance)) + params$sigma2[k])
    at_nodes <- intercept[design$leaver_occasion] +
      slope_previous * design$leaver_last +
      slope_current * (mean_new + outer(sd_new, design$rule$nodes))
    left <- as.vector(stats::plogis(at_nodes) %*% design$rule$weights)
    log_density <- stayed
    log_density[leavers] <- log_density[leavers] + log(left)
    hazard[cbind(leavers, design$leaver_occasion)] <- left
    list(log_density = log_density, hazard = hazard)
  })
  list(log_density = vapply(per_class, `[[`, numeric(n_persons), "log_density"),
       hazard = lapply(per_class, `[[`, "hazard"))
}

#' Log density of the dropout indicators of any dropout model
#' @noRd
.dropout_density <- function(design, psi, params, growth, pattern) {
  if (!identical(design$kind, "selection")) return(.dropout_log_density(design, psi))
  .dropout_selection_terms(design, psi, params, growth, pattern)$log_density
}

#' Log density of the dropout indicators, persons by classes
#'
#' @param design The result of `.dropout_design()`.
#' @param gamma Hazard coefficients, basis columns by classes.
#' @return A persons-by-classes matrix: the sum over the occasions at risk of
#'   `d log h + (1 - d) log(1 - h)`.
#' @noRd
.dropout_log_density <- function(design, gamma) {
  logits <- design$basis %*% gamma
  design$event %*% stats::plogis(logits, log.p = TRUE) +
    (design$at_risk - design$event) %*% stats::plogis(-logits, log.p = TRUE)
}

#' Starting hazard coefficients from the posteriors of the fitted classes
#' @noRd
.dropout_start <- function(design, posterior) {
  events <- crossprod(design$event, posterior)
  risk <- crossprod(design$at_risk, posterior)
  # Kept off the boundary: a class with no leavers at an occasion starts at
  # half a person.
  logits <- stats::qlogis((events + 0.5) / (risk + 1))
  if (identical(design$kind, "class")) return(logits)
  trend <- apply(logits, 2L, function(column) stats::lm.fit(design$basis, column)$coefficients)
  # The selection model starts at no dependence on the outcomes.
  if (identical(design$kind, "selection")) rbind(trend, 0, 0) else trend
}

#' Fit the dropout model of a growth mixture
#'
#' @param fit The fitted growth mixture (missing at random).
#' @param times Time of each fitted row.
#' @param dropout `"class"` or `"trend"`.
#' @param time_name Name of the time column.
#' @param max_iter Iteration bound of the quasi-Newton search.
#' @return A list with `design`, `gamma`, `params`, `theta`, `mar_theta`,
#'   `vcov` (or `NULL` when the information is not invertible),
#'   `log_likelihood`, `mar_log_likelihood`, `converged` and `iterations`.
#' @noRd
.dropout_fit <- function(fit, times, dropout, time_name, max_iter = 1000L) {
  spec <- fit$spec
  stats <- .growth_statistics(spec)
  n_classes <- spec$n_classes
  design <- .dropout_design(spec$group_index, times, length(stats$n),
                            if (identical(dropout, "selection")) "trend" else dropout)
  if (identical(dropout, "selection")) {
    design$kind <- "selection"
    design <- .dropout_selection_design(design, fit, times, time_name)
  }
  mar <- .growth_expectation(spec, stats, fit$params)
  stopifnot("the stored parameters must reproduce the fitted log likelihood" =
              isTRUE(all.equal(mar$log_likelihood, fit$log_likelihood, tolerance = 1e-8)))
  growth_theta <- .growth_pack(spec, fit$params)
  n_growth <- length(growth_theta)
  n_basis <- length(.dropout_terms(design))
  gamma_names <- as.vector(outer(.dropout_terms(design), seq_len(n_classes),
                                 function(term, k) sprintf("dropout.class_%d.%s", k, term)))
  start <- c(growth_theta,
             stats::setNames(as.vector(.dropout_start(design, mar$posterior)), gamma_names))
  split_theta <- function(theta) {
    list(params = .growth_unpack(spec, theta[seq_len(n_growth)], fit$params),
         gamma = matrix(theta[n_growth + seq_len(n_basis * n_classes)], n_basis, n_classes))
  }
  log_likelihood <- function(theta) {
    parts <- split_theta(theta)
    growth <- .growth_expectation(spec, stats, parts$params)
    .growth_structure_terms(spec, parts$params, growth$log_density + .dropout_density(
      design, parts$gamma, parts$params, growth, stats$pattern))$log_likelihood
  }
  objective <- function(theta) {
    # A trial point of the line search outside the model (a covariance that
    # does not factor, a likelihood that is not finite) is refused with a
    # large value; the search then shortens its step.
    value <- tryCatch(-log_likelihood(theta), error = function(e) NA_real_)
    if (is.finite(value)) value else .Machine$double.xmax^0.5
  }
  search <- stats::optim(start, objective, method = "BFGS",
                         control = list(maxit = max_iter, reltol = 1e-12))
  hessian <- stats::optimHess(search$par, objective)
  covariance <- tryCatch(solve(hessian), error = function(e) NULL)
  if (!is.null(covariance) && any(diag(covariance) <= 0)) covariance <- NULL
  if (!is.null(covariance)) dimnames(covariance) <- list(names(start), names(start))
  converged <- identical(search$convergence, 0L)
  if (!converged) {
    warning(warningCondition(sprintf(paste(
      "The dropout model did not converge in %d iterations; its estimates",
      "are not maximum likelihood estimates."), max_iter),
      class = "latents_no_converge", call = NULL))
  }
  if (is.null(covariance)) {
    warning(warningCondition(paste(
      "The information matrix of the dropout model is not positive definite:",
      "no standard errors are reported for it. A hazard on its boundary (a",
      "class nobody leaves at an occasion) does this; `dropout = \"trend\"`",
      "has fewer hazards to estimate."),
      class = "latents_singular_information", call = NULL))
  }
  parts <- split_theta(search$par)
  growth <- .growth_expectation(spec, stats, parts$params)
  joint <- .growth_structure_terms(spec, parts$params, growth$log_density + .dropout_density(
    design, parts$gamma, parts$params, growth, stats$pattern))
  fitted_hazard <- if (identical(dropout, "selection")) .dropout_selection_terms(
    design, parts$gamma, parts$params, growth, stats$pattern)$hazard
  list(design = design, gamma = parts$gamma, params = parts$params,
       theta = stats::setNames(search$par, names(start)), mar_theta = growth_theta,
       vcov = covariance, log_likelihood = -search$value,
       mar_log_likelihood = mar$log_likelihood, posterior = joint$posterior,
       fitted_hazard = fitted_hazard, converged = converged,
       iterations = unname(search$counts[["gradient"]]))
}

#' Dropout hazards by class and occasion
#'
#' @return A data frame, one row per class and occasion: `class`, `time` (the
#'   occasion), `at_risk` and `dropouts` (posterior-weighted counts),
#'   `hazard`, `se`, `conf_low`, `conf_high` (interval on the logit scale).
#' @noRd
.dropout_hazard_table <- function(x, level = 0.95) {
  fitted <- x$dropout
  design <- fitted$design
  n_classes <- ncol(fitted$gamma)
  if (identical(design$kind, "selection")) {
    # A person's hazard depends on the person's outcomes: the table averages
    # the fitted hazards of the persons at risk, weighted by their posteriors.
    at_risk <- as.vector(crossprod(design$at_risk, fitted$posterior))
    average <- vapply(seq_len(n_classes), function(k) {
      colSums(fitted$fitted_hazard[[k]] * design$at_risk * fitted$posterior[, k])
    }, numeric(length(design$times)))
    return(data.frame(
      class = rep(seq_len(n_classes), each = length(design$times)),
      time = rep(design$times, n_classes), at_risk = at_risk,
      dropouts = as.vector(crossprod(design$event, fitted$posterior)),
      hazard = as.vector(average) / at_risk, se = NA_real_, conf_low = NA_real_,
      conf_high = NA_real_, stringsAsFactors = FALSE))
  }
  n_basis <- nrow(fitted$gamma)
  logits <- design$basis %*% fitted$gamma
  n_growth <- length(fitted$mar_theta)
  logit_se <- vapply(seq_len(n_classes), function(k) {
    if (is.null(fitted$vcov)) return(rep(NA_real_, nrow(design$basis)))
    at <- n_growth + (k - 1L) * n_basis + seq_len(n_basis)
    sqrt(rowSums((design$basis %*% fitted$vcov[at, at, drop = FALSE]) * design$basis))
  }, numeric(nrow(design$basis)))
  hazard <- stats::plogis(as.vector(logits))
  quantile <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(
    class = rep(seq_len(n_classes), each = length(design$times)),
    time = rep(design$times, n_classes),
    at_risk = as.vector(crossprod(design$at_risk, fitted$posterior)),
    dropouts = as.vector(crossprod(design$event, fitted$posterior)),
    hazard = hazard,
    se = hazard * (1 - hazard) * as.vector(logit_se),
    conf_low = stats::plogis(as.vector(logits) - quantile * as.vector(logit_se)),
    conf_high = stats::plogis(as.vector(logits) + quantile * as.vector(logit_se)),
    stringsAsFactors = FALSE)
}

#' Growth parameters with and without the dropout model
#'
#' @return A data frame, one row per growth parameter on the estimation scale
#'   (coefficients as they are, log residual standard deviations, log-Cholesky
#'   factors of the random-effect covariance, class logits): `parameter`,
#'   `estimate_mar`, `estimate_dropout`, `difference`, `se_dropout` and
#'   `difference_in_se`.
#' @noRd
.dropout_comparison_table <- function(x) {
  fitted <- x$dropout
  at <- seq_along(fitted$mar_theta)
  se <- if (is.null(fitted$vcov)) rep(NA_real_, length(at)) else
    sqrt(diag(fitted$vcov))[at]
  difference <- unname(fitted$theta[at] - fitted$mar_theta)
  data.frame(parameter = names(fitted$mar_theta),
             estimate_mar = unname(fitted$mar_theta),
             estimate_dropout = unname(fitted$theta[at]),
             difference = difference, se_dropout = unname(se),
             difference_in_se = difference / unname(se),
             stringsAsFactors = FALSE)
}

#' Fit summary of the dropout model
#'
#' @return A one-row data frame: `dropout` (the model), `log_likelihood` (of
#'   the outcomes and the dropout indicators together), `n_parameters`, `bic`,
#'   `log_likelihood_mar` (the outcomes alone, missing at random),
#'   `n_dropouts`, `converged` and `iterations`.
#' @noRd
.dropout_fit_table <- function(x) {
  fitted <- x$dropout
  n_persons <- nrow(fitted$design$event)
  data.frame(dropout = fitted$design$kind, log_likelihood = fitted$log_likelihood,
             n_parameters = length(fitted$theta),
             bic = -2 * fitted$log_likelihood + length(fitted$theta) * log(n_persons),
             log_likelihood_mar = fitted$mar_log_likelihood,
             n_dropouts = sum(fitted$design$event), converged = fitted$converged,
             iterations = fitted$iterations, stringsAsFactors = FALSE)
}

#' Coefficients of the dropout model on the logit scale
#'
#' @return A data frame, one row per class and term: `class`, `term` (an
#'   occasion or `intercept` and `time`; under the selection model also
#'   `previous` and `current`, the slopes on the outcome at the previous and
#'   at the current occasion), `estimate`, `se`, `conf_low`, `conf_high` and
#'   `p_value` (Wald).
#' @noRd
.dropout_coefficient_table <- function(x, level = 0.95) {
  fitted <- x$dropout
  at <- length(fitted$mar_theta) + seq_along(fitted$gamma)
  estimate <- unname(fitted$theta[at])
  se <- if (is.null(fitted$vcov)) rep(NA_real_, length(at)) else
    unname(sqrt(diag(fitted$vcov))[at])
  quantile <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(class = rep(seq_len(ncol(fitted$gamma)), each = nrow(fitted$gamma)),
             term = rep(.dropout_terms(fitted$design), ncol(fitted$gamma)),
             estimate = estimate, se = se, conf_low = estimate - quantile * se,
             conf_high = estimate + quantile * se,
             p_value = 2 * stats::pnorm(-abs(estimate / se)), stringsAsFactors = FALSE)
}

#' The tables of a dropout model
#' @noRd
.dropout_tables <- function() {
  c("dropout", "dropout_coefficients", "dropout_comparison", "dropout_fit")
}

#' One table of a dropout model
#' @noRd
.dropout_table <- function(x, what, level = 0.95) {
  switch(what,
         dropout = .dropout_hazard_table(x, level),
         dropout_coefficients = .dropout_coefficient_table(x, level),
         dropout_comparison = .dropout_comparison_table(x),
         dropout_fit = .dropout_fit_table(x))
}
