# Tables and methods of a mixture regression with several outcomes.

#' Names of the tables of a mixture regression with several outcomes
#' @param x A fit, or `NULL` for the tables every fit has.
#' @return A character vector.
#' @noRd
.mvr_tables <- function(x = NULL) {
  families <- if (is.null(x)) character() else
    vapply(x$spec$outcomes, `[[`, character(1), "family")
  c("coefficients", "classes", "residual",
    if (!is.null(x) && !is.null(x$spec$block) && x$spec$block$n_random > 0L) "random",
    if (any(.mixture_zero_inflated(families))) "inflation",
    "membership", "fit", "assignments",
    if (!is.null(x) && length(.mvr_time_outcomes(x, NULL, quiet = TRUE)) > 0L) "trajectories",
    "starts")
}

#' The inference of a fit, computing it when absent or of another type
#' @noRd
.mvr_resolve_inference <- function(x, vcov_type = NULL) {
  stored <- x$inference
  if (!is.null(stored) && (is.null(vcov_type) || identical(stored$vcov_type, vcov_type))) {
    return(stored)
  }
  .mvr_inference(x, .latents_match_arg(vcov_type %||% "observed",
                                       c("observed", "robust", "opg"), "vcov_type"))
}

#' One outcome's part of the inference, named as the single-outcome engine
#' names it
#' @param x The fit.
#' @param inference Its inference.
#' @param name The outcome.
#' @return A list of `theta`, `vcov` and `held`.
#' @noRd
.mvr_outcome_inference <- function(x, inference, name) {
  layout <- .mvr_layout(x$spec, x$params)
  at <- which(layout$part == name)
  theta <- stats::setNames(inference$theta[at], layout$local[at])
  vcov <- inference$vcov[at, at, drop = FALSE]
  dimnames(vcov) <- list(names(theta), names(theta))
  list(theta = theta, vcov = vcov, held = NULL)
}

#' Coefficient table: one row per outcome, class and term
#' @noRd
.mvr_coefficient_table <- function(x, level, inference) {
  tables <- lapply(x$spec$outcome_names, function(name) {
    outcome <- x$spec$outcomes[[name]]
    table <- .mixture_coefficient_table(list(spec = outcome), level,
                                        .mvr_outcome_inference(x, inference, name))
    if (is.null(table$category)) table$category <- NA_character_
    if (is.null(table$exp_estimate)) table$exp_estimate <- NA_real_
    cbind(data.frame(outcome = rep(name, nrow(table)),
                     family = rep(outcome$family, nrow(table))),
          table[c("class", "category", "term", "estimate", "std_error", "statistic",
                  "p_value", "conf_low", "conf_high", "p_adjusted", "exp_estimate")])
  })
  table <- do.call(rbind, tables)
  # One family of tests: the slopes of every outcome (Benjamini-Hochberg).
  slopes <- !is.na(table$p_adjusted)
  table$p_adjusted[slopes] <- stats::p.adjust(table$p_value[slopes], method = "BH")
  if (all(is.na(table$category))) table$category <- NULL
  if (all(is.na(table$exp_estimate))) table$exp_estimate <- NULL
  rownames(table) <- NULL
  table
}

#' Delta-method table of quantities of the packed estimates
#' @param inference The inference.
#' @param at The packed coordinates the quantities depend on.
#' @param value Function from those coordinates to the quantities.
#' @param level Confidence level.
#' @return `estimate`, `std_error`, `conf_low`, `conf_high` and `boundary`
#'   (a quantity that depends on a coordinate held on a bound).
#' @noRd
.mvr_delta <- function(inference, at, value, level) {
  theta <- inference$theta[at]
  vcov <- inference$vcov[at, at, drop = FALSE]
  held <- !is.finite(diag(vcov))
  vcov[!is.finite(vcov)] <- 0
  jacobian <- .inference_numeric_jacobian(value, theta, scale = sqrt(pmax(diag(vcov), 0)))
  std_error <- .inference_delta_se(jacobian, vcov)
  boundary <- as.vector(abs(jacobian[, held, drop = FALSE]) %*% rep(1, sum(held))) > 0
  std_error[boundary] <- NA_real_
  wald <- .inference_wald(value(theta), std_error, level)
  cbind(wald[c("estimate", "std_error", "conf_low", "conf_high")], boundary = boundary)
}

#' Residual table: standard deviations, dispersions and residual covariances
#' @noRd
.mvr_residual_table <- function(x, level, inference) {
  layout <- .mvr_layout(x$spec, x$params)
  scale_rows <- which(layout$part %in% x$spec$outcome_names &
                        grepl("^log_(sigma|dispersion)\\.", layout$local))
  outside <- if (length(scale_rows) == 0L) NULL else {
    local <- layout$local[scale_rows]
    cbind(data.frame(
      outcome = layout$part[scale_rows], with_outcome = layout$part[scale_rows],
      class = sub("^log_(sigma|dispersion)\\.", "", local),
      parameter = ifelse(startsWith(local, "log_sigma."), "sd", "dispersion")),
      .mvr_delta(inference, scale_rows, exp, level))
  }
  block <- x$spec$block
  inside <- if (is.null(block)) NULL else {
    natural <- .mtraj_natural(block)
    rows <- natural$table$block == "residual"
    table <- .mvr_delta(inference, which(layout$part == "block"), natural$value, level)
    cbind(natural$table[rows, c("outcome", "with_outcome", "class", "parameter")],
          table[rows, , drop = FALSE])
  }
  table <- rbind(outside, inside)
  if (is.null(table)) {
    return(data.frame(outcome = character(), with_outcome = character(),
                      class = character(), parameter = character(), estimate = numeric(),
                      std_error = numeric(), conf_low = numeric(), conf_high = numeric(),
                      boundary = logical()))
  }
  table <- table[order(match(table$outcome, x$spec$outcome_names),
                       match(table$parameter, c("sd", "dispersion", "covariance",
                                                "correlation")),
                       seq_len(nrow(table))), , drop = FALSE]
  rownames(table) <- NULL
  table
}

#' Random-effects table: variances, covariances and correlations
#' @noRd
.mvr_random_table <- function(x, level, inference) {
  layout <- .mvr_layout(x$spec, x$params)
  natural <- .mtraj_natural(x$spec$block)
  rows <- natural$table$block == "random"
  table <- .mvr_delta(inference, which(layout$part == "block"), natural$value, level)
  out <- cbind(natural$table[rows, c("class", "parameter", "outcome", "term",
                                     "with_outcome", "with_term")],
               table[rows, , drop = FALSE])
  rownames(out) <- NULL
  out
}

#' Zero-inflation table: the logits of a structural zero
#' @noRd
.mvr_inflation_table <- function(x, level, inference) {
  layout <- .mvr_layout(x$spec, x$params)
  at <- which(startsWith(layout$local, "logit_inflation.") &
                layout$part %in% x$spec$outcome_names)
  rest <- sub("^logit_inflation\\.", "", layout$local[at])
  slope <- startsWith(rest, "common.")
  std_error <- sqrt(pmax(diag(inference$vcov)[at], 0))
  table <- cbind(data.frame(outcome = layout$part[at],
                            class = ifelse(slope, "common", rest),
                            term = ifelse(slope, sub("^common\\.", "", rest), "(Intercept)")),
                 .inference_wald(unname(inference$theta[at]), unname(std_error), level))
  table$probability <- ifelse(slope, NA_real_, stats::plogis(table$estimate))
  table
}

#' Membership table: the class logits against the first class
#' @noRd
.mvr_membership_table <- function(x, level, inference) {
  layout <- .mvr_layout(x$spec, x$params)
  at <- which(layout$part == "membership")
  pieces <- strsplit(sub("^membership\\.", "", layout$local[at]), ".", fixed = TRUE)
  std_error <- sqrt(pmax(diag(inference$vcov)[at], 0))
  table <- cbind(
    data.frame(class = vapply(pieces, `[`, character(1), 1L),
               term = vapply(pieces, function(piece) paste(piece[-1L], collapse = "."),
                             character(1))),
    .inference_wald(unname(inference$theta[at]), unname(std_error), level))
  table$odds_ratio <- ifelse(table$term == "(Intercept)", NA_real_, exp(table$estimate))
  table
}

#' Class table: shares and classification quality
#' @noRd
.mvr_class_table <- function(x) {
  tau <- x$expectation$tau
  assigned <- max.col(tau, ties.method = "first")
  k <- x$spec$n_classes
  data.frame(
    class = paste0("class_", seq_len(k)), share = colMeans(tau), count = colSums(tau),
    n_assigned = tabulate(assigned, k),
    mean_posterior = vapply(seq_len(k), function(class) {
      if (any(assigned == class)) mean(tau[assigned == class, class]) else NA_real_
    }, numeric(1)))
}

#' Fit-statistics table
#' @noRd
.mvr_fit_table <- function(x) {
  spec <- x$spec
  tau <- x$expectation$tau
  k <- x$n_parameters
  log_lik <- x$log_likelihood
  n_units <- spec$n_units
  bic <- -2 * log_lik + k * log(n_units)
  data.frame(
    n_outcomes = spec$n_outcomes,
    family = paste(vapply(spec$outcomes, `[[`, character(1), "family"), collapse = ", "),
    nesting = spec$nesting, n_classes = spec$n_classes, n_units = n_units,
    n_observations = spec$n_observations, log_likelihood = log_lik, n_parameters = k,
    aic = -2 * log_lik + 2 * k, bic = bic,
    sabic = -2 * log_lik + k * log((n_units + 2) / 24),
    icl = bic + 2 * .multilpa_entropy_sum(tau),
    entropy = .mixture_relative_entropy(tau), smallest_share = min(colMeans(tau)),
    converged = x$converged, iterations = x$iterations, n_starts = nrow(x$starts),
    n_best_replicated = x$n_best_replicated, boundary = isTRUE(x$boundary),
    vcov_type = x$inference$vcov_type %||% NA_character_)
}

#' Assignment table: one row per unit
#' @noRd
.mvr_assignment_table <- function(x) {
  spec <- x$spec
  tau <- x$expectation$tau
  colnames(tau) <- paste0("probability_class_", seq_len(spec$n_classes))
  class <- max.col(tau, ties.method = "first")
  unit <- if (identical(spec$nesting, "group")) {
    name <- if (spec$id %in% c("class", "posterior", colnames(tau))) paste0("id_", spec$id) else
      spec$id
    stats::setNames(data.frame(spec$unit_levels), name)
  } else data.frame(row = spec$unit_levels)
  cbind(unit, class = class, posterior = tau[cbind(seq_len(nrow(tau)), class)],
        as.data.frame(tau))
}

#' The outcomes whose formula has the time variable
#'
#' @param x The fit.
#' @param time `NULL` for the first numeric predictor of the first outcome
#'   that has one, or a variable name.
#' @param quiet Whether an absent time variable returns no outcome rather
#'   than raising `latents_bad_argument`.
#' @return A character vector of outcome names, with the time variable as
#'   attribute `"time"`.
#' @noRd
.mvr_time_outcomes <- function(x, time = NULL, quiet = FALSE) {
  spec <- x$spec
  numeric_predictors <- lapply(spec$outcomes, function(outcome) {
    predictors <- all.vars(stats::delete.response(outcome$terms))
    predictors[vapply(predictors, function(name) is.numeric(outcome$model_data[[name]]),
                      logical(1))]
  })
  refuse <- function(message) {
    if (quiet) return(character())
    stop(errorCondition(message, class = "latents_bad_argument", call = NULL))
  }
  if (!identical(spec$nesting, "group")) {
    return(refuse(paste("Trajectories need repeated measures: `id` and",
                        "`class_level = \"group\"`.")))
  }
  time <- time %||% unlist(numeric_predictors, use.names = FALSE)[1L]
  if (is.null(time) || is.na(time) || !is.character(time) || length(time) != 1L) {
    return(refuse("The model has no numeric predictor to draw trajectories along."))
  }
  has <- vapply(numeric_predictors, function(predictors) time %in% predictors, logical(1)) &
    vapply(spec$outcomes, function(outcome) !identical(outcome$family, "nominal"),
           logical(1))
  if (!any(has)) {
    return(refuse(sprintf("`time = \"%s\"` is not a numeric predictor of an outcome.",
                          time)))
  }
  structure(spec$outcome_names[has], time = time)
}

#' Trajectory table: each class's linear predictor and mean over time
#'
#' The other numeric predictors are held at their means and factors at their
#' first level. The mean is the outcome's expectation in the class at the
#' random effects' mean: the linear predictor (Gaussian; the latent outcome
#' of a censored normal), the probability (binomial), the count mean, times
#' one minus the class's zero inflation (counts), or the expected category
#' score, categories scored 1 to C (ordinal).
#' @noRd
.mvr_trajectory_table <- function(x, level, inference, time = NULL, n_points = 60L) {
  outcomes <- .mvr_time_outcomes(x, time)
  time <- attr(outcomes, "time")
  classes <- paste0("class_", seq_len(x$spec$n_classes))
  tables <- lapply(outcomes, function(name) {
    outcome <- x$spec$outcomes[[name]]
    params <- x$params$outcomes[[name]]
    observed <- sort(unique(outcome$model_data[[time]]))
    grid <- if (length(observed) <= n_points) observed else
      seq(min(observed), max(observed), length.out = n_points)
    predictors <- all.vars(stats::delete.response(outcome$terms))
    frame <- as.data.frame(lapply(stats::setNames(predictors, predictors), function(variable) {
      values <- outcome$model_data[[variable]]
      if (identical(variable, time)) return(grid)
      if (is.numeric(values)) return(rep(mean(values), length(grid)))
      levels <- outcome$xlevels[[variable]] %||% sort(unique(as.character(values)))
      rep(factor(levels[[1L]], levels = levels), length(grid))
    }))
    design <- stats::model.matrix(stats::delete.response(outcome$terms),
                                  stats::model.frame(stats::delete.response(outcome$terms),
                                                     frame, xlev = outcome$xlevels),
                                  contrasts.arg = outcome$contrasts)
    own <- design[, colnames(outcome$x), drop = FALSE]
    shared <- design[, colnames(outcome$z), drop = FALSE]
    eta <- own %*% params$beta + drop(shared %*% params$common)
    part <- .mvr_outcome_inference(x, inference, name)
    std_error <- vapply(seq_along(classes), function(k) {
      columns <- c(sprintf("coefficient.%s.%s", classes[[k]], colnames(own)),
                   if (ncol(shared) > 0L) sprintf("coefficient.common.%s", colnames(shared)))
      covariance <- part$vcov[columns, columns, drop = FALSE]
      both <- cbind(own, shared)
      sqrt(pmax(rowSums((both %*% covariance) * both), 0))
    }, numeric(length(grid)))
    response <- switch(outcome$family,
      gaussian = ,
      censored_normal = eta,
      binomial = .mixture_inverse_link(eta, .mixture_link(outcome)),
      poisson = ,
      negative_binomial = exp(eta),
      zero_inflated_poisson = ,
      zero_inflated_negative_binomial = sweep(exp(eta), 2L, 1 - params$inflation, "*"),
      ordinal = .ordinal_expected_scores(eta, params$thresholds, .mixture_link(outcome)))
    z <- .inference_critical(level, "one_minus")
    out <- data.frame(outcome = name, class = rep(classes, each = length(grid)),
                      time = rep(grid, length(classes)),
                      linear_predictor = as.vector(eta),
                      std_error = as.vector(std_error),
                      conf_low = as.vector(eta - z * std_error),
                      conf_high = as.vector(eta + z * std_error),
                      response = as.vector(response))
    names(out)[names(out) == "time"] <- time
    out
  })
  do.call(rbind, tables)
}

#' One table by name, with its printed layout
#' @noRd
.mvr_table <- function(x, what, level = 0.95, vcov_type = NULL, time = NULL) {
  inference <- if (what %in% c("coefficients", "residual", "random", "inflation",
                               "membership", "trajectories")) {
    .mvr_resolve_inference(x, vcov_type)
  }
  table <- switch(what,
    coefficients = .mvr_coefficient_table(x, level, inference),
    classes = .mvr_class_table(x),
    residual = .mvr_residual_table(x, level, inference),
    random = .mvr_random_table(x, level, inference),
    inflation = .mvr_inflation_table(x, level, inference),
    membership = .mvr_membership_table(x, level, inference),
    fit = .mvr_fit_table(x),
    assignments = .mvr_assignment_table(x),
    trajectories = .mvr_trajectory_table(x, level, inference, time),
    starts = x$starts)
  .mvr_present(table, what, level, x)
}

#' Attach the printed layout of a table
#' @noRd
.mvr_present <- function(table, what, level, x) {
  column <- .latents_column
  percent <- format(100 * level)
  interval <- function(from) {
    column(sprintf("%s%% CI", percent), c("conf_low", "conf_high"), "ci", from)
  }
  plan <- switch(what,
    coefficients = list(
      title = sprintf("Regression coefficients (%s%% CI)", percent),
      display = list(column("Outcome", "outcome", "text"), column("Class", "class", "label"),
                     column("Category", "category", "label"),
                     column("Term", "term", "label"), column("Estimate", "estimate"),
                     interval("estimate"), column("p", "p_value", "p"))),
    classes = list(
      title = "Classes",
      display = list(column("Class", "class", "label"), column("Share", "share", "share"),
                     column("Expected", "count"),
                     column("Assigned", "n_assigned", "integer"),
                     column("Avg. posterior", "mean_posterior", "share"))),
    residual = list(
      title = sprintf("Residual standard deviations, dispersions and covariances (%s%% CI)",
                      percent),
      display = list(column("Outcome", "outcome", "text"),
                     column("With", "with_outcome", "text"),
                     column("Class", "class", "label"),
                     column("Parameter", "parameter", "text"),
                     column("Estimate", "estimate"), interval("estimate"))),
    random = list(
      title = sprintf("Random effects (%s%% CI)", percent),
      display = list(column("Class", "class", "label"),
                     column("Parameter", "parameter", "text"),
                     column("Outcome", "outcome", "text"), column("Term", "term", "label"),
                     column("With outcome", "with_outcome", "text"),
                     column("With term", "with_term", "label"),
                     column("Estimate", "estimate"), interval("estimate"))),
    inflation = list(
      title = sprintf("Zero inflation (log odds of a structural zero, %s%% CI)", percent),
      display = list(column("Outcome", "outcome", "text"), column("Class", "class", "label"),
                     column("Term", "term", "label"), column("Estimate", "estimate"),
                     interval("estimate"), column("p", "p_value", "p"))),
    membership = list(
      title = sprintf("Class membership (log odds against class 1, %s%% CI)", percent),
      display = list(column("Class", "class", "label"), column("Term", "term", "label"),
                     column("Estimate", "estimate"), interval("estimate"),
                     column("p", "p_value", "p"))),
    fit = list(
      title = "Model fit",
      display = list(column("Outcomes", "n_outcomes", "integer"),
                     column("Families", "family", "text"),
                     column("Classes", "n_classes", "integer"),
                     column("Units", "n_units", "integer"),
                     column("Observations", "n_observations", "integer"),
                     column("Parameters", "n_parameters", "integer"),
                     column("Log likelihood", "log_likelihood"), column("AIC", "aic"),
                     column("BIC", "bic"), column("SABIC", "sabic"), column("ICL", "icl"),
                     column("Entropy", "entropy", "share"),
                     column("Smallest class", "smallest_share", "percent"),
                     column("Converged", "converged", "logical"),
                     column("Boundary", "boundary", "logical"))),
    list(title = switch(what, assignments = "Class assignments",
                        trajectories = sprintf("Class trajectories (%s%% CI)", percent),
                        starts = "Starts"), display = NULL))
  display <- Filter(function(entry) all(entry$column %in% names(table)), plan$display)
  table <- .latents_table(table, level, plan$title, if (length(display) > 0L) display)
  if (identical(what, "fit")) attr(table, "card") <- TRUE
  table
}

#' @noRd
#' @param time For `what = "trajectories"`: the time variable; the first
#'   numeric predictor by default.
#' @export
get_results.latents_multivariate_regression <- function(x, what = "coefficients",
                                                        level = 0.95, vcov_type = NULL,
                                                        time = NULL, ...) {
  .multilpa_reject_extra_arguments(list(...), "get_results()", paste(
    "The tables of a mixture regression with several outcomes take `level`,",
    "`vcov_type` and, for \"trajectories\", `time`."))
  what <- .multilpa_match_table(what, .mvr_tables(x))
  .mixture_require_level(level)
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.mvr_tables(x), function(name) {
      .mvr_table(x, name, level, vcov_type, time)
    }), .mvr_tables(x)))
  }
  .mvr_table(x, what, level, vcov_type, time)
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.latents_multivariate_regression <- function(x, row.names = NULL,
                                                          optional = FALSE,
                                                          what = "coefficients", ...) {
  get_results.latents_multivariate_regression(x, what = what, ...)
}

#' @noRd
#' @export
print.latents_multivariate_regression <- function(x, digits = 4L, ...) {
  spec <- x$spec
  fit <- .mvr_fit_table(x)
  cat(sprintf("Mixture regression with %d outcomes: %d classes (%s)\n", spec$n_outcomes,
              spec$n_classes, if (identical(spec$nesting, "group")) {
                sprintf("one class per `%s`", spec$id)
              } else "one class per row"))
  invisible(lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    cat(sprintf("  %s: %s, %s%s\n", name, deparse1(outcome$formula),
                gsub("_", " ", outcome$family, fixed = TRUE),
                if (is.null(outcome$random)) "" else
                  sprintf(", random %s", deparse1(outcome$random))))
  }))
  if (!is.null(spec$block)) {
    cat(sprintf("  Gaussian outcomes: residual covariance %s%s\n", spec$residual_covariance,
                if (spec$block$n_random == 0L) "" else sprintf(
                  "; random effects %s across classes, %s between outcomes",
                  if (identical(spec$random_covariance, "equal")) "shared" else "free",
                  if (spec$random_cross_covariance) "correlated" else "uncorrelated")))
  }
  cat(sprintf(paste0("%d units, %d observations | log likelihood %.", digits,
                     "f | BIC %.2f | entropy %.3f\n"),
              fit$n_units, fit$n_observations, fit$log_likelihood, fit$bic, fit$entropy))
  cat(sprintf(paste("Converged: %s | best likelihood reached by %d of %d completed",
                    "starts (%d run)\n\n"), fit$converged, fit$n_best_replicated,
              sum(x$starts$stage == "completed"), fit$n_starts))
  print(.mvr_table(x, "classes"))
  cat("\n")
  if (!is.null(x$inference)) print(.mvr_table(x, "coefficients")) else print(coef(x), digits = digits)
  cat("\nEvery table: get_results(x, what = ), e.g. \"residual\", \"membership\", \"fit\".\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_multivariate_regression <- function(object, level = 0.95, vcov_type = NULL,
                                                    ...) {
  .multilpa_reject_extra_arguments(list(...), "summary()",
                                   "It takes `level` and `vcov_type`.")
  .mixture_require_level(level)
  tables <- intersect(c("fit", "classes", "coefficients", "residual", "random", "inflation",
                        "membership"), .mvr_tables(object))
  structure(stats::setNames(lapply(tables, function(name) {
    .mvr_table(object, name, level, vcov_type)
  }), tables), class = "summary_latents_mixture_regression")
}

#' @noRd
#' @param object A `latents_multivariate_regression` fit.
#' @export
coef.latents_multivariate_regression <- function(object, ...) {
  .mvr_pack(object$spec, object$params)
}

#' @noRd
#' @param type Covariance type for `vcov()`; as `vcov_type`.
#' @export
vcov.latents_multivariate_regression <- function(object, type = NULL, ...) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `type =`.")
  .mvr_resolve_inference(object, type)$vcov
}

#' @noRd
#' @param parm Parameter names or positions; all by default.
#' @export
confint.latents_multivariate_regression <- function(object, parm, level = 0.95, ...) {
  .multilpa_reject_extra_arguments(list(...), "confint()", paste(
    "It uses the covariance stored with the fit; for another, use",
    "get_results(x, \"coefficients\", vcov_type = )."))
  .mixture_require_level(level)
  inference <- .mvr_resolve_inference(object, NULL)
  theta <- inference$theta
  std_error <- sqrt(pmax(diag(inference$vcov), 0))
  z <- .inference_critical(level, "one_minus")
  bounds <- cbind(theta - z * std_error, theta + z * std_error)
  percent <- paste(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2),
                          trim = TRUE, scientific = FALSE, digits = 3), "%")
  dimnames(bounds) <- list(names(theta), percent)
  if (!missing(parm)) bounds <- bounds[.mixture_confint_rows(parm, names(theta)), , drop = FALSE]
  bounds
}

#' @noRd
#' @export
logLik.latents_multivariate_regression <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters, nobs = object$spec$n_units,
            class = "logLik")
}

#' @noRd
#' @export
nobs.latents_multivariate_regression <- function(object, ...) object$spec$n_units

#' @exportS3Method utils::str
str.latents_multivariate_regression <- function(object, ...) .latents_str(object, ...)

#' One row per class: share, label, colour, line type and shape
#' @noRd
.mvr_class_key <- function(x) {
  share <- colMeans(x$expectation$tau)
  n_classes <- length(share)
  ordering <- order(-share, seq_len(n_classes))
  rank <- integer(n_classes)
  rank[ordering] <- seq_len(n_classes)
  label <- sprintf("Class %d (%s)", seq_len(n_classes), .gg_percent(share))
  data.frame(class = paste0("class_", seq_len(n_classes)), rank = rank, share = share,
             label = factor(label, levels = label[ordering]),
             colour = rep_len(.gg_class_palette, n_classes)[rank],
             linetype = rep_len(c("solid", "dashed", "dotdash", "longdash", "twodash",
                                  "dotted"), n_classes)[rank],
             shape = rep_len(.gg_shapes, n_classes)[rank],
             stringsAsFactors = FALSE)
}

#' @noRd
#' @param what `"trajectories"`, each class's mean of every outcome along the
#'   time variable, one panel per outcome (the default for repeated
#'   measures), or `"coefficients"`, the estimates with their intervals.
#' @param time The time variable to draw along; the first numeric predictor
#'   by default.
#' @param level Confidence level of the intervals.
#' @param main,subtitle Titles; defaults describe the view.
#' @export
plot.latents_multivariate_regression <- function(x, what = c("trajectories", "coefficients"),
                                                 time = NULL, level = 0.95, main = NULL,
                                                 subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  has_time <- length(.mvr_time_outcomes(x, time, quiet = TRUE)) > 0L
  # Without repeated measures along a numeric predictor there is one view.
  what <- if (missing(what)) {
    if (has_time) "trajectories" else "coefficients"
  } else {
    .latents_match_arg(what, c("trajectories", "coefficients"), "what")
  }
  .mixture_require_level(level)
  key <- .mvr_class_key(x)
  if (identical(what, "coefficients")) {
    table <- as.data.frame(.mvr_coefficient_table(x, level, .mvr_resolve_inference(x)))
    table <- table[!is.na(table$std_error), , drop = FALSE]
    # A panel per outcome and term.
    table$term <- sprintf("%s: %s", table$outcome, table$term)
    return(.growth_plot_coefficients(x, key, level, main, subtitle, table = table))
  }
  table <- as.data.frame(.mvr_trajectory_table(x, level, .mvr_resolve_inference(x), time))
  time <- names(table)[3L]
  names(table)[3L] <- "trajectory_time"
  table$class_label <- key$label[match(table$class, key$class)]
  table$outcome <- factor(table$outcome, levels = x$spec$outcome_names)
  # Classes differ in colour and in line type, so the plot reads without colour.
  ggplot2::ggplot(table, ggplot2::aes(trajectory_time, response, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_wrap(~ outcome, scales = "free_y") +
    .growth_scales(key, legend = TRUE) +
    ggplot2::labs(x = time, y = "Class mean", colour = "Class", linetype = "Class") +
    .gg_titles(main, subtitle, "Class trajectories of every outcome",
               "Mean of each outcome in each class, at the random effects' mean") +
    ggplot2::theme_minimal(base_size = 12)
}
