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
    if (!is.null(x) && length(.mvr_probability_outcomes(x)) > 0L)
      c("probabilities", "probability_differences", "probability_tests"),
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
  at <- .mvr_outcome_at(layout, name)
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
#'   (a quantity that depends on a coordinate held on a bound). A quantity
#'   that depends on a coordinate without a variance for another reason (a
#'   singular information matrix, a model not identified at the estimate)
#'   has no standard error but is not a boundary estimate.
#' @noRd
.mvr_delta <- function(inference, at, value, level) {
  theta <- inference$theta[at]
  vcov <- inference$vcov[at, at, drop = FALSE]
  held <- inference$held[at]
  unavailable <- !is.finite(diag(vcov))
  vcov[!is.finite(vcov)] <- 0
  jacobian <- .inference_numeric_jacobian(value, theta, scale = sqrt(pmax(diag(vcov), 0)))
  std_error <- .inference_delta_se(jacobian, vcov)
  # A quantity depends on a set of coordinates when it has a slope in one of
  # them, or when it differs once they are moved to the origin: a probability
  # that has reached zero or one exactly is flat in the coordinate that took it
  # there (no slope, or a slope that is not a number), and still depends on it.
  # Its logit is infinite, so an infinite difference counts as a difference.
  estimate <- value(theta)
  moved_by <- function(columns) {
    if (!any(columns)) return(rep(FALSE, nrow(jacobian)))
    slope <- as.vector(abs(jacobian[, columns, drop = FALSE]) %*% rep(1, sum(columns)))
    origin <- theta
    origin[columns] <- 0
    shift <- abs(value(origin) - estimate)
    (!is.na(slope) & slope > 0) | (!is.na(shift) & shift > 0)
  }
  boundary <- moved_by(held)
  std_error[moved_by(unavailable)] <- NA_real_
  wald <- .inference_wald(estimate, std_error, level)
  cbind(wald[c("estimate", "std_error", "conf_low", "conf_high")], boundary = boundary)
}

#' Residual table: standard deviations, dispersions, beta precisions and
#' residual covariances
#' @noRd
.mvr_residual_table <- function(x, level, inference) {
  layout <- .mvr_layout(x$spec, x$params)
  scale_rows <- which(layout$kind == "outcome" &
                        grepl("^log_(sigma|dispersion|precision)\\.", layout$local))
  outside <- if (length(scale_rows) == 0L) NULL else {
    local <- layout$local[scale_rows]
    cbind(data.frame(
      outcome = layout$part[scale_rows], with_outcome = layout$part[scale_rows],
      class = sub("^log_(sigma|dispersion|precision)\\.", "", local),
      parameter = ifelse(startsWith(local, "log_sigma."), "sd",
                         ifelse(startsWith(local, "log_precision."), "precision",
                                "dispersion"))),
      .mvr_delta(inference, scale_rows, exp, level))
  }
  block <- x$spec$block
  inside <- if (is.null(block)) NULL else {
    natural <- .mtraj_natural(block)
    rows <- natural$table$block == "residual"
    table <- .mvr_delta(inference, which(layout$kind == "block"), natural$value, level)
    by_occasion <- any(!is.na(natural$table$occasion[rows]))
    if (by_occasion && !is.null(outside)) outside <- cbind(
      outside[c("outcome", "with_outcome")], occasion = NA_character_,
      outside[setdiff(names(outside), c("outcome", "with_outcome"))])
    cbind(natural$table[rows, c("outcome", "with_outcome", if (by_occasion) "occasion",
                                "class", "parameter")],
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
                       match(table$parameter, c("sd", "dispersion", "precision", "covariance",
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
  table <- .mvr_delta(inference, which(layout$kind == "block"), natural$value, level)
  out <- cbind(natural$table[rows, c("class", "parameter", "outcome", "term",
                                     "with_outcome", "with_term")],
               table[rows, , drop = FALSE])
  rownames(out) <- NULL
  out
}

#' The categorical outcomes that have one distribution per class
#'
#' A binary (one trial per row), ordinal or nominal outcome whose regression
#' is its class-specific intercepts (or thresholds) alone, without an
#' offset: its category probabilities are then the same on every row of a
#' class. A categorical outcome measured once per person (a distal outcome)
#' is the usual one.
#' @param x The fit.
#' @return The names of those outcomes.
#' @noRd
.mvr_probability_outcomes <- function(x) {
  spec <- x$spec
  if (spec$n_classes < 1L) return(character())
  spec$outcome_names[vapply(spec$outcomes, function(outcome) {
    if (!outcome$family %in% c("binomial", "ordinal", "nominal")) return(FALSE)
    constant <- ncol(outcome$z) == 0L && all(colnames(outcome$x) == "(Intercept)") &&
      all(outcome$offset == 0)
    if (identical(outcome$family, "binomial")) constant <- constant && all(outcome$trials == 1)
    if (identical(outcome$family, "ordinal")) constant <- constant &&
      !identical(outcome$thresholds, "equal")
    constant
  }, logical(1))]
}

#' The category probabilities of an outcome in every class
#'
#' @param outcome The specification of an outcome of
#'   `.mvr_probability_outcomes()`.
#' @param params Its parameters.
#' @return Classes by categories, rows summing to one; the columns named by
#'   the categories.
#' @noRd
.mvr_category_probabilities <- function(outcome, params) {
  k <- outcome$n_classes
  one <- .mvr_outcome_rows(outcome, data.frame(row.names = 1L))
  link <- .mixture_link(outcome)
  probability <- switch(outcome$family,
    binomial = {
      success <- as.vector(.mixture_inverse_link(.mixture_linear_predictors(one, params),
                                                 link))
      cbind(1 - success, success)
    },
    ordinal = t(vapply(seq_len(k), function(class) {
      as.vector(.ordinal_probabilities(0, params$thresholds[, class], link))
    }, numeric(outcome$n_categories))),
    nominal = do.call(rbind, .nominal_class_probabilities(one, params)))
  colnames(probability) <- switch(outcome$family,
    binomial = outcome$binary_levels %||% c("0", "1"), outcome$category_levels)
  probability
}

#' The quantities behind the probability tables of one outcome
#'
#' On the scales the delta method is applied on: the logit of every
#' probability (classes by categories), the difference of the probabilities
#' of every pair of classes, the logarithm of the pair's odds ratio, and the
#' class contrasts of the outcome's own parameters, for the test that the
#' classes share one distribution. The odds are those of the category
#' against the others; for an ordinal outcome those of the category or a
#' higher one against the lower ones (the cumulative odds its thresholds
#' model, Mplus's `Category > c`), which the lowest category does not have.
#' @param x The fit.
#' @param name The outcome.
#' @return A list of `index` (one row per quantity: `kind`, `class`,
#'   `reference_class`, `category`), `value` (the function from the outcome's
#'   packed coordinates to the quantities) and `at`, those coordinates'
#'   positions in the packed vector.
#' @noRd
.mvr_probability_quantities <- function(x, name) {
  spec <- x$spec
  outcome <- spec$outcomes[[name]]
  current <- x$params$outcomes[[name]]
  layout <- .mvr_layout(spec, x$params)
  at <- .mvr_outcome_at(layout, name)
  k <- spec$n_classes
  categories <- colnames(.mvr_category_probabilities(outcome, current))
  n_categories <- length(categories)
  ordinal <- identical(outcome$family, "ordinal")
  pairs <- if (k < 2L) matrix(0L, 0L, 2L) else t(utils::combn(k, 2L))
  full <- .mixture_pack(outcome, current)
  own <- .mvr_own(outcome, names(full))
  logit <- function(p) log(p) - log1p(-p)
  # The odds of a category: its own, or for an ordinal outcome those of the
  # category or a higher one.
  odds_probability <- function(probability) {
    if (!ordinal) return(probability)
    t(apply(probability, 1L, function(row) rev(cumsum(rev(row)))))
  }
  with_odds <- if (ordinal) seq_len(n_categories)[-1L] else seq_len(n_categories)
  # The class contrasts of the outcome's distribution, on the scale of its
  # parameters: logits (or probits), cumulative for an ordinal outcome,
  # against the first category for a nominal one.
  scale_of <- function(probability) {
    link <- .mixture_link(outcome)
    stopifnot("the contrast is written for the logit and probit links" =
                link %in% c("logit", "probit"))
    to_link <- function(p) if (identical(link, "probit")) stats::qnorm(p) else logit(p)
    switch(outcome$family,
           binomial = matrix(to_link(probability[, 2L]), k),
           ordinal = matrix(to_link(odds_probability(probability)[, -1L]), k),
           nominal = matrix(log(probability[, -1L]) - log(probability[, 1L]), k))
  }
  value <- function(theta) {
    full[own] <- theta
    probability <- matrix(.mvr_category_probabilities(
      outcome, .mixture_unpack(outcome, full, current)), k, n_categories)
    odds <- odds_probability(probability)
    scale <- scale_of(probability)
    c(as.vector(logit(probability)),
      as.vector(probability[pairs[, 2L], , drop = FALSE] -
                  probability[pairs[, 1L], , drop = FALSE]),
      as.vector(logit(odds[pairs[, 2L], with_odds, drop = FALSE]) -
                  logit(odds[pairs[, 1L], with_odds, drop = FALSE])),
      as.vector(scale[-1L, , drop = FALSE] -
                  scale[rep(1L, k - 1L), , drop = FALSE]))
  }
  classes <- paste0("class_", seq_len(k))
  grid <- function(kind, class, reference, category) {
    data.frame(kind = rep(kind, length(class)), class = class, reference_class = reference,
               category = category)
  }
  n_scale <- if (identical(outcome$family, "binomial")) 1L else n_categories - 1L
  index <- rbind(
    grid("probability", rep(classes, n_categories), NA_character_,
         rep(categories, each = k)),
    grid("difference", rep(classes[pairs[, 2L]], n_categories),
         rep(classes[pairs[, 1L]], n_categories), rep(categories, each = nrow(pairs))),
    grid("log_odds_ratio", rep(classes[pairs[, 2L]], length(with_odds)),
         rep(classes[pairs[, 1L]], length(with_odds)),
         rep(categories[with_odds], each = nrow(pairs))),
    grid("contrast", rep(classes[-1L], n_scale), rep(classes[[1L]], (k - 1L) * n_scale),
         rep(NA_character_, (k - 1L) * n_scale)))
  list(index = index, value = value, at = at, ordinal = ordinal)
}

#' Probability tables of the categorical outcomes with one distribution per
#' class
#'
#' `"probabilities"`: the probability of every category in every class, its
#' delta-method standard error and an interval formed on the logit scale.
#' `"probability_differences"`: for every pair of classes and category the
#' difference of the probabilities (class minus reference) with its Wald
#' test, the p-values adjusted over the table (Benjamini-Hochberg), and the
#' odds ratio with its standard error and an interval formed on the log
#' scale (none at a boundary). `"probability_tests"`: per outcome the Wald
#' chi-square test that the classes share one distribution, not formed
#' (`boundary`) when a class has an empty category.
#' @param x The fit.
#' @param what One of the three tables.
#' @param level Confidence level.
#' @param inference The inference.
#' @return A data frame.
#' @noRd
.mvr_probability_table <- function(x, what, level, inference) {
  z <- .inference_critical(level, "one_minus")
  tables <- lapply(.mvr_probability_outcomes(x), function(name) {
    quantities <- .mvr_probability_quantities(x, name)
    index <- quantities$index
    delta <- .mvr_delta(inference, quantities$at, quantities$value, level)
    lead <- function(rows) {
      data.frame(outcome = rep(name, sum(rows)),
                 family = rep(x$spec$outcomes[[name]]$family, sum(rows)))
    }
    if (identical(what, "probabilities")) {
      rows <- index$kind == "probability"
      estimate <- stats::plogis(delta$estimate[rows])
      return(cbind(lead(rows), index[rows, c("class", "category")], data.frame(
        estimate = estimate,
        std_error = estimate * (1 - estimate) * delta$std_error[rows],
        conf_low = stats::plogis(delta$estimate[rows] - z * delta$std_error[rows]),
        conf_high = stats::plogis(delta$estimate[rows] + z * delta$std_error[rows]),
        boundary = delta$boundary[rows])))
    }
    if (identical(what, "probability_differences")) {
      rows <- index$kind == "difference"
      table <- cbind(lead(rows), index[rows, c("class", "reference_class", "category")],
                     delta[rows, c("estimate", "std_error")])
      table$statistic <- table$estimate / table$std_error
      table$p_value <- 2 * stats::pnorm(-abs(table$statistic))
      table$p_adjusted <- NA_real_
      table$conf_low <- delta$conf_low[rows]
      table$conf_high <- delta$conf_high[rows]
      ratios <- index$kind == "log_odds_ratio"
      key <- function(rows) paste(index$class[rows], index$reference_class[rows],
                                  index$category[rows])
      found <- match(key(rows), key(ratios))
      log_ratio <- delta$estimate[ratios][found]
      log_error <- delta$std_error[ratios][found]
      table$odds <- if (quantities$ordinal) "category or higher" else "category"
      # At a boundary the odds ratio is zero or infinite; the number the
      # search stopped at is not an estimate of it.
      at_boundary <- delta$boundary[ratios][found]
      log_ratio[at_boundary %in% TRUE] <- NA_real_
      table$odds_ratio <- exp(log_ratio)
      table$odds_ratio_std_error <- exp(log_ratio) * log_error
      table$odds_ratio_low <- exp(log_ratio - z * log_error)
      table$odds_ratio_high <- exp(log_ratio + z * log_error)
      table$boundary <- delta$boundary[rows]
      return(table)
    }
    rows <- which(index$kind == "contrast")
    theta <- inference$theta[quantities$at]
    vcov <- inference$vcov[quantities$at, quantities$at, drop = FALSE]
    scale <- sqrt(pmax(diag(vcov), 0))
    scale[!is.finite(scale)] <- 0
    jacobian <- .inference_numeric_jacobian(quantities$value, theta, scale = scale)[
      rows, , drop = FALSE]
    covariance <- jacobian %*% vcov %*% t(jacobian)
    # A contrast that depends on a held coordinate (a category empty in a
    # class) has no Wald test: its estimate is where the search stopped.
    boundary <- any(delta$boundary[rows])
    usable <- length(rows) > 0L && all(is.finite(covariance)) && !boundary &&
      all(is.finite(delta$estimate[rows]))
    factor <- if (usable) tryCatch(chol(covariance), error = function(condition) NULL)
    if (usable && is.null(factor)) {
      warning(warningCondition(sprintf(paste(
        "The covariance matrix of the class contrasts of `%s` is not positive",
        "definite, so the Wald test that the classes share one distribution is",
        "not formed."), name), class = "latents_singular_information", call = NULL))
    }
    statistic <- if (is.null(factor)) NA_real_ else
      sum(backsolve(factor, delta$estimate[rows], transpose = TRUE)^2)
    cbind(lead(TRUE), data.frame(
      statistic = statistic, df = length(rows),
      p_value = stats::pchisq(statistic, length(rows), lower.tail = FALSE),
      boundary = boundary))
  })
  table <- do.call(rbind, tables)
  if (identical(what, "probability_differences")) {
    table$p_adjusted <- stats::p.adjust(table$p_value, method = "BH")
  }
  # Classes within outcomes, the categories of a class in their own order.
  if (!identical(what, "probability_tests")) {
    table <- table[order(match(table$outcome, x$spec$outcome_names),
                         as.integer(sub("^class_", "", table$class)),
                         if (is.null(table$reference_class)) rep(0L, nrow(table)) else
                           as.integer(sub("^class_", "", table$reference_class)),
                         seq_len(nrow(table))), , drop = FALSE]
  }
  rownames(table) <- NULL
  table
}

#' Zero-inflation table: the logits of a structural zero
#' @noRd
.mvr_inflation_table <- function(x, level, inference) {
  layout <- .mvr_layout(x$spec, x$params)
  at <- which(startsWith(layout$local, "logit_inflation.") & layout$kind == "outcome")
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
  at <- which(layout$kind == "membership")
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
  # `n_observations` counts every value of every outcome; the rows are those
  # of the data with at least one of them.
  n_rows <- length(spec$kept_rows)
  data.frame(
    n_outcomes = spec$n_outcomes,
    family = paste(vapply(spec$outcomes, `[[`, character(1), "family"), collapse = ", "),
    nesting = spec$nesting, n_classes = spec$n_classes, n_units = n_units,
    n_observations = spec$n_observations, log_likelihood = log_lik, n_parameters = k,
    aic = -2 * log_lik + 2 * k, bic = bic,
    bic_rows = -2 * log_lik + k * log(n_rows),
    sabic = -2 * log_lik + k * log((n_units + 2) / 24),
    icl = bic + 2 * .multilpa_entropy_sum(tau),
    entropy = .mixture_relative_entropy(tau), smallest_share = min(colMeans(tau)),
    converged = x$converged, iterations = x$iterations, n_starts = nrow(x$starts),
    n_best_replicated = x$n_best_replicated, boundary = isTRUE(x$boundary),
    identified = x$identified %||% NA,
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
  has <- vapply(numeric_predictors, function(predictors) time %in% predictors, logical(1))
  if (!any(has)) {
    return(refuse(sprintf("`time = \"%s\"` is not a numeric predictor of an outcome.",
                          time)))
  }
  structure(spec$outcome_names[has], time = time)
}

#' An outcome's specification on new predictor rows
#'
#' The fitted design columns, the offset and the zero-inflation covariates
#' of the rows; a binomial outcome with one trial, so its mean is a
#' probability.
#' @param outcome The outcome's specification.
#' @param rows A data frame with the outcome's predictors.
#' @param with_response Whether the outcome itself is read.
#' @return The specification on those rows.
#' @noRd
.mvr_outcome_rows <- function(outcome, rows, with_response = FALSE) {
  at <- .mixture_prediction_regression(outcome, rows, with_response)
  if (.mixture_inflation_regressed(outcome)) {
    at$inflation_x <- .mixture_inflation_rows(outcome, rows)
  }
  at
}

#' The mean of an outcome in every class, on the scale of the outcome
#'
#' The linear predictor with its offset (Gaussian); the mean of the observed,
#' censored outcome (censored normal); the probability of one trial, or the
#' expected successes of the row's trials (binomial); the expected count,
#' with the row's zero inflation (counts); the expected category score,
#' categories scored 1 to C (ordinal). A nominal outcome has no mean: its
#' response is the probability of each category.
#' @param outcome The outcome's specification (on any rows).
#' @param params The outcome's parameters.
#' @return Rows by classes; for a nominal outcome a list of `K` matrices,
#'   rows by categories.
#' @noRd
.mvr_response <- function(outcome, params) {
  if (identical(outcome$family, "nominal")) return(.nominal_class_probabilities(outcome, params))
  .mixture_class_means(outcome, params)
}

#' Trajectory table: each class's linear predictor and mean over time
#'
#' The other numeric predictors (those of an offset and of the zero-inflation
#' covariates among them) are held at their means and factors at their first
#' level. `linear_predictor` includes the offset and has the Wald interval;
#' `response` is the mean of the outcome in the class at the random effects'
#' mean (`.mvr_response()`), and a zero-inflated outcome also has
#' `count_mean`, the mean of its count part. A nominal outcome has one row
#' per `category`, `response` the category's probability and
#' `linear_predictor` its logit against the first category.
#' @noRd
.mvr_trajectory_table <- function(x, level, inference, time = NULL, n_points = 60L) {
  outcomes <- .mvr_time_outcomes(x, time)
  time <- attr(outcomes, "time")
  k <- x$spec$n_classes
  classes <- paste0("class_", seq_len(k))
  families <- vapply(x$spec$outcomes[outcomes], `[[`, character(1), "family")
  z <- .inference_critical(level, "one_minus")
  tables <- lapply(outcomes, function(name) {
    outcome <- x$spec$outcomes[[name]]
    params <- x$params$outcomes[[name]]
    observed <- sort(unique(outcome$model_data[[time]]))
    grid <- if (length(observed) <= n_points) observed else
      seq(min(observed), max(observed), length.out = n_points)
    predictors <- union(all.vars(stats::delete.response(outcome$terms)),
                        all.vars(outcome$inflation_covariates %||% ~1))
    at <- .mvr_outcome_rows(outcome, .mixture_typical_rows(
      outcome$model_data[predictors], time, grid))
    part <- .mvr_outcome_inference(x, inference, name)
    both <- cbind(at$x, at$z)
    if (identical(outcome$family, "nominal")) {
      # One linear predictor per category but the first.
      categories <- outcome$category_levels
      eta <- .nominal_linear_predictors(at, params)
      probability <- .mvr_response(at, params)
      per_class <- lapply(seq_len(k), function(class) {
        data.frame(outcome = name, class = classes[[class]],
                   category = rep(categories, each = length(grid)),
                   time = rep(grid, length(categories)),
                   linear_predictor = c(rep(NA_real_, length(grid)), as.vector(eta[[class]])),
                   std_error = NA_real_, conf_low = NA_real_, conf_high = NA_real_,
                   response = as.vector(probability[[class]]), count_mean = NA_real_)
      })
      return(do.call(rbind, per_class))
    }
    eta <- .mixture_linear_predictors(at, params)
    std_error <- vapply(seq_len(k), function(class) {
      columns <- c(sprintf("coefficient.%s.%s", classes[[class]], colnames(at$x)),
                   if (ncol(at$z) > 0L) sprintf("coefficient.common.%s", colnames(at$z)))
      covariance <- part$vcov[columns, columns, drop = FALSE]
      sqrt(pmax(rowSums((both %*% covariance) * both), 0))
    }, numeric(length(grid)))
    data.frame(outcome = name, class = rep(classes, each = length(grid)),
               category = NA_character_, time = rep(grid, k),
               linear_predictor = as.vector(eta), std_error = as.vector(std_error),
               conf_low = as.vector(eta - z * std_error),
               conf_high = as.vector(eta + z * std_error),
               response = as.vector(.mvr_response(at, params)),
               count_mean = if (.mixture_zero_inflated(outcome$family)) as.vector(exp(eta)) else
                 NA_real_)
  })
  table <- do.call(rbind, tables)
  if (!any(families == "nominal")) table$category <- NULL
  if (!any(.mixture_zero_inflated(families))) table$count_mean <- NULL
  names(table)[names(table) == "time"] <- time
  rownames(table) <- NULL
  table
}

#' One table by name, with its printed layout
#' @noRd
.mvr_table <- function(x, what, level = 0.95, vcov_type = NULL, time = NULL) {
  inference <- if (what %in% c("coefficients", "residual", "random", "inflation",
                               "membership", "trajectories", "probabilities",
                               "probability_differences", "probability_tests")) {
    .mvr_resolve_inference(x, vcov_type)
  }
  table <- switch(what,
    coefficients = .mvr_coefficient_table(x, level, inference),
    classes = .mvr_class_table(x),
    residual = .mvr_residual_table(x, level, inference),
    random = .mvr_random_table(x, level, inference),
    inflation = .mvr_inflation_table(x, level, inference),
    probabilities = , probability_differences = ,
    probability_tests = .mvr_probability_table(x, what, level, inference),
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
      display = c(list(column("Outcome", "outcome", "text"),
                       column("With", "with_outcome", "text")),
                  if ("occasion" %in% names(table)) list(column("Occasion", "occasion", "text")),
                  list(column("Class", "class", "label"),
                     column("Parameter", "parameter", "text"),
                     column("Estimate", "estimate"), interval("estimate")))),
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
    probabilities = list(
      title = sprintf("Category probabilities by class (%s%% CI)", percent),
      display = list(column("Outcome", "outcome", "text"), column("Class", "class", "label"),
                     column("Category", "category", "text"),
                     column("Probability", "estimate", "share"),
                     column("SE", "std_error"), interval("estimate"))),
    probability_differences = list(
      title = sprintf("Differences of category probabilities between classes (%s%% CI)",
                      percent),
      display = list(column("Outcome", "outcome", "text"), column("Class", "class", "label"),
                     column("Minus", "reference_class", "label"),
                     column("Category", "category", "text"),
                     column("Difference", "estimate"), interval("estimate"),
                     column("p", "p_value", "p"), column("Odds ratio", "odds_ratio"))),
    probability_tests = list(
      title = "Equality of the category probabilities across classes (Wald)",
      display = list(column("Outcome", "outcome", "text"),
                     column("Chi-square", "statistic"), column("df", "df", "integer"),
                     column("p", "p_value", "p"))),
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
  .latents_unrounded(get_results.latents_multivariate_regression(x, what = what, ...))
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
                paste0(if (is.null(outcome$random)) "" else
                         sprintf(", random %s", deparse1(outcome$random)),
                       if (is.null(outcome$occasion)) "" else sprintf(
                         ", a residual variance per occasion of `%s`%s",
                         outcome$occasion$time,
                         if (outcome$occasion$by_class) " and class" else ""))))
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
    # A panel per outcome and term.
    table$term <- sprintf("%s: %s", table$outcome, table$term)
    # An estimate without a standard error (on a bound, separated, or of a
    # model without a covariance) has no interval to draw: it is left out,
    # unless no estimate has one, when the estimates are drawn alone.
    with_interval <- !is.na(table$std_error)
    if (any(with_interval)) {
      return(.growth_plot_coefficients(x, key, level, main, subtitle,
                                       table = table[with_interval, , drop = FALSE]))
    }
    table$conf_low <- table$estimate
    table$conf_high <- table$estimate
    drawn <- .growth_plot_coefficients(
      x, key, level, main,
      subtitle %||% "Estimates only: the fit has no standard errors", table = table)
    drawn$data$value_label <- sub(" \\[.*$", "", drawn$data$value_label)
    return(drawn)
  }
  table <- as.data.frame(.mvr_trajectory_table(x, level, .mvr_resolve_inference(x), time))
  time <- attr(.mvr_time_outcomes(x, time), "time")
  names(table)[names(table) == time] <- "trajectory_time"
  table$class_label <- key$label[match(table$class, key$class)]
  # One panel per outcome; a nominal outcome has one per category.
  panel <- if (is.null(table$category)) table$outcome else
    ifelse(is.na(table$category), table$outcome,
           sprintf("%s: %s", table$outcome, table$category))
  table$outcome <- factor(panel, levels = unique(panel))
  # Classes differ in colour and in line type, so the plot reads without colour.
  ggplot2::ggplot(table, ggplot2::aes(trajectory_time, response, colour = class_label,
                                      linetype = class_label)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_wrap(~ outcome, scales = "free_y") +
    # The colour and line-type scales of the classes: lines have no fill or
    # shape to map.
    .growth_scales(key, legend = TRUE)[c(1L, 3L)] +
    ggplot2::labs(x = time, y = "Class mean", colour = "Class", linetype = "Class") +
    .gg_titles(main, subtitle, "Class trajectories of every outcome",
               paste("Mean of each outcome in each class (a nominal outcome: the",
                     "probability of each category), at the random effects' mean")) +
    ggplot2::theme_minimal(base_size = 12)
}

#' An outcome's specification without any row
#'
#' For new data that lack the outcome: it then adds nothing to a unit's
#' likelihood, as a missing outcome does in the fit.
#' @param outcome The outcome's specification.
#' @return The specification with no rows.
#' @noRd
.mvr_without_rows <- function(outcome) {
  outcome$n <- 0L
  outcome$x <- outcome$x[0L, , drop = FALSE]
  outcome$z <- outcome$z[0L, , drop = FALSE]
  outcome$w <- matrix(1, 0L, 1L, dimnames = list(NULL, "(Intercept)"))
  if (!is.null(outcome$random_design)) {
    outcome$random_design <- outcome$random_design[0L, , drop = FALSE]
  }
  if (!is.null(outcome$inflation_x)) outcome$inflation_x <- outcome$inflation_x[0L, , drop = FALSE]
  outcome$y <- outcome$y[0L]
  outcome$trials <- outcome$trials[0L]
  outcome$offset <- outcome$offset[0L]
  outcome$log_normalizer <- outcome$log_normalizer[0L]
  outcome$kept_rows <- integer()
  outcome$unit_index <- integer()
  outcome$units_present <- integer()
  outcome
}

#' The specification of a fit on new data
#'
#' Each outcome's fitted design on the rows of `newdata` (the fit's terms,
#' factor levels, contrasts, censoring points and categories), the units and
#' the membership design. With `with_response` an outcome is read on the
#' rows that have it and its predictors, as in the fit, and the Gaussian
#' block is rebuilt; without, every row needs every outcome's predictors.
#' @param object A `latents_multivariate_regression` fit.
#' @param newdata A data frame.
#' @param with_response Whether the outcomes are read (for posteriors).
#' @return A specification as `.mvr_spec()` returns.
#' @noRd
.mvr_new_spec <- function(object, newdata, with_response) {
  spec <- object$spec
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (!is.data.frame(newdata) || nrow(newdata) == 0L) {
    refuse("`newdata` must be a data frame with at least one row.")
  }
  grouped <- identical(spec$nesting, "group")
  shared <- unique(c(if (grouped) spec$id, all.vars(spec$membership)))
  absent <- setdiff(shared, names(newdata))
  if (length(absent) > 0L) {
    refuse(sprintf("`newdata` has no column%s %s.", if (length(absent) > 1L) "s" else "",
                   paste(sprintf("`%s`", absent), collapse = ", ")))
  }
  if (anyNA(newdata[shared])) {
    refuse(sprintf("`newdata` has missing values in %s.",
                   paste(sprintf("`%s`", shared), collapse = ", ")))
  }
  unit_values <- if (grouped) newdata[[spec$id]] else seq_len(nrow(newdata))
  unit_levels <- sort(unique(unit_values))
  unit_of_row <- match(unit_values, unit_levels)
  blueprint <- spec$membership_design
  membership <- .mixture_prediction_data(stats::model.matrix(
    blueprint$terms, stats::model.frame(blueprint$terms, newdata, xlev = blueprint$xlevels,
                                        na.action = stats::na.fail),
    contrasts.arg = blueprint$contrasts))
  w <- if (grouped) .mixture_group_design(membership, unit_of_row, "membership") else membership
  specs <- lapply(spec$outcomes, function(outcome) {
    needed <- unique(c(
      all.vars(if (with_response) outcome$terms else stats::delete.response(outcome$terms)),
      all.vars(outcome$random %||% ~1), all.vars(outcome$inflation_covariates %||% ~1),
      if (with_response) outcome$occasion$time))
    missing_columns <- setdiff(needed, names(newdata))
    if (length(missing_columns) > 0L && !with_response) {
      refuse(sprintf("`newdata` has no column%s %s (outcome %s).",
                     if (length(missing_columns) > 1L) "s" else "",
                     paste(sprintf("`%s`", missing_columns), collapse = ", "), outcome$name))
    }
    # For posteriors an outcome that is absent, or missing on a row, is left
    # out there, as in the fit.
    if (length(missing_columns) > 0L) return(.mvr_without_rows(outcome))
    rows <- if (with_response) which(stats::complete.cases(newdata[needed])) else
      seq_len(nrow(newdata))
    new <- .mixture_prediction_data(.mvr_outcome_rows(
      outcome, newdata[rows, , drop = FALSE], with_response))
    if (!is.null(outcome$random_design)) {
      new$random_design <- .mixture_prediction_data(stats::model.matrix(
        outcome$random_terms, stats::model.frame(outcome$random_terms,
                                                 newdata[rows, , drop = FALSE],
                                                 na.action = stats::na.fail)))[
        , colnames(outcome$random_design), drop = FALSE]
    }
    new$w <- matrix(1, new$n, 1L, dimnames = list(NULL, "(Intercept)"))
    if (!is.null(outcome$occasion) && with_response) {
      new$occasion <- .mvr_occasions(
        newdata[[outcome$occasion$time]][rows], outcome$occasion$time, unit_of_row[rows],
        length(unit_levels), outcome$occasion$by_class, outcome$name,
        levels = outcome$occasion$levels)
    }
    new$kept_rows <- rows
    new$unit_index <- unit_of_row[rows]
    new$units_present <- sort(unique(new$unit_index))
    new
  })
  in_block <- vapply(specs, function(one) isTRUE(one$in_block), logical(1))
  observed <- vapply(specs, function(one) one$n > 0L, logical(1))
  spec$block <- if (with_response && !is.null(spec$block) && any(in_block & observed)) {
    .mtraj_block(specs[in_block], length(unit_levels), spec$n_classes,
                 spec$residual_covariance, spec$random_covariance, spec$random_diagonal,
                 spec$random_cross_covariance)
  }
  if (is.null(spec$block)) {
    specs <- lapply(specs, function(one) {
      one$in_block <- FALSE
      one
    })
  }
  spec$outcomes <- specs
  spec$structure$w <- w
  spec$structure$n <- length(unit_levels)
  spec$n_units <- length(unit_levels)
  spec$unit_levels <- unit_levels
  spec$unit_of_row <- unit_of_row
  spec$kept_rows <- seq_len(nrow(newdata))
  spec
}

#' Predictions from a mixture regression with several outcomes
#'
#' @param object A `latents_multivariate_regression` fit.
#' @param newdata `NULL` for the fitted rows, or a data frame with the
#'   predictors of every outcome (and `id` for a model with a class per
#'   group; and the outcomes, for `"posterior"` and `"class"`, where an
#'   outcome that is absent or missing on a row is left out as in the fit).
#' @param type `"response"`: the mean of every outcome on every row, over the
#'   classes' prior probabilities. `"class_response"`: the same per class,
#'   with the `prior`. `"posterior"`: each unit's most likely class, its
#'   probability and the posterior of every class given the unit's outcomes.
#'   `"class"`: each unit's most likely class.
#' @param ... Unused.
#' @return A data frame. `"response"`: `outcome`, `row` and `fitted`;
#'   `"class_response"`: `outcome`, `row`, `class`, `prior` and `fitted`. The
#'   mean is the linear predictor with its offset (Gaussian; at the random
#'   effects' mean), the mean of the censored outcome (censored normal), the
#'   expected successes of the row's trials (binomial; a probability for
#'   `newdata`), the expected count with its zero inflation (counts) or the
#'   expected category score, categories scored 1 to C (ordinal); a nominal
#'   outcome has no mean and a row per `category`, `fitted` its probability.
#'   `"posterior"`: one row per unit (`row`, or the `id` column) with
#'   `class`, `posterior` and a `probability_class_k` per class; `"class"`:
#'   the unit and `class`.
#' @noRd
#' @export
predict.latents_multivariate_regression <- function(object, newdata = NULL,
                                                    type = c("response", "class_response",
                                                             "posterior", "class"), ...) {
  type <- .latents_match_formal(type)
  .latents_warn_unused_arguments(list(...), "predict()",
    "A prediction of a mixture regression with several outcomes takes `newdata` and `type`.")
  classifies <- type %in% c("posterior", "class")
  spec <- if (is.null(newdata)) object$spec else .mvr_new_spec(object, newdata, classifies)
  params <- object$params
  k <- spec$n_classes
  classes <- paste0("class_", seq_len(k))
  if (classifies) {
    scored <- object
    scored$spec <- spec
    scored$expectation <- if (is.null(newdata)) object$expectation else
      .mvr_expectation(spec, params)
    table <- .mvr_assignment_table(scored)
    return(if (identical(type, "class")) table[c(names(table)[[1L]], "class")] else table)
  }
  unit_prior <- exp(.mixture_log_softmax(spec$structure$w, params$gamma))
  tables <- lapply(spec$outcome_names, function(name) {
    outcome <- spec$outcomes[[name]]
    prior <- unit_prior[outcome$unit_index, , drop = FALSE]
    response <- .mvr_response(outcome, params$outcomes[[name]])
    if (identical(outcome$family, "nominal")) {
      categories <- outcome$category_levels
      per_class <- lapply(seq_len(k), function(class) {
        data.frame(outcome = name, row = rep(outcome$kept_rows, length(categories)),
                   category = rep(categories, each = outcome$n), class = classes[[class]],
                   prior = rep(prior[, class], length(categories)),
                   fitted = as.vector(response[[class]]))
      })
      if (identical(type, "class_response")) return(do.call(rbind, per_class))
      mixed <- Reduce(`+`, lapply(per_class, function(one) one$prior * one$fitted))
      return(cbind(per_class[[1L]][c("outcome", "row", "category")], fitted = mixed))
    }
    if (identical(type, "response")) {
      return(data.frame(outcome = name, row = outcome$kept_rows, category = NA_character_,
                        fitted = rowSums(prior * response)))
    }
    data.frame(outcome = name, row = rep(outcome$kept_rows, k), category = NA_character_,
               class = rep(classes, each = outcome$n), prior = as.vector(prior),
               fitted = as.vector(response))
  })
  table <- do.call(rbind, tables)
  if (all(is.na(table$category))) table$category <- NULL
  rownames(table) <- NULL
  table
}
