# Direct effects of covariates on ordinal and count indicators.
#
# Each of these indicators has one linear predictor per class that its
# categories or counts depend on: the location eta_k of an ordinal indicator
# (the adjacent-category logit, log P(c | k) / P(c - 1 | k) = a_c + eta_k, or
# the cumulative link, P(y <= c | k) = F(tau_c - eta_k)), and the log mean of a
# count, log mu_k. A direct effect moves that predictor with a covariate z,
#
#   eta_ik = eta_k + b' z_i        log mu_ik = log mu_k + b' z_i,
#
# by the same amount in every class, or, class-varying, by b_k' z_i in class k
# (differential item functioning; Bandeen-Roche et al. 1997). This is Mplus's
# `u ON x` for a `CATEGORICAL` (cumulative logit or probit) or `COUNT`
# indicator, and Latent GOLD's `y <- 1 + Cluster + z` for an ordinal or
# Poisson one. The class parameters are reported at z = 0. A zero-inflated
# count's effect moves its count part only, as Mplus's `u ON x` does (Mplus's
# `u#1 ON x` would move the inflation logit, which is not fitted); its
# structural-zero probabilities stay one per class.
#
# The effects ride in the fit's `extra` carrier as `location_direct`, beside
# the ordinal and count blocks, and every evaluation of the likelihood sees
# them: an indicator with effects has each row's own probabilities or mean.
# Its M-step solves the class predictors (and the ordinal intercepts or
# thresholds, and the negative-binomial dispersions) together with its
# effects, by Newton steps on the weighted log likelihood stacked over the
# classes, which never lower it; a zero-inflated count first sets its
# structural-zero probabilities to their maximum with the count part held,
# then refits the count part by EM over the structural zeros, as without
# effects (`.latents_zero_inflated_maximize()`).
#
# Bandeen-Roche, K., Miglioretti, D. L., Zeger, S. L., & Rathouz, P. J. (1997).
# Latent variable regression for multiple discrete outcomes. Journal of the
# American Statistical Association, 92, 1375-1386.

#' Validate direct effects on ordinal and count indicators and prepare their
#' carrier
#'
#' @param data The fitting data.
#' @param effects Rows of `.latents_parse_direct_effects()` whose indicator is
#'   ordinal or count.
#' @param vars The fit's indicators.
#' @param extra The prepared ordinal and count indicators.
#' @param contributing Logical per row: `FALSE` for a row of sampling weight
#'   zero; `NULL` for every row.
#' @param n_profiles Number of classes, for the class-varying effects.
#' @return A list with `covariates` (rows by covariates), `effects` (one row
#'   per effect and, for a class-varying one, class: `indicator`,
#'   `covariate`, `family` (`"ordinal"` or `"count"`), `column` (its column of
#'   the ordinal or count matrix), `covariate_column` and `class`),
#'   `scales` (each effect's covariate standard deviation on the rows that
#'   observe its indicator) and `contributing` (`NULL`, or with rows of
#'   weight zero the logical rows of positive weight; see
#'   `.latents_location_pieces()`).
#' @noRd
.latents_prepare_location_direct <- function(data, effects, vars, extra,
                                             contributing = NULL, n_profiles = 1L) {
  covariates <- unique(effects$covariate)
  values <- .latents_check_direct_covariates(data, covariates, vars)
  contributing <- contributing %||% rep(TRUE, nrow(data))
  ordinal <- colnames(extra$ordinal) %||% character()
  family <- ifelse(effects$indicator %in% ordinal, "ordinal", "count")
  column <- ifelse(family == "ordinal", match(effects$indicator, ordinal),
                   match(effects$indicator, colnames(extra$count)))
  observed_of <- function(row) {
    source <- if (family[[row]] == "ordinal") extra$ordinal else extra$count
    !is.na(source[, column[[row]]]) & contributing
  }
  constant <- vapply(seq_len(nrow(effects)), function(row) {
    length(unique(values[observed_of(row), effects$covariate[[row]]])) < 2L
  }, logical(1))
  if (any(constant)) {
    stop(errorCondition(sprintf(paste(
      "The direct effect%s %s cannot be told apart from the class parameters: the",
      "covariate takes one value only in the rows that observe the indicator",
      "(with a positive weight)."),
      if (sum(constant) > 1L) "s" else "",
      paste(sprintf("\"%s ~ %s\"", effects$indicator[constant],
                    effects$covariate[constant]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  .latents_check_direct_rank(values, effects, function(indicator) {
    observed_of(match(indicator, effects$indicator))
  })
  prepared <- data.frame(indicator = effects$indicator, covariate = effects$covariate,
                         family = family, column = as.integer(column),
                         covariate_column = match(effects$covariate, covariates),
                         varying = effects$varying %||% rep(FALSE, nrow(effects)),
                         stringsAsFactors = FALSE)
  scales <- vapply(seq_len(nrow(effects)), function(row) {
    stats::sd(values[observed_of(row), effects$covariate[[row]]])
  }, numeric(1))
  expanded <- .latents_expand_varying(prepared, n_profiles)
  list(covariates = values, effects = expanded,
       scales = scales[match(paste(expanded$indicator, expanded$covariate),
                             paste(prepared$indicator, prepared$covariate))],
       contributing = if (all(contributing)) NULL else contributing)
}

#' Put prepared ordinal and count direct effects into the extra carrier
#' @param extra The carrier.
#' @param direct From `.latents_prepare_location_direct()`.
#' @return The carrier with `location_direct`.
#' @noRd
.latents_add_location_direct <- function(extra, direct) {
  extra$location_direct <- direct
  extra
}

#' The effect rows of one ordinal or count indicator
#' @param extra The carrier, or `NULL`.
#' @param family `"ordinal"` or `"count"`.
#' @param column The indicator's column.
#' @return Row numbers of `extra$location_direct$effects`; empty without any.
#' @noRd
.latents_location_rows <- function(extra, family, column) {
  effects <- extra$location_direct$effects
  if (is.null(effects)) return(integer())
  which(effects$family == family & effects$column == column)
}

#' The shift each row's predictor takes in each class
#' @param direct The carrier's `location_direct` entry.
#' @param values The effects, one per row of its table.
#' @param rows The effect rows of one indicator.
#' @param n_profiles Number of classes.
#' @return A rows-by-classes matrix, `sum b z_i` over the effects acting in
#'   the class.
#' @noRd
.latents_location_shift <- function(direct, values, rows, n_profiles) {
  effects <- direct$effects
  matrix(vapply(seq_len(n_profiles), function(profile) {
    acting <- rows[.latents_effects_in_class(effects[rows, , drop = FALSE], profile)]
    as.vector(direct$covariates[, effects$covariate_column[acting], drop = FALSE] %*%
                values[acting])
  }, numeric(nrow(direct$covariates))), nrow(direct$covariates), n_profiles)
}

#' The design of one indicator's predictor in each class
#'
#' Columns: one per class predictor (the last class's ordinal location is held
#' at zero, so it has none), then one per effect row, nonzero in the classes
#' the effect acts in.
#' @param direct The carrier's `location_direct` entry.
#' @param rows The indicator's effect rows.
#' @param observed Row numbers observing the indicator.
#' @param n_profiles Number of classes.
#' @param n_class_columns Class predictor columns (`n_profiles - 1` ordinal,
#'   `n_profiles` count).
#' @return A list, one `length(observed)`-row design matrix per class.
#' @noRd
.latents_location_design <- function(direct, rows, observed, n_profiles, n_class_columns) {
  effects <- direct$effects
  lapply(seq_len(n_profiles), function(profile) {
    classes <- matrix(0, length(observed), n_class_columns)
    if (profile <= n_class_columns) classes[, profile] <- 1
    acting <- .latents_effects_in_class(effects[rows, , drop = FALSE], profile)
    slopes <- direct$covariates[observed, effects$covariate_column[rows], drop = FALSE]
    cbind(classes, sweep(slopes, 2L, as.numeric(acting), "*"))
  })
}

#' Log densities, scores and location scores of one indicator with effects
#'
#' @param extra The carrier.
#' @param parameters The point.
#' @param family `"ordinal"` or `"count"`.
#' @param j The indicator's column.
#' @param posteriors Rows-by-classes posteriors, or `NULL` for the log
#'   densities alone.
#' @return A list with `log_density` (rows by classes, zero where
#'   unobserved); with `posteriors` also `scores` (rows by the indicator's
#'   class coordinates, in `.latents_extra_coordinates()` order) and
#'   `location` (rows by classes: the posterior-weighted derivative of the
#'   log density in the class predictor, zero where unobserved).
#' @noRd
.latents_location_pieces <- function(extra, parameters, family, j, posteriors = NULL) {
  direct <- extra$location_direct
  rows <- .latents_location_rows(extra, family, j)
  n_rows <- nrow(direct$covariates)
  n_profiles <- nrow(if (identical(family, "ordinal")) parameters$ordinal_locations else
    parameters$count_means)
  shift <- .latents_location_shift(direct, parameters$location_effects, rows, n_profiles)
  log_density <- matrix(0, n_rows, n_profiles)
  location <- matrix(0, n_rows, n_profiles)
  if (identical(family, "ordinal")) {
    code <- extra$ordinal[, j]
    observed <- which(!is.na(code))
    observed <- observed[.latents_location_kept(direct, observed,
                                                shift[observed, , drop = FALSE])]
    y <- code[observed]
    intercepts <- parameters$ordinal_intercepts[[j]]
    locations <- parameters$ordinal_locations[, j]
    n_categories <- length(intercepts) + 1L
    cumulative <- .latents_cumulative(extra)
    link <- extra$ordinal_link %||% "logit"
    per_class <- lapply(seq_len(n_profiles), function(profile) {
      predictor <- locations[[profile]] + shift[observed, profile]
      if (cumulative) {
        # In log space: a row far in a tail keeps its finite log density
        # and its scores (review M3, D8).
        parts <- .latents_cumulative_derivatives(intercepts, predictor, link)
        chosen <- cbind(seq_along(observed), y)
        list(log_density = parts$log_probability[chosen],
             intercepts = matrix(vapply(seq_along(intercepts), function(t) {
               parts$scaled_thresholds[cbind(seq_along(observed), y, t)]
             }, numeric(length(observed))), length(observed)),
             location = parts$scaled_locations[chosen])
      } else {
        log_probability <- .latents_ordinal_log_probabilities(intercepts, predictor)
        probability <- exp(log_probability)
        expected <- drop(probability %*% (seq_len(n_categories) - 1))
        list(log_density = log_probability[cbind(seq_along(observed), y)],
             intercepts = outer(y, seq_len(n_categories)[-1L], "==") -
               probability[, -1L, drop = FALSE],
             location = (y - 1) - expected)
      }
    })
    log_density[observed, ] <- vapply(per_class, `[[`, numeric(length(observed)),
                                      "log_density")
    if (is.null(posteriors)) return(list(log_density = log_density))
    weight <- posteriors[observed, , drop = FALSE]
    intercept_scores <- matrix(0, n_rows, n_categories - 1L)
    intercept_scores[observed, ] <- Reduce(`+`, lapply(seq_len(n_profiles), function(profile) {
      per_class[[profile]]$intercepts * weight[, profile]
    }))
    location[observed, ] <- weight * vapply(per_class, `[[`, numeric(length(observed)),
                                            "location")
    return(list(log_density = log_density,
                scores = cbind(intercept_scores, location[, seq_len(n_profiles - 1L),
                                                          drop = FALSE]),
                location = location))
  }
  value <- extra$count[, j]
  observed <- which(!is.na(value))
  dispersion <- parameters$count_dispersion[, j]
  inflation <- parameters$count_inflation[, j]
  negative_binomial <- .latents_negative_binomial(extra)
  zero_inflated <- .latents_zero_inflated(extra)
  means <- exp(sweep(shift[observed, , drop = FALSE], 2L,
                     log(parameters$count_means[, j]), "+"))
  base <- .latents_count_row_log_density(value[observed], means,
                                         if (negative_binomial) dispersion)
  kept <- .latents_location_kept(direct, observed, base)
  observed <- observed[kept]
  means <- means[kept, , drop = FALSE]
  base <- base[kept, , drop = FALSE]
  y <- value[observed]
  log_density[observed, ] <- if (zero_inflated) {
    .mixture_zero_inflated_log_density(y, base, inflation)
  } else base
  if (is.null(posteriors)) return(list(log_density = log_density))
  weight <- posteriors[observed, , drop = FALSE]
  structural <- if (zero_inflated) .mixture_structural_zero(y, base, inflation) else 0
  count_weight <- weight * (1 - structural)
  fill <- function(block) {
    out <- matrix(0, n_rows, ncol(block))
    out[observed, ] <- block
    out
  }
  if (negative_binomial) {
    size <- matrix(1 / dispersion, length(y), n_profiles, byrow = TRUE)
    mean_scores <- count_weight * size * (y - means) / (size + means)
    dispersion_scores <- count_weight *
      .latents_negative_binomial_dispersion_derivatives(y, means, dispersion)$score
    if (identical(extra$count_dispersion, "equal")) {
      dispersion_scores <- matrix(rowSums(dispersion_scores), length(y))
    }
  } else {
    mean_scores <- count_weight * (y - means)
    dispersion_scores <- matrix(0, length(y), 0L)
  }
  inflation_scores <- if (zero_inflated) {
    weight * (structural - matrix(inflation, length(y), n_profiles, byrow = TRUE))
  } else matrix(0, length(y), 0L)
  location[observed, ] <- mean_scores
  list(log_density = log_density,
       scores = cbind(fill(mean_scores), fill(dispersion_scores), fill(inflation_scores)),
       location = location)
}

#' The observing rows an indicator with direct effects is evaluated on
#'
#' A row of sampling weight zero enters no likelihood, score or M-step, but
#' it keeps a posterior. When its covariates carry its predictor beyond what
#' a double holds (a count mean of `exp(3000)`), its density in this
#' indicator cannot be formed; it is then read as not observing the
#' indicator, and its posterior rests on the others (review M3, D7). A row
#' of positive weight is always kept, so a density that cannot be formed
#' there still stops the fit.
#' @param direct The carrier's `location_direct` entry.
#' @param observed Row numbers observing the indicator.
#' @param values Rows-by-classes values on those rows (predictor shifts or
#'   log densities) that must be finite.
#' @return Logical, one per `observed` row: whether it is evaluated.
#' @noRd
.latents_location_kept <- function(direct, observed, values) {
  contributing <- direct$contributing
  if (is.null(contributing)) return(rep(TRUE, length(observed)))
  contributing[observed] | rowSums(!is.finite(values)) == 0L
}

#' Count-part log densities with a mean per row and class
#' @param y Observed counts.
#' @param means Rows-by-classes means.
#' @param dispersion `NULL` for a Poisson count, or one dispersion per class.
#' @return A rows-by-classes matrix.
#' @noRd
.latents_count_row_log_density <- function(y, means, dispersion = NULL) {
  if (is.null(dispersion)) {
    return(matrix(stats::dpois(y, means, log = TRUE), nrow(means), ncol(means)))
  }
  .mixture_negative_binomial_log_density(
    y, means, matrix(dispersion, nrow(means), ncol(means), byrow = TRUE))
}

#' Scores of the ordinal and count direct effects
#'
#' By Fisher's identity the score of an effect is the posterior-weighted
#' derivative of the log density in its class predictor times the covariate,
#' summed over the classes it acts in.
#' @param extra The carrier.
#' @param posteriors Rows-by-classes posteriors (weighted under sampling
#'   weights).
#' @param parameters The point.
#' @return A rows-by-effects matrix.
#' @noRd
.latents_location_effect_scores <- function(extra, posteriors, parameters) {
  direct <- extra$location_direct
  effects <- direct$effects
  keys <- unique(effects[c("family", "column")])
  locations <- lapply(seq_len(nrow(keys)), function(key) {
    .latents_location_pieces(extra, parameters, keys$family[[key]], keys$column[[key]],
                             posteriors)$location
  })
  owner <- match(paste(effects$family, effects$column),
                 paste(keys$family, keys$column))
  contribution <- vapply(seq_len(nrow(effects)), function(row) {
    location <- locations[[owner[[row]]]]
    class <- effects$class[[row]]
    score <- if (is.na(class)) rowSums(location) else location[, class]
    score * direct$covariates[, effects$covariate_column[[row]]]
  }, numeric(nrow(posteriors)))
  matrix(contribution, nrow(posteriors), nrow(effects))
}

#' Modified Newton ascent on one indicator's weighted log likelihood
#'
#' The Hessian's eigenvalues are reflected, so every direction ascends, and
#' steps are halved until the objective does not fall (to rounding), so the
#' expected complete-data log likelihood never decreases and EM keeps its
#' ascent. Coordinates in `floors` are held at or above their floor; one on
#' its floor whose slope points below it stays there.
#'
#' The solve stops on the Newton decrement, `g' C^-1 g` with `C` the
#' reflected curvature: the gain in the objective a full Newton step
#' predicts. It is in the objective's units whatever the units of the
#' coordinates, so a covariate measured in tiny units (a gradient of 1e-11
#' in its slope that is still worth 5 log-likelihood units) is not stopped
#' early, as a threshold on the gradient itself stopped it (review M3, D1).
#' The threshold, `1e-20 (1 + total)`, is what a gradient of
#' `1e-10 (1 + total)` against a curvature of `total` implies. The
#' reflection's floor and the cap of five on a step are applied with every
#' coordinate in units of its curvature per unit of weight, so they too are
#' free of the coordinates' units.
#' @param theta The start.
#' @param objective,derivatives Functions of `theta`; `derivatives` returns
#'   `gradient` and `hessian` (of the objective).
#' @param total The total weight, for the decrement tolerance.
#' @param floors `NULL`, or a named list with `at` (positions) and `value`.
#' @param max_newton Most Newton steps.
#' @return A list with `theta` and `converged`: `FALSE` when the budget ran
#'   out, or when no step along an ascent direction kept the objective (the
#'   decrement still above its tolerance).
#' @noRd
.latents_location_ascend <- function(theta, objective, derivatives, total,
                                     floors = NULL, max_newton = 200L) {
  value <- objective(theta)
  iteration <- 0L
  converged <- FALSE
  # Newton steps refine one estimate in sequence; nothing to vectorize.
  repeat {
    parts <- derivatives(theta)
    held <- if (is.null(floors)) integer() else {
      at_floor <- floors$at[theta[floors$at] <= floors$value + 1e-12]
      at_floor[parts$gradient[at_floor] < 0]
    }
    free <- setdiff(seq_along(theta), held)
    gradient <- parts$gradient[free]
    if (length(free) == 0L || all(gradient == 0)) {
      converged <- TRUE
      break
    }
    curvature <- -parts$hessian[free, free, drop = FALSE]
    # Each coordinate is measured in units of its own curvature per unit of
    # weight, so the eigenvalue floor and the step cap below do not depend on
    # the units of a covariate: a slope worth 1e12 per unit is reached in as
    # few steps as one worth 1 (review M3, D1).
    units <- sqrt(abs(diag(curvature)) / (1 + total))
    units[!is.finite(units) | units <= 0] <- 1
    scaled <- curvature / outer(units, units)
    spectrum <- eigen((scaled + t(scaled)) / 2, symmetric = TRUE)
    eigenvalues <- pmax(abs(spectrum$values), 1e-10 * (1 + max(abs(spectrum$values))))
    projected <- crossprod(spectrum$vectors, gradient / units)
    decrement <- sum(projected^2 / eigenvalues)
    if (decrement <= 1e-20 * (1 + total)) {
      converged <- TRUE
      break
    }
    if (iteration >= max_newton) break
    direction <- drop(spectrum$vectors %*% (projected / eigenvalues))
    direction <- direction * min(1, 5 / max(abs(direction))) / units
    step <- 1
    accepted <- FALSE
    while (step > 1e-12 && !accepted) {
      candidate <- theta
      candidate[free] <- theta[free] + step * direction
      if (!is.null(floors)) candidate[floors$at] <- pmax(candidate[floors$at], floors$value)
      candidate_value <- objective(candidate)
      # Rounding alone can lower the objective by a hair at the maximum; such
      # a step is accepted rather than halved forty times.
      accepted <- is.finite(candidate_value) &&
        candidate_value >= value - 1e-12 * (1 + abs(value))
      if (!accepted) step <- step / 2
    }
    # The decrement is above its tolerance, yet no step ascends: the solve is
    # stuck, not finished.
    if (!accepted) break
    theta <- candidate
    value <- candidate_value
    iteration <- iteration + 1L
  }
  list(theta = theta, converged = converged)
}

#' M-step of the ordinal and count indicators with direct effects
#'
#' @param extra The carrier.
#' @param posteriors Rows-by-classes posteriors (weighted under sampling
#'   weights).
#' @param blocks The closed-form M-step of the indicators without effects
#'   (`.latents_extra_maximize()`'s blocks), whose entries for the
#'   indicators with effects are replaced.
#' @param previous The current point (the Newton start), or a start without
#'   `location_effects`.
#' @return `blocks`, with the indicators' class parameters and
#'   `location_effects`; `attr(, "solved")` is `FALSE` when an indicator's
#'   Newton solve did not settle, which EM reads so that the fit is not
#'   reported as converged (`.multilpa_maximization()`).
#' @noRd
.latents_location_maximize <- function(extra, posteriors, blocks, previous) {
  direct <- extra$location_direct
  effects <- direct$effects
  n_profiles <- ncol(posteriors)
  # Without effects yet (a start) the indicators begin at their fit without
  # them and the effects at zero.
  started <- !is.null(previous$location_effects)
  values <- if (started) previous$location_effects else numeric(nrow(effects))
  start <- if (started) previous else blocks
  updated <- values
  solved_all <- TRUE
  keys <- unique(effects[c("family", "column")])
  invisible(lapply(seq_len(nrow(keys)), function(key) {
    family <- keys$family[[key]]
    j <- keys$column[[key]]
    rows <- .latents_location_rows(extra, family, j)
    solved <- if (identical(family, "ordinal")) {
      .latents_location_ordinal(extra, posteriors, start, values, rows, j)
    } else .latents_location_count(extra, posteriors, start, values, rows, j)
    updated[rows] <<- solved$effects
    solved_all <<- solved_all && isTRUE(solved$converged)
    if (identical(family, "ordinal")) {
      blocks$ordinal_intercepts[[j]] <<- solved$intercepts
      blocks$ordinal_locations[, j] <<- solved$locations
    } else {
      blocks$count_means[, j] <<- solved$means
      if (!is.null(solved$dispersion)) blocks$count_dispersion[, j] <<- solved$dispersion
      if (!is.null(solved$inflation)) blocks$count_inflation[, j] <<- solved$inflation
    }
  }))
  blocks$location_effects <- updated
  if (!solved_all) attr(blocks, "solved") <- FALSE
  blocks
}

#' Joint M-step of one ordinal indicator and its direct effects
#'
#' Theta is the K - 1 intercepts (thresholds), the first C - 1 class
#' locations and the indicator's effects. The adjacent-category objective is
#' a multinomial logit, concave, with the exact Hessian; the cumulative one is
#' climbed by Fisher scoring (the expected information), concave too (Pratt,
#' 1981), its thresholds kept in order.
#' @return A list with `intercepts`, `locations`, `effects` and `converged`
#'   (whether the Newton solve settled).
#' @noRd
.latents_location_ordinal <- function(extra, posteriors, start, values, rows, j) {
  direct <- extra$location_direct
  n_profiles <- ncol(posteriors)
  code <- extra$ordinal[, j]
  # A row of weight zero adds nothing to the M-step (review M3, D7).
  observed <- which(!is.na(code) & rowSums(posteriors) > 0)
  y <- code[observed]
  weight <- posteriors[observed, , drop = FALSE]
  intercepts <- start$ordinal_intercepts[[j]]
  n_thresholds <- length(intercepts)
  n_categories <- n_thresholds + 1L
  cumulative <- .latents_cumulative(extra)
  link <- extra$ordinal_link %||% "logit"
  designs <- .latents_location_design(direct, rows, observed, n_profiles, n_profiles - 1L)
  scores <- seq_len(n_categories) - 1
  unpack <- function(theta) {
    list(intercepts = theta[seq_len(n_thresholds)], gamma = theta[-seq_len(n_thresholds)])
  }
  objective <- function(theta) {
    point <- unpack(theta)
    if (cumulative && any(diff(point$intercepts) <= 0)) return(-Inf)
    sum(vapply(seq_len(n_profiles), function(profile) {
      predictor <- drop(designs[[profile]] %*% point$gamma)
      log_probability <- if (cumulative) {
        .latents_cumulative_log_probabilities(point$intercepts, predictor, link)
      } else .latents_ordinal_log_probabilities(point$intercepts, predictor)
      sum(weight[, profile] * log_probability[cbind(seq_along(y), y)])
    }, numeric(1)))
  }
  derivatives <- function(theta) {
    point <- unpack(theta)
    pieces <- lapply(seq_len(n_profiles), function(profile) {
      design <- designs[[profile]]
      w <- weight[, profile]
      predictor <- drop(design %*% point$gamma)
      if (cumulative) {
        # The derivatives divided by the probabilities come from log space,
        # so a row far in a tail keeps them (review M3, D8).
        parts <- .latents_cumulative_derivatives(point$intercepts, predictor, link)
        chosen <- cbind(seq_along(y), y)
        by_threshold <- matrix(vapply(seq_len(n_thresholds), function(t) {
          parts$scaled_thresholds[cbind(seq_along(y), y, t)]
        }, numeric(length(y))), length(y))
        gradient <- c(colSums(w * by_threshold),
                      drop(crossprod(design, w * parts$scaled_locations[chosen])))
        # Expected information: sum over categories of dP dP' / P, that is
        # (dP / P)(dP / P)' P.
        information <- Reduce(`+`, lapply(seq_len(n_categories), function(category) {
          cell <- cbind(matrix(parts$scaled_thresholds[, category, ], length(y),
                               n_thresholds),
                        parts$scaled_locations[, category] * design)
          crossprod(cell * sqrt(w * parts$probability[, category]))
        }))
        list(gradient = gradient, hessian = -information)
      } else {
        probability <- exp(.latents_ordinal_log_probabilities(point$intercepts, predictor))
        expected <- drop(probability %*% scores)
        spread <- drop(probability %*% scores^2) - expected^2
        upper <- probability[, -1L, drop = FALSE]
        gradient <- c(colSums(w * (outer(y, seq_len(n_categories)[-1L], "==") - upper)),
                      drop(crossprod(design, w * ((y - 1) - expected))))
        intercept_block <- diag(colSums(w * upper), n_thresholds) - crossprod(upper * sqrt(w))
        cross <- crossprod(w * upper * (matrix(scores[-1L], length(y), n_thresholds,
                                               byrow = TRUE) - expected), design)
        slope_block <- crossprod(design * (w * spread), design)
        list(gradient = gradient,
             hessian = -rbind(cbind(intercept_block, cross), cbind(t(cross), slope_block)))
      }
    })
    list(gradient = Reduce(`+`, lapply(pieces, `[[`, "gradient")),
         hessian = Reduce(`+`, lapply(pieces, `[[`, "hessian")))
  }
  theta <- c(intercepts, start$ordinal_locations[seq_len(n_profiles - 1L), j], values[rows])
  solved <- .latents_location_ascend(theta, objective, derivatives, sum(weight))
  point <- unpack(solved$theta)
  list(intercepts = point$intercepts,
       locations = c(point$gamma[seq_len(n_profiles - 1L)], 0),
       effects = point$gamma[n_profiles - 1L + seq_along(rows)],
       converged = solved$converged)
}

#' Joint M-step of one count indicator and its direct effects
#'
#' Theta is the C log means at a covariate of zero, the indicator's effects
#' and, for a negative binomial, its log dispersions (one shared or one per
#' class), climbed by modified Newton steps with the exact Hessian. A
#' zero-inflated count first takes each class's structural-zero probability
#' at its maximum with the count part held (a concave problem in the
#' probability, solved by `stats::uniroot()` on its derivative), then refits
#' the count part to the counts weighted by their probability of coming from
#' it, one EM step over the structural zeros (Lambert, 1992).
#' @return A list with `means`, `effects`, `converged` (whether the Newton
#'   solve settled), and `dispersion` and `inflation` where the count model
#'   has them.
#' @noRd
.latents_location_count <- function(extra, posteriors, start, values, rows, j) {
  direct <- extra$location_direct
  n_profiles <- ncol(posteriors)
  value <- extra$count[, j]
  # A row of weight zero adds nothing to the M-step (review M3, D7).
  observed <- which(!is.na(value) & rowSums(posteriors) > 0)
  y <- value[observed]
  weight <- posteriors[observed, , drop = FALSE]
  negative_binomial <- .latents_negative_binomial(extra)
  zero_inflated <- .latents_zero_inflated(extra)
  shared <- identical(extra$count_dispersion, "equal")
  n_dispersion <- if (!negative_binomial) 0L else if (shared) 1L else n_profiles
  designs <- .latents_location_design(direct, rows, observed, n_profiles, n_profiles)
  n_gamma <- ncol(designs[[1L]])
  dispersion <- if (negative_binomial) {
    pmax(start$count_dispersion[, j], .latents_min_dispersion)
  }
  inflation <- if (zero_inflated) start$count_inflation[, j]
  gamma <- c(log(start$count_means[, j]), values[rows])
  predictors <- function(gamma) {
    vapply(designs, function(design) drop(design %*% gamma), numeric(length(y)))
  }
  if (zero_inflated) {
    # The structural-zero probabilities at their maximum, the count part held.
    means <- exp(matrix(predictors(gamma), length(y)))
    zero_probability <- exp(.latents_count_row_log_density(rep(0, length(y)), means,
                                                           dispersion))
    bound <- stats::plogis(.latents_min_inflation_logit)
    inflation <- vapply(seq_len(n_profiles), function(profile) {
      w <- weight[, profile]
      zero <- y == 0
      slope <- function(p) {
        sum(w[zero] * (1 - zero_probability[zero, profile]) /
              (p + (1 - p) * zero_probability[zero, profile])) - sum(w[!zero]) / (1 - p)
      }
      if (slope(bound) <= 0) return(bound)
      if (slope(1 - bound) >= 0) return(1 - bound)
      stats::uniroot(slope, c(bound, 1 - bound), tol = 1e-15)$root
    }, numeric(1))
    base <- .latents_count_row_log_density(y, means, dispersion)
    weight <- weight * (1 - .mixture_structural_zero(y, base, inflation))
  }
  unpack <- function(theta) {
    list(gamma = theta[seq_len(n_gamma)],
         dispersion = if (negative_binomial)
           rep_len(exp(theta[n_gamma + seq_len(n_dispersion)]), n_profiles))
  }
  objective <- function(theta) {
    point <- unpack(theta)
    means <- exp(matrix(predictors(point$gamma), length(y)))
    sum(weight * .latents_count_row_log_density(y, means, point$dispersion))
  }
  derivatives <- function(theta) {
    point <- unpack(theta)
    means <- exp(matrix(predictors(point$gamma), length(y)))
    if (!negative_binomial) {
      return(list(
        gradient = Reduce(`+`, lapply(seq_len(n_profiles), function(profile) {
          drop(crossprod(designs[[profile]], weight[, profile] * (y - means[, profile])))
        })),
        hessian = -Reduce(`+`, lapply(seq_len(n_profiles), function(profile) {
          crossprod(designs[[profile]] * (weight[, profile] * means[, profile]),
                    designs[[profile]])
        }))))
    }
    size <- matrix(1 / point$dispersion, length(y), n_profiles, byrow = TRUE)
    spread <- (size + means)^2
    dispersion_parts <- .latents_negative_binomial_dispersion_derivatives(
      y, means, point$dispersion)
    hessian <- matrix(0, n_gamma + n_dispersion, n_gamma + n_dispersion)
    gradient <- numeric(n_gamma + n_dispersion)
    invisible(lapply(seq_len(n_profiles), function(profile) {
      design <- designs[[profile]]
      w <- weight[, profile]
      r <- size[, profile]
      mu <- means[, profile]
      at <- n_gamma + if (shared) 1L else profile
      gradient[seq_len(n_gamma)] <<- gradient[seq_len(n_gamma)] +
        drop(crossprod(design, w * r * (y - mu) / (r + mu)))
      gradient[at] <<- gradient[at] + sum(w * dispersion_parts$score[, profile])
      hessian[seq_len(n_gamma), seq_len(n_gamma)] <<-
        hessian[seq_len(n_gamma), seq_len(n_gamma)] +
        crossprod(design * (w * -r * mu * (r + y) / spread[, profile]), design)
      cross <- drop(crossprod(design, w * -r * mu * (y - mu) / spread[, profile]))
      hessian[seq_len(n_gamma), at] <<- hessian[seq_len(n_gamma), at] + cross
      hessian[at, seq_len(n_gamma)] <<- hessian[at, seq_len(n_gamma)] + cross
      hessian[at, at] <<- hessian[at, at] + sum(w * dispersion_parts$curvature[, profile])
    }))
    list(gradient = gradient, hessian = hessian)
  }
  theta <- c(gamma, if (negative_binomial) log(dispersion[seq_len(n_dispersion)]))
  floors <- if (negative_binomial) {
    list(at = n_gamma + seq_len(n_dispersion), value = log(.latents_min_dispersion))
  }
  solved <- .latents_location_ascend(theta, objective, derivatives, sum(weight),
                                     floors = floors)
  point <- unpack(solved$theta)
  list(means = exp(point$gamma[seq_len(n_profiles)]),
       effects = point$gamma[-seq_len(n_profiles)],
       dispersion = point$dispersion, inflation = inflation,
       converged = solved$converged)
}

#' The ordinal and count direct effects as table rows
#' @param x A fit with such effects.
#' @param errors The fit's inference table, or `NULL`.
#' @return One row per effect, as `.latents_continuous_direct_frame()`.
#' @noRd
.latents_location_direct_frame <- function(x, errors) {
  .latents_effects_frame(x$extra_data$location_direct$effects, x$location_effects, errors)
}

#' Rebuild a fit's ordinal and count direct-effect covariates from a data frame
#' @param direct The fit's `location_direct` entry.
#' @param data A data frame with the covariate columns.
#' @return The entry with the covariates read from `data`.
#' @noRd
.latents_location_direct_like <- function(direct, data) {
  direct$covariates <- .latents_direct_covariates(data, colnames(direct$covariates))
  # Every row of other data is evaluated; the fit's zero-weight rows are its own.
  direct$contributing <- NULL
  direct
}
