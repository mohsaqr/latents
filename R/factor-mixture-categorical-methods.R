# Tables and methods of a factor mixture model of categorical indicators.

utils::globalVariables(c("indicator", "loading", "profile"))

#' Names of the tables a categorical factor mixture fit offers
#' @param fit A `latents_fmm_categorical` fit, or `NULL` for the tables of
#'   any fit.
#' @return A character vector; the first is the primary table. A fit has the
#'   measurement tables of the kinds of indicator it holds, and a rotated fit
#'   the tables of its rotation.
#' @noRd
.fmc_tables <- function(fit = NULL) {
  family <- if (is.null(fit)) c("binary", "ordinal", "count") else fit$family
  has <- function(kind) any(family %in% kind)
  c("coefficients",
    if (has(c("binary", "ordinal"))) "thresholds", if (has("count")) "intercepts",
    "loadings", "factor_means", "factor_covariances",
    if (!is.null(fit[["rotation"]])) c("factor_correlations", "standardized", "rotation"),
    "profile_probabilities",
    if (has("binary")) "responses", if (has("ordinal")) "ordinal",
    if (has("count")) "count_means",
    "assignments", "posteriors", "factor_scores", "entropy", "information_criteria",
    "fit", "starts", if (!is.null(fit[["data"]])) "data")
}

#' Covariance of the packed parameters
#'
#' @param fit A `latents_fmm_categorical` fit.
#' @param type `"observed"` (inverse observed information) or `"robust"` (the
#'   sandwich, the rows as units; Mplus's MLR without its `n / (n - 1)`).
#' @param held What the rows and columns of the parameters at the edge hold:
#'   `NA`, or 0 for the covariance conditional on them that the delta method
#'   takes.
#' @return A named covariance matrix. Raises `latents_boundary_fit` when the
#'   fit has no positive definite information or was not estimated, and
#'   `latents_no_converge` when it did not converge.
#' @noRd
.fmc_vcov <- function(fit, type = c("observed", "robust"), held = NA_real_) {
  type <- match.arg(type)
  if (identical(fit$max_iter, 0L)) {
    stop(errorCondition(paste(
      "This fit was not estimated (`max_iter = 0`), so it has no covariance",
      "of its parameters."), class = "latents_boundary_fit", call = NULL))
  }
  if (!isTRUE(fit$converged)) {
    stop(errorCondition(paste(
      "This fit did not converge: its estimates are not at a maximum, so the",
      "information there is not the covariance of an estimator. Refit with more",
      "iterations or starts."), class = "latents_no_converge", call = NULL))
  }
  if (is.null(fit$information) ||
      (isTRUE(fit$boundary) && is.null(fit$edge$covariance))) {
    stop(errorCondition(if (isTRUE(fit$coincident_profiles)) paste(
      "Two profiles of this fit have the same parameters, so their proportions",
      "are not determined and it has no Wald covariance.") else paste(
      "The observed information of this fit is not positive definite, so it has",
      "no Wald covariance."),
      class = "latents_boundary_fit", call = NULL))
  }
  bread <- fit$edge$covariance %||% .inference_invert(fit$information)
  covariance <- if (identical(type, "observed")) bread else {
    scores <- if (is.null(fit$edge)) fit$pattern_scores else {
      # The directions the free parameters move in.
      parts <- eigen(bread, symmetric = TRUE)
      fit$pattern_scores %*% parts$vectors[, parts$values > 1e-12 * max(parts$values),
                                           drop = FALSE]
    }
    .inference_require_rank(scores, paste(
      "%d distinct response patterns give scores of rank %d for %d parameters;",
      "the robust covariance needs at least as many patterns as parameters.",
      "Use the observed information."), formatted = TRUE)
    if (.latents_has_design(fit)) {
      # Strata, the finite population correction and a subpopulation
      # (R/survey-design.R): the rows are the units, each with the score of
      # its response pattern; a row without a response has none.
      .latents_design_sandwich(
        .latents_fit_design(fit), bread,
        fit$pattern_scores[fit$design$pattern_of_row, , drop = FALSE],
        scored = fit$informative)
    } else {
      meat <- crossprod(sqrt(fit$pattern_squared_weights) * fit$pattern_scores)
      .inference_sandwich(bread, meat, fit$n_informative)
    }
  }
  if (!is.null(fit$edge) && is.na(held)) {
    covariance[fit$edge$named, ] <- NA_real_
    covariance[, fit$edge$named] <- NA_real_
  }
  dimnames(covariance) <- list(names(fit$coefficients), names(fit$coefficients))
  covariance
}

#' The marginal response distribution of each indicator in each profile
#'
#' Category probabilities (and a count's mean) averaged over the factor's
#' normal distribution in the profile, summed on 1601 equally spaced points
#' from -8 to 8 standard deviations; a count's mean is
#' `exp(nu + lambda alpha + lambda^2 psi / 2)`. With blocks the factor of an
#' item is the subject's plus its block's, of variance `psi + omega`.
#' @param fit A `latents_fmm_categorical` fit.
#' @return A list with `layout` (one row per quantity: `kind`, `profile`,
#'   `item`, `category`, `scale`) and `transform`, a function of a packed
#'   vector returning the quantities in that order.
#' @noRd
.fmc_derived <- function(fit) {
  spec <- fit$spec
  profiles <- seq_len(spec$n_profiles)
  points <- seq(-8, 8, length.out = 1601L)
  weight <- stats::dnorm(points) * (points[2L] - points[1L])
  categorical <- which(spec$family != "count")
  counted <- which(spec$family == "count")
  layout <- do.call(rbind, c(
    list(data.frame(kind = character(), profile = integer(), item = integer(),
                    category = integer(), scale = character())),
    lapply(categorical, function(item) {
      categories <- seq_len(spec$n_categories[item])
      data.frame(kind = if (spec$family[item] == "binary") "response" else "ordinal",
                 profile = rep(profiles, each = length(categories)), item = item,
                 category = rep(categories, times = length(profiles)),
                 scale = "probability")
    }),
    lapply(counted, function(item) {
      data.frame(kind = "count_mean", profile = profiles, item = item,
                 category = NA_integer_, scale = "positive")
    })))
  transform <- function(theta) {
    parameters <- .fmc_unpack(theta, spec)
    # Several factors: an indicator's linear predictor `lambda' f` is normal
    # with mean `lambda' alpha` and variance `lambda' Psi lambda`, so its
    # response distribution is the same one-dimensional average.
    if (isTRUE(spec$multi)) {
      parameters <- .fmq_predictor_moments(parameters, spec)
    }
    probabilities <- unlist(lapply(categorical, function(item) {
      lapply(profiles, function(profile) {
        variance <- parameters$variances[profile]
        if (!is.null(parameters$block_variances)) {
          variance <- variance + parameters$block_variances
        }
        f <- parameters$means[profile] + sqrt(variance) * points
        cuts <- parameters$thresholds[[item]][profile, ]
        loading <- if (isTRUE(spec$multi)) 1 else parameters$loadings[profile, item]
        if (isTRUE(spec$multi)) {
          f <- parameters$predictor_mean[profile, item] +
            sqrt(parameters$predictor_variance[profile, item]) * points
        }
        density <- vapply(seq_len(spec$n_categories[item]), function(category) {
          exp(.fmc_density(spec$family[item], spec$ordinal_model, rep(category, length(f)),
                           matrix(loading * f), cuts)$log_density)
        }, numeric(length(f)))
        drop(weight %*% density)
      })
    }))
    means <- unlist(lapply(counted, function(item) {
      if (isTRUE(spec$multi)) {
        return(exp(parameters$thresholds[[item]][, 1L] + parameters$predictor_mean[, item] +
                     parameters$predictor_variance[, item] / 2))
      }
      loading <- parameters$loadings[, item]
      exp(parameters$thresholds[[item]][, 1L] + loading * parameters$means +
            loading^2 * parameters$variances / 2)
    }))
    c(probabilities, means)
  }
  list(layout = layout, transform = transform)
}

#' The covariance the tables' standard errors come from
#' @param fit A `latents_fmm_categorical` fit.
#' @param vcov_type `"observed"` or `"robust"`.
#' @return The covariance of the parameters given those held at the edge of
#'   their range (zero in their rows), or `NULL` for a fit without one.
#' @noRd
.fmc_covariance <- function(fit, vcov_type) {
  available <- !is.null(fit$information) && fit$max_iter > 0L && isTRUE(fit$converged) &&
    (!isTRUE(fit$boundary) || !is.null(fit$edge$covariance))
  if (available) .fmc_vcov(fit, vcov_type, held = 0)
}

#' Estimates, standard errors and intervals of the parameters and derived
#' quantities
#' @param fit A `latents_fmm_categorical` fit.
#' @param level Confidence level.
#' @param vcov_type `"observed"` or `"robust"`.
#' @return A list with `coefficients` (one row per packed parameter) and
#'   `derived` (the quantities of `.fmc_derived()` beside their layout and
#'   the profile proportions), each with `estimate`, `standard_error`,
#'   `statistic`, `p_value`, `conf_low` and `conf_high`; standard errors are
#'   `NA` when the fit has no Wald covariance.
#' @noRd
.fmc_inference <- function(fit, level, vcov_type) {
  theta <- fit$coefficients
  at_edge <- fit$edge$named %||% rep(FALSE, length(theta))
  # A threshold at its least distance from the one before it has its error.
  marked <- at_edge | (fit$edge$tied %||% rep(FALSE, length(theta)))
  covariance <- .fmc_covariance(fit, vcov_type)
  available <- !is.null(covariance)
  standard_error <- if (available) .latents_errors_of(diag(covariance)) else
    rep(NA_real_, length(theta))
  derived <- .fmc_derived(fit)
  spec <- fit$spec
  # The profile proportions are derived from the logits.
  proportion <- function(point) exp(.fmc_unpack(point, spec)$log_pi)
  transform <- function(point) c(derived$transform(point), proportion(point))
  layout <- rbind(derived$layout, data.frame(
    kind = "proportion", profile = seq_len(spec$n_profiles), item = NA_integer_,
    category = NA_integer_, scale = "probability"))
  values <- transform(theta)
  derived_error <- if (available) {
    .inference_delta_se(
      .inference_numeric_jacobian(transform, theta, scale = standard_error), covariance)
  } else rep(NA_real_, length(values))
  standard_error[at_edge] <- NA_real_
  # A probability of zero or one, a mean of zero, and an empty profile's own.
  derived_edge <- if (is.null(fit$edge)) rep(FALSE, length(values)) else {
    binary <- layout$kind == "response" & values >= 1 - .fmc_edge_probability
    values <= .fmc_edge_probability | binary |
      layout$profile %in% which(proportion(theta) <= .fmc_edge_probability)
  }
  derived_error[derived_edge] <- NA_real_
  wald <- function(estimate, error, kind) {
    table <- .inference_wald(unname(estimate), unname(error), level)
    bounds <- .multilpa_wald_bounds(table$estimate, table$std_error, kind,
                                    .inference_critical(level))
    data.frame(estimate = table$estimate, standard_error = table$std_error,
               statistic = table$statistic, p_value = table$p_value,
               conf_low = bounds$low, conf_high = bounds$high)
  }
  list(coefficients = cbind(wald(theta, standard_error, rep("real", length(theta))),
                            boundary = marked),
       derived = cbind(layout, wald(values, derived_error, layout$scale),
                       boundary = derived_edge))
}

#' Where each packed parameter sits: its block, profile, indicator and cut
#' @param spec Result of `.fmc_spec()`.
#' @return A data frame with one row per parameter: `parameter`, `block`,
#'   `profile` (a number, `NA` for a shared parameter), `indicator` and `cut`.
#' @noRd
.fmc_parameter_layout <- function(spec) {
  if (isTRUE(spec$multi)) return(.fmq_parameter_layout(spec))
  cells <- rbind(
    data.frame(index = spec$logit_index, profile = seq_len(spec$n_profiles),
               item = NA_integer_, cut = NA_integer_),
    do.call(rbind, lapply(seq_len(spec$n_items), function(item) {
      index <- spec$threshold_index[[item]]
      data.frame(index = as.vector(index), profile = as.vector(row(index)),
                 item = item, cut = as.vector(col(index)))
    })),
    data.frame(index = as.vector(spec$loading_index),
               profile = as.vector(row(spec$loading_index)),
               item = as.vector(col(spec$loading_index)), cut = NA_integer_),
    data.frame(index = spec$mean_index, profile = seq_len(spec$n_profiles),
               item = NA_integer_, cut = NA_integer_),
    data.frame(index = spec$variance_index, profile = seq_len(spec$n_profiles),
               item = NA_integer_, cut = NA_integer_))
  if (!is.null(spec$blocks)) {
    cells <- rbind(cells, data.frame(index = spec$block_variance_index,
                                     profile = seq_len(spec$n_profiles),
                                     item = NA_integer_, cut = NA_integer_))
  }
  cells <- cells[!is.na(cells$index), , drop = FALSE]
  shared <- tapply(cells$profile, cells$index, function(values) length(unique(values)) > 1L)
  first <- cells[!duplicated(cells$index), , drop = FALSE]
  first <- first[match(seq_len(spec$n), first$index), , drop = FALSE]
  data.frame(parameter = spec$names, block = spec$block,
             profile = ifelse(shared[as.character(first$index)], NA_integer_, first$profile),
             indicator = spec$items[first$item], cut = first$cut, row.names = NULL)
}

#' One table of a categorical factor mixture fit
#' @param fit A `latents_fmm_categorical` fit.
#' @param what Table name.
#' @param level,vcov_type Confidence level and covariance type.
#' @return A data frame.
#' @noRd
.fmc_table <- function(fit, what, level = 0.95, vcov_type = "observed") {
  spec <- fit$spec
  n_profiles <- spec$n_profiles
  profiles <- seq_len(n_profiles)
  items <- fit$vars
  # A rotated fit reports its rotated factors (R/factor-rotation-categorical.R).
  if (!is.null(fit[["rotation"]]) && what %in% .rotation_categorical_tables()) {
    return(.rotation_categorical_table(fit, what, level, vcov_type))
  }
  needs_inference <- c("coefficients", "thresholds", "intercepts", "loadings",
                       "factor_means", "factor_covariances", "profile_probabilities",
                       "responses", "ordinal", "count_means")
  inference <- if (what %in% needs_inference) .fmc_inference(fit, level, vcov_type)
  measured <- c("standard_error", "conf_low", "conf_high", "boundary")
  parameters <- fit$parameters
  layout <- .fmc_parameter_layout(spec)
  coefficients <- if (!is.null(inference)) cbind(layout, inference$coefficients)
  # One row per profile and cell of a block, fixed values included with no
  # standard error; a shared parameter repeats its row in every profile.
  per_profile <- function(index, value, name, extra) {
    rows <- coefficients[match(index, seq_len(spec$n)), measured, drop = FALSE]
    frame <- data.frame(extra, value, rows, row.names = NULL)
    names(frame)[ncol(extra) + 1L] <- name
    # A fixed value is not at a bound.
    frame$boundary <- frame$boundary %in% TRUE
    frame
  }
  derived <- function(kind, name) {
    cells <- inference$derived[inference$derived$kind == kind, , drop = FALSE]
    data.frame(profile = cells$profile, indicator = items[cells$item],
               category = vapply(seq_len(nrow(cells)), function(row) {
                 fit$categorical_levels[[cells$item[row]]][cells$category[row]] %||%
                   NA_character_
               }, character(1)),
               stats::setNames(cells["estimate"], name), cells[measured],
               row.names = NULL)
  }
  multi <- isTRUE(spec$multi)
  if (multi && what %in% c("loadings", "factor_means", "factor_covariances")) {
    return(.fmq_table(fit, what, coefficients))
  }
  switch(what,
    coefficients = data.frame(coefficients, row.names = NULL),
    thresholds = {
      categorical <- which(spec$family != "count")
      do.call(rbind, lapply(categorical, function(item) {
        index <- spec$threshold_index[[item]]
        per_profile(as.vector(t(index)), as.vector(t(parameters$thresholds[[item]])),
                    "threshold",
                    data.frame(profile = rep(profiles, each = ncol(index)),
                               indicator = items[item],
                               cut = rep(seq_len(ncol(index)), times = n_profiles)))
      }))
    },
    intercepts = do.call(rbind, lapply(which(spec$family == "count"), function(item) {
      per_profile(spec$threshold_index[[item]][, 1L], parameters$thresholds[[item]][, 1L],
                  "intercept", data.frame(profile = profiles, indicator = items[item]))
    })),
    loadings = per_profile(as.vector(t(spec$loading_index)), as.vector(t(parameters$loadings)),
                           "loading",
                           data.frame(profile = rep(profiles, each = spec$n_items),
                                      indicator = rep(items, times = n_profiles),
                                      factor = "factor_1")),
    factor_means = per_profile(spec$mean_index, parameters$means, "mean",
                               data.frame(profile = profiles, factor = "factor_1")),
    factor_covariances = {
      # The variance's error by the delta method from its log.
      variance_rows <- function(index, variances, factor) {
        frame <- per_profile(index, variances, "covariance",
                             data.frame(profile = profiles, factor = factor, with = factor))
        scale <- ifelse(is.na(index), NA_real_, variances)
        frame$standard_error <- frame$standard_error * scale
        frame[c("conf_low", "conf_high")] <- lapply(
          coefficients[match(index, seq_len(spec$n)), c("conf_low", "conf_high")], exp)
        frame
      }
      frame <- variance_rows(spec$variance_index, parameters$variances, "factor_1")
      # With blocks, the block factor's variance follows, shared by the profiles.
      if (!is.null(spec$blocks)) {
        frame <- rbind(frame, variance_rows(rep(spec$block_variance_index, n_profiles),
                                            rep(parameters$block_variances, n_profiles),
                                            "block"))
      }
      frame
    },
    profile_probabilities = {
      cells <- inference$derived[inference$derived$kind == "proportion", , drop = FALSE]
      data.frame(profile = profiles, probability = cells$estimate, cells[measured],
                 expected_size = colSums(fit$posteriors[fit$informative, , drop = FALSE]),
                 row.names = NULL)
    },
    responses = derived("response", "probability"),
    ordinal = derived("ordinal", "probability"),
    count_means = {
      table <- derived("count_mean", "mean")
      table[setdiff(names(table), "category")]
    },
    assignments = {
      modal <- cbind(seq_len(fit$n_observations), fit$profiles)
      uncertainty <- rep(NA_real_, fit$n_observations)
      classified <- !is.na(fit$profiles)
      uncertainty[classified] <- 1 - fit$posteriors[modal[classified, , drop = FALSE]]
      scores <- if (multi) {
        matrix(fit$factor_scores$estimate, fit$n_observations, spec$n_factors)
      } else fit$factor_scores$estimate
      added <- stats::setNames(
        data.frame(fit$profiles, uncertainty, unname(fit$posteriors),
                   scores, row.names = NULL),
        c("profile", "uncertainty", paste0("posterior_profile_", profiles),
          if (multi) paste0("factor_score_", spec$factor_names) else "factor_score"))
      frame <- .latents_joinable_data(fit, names(added)) %||%
        data.frame(row = seq_len(fit$n_observations))
      .latents_unmark_data(cbind(frame, added))
    },
    posteriors = data.frame(
      row = rep(seq_len(fit$n_observations), times = n_profiles),
      profile = rep(profiles, each = fit$n_observations),
      posterior = as.vector(fit$posteriors),
      modal = rep(fit$profiles, times = n_profiles) ==
        rep(profiles, each = fit$n_observations)),
    factor_scores = if (multi) {
      data.frame(row = fit$factor_scores$row, profile = fit$profiles[fit$factor_scores$row],
                 fit$factor_scores[c("factor", "estimate", "standard_deviation")],
                 row.names = NULL)
    } else {
      data.frame(row = seq_len(fit$n_observations), profile = fit$profiles,
                 fit$factor_scores, row.names = NULL)
    },
    entropy = data.frame(n_classes = n_profiles, n_units = fit$n_informative,
                         entropy_sum = fit$entropy_sum,
                         relative_entropy = fit$relative_entropy),
    information_criteria = .fmc_criteria(fit),
    fit = {
      table <- data.frame(
        n_profiles = n_profiles, loadings = spec$loadings, intercepts = spec$intercepts,
        factor_variances = spec$factor_variances, log_likelihood = fit$log_likelihood,
        n_parameters = fit$n_parameters, aic = fit$aic, bic = fit$bic, sabic = fit$sabic,
        n_observations = fit$n_observations, converged = fit$converged,
        boundary = fit$boundary, n_best_replicated = fit$n_best_replicated,
        n_nodes = fit$n_nodes, quadrature_error = fit$quadrature_error,
        max_score = fit$max_score,
        # Absent from a fit made before the check existed.
        coincident_profiles = isTRUE(fit$coincident_profiles))
      # Several factors: `n_nodes` counts the Gauss-Hermite points per factor
      # or the Monte Carlo draws, and `quadrature_error` is then the Monte
      # Carlo standard error of the log likelihood.
      if (multi) {
        table$n_factors <- spec$n_factors
        table$integration <- fit$integration
      }
      table
    },
    starts = fit$starts,
    data = .latents_unmark_data(.latents_fit_data(fit)))
}

#' The information criteria of a categorical factor mixture fit
#'
#' The criteria of the other fits, in their wide layout: a single-level fit
#' has one sample size, the rows that observe an indicator, so each
#' `_groups` column equals its `_individuals` one.
#' @param fit A `latents_fmm_categorical` fit.
#' @return A one-row data frame.
#' @noRd
.fmc_criteria <- function(fit) {
  q <- fit$n_parameters
  n <- fit$n_informative
  deviance <- -2 * fit$log_likelihood
  entropy <- if (fit$n_profiles > 1L) fit$entropy_sum else 0
  scaled <- c(bic = q * log(n), sabic = q * log((n + 2) / 24), caic = q * (log(n) + 1),
              awe = 2 * q * (1.5 + log(n)) + 2 * entropy, icl = q * log(n) + 2 * entropy,
              clc = 2 * entropy)
  wide <- unlist(lapply(names(scaled), function(name) {
    stats::setNames(rep(deviance + scaled[[name]], 2L),
                    paste0(name, c("_groups", "_individual")))
  }))
  data.frame(log_likelihood = fit$log_likelihood, n_parameters = q,
             aic = deviance + 2 * q, kic = deviance + 3 * (q + 1), aic3 = deviance + 3 * q,
             as.list(wide[.multilpa_enumeration_criteria()[-(1:3)]]))
}

#' @noRd
#' @export
get_results.latents_fmm_categorical <- function(x, what = "coefficients", level = 0.95,
                                                vcov_type = c("observed", "robust"), ...) {
  .latents_require("`level` must be a single finite number in (0, 1)" =
    is.numeric(level) && length(level) == 1L && is.finite(level) && level > 0 && level < 1)
  what <- .multilpa_match_table(what, .fmc_tables(x))
  .multilpa_check_table_arguments(what, character(), list(...))
  vcov_type <- .latents_design_vcov(
    x, .latents_match_arg(vcov_type, c("observed", "robust"), "vcov_type"),
    missing(vcov_type))
  if (identical(what, "all")) {
    return(stats::setNames(lapply(.fmc_tables(x), function(name) {
      .fmc_table(x, name, level, vcov_type)
    }), .fmc_tables(x)))
  }
  .fmc_table(x, what, level, vcov_type)
}

#' @noRd
#' @param row.names The row names of the result, as in the generic.
#' @param optional Unused; part of the generic.
#' @export
as.data.frame.latents_fmm_categorical <- function(x, row.names = NULL, optional = FALSE,
                                                  what = "coefficients", ...) {
  if (identical(what, "all")) {
    stop(errorCondition(paste(
      "`as.data.frame()` returns one table; `get_results(x, \"all\")`",
      "returns them all."), class = "latents_bad_argument", call = NULL))
  }
  result <- .latents_unrounded(get_results.latents_fmm_categorical(x, what = what, ...))
  row.names(result) <- row.names
  result
}

#' A model's name in words
#' @param x A `latents_fmm_categorical` fit or its summary.
#' @return A single string.
#' @noRd
.fmc_model_name <- function(x) {
  if (!is.null(x$blocks)) {
    return(sprintf(paste(
      "Random-effect latent class model with blocks: %d profile%s, a subject",
      "factor and a block factor, %d blocks of %d binary indicators"),
      x$n_profiles, if (x$n_profiles == 1L) "" else "s", length(x$blocks),
      length(x$blocks[[1L]])))
  }
  kind <- if (identical(x$loadings_model, "rasch")) "Mixed Rasch model" else
    if (identical(x$intercepts, "equal")) "Factor mixture model (equal thresholds)" else
      "Mixture IRT model"
  sprintf("%s: %d profile%s, %s, %s indicators", kind, x$n_profiles,
          if (x$n_profiles == 1L) "" else "s",
          if (is.null(x$n_factors)) "one factor" else
            sprintf("%d factor%s (%s)", x$n_factors, if (x$n_factors == 1L) "" else "s",
                    if (is.null(x$factor_indicators)) "exploratory" else "confirmatory"),
          paste(unique(c(binary = "binary", ordinal = "ordinal", count = "count")[
            x$family]), collapse = ", "))
}

#' What a fit's `n_nodes` counts
#' @param x A `latents_fmm_categorical` fit or its summary.
#' @return A string.
#' @noRd
.fmc_rule_words <- function(x) {
  if (identical(x$integration, "montecarlo")) return("Monte Carlo draws")
  if (identical(x$integration, "gauss_hermite")) return("Gauss-Hermite points per factor")
  "quadrature nodes"
}

#' Say in a print which profiles have the same parameters
#' @param pairs Result of `.fmc_coincident()`, or `NULL`.
#' @return `NULL`, invisibly.
#' @noRd
.fmc_print_coincident <- function(pairs) {
  if (NROW(pairs) == 0L) return(invisible(NULL))
  cat(sprintf("Profiles %s have the same parameters; there are no standard errors.\n",
              paste(sprintf("%d and %d", pairs[, 1L], pairs[, 2L]), collapse = ", ")))
  invisible(NULL)
}

#' @noRd
#' @export
print.latents_fmm_categorical <- function(x, ...) {
  cat(.fmc_model_name(x), "\n", sep = "")
  cat(sprintf(paste0(
    "%d observations; log-likelihood %.3f, %d parameters, BIC %.3f\n",
    "loadings %s, thresholds %s, factor variances %s; converged: %s; %d %s\n"),
    x$n_observations, x$log_likelihood, x$n_parameters, x$bic, x$loadings_model,
    x$intercepts, x$factor_variances, if (x$converged) "yes" else "no", x$n_nodes,
    .fmc_rule_words(x)))
  .latents_bound_print(.fmc_bounds(x),
                       isTRUE(x$converged) && !isTRUE(x$singular_information))
  .fmc_print_coincident(x$coincident_pairs)
  .latents_print_design(x)
  .latents_print_rotation(x)
  cat("Profile proportions:",
      paste(sprintf("%.3f", x$profile_probabilities), collapse = " "), "\n")
  cat("Tables by name: get_results(x, \"loadings\"); also \"thresholds\",",
      "\"factor_covariances\", \"responses\".",
      "Every table: get_results(x, \"all\"); summary(x).\n")
  invisible(x)
}

#' @noRd
#' @export
summary.latents_fmm_categorical <- function(object, ...) {
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  .multilpa_reject_extra_arguments(
    extra[is.na(match(supplied, c("level", "vcov_type")))], "summary()",
    "A factor mixture fit's summary takes `level` and `vcov_type`.")
  result <- structure(list(
    n_profiles = object$n_profiles, family = object$family,
    loadings_model = object$loadings_model, intercepts = object$intercepts,
    factor_variances = object$factor_variances,
    n_observations = object$n_observations, n_parameters = object$n_parameters,
    log_likelihood = object$log_likelihood, aic = object$aic, bic = object$bic,
    sabic = object$sabic, converged = object$converged, boundary = object$boundary,
    coincident_pairs = object$coincident_pairs,
    n_nodes = object$n_nodes, n_best_replicated = object$n_best_replicated,
    n_factors = object$n_factors, factor_indicators = object$factor_indicators,
    integration = object$integration, rotation = object[["rotation"]],
    bounds = .fmc_bounds(object), singular_information = object$singular_information,
    conditional = isTRUE(object$converged) && !isTRUE(object$singular_information),
    tables = do.call(get_results.latents_fmm_categorical, c(list(object, "all"), extra))),
    class = "summary_latents_fmm_categorical")
  if (!is.null(object$blocks)) result$blocks <- object$blocks
  result
}

#' @noRd
#' @export
print.summary_latents_fmm_categorical <- function(x, digits = NULL, rows = 10L, ...) {
  .multilpa_check_print_arguments(digits, rows)
  cat(.fmc_model_name(x), "\n", sep = "")
  cat(sprintf("Observations: %d; parameters: %d; converged: %s; %s: %d\n",
              x$n_observations, x$n_parameters, x$converged, .fmc_rule_words(x), x$n_nodes))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f; BIC: %.3f; SABIC: %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$sabic))
  cat(sprintf("Starts reaching the best log likelihood: %d\n", x$n_best_replicated))
  if (!isTRUE(x$converged)) cat("WARNING: the fit did not converge.\n")
  .latents_bound_print(x$bounds, x$conditional)
  .fmc_print_coincident(x$coincident_pairs)
  if (isTRUE(x$singular_information)) {
    cat("WARNING: the observed information is not positive definite.\n")
  }
  .latents_print_rotation(x)
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
get_results.summary_latents_fmm_categorical <- function(x, what = NULL, ...) {
  what <- .multilpa_match_table(what, names(x$tables))
  .multilpa_check_table_arguments(what, character(), list(...))
  if (identical(what, "all")) return(x$tables)
  x$tables[[what]]
}

#' @noRd
#' @param row.names,optional Unused; part of the generic.
#' @export
as.data.frame.summary_latents_fmm_categorical <- function(x, row.names = NULL,
                                                          optional = FALSE, ...) {
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
coef.latents_fmm_categorical <- function(object, ...) object$coefficients

#' @noRd
#' @param type Covariance type, as `vcov_type`.
#' @export
vcov.latents_fmm_categorical <- function(object, type = c("observed", "robust"), ...,
                                         vcov_type = NULL) {
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `vcov_type =`.")
  chosen <- .fmm_vcov_type(type, vcov_type, missing(type))
  .fmc_vcov(object, .latents_design_vcov(
    object, .latents_match_arg(chosen$type, c("observed", "robust"), chosen$name),
    chosen$missing))
}

#' @noRd
#' @export
logLik.latents_fmm_categorical <- function(object, ...) {
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = object$n_informative, class = "logLik")
}

#' @noRd
#' @export
nobs.latents_fmm_categorical <- function(object, ...) object$n_informative

#' @noRd
#' @export
plot.latents_fmm_categorical <- function(x, main = NULL, subtitle = NULL, ...) {
  .latents_warn_unused_arguments(
    list(...), "plot()",
    "Style the returned plot with ggplot2, for example `+ ggplot2::theme()`.")
  .gg_require()
  frame <- .fmc_table(x, "loadings")
  frame$profile <- factor(frame$profile)
  frame$indicator <- factor(frame$indicator, levels = x$vars)
  # Several factors: a panel for each, with the indicators that load on it.
  panels <- if (is.null(x$n_factors)) NULL else {
    frame$factor <- factor(frame$factor, levels = x$factor_names)
    ggplot2::facet_wrap(ggplot2::vars(factor), scales = "free_x")
  }
  ggplot2::ggplot(frame, ggplot2::aes(x = indicator, y = loading, colour = profile,
                                      shape = profile, group = profile)) +
    panels +
    ggplot2::geom_hline(yintercept = 0, colour = "#999999") +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::scale_colour_manual(values = rep_len(.gg_class_palette, nlevels(frame$profile))) +
    # Nine shapes against eight colours: no two profiles share both until
    # the seventy-third.
    ggplot2::scale_shape_manual(values = rep_len(c(16L, 17L, 15L, 18L, 8L, 3L, 4L, 7L, 9L),
                                                 nlevels(frame$profile))) +
    .gg_theme() +
    ggplot2::labs(x = "Indicator", y = "Loading", colour = "Profile", shape = "Profile") +
    .gg_titles(main, subtitle, "Factor loadings by profile",
               "Categorical factor mixture model", NULL)
}
