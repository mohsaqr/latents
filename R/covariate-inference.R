#' Pack a covariate fit's free parameters into one vector
#'
#' Variances are carried on the log scale so the optimizer and the numerical
#' Hessian both work on an unbounded space; the delta method returns them.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @return A numeric vector: means, the spread (log variances, log-Cholesky
#'   coordinates, or a constrained structure's chart coordinates), categorical
#'   response logits, profile logits, group logits. A block is empty when the
#'   fit has no indicator of that kind.
#' @noRd
.multilpa_cov_encode <- function(object) {
  variances <- if (identical(object$variance_model, "equal")) {
    object$variances[1L, , drop = FALSE]
  } else object$variances
  ## The fit reports means in input units; the likelihood is evaluated on
  ## centred indicators, so the centre comes off here and goes back on in the
  ## reported estimates. A location shift leaves the standard errors alone.
  centred_means <- if (ncol(object$means) > 0L) {
    sweep(object$means, 2L, object$center, "-")
  } else object$means
  ## A structure that ties the profiles' covariances together is carried in
  ## the chart the covariate-free model is estimated in (structure-inference.R).
  spread <- if (.multilpa_uses_chart(object)) {
    unname(.multilpa_chart_encode(object)$values)
  } else if (.multilpa_cov_is_full(object)) {
    .multilpa_cov_cholesky_coordinates(object)
  } else as.vector(t(log(variances)))
  ## Response probabilities as multinomial logits against each indicator's last
  ## category: the coordinates the covariate-free model is estimated on.
  response <- unname(.multilpa_response_coordinates(object, "unconstrained"))
  extra <- unname(.latents_extra_coordinates(object, object$extra_data,
                                             object$n_profiles, "unconstrained"))
  c(as.vector(t(centred_means)), spread, response, extra,
    as.vector(object$profile_coefficients), as.vector(object$group_coefficients))
}

#' Does this covariate fit carry unrestricted residual covariances?
#' @param object A fitted `multilpa_covariates` model.
#' @return A single logical.
#' @noRd
.multilpa_cov_is_full <- function(object) {
  identical(object$covariance_model %||% "diagonal", "full")
}

#' The number of chart coordinates of a constrained-structure covariate fit
#' @param object A fitted `multilpa_covariates` model whose structure uses a
#'   chart.
#' @return A single integer: the structure's spread parameter count.
#' @noRd
.multilpa_cov_chart_width <- function(object) {
  .multilpa_structure_parameters(object$covariance_structure, object$n_profiles,
                                 length(.multilpa_continuous_names(object)))
}

#' Which rows of the spread block are estimated separately
#' @param object A fitted `multilpa_covariates` model.
#' @return Integer profile indices, or `1L` when the spread is shared.
#' @noRd
.multilpa_cov_spread_rows <- function(object) {
  if (identical(object$variance_model, "equal")) 1L else seq_len(object$n_profiles)
}

#' Residual covariances as log-Cholesky coordinates
#'
#' The same parameterization the covariate-free model uses: the lower triangle
#' of the Cholesky factor, with its diagonal logged so the parameter is
#' unconstrained and the covariance it implies is positive definite by
#' construction.
#'
#' @param object A fitted full-covariance `multilpa_covariates` model.
#' @return A numeric vector, one block per estimated profile.
#' @noRd
.multilpa_cov_cholesky_coordinates <- function(object) {
  dimension <- ncol(object$means)
  lower <- lower.tri(matrix(0, dimension, dimension), diag = TRUE)
  unlist(lapply(.multilpa_cov_spread_rows(object), function(profile) {
    factor <- t(chol(matrix(object$covariances[, , profile], dimension, dimension)))
    diag(factor) <- log(diag(factor))
    factor[lower]
  }), use.names = FALSE)
}

#' Rebuild a covariance array from log-Cholesky coordinates
#' @param values Numeric vector of coordinates, one block per estimated profile.
#' @param dimension Number of continuous indicators.
#' @param n_profiles Number of profiles the array must carry.
#' @param shared Whether one block is shared across profiles.
#' @return An indicators-by-indicators-by-profiles array.
#' @noRd
.multilpa_cov_cholesky_decode <- function(values, dimension, n_profiles, shared) {
  lower <- lower.tri(matrix(0, dimension, dimension), diag = TRUE)
  width <- sum(lower)
  blocks <- lapply(seq_len(if (shared) 1L else n_profiles), function(index) {
    factor <- matrix(0, dimension, dimension)
    factor[lower] <- values[(index - 1L) * width + seq_len(width)]
    diag(factor) <- exp(diag(factor))
    tcrossprod(factor)
  })
  if (shared) blocks <- rep(blocks, n_profiles)
  array(unlist(blocks, use.names = FALSE), c(dimension, dimension, n_profiles))
}

#' Unpack a parameter vector for a covariate fit
#' @param theta Numeric vector as built by `.multilpa_cov_encode()`.
#' @param object The fit supplying the shapes.
#' @return A list with `parameters` (means, variances), `beta` and `gamma`.
#' @noRd
.multilpa_cov_decode <- function(theta, object) {
  n_profiles <- object$n_profiles
  n_indicators <- length(.multilpa_continuous_names(object))
  n_variance_rows <- if (identical(object$variance_model, "equal")) 1L else n_profiles
  at <- 0L
  take <- function(n) {
    values <- theta[at + seq_len(n)]
    at <<- at + n
    values
  }
  means <- matrix(take(n_profiles * n_indicators), n_profiles, n_indicators,
                  byrow = TRUE)
  covariances <- NULL
  if (.multilpa_uses_chart(object)) {
    spread <- .multilpa_chart_decode(take(.multilpa_cov_chart_width(object)), object)
    variances <- spread$variances
    covariances <- spread$covariances
  } else if (.multilpa_cov_is_full(object)) {
    width <- n_indicators * (n_indicators + 1L) / 2L
    covariances <- .multilpa_cov_cholesky_decode(
      take(length(.multilpa_cov_spread_rows(object)) * width), n_indicators,
      n_profiles, n_variance_rows == 1L)
    variances <- t(matrix(vapply(seq_len(n_profiles), function(profile) {
      diag(matrix(covariances[, , profile], n_indicators, n_indicators))
    }, numeric(n_indicators)), n_indicators, n_profiles))
  } else {
    variances <- exp(matrix(take(n_variance_rows * n_indicators), n_variance_rows,
                            n_indicators, byrow = TRUE))
    if (n_variance_rows == 1L) {
      variances <- matrix(variances, n_profiles, n_indicators, byrow = TRUE)
    }
  }
  response_width <- .multilpa_response_width(object)
  response_probabilities <- if (response_width > 0L) {
    .multilpa_response_decode(take(response_width), object)
  } else NULL
  extra_width <- .latents_extra_width(object$extra_data, n_profiles)
  extra_blocks <- if (extra_width > 0L) {
    .latents_extra_decode(take(extra_width), object$extra_data, n_profiles)
  } else NULL
  beta <- matrix(take(length(object$profile_coefficients)),
                 nrow(object$profile_coefficients), ncol(object$profile_coefficients))
  gamma <- matrix(take(length(object$group_coefficients)),
                  nrow(object$group_coefficients), ncol(object$group_coefficients))
  parameters <- list(means = means, variances = variances)
  if (!is.null(covariances)) parameters$covariances <- covariances
  if (!is.null(response_probabilities)) {
    parameters$response_probabilities <- response_probabilities
  }
  if (!is.null(extra_blocks)) parameters[names(extra_blocks)] <- extra_blocks
  list(parameters = parameters, beta = beta, gamma = gamma)
}

#' Per-group score contributions for a covariate fit
#'
#' The observed-data score equals the expected complete-data score at the
#' maximum, so each block is a posterior-weighted residual: observed
#' responsibility minus model-implied probability for the two multinomial
#' logits, and the usual Gaussian residuals for the measurement model. Rows are
#' summed within group because groups are the independent units.
#'
#' @param theta Parameter vector.
#' @param x Centred continuous indicator matrix, possibly with no columns.
#' @param object The fit, supplying designs and shapes.
#' @param codes Integer code matrix of the categorical indicators, or `NULL`.
#' @return A matrix with one row per group and one column per parameter.
#' @noRd
.multilpa_cov_group_scores <- function(theta, x, object, codes = NULL) {
  pieces <- .multilpa_cov_decode(theta, object)
  expectation <- .multilpa_cov_expectation(
    x, object$group_index, pieces$parameters, object$profile_design,
    object$group_design, pieces$beta, pieces$gamma, codes,
    unname(object$sampling_weights), object$extra_data)
  n_groups <- nrow(object$group_design)
  n_profiles <- object$n_profiles
  n_group_classes <- object$n_group_classes
  posteriors <- expectation$subject_posteriors
  equal <- identical(object$variance_model, "equal")

  ## Measurement: means, then the spread on the scale it is estimated on.
  if (.multilpa_uses_chart(object)) {
    phi <- theta[length(pieces$parameters$means) + seq_len(.multilpa_cov_chart_width(object))]
    measurement <- .multilpa_chart_scores(pieces$parameters, expectation, x, object, phi,
                                          object$group_index)
    mean_block <- measurement$means
    variance_block <- measurement$covariances
  } else if (.multilpa_cov_is_full(object)) {
    measurement <- .multilpa_cov_full_scores(x, pieces$parameters, posteriors,
                                             object, expectation$gaussian_moments)
    mean_block <- measurement$means
    variance_block <- measurement$covariances
  } else {
  ## A diagonal density factorizes over indicators, so an unobserved value
  ## drops out of the likelihood and contributes nothing to its scores.
  observed <- !is.na(x)
  mean_block <- do.call(cbind, lapply(seq_len(n_profiles), function(k) {
    residual <- sweep(x, 2L, pieces$parameters$means[k, ], "-")
    residual[!observed] <- 0
    weighted <- residual * posteriors[, k]
    rowsum(sweep(weighted, 2L, pieces$parameters$variances[k, ], "/"),
           object$group_index, reorder = FALSE)
  }))
  variance_pieces <- lapply(seq_len(n_profiles), function(k) {
    residual <- sweep(x, 2L, pieces$parameters$means[k, ], "-")
    residual[!observed] <- 0
    standardized <- sweep(residual^2, 2L, pieces$parameters$variances[k, ], "/")
    rowsum(0.5 * (standardized - observed) * posteriors[, k], object$group_index,
           reorder = FALSE)
  })
  variance_block <- if (equal) Reduce(`+`, variance_pieces) else
    do.call(cbind, variance_pieces)
  }

  ## Profile logits: the design row depends on the group class, so the
  ## contribution is summed over classes weighted by the group's posterior.
  group_weight <- expectation$group_posteriors[object$group_index, , drop = FALSE]
  beta_block <- do.call(cbind, lapply(seq_len(ncol(pieces$beta)), function(k) {
    contribution <- Reduce(`+`, lapply(seq_len(n_group_classes), function(h) {
      residual <- expectation$joint[[h]][, k] -
        group_weight[, h] * expectation$profile_priors[[h]][, k]
      object$profile_design[[h]] * residual
    }))
    rowsum(contribution, object$group_index, reorder = FALSE)
  }))

  ## Group logits: one row per group already.
  gamma_block <- do.call(cbind, lapply(seq_len(ncol(pieces$gamma)), function(h) {
    object$group_design * (expectation$group_posteriors[, h] -
                             rowSums(expectation$group_posteriors) *
                               expectation$group_priors[, h])
  }))

  ## Categorical response logits: the posterior-weighted residual of the
  ## observed category, the same score the covariate-free model uses.
  response_block <- .multilpa_response_scores(
    codes, posteriors, pieces$parameters$response_probabilities,
    object$group_index, extra = object$extra_data,
    effects = pieces$parameters$categorical_effects)

  extra_block <- .latents_extra_scores(object$extra_data, posteriors,
                                       pieces$parameters, object$group_index,
                                       codes = codes)
  scores <- cbind(mean_block, variance_block, response_block, extra_block,
                  beta_block, gamma_block)
  stopifnot("scores must be one row per group" = nrow(scores) == n_groups,
            "scores must be one column per parameter" = ncol(scores) == length(theta))
  scores
}

#' Per-group measurement scores in log-Cholesky coordinates
#'
#' The same quantities the covariate-free model forms, but kept one row per
#' group rather than summed, because groups are the independent units the
#' sandwich resamples over. By the Fisher identity the observed-data score is
#' the complete-data score's conditional expectation, so a missing value enters
#' through its conditional mean given the row's observed values, and the
#' scatter gains that conditional covariance. With complete data the moments
#' are the data and the corrections vanish.
#'
#' @param x Centred continuous indicator matrix, `NA` where unobserved.
#' @param parameters Decoded means and covariances.
#' @param posteriors Observation-by-profile responsibilities.
#' @param object The fit, supplying the group index and shapes.
#' @param moments The E-step's conditional moments, one element per profile,
#'   from `.multilpa_gaussian_moments()`.
#' @return A list with `means` and `covariances`, each a groups-by-parameters
#'   matrix in encode order.
#' @noRd
.multilpa_cov_full_scores <- function(x, parameters, posteriors, object,
                                      moments) {
  dimension <- ncol(x)
  n_groups <- nrow(object$group_design)
  lower <- lower.tri(matrix(0, dimension, dimension), diag = TRUE)
  index <- object$group_index
  per_profile <- lapply(seq_len(object$n_profiles), function(k) {
    covariance <- matrix(parameters$covariances[, , k], dimension, dimension)
    precision <- chol2inv(chol(covariance))
    weights <- posteriors[, k]
    residual <- sweep(moments[[k]]$expected, 2L, parameters$means[k, ], "-")
    mean_score <- rowsum(residual * weights, index, reorder = FALSE) %*% precision
    # Every entry of the per-group scatter is a weighted sum of a product of
    # two residual columns, so all of them come from one rowsum.
    pairs <- residual[, rep(seq_len(dimension), each = dimension), drop = FALSE] *
      residual[, rep(seq_len(dimension), times = dimension), drop = FALSE]
    # Rows sharing a missingness pattern share one conditional covariance, so
    # each pattern adds it once per group, weighted by that group's rows.
    correction <- Reduce(`+`, lapply(moments[[k]]$adjustments, function(pattern) {
      group_weight <- rowsum(weights[pattern$rows], index[pattern$rows],
                             reorder = FALSE)
      per_group <- numeric(n_groups)
      per_group[as.integer(rownames(group_weight))] <- group_weight
      outer(per_group, as.vector(pattern$covariance))
    }))
    scatter <- rowsum(pairs * weights, index, reorder = FALSE) + correction
    totals <- as.vector(rowsum(weights, index, reorder = FALSE))
    list(means = mean_score, scatter = scatter, totals = totals,
         precision = precision, covariance = covariance)
  })
  spread_rows <- .multilpa_cov_spread_rows(object)
  covariance_block <- do.call(cbind, lapply(spread_rows, function(profile) {
    factor <- t(chol(matrix(parameters$covariances[, , profile], dimension, dimension)))
    contributors <- if (identical(object$variance_model, "equal"))
      seq_len(object$n_profiles) else profile
    rows <- lapply(seq_len(n_groups), function(g) {
      gradient <- Reduce(`+`, lapply(contributors, function(k) {
        piece <- per_profile[[k]]
        scatter <- matrix(piece$scatter[g, ], dimension, dimension)
        0.5 * (piece$precision %*% scatter %*% piece$precision -
                 piece$totals[g] * piece$precision)
      }))
      # Chain from the covariance to the factor, then to its logged diagonal.
      factor_score <- 2 * gradient %*% factor
      diag(factor_score) <- diag(factor_score) * diag(factor)
      factor_score[lower]
    })
    matrix(unlist(rows, use.names = FALSE), n_groups, sum(lower), byrow = TRUE)
  }))
  list(means = do.call(cbind, lapply(per_profile, `[[`, "means")),
       covariances = covariance_block)
}

#' @noRd
#' @export
parameter_inference.multilpa_covariates <-function(x, data = NULL, level = 0.95,
                                                    step = 1e-4,
                                                    vcov_type = c("observed", "robust", "opg"),
                                                    adjust = .multilpa_p_adjust_methods,
                                                    method = c("wald", "bootstrap"),
                                                    iter = 199L, n_starts = 10L,
                                                    max_iter = 1000L, tol = 1e-8,
                                                    seed = NULL,
                                                    boundary = c("error", "fix")) {
  if (!is.null(data)) .latents_check_data_frame(data, substitute(data))
  .latents_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1
  )
  ## Every covariance structure of a covariate fit has Wald coordinates (the
  ## ten constrained ones in their chart), so there is nothing to send to the
  ## bootstrap. The
  ## argument is accepted so that every method of the generic has the generic's
  ## formals, and refused rather than silently ignored.
  if (!identical(.latents_match_formal(method), "wald")) {
    stop(errorCondition(paste(
      "`method = \"bootstrap\"` is not implemented for a covariate fit. The",
      "Wald coordinates express every covariance structure it can have, so",
      "`method = \"wald\"` covers every model this verb can fit."),
      class = "latents_unsupported_inference", call = NULL))
  }
  # missing() is FALSE once vcov_type is reassigned, so it is read first. A
  # person-centred or person-scaled fit has sandwich errors only, as the
  # covariate-free fit has (review 2026-10-26 round 2, INF2-2).
  vcov_defaulted <- missing(vcov_type)
  vcov_type <- .latents_weighted_vcov(.latents_is_weighted(x), .latents_match_formal(vcov_type),
                                      vcov_defaulted)
  vcov_type <- .multilpa_transformed_vcov(x, vcov_type, vcov_defaulted)
  adjust <- .latents_match_formal(adjust)
  boundary <- .latents_match_formal(boundary)
  covariance <- .multilpa_cov_covariance(x, data, step, vcov_type, boundary)
  held <- if (identical(boundary, "fix")) .multilpa_response_bound(x)$natural else
    character()
  .multilpa_cov_inference_frame(x, .multilpa_cov_encode(x), covariance,
                                level, vcov_type, adjust, held,
                                constrained = .multilpa_cov_constrained_names(x, boundary))
}

#' A covariate fit's measurement block, viewed as a covariate-free fit
#'
#' The charts of fixed and equal parameters (R/constraints.R,
#' R/parameter-constraints.R) are written for a `multilpa` fit; a covariate
#' fit's means, variances and response probabilities are laid out as that
#' fit's, so the charts read them from this view. Its class proportions are
#' the average posteriors, which no chart of a covariate fit reads
#' (proportions are not constrained with covariates).
#' @param object A fitted `multilpa_covariates` model.
#' @return The object with class `multilpa` and mixing proportions.
#' @noRd
.multilpa_cov_measurement_view <- function(object) {
  view <- object
  class(view) <- "multilpa"
  view$profile_probabilities <- matrix(colMeans(object$subject_posteriors), 1L)
  view$group_probabilities <- 1
  view
}

#' The chart of a covariate fit's fixed and equal parameters
#' @param object A fitted `multilpa_covariates` model.
#' @param boundary `"error"` or `"fix"`, as for [parameter_inference()].
#' @return A chart as `.latents_fit_chart()`, or `NULL` without constraints.
#' @noRd
.multilpa_cov_chart <- function(object, boundary = "error") {
  if (!.latents_has_constraints(object)) return(NULL)
  view <- .multilpa_cov_measurement_view(object)
  .latents_fit_chart(view, if (identical(boundary, "fix"))
    .multilpa_probability_floor(view) else NULL, centers = object$center)
}

#' Natural names of the parameters a covariate fit's constraints fix
#' @param object A fitted `multilpa_covariates` model.
#' @param boundary As for `.multilpa_cov_chart()`.
#' @return A character vector (empty without constraints).
#' @noRd
.multilpa_cov_constrained_names <- function(object, boundary = "error") {
  chart <- .multilpa_cov_chart(object, boundary)
  if (is.null(chart)) return(character())
  names(.multilpa_coefficients(.multilpa_cov_measurement_view(object),
                               "natural"))[chart$natural[!chart$estimated]]
}

#' Covariance of a covariate fit's free parameters
#' @param object A fitted `multilpa_covariates` model.
#' @param data Optional. The data frame the model was fitted to; when omitted
#'   it is rebuilt from the indicators, group index and designs the fit stores.
#'   Supplying it is the stronger check that the caller still holds that frame.
#' @param step Finite-difference step for the observed information.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @param boundary `"error"` or `"fix"`, as for [parameter_inference()].
#' @return A square matrix, ordered as `.multilpa_cov_encode()`.
#' @noRd
.multilpa_cov_covariance <- function(object, data = NULL, step, vcov_type,
                                     boundary = "error") {
  stopifnot(
    "`object` must be a fitted `multilpa_covariates` model" =
      inherits(object, "multilpa_covariates"))
  # A verb must not demand what the object already owns. The fit stores the
  # indicator matrix, the group index and both designs, which is everything the
  # observed information is rebuilt from; passing `data` remains the stronger
  # check that the caller still holds the frame that produced the estimates.
  data <- if (is.null(data)) .multilpa_cov_stored_data(object) else
    .multilpa_resolve_data(object, data)
  .latents_require(
    "`data` must be a data frame" = is.data.frame(data),
    "`step` must be a single positive number" =
      is.numeric(step) && length(step) == 1L && is.finite(step) && step > 0
  )
  if (is.null(object$profile_design) || is.null(object$group_design)) {
    stop(errorCondition(
      "This fit predates covariate inference; refit with the current version.",
      class = "latents_unsupported_inference", call = NULL))
  }
  .multilpa_check_regularity(object, vcov_type, boundary)
  if (.multilpa_cov_extreme(object$profile_coefficients, object$group_coefficients,
                            object$profile_design, object$group_design,
                            profile_weights = object$sampling_weights[object$group_index],
                            group_weights = object$sampling_weights)) {
    stop(errorCondition(paste(
      "Wald inference is unavailable: a membership logit coefficient is heading",
      "to infinity (separation or an empty class), so its standard error and",
      "test are meaningless. Rescale or drop the separating covariate, or",
      "merge the sparse class."),
      class = "latents_boundary_fit", call = NULL))
  }
  if (isTRUE(object$single_level) && !object$id %in% names(data) &&
      nrow(data) == object$n_observations) {
    data[[object$id]] <- object$group_values[object$group_index]
  }
  categorical <- object$categorical %||% character()
  continuous <- .multilpa_continuous_names(object)
  columns <- unique(c(object$vars, object$id,
                      object$profile_covariates, object$group_covariates))
  ## Categorical indicators may arrive as factors or characters; only the
  ## continuous indicators and the covariates must be numbers. A fit made under
  ## `missing = "fiml"` integrated its missing indicators out, so the same
  ## values may be missing here; covariates never may.
  fiml <- identical(object$missing, "fiml")
  ordinal <- object$ordinal %||% character()
  numeric_columns <- setdiff(columns, c(object$id, categorical, ordinal))
  may_be_missing <- if (fiml) c(continuous, categorical, object$count) else character()
  if (!all(columns %in% names(data)) || anyDuplicated(names(data)) ||
      nrow(data) != object$n_observations ||
      !all(vapply(numeric_columns, function(name) {
        column <- data[[name]]
        present <- if (name %in% may_be_missing) column[!is.na(column)] else column
        is.numeric(column) && is.null(dim(column)) && all(is.finite(present))
      }, logical(1))) ||
      (!fiml && anyNA(data[
        (object$sampling_weights %||% rep(1, object$n_groups))[object$group_index] > 0,
        categorical, drop = FALSE])) ||
      !identical(match(data[[object$id]], object$group_values), object$group_index)) {
    stop(errorCondition(
      "`data` must contain the original finite indicators, covariates and group identifiers in fitting order.",
      class = "latents_bad_inference_data", call = NULL))
  }
  first_rows <- match(seq_len(object$n_groups), object$group_index)
  designs <- .multilpa_cov_designs(data, object$vars,
    object$profile_covariates, object$group_covariates, first_rows,
    object$n_group_classes, categorical = categorical,
    missing = object$missing %||% "error",
    profile_slopes = object$profile_slopes %||% "shared",
    ordinal = object$ordinal %||% character(), count = object$count %||% character(),
    centering = object$centering %||% "none", group_index = object$group_index,
    scaling = object$scaling %||% "none",
    # The fit's own weights, so a zero-weight group is judged as the fit
    # judged it (ZW-3).
    row_weights = unname(object$sampling_weights)[object$group_index])
  codes <- designs$codes
  # A carrier that holds only direct effects has no ordinal levels, as the
  # designs rebuilt from data without ordinal indicators have none.
  if (!identical(designs$extra$ordinal_levels %||% list(),
                 object$extra_data$ordinal_levels %||% list()) ||
      !identical(unname(designs$extra$ordinal), unname(object$extra_data$ordinal)) ||
      !identical(unname(designs$extra$count), unname(object$extra_data$count))) {
    stop(errorCondition("`data` must reproduce the original ordinal and count indicators.",
                        class = "latents_bad_inference_data", call = NULL))
  }
  same <- function(left, right) identical(unname(left), unname(right))
  model_indicators <- .multilpa_center_like(object, as.matrix(data[continuous]))
  if ((!is.null(object$indicator_data) &&
       !isTRUE(all.equal(unname(model_indicators), unname(object$indicator_data),
                         tolerance = 1e-12))) ||
      (length(categorical) > 0L && !same(codes, object$categorical_data)) ||
      !all(vapply(seq_along(designs$profile_design), function(index) {
        same(designs$profile_design[[index]], object$profile_design[[index]])
      }, logical(1))) || !same(designs$w, object$group_design) ||
      any(vapply(object$group_covariates, function(name) {
        any(data[[name]] != data[[name]][first_rows][object$group_index])
      }, logical(1)))) {
    stop(errorCondition("`data` must reproduce the original indicators and covariates.",
                        class = "latents_bad_inference_data", call = NULL))
  }
  # The covariates of direct effects on categorical indicators, which the fit
  # carries, must be the ones in `data`.
  # So must those of the effects on ordinal and count indicators.
  invisible(lapply(list(object$extra_data$item_direct$covariates,
                        object$extra_data$location_direct$covariates), function(item_covariates) {
    if (!is.null(item_covariates) &&
        !(all(colnames(item_covariates) %in% names(data)) &&
            all(vapply(colnames(item_covariates), function(name) {
              .multilpa_alignment_values(data[[name]], item_covariates[, name])
            }, logical(1))))) {
      stop(errorCondition("`data` must reproduce the original indicators and covariates.",
                          class = "latents_bad_inference_data", call = NULL))
    }
  }))
  x <- model_indicators
  if (ncol(x) > 0L) x <- sweep(x, 2L, object$center, "-")
  theta <- .multilpa_cov_encode(object)
  objective <- function(parameters) {
    pieces <- .multilpa_cov_decode(parameters, object)
    -.multilpa_cov_expectation(x, object$group_index, pieces$parameters,
                               object$profile_design, object$group_design,
                               pieces$beta, pieces$gamma, codes,
                               unname(object$sampling_weights),
                               object$extra_data)$log_likelihood
  }
  reproduced <- -objective(theta)
  if (abs(reproduced - object$log_likelihood) >
      1e-6 * (1 + abs(object$log_likelihood))) {
    stop(errorCondition(
      "`data` do not reproduce the fitted log likelihood; supply the fitting data.",
      class = "latents_bad_inference_data", call = NULL))
  }
  gradient <- function(parameters) {
    -colSums(.multilpa_cov_group_scores(parameters, x, object, codes))
  }
  ## Every block of the parameter vector is put on its own unit before the
  ## finite-difference Hessian sees it, or the information matrix's condition
  ## number tracks the units the indicators and covariates happened to arrive
  ## in and is then declared singular for no other reason.
  scale <- c(as.vector(t(sqrt(object$variances))),
             rep(1, length(theta) - length(object$means)))
  ## The off-diagonal Cholesky coordinates carry indicator units; the logged
  ## diagonal does not. This is the same scaling the covariate-free path in
  ## `parameter_inference()` applies, shared through one helper.
  dimension <- length(.multilpa_continuous_names(object))
  if (.multilpa_uses_chart(object)) {
    chart_scale <- .multilpa_chart_encode(object)$scale
    scale[length(object$means) + seq_along(chart_scale)] <- chart_scale
  } else if (.multilpa_cov_is_full(object) && dimension > 0L) {
    covariance_scale <- .multilpa_covariance_coordinate_scale(
      object$variances, dimension, .multilpa_cov_spread_rows(object))
    scale[length(object$means) + seq_along(covariance_scale)] <- covariance_scale
  }
  ## The membership coefficients are differenced in the coordinates in which
  ## their design is orthonormal (`.multilpa_design_basis()`), the same ones
  ## the fit was searched in: per-column scaling alone leaves a covariate held
  ## far from zero relative to its spread nearly collinear with the intercept,
  ## and the information is then declared singular for no other reason. So the
  ## displacement is mapped to the parameters by `transform`, diagonal (the
  ## scale above) except for those two blocks, `theta + transform %*% d`.
  membership <- length(theta) - length(object$profile_coefficients) -
    length(object$group_coefficients)
  ## A direct effect on a categorical indicator, in logits per covariate unit,
  ## is stepped on the reciprocal of its covariate's spread.
  item_direct <- object$extra_data$item_direct
  if (!is.null(item_direct)) {
    last <- membership - NROW(object$extra_data$direct$effects)
    scale[last - nrow(item_direct$effects) + seq_len(nrow(item_direct$effects))] <-
      1 / item_direct$scales
  }
  ## One on an ordinal or count indicator sits before those, in logits or log
  ## means per covariate unit.
  location_direct <- object$extra_data$location_direct
  if (!is.null(location_direct)) {
    last <- membership - NROW(object$extra_data$direct$effects) -
      NROW(item_direct$effects)
    scale[last - nrow(location_direct$effects) +
            seq_len(nrow(location_direct$effects))] <- 1 / location_direct$scales
  }
  transform <- diag(scale, length(theta))
  coefficient_block <- function(design, n_columns) {
    basis <- .multilpa_design_basis(design) %||%
      diag(.multilpa_design_scale(design), ncol(design))
    kronecker(diag(n_columns), backsolve(basis, diag(ncol(design))))
  }
  profile_at <- membership + seq_along(object$profile_coefficients)
  group_at <- membership + length(object$profile_coefficients) +
    seq_along(object$group_coefficients)
  profile_design <- do.call(rbind, object$profile_design)
  group_design <- object$group_design
  if (!is.null(object$sampling_weights)) {
    active <- object$sampling_weights > 0
    profile_design <- profile_design[
      rep(active[object$group_index], length(object$profile_design)), , drop = FALSE]
    group_design <- group_design[active, , drop = FALSE]
  }
  transform[profile_at, profile_at] <- coefficient_block(
    profile_design, ncol(object$profile_coefficients))
  transform[group_at, group_at] <- coefficient_block(
    group_design, ncol(object$group_coefficients))
  ## Coordinates held at their bound (`boundary = "fix"`) are constants of the
  ## conditional likelihood: the information is taken over the rest, and the
  ## held rows and columns of the covariance stay zero. They are response
  ## logits, outside the membership blocks, so `transform` keeps them apart.
  estimation_names <- .multilpa_parameter_names(.multilpa_cov_estimation_labels(object))
  held <- if (identical(boundary, "fix")) {
    estimation_names %in% .multilpa_response_bound(object)$unconstrained
  } else rep(FALSE, length(theta))
  # Measurement blocks held by `fixed` are constants too: the standard errors
  # are conditional on that measurement model, as for a staged multilpa() fit.
  held <- held | .multilpa_cov_estimation_labels(object)$parameter %in%
    .multilpa_cov_held_parameters(object$fixed)
  ## Fixed and equal measurement parameters (R/constraints.R,
  ## R/parameter-constraints.R) are differenced in their chart, as in the
  ## covariate-free fit: its coordinates replace the means, log variances and
  ## response logits they restrict, which are otherwise held.
  chart <- .multilpa_cov_chart(object, boundary)
  if (!is.null(chart)) held[chart$logit] <- TRUE
  free <- which(!held)
  free_moves <- transform[, free, drop = FALSE]
  width <- chart$width %||% 0L
  in_chart <- length(free) + seq_len(width)
  locate <- function(displacement) {
    located <- theta + as.vector(free_moves %*% displacement[seq_along(free)])
    if (width > 0L) located[chart$logit] <- chart$logits(displacement[in_chart] * chart$scale)
    located
  }
  carry <- function(full_gradient, displacement) {
    c(as.vector(crossprod(free_moves, full_gradient)),
      if (width > 0L) chart$scale * as.vector(crossprod(
        chart$jacobian(displacement[in_chart] * chart$scale), full_gradient[chart$logit])))
  }
  ## The parameters' derivative in the displacement at the estimate: the
  ## linear map every covariance below is carried through.
  moves <- free_moves
  if (width > 0L) {
    chart_moves <- matrix(0, length(theta), width)
    chart_moves[chart$logit, ] <- sweep(chart$jacobian(numeric(width)), 2L, chart$scale, "*")
    moves <- cbind(moves, chart_moves)
  }
  at_estimate <- numeric(ncol(moves))
  information <- .multilpa_observed_hessian(
    function(displacement) objective(locate(displacement)),
    function(displacement) carry(gradient(locate(displacement)), displacement),
    c(diag(transform)[free], chart$scale), step,
    cache_key = list(path = "covariates", fit = object, indicators = x,
                     designs = designs, codes = codes, moves = moves))
  free_covariance <- information$inverse
  score_displacement <- max(abs(carry(gradient(theta), at_estimate)) *
                              sqrt(pmax(diag(free_covariance), 0)))
  if (is.finite(score_displacement) && score_displacement > 0.01) {
    warning(warningCondition(sprintf(paste(
      "The fitted likelihood still carries a score worth %.1f%% of a",
      "standard error; refit with a tighter `tol` before using Wald inference."),
      100 * score_displacement), class = "latents_unconverged", call = NULL))
  }
  if (vcov_type %in% c("robust", "opg")) {
    scores <- .multilpa_cov_group_scores(theta, x, object, codes) %*% moves
    # Only OPG inverts the outer product of the scores; the sandwich never
    # does, and a deficient rank there is an exact constraint of the estimates
    # (person centring), whose zero variance is right (INF2-2).
    if (identical(vcov_type, "opg")) {
      .inference_require_rank(scores[
        .multilpa_inference_groups(object, observed_only = TRUE), , drop = FALSE],
        "The contributing group scores are rank deficient; OPG inference is unavailable.")
    }
    cross <- .multilpa_cross_product(scores)
    free_covariance <- if (identical(vcov_type, "opg")) {
      .multilpa_opg_inverse(cross)
    } else .inference_sandwich(free_covariance, cross,
                                sum(.multilpa_inference_groups(object)))
  }
  covariance <- moves %*% free_covariance %*% t(moves)
  ## A grand mean or standard deviation the indicators were transformed with
  ## is estimated from the same data; its variability is added through the
  ## stacked estimating equations, as for the covariate-free fit (review
  ## 2026-10-26 round 2, INF2-1). The transform's sensitivity uses the inverse
  ## derivative of the score, irrespective of the covariance estimator.
  if (ncol(x) > 0L) {
    bread <- information$inverse
    on_model_scale <- function(transformed) sweep(transformed, 2L, object$center, "-")
    covariance <- .multilpa_transform_covariance(
      object, covariance, moves %*% bread %*% t(moves), seq_along(theta), codes,
      robust = identical(vcov_type, "robust"),
      score_of = function(transformed) {
        colSums(.multilpa_cov_group_scores(theta, on_model_scale(transformed), object, codes))
      },
      group_scores_of = function(transformed) {
        .multilpa_cov_group_scores(theta, on_model_scale(transformed), object, codes)
      })
  }
  ## The covariance is of the estimated coordinates, so it is named for them;
  ## vcov() maps it to natural units and renames it there.
  estimation_names <- .multilpa_parameter_names(.multilpa_cov_estimation_labels(object))
  dimnames(covariance) <- list(estimation_names, estimation_names)
  covariance
}

#' Names for the free parameters of a covariate fit
#' @param object A fitted `multilpa_covariates` model.
#' @return A character vector, ordered as `.multilpa_cov_encode()`.
#' @noRd
.multilpa_cov_parameter_names <- function(object) {
  ## One spelling for every class in the package: the same four tidy columns,
  ## in the same order, serialised by the same helper. The kind belongs in the
  ## name because a mean and a variance share a level, an outcome and a term,
  ## so leaving it out makes them indistinguishable and gives vcov() duplicate
  ## dimnames.
  .multilpa_parameter_names(.multilpa_cov_labels(object))
}

#' @rdname latents-model-methods
#' @export
vcov.multilpa_covariates <- function(object, data = NULL, step = 1e-4,
                                     vcov_type = c("observed", "robust", "opg"),
                                     scale = c("natural", "unconstrained"),
                                     boundary = c("error", "fix"), ...) {
  # A covariance asked for under another name fell into `...` and the
  # observed-information covariance came back without a word (review
  # 2026-10-27, INF-3), as it once did for the transition fits. A bootstrap
  # is refused as parameter_inference() refuses it for this family.
  extra <- list(...)
  supplied <- names(extra) %||% rep("", length(extra))
  if ("method" %in% supplied && !identical(extra$method, "wald")) {
    stop(errorCondition(paste(
      "`method = \"bootstrap\"` is not implemented for a covariate fit, whose",
      "covariance is the Wald covariance; choose it with `vcov_type =`."),
      class = "latents_unsupported_inference", call = NULL))
  }
  .latents_warn_unused_arguments(extra[supplied != "method"], "vcov()",
                                 "Choose the covariance with `vcov_type =`.")
  scale <- .latents_match_formal(scale)
  vcov_defaulted <- missing(vcov_type)
  type <- .latents_weighted_vcov(.latents_is_weighted(object), .latents_match_formal(vcov_type),
                                 vcov_defaulted)
  covariance <- .multilpa_cov_covariance(
    object, data, step, .multilpa_transformed_vcov(object, type, vcov_defaulted),
    .latents_match_formal(boundary))
  if (identical(scale, "unconstrained")) {
    ## The kind in the name has to name the scale, or a log variance is served
    ## under a name that says `variance`.
    labels <- .multilpa_cov_estimation_labels(object)
    names <- .multilpa_parameter_names(labels)
    dimnames(covariance) <- list(names, names)
    return(.multilpa_cov_drop_held(covariance, object, labels))
  }
  theta <- .multilpa_cov_encode(object)
  jacobian <- .multilpa_cov_natural_jacobian(object, theta,
                                             .multilpa_cov_labels(object))
  natural <- .inference_delta_covariance(jacobian, covariance)
  natural_names <- .multilpa_cov_parameter_names(object)
  dimnames(natural) <- list(natural_names, natural_names)
  .multilpa_cov_drop_held(natural, object, .multilpa_cov_labels(object))
}

#' Remove the coefficients `fixed` held from a covariate fit's covariance
#'
#' A held block was not estimated: its rows and columns are structural zeros,
#' and [parameter_inference()] gives it no row. The covariance keeps only the
#' estimated coefficients, as the covariate-free [vcov.multilpa()] does, so its
#' rows are the rows of the inference table and of the default `confint()`.
#' @param covariance A square covariance named by `labels`.
#' @param object A fitted `multilpa_covariates` model.
#' @param labels The tidy labels of the covariance rows, on its scale.
#' @return `covariance` without the held rows and columns.
#' @noRd
.multilpa_cov_drop_held <- function(covariance, object, labels) {
  stopifnot("`labels` must have one row per covariance row" =
              nrow(labels) == nrow(covariance))
  estimated <- !labels$parameter %in% .multilpa_cov_held_parameters(object$fixed)
  covariance[estimated, estimated, drop = FALSE]
}

#' Tidy labels of a covariate fit on the scale it is estimated on
#'
#' The same rows as `.multilpa_cov_labels()`, with the spread block renamed to
#' the coordinate it really is: a log variance, or a Cholesky entry whose
#' diagonal is logged. This is the vocabulary [coef.multilpa()] already uses for
#' the covariate-free model, so both classes spell an estimation-scale
#' coordinate the same way.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @return A data frame with `level`, `outcome`, `term` and `parameter`.
#' @noRd
.multilpa_cov_estimation_labels <- function(object) {
  labels <- .multilpa_cov_labels(object, response = "free")
  continuous <- .multilpa_continuous_names(object)
  on_diagonal <- labels$term %in% .latents_term(continuous, continuous)
  labels$parameter <- ifelse(
    labels$parameter == "variance", "log_variance",
    ifelse(labels$parameter == "covariance",
           ifelse(on_diagonal, "log_cholesky", "cholesky"), labels$parameter))
  if (!.multilpa_uses_chart(object)) return(labels)
  ## A constrained structure's spread is its chart coordinates, named as the
  ## covariate-free model names them (log volumes, log shapes, rotations).
  spread <- labels$parameter %in% c("log_variance", "log_cholesky", "cholesky")
  chart <- .multilpa_tidy_labels(names(.multilpa_chart_encode(object)$values), object)
  rbind(labels[seq_len(min(which(spread)) - 1L), , drop = FALSE], chart,
        labels[-seq_len(max(which(spread))), , drop = FALSE])
}

#' Assemble the tidy inference table
#' @param object The fit; `theta` the estimates; `covariance` their covariance.
#' @param level Confidence level. `vcov_type` is recorded as an attribute.
#' @return One row per free parameter, at every level.
#' @noRd
.multilpa_cov_inference_frame <- function(object, theta, covariance, level,
                                          vcov_type, adjust,
                                          held = character(),
                                          constrained = character()) {
  labels <- .multilpa_cov_labels(object)

  ## Variances and covariances are estimated as logs and log-Cholesky
  ## coordinates; one Jacobian returns every block, and the covariance it
  ## implies, to the natural units a reader can compare with the data.
  estimate <- .multilpa_cov_natural_estimate(object, theta, labels)
  jacobian <- .multilpa_cov_natural_jacobian(object, theta, labels)
  errors <- .inference_delta_se(jacobian, covariance, "quadratic")
  is_variance <- labels$parameter == "variance"
  is_covariance <- labels$parameter == "covariance"
  ## A response probability or a Poisson mean against zero is no hypothesis
  ## anyone asked; the covariate-free model reports each with an interval and
  ## no test, and so does this one.
  is_response <- labels$parameter %in% c("response", "count_mean", "count_dispersion")

  quantile <- .inference_critical(level, "one_minus")
  statistic <- rep(NA_real_, length(estimate))
  testable <- is.finite(errors) & errors > 0
  statistic[testable] <- estimate[testable] / errors[testable]
  result <- data.frame(
    labels, estimate = estimate, standard_error = errors,
    statistic = statistic,
    p_value = 2 * stats::pnorm(-abs(statistic)),
    conf_low = estimate - quantile * errors,
    conf_high = estimate + quantile * errors,
    row.names = NULL, stringsAsFactors = FALSE
  )
  continuous <- .multilpa_continuous_names(object)
  bounds <- .multilpa_wald_bounds(
    result$estimate, result$standard_error,
    .multilpa_interval_kind(result$parameter, result$term, continuous), quantile)
  result$conf_low <- bounds$low
  result$conf_high <- bounds$high
  ## A Wald test of a variance against zero is meaningless; the interval is not.
  ## The same applies to a covariance on the diagonal, which is a variance; an
  ## off-diagonal covariance is a real hypothesis and keeps its test.
  on_diagonal <- is_covariance & labels$term %in% .latents_term(continuous, continuous)
  result$statistic[is_variance | on_diagonal | is_response] <- NA_real_
  result$p_value[is_variance | on_diagonal | is_response] <- NA_real_
  ## A probability held at its bound was not estimated in this inference, so
  ## it has no standard error to report rather than a spurious zero.
  ## So has a parameter `constraints` fixes or determines.
  at_bound <- .multilpa_cov_parameter_names(object) %in% c(held, constrained)
  result[at_bound, c("standard_error", "conf_low", "conf_high", "statistic", "p_value")] <-
    NA_real_
  # A block held by `fixed` was not estimated, so it has no row, as in a
  # staged multilpa() fit.
  result <- result[!result$parameter %in% .multilpa_cov_held_parameters(object$fixed), ,
                   drop = FALSE]
  rownames(result) <- NULL
  result <- .multilpa_adjust_p(result, adjust)
  # The covariance of the reported estimates, one row and column per row of
  # the table, as the covariate-free table carries it (wald_test() reads it).
  natural <- .inference_delta_covariance(jacobian, covariance)
  natural_names <- .multilpa_cov_parameter_names(object)
  dimnames(natural) <- list(natural_names, natural_names)
  attr(result, "covariance") <- .multilpa_cov_drop_held(natural, object, labels)
  attr(result, "vcov_type") <- vcov_type
  attr(result, "level") <- level
  attr(result, "fixed_at_bound") <- held
  attr(result, "fixed_by_constraints") <- constrained
  result
}

#' The parameter labels of the measurement blocks a covariate fit holds
#' @param fixed The fit's `fixed` blocks.
#' @return The `parameter` values of those blocks, on the natural and the
#'   estimation scale.
#' @noRd
.multilpa_cov_held_parameters <- function(fixed) {
  fixed <- fixed %||% character()
  c(if ("means" %in% fixed) "mean",
    if ("variances" %in% fixed) {
      c("variance", "covariance", "log_variance", "log_cholesky", "cholesky",
        "log_volume", "log_shape", "rotation", "shape_cholesky", "log_shape_cholesky")
    },
    if ("response_probabilities" %in% fixed) c("response", "response_logit"))
}

#' Natural-unit estimates of a covariate fit's free parameters
#'
#' Means come back to input units, variances out of logs and covariances out of
#' log-Cholesky coordinates; the membership coefficients are already the logits
#' they are reported as.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @param theta The estimation-scale parameter vector.
#' @param labels The tidy labels of `theta`, in the same order.
#' @return A numeric vector the same length as `theta`.
#' @noRd
.multilpa_cov_front_estimate <- function(object, theta, labels) {
  estimate <- theta
  is_mean <- labels$parameter == "mean"
  is_variance <- labels$parameter == "variance"
  is_covariance <- labels$parameter == "covariance"
  estimate[is_mean] <- estimate[is_mean] +
    rep(object$center, times = object$n_profiles)
  estimate[is_variance] <- exp(theta[is_variance])
  if (any(is_covariance)) {
    dimension <- length(.multilpa_continuous_names(object))
    width <- dimension * (dimension + 1L) / 2L
    starts <- which(is_covariance)[seq(1L, sum(is_covariance), by = width)]
    estimate[is_covariance] <- unlist(lapply(starts, function(first) {
      .multilpa_cov_cholesky_natural(theta[first + seq_len(width) - 1L], dimension)
    }), use.names = FALSE)
  }
  estimate
}

#' Delta-method Jacobian from estimation to natural coordinates
#'
#' A mean is a location shift and a membership coefficient is reported as
#' estimated, so both differentiate to one. A variance is `exp()` of its
#' coordinate. A covariance block needs a whole matrix rather than a scalar
#' derivative, because every entry depends on several log-Cholesky coordinates.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @param theta The estimation-scale parameter vector.
#' @param labels The tidy labels of `theta`, in the same order.
#' @return A square matrix, rows natural coordinates and columns estimation
#'   coordinates, in the order `.multilpa_cov_encode()` packs them.
#' @noRd
.multilpa_cov_front_jacobian <- function(object, theta, labels) {
  jacobian <- diag(1, length(theta))
  is_variance <- labels$parameter == "variance"
  is_covariance <- labels$parameter == "covariance"
  diag(jacobian)[is_variance] <- exp(theta[is_variance])
  if (any(is_covariance)) {
    dimension <- length(.multilpa_continuous_names(object))
    width <- dimension * (dimension + 1L) / 2L
    starts <- which(is_covariance)[seq(1L, sum(is_covariance), by = width)]
    invisible(lapply(starts, function(first) {
      at <- first + seq_len(width) - 1L
      jacobian[at, at] <<- .multilpa_cov_cholesky_jacobian(theta[at], dimension)
    }))
  }
  jacobian
}

#' Natural means and spread of a constrained-structure covariate fit
#'
#' The chart has one coordinate per parameter the structure has, the natural
#' spread one entry per variance (or covariance) of every profile, so the map
#' between them is not square. The means are a location shift.
#'
#' @param object A fitted `multilpa_covariates` model whose structure uses a
#'   chart.
#' @param front The means and chart coordinates, as `.multilpa_cov_encode()`
#'   packs them.
#' @return A list: `estimate` (the means in input units, then the natural
#'   spread in `.multilpa_cov_labels()` order) and `jacobian` (natural entries
#'   by `front` coordinates).
#' @noRd
.multilpa_cov_chart_front <- function(object, front) {
  n_means <- length(object$means)
  d <- ncol(object$means)
  spread <- .multilpa_chart_decode(front[-seq_len(n_means)], object)
  rows <- if (.multilpa_spread_shared(object)) 1L else seq_len(object$n_profiles)
  natural <- if (.multilpa_is_ellipsoidal(object$covariance_structure)) {
    lower <- lower.tri(diag(d), diag = TRUE)
    unlist(lapply(rows, function(profile) {
      matrix(spread$covariances[, , profile], d, d)[lower]
    }), use.names = FALSE)
  } else as.vector(t(spread$variances[rows, , drop = FALSE]))
  spread_jacobian <- .multilpa_chart_natural_jacobian(object)
  jacobian <- matrix(0, n_means + nrow(spread_jacobian), length(front))
  jacobian[cbind(seq_len(n_means), seq_len(n_means))] <- 1
  jacobian[n_means + seq_len(nrow(spread_jacobian)), -seq_len(n_means)] <- spread_jacobian
  list(estimate = c(front[seq_len(n_means)] + rep(object$center, times = object$n_profiles),
                    natural),
       jacobian = jacobian)
}

#' Where the categorical response block sits in the parameter vector
#'
#' The encoding packs means, spread, response logits, profile logits and group
#' logits, so the response block is located by counting back from the end.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @param n_theta Length of the estimation-scale parameter vector.
#' @return A list of integer positions: `front` (means and spread), `response`
#'   (the free logits) and `back` (the membership logits).
#' @noRd
.multilpa_cov_blocks <- function(object, n_theta) {
  n_response <- .multilpa_response_width(object)
  n_extra <- .latents_extra_width(object$extra_data, object$n_profiles)
  n_back <- length(object$profile_coefficients) + length(object$group_coefficients)
  n_front <- n_theta - n_response - n_extra - n_back
  stopifnot("the parameter vector must hold every block" = n_front >= 0L)
  list(front = seq_len(n_front), response = n_front + seq_len(n_response),
       extra = n_front + n_response + seq_len(n_extra),
       back = n_front + n_response + n_extra + seq_len(n_back))
}

#' Natural-unit estimates of a covariate fit's parameters
#'
#' Means come back to input units, variances out of logs and covariances out of
#' log-Cholesky coordinates, and each categorical response logit block becomes
#' the probabilities of every category; the membership coefficients are already
#' the logits they are reported as.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @param theta The estimation-scale parameter vector.
#' @param labels The natural labels, one row per natural parameter.
#' @return A numeric vector with one entry per row of `labels`.
#' @noRd
.multilpa_cov_natural_estimate <- function(object, theta, labels) {
  at <- .multilpa_cov_blocks(object, length(theta))
  front <- if (.multilpa_uses_chart(object)) {
    .multilpa_cov_chart_front(object, theta[at$front])$estimate
  } else {
    .multilpa_cov_front_estimate(object, theta[at$front], labels[at$front, , drop = FALSE])
  }
  response <- if (length(at$response) > 0L) {
    unlist(lapply(.multilpa_response_decode(theta[at$response], object),
                  function(block) as.vector(t(block))), use.names = FALSE)
  } else numeric(0)
  extra <- if (length(at$extra) > 0L) {
    unname(.latents_extra_coordinates(
      .latents_extra_decode(theta[at$extra], object$extra_data, object$n_profiles),
      object$extra_data, object$n_profiles, "natural"))
  } else numeric(0)
  estimate <- c(front, response, extra, theta[at$back])
  stopifnot("every natural parameter must be labelled" =
              length(estimate) == nrow(labels))
  estimate
}

#' Delta-method Jacobian from estimation to natural coordinates
#'
#' Block diagonal. The measurement block is square and handled by
#' `.multilpa_cov_front_jacobian()`; each profile-by-indicator response row is
#' a simplex of `K` probabilities driven by `K - 1` logits, with derivative
#' `p_c * (1{c = j} - p_j)`; the membership logits map to themselves.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @param theta The estimation-scale parameter vector.
#' @param labels The natural labels, one row per natural parameter.
#' @return A matrix with one row per natural parameter and one column per
#'   estimated coordinate.
#' @noRd
.multilpa_cov_natural_jacobian <- function(object, theta, labels) {
  at <- .multilpa_cov_blocks(object, length(theta))
  blocks <- if (length(at$response) > 0L) {
    .multilpa_response_decode(theta[at$response], object)
  } else list()
  n_natural_response <- sum(vapply(blocks, length, integer(1)))
  ## A chart has fewer spread coordinates than natural spread entries, so the
  ## measurement block is square only outside it.
  front <- if (.multilpa_uses_chart(object)) {
    .multilpa_cov_chart_front(object, theta[at$front])$jacobian
  } else {
    .multilpa_cov_front_jacobian(object, theta[at$front],
                                 labels[seq_along(at$front), , drop = FALSE])
  }
  n_front <- nrow(front)
  n_extra <- length(at$extra)
  jacobian <- matrix(0, n_front + n_natural_response + n_extra + length(at$back),
                     length(theta))
  if (n_extra > 0L) {
    jacobian[n_front + n_natural_response + seq_len(n_extra), at$extra] <-
      .latents_extra_jacobian(
        .latents_extra_decode(theta[at$extra], object$extra_data, object$n_profiles),
        object$extra_data, object$n_profiles)
  }
  jacobian[seq_len(n_front), at$front] <- front
  ## One simplex per profile and indicator, walked in the order both the
  ## natural labels and the free logits use: indicator, then profile.
  row_at <- n_front
  column_at <- length(at$front)
  invisible(lapply(blocks, function(block) {
    n_categories <- ncol(block)
    invisible(lapply(seq_len(nrow(block)), function(profile) {
      free <- seq_len(n_categories - 1L)
      ## Spelled before as diag(p)[, free] - outer(p, p[free]); each entry is
      ## the same single product p_i p_j, so the numbers are identical.
      jacobian[row_at + seq_len(n_categories), column_at + free] <<-
        .inference_simplex_jacobian(block[profile, ], "last")
      row_at <<- row_at + n_categories
      column_at <<- column_at + length(free)
    }))
  }))
  back_rows <- n_front + n_natural_response + n_extra + seq_along(at$back)
  jacobian[cbind(back_rows, at$back)] <- 1
  stopifnot("every natural parameter must be labelled" =
              nrow(jacobian) == nrow(labels))
  jacobian
}

#' The covariance a log-Cholesky block implies, in vech order
#' @param values Log-Cholesky coordinates for one profile.
#' @param dimension Number of continuous indicators.
#' @return The lower triangle of the implied covariance matrix.
#' @noRd
.multilpa_cov_cholesky_natural <- function(values, dimension) {
  lower <- lower.tri(matrix(0, dimension, dimension), diag = TRUE)
  factor <- matrix(0, dimension, dimension)
  factor[lower] <- values
  diag(factor) <- exp(diag(factor))
  tcrossprod(factor)[lower]
}

#' Jacobian of the log-Cholesky to covariance map
#'
#' Computed by central differences on an explicit, cheap and smooth map, rather
#' than derived by hand: the derivative of a matrix product through a logged
#' diagonal is easy to get subtly wrong, and the map costs one small
#' multiplication to evaluate.
#'
#' @param values Log-Cholesky coordinates for one profile.
#' @param dimension Number of continuous indicators.
#' @return A square matrix of derivatives of the covariance entries with
#'   respect to the coordinates, both in vech order.
#' @noRd
.multilpa_cov_cholesky_jacobian <- function(values, dimension) {
  step <- 1e-6
  columns <- lapply(seq_along(values), function(index) {
    up <- values; down <- values
    up[index] <- up[index] + step
    down[index] <- down[index] - step
    (.multilpa_cov_cholesky_natural(up, dimension) -
       .multilpa_cov_cholesky_natural(down, dimension)) / (2 * step)
  })
  matrix(unlist(columns, use.names = FALSE), length(values), length(values))
}

#' Level, outcome, term and kind for every parameter
#'
#' Categorical response probabilities are the one block whose natural and
#' estimation coordinates differ in number: every category has a probability,
#' but only all but the last carry a free logit. `response = "natural"` labels
#' every category, as [parameter_inference()] reports them; `"free"` labels the
#' logits in the order `.multilpa_cov_encode()` packs them.
#'
#' @param object A fitted `multilpa_covariates` model.
#' @param response `"natural"` or `"free"`.
#' @return A data frame with `level`, `outcome`, `term` and `parameter`.
#' @noRd
.multilpa_cov_labels <- function(object, response = c("natural", "free")) {
  response <- match.arg(response)
  vars <- object$vars
  profiles <- paste0("profile_", seq_len(object$n_profiles))
  ## One block when every profile's spread is the same matrix (an equal
  ## variance model, or EII), one per profile otherwise.
  variance_rows <- if (.multilpa_spread_shared(object)) "shared" else profiles
  block <- function(term, outcome, level, parameter) {
    grid <- expand.grid(term = term, outcome = outcome, stringsAsFactors = FALSE)
    data.frame(level = rep(level, nrow(grid)), outcome = grid$outcome, term = grid$term,
               parameter = rep(parameter, nrow(grid)), stringsAsFactors = FALSE)
  }
  continuous <- .multilpa_continuous_names(object)
  spread <- if (.multilpa_cov_is_full(object)) {
    positions <- which(lower.tri(matrix(0, length(continuous), length(continuous)),
                                 diag = TRUE), arr.ind = TRUE)
    pairs <- .latents_term(continuous[positions[, 1L]], continuous[positions[, 2L]])
    block(pairs, variance_rows, "measurement", "covariance")
  } else block(continuous, variance_rows, "measurement", "variance")
  blocks <- object$response_probabilities %||% list()
  responses <- do.call(rbind, c(
    list(block(character(), profiles, "measurement", "response")),
    lapply(names(blocks), function(indicator) {
      categories <- colnames(blocks[[indicator]])
      if (identical(response, "free")) categories <- categories[-length(categories)]
      # Spelled by the helper the profile models' labels, the accessors and
      # the plots use, so a covariate fit's terms are found by all of them.
      block(.latents_term(rep(indicator, length(categories)), categories),
            profiles, "measurement",
            if (identical(response, "free")) "response_logit" else "response")
    })))
  extra <- .latents_extra_labels(object, profiles, free = identical(response, "free"))
  rbind(
    block(continuous, profiles, "measurement", "mean"),
    spread,
    responses,
    extra,
    block(rownames(object$profile_coefficients),
          colnames(object$profile_coefficients), "profile", "coefficient"),
    block(rownames(object$group_coefficients),
          colnames(object$group_coefficients), "group", "coefficient")
  )
}

#' @noRd
#' @export
coef.multilpa_covariates <-function(object, scale = c("natural", "unconstrained"),
                                     ...) {
  stopifnot("`object` must be a fitted `multilpa_covariates` model" =
              inherits(object, "multilpa_covariates"))
  scale <- .latents_match_formal(scale)
  theta <- .multilpa_cov_encode(object)
  if (identical(scale, "unconstrained")) {
    return(stats::setNames(
      theta, .multilpa_parameter_names(.multilpa_cov_estimation_labels(object))))
  }
  ## Means are stored centred for the likelihood and reported in input units;
  ## the spread block is estimated as logs or log-Cholesky coordinates and comes
  ## back through the same map [parameter_inference()] reports it through, so
  ## the two can never disagree.
  stats::setNames(
    .multilpa_cov_natural_estimate(object, theta, .multilpa_cov_labels(object)),
    .multilpa_cov_parameter_names(object))
}

#' @noRd
#' @export
confint.multilpa_covariates <-function(object, parm, level = 0.95, data = NULL,
                                        ...) {
  stopifnot("`object` must be a fitted `multilpa_covariates` model" =
              inherits(object, "multilpa_covariates"))
  if (!is.null(data)) .latents_check_data_frame(data, substitute(data))
  .multilpa_reject_inference_arguments(list(...), "confint()")
  inference <- .latents_inference(object, data, level = level, ...)
  ## Every coefficient coef() reports can be named; only those the table
  ## carries were estimated. A block held by `fixed` has no row there, so the
  ## intervals are named from the rows themselves, never from the full list.
  names_all <- .multilpa_cov_parameter_names(object)
  estimated <- .multilpa_parameter_names(inference)
  intervals <- cbind(inference$conf_low, inference$conf_high)
  dimnames(intervals) <- list(estimated, paste0(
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
  if (!is.character(parm) || anyNA(parm) || !all(parm %in% names_all)) {
    bad_parm()
  }
  ## As confint.multilpa(): a held coefficient is part of the model, so it is
  ## named, but it was not estimated and has no interval.
  held <- setdiff(parm, estimated)
  if (length(held) > 0L) {
    stop(errorCondition(sprintf(
      "%s %s held fixed by this fit, so %s carr%s no confidence interval.",
      paste(sprintf("`%s`", held), collapse = ", "),
      if (length(held) == 1L) "was" else "were",
      if (length(held) == 1L) "it" else "they",
      if (length(held) == 1L) "ies" else "y"),
      class = "latents_held_parameter", call = NULL))
  }
  intervals[parm, , drop = FALSE]
}
