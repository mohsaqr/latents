#' Row-wise log-sum-exp
#' @param log_values Numeric matrix of log weights.
#' @return Vector of log sums.
#' @noRd
.multilpa_log_sum_exp <- function(log_values) {
  stopifnot(is.matrix(log_values), is.numeric(log_values),
            nrow(log_values) > 0L, ncol(log_values) > 0L,
            !anyNA(log_values))
  row_max <- .multilpa_row_max(log_values)
  if (any(!is.finite(row_max))) {
    stop(errorCondition("All component densities vanished, or a density overflowed.",
                        class = "latents_vanished_density", call = NULL))
  }
  row_max + log(rowSums(exp(sweep(log_values, 1L, row_max, "-"))))
}

#' Compute nested posterior probabilities
#' @param x Observation-by-indicator matrix of continuous indicators, optionally
#'   containing NA. It may have zero columns when every indicator is categorical.
#' @param group_index Integer group indices in first-occurrence order.
#' @param parameters List of model parameters.
#' @param codes Optional integer matrix of categorical indicator codes.
#' @param weights Optional sampling weight per group, already scaled.
#' @return Log likelihood, posteriors, and conditional class probabilities.
#'   With `weights`, the log likelihood is the weighted pseudo log likelihood
#'   and every posterior is multiplied by its group's weight, so the M-step
#'   and the scores read weighted counts without knowing about weights;
#'   `group_log_likelihood` stays per group and unweighted.
#' @noRd
.multilpa_expectation <- function(x, group_index, parameters, codes = NULL,
                                  weights = NULL, extra = NULL) {
  stopifnot(is.matrix(x), is.numeric(x), !any(is.infinite(x)),
            length(group_index) == nrow(x), is.list(parameters),
            is.null(weights) || length(weights) == max(group_index))
  # A noise component is one more column: a constant density over the data's
  # hypervolume, with its own mixing proportion last in the profile row.
  measurement <- .latents_measurement_log_density(
    x, parameters, codes, extra, noise_log_density = parameters$noise_log_density)
  result <- c(.multilpa_nested_structure(measurement$log_density, measurement$offset,
                                         group_index, parameters,
                                         attr(weights, "within", exact = TRUE)),
              list(gaussian_moments = measurement$moments))
  # The reported expectation of a fit with observation-level weights keeps
  # them in the likelihood and leaves the posteriors per unit.
  if (is.null(weights) || isTRUE(attr(weights, "report", exact = TRUE))) result else
    .multilpa_weigh(result, weights, group_index)
}

#' Maximize the expected complete-data log likelihood
#' @param x Observation-by-indicator matrix.
#' @param expectation Nested posterior calculation.
#' @param variance_model Either varying or equal across profiles.
#' @param min_variance Lower bound on every indicator variance.
#' @param covariance_model Diagonal or full residual covariance.
#' @param covariance_pattern `NULL`, or a logical indicators-by-indicators
#'   matrix marking the free covariance entries (the diagonal and the
#'   `local_dependence` pairs); every other entry is held at zero.
#' @return Updated model parameters.
#' @noRd
.multilpa_maximization <- function(x, expectation, variance_model, min_variance,
                                  covariance_model = "diagonal", codes = NULL,
                                  n_categories = NULL, min_probability = 1e-10,
                                  held = NULL, structure = NULL,
                                  previous = NULL, prior = NULL, extra = NULL,
                                  covariance_pattern = NULL, constraints = NULL,
                                  parameter_constraints = NULL) {
  stopifnot(is.matrix(x), is.list(expectation),
            variance_model %in% c("varying", "equal"), min_variance > 0,
            is.null(held) || is.list(held))
  # With direct effects this is an ECM step: the means and variances are
  # maximized for the indicators with the current effects removed, then the
  # effects for the new means and variances (R/direct-effects.R).
  unshifted <- x
  x <- .latents_direct_shift(x, extra, previous)
  weights <- colSums(expectation$subject_posteriors)
  group_weights <- colSums(expectation$group_posteriors)
  # Under the Bayes constants an empty profile is defined by the priors'
  # pseudo-counts (R/bayes-constants.R, review E5).
  empty_filled <- .latents_bayes_fills_empty(prior, ncol(x) > 0L, !is.null(codes))
  if ((any(weights <= 0) && !empty_filled) || any(group_weights <= 0)) {
    stop("A profile or group class has zero effective membership.")
  }
  # A noise component (the last posterior column) has a mixing proportion but
  # no Gaussian parameters, so the Gaussian M-step sees the other columns only
  # and its shared blocks average over their total weight, not over n.
  noisy <- !is.null(previous$noise_log_density)
  gaussian_expectation <- expectation
  if (noisy) {
    gaussian_expectation$subject_posteriors <- expectation$subject_posteriors[
      , -ncol(expectation$subject_posteriors), drop = FALSE]
    weights <- colSums(gaussian_expectation$subject_posteriors)
  }
  bayes <- inherits(prior, "latents_bayes_hyper")
  gaussian <- if (bayes) {
    # Posterior mode under Latent GOLD's Bayes constants (R/bayes-constants.R).
    if (ncol(x) > 0L) .latents_bayes_gaussian(x, gaussian_expectation, prior, min_variance,
                                              previous$means)
  } else if (.latents_has_varying(extra$direct)) {
    # Class-varying direct effects: each class's regression on its covariates,
    # then the structure's M-step on the residuals (R/direct-effects.R).
    .latents_direct_varying_maximize(unshifted, gaussian_expectation, extra, previous,
                                     variance_model = variance_model,
                                     min_variance = min_variance,
                                     covariance_model = covariance_model, held = held,
                                     structure = structure, previous = previous,
                                     covariance_pattern = covariance_pattern)
  } else if (!is.null(prior)) {
    # Maximum a posteriori under mclust's conjugate prior; complete data only.
    .multilpa_prior_maximize(x, gaussian_expectation$subject_posteriors, structure,
                             prior, min_variance)
  } else if (!is.null(expectation$gaussian_moments)) {
    .multilpa_maximize_moments(x, gaussian_expectation, variance_model, min_variance,
                               covariance_model, held, structure, previous,
                               covariance_pattern = covariance_pattern)
  } else NULL
  if (ncol(x) == 0L) {
    means <- matrix(numeric(0), length(weights), 0L)
    variances <- matrix(numeric(0), length(weights), 0L)
  } else if (is.null(gaussian)) {
    # A held mean is the point the spread is measured around, so it replaces the
    # weighted mean before the residuals are formed rather than afterwards.
    means <- held$means %||%
      sweep(crossprod(gaussian_expectation$subject_posteriors, x), 1L, weights, "/")
    variance_sums <- t(matrix(vapply(seq_along(weights), function(profile) {
      residuals <- sweep(x, 2L, means[profile, ], "-")
      colSums(residuals^2 * gaussian_expectation$subject_posteriors[, profile])
    }, numeric(ncol(x))), nrow = ncol(x), ncol = length(weights)))
    # A constrained structure ties the profiles together, so it is solved for
    # all of them at once rather than profile by profile.
    constrained <- !is.null(structure) && identical(covariance_model, "diagonal") &&
      !structure %in% c("EEI", "VVI")
    variances <- if (!is.null(held$variances)) held$variances else
      if (constrained) {
        .multilpa_structure_variances(variance_sums, weights, structure,
                                      min_variance)
      } else if (variance_model == "varying") {
        sweep(variance_sums, 1L, weights, "/")
      } else {
        matrix(colSums(variance_sums) /
                 if (noisy) sum(weights) else expectation$n_total %||% nrow(x),
               length(weights), ncol(x), byrow = TRUE)
      }
    # This is the exact M-step for the stated variance >= min_variance constraint.
    # It is not a hidden ridge, and bound-active estimates are reported to callers.
    # A held variance is returned as supplied, bound or not.
    if (is.null(held$variances)) variances <- pmax(variances, min_variance)
  } else {
    means <- gaussian$means
    variances <- gaussian$variances
  }
  # Fixed and equal means and variances (R/parameter-constraints.R): the
  # diagonal models' ECM step replaces both blocks.
  if (!is.null(parameter_constraints$means) || !is.null(parameter_constraints$variances)) {
    constrained_gaussian <- .latents_constrained_gaussian(
      x, gaussian_expectation$subject_posteriors, previous$variances,
      parameter_constraints, min_variance, previous_means = previous$means)
    means <- constrained_gaussian$means
    variances <- constrained_gaussian$variances
  }
  n_columns <- ncol(expectation$subject_posteriors)
  profile_counts <- t(matrix(vapply(expectation$joint, colSums, numeric(n_columns)),
                             nrow = n_columns, ncol = length(group_weights)))
  profile_probabilities <- if (bayes) .latents_bayes_proportions(profile_counts, prior) else
    profile_counts / rowSums(profile_counts)
  if (!is.null(parameter_constraints$proportions)) {
    profile_probabilities[1L, ] <- .latents_constrained_proportions(
      profile_counts[1L, ], parameter_constraints)
  }
  parameters <- list(means = means, variances = variances,
                     profile_probabilities = profile_probabilities,
                     group_probabilities = group_weights / sum(group_weights))
  if (!is.null(gaussian$covariances)) parameters$covariances <- gaussian$covariances
  if (!is.null(gaussian$loadings)) parameters$loadings <- gaussian$loadings
  if (!is.null(gaussian$factor_covariances)) {
    parameters$factor_covariances <- gaussian$factor_covariances
    parameters$factor_references <- gaussian$factor_references
    parameters$factor_variances_zero <- gaussian$factor_variances_zero
    parameters$factor_variances_one <- gaussian$factor_variances_one
  }
  if (noisy) parameters$noise_log_density <- previous$noise_log_density
  if (!is.null(codes)) {
    parameters$response_probabilities <- held$response_probabilities %||%
      .multilpa_categorical_maximize(codes, expectation$subject_posteriors,
                                     n_categories, min_probability,
                                     pseudo = if (bayes) .latents_bayes_pseudo(prior))
    # Constrained classes and items are maximized again under their
    # constraints (R/constraints.R); every other row keeps its closed form.
    if (!is.null(constraints)) {
      parameters$response_probabilities <- .latents_constrained_maximize(
        codes, expectation$subject_posteriors, parameters$response_probabilities,
        constraints, min_probability)
    }
  }
  # An indicator with direct effects replaces its closed-form shares by a
  # weighted logistic regression across the classes (R/direct-categorical.R).
  solved <- TRUE
  if (!is.null(extra$item_direct)) {
    direct <- .latents_categorical_direct_maximize(codes, expectation$subject_posteriors,
                                                   extra, previous)
    parameters$response_probabilities[.latents_categorical_direct_columns(extra)] <-
      direct$response_probabilities
    parameters$categorical_effects <- direct$effects
    solved <- direct$solved
  }
  if (!is.null(extra)) {
    blocks <- .latents_extra_maximize(extra, expectation$subject_posteriors, previous)
    parameters[names(blocks)] <- blocks
    # An ordinal or count indicator with direct effects reports its Newton
    # solve (R/direct-location.R), as the logistic step does.
    if (isFALSE(attr(blocks, "solved"))) solved <- FALSE
  }
  if (!is.null(extra$direct)) {
    parameters$direct_effects <- .latents_direct_maximize(
      unshifted, extra, expectation$subject_posteriors, means, variances,
      gaussian$direct_effects)
  }
  if (any(!is.finite(unlist(parameters, use.names = FALSE)))) {
    stop("Non-finite parameters in the M-step; check indicator scales.")
  }
  # Read by EM: a logistic or Newton step that did not reach its tolerance (an
  # effect drifting to infinity) keeps the fit from being reported as
  # converged.
  if (!isTRUE(solved)) attr(parameters, "solved") <- FALSE
  # Known classes (R/known-class.R) fix each unit's group class through a
  # group-level log density of 0 or -Inf; it is data, not a parameter, so it is
  # carried from one point to the next unchanged, as the noise density is.
  if (!is.null(previous$group_log_density)) {
    parameters$group_log_density <- previous$group_log_density
  }
  parameters
}

#' Initialize a two-level Gaussian mixture
#' @param x Observation-by-indicator matrix.
#' @param group_index Integer group indices.
#' @param n_profiles Number of individual profiles.
#' @param n_types Number of group classes.
#' @param variance_model Variance constraint.
#' @param min_variance Variance lower bound.
#' @param start_index Restart number.
#' @param covariance_model Diagonal or full residual covariance.
#' @param row_weights Optional sampling weights in observation order. Only
#'   positive-weight rows supply starting values; their relative weights do
#'   not change the existing initialization algorithm.
#' @return Strictly positive initial mixture probabilities and Gaussian parameters.
#' @noRd
.multilpa_initialize <- function(x, group_index, n_profiles, n_types,
                               variance_model, min_variance, start_index,
                               covariance_model = "diagonal", codes = NULL,
                               n_categories = NULL, min_probability = 1e-10,
                               hierarchical = FALSE, extra = NULL,
                               kind = "kmeans", row_weights = NULL) {
  stopifnot(is.matrix(x), length(group_index) == nrow(x),
            n_profiles >= 1L, n_types >= 1L, start_index >= 1L,
            variance_model %in% c("varying", "equal"), min_variance > 0,
            kind %in% c("kmeans", "partition", "centres"))
  stopifnot(is.null(row_weights) ||
              (is.numeric(row_weights) && length(row_weights) == nrow(x) &&
                 all(is.finite(row_weights)) && all(row_weights >= 0)))
  if (!is.null(row_weights) && any(row_weights == 0)) {
    # Initial states contain parameters only. Keep the full observation and
    # group mapping for EM, but let excluded units influence none of the
    # imputation, clustering, group compositions or measurement parameters.
    rows <- row_weights > 0
    x <- x[rows, , drop = FALSE]
    group_index <- group_index[rows]
    if (!is.null(codes)) codes <- codes[rows, , drop = FALSE]
    extra <- .latents_extra_rows(extra, rows)
    if (n_profiles > nrow(unique(cbind(x, codes, .latents_extra_matrix(extra))))) {
      stop(errorCondition(paste(
        "n_profiles cannot exceed the number of distinct observed indicator",
        "rows with positive sampling weight."),
        class = "latents_unidentified", call = NULL))
    }
  }
  # The random kinds of the emEM pool describe each cluster by its own
  # spread, as Ward's start does, and draw the group classes at random.
  random_kind <- !identical(kind, "kmeans")
  if (ncol(x) > 0L && anyNA(x)) {
    initial_means <- colMeans(x, na.rm = TRUE)
    if (any(!is.finite(initial_means))) {
      stop(errorCondition(paste(
        "Every continuous indicator needs an observed row with positive",
        "sampling weight for initialization."),
        class = "latents_bad_data", call = NULL))
    }
    x <- matrix(vapply(seq_len(ncol(x)), function(indicator) {
      value <- x[, indicator]
      value[is.na(value)] <- initial_means[indicator]
      value
    }, numeric(nrow(x))), nrow(x), ncol(x))
  }
  overall_means <- colMeans(x)
  overall_variances <- colMeans(sweep(x, 2L, overall_means, "-")^2)
  if (n_profiles == 1L) {
    means <- matrix(overall_means, 1L)
    assignments <- rep(1L, nrow(x))
  } else {
    # Standardizing only for initialization stops a large-scale indicator from
    # determining all initial clusters; fitting remains in the original units.
    scales <- sqrt(overall_variances)
    if (!is.null(row_weights) && any(row_weights == 0)) scales[scales == 0] <- 1
    standardized <- sweep(sweep(x, 2L, overall_means, "-"),
                          2L, scales, "/")
    # Categorical indicators join the clustering as centered dummy columns, so
    # a mixed-mode model is initialized from all of its indicators at once.
    clustering_input <- if (is.null(codes)) standardized else
      cbind(standardized, .multilpa_categorical_design(codes, n_categories))
    clustering_input <- cbind(clustering_input, .latents_extra_clustering(extra))
    if (hierarchical || random_kind) {
      assignments <- if (hierarchical) {
        .multilpa_ward_assignments(clustering_input, n_profiles)
      } else .multilpa_random_assignments(clustering_input, n_profiles, kind)
      centers <- t(vapply(seq_len(n_profiles), function(profile) {
        colMeans(clustering_input[assignments == profile, seq_len(ncol(x)),
                                  drop = FALSE])
      }, numeric(ncol(x))))
      centers <- matrix(centers, n_profiles, ncol(x))
    } else {
      initial_fit <- .multilpa_start_kmeans(clustering_input, n_profiles)
      if (!is.null(initial_fit$ifault) && initial_fit$ifault != 0L) {
        stop(paste("The k-means clustering that draws this start's initial values",
                   "did not converge in 100 iterations; the start was skipped."))
      }
      assignments <- initial_fit$cluster
      centers <- initial_fit$centers[, seq_len(ncol(x)), drop = FALSE]
    }
    means <- sweep(sweep(centers, 2L, sqrt(overall_variances), "*"),
                   2L, overall_means, "+")
  }
  variances <- matrix(pmax(overall_variances, min_variance),
                      n_profiles, ncol(x), byrow = TRUE)
  # The hierarchical start describes each cluster by its own spread, which is
  # what lets it reach solutions whose profiles differ in shape. A cluster too
  # small to estimate a spread keeps the overall one.
  cluster_spread <- function(profile) {
    rows <- assignments == profile
    if (sum(rows) <= ncol(x) + 1L) return(NULL)
    stats::cov(x[rows, , drop = FALSE]) * (sum(rows) - 1) / sum(rows)
  }
  spreads <- if ((hierarchical || random_kind) && n_profiles > 1L && ncol(x) > 0L) {
    lapply(seq_len(n_profiles), cluster_spread)
  } else NULL
  if (!is.null(spreads)) {
    variances <- t(vapply(seq_len(n_profiles), function(profile) {
      if (is.null(spreads[[profile]])) variances[profile, ] else
        pmax(diag(spreads[[profile]]), min_variance)
    }, numeric(ncol(x))))
    variances <- matrix(variances, n_profiles, ncol(x))
    if (identical(variance_model, "equal")) {
      variances <- matrix(colMeans(variances), n_profiles, ncol(x),
                          byrow = TRUE)
    }
  }
  indicator <- vapply(seq_len(n_profiles), function(profile) {
    as.numeric(assignments == profile)
  }, numeric(nrow(x)))
  group_counts <- rowsum(indicator, group_index, reorder = FALSE)
  # Pseudocounts are used only to initialize, never to estimate the final model.
  group_composition <- (group_counts + 0.5) /
    (rowSums(group_counts) + 0.5 * n_profiles)
  if (n_types == 1L) {
    profile_probabilities <- matrix(colMeans(indicator), 1L)
  } else if (hierarchical) {
    # Ward's start is deterministic at both levels: its group classes are
    # Ward's clusters of the group compositions, not k-means from random
    # centres, so start 1 is the same whatever the seed (review 2026-10-26
    # round 2, ST-1).
    profile_probabilities <- .multilpa_group_class_seed(group_composition, n_types)
  } else if (!random_kind && start_index %% 2L == 1L &&
             nrow(unique(group_composition)) >= n_types) {
    group_fit <- .multilpa_start_kmeans(group_composition, n_types)
    if (!is.null(group_fit$ifault) && group_fit$ifault != 0L) {
      stop(paste("The k-means clustering that draws this start's initial group-class",
                 "values did not converge in 100 iterations; the start was skipped."))
    }
    profile_probabilities <- group_fit$centers
  } else {
    profile_probabilities <- matrix(stats::runif(n_types * n_profiles, 0.1, 1),
                                    n_types, n_profiles)
  }
  profile_probabilities <- profile_probabilities / rowSums(profile_probabilities)
  result <- list(means = means, variances = variances,
       profile_probabilities = profile_probabilities,
       group_probabilities = rep(1 / n_types, n_types))
  if (!is.null(codes)) {
    result$response_probabilities <- .multilpa_categorical_initialize(
      codes, assignments, n_profiles, n_categories, min_probability)
  }
  if (!is.null(extra)) {
    result <- c(result, .latents_extra_initialize(extra, assignments, n_profiles))
  }
  if (ncol(x) > 0L && covariance_model == "full") {
    residuals <- sweep(x, 2L, overall_means, "-")
    covariance <- .multilpa_bound_covariance(crossprod(residuals) / nrow(x), min_variance)
    blocks <- rep(list(covariance), n_profiles)
    if (!is.null(spreads)) {
      blocks <- lapply(seq_len(n_profiles), function(profile) {
        if (is.null(spreads[[profile]])) covariance else
          .multilpa_bound_covariance(spreads[[profile]], min_variance)
      })
      if (identical(variance_model, "equal")) {
        blocks <- rep(list(Reduce(`+`, blocks) / n_profiles), n_profiles)
      }
    }
    result$covariances <- array(unlist(blocks, use.names = FALSE),
                                c(ncol(x), ncol(x), n_profiles))
    result$variances <- t(vapply(blocks, diag, numeric(ncol(x))))
    result$variances <- matrix(result$variances, n_profiles, ncol(x))
  }
  result
}

#' Deterministic group-class starting values from group compositions
#'
#' Ward's clustering of the groups' profile compositions, each group class
#' starting at its cluster's mean composition. With fewer distinct
#' compositions than group classes, each class tilts the overall composition
#' towards one profile by a different amount, so the classes still start
#' apart.
#'
#' @param group_composition Groups-by-profiles matrix of smoothed profile
#'   shares, rows summing to one.
#' @param n_types Number of group classes, at least two.
#' @return A group-classes-by-profiles matrix of positive shares.
#' @noRd
.multilpa_group_class_seed <- function(group_composition, n_types) {
  stopifnot("`group_composition` must be a numeric matrix" =
              is.matrix(group_composition) && is.numeric(group_composition),
            "`n_types` must be at least two" = n_types >= 2L)
  n_profiles <- ncol(group_composition)
  if (nrow(unique(group_composition)) >= n_types) {
    labels <- .multilpa_ward_assignments(group_composition, n_types)
    return(rowsum(group_composition, labels, reorder = TRUE) /
             as.vector(tabulate(labels, n_types)))
  }
  overall <- colMeans(group_composition)
  t(vapply(seq_len(n_types), function(group_class) {
    tilt <- group_class / (n_types + 1)
    target <- (group_class - 1L) %% n_profiles + 1L
    (1 - tilt) * overall + tilt * as.numeric(seq_len(n_profiles) == target)
  }, numeric(n_profiles)))
}

#' Internal Gaussian origin from the rows that enter the objective
#' @param x Continuous indicator matrix.
#' @param row_weights Optional nonnegative weights in observation order.
#' @return Observed column means among positive-weight rows.
#' @noRd
.multilpa_initialization_center <- function(x, row_weights = NULL) {
  stopifnot(is.matrix(x), is.null(row_weights) ||
              (is.numeric(row_weights) && length(row_weights) == nrow(x) &&
                 all(is.finite(row_weights)) && all(row_weights >= 0)))
  if (ncol(x) == 0L) return(numeric(0))
  rows <- if (is.null(row_weights)) rep(TRUE, nrow(x)) else row_weights > 0
  centers <- colMeans(x[rows, , drop = FALSE], na.rm = TRUE)
  if (any(!is.finite(centers))) {
    stop(errorCondition(paste(
      "Every continuous indicator needs an observed row with positive",
      "sampling weight for initialization."),
      class = "latents_bad_data", call = NULL))
  }
  centers
}

#' Assign rows to clusters at random, for the emEM pool
#'
#' `"partition"` deals the rows into the clusters in a random order, so every
#' cluster holds a share; `"centres"` draws distinct rows as the cluster
#' centres and assigns every row to the nearest, each drawn row keeping its
#' own cluster (so none is empty even when rows repeat).
#'
#' @param input Standardized numeric matrix, one row per observation.
#' @param n_clusters Number of clusters.
#' @param kind `"partition"` or `"centres"`.
#' @return Integer cluster labels, one per row, every cluster non-empty.
#' @noRd
.multilpa_random_assignments <- function(input, n_clusters, kind) {
  stopifnot("`input` must be a numeric matrix" = is.matrix(input),
            "`n_clusters` must not exceed the rows" = n_clusters <= nrow(input),
            "`kind` must be \"partition\" or \"centres\"" =
              kind %in% c("partition", "centres"))
  if (identical(kind, "partition")) {
    return(sample(rep_len(seq_len(n_clusters), nrow(input))))
  }
  drawn <- sample.int(nrow(input), n_clusters)
  distance <- vapply(drawn, function(row) {
    colSums((t(input) - input[row, ])^2)
  }, numeric(nrow(input)))
  assignments <- max.col(-matrix(distance, nrow(input)), ties.method = "first")
  assignments[drawn] <- seq_len(n_clusters)
  assignments
}

#' Assign rows to clusters by Ward's hierarchical clustering
#'
#' Ward's Euclidean agglomeration on standardized rows. Agglomeration needs
#' every pairwise distance, so at most 2000 evenly spaced rows are clustered
#' and every row is then assigned to the nearest cluster centre.
#'
#' @param input Standardized numeric matrix, one row per observation.
#' @param n_clusters Number of clusters.
#' @return Integer cluster labels, one per row, every cluster non-empty.
#' @noRd
.multilpa_ward_assignments <- function(input, n_clusters) {
  stopifnot("`input` must be a numeric matrix" = is.matrix(input),
            "`n_clusters` must not exceed the rows" = n_clusters <= nrow(input))
  used <- unique(round(seq(1, nrow(input),
                           length.out = min(nrow(input), 2000L))))
  tree <- stats::hclust(stats::dist(input[used, , drop = FALSE]), "ward.D2")
  labels <- stats::cutree(tree, n_clusters)
  centres <- rowsum(input[used, , drop = FALSE], labels) /
    as.vector(tabulate(labels, n_clusters))
  distance <- vapply(seq_len(n_clusters), function(cluster) {
    colSums((t(input) - centres[cluster, ])^2)
  }, numeric(nrow(input)))
  assignments <- max.col(-matrix(distance, nrow(input)), ties.method = "first")
  # Nearest-centre assignment can leave a small cluster empty on the full
  # data; its sampled members keep it.
  empty <- setdiff(seq_len(n_clusters), assignments)
  if (length(empty) > 0L) {
    keep <- labels %in% empty
    assignments[used[keep]] <- labels[keep]
  }
  assignments
}

#' Validate user-supplied initial parameters
#' @param start Initial parameter list.
#' @param n_profiles Number of profiles.
#' @param n_types Number of group classes.
#' @param n_indicators Number of indicators.
#' @param variance_model Variance constraint.
#' @param min_variance Variance lower bound.
#' @param covariance_model Diagonal or full residual covariance.
#' @param n_categories Integer vector of category counts, one per categorical
#'   indicator, or `NULL` when every indicator is continuous.
#' @param min_probability Lower bound applied to response probabilities.
#' @param categorical Indicator names, in the order this fit consumes them, or
#'   `NULL` when no alignment by label is possible.
#' @param levels Named list of category labels per categorical indicator, in
#'   code order, or `NULL`.
#' @return A validated copy without dimension names, with any labelled
#'   categorical block aligned to this fit's indicator and category order.
#' @noRd
.multilpa_validate_start <- function(start, n_profiles, n_types, n_indicators,
                                   variance_model, min_variance, covariance_model = "diagonal",
                                   n_categories = NULL, min_probability = 1e-10,
                                   categorical = NULL, levels = NULL) {
  stopifnot(is.list(start), n_profiles >= 1L, n_types >= 1L,
            n_indicators >= 0L, min_variance > 0,
            "An all-categorical model needs `n_categories`" =
              n_indicators >= 1L || !is.null(n_categories))
  covariances <- NULL
  if (covariance_model == "full" && n_indicators > 0L) {
    covariances <- start$covariances
    if (!is.numeric(covariances) ||
        !identical(as.integer(dim(covariances)), c(as.integer(n_indicators),
          as.integer(n_indicators), as.integer(n_profiles))) || any(!is.finite(covariances))) {
      stop(errorCondition(
      "start$covariances must be a finite indicators x indicators x profiles array.",
      class = "latents_bad_start", call = NULL))
    }
    invisible(lapply(seq_len(n_profiles), function(profile) {
      covariance <- matrix(covariances[, , profile], n_indicators, n_indicators)
      if (max(abs(covariance - t(covariance))) > 1e-12 ||
          min(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values) < min_variance * (1 - 1e-8)) {
        stop(errorCondition(
          "Starting covariances must be symmetric with eigenvalues at least min_variance.",
          class = "latents_bad_start", call = NULL))
      }
      if (variance_model == "equal" && max(abs(covariance - covariances[, , 1L])) > 1e-12) {
        stop(errorCondition("Starting covariances must be equal across profiles.",
                            class = "latents_bad_start", call = NULL))
      }
    }))
    variances <- t(matrix(vapply(seq_len(n_profiles), function(profile) {
      diag(matrix(covariances[, , profile], n_indicators, n_indicators))
    }, numeric(n_indicators)), n_indicators, n_profiles))
    if (!is.null(start$variances) && !isTRUE(all.equal(unname(start$variances), variances, tolerance = 1e-12))) {
      stop(errorCondition("Starting variances must agree with covariance diagonals.",
                          class = "latents_bad_start", call = NULL))
    }
    start$variances <- variances
    start$covariances <- NULL
  }
  # An all-categorical model has no Gaussian block; accept its absence rather
  # than making the caller assemble empty matrices.
  if (n_indicators == 0L) {
    if (is.null(start$means)) start$means <- matrix(0, n_profiles, 0L)
    if (is.null(start$variances)) start$variances <- matrix(0, n_profiles, 0L)
  }
  required <- c("means", "variances", "profile_probabilities", "group_probabilities")
  if (!is.null(n_categories)) required <- c(required, "response_probabilities")
  if (!setequal(names(start), required) || anyDuplicated(names(start))) {
    stop(errorCondition(sprintf("start must contain exactly %s.",
                                paste(required, collapse = ", ")),
                        class = "latents_bad_start", call = NULL))
  }
  dimensions <- list(means = c(n_profiles, n_indicators),
                     variances = c(n_profiles, n_indicators),
                     profile_probabilities = c(n_types, n_profiles))
  invisible(lapply(names(dimensions), function(field) {
    value <- start[[field]]
    if (!is.matrix(value) || !is.numeric(value) ||
        !identical(as.integer(dim(value)), as.integer(dimensions[[field]])) ||
        any(!is.finite(value))) {
      stop(errorCondition(sprintf(
        "start$%s must be a finite numeric matrix with dimensions %s.",
        field, paste(dimensions[[field]], collapse = " x ")),
        class = "latents_bad_start", call = NULL))
    }
  }))
  if (any(start$variances < min_variance)) {
    stop(errorCondition("start$variances must be at least min_variance.",
                        class = "latents_bad_start", call = NULL))
  }
  if (variance_model == "equal" &&
      any(abs(sweep(start$variances, 2L, start$variances[1L, ], "-")) > 1e-12)) {
    stop(errorCondition(
      "start$variances must be equal across profiles for variance_model = 'equal'.",
      class = "latents_bad_start", call = NULL))
  }
  group_probabilities <- start$group_probabilities
  if (!is.numeric(group_probabilities) || !is.null(dim(group_probabilities)) ||
      length(group_probabilities) != n_types || any(!is.finite(group_probabilities)) ||
      any(group_probabilities <= 0) || abs(sum(group_probabilities) - 1) > 1e-8 ||
      any(start$profile_probabilities <= 0) ||
      any(abs(rowSums(start$profile_probabilities) - 1) > 1e-8)) {
    stop(errorCondition(
      "Starting probabilities must be strictly positive and sum to one (within each profile-probability row).",
      class = "latents_bad_start", call = NULL))
  }
  # Normalize only roundoff admitted by the validation tolerance.
  result <- list(means = unname(start$means), variances = unname(start$variances),
       profile_probabilities = unname(start$profile_probabilities /
                                       rowSums(start$profile_probabilities)),
       group_probabilities = unname(group_probabilities / sum(group_probabilities)))
  if (!is.null(covariances)) result$covariances <- unname(covariances)
  if (!is.null(n_categories)) {
    # Labels first, shape second: a block list carried over from another fit is
    # attached to the item and the category its labels name, not to whichever
    # position it happens to occupy here.
    result$response_probabilities <- .multilpa_validate_response_start(
      .multilpa_align_response_start(start$response_probabilities,
                                     categorical, levels),
      n_profiles, n_categories, min_probability)
  }
  result
}

#' Align a labelled item-response start with this fit's own encoding
#'
#' Response blocks are consumed by position: the first block belongs to the
#' first `categorical` indicator and its columns to that indicator's categories
#' in code order. A block list carried over from another fit, or from a first
#' stage, can therefore be attached to the wrong item, or a category to the
#' wrong column, and every later number is silently wrong rather than visibly
#' broken. Whenever the caller supplies labels -- names on the list, column
#' names on a block -- the labels are the contract: the block is reordered to
#' this fit's encoding, and a label naming an item or a category this fit does
#' not have is refused, because there is no alignment to make.
#'
#' Unlabelled input keeps the documented positional contract unchanged.
#'
#' @param response_probabilities The caller's block list, possibly labelled.
#' @param categorical Indicator names, in the order this fit consumes them.
#' @param levels Named list of category labels per indicator, in code order, or
#'   `NULL` to align the blocks only.
#' @return The block list, unnamed, in this fit's item order with each block's
#'   columns in this fit's category order. Raises `latents_bad_start` when a
#'   supplied label cannot be aligned.
#' @noRd
.multilpa_align_response_start <- function(response_probabilities, categorical,
                                           levels = NULL) {
  # A list of the wrong length, or an object that is not a list at all, is
  # reported by the shape validation that follows, in its own words.
  if (!is.list(response_probabilities) || length(categorical) == 0L ||
      length(response_probabilities) != length(categorical)) {
    return(response_probabilities)
  }
  block_names <- names(response_probabilities)
  if (!is.null(block_names) && !anyNA(block_names) && all(nzchar(block_names))) {
    if (anyDuplicated(block_names) > 0L || !setequal(block_names, categorical)) {
      stop(errorCondition(sprintf(
        "start$response_probabilities is labelled %s, but this fit's categorical indicators are %s.",
        paste(sprintf("\"%s\"", block_names), collapse = ", "),
        paste(sprintf("\"%s\"", categorical), collapse = ", ")),
        class = "latents_bad_start", call = NULL))
    }
    response_probabilities <- response_probabilities[categorical]
  }
  if (is.null(levels)) return(unname(response_probabilities))
  unname(lapply(seq_along(categorical), function(index) {
    block <- response_probabilities[[index]]
    wanted <- levels[[categorical[[index]]]]
    observed <- if (is.matrix(block)) colnames(block) else NULL
    if (is.null(observed) || is.null(wanted)) return(block)
    if (anyDuplicated(observed) > 0L || !setequal(observed, wanted)) {
      stop(errorCondition(sprintf(
        "start$response_probabilities for `%s` is labelled %s, but `%s` has categories %s here.",
        categorical[[index]],
        paste(sprintf("\"%s\"", observed), collapse = ", "),
        categorical[[index]],
        paste(sprintf("\"%s\"", wanted), collapse = ", ")),
        class = "latents_bad_start", call = NULL))
    }
    block[, match(wanted, observed), drop = FALSE]
  }))
}

#' Validate a user-supplied item-response starting block
#'
#' @param response_probabilities List of profiles-by-categories matrices, one
#'   per categorical indicator.
#' @param n_profiles Number of profiles.
#' @param n_categories Integer vector of category counts per indicator.
#' @param min_probability Lower bound applied to every cell.
#' @return The validated list, unnamed, with rows renormalized to sum to one.
#' @noRd
.multilpa_validate_response_start <- function(response_probabilities, n_profiles,
                                            n_categories, min_probability) {
  if (!is.list(response_probabilities) ||
      length(response_probabilities) != length(n_categories)) {
    stop(errorCondition(sprintf(
      "start$response_probabilities must be a list of %d matrices, one per categorical indicator.",
      length(n_categories)), class = "latents_bad_start", call = NULL))
  }
  unname(lapply(seq_along(n_categories), function(indicator) {
    block <- response_probabilities[[indicator]]
    if (!is.matrix(block) || !is.numeric(block) ||
        !identical(as.integer(dim(block)),
                   c(as.integer(n_profiles), as.integer(n_categories[[indicator]]))) ||
        any(!is.finite(block))) {
      stop(errorCondition(sprintf(
        "start$response_probabilities[[%d]] must be a finite numeric %d x %d matrix.",
        indicator, n_profiles, n_categories[[indicator]]),
        class = "latents_bad_start", call = NULL))
    }
    if (any(block < 0) || any(abs(rowSums(block) - 1) > 1e-8)) {
      stop(errorCondition(sprintf(
        "start$response_probabilities[[%d]] rows must be nonnegative and sum to one.",
        indicator), class = "latents_bad_start", call = NULL))
    }
    bounded <- t(apply(block / rowSums(block), 1L, .multilpa_bound_probabilities,
                       min_probability = min_probability))
    matrix(bounded, n_profiles, n_categories[[indicator]])
  }))
}

#' Run one nested EM optimization
#' @param x Observation-by-indicator matrix.
#' @param group_index Integer group indices.
#' @param parameters Starting model parameters.
#' @param variance_model Variance constraint.
#' @param min_variance Variance lower bound.
#' @param max_iter Maximum M-steps.
#' @param tol Relative likelihood convergence tolerance.
#' @param covariance_model Diagonal or full residual covariance.
#' @param covariance_pattern `NULL`, or a logical indicators-by-indicators
#'   matrix marking the free covariance entries (the diagonal and the
#'   `local_dependence` pairs); every other entry is held at zero.
#' @param pause,resume As for `.latents_em()`: pause after that many
#'   iterations, or resume a paused run (then `parameters` is not used).
#' @return Final parameters, posterior calculation, and convergence history;
#'   with `pause` or `resume`, also the `checkpoint`.
#' @noRd
.multilpa_em <- function(x, group_index, parameters, variance_model,
                        min_variance, max_iter, tol, covariance_model = "diagonal",
                        codes = NULL, n_categories = NULL, min_probability = 1e-10,
                        held = NULL, structure = NULL, prior = NULL,
                        accelerate_em = TRUE, sampling_weights = NULL,
                        extra = NULL, covariance_pattern = NULL, pause = Inf,
                        resume = NULL, constraints = NULL,
                        parameter_constraints = NULL) {
  stopifnot(is.matrix(x), is.list(parameters), max_iter >= 0L, tol > 0,
            length(group_index) == nrow(x), min_variance > 0,
            variance_model %in% c("varying", "equal"))
  # Under a prior the iteration climbs the posterior, not the likelihood, so
  # the likelihood may legitimately fall; convergence is still read off the
  # likelihood's relative change, which is mclust's rule. SQUAREM needs a
  # likelihood objective, so a prior fit takes plain steps.
  # Under Latent GOLD's Bayes constants the objective the EM climbs, guards
  # and stops on is the log posterior itself, as Latent GOLD's is: the E-step
  # reports it as `log_likelihood` and keeps the likelihood beside it as
  # `log_likelihood_data` (R/bayes-constants.R).
  bayes <- inherits(prior, "latents_bayes_hyper")
  accelerator <- if (isTRUE(accelerate_em) && (is.null(prior) || bayes)) {
    .multilpa_accelerator(x, parameters,
      row_weights = if (is.null(sampling_weights)) NULL else
        sampling_weights[group_index], extra = extra)
  }
  fit <- .latents_em(
    parameters,
    evaluate = function(point) {
      expectation <- .multilpa_expectation(x, group_index, point, codes,
                                           sampling_weights, extra)
      if (bayes) {
        expectation$log_likelihood_data <- expectation$log_likelihood
        expectation$log_prior <- .latents_bayes_log_prior(point, prior)
        expectation$log_likelihood <- expectation$log_likelihood + expectation$log_prior
      }
      expectation
    },
    # `point` warm-starts the covariance structures that iterate.
    maximize = function(point, expectation) {
      .multilpa_maximization(x, expectation, variance_model, min_variance,
                             covariance_model, codes, n_categories,
                             min_probability, held, structure, point, prior, extra,
                             covariance_pattern = covariance_pattern,
                             constraints = constraints,
                             parameter_constraints = parameter_constraints)
    },
    max_iter = max_iter, tol = tol,
    settings = .latents_em_settings(
      guard_decrease = is.null(prior) || bayes, accelerate = accelerator,
      # Sweeps waiting only on a categorical direct effect drifting to
      # infinity are bounded, as the membership logits' are.
      max_stalled = if (is.null(extra$item_direct)) Inf else 20L,
      # A unit-free stop: the change in log likelihood against the number of
      # observed values (review 2026-10-26 round 2, K2-6).
      stop_scale = .latents_observed_values(
        x, codes, .latents_extra_matrix(extra),
        row_weights = if (is.null(sampling_weights)) NULL else
          sampling_weights[group_index])),
    pause = pause, resume = resume)
  result <- list(parameters = fit$state, expectation = fit$expectation,
                 converged = fit$converged, iterations = fit$iterations,
                 history = fit$history)
  if (!is.null(fit$checkpoint)) result$checkpoint <- fit$checkpoint
  result
}

#' Validate and extract an optional time column
#'
#' The model never uses the ordering; it is carried so that the assignments can
#' be read back in sequence without the caller supplying the data again.
#'
#' @param data The data frame passed to the fit.
#' @param time `NULL`, or the name of a single column giving each observation's
#'   position within its group.
#' @param id Name of the group column, used for the exclusion and the
#'   uniqueness check. It is known to name a column of `data` by the time this
#'   is called, because the data contract is checked first.
#' @param vars The indicator column names, which `time` may not name.
#'   Defaults to none so that callers which have not yet been updated keep
#'   working; `multilpa()` passes them.
#' @return `NULL` when `time` is `NULL`, otherwise the column in input row order.
#' @noRd
.multilpa_time_values <- function(data, time, id, vars = character()) {
  if (is.null(time)) return(NULL)
  .latents_require(
    "`time` must be NULL or a single column name" =
      is.character(time) && length(time) == 1L && !is.na(time))
  if (!time %in% names(data)) {
    stop(errorCondition(sprintf("`time` names `%s`, which `data` does not have.%s", time,
                                .latents_did_you_mean(time, names(data))),
                        class = "latents_bad_data", call = NULL))
  }
  .latents_require(
    "`time` must not be one of `vars` or the `id` column" =
      !identical(time, id) && !time %in% vars, .class = "latents_bad_data")
  values <- data[[time]]
  if (anyNA(values)) {
    stop(errorCondition("`time` must not contain missing values.",
                        class = "latents_bad_time", call = NULL))
  }
  # split() first converts numeric keys to factor labels, which can collapse
  # distinct numeric identifiers that print identically. Match the native keys.
  group_index <- match(data[[id]], unique(data[[id]]))
  duplicated_within <- any(vapply(split(values, group_index),
                                  function(v) anyDuplicated(v) > 0L, logical(1)))
  if (duplicated_within) {
    stop(errorCondition(
      "`time` must be unique within each group; a position cannot occur twice.",
      class = "latents_bad_time", call = NULL))
  }
  # Every reader of the ordering sorts these values, so numbers stored as text
  # whose alphabetical order is wrong are refused here, once, for every model.
  .lta_check_time_order(values, time)
  values
}

#' Resolve a single-level request into the two-level machinery
#'
#' `id = NULL` says the observations are independent: each row is its own unit,
#' which is the ordinary one-level mixture this model reduces to when every
#' group holds one row and there is one group class. Nothing about the
#' likelihood changes; only the grouping does.
#'
#' The column is fabricated here rather than by the caller. A caller who writes
#' `data$unit <- seq_len(nrow(data))` has to know that the fit stores that
#' column, that `get_results(x, "data")` will hand it back, and that a second call
#' must spell it the same way -- plumbing the package should own. This
#' package's own validation harness wrote that line once per comparison before
#' this argument existed.
#'
#' @param data The caller's data frame.
#' @param n_group_classes What the caller asked for, or `NULL` if they did not.
#' @param latent_class Whether every indicator is categorical, which makes the
#'   model a latent class rather than a latent profile analysis.
#' @return A list with `data`, `id` and `n_group_classes`.
#' @noRd
.multilpa_single_level <- function(data, n_group_classes,
                                   latent_class = FALSE) {
  stopifnot("`data` must be a data frame" = is.data.frame(data))
  name <- ".observation"
  if (name %in% names(data)) {
    stop(errorCondition(sprintf(paste(
      "`id = NULL` gives every observation its own unit and names that unit",
      "`%s`, which these data already have as a column. Rename it, or pass it",
      "as `id` if it is the nesting unit."), name),
      class = "latents_bad_data", call = NULL))
  }
  # Exactly one: `as.integer()` would let 1.5 or "1" through as a request for
  # one group class, which a fit with `id` refuses as not a positive integer.
  if (!is.null(n_group_classes) &&
      !(is.numeric(n_group_classes) && length(n_group_classes) == 1L &&
        identical(as.numeric(n_group_classes), 1))) {
    stop(errorCondition(sprintf(paste(
      "`id = NULL` puts one observation in each unit, so there is no",
      "composition for a second-level class to differ in and",
      "`n_group_classes = %s` has nothing to estimate. Pass `id` to fit group",
      "classes, or leave `n_group_classes` alone for a single-level fit."),
      paste(deparse(n_group_classes), collapse = "")),
      class = "latents_bad_argument", call = NULL))
  }
  .multilpa_single_level_notice(latent_class)
  data[[name]] <- seq_len(nrow(data))
  list(data = data, id = name, n_group_classes = 1L)
}

#' Fit a two-level latent profile model: profiles of observations and classes of the groups they are nested in
#'
#' @description
#' `multilpa()` fits a multilevel latent profile model to describe
#' heterogeneity among observations and among the groups that contain them.
#' Observation-level profiles represent recurring patterns across indicators,
#' while group-level classes differ in how prevalent each profile is among
#' their members. For example, a researcher might examine course sessions
#' nested in students to group sessions by activity and group students by their
#' mix of session profiles.
#'
#' By default, the model fits Gaussian indicators with diagonal within-profile
#' covariances. The reported start need not have converged, so read Starts and
#' convergence before interpreting a fit.
#'
#' @section When to use it:
#' Use `multilpa()` when your data have two levels, such as repeated measures
#' inside people or students inside schools, and you suspect heterogeneity at
#' both levels. At the lower level, the model finds recurring profiles across
#' observed indicators. At the upper level, it groups the persons or schools
#' into classes that differ in how often those profiles appear. A profile keeps
#' the same measurement parameters in every group class, so group classes
#' differ only in composition.
#'
#' Compared with a single-level latent profile model, `multilpa()` accounts for
#' clustering in profile prevalence instead of treating every row as
#' independent. You can also choose another two-level model through `family`,
#' or set `id = NULL` for a single-level fit.
#'
#' @section How to ask for it:
#' ```
#' fit <- multilpa(course_engagement, activity, "student",
#'                 n_profiles = 2, n_group_classes = 2, n_starts = 4,
#'                 seed = 42)
#' ```
#'
#' All options are described under Arguments.
#'
#' @section Reading the result:
#' Printing a fit shows its log likelihood, convergence status, class sizes,
#' and profile means. `summary()` prints every table and reports how many
#' starts replicated the reported log likelihood. [get_results()] returns the
#' tables by name and describes each one.
#'
#' * `"profiles"`: What each profile looks like, with one row per profile and
#'   continuous indicator.
#' * `"profile_probabilities"`: How common each profile is within each group
#'   class. This is the table that separates the group classes.
#' * `"assignments"`: The most likely profile of each row and the group class
#'   of its group.
#'
#' The numbers given to profiles and group classes are arbitrary.
#'
#' @section Requirements:
#' The data frame must contain the indicator columns and the group identifier
#' column. The group identifier may be character, factor, or numeric and must
#' contain no missing values. It can be set to `NULL` only with
#' `n_group_classes = 1`.
#'
#' Covariates must be complete numeric columns, and group covariates must stay
#' constant within each group. Missing indicator values stop the call under
#' `missing = "error"`. Values outside the support of positive or proportion
#' indicators are refused.
#'
#' A model with more profiles than distinct rows, more group classes than
#' groups, or several group classes with one profile or one row per group is
#' refused. Passing these checks does not establish identification.
#'
#' @section Technical details:
#' ## The model
#'
#' `multilpa()` estimates four things: the measurement parameters, the profile
#' probabilities within each group class, the group-class proportions, and the
#' posterior memberships at both levels.
#'
#' ## Starts and convergence
#'
#' The first start uses Ward clustering on standardized indicators. Remaining
#' starts use k-means from random centres, or under `search = "emEM"` they are
#' drawn from a screened pool that includes random partitions.
#' `get_results(fit, "starts")` lists all starts, and `converged` says whether
#' the reported start converged.
#'
#' Replication does not guarantee a global optimum. With profile-specific
#' variances, the highest likelihood can occur at a nearly degenerate profile
#' on a few rows. A variance at `min_variance` therefore warns, and
#' `boundary = "exclude"` sets such starts aside.
#' `get_results(fit, "gaussian_diagnostics")` summarizes each profile's
#' support.
#'
#' ## Missing data
#'
#' Under `missing = "fiml"`, estimation uses the observed-data likelihood, and
#' only initialization fills missing values with means. A row with no observed
#' indicators contributes no measurement likelihood but still receives
#' posterior probabilities from its group, subject to `drop_empty`.
#' Missing-data patterns can still prevent identification.
#'
#' ## Covariates
#'
#' Supplying `profile_covariates` or `group_covariates` fits the one-step
#' covariate model, in which the profiles and the effects of the covariates are
#' estimated together. Each group class has its own profile intercepts, and the
#' slopes are shared unless `profile_slopes = "group_class"`.
#'
#' Passing `start` and `fixed = "measurement"` from a model without covariates
#' estimates only the logits as a two-step fit. Criteria and standard errors
#' are then conditional on the held measurement parameters.
#'
#' [parameter_inference()] gives Wald standard errors. [three_step()] and
#' [r3step()] are the staged alternatives.
#'
#' ## Count indicators
#'
#' * A zero-inflated count is a structural zero with probability `pi`, one per
#'   profile and indicator, and a Poisson or NB2 count otherwise (Lambert,
#'   1992). Mplus writes it as COUNT ARE u (i) and `(nbi)`.
#' * The beta-binomial adds an intra-class correlation `rho` for counts more
#'   dispersed than a binomial, with variance
#'   `n * p * (1 - p) * (1 + (n - 1) * rho)` (Skellam, 1948).
#' * The truncated models are for indicators that cannot be zero (Grogger &
#'   Carson, 1991).
#' * A negative-binomial `alpha` estimated at zero is a boundary solution.
#'
#' In `get_results(fit, "count_means")`, the `mean` of a binomial model is the
#' success probability, and that of a truncated model is the rate of the count
#' before truncation. `dispersion` is `rho` or `alpha`.
#'
#' ## Positive and proportion indicators
#'
#' The truncated normal has density
#' `dnorm(y, location, scale) / pnorm(location / scale)`, Latent GOLD's
#' continuous truncated. Its table has the `location` and `scale` of the normal
#' before truncation, which need not be positive, and the `mean` of the
#' positive values.
#'
#' A profile whose values have a coefficient of variation of one or more has no
#' finite maximum, because the density tends to an exponential as the location
#' falls. The location is then held at eight scales below zero.
#'
#' A profile on one repeated value of a proportion has no maximum either,
#' because its precision rises without bound. The precision is held at a
#' ceiling, where `1 + precision` is at most 1e6 times `m * (1 - m) / v` for
#' the indicator's mean `m` and variance `v`. A fit that ends there is a
#' boundary fit and warns, and `boundary = "exclude"` sets such starts aside.
#'
#' Profiles with their own precisions also have narrow local maxima on a few
#' cases. `search = "emEM"` looks for them, while the default search does not.
#'
#' ## Direct effects
#'
#' The effect of a covariate depends on the kind of indicator:
#'
#' * On a continuous indicator it shifts the mean, and the reported means are
#'   at covariate zero.
#' * On a categorical indicator it moves the log odds of each category against
#'   the first (differential item functioning), and the response probabilities
#'   are at covariate zero. [lca()] describes this case.
#' * On an ordinal indicator it moves the class location, while the thresholds
#'   stay shared.
#' * On a count indicator it moves the log mean. A zero-inflated count takes
#'   the effect on its count part only.
#'
#' A named list, `list("y ~ z" = "varying")`, sets each effect. [lpa()]
#' describes both values:
#'
#' * `"equal"`: The effect is the same in every class, as in the character
#'   form.
#' * `"varying"`: There is one effect per class. This is Mplus %c#k% y ON z,
#'   and Latent GOLD y <- z | Cluster.
#'
#' ## Sampling design and replicate weights
#'
#' With `strata`, `fpc`, or `subpopulation`, the only `vcov_type` is `"robust"`
#' and a fit has at most one group class. This is Mplus `TYPE = COMPLEX` with
#' `STRATIFICATION`, `FINITE`, and `SUBPOPULATION`. A design cannot be combined
#' with:
#'
#' * covariates or `family`.
#' * `centering`, `scaling`, `prior`, `noise`, or `time`.
#' * the bootstrap, the VLMR test, or [three_step()].
#'
#' With `replicate_weights`, the model is fitted again under each set of
#' weights, from the full-sample estimates as its one start. The fit's own
#' starts are used where a model takes no such start or that start does not
#' converge.
#'
#' The covariance is `sum_r scale_r (theta_r - theta) (theta_r - theta)'`, with
#' deviations taken from the full-sample estimates `theta` (`mse = TRUE` in
#' `survey`). `scale_r` depends on how the replicates were made:
#'
#' * `1 / R` for balanced repeated replication with `R` replicates.
#' * `1 / (R (1 - k)^2)` for Fay's method with factor `k`.
#' * `(R - 1) / R` for the delete-one jackknife (JK1).
#' * `(n_h - 1) / n_h` for the stratified jackknife (JKn), with `n_h` the units
#'   of the stratum the replicate's unit was deleted from.
#' * `1` for the paired jackknife (JK2).
#'
#' Replicate weights carry the design, so `strata` and `fpc` are not given with
#' them. [parameter_inference()] returns the replicate standard errors with
#' Wald tests and intervals.
#'
#' A replicate that does not converge or cannot be matched to the fit stops the
#' call. Replicates whose posterior class probabilities overlap the fit's by
#' less than 0.85 on average are counted in a warning and stay in the
#' covariance.
#'
#' ## Observation-level weights
#'
#' `weight_scale` is Mplus's `WTSCALE` and `weight_scale_between` its
#' `BWTSCALE`. The values of `weight_scale_between` mean:
#'
#' * `"sample"`: The group weights sum to the number of groups.
#' * `"sample_size"` (Mplus `BWTSCALE = SAMPLE`): The products of the group
#'   weights and the scaled observation weights sum to the number of rows.
#' * `"unscaled"`: The group weights are used as given.
#'
#' All three give the same estimates and standard errors. The log likelihood,
#' and so the information criteria, take the scale of the group weights.
#'
#' A weight of zero is refused. These weights cannot be combined with:
#'
#' * covariates, `family`, or `time`.
#' * `centering`, `scaling`, `prior`, or `noise`.
#' * `fixed`, `constraints`, `local_dependence`, or `direct_effects`.
#' * ordinal, count, or censored indicators.
#'
#' ## Random effect on profile membership
#'
#' With `random_membership = TRUE`, adaptive quadrature evaluates the normal
#' random effect of the groups. Quadrature approximates an integral as a
#' weighted sum over chosen points, and `integration_points` sets their number.
#' See multilevel-random.
#'
#' ## Standard errors
#'
#' Wald inference is refused for a fit that did not converge or has a parameter
#' at its bound.
#'
#' ## Bayesian estimation
#'
#' `estimator = "bayes"` gives the posterior distribution of the two-level
#' model with `family = "profiles"`. It uses Gibbs sampling, which draws each
#' block of parameters in turn from its distribution given the others. Each
#' sweep draws every group's group class with the classes of its rows summed
#' out, then every row's class, then the parameters from their conjugate
#' conditionals.
#'
#' Of the other arguments, the sampler takes `id`, `n_group_classes`,
#' `variance_model`, `missing`, `categorical`, and `seed`; any other is
#' refused.
#'
#' The priors are independent:
#'
#' * `Dirichlet(group_prior)` on the group class sizes.
#' * `Dirichlet(class_prior)` on the class sizes of every group class.
#' * `Dirichlet(item_prior)` on the response probabilities of a categorical
#'   indicator.
#' * `mean_prior` and `variance_prior` of [lpa()] on a continuous indicator.
#'
#' The three Dirichlet parameters default to 1, which is uniform. Every draw is
#' relabelled at both levels: its classes to the pivot's by the measurement,
#' then its group classes by their class sizes.
#'
#' The result has the tables described for `estimator` in [lca()]:
#'
#' * Its parameters are `group_class_size`, `class_size` (of `class` within
#'   `group_class`), `response_probability`, `mean`, and `variance`.
#' * `what = "posteriors"` has one row per row of `data` with its class
#'   probabilities.
#' * `what = "chains"` has the share of draws relabelled at each level.
#' * `get_results(fit, "group_posteriors")` gives the groups' probabilities of
#'   the group classes.
#'
#' ## Indicators, weights, families, and priors
#'
#' Additional details on indicator types, estimate scaling, sampling weights,
#' model families, `prior`, and `noise` are documented in [multilpa-options].
#'
#' @param data A data frame containing the indicators and the group identifier.
#' @param vars Names of the indicator columns in `data`. Any column not listed
#'   in `categorical`, `ordinal`, `count`, `censored`, `positive`, or
#'   `proportion` is treated as continuous.
#' @param id Name of the group identifier column, which may be character,
#'   factor, or numeric and must contain no missing values. Setting `id = NULL`
#'   fits a single-level model in which each row is its own unit, and
#'   `n_group_classes` must then be `1`.
#' @param n_profiles Number of individual profiles to estimate.
#' @param n_group_classes Number of group classes, defaulting to `2` (`1` when
#'   `id = NULL`). With `1` group class, every group shares the same profile
#'   proportions.
#' @param profile_covariates,group_covariates Complete numeric columns of
#'   `data` that predict profile and group-class membership through multinomial
#'   logits, with the last class as the reference. They are estimated in one step
#'   in their own units, and a group covariate must be constant within each
#'   group. See Covariates.
#' @param variance_model Whether profiles share variances for continuous
#'   indicators.
#'   * `"varying"` (default): Each profile has its own variances, or its own
#'     covariance matrix under `covariance_model = "full"`.
#'   * `"equal"`: Profiles share one variance or covariance structure and differ
#'     only in their means. This reduces parameters and the risk of variance
#'     collapse.
#' @param n_starts Number of expectation-maximization starts, defaulting to
#'   `10`. The first start uses deterministic Ward clustering, and the remaining
#'   starts are random.
#' @param max_iter Maximum expectation-maximization updates per start,
#'   defaulting to `1000`. Setting `max_iter = 0` evaluates the starting values
#'   without updating them, so with `start` the fit stays at those exact values.
#' @param tol Convergence tolerance per observed indicator value, defaulting to
#'   `1e-08`. Iteration stops when a step changes the log likelihood by at most
#'   `tol` times the number of observed indicator values.
#' @param min_variance Lower bound on every variance, or on every covariance
#'   eigenvalue under a full covariance model. The default `NULL` uses `1e-6`
#'   times the smallest sample variance of the continuous indicators on the
#'   fitted scale, whereas a numeric value sets an absolute bound in squared
#'   indicator units. An estimate at the bound is a boundary solution and warns.
#' @param seed Optional integer seed for reproducibility. The caller's
#'   random-number state is restored when the function exits.
#' @param start Optional starting values that replace the first start, supplied
#'   as a list containing `means`, `variances` (profiles by indicators),
#'   `profile_probabilities` (group classes by profiles), and
#'   `group_probabilities`. When applicable, the list also includes `covariances`
#'   and `response_probabilities` (one profiles-by-categories matrix per
#'   categorical indicator), and [starting_values()] can build one from a fit.
#' @param missing How missing indicator values are handled. Covariates must be
#'   complete in either case. See Missing data.
#'   * `"error"` (default): Stops and names the indicators with missing values.
#'   * `"fiml"`: Uses full-information maximum likelihood on the observed
#'     indicators of each row, which is valid under missing at random. It also
#'     works with the additive and dispersion families of `family`. The
#'     cross-level families do not take `missing`.
#' @param profile_slopes Whether covariate slopes differ by group class. It
#'   applies when `profile_covariates` are supplied with more than one group
#'   class.
#'   * `"shared"` (default): The group classes share the slopes.
#'   * `"group_class"`: Adds a cross-level interaction, with `n_group_classes`
#'     times as many slopes. It requires `profile_covariates`.
#' @param covariance_model Whether continuous indicators are correlated within
#'   a profile. Together with `variance_model`, it gives the structures `VVI`
#'   (varying, diagonal), `EEI` (equal, diagonal), `VVV` (varying, full), and
#'   `EEE` (equal, full).
#'   * `"diagonal"` (default): Assumes conditional independence within a profile.
#'   * `"full"`: Estimates within-profile covariances, one matrix per profile
#'     under `variance_model = "varying"` and one shared matrix under `"equal"`.
#' @param categorical Names of indicators modelled with profile-specific
#'   response probabilities over their observed categories, following the latent
#'   class measurement model. Binary, ordered, and unordered indicators share
#'   this parameterization, and naming a subset of `vars` fits a mixed-mode
#'   model.
#' @param min_probability Lower bound on every categorical response
#'   probability, defaulting to `1e-10`.
#' @param time Optional column giving each row's occasion within its group,
#'   used only to order rows for `get_results(x, "sequences")`,
#'   `"sequence_summary"`, and [plot_sequences()]. Values must be unique within
#'   each group and sort in their intended order, so unpadded strings such as
#'   `"T2"` and `"T10"` are not accepted. Use a factor, whose levels give the
#'   order, or zero-pad.
#' @param fixed Measurement parameters held at the values in `start`, which is
#'   then required. The default `character()` holds nothing. Held blocks are
#'   excluded from `n_parameters`, and profile or group-class probabilities
#'   cannot be held. [fit_staged()] runs the two-stage workflow in one call. The
#'   blocks are:
#'   * `"means"`.
#'   * `"variances"`: Under full covariance, the covariance matrices, for `EEI`,
#'     `VVI`, `EEE`, and `VVV`.
#'   * `"response_probabilities"`.
#'   * `"measurement"`: All applicable blocks.
#' @param centering How continuous indicators are centred before fitting. See
#'   multilpa-options.
#'   * `"none"` (default): Leaves them as supplied.
#'   * `"person"`: Subtracts each group's mean, so profiles capture within-group
#'     deviations and group classes are types of change pattern.
#'   * `"grand"`: Subtracts one overall sample mean per indicator.
#' @param volume,shape,orientation Specify the covariance structure through its
#'   three components, each `"equal"` across profiles or `"varying"` between
#'   them. `NULL` (default) follows `variance_model` and `covariance_model`.
#'   * `volume`: The overall size of the spread.
#'   * `shape`: How the spread divides across indicators. `"spherical"` gives
#'     equal variance.
#'   * `orientation`: The within-profile covariances. `"axis"` gives a diagonal
#'     matrix, and spherical shapes take no `orientation`.
#' @param model Specifies the covariance structure using one of the fourteen
#'   `mclust` codes: `"EII"`, `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`, `"VVI"`,
#'   `"EEE"`, `"VEE"`, `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`, `"EVV"`, or `"VVV"`.
#'   The three letters denote volume, shape, and orientation. `E` stands for
#'   equal, `V` for varying, and `I` for spherical shape or zero covariance.
#'   `NULL` (default) follows the other structure arguments, and `VVI` is fitted
#'   when no structure argument is given. `model` cannot be combined with any of
#'   the other structure arguments.
#' @param select_start Which start is reported.
#'   * `"likelihood"` (default): The highest log likelihood, preferring a
#'     converged start within convergence tolerance of it.
#'   * `"converged"`: The highest among converged starts, or among all starts if
#'     none converged.
#' @param prior Whether estimation uses a prior. A prior helps prevent
#'   near-zero variance estimates. See multilpa-options.
#'   * `NULL` (default): Maximum likelihood.
#'   * A [prior_control()] object: Maximum a posteriori estimation for Gaussian
#'     means and covariances under mclust's conjugate prior.
#'   * A [bayes_constants()] object: Latent GOLD's priors on class sizes,
#'     response probabilities, and (co)variances.
#' @param noise Logical controlling whether a noise component of constant
#'   density is added over the data's hypervolume. `FALSE` (default) fits only
#'   the profiles, while `TRUE` adds a component to absorb outliers and scatter
#'   outside the Gaussian profiles. See multilpa-options.
#' @param acceleration Whether expectation-maximization is accelerated.
#'   * `"squarem"` (default): Uses SQUAREM, which usually needs fewer iterations
#'     and never lowers the likelihood.
#'   * `"none"`: Uses plain expectation-maximization, which covariate and prior
#'     fits always use.
#' @param family The two-level model family. See multilpa-options.
#'   * `"profiles"` (default): The standard multilevel latent profile model.
#'   * `"additive"`, `"dispersion"`, `"additive_dispersion"`: Group classes only,
#'     which differ in means, within-group variances, or both.
#'   * `"restricted_cross_level"`, `"full_cross_level"`: Profiles and group
#'     classes estimated from the same indicators, with profile proportions equal
#'     across group classes or free to differ.
#' @param between_variance For the additive, additive-dispersion, and
#'   cross-level families, whether group-intercept variances differ across group
#'   classes (`"varying"`, the default) or are shared, with `"equal"`. The
#'   dispersion family takes only `"equal"`. The profile model does not take the
#'   argument.
#' @param weights Name of a numeric column holding sampling weights per
#'   independent unit: per group (constant within group) in two-level models, or
#'   per row in single-level models. `NULL` (default) weights all units equally.
#'   See multilpa-options.
#' @param ordinal Names of indicators modelled as ordinal under
#'   `ordinal_model`, using shared category parameters and one location per
#'   profile, for `(C - 1) + (K - 1)` parameters per indicator instead of
#'   `K * (C - 1)`. The indicator is an ordered factor or integers. An unused
#'   factor level warns; drop it with `droplevels()`.
#' @param count Names of indicators holding non-negative integers, modelled as
#'   Poisson by default or according to `count_model`.
#' @param count_model Distribution for `count` indicators within a profile.
#'   Without such indicators it is ignored, with a warning. See Count indicators.
#'   * `"poisson"` (default): The variance equals the mean.
#'   * `"negative_binomial"`: The variance is `mu + alpha * mu^2` (NB2).
#'   * `"zero_inflated_poisson"`, `"zero_inflated_negative_binomial"`: Counts
#'     with excess zeros.
#'   * `"binomial"`, `"beta_binomial"`: Successes out of `count_trials`.
#'   * `"truncated_poisson"`, `"truncated_negative_binomial"`: Counts observed
#'     only when positive.
#' @param count_dispersion Under negative-binomial or beta-binomial models,
#'   whether dispersion is estimated per profile (`"varying"`, the default) or
#'   shared across profiles, with `"equal"`.
#' @param count_trials Under binomial or beta-binomial models, specifies the
#'   number of trials as a single integer, a column name in `data`, or a vector
#'   of either with one value per count indicator, named by the indicators.
#' @param censored Names of indicators modelled as censored normal (Tobit)
#'   variables with a mean per profile and bounds set by the observed minimum and
#'   maximum. A value at a bound stands for every value beyond it (Tobin, 1958),
#'   as in Mplus CENSORED ARE y (b) or `(a)`. Variances follow `variance_model`,
#'   and results are read with `get_results(fit, "censored")`.
#' @param censoring Specifies where `censored` indicators are censored:
#'   `"below"` (default) at the minimum, `"above"` at the maximum, or `"both"`. A
#'   single value applies to all censored indicators, or a named vector sets
#'   censoring per indicator.
#' @param positive Names of indicators strictly greater than zero, such as
#'   costs, durations, or reaction times. They are modelled with `positive_model`
#'   so each profile has its own shape and scale. `get_results(fit, "positive")`
#'   returns these parameters with the implied mean.
#' @param positive_model Distribution for `positive` indicators within a
#'   profile. See Positive and proportion indicators.
#'   * `"gamma"` (default).
#'   * `"lognormal"`: `shape` is the standard deviation of the logarithm, and
#'     `scale` the exponential of its mean.
#'   * `"weibull"`.
#'   * `"truncated_normal"`: A normal observed only when positive.
#' @param proportion Names of indicators strictly between `0` and `1`, modelled
#'   as beta distributions (Ferrari and Cribari-Neto, 2004). Each profile has one
#'   mean, with a logit link, and one precision, so the variance is
#'   `mean * (1 - mean) / (1 + precision)`. `get_results(fit, "proportion")`
#'   returns these estimates. See Positive and proportion indicators.
#' @param ordinal_model Model for `ordinal` indicators.
#'   * `"adjacent"` (default): Adjacent-category logits with category intercepts,
#'     Latent GOLD's default.
#'   * `"cumulative"`: The proportional-odds model
#'     `P(Y <= c | k) = F(tau_c - eta_k)` of McCullagh (1980), with shared
#'     thresholds and the last profile's location set to zero. It corresponds to
#'     Mplus's class thresholds held parallel across classes and to Latent GOLD's
#'     `cumlogit` and `probit` scale types. Its table adds each profile's own
#'     thresholds `tau_c - eta_k`.
#' @param link Link function `F` for the cumulative ordinal model, either
#'   `"logit"` (default) or `"probit"`. The adjacent-category model only uses a
#'   logit link.
#' @param scaling How continuous indicators are scaled before fitting. Combined
#'   with matching `centering`, this yields z-scores.
#'   * `"none"` (default): Leaves them as supplied.
#'   * `"grand"`: Divides by the overall standard deviation.
#'   * `"person"`: Divides by each group's standard deviation.
#' @param drop_empty Whether rows with no observed indicators, and groups
#'   containing only such rows, are left out of sample sizes, entropies, and
#'   classification tables. Estimation is unchanged, and fits with different
#'   settings are not compared.
#'   * `TRUE` (default): Excludes them, as Mplus does, while keeping `NA` in
#'     assignment tables.
#'   * `FALSE`: Counts them in the entropies, the tables, and the number of
#'     groups, which changes the group-level and entropy-based criteria. The
#'     individual-level criteria still count informative rows.
#' @param cores Number of processor cores used across starts, defaulting to
#'   `1`. Results match a single-core run, covariate fits use one core, and
#'   multi-model comparisons should pass `cores` to [enumerate_classes()].
#' @param local_dependence Pairs of indicators allowed to remain associated
#'   within each class, written as `"item1:item2"`. The pair has a within-class
#'   covariance when both are continuous, and a joint distribution when both are
#'   categorical (Latent GOLD's item1 <-> item2 | Cluster). A named list such as
#'   `list("item1:item2" = 1)` restricts a categorical joint table to named
#'   classes, as in Mplus User's Guide example 7.16. See multilpa-options and
#'   [lca()].
#' @param direct_effects Direct covariate effects on indicators, written as
#'   `"indicator ~ covariate"` (joined with `+`). The covariate shifts the
#'   indicator by the same amount in every profile, so what it explains is not
#'   read as a profile difference. See Direct effects.
#' @param search How starting values are searched.
#'   * `"kmeans"`: Runs all `n_starts` starts to convergence.
#'   * `"emEM"`: Screens `n_screen` starts briefly, then runs the first start and
#'     the best of the rest, `n_starts` in all, to convergence.
#'   * `NULL` (default): Uses `"emEM"` for the shared covariance structures
#'     `EII`, `EEI`, and `EEE`, and `"kmeans"` otherwise, including for models
#'     without continuous indicators.
#' @param n_screen Size of the screened pool when `search = "emEM"`, defaulting
#'   to five times `n_starts` (at least `n_starts`). It is refused when the
#'   search is `"kmeans"`, whether requested or resolved from the default.
#' @param boundary Whether a start with a variance at `min_variance` may be
#'   reported.
#'   * `"allow"` (default): Permits reporting it, as Mplus does, with a warning.
#'   * `"exclude"`: Chooses among the starts away from the bound. When every
#'     start is at the bound, the best is reported with a warning.
#' @param constraints Optional fixed or equal parameters for single-level
#'   models. The conventions are those of [lca()] for response probabilities, and
#'   of [lpa()] for means, variances, and class proportions. The default is
#'   `NULL`.
#' @param screen_iter Number of expectation-maximization iterations per
#'   screened start under `search = "emEM"`, defaulting to `20` (at most
#'   `max_iter`). With `n_screen` and `n_starts` it corresponds to Mplus STARTS =
#'   n_screen n_starts; STITERATIONS = screen_iter, except that a start stops at
#'   the end of the accelerated cycle that reaches `screen_iter`, at most two
#'   iterations later. Latent GOLD's `sets` and `iterations` are close, but add a
#'   second stage for the best tenth.
#' @param strata Column giving each unit's stratum (constant within an `id`
#'   group) for design-based standard errors with unit scores centred within
#'   strata. Estimates are unchanged. See Sampling design and replicate weights.
#' @param fpc Column giving each stratum's finite population correction, read
#'   as sampling fractions when all values are at most `1` and otherwise
#'   population sizes. Each stratum's sandwich contribution is multiplied by
#'   `1 - f`, with `f` the sampling fraction (Mplus `FINITE`, whose default `FPC`
#'   holds `1 - f`).
#' @param subpopulation Column marking rows in the target domain (`TRUE` or
#'   `1`) for complex-sample analysis. Rows outside the domain remain in the
#'   design with zero score so strata retain all their units in the between-unit
#'   variance and the sampling fraction. The standard errors are therefore not
#'   those of a fit of the subset alone.
#' @param replicate_weights,replicate_scale Replicate weight columns and
#'   scaling factors for complex-sample variance estimation alongside full-sample
#'   `weights`, which are then required. `replicate_scale` is one number or one
#'   per replicate and has no default. See Sampling design and replicate weights.
#' @param estimator Estimation engine, either `"ml"` (default) for maximum
#'   likelihood or `"bayes"` for Gibbs sampling of the two-level profile model.
#'   See Bayesian estimation.
#' @param cluster,n_cluster_classes Name of a column that nests the `id` groups
#'   in clusters, a third level, and the number of classes of clusters (default
#'   `2`). `cluster = NULL` (default) fits the two-level model. With `cluster`,
#'   each cluster belongs to one cluster class, which gives the probability of
#'   each group class for its groups, and a group is one value of `id` within
#'   one cluster. See three-level for the model and the arguments it takes.
#' @param ... Additional sampler settings accepted only when
#'   `estimator = "bayes"`, including `n_chains`, `n_iter`, `burn_in`, `thin`,
#'   `class_prior`, `group_prior`, `item_prior`, `mean_prior`, `variance_prior`,
#'   and `pivot`, as in [lca()] and [lpa()].
#' @param random_membership,integration_points When `random_membership = TRUE`,
#'   groups receive a normal random effect on profile logits using adaptive
#'   quadrature with `integration_points` (default `15`). Under this
#'   specification, `n_group_classes` defaults to `1` and `group_covariates`
#'   predict the random effect. See multilevel-random, which lists the arguments
#'   this model takes.
#' @param weights_within Name of a column of positive observation-level weights
#'   within `id` groups, for two-level models with at least two group classes.
#'   `weights` stays the weight of the groups. See Observation-level weights.
#' @param weight_scale How the within-group weights are scaled.
#'   * `"cluster"` (default): To sum to the group's number of rows.
#'   * `"ecluster"`: To sum to the group's effective sample size
#'     `(sum w)^2 / sum w^2`.
#'   * `"unscaled"`: As given.
#' @param weight_scale_between How the group weights are scaled: `"sample"`
#'   (default), `"unscaled"`, or `"sample_size"`. See Observation-level weights.
#' @return
#' Returns a fitted model object. Its kind depends on the specification:
#'
#' * The profile model without membership covariates.
#' * The profile model with `profile_covariates` or `group_covariates`.
#' * The group-class families `"additive"`, `"dispersion"`, and
#'   `"additive_dispersion"`.
#' * The cross-level families.
#'
#' The main tables of a profile model are:
#'
#' * `"profiles"` (also via `as.data.frame(fit)`), `"responses"`, and
#'   `"profile_probabilities"`.
#' * `"assignments"`, `"posteriors"`, `"group_posteriors"`, and
#'   `"classification"`.
#' * `"entropy"`, `"information_criteria"`, `"starts"`, `"replication"`, and
#'   `"model"`.
#'
#' A model with membership covariates reports `"coefficients"` (the membership
#' logits) instead of `"profile_probabilities"`, and the other two kinds have
#' tables of their own.
#'
#' [parameter_inference()] provides standard errors and confidence intervals,
#' and [bootstrap_lrt()] compares nested models.
#' @references
#' Asparouhov, T. (2005). Sampling weights in latent variable modeling.
#' _Structural Equation Modeling_, 12(3), 411-434.
#'
#' Ferrari, S., & Cribari-Neto, F. (2004). Beta regression for modelling rates
#' and proportions. _Journal of Applied Statistics_, 31(7), 799-815.
#' \doi{10.1080/0266476042000214501}
#'
#' Grogger, J. T., & Carson, R. T. (1991). Models for truncated counts.
#' _Journal of Applied Econometrics_, 6(3), 225-238.
#' \doi{10.1002/jae.3950060302}
#'
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to
#' defects in manufacturing. _Technometrics_, 34(1), 1-14.
#'
#' McCullagh, P. (1980). Regression models for ordinal data. _Journal of the
#' Royal Statistical Society: Series B_, 42(2), 109-142.
#'
#' Skellam, J. G. (1948). A probability distribution derived from the binomial
#' distribution by regarding the probability of success as variable between the
#' sets of trials. _Journal of the Royal Statistical Society: Series B_, 10(2),
#' 257-261. \doi{10.1111/j.2517-6161.1948.tb00014.x}
#'
#' Tobin, J. (1958). Estimation of relationships for limited dependent
#' variables. _Econometrica_, 26(1), 24-36.
#' @seealso
#' [multilca()] for a model in which every indicator is categorical; [lpa()]
#' for a single-level model; [enumerate_classes()] to compare numbers of
#' profiles and group classes.
#' @examples
#' # Course sessions nested in students: engagement profiles of sessions, and
#' # classes of students that differ in how often they are engaged.
#' activity <- c("browse", "lectures", "forum_read", "forum_post", "attendance")
#' fit <- multilpa(course_engagement, activity, "student",
#'                 n_profiles = 2, n_group_classes = 2, n_starts = 4,
#'                 seed = 42)
#' summary(fit)
#' as.data.frame(fit)
#' get_results(fit, what = "profile_probabilities")
#' @export
#' @importFrom stats setNames
multilpa <- function(data, vars, id, n_profiles,
                       n_group_classes = 2L,
                       profile_covariates = character(),
                       group_covariates = character(),
                       variance_model = c("varying", "equal"),
                       n_starts = 10L, max_iter = 1000L, tol = 1e-8,
                       min_variance = NULL, seed = NULL, start = NULL,
                       missing = c("error", "fiml"),
                       profile_slopes = c("shared", "group_class"),
                       covariance_model = c("diagonal", "full"),
                       categorical = character(), min_probability = 1e-10,
                       time = NULL, fixed = character(),
                       centering = c("none", "person", "grand"),
                       volume = NULL, shape = NULL, orientation = NULL,
                       model = NULL,
                       select_start = c("likelihood", "converged"),
                       prior = NULL, noise = FALSE,
                       acceleration = c("squarem", "none"),
                       family = c("profiles", "additive", "dispersion",
                                  "additive_dispersion", "restricted_cross_level",
                                  "full_cross_level"),
                       between_variance = c("varying", "equal"),
                       weights = NULL, ordinal = character(),
                       count = character(),
                       count_model = c("poisson", "negative_binomial",
                                       "zero_inflated_poisson",
                                       "zero_inflated_negative_binomial",
                                       "binomial", "beta_binomial",
                                       "truncated_poisson",
                                       "truncated_negative_binomial"),
                       count_dispersion = c("varying", "equal"),
                       count_trials = NULL,
                       censored = character(),
                       censoring = c("below", "above", "both"),
                       positive = character(),
                       positive_model = c("gamma", "lognormal", "weibull",
                                          "truncated_normal"),
                       proportion = character(),
                       ordinal_model = c("adjacent", "cumulative"),
                       link = c("logit", "probit"),
                       scaling = c("none", "person", "grand"),
                       drop_empty = TRUE, cores = 1L,
                       local_dependence = character(),
                       direct_effects = character(),
                       search = NULL, n_screen = NULL,
                       boundary = c("allow", "exclude"), constraints = NULL,
                       screen_iter = NULL, strata = NULL, fpc = NULL,
                       random_membership = FALSE, integration_points = NULL,
                       weights_within = NULL,
                       weight_scale = c("cluster", "ecluster", "unscaled"),
                       weight_scale_between = c("sample", "unscaled",
                                                "sample_size"),
                       subpopulation = NULL, replicate_weights = NULL,
                       replicate_scale = NULL,
                       estimator = c("ml", "bayes"),
                       cluster = NULL, n_cluster_classes = 2L, ...) {
  if (identical(.latents_match_arg(estimator, c("ml", "bayes"), "estimator"), "bayes")) {
    # Gibbs sampling of the two-level model (R/bayes-gibbs-two-level.R). The
    # arguments the sampler shares with the maximum likelihood engine are
    # passed as given; any other one given in the call is refused by name.
    .latents_check_data_frame(data, substitute(data))
    given <- setdiff(names(as.list(match.call(expand.dots = FALSE)))[-1L],
                     c("data", "vars", "n_profiles", "estimator", "..."))
    shared <- intersect(given, names(formals(.latents_bayes_two_level)))
    other <- setdiff(given, shared)
    return(.latents_bayes_dispatch(
      data, vars, n_profiles, c(mget(shared, envir = environment()), list(...)),
      stats::setNames(rep(TRUE, length(other)), other), match.call(),
      engine = .latents_bayes_two_level))
  }
  if (...length() > 0L) {
    stop(errorCondition(sprintf(paste(
      "%s: not %s of `multilpa()`. The sampler's settings (`n_chains`, `n_iter`,",
      "the priors) are taken with `estimator = \"bayes\"` only."),
      paste(sprintf("`%s`", ...names() %||% rep("", ...length())), collapse = ", "),
      if (...length() == 1L) "an argument" else "arguments"),
      class = "latents_bad_argument", call = NULL))
  }
  # Forward only supplied arguments so setup retains every missing() check.
  # `estimator` chooses the engine above and is no argument of the setup.
  fitting_call <- match.call()
  fitting_call$estimator <- NULL
  # A third level (R/three-level.R) is fitted by its own engine; the arguments
  # that engine does not take are refused here, before the sampling design
  # below reads any of them.
  if (!is.null(cluster) || !missing(n_cluster_classes)) {
    .three_level_check_supplied(names(fitting_call)[-1L])
  }
  # The setup runs as a call of symbols: its head is the function's name and
  # any argument that arrived as a value (through do.call()) is bound to a
  # name first, so a condition raised while validating the input never
  # carries the data in its call (review 2026-10-27).
  setup_env <- new.env(parent = parent.frame())
  setup_env$.multilpa_setup <- .multilpa_setup
  setup_call <- .latents_bind_values(fitting_call, setup_env, parent.frame())
  setup_call[[1L]] <- quote(.multilpa_setup)
  setup_call$.call <- substitute(quote(value), list(value = fitting_call))
  # The sampling design changes the variance only; the fit is made without it
  # and the design read from the same data afterwards. The fit's call keeps
  # it, so update() refits with the same design.
  replicated <- !is.null(replicate_weights) || !is.null(replicate_scale)
  design <- !is.null(strata) || !is.null(fpc) || !is.null(subpopulation) || replicated
  # The value bound above: evaluating the caller's expression a second time
  # could give other data.
  sampled_data <- eval(setup_call$data, setup_env)
  fitted_data <- sampled_data
  if (design) {
    .latents_check_design_call(strata, fpc, sampled_data, lapply(
      stats::setNames(nm = .latents_design_conflict_names),
      \(name) if (is.null(setup_call[[name]])) NULL else
        eval(setup_call[[name]], setup_env)), subpopulation = subpopulation)
  }
  if (replicated) {
    .latents_check_replicate_call(
      replicate_weights, replicate_scale, sampled_data, strata, fpc,
      if (is.null(setup_call$weights)) NULL else eval(setup_call$weights, setup_env))
  }
  # A subpopulation is estimated from its own rows; the rows outside it stay
  # in the design (R/survey-design.R).
  domain <- if (is.null(subpopulation)) NULL else
    which(.latents_subpopulation_rows(sampled_data, subpopulation))
  if (!is.null(domain)) {
    fitted_data <- sampled_data[domain, , drop = FALSE]
    setup_env$.latents_subpopulation_data <- fitted_data
    setup_call$data <- quote(.latents_subpopulation_data)
  }
  setup_call$strata <- NULL
  setup_call$fpc <- NULL
  setup_call$subpopulation <- NULL
  setup_call$replicate_weights <- NULL
  setup_call$replicate_scale <- NULL
  plan <- eval(setup_call, setup_env)
  fit <- if (inherits(plan, "latents_multilpa_plan"))
    .multilpa_run_plan(plan, plan$cores) else plan
  if (design) {
    fit$design <- .latents_survey_design(
      sampled_data, fit, strata, fpc, subpopulation = subpopulation, rows = domain,
      id = if (isTRUE(fit$single_level)) NULL else fit$id, weights = fit$weights)
  }
  if (replicated) {
    # The model is fitted again under every set of replicate weights
    # (R/replicate-weights.R).
    fit$design <- .latents_replicate_design(
      fit, replicate_weights, replicate_scale,
      refit = \(column) {
        replicate_call <- setup_call
        replicate_call$weights <- column
        plan <- eval(replicate_call, setup_env)
        if (inherits(plan, "latents_multilpa_plan")) .multilpa_run_plan(plan, plan$cores) else
          plan
      })
  }
  .latents_keep_data(fit, fitted_data)
}

#' Prepare a profile-model fit without running its starts
#' @inheritParams multilpa
#' @param .call Public fitting call to retain on the result.
#' @param .factor_structure `NULL`, or a factor-analyser structure code such
#'   as `"CUU-2"` set by [fmm()]; it replaces the resolved covariance
#'   structure.
#' @param .factor_finish Whether the starts of a factor mixture are finished
#'   from their EM points (R/factor-mixture-finish.R); read only with
#'   `.factor_structure`.
#' @param .factor_second_pool Whether the search of a factor mixture is
#'   [fmm()]'s default one (`n_starts` and `n_screen` not given), which
#'   screens a second pool with three or more profiles
#'   (`.latents_fmm_second_pool()`); read only with `.factor_structure`.
#' @return A prepared plan, or the existing fit for another fitting engine.
#' @noRd
.multilpa_setup <- function(data, vars, id, n_profiles,
                       n_group_classes = 2L,
                       profile_covariates = character(),
                       group_covariates = character(),
                       variance_model = c("varying", "equal"),
                       n_starts = 10L, max_iter = 1000L, tol = 1e-8,
                       min_variance = NULL, seed = NULL, start = NULL,
                       missing = c("error", "fiml"),
                       profile_slopes = c("shared", "group_class"),
                       covariance_model = c("diagonal", "full"),
                       categorical = character(), min_probability = 1e-10,
                       time = NULL, fixed = character(),
                       centering = c("none", "person", "grand"),
                       volume = NULL, shape = NULL, orientation = NULL,
                       model = NULL,
                       select_start = c("likelihood", "converged"),
                       boundary = c("allow", "exclude"),
                       prior = NULL, noise = FALSE,
                       acceleration = c("squarem", "none"),
                       family = c("profiles", "additive", "dispersion",
                                  "additive_dispersion", "restricted_cross_level",
                                  "full_cross_level"),
                       between_variance = c("varying", "equal"),
                       weights = NULL, ordinal = character(),
                       count = character(),
                       count_model = c("poisson", "negative_binomial",
                                       "zero_inflated_poisson",
                                       "zero_inflated_negative_binomial",
                                       "binomial", "beta_binomial",
                                       "truncated_poisson",
                                       "truncated_negative_binomial"),
                       count_dispersion = c("varying", "equal"),
                       count_trials = NULL,
                       censored = character(),
                       censoring = c("below", "above", "both"),
                       positive = character(),
                       positive_model = c("gamma", "lognormal", "weibull",
                                          "truncated_normal"),
                       proportion = character(),
                       ordinal_model = c("adjacent", "cumulative"),
                       link = c("logit", "probit"),
                       scaling = c("none", "person", "grand"),
                       drop_empty = TRUE, cores = 1L,
                       local_dependence = character(),
                       direct_effects = character(),
                       search = NULL, n_screen = NULL, screen_iter = NULL,
                       .call = NULL,
                       .known_index = NULL, constraints = NULL,
                       .factor_structure = NULL,
                       random_membership = FALSE, integration_points = NULL,
                       weights_within = NULL,
                       weight_scale = c("cluster", "ecluster", "unscaled"),
                       weight_scale_between = c("sample", "unscaled",
                                                "sample_size"),
                       .factor_finish = TRUE, .factor_second_pool = FALSE,
                       cluster = NULL, n_cluster_classes = 2L) {
  .call <- .call %||% match.call()
  # Groups in clusters, with a class variable for the clusters
  # (R/three-level.R): its own engine, with the arguments that engine takes.
  if (!is.null(cluster)) {
    .three_level_check_supplied(setdiff(names(.call)[-1L], ".call"))
    return(.three_level_fit(
      data, vars, id, cluster, n_profiles, n_group_classes, n_cluster_classes,
      .latents_match_formal(variance_model), n_starts, max_iter, tol, min_variance,
      seed, .latents_match_formal(missing), categorical, min_probability,
      .latents_check_search(search) %||% "kmeans", n_screen, screen_iter, .call))
  }
  # Observation-level weights and the scaling of the level weights
  # (R/within-weights.R) belong to the two-level profile model; the options
  # that change that model or fit it by another engine are refused first.
  level_weights <- .latents_level_weight_options(
    weights, weights_within, weight_scale, weight_scale_between,
    given = c(scale = !missing(weight_scale), between = !missing(weight_scale_between)),
    conflicts = c(
      "a fit without `id`" = missing(id) || is.null(id),
      "`n_group_classes = 1`" = isTRUE(all.equal(n_group_classes, 1)),
      "`random_membership = TRUE`" = isTRUE(random_membership),
      "`profile_covariates` or `group_covariates`" =
        length(profile_covariates) + length(group_covariates) > 0L,
      "a `family` other than \"profiles\"" = !identical(family[[1L]], "profiles"),
      "`centering` or `scaling`" =
        !identical(centering[[1L]], "none") || !identical(scaling[[1L]], "none"),
      "`prior`" = !is.null(prior), "`noise = TRUE`" = isTRUE(noise),
      "`time`" = !is.null(time), "`fixed`" = length(fixed) > 0L,
      "`constraints`" = !is.null(constraints),
      "`local_dependence` or `direct_effects`" =
        length(local_dependence) + length(direct_effects) > 0L,
      "`ordinal`, `count` or `censored` indicators" =
        length(c(ordinal, count, censored)) > 0L,
      "known classes" = !is.null(.known_index)))
  # A normal random effect of the groups on the class logits
  # (R/multilevel-random.R) is fitted by its own engine, with the options
  # that engine takes.
  .latents_require("`random_membership` must be TRUE or FALSE" =
                     isTRUE(random_membership) || isFALSE(random_membership))
  if (random_membership) {
    if (missing(id)) .multilpa_missing_id("multilpa", "`lpa()`")
    .mlr_check_supplied(names(.call)[-1L], .mlr_profile_arguments(),
                        "A random effect on the class logits (`random_membership = TRUE`)")
    .latents_check_data_frame(data, .call[["data"]])
    return(.mlr_profiles_fit(
      data, vars, id, n_profiles, if (missing(n_group_classes)) 1L else n_group_classes,
      profile_covariates, group_covariates, .latents_match_formal(variance_model),
      n_starts, max_iter, tol, min_variance, seed, .latents_match_formal(missing),
      categorical, integration_points, .latents_match_formal(select_start), .call))
  }
  if (!is.null(integration_points)) {
    stop(errorCondition(paste(
      "`integration_points` sets the quadrature of a random effect: it needs",
      "`random_membership = TRUE`."), class = "latents_bad_argument", call = NULL))
  }
  # Fixed and equal parameters (R/constraints.R, R/parameter-constraints.R)
  # belong to a single-level profile or latent class model; the options that
  # change that model or fit it by another engine are refused before any of
  # them takes over.
  split_constraints <- NULL
  if (!is.null(constraints)) {
    # The Bayes constants' refusal carries its own class (review E10).
    if (.latents_is_bayes(prior)) .latents_check_bayes_conflicts(c("`constraints`" = TRUE))
    split_constraints <- .latents_split_constraints(constraints)
    .latents_check_constraint_conflicts(c(
      "`local_dependence`" = length(local_dependence) > 0L,
      "`direct_effects`" = length(direct_effects) > 0L,
      "`group_covariates`" = length(group_covariates) > 0L,
      "a `family` other than \"profiles\"" =
        !identical(family[[1L]], "profiles"),
      "`fixed`" = length(fixed) > 0L, "`prior`" = !is.null(prior),
      "`noise`" = isTRUE(noise),
      "`ordinal`, `count` or `censored` indicators" =
        length(c(ordinal, count, censored)) > 0L,
      "known classes" = !is.null(.known_index)))
    if (!is.null(split_constraints$parameters) &&
        any(split_constraints$parameters$parameter %in% c("mean", "variance"))) {
      .latents_check_constraint_conflicts(c(
        "`centering` or `scaling`" =
          !identical(centering[[1L]], "none") || !identical(scaling[[1L]], "none")),
        "means and variances")
    }
    # Membership covariates make the class proportions functions of the
    # covariates, so there is no single proportion to fix or equate.
    if (!is.null(split_constraints$parameters) &&
        any(split_constraints$parameters$parameter == "proportion")) {
      .latents_check_constraint_conflicts(c(
        "`profile_covariates`" = length(profile_covariates) > 0L),
        "class proportions")
    }
  }
  # Latent GOLD's Bayes constants (R/bayes-constants.R) are defined here for
  # the single-level model of continuous and categorical indicators; every
  # option that changes that model is refused before another engine takes it.
  if (.latents_is_bayes(prior)) {
    .latents_check_bayes_conflicts(c(
      "`local_dependence`" = length(local_dependence) > 0L,
      "`direct_effects`" = length(direct_effects) > 0L,
      "`profile_covariates` or `group_covariates`" =
        length(profile_covariates) > 0L || length(group_covariates) > 0L,
      "a `family` other than \"profiles\"" = !identical(family[[1L]], "profiles"),
      "`fixed`" = length(fixed) > 0L, "`constraints`" = !is.null(constraints),
      "`noise`" = isTRUE(noise), "sampling `weights`" = !is.null(weights),
      "`ordinal`, `count` or `censored` indicators" =
        length(c(ordinal, count, censored)) > 0L,
      "known classes" = !is.null(.known_index)))
  }
  # Read before any argument is reassigned: missing() is FALSE afterwards.
  covariance_model_given <- !missing(covariance_model)
  # Locally dependent categorical pairs are joined into one indicator each,
  # and the model is fitted on the joint indicators with the caller's other
  # arguments; continuous pairs go on to a covariance pattern below.
  if (length(local_dependence) > 0L &&
      any(.latents_parse_pairs(local_dependence)$item_1 %in% categorical)) {
    return(.latents_fit_local_dependence(.call, environment(),
                                         local_dependence))
  }
  family <- .latents_match_formal(family)
  cores <- .latents_check_cores(cores)
  count_model <- .latents_match_formal(count_model)
  count_dispersion <- .latents_match_formal(count_dispersion)
  .latents_warn_unused_count_arguments(count, count_model, count_dispersion)
  censoring <- .latents_resolve_censoring(censored, censoring)
  ordinal_model <- .latents_match_formal(ordinal_model)
  link <- .latents_match_formal(link)
  .latents_check_ordinal_model(ordinal, ordinal_model, link)
  if (family %in% c("restricted_cross_level", "full_cross_level")) {
    supplied <- setdiff(names(.call)[-1L], .cross_level_arguments())
    if (length(supplied) > 0L || missing(id) || is.null(id) || missing(n_profiles)) {
      stop(errorCondition(sprintf(paste(
        "`family = \"%s\"` needs `id` and `n_profiles`; it takes %s.%s"), family,
        paste(sprintf("`%s`", setdiff(.cross_level_arguments(), "family")),
              collapse = ", "),
        if (length(supplied) > 0L) sprintf(" Not applicable: %s.",
          paste(sprintf("`%s`", supplied), collapse = ", ")) else ""),
        class = "latents_bad_argument", call = NULL))
    }
    return(.cross_level_fit(data, vars, id, n_profiles, n_group_classes, family,
                            .latents_match_formal(variance_model),
                            if (missing(between_variance)) "varying" else
                              .latents_match_formal(between_variance),
                            n_starts, max_iter, tol, min_variance, seed,
                            .call, weights = weights,
                            search = .latents_check_search(search) %||% "kmeans",
                            n_screen = n_screen, screen_iter = screen_iter))
  }
  if (!identical(family, "profiles")) {
    # Group-class families have no individual profiles, so most arguments
    # have no meaning for them; refuse those rather than ignore them.
    supplied <- setdiff(names(.call)[-1L], .additive_arguments())
    if (length(supplied) > 0L || missing(id) || is.null(id)) {
      stop(errorCondition(sprintf(paste(
        "`family = \"%s\"` has group classes only and needs `id`; it takes",
        "%s.%s"), family,
        paste(sprintf("`%s`", setdiff(.additive_arguments(), "family")),
              collapse = ", "),
        if (length(supplied) > 0L) sprintf(" Not applicable: %s.",
          paste(sprintf("`%s`", supplied), collapse = ", ")) else ""),
        class = "latents_bad_argument", call = NULL))
    }
    return(.additive_fit(data, vars, id, n_group_classes,
                         if (missing(between_variance)) NULL else
                           .latents_match_formal(between_variance),
                         n_starts, max_iter, tol, min_variance, seed,
                         .call, family = family, weights = weights,
                         search = .latents_check_search(search) %||% "kmeans",
                         n_screen = n_screen, screen_iter = screen_iter,
                         missing = .latents_match_formal(missing)))
  }
  if (!missing(between_variance)) {
    stop(errorCondition(paste(
      "`between_variance` belongs to the group-class families",
      "(`family = \"additive\"`); the profile model does not have it."),
      class = "latents_bad_argument", call = NULL))
  }
  select_start <- .latents_match_formal(select_start)
  boundary <- .latents_match_formal(boundary)
  # Read once here: `boundary` is reused below for the selected fit's flag.
  exclude_boundary <- identical(boundary, "exclude")
  acceleration <- .latents_match_formal(acceleration)
  search <- .latents_check_search(search)
  ## Before `stopifnot()`, which reads `id` and would otherwise force the
  ## missing argument into R's own bare "argument \"id\" is missing" error.
  if (missing(id)) .multilpa_missing_id("multilpa", "`lpa()`")
  # The caller's own expression for `data`: `multilpa()` binds argument
  # values to internal symbols, so `substitute(data)` here named `.data`
  # rather than what the caller wrote (audit 2026-11-01).
  .latents_check_data_frame(data, .call[["data"]])
  .latents_require(
    "`vars` must be a character vector of column names" =
      is.character(vars),
    "`id` must be a single column name, or NULL for a single-level fit" =
      is.null(id) || (is.character(id) && length(id) == 1L),
    "`profile_covariates` must be a character vector of column names" =
      is.character(profile_covariates) && !anyNA(profile_covariates),
    "`group_covariates` must be a character vector of column names" =
      is.character(group_covariates) && !anyNA(group_covariates),
    "`categorical` must be a character vector of indicator names" =
      is.character(categorical) && !anyNA(categorical),
    "`min_probability` must be a single number in (0, 1)" =
      is.numeric(min_probability) && length(min_probability) == 1L &&
      is.finite(min_probability) && min_probability > 0 &&
      min_probability < 1)
  # Every later reader of `start` indexes it as a list, so anything else would
  # surface as an unclassed `$` error from deep inside the fit.
  if (!is.null(start) && !is.list(start)) {
    stop(errorCondition(
      "`start` must be NULL or a list of parameter blocks, such as starting_values(fit).",
      class = "latents_bad_start", call = NULL))
  }
  call <- .call
  single_level <- is.null(id)
  if (single_level) {
    resolved <- .multilpa_single_level(
      data, if (missing(n_group_classes)) NULL else n_group_classes,
      latent_class = length(vars) > 0L && all(vars %in% categorical))
    data <- resolved$data
    id <- resolved$id
    n_group_classes <- resolved$n_group_classes
  }
  # Known classes (R/known-class.R): every unit is its own group, and its
  # group class is the observed class, one group class per known class.
  known <- !is.null(.known_index)
  if (known) n_group_classes <- max(.known_index)
  # `model` names the whole covariance structure in mclust's three letters,
  # the same codes enumerate_classes() takes; it replaces the switches and the
  # pieces rather than combining with them.
  if (!is.null(model)) {
    if (!is.character(model) || length(model) != 1L ||
        !model %in% .multilpa_structures()) {
      stop(errorCondition(sprintf(
        "`model` must be one of the covariance structures %s.",
        paste(sprintf("\"%s\"", .multilpa_structures()), collapse = ", ")),
        class = "latents_bad_argument", call = NULL))
    }
    if (!missing(variance_model) || !missing(covariance_model) ||
        !is.null(volume) || !is.null(shape) || !is.null(orientation)) {
      stop(errorCondition(paste(
        "Give the covariance structure either as `model` or through",
        "`variance_model`/`covariance_model` or `volume`/`shape`/`orientation`,",
        "not both."), class = "latents_bad_argument", call = NULL))
    }
    pieces <- .multilpa_structure_arguments(model)
    volume <- pieces$volume
    shape <- pieces$shape
    orientation <- pieces$orientation
  }
  variance_model <- .latents_match_formal(variance_model)
  covariance_model <- .latents_match_formal(covariance_model)
  missing <- .latents_match_formal(missing)
  centering <- .latents_match_formal(centering)
  scaling <- .latents_match_formal(scaling)
  .multilpa_check_drop_empty(drop_empty)
  profile_slopes <- .latents_match_formal(profile_slopes)
  if (identical(profile_slopes, "group_class") && length(profile_covariates) == 0L) {
    stop(errorCondition(paste(
      "`profile_slopes = \"group_class\"` lets profile-covariate slopes differ",
      "across group classes, so it needs `profile_covariates`."),
      class = "latents_bad_argument", call = NULL))
  }
  # Continuous local dependence: a covariance for each named pair within every
  # class, every other covariance zero, fitted as a patterned full covariance.
  covariance_pattern <- NULL
  if (length(local_dependence) > 0L) {
    pairs <- .latents_parse_pairs(local_dependence)
    if (!is.null(pairs$classes) && is.numeric(n_profiles) && length(n_profiles) == 1L &&
        is.finite(n_profiles) && n_profiles >= 1) {
      pairs <- .latents_pair_classes(pairs, as.integer(n_profiles))
      pairs$kind <- "continuous"
      .latents_check_restricted_pairs(pairs, list())
    }
    covariance_pattern <- .latents_covariance_pattern(
      pairs[c("item_1", "item_2", "name")], vars, categorical, ordinal, count,
      conflicts = c(
        "covariance_model" = covariance_model_given, "model" = !is.null(model),
        "volume, shape or orientation" =
          !is.null(volume) || !is.null(shape) || !is.null(orientation),
        "profile_covariates or group_covariates" =
          length(profile_covariates) > 0L || length(group_covariates) > 0L,
        "time" = !is.null(time), "prior" = !is.null(prior),
        "fixed variances" = any(c("variances", "measurement") %in% fixed),
        "noise" = isTRUE(noise)))
    covariance_model <- "full"
  }
  structure <- .multilpa_resolve_structure(variance_model, covariance_model,
                                           volume, shape, orientation)
  # `fmm()` names a mixture of factor analysers (R/factor-mixture.R), a
  # structure with no `multilpa()` argument of its own.
  if (!is.null(.factor_structure)) structure <- .factor_structure
  # An ellipsoidal structure has an orientation, which a diagonal parameter
  # block cannot carry, so the fit keeps a full covariance array whatever
  # `covariance_model` said.
  if (.multilpa_is_ellipsoidal(structure)) covariance_model <- "full"
  # The four structures the package has always fitted are maximized by the
  # `variance_model` branch of the M-step rather than by a constrained solver,
  # so reaching one of them through `volume`/`shape`/`orientation` has to set
  # it. Without this, asking for EEI by its pieces reported EEI and counted its
  # parameters while fitting free per-profile variances.
  if (structure %in% c("EEI", "EEE")) variance_model <- "equal"
  if (structure %in% c("VVI", "VVV")) variance_model <- "varying"
  search <- search %||%
    .latents_default_search(structure,
                            setdiff(vars, c(categorical, ordinal, count, censored)))
  # Direct effects are checked here, before the covariate and transition
  # engines take over: those engines do not fit them.
  direct_terms <- NULL
  categorical_terms <- NULL
  location_terms <- NULL
  if (length(direct_effects) > 0L) {
    direct_terms <- .latents_parse_direct_effects(direct_effects)
    # Effects on ordinal and count indicators move their class predictor and
    # are fitted with it (R/direct-location.R).
    on_location <- direct_terms$indicator %in% c(ordinal, count)
    if (any(on_location)) {
      location_terms <- direct_terms[on_location, , drop = FALSE]
      row.names(location_terms) <- NULL
      .latents_check_categorical_direct_conflicts(c(
        "`time`" = !is.null(time), "`prior`" = !is.null(prior),
        "`noise`" = isTRUE(noise),
        "`fixed` or `start`" = length(fixed) > 0L || !is.null(start)))
      direct_terms <- if (all(on_location)) NULL else {
        remaining <- direct_terms[!on_location, , drop = FALSE]
        row.names(remaining) <- NULL
        remaining
      }
    }
  }
  if (!is.null(direct_terms)) {
    # Effects on categorical indicators move their logits and are fitted by
    # their own M-step (R/direct-categorical.R); the rest go on as effects on
    # continuous indicators, which refuse any other kind of indicator.
    on_categorical <- direct_terms$indicator %in%
      setdiff(categorical, c(ordinal, count, censored))
    if (any(on_categorical)) {
      categorical_terms <- direct_terms[on_categorical, , drop = FALSE]
      row.names(categorical_terms) <- NULL
      .latents_check_categorical_direct_conflicts(c(
        "`time`" = !is.null(time), "`prior`" = !is.null(prior),
        "`noise`" = isTRUE(noise),
        "`fixed` or `start`" = length(fixed) > 0L || !is.null(start)))
      direct_terms <- if (all(on_categorical)) NULL else {
        remaining <- direct_terms[!on_categorical, , drop = FALSE]
        row.names(remaining) <- NULL
        remaining
      }
    }
  }
  if (!is.null(direct_terms)) {
    # Class-varying effects alone are fitted under every Gaussian structure
    # (R/direct-effects.R); shared ones, and the two together, under EEI and
    # VVI only.
    varying_only <- all(direct_terms$varying)
    .latents_check_direct_conflicts(c(
      "a covariance structure other than EEI or VVI" =
        !varying_only && !structure %in% c("EEI", "VVI"),
      "a factor-analytic covariance structure" =
        varying_only && .latents_is_factor_structure(structure),
      "`local_dependence` between continuous indicators" = length(local_dependence) > 0L,
      "`profile_covariates` or `group_covariates`" =
        length(profile_covariates) > 0L || length(group_covariates) > 0L,
      "`time`" = !is.null(time), "`prior`" = !is.null(prior),
      "`noise`" = isTRUE(noise),
      "`fixed` or `start`" = length(fixed) > 0L || !is.null(start),
      "`centering` or `scaling`" = !identical(centering[[1L]], "none") ||
        !identical(scaling[[1L]], "none")))
    if (varying_only && .multilpa_is_ellipsoidal(structure) &&
        !.latents_is_factor_structure(structure)) {
      .latents_check_expert_effects(direct_terms,
                                    setdiff(vars, c(categorical, ordinal, count, censored)),
                                    structure)
    }
  }
  # Counted across every M-step of every start, and reported once at the end.
  .multilpa_reset_structure_log()
  report_structure <- TRUE
  on.exit(if (report_structure) .multilpa_report_structure_log(), add = TRUE)
  if (!structure %in% .multilpa_separable_structures() &&
      any(c("variances", "measurement") %in% fixed)) {
    stop(errorCondition(paste(
      "A constrained covariance structure is maximized across every profile at",
      "once, so holding one profile's variances would not leave the others at",
      "their maximum. Use `fixed = \"means\"`, or the unconstrained structure."),
      class = "latents_bad_argument", call = NULL))
  }
  if (.latents_is_bayes(prior)) {
    .latents_check_bayes_conflicts(c(
      "more than one group class" = isTRUE(n_group_classes != 1L),
      "a covariance structure other than VVI, EEI, VVV or EEE" =
        !structure %in% c("VVI", "EEI", "VVV", "EEE"),
      "`centering` or `scaling`" = !identical(centering, "none") ||
        !identical(scaling, "none")))
  } else {
    .multilpa_check_prior(prior, structure, categorical, fixed,
                          length(profile_covariates) + length(group_covariates))
  }
  .multilpa_check_noise(noise, n_group_classes, categorical, fixed,
                        length(profile_covariates) + length(group_covariates))
  if (!is.null(weights)) {
    if (!is.null(prior)) .latents_refuse_weights("`prior`")
    if (isTRUE(noise)) .latents_refuse_weights("`noise = TRUE`")
  }
  .latents_check_extra_arguments(vars, categorical, ordinal, count, list(
    "`prior`" = !is.null(prior), "`noise = TRUE`" = isTRUE(noise),
    "`fixed`" = length(fixed) > 0L, "`start`" = !is.null(start)), censored = censored)
  .latents_refuse_count_family(count, count_model, list(
    "covariates" = length(profile_covariates) + length(group_covariates) > 0L))
  positive_model <- .latents_match_formal(positive_model)
  .latents_check_positive_arguments(
    vars, positive, proportion, typed = c(categorical, ordinal, count, censored),
    unsupported = list(
      "`prior`" = !is.null(prior), "`noise = TRUE`" = isTRUE(noise),
      "`fixed`" = length(fixed) > 0L, "`start`" = !is.null(start),
      "covariates" = length(profile_covariates) + length(group_covariates) > 0L,
      "`direct_effects`" = length(direct_effects) > 0L,
      "`constraints`" = !is.null(constraints)))
  if (length(profile_covariates) > 0L || length(group_covariates) > 0L) {
    result <- .multilpa_covariate_model(
      data = data, vars = vars, id = id, n_profiles = n_profiles,
      n_group_classes = n_group_classes,
      profile_covariates = profile_covariates,
      group_covariates = group_covariates, variance_model = variance_model,
      n_starts = n_starts, max_iter = max_iter, tol = tol,
      min_variance = min_variance, seed = seed, start = start,
      missing = missing, profile_slopes = profile_slopes,
      covariance_model = covariance_model, structure = structure,
      categorical = categorical, min_probability = min_probability,
      time = time, fixed = fixed, select_start = select_start, boundary = boundary,
      call = call,
      weights = weights, ordinal = ordinal, count = count,
      count_model = count_model, count_dispersion = count_dispersion,
      censored = censored, censoring = censoring,
      ordinal_model = ordinal_model, link = link,
      centering = centering, scaling = scaling, drop_empty = drop_empty,
      search = search, n_screen = n_screen, screen_iter = screen_iter,
      direct_effects = .latents_join_direct_arguments(
        if (is.null(categorical_terms)) character() else
          .latents_direct_argument(categorical_terms),
        if (is.null(location_terms)) character() else
          .latents_direct_argument(location_terms)),
      constraints = constraints)
    result$single_level <- single_level
    return(result)
  }
  # The data contract comes first: `time` is checked against the `id` column,
  # so an `id` that does not name a column of `data` must be reported as
  # that, not as an opaque failure inside the time check.
  .multilpa_check_arguments(data, vars, id, n_profiles, n_group_classes,
                          n_starts, max_iter, tol, min_variance, min_probability,
                          seed, categorical)
  time_values <- .multilpa_time_values(data, time, id, vars)
  measurement <- .multilpa_prepare_indicators(data, vars, categorical,
                                            missing, min_probability,
                                            other = c(ordinal, count, censored,
                                                      positive, proportion),
                                            weights = weights)
  # Ordinal categories and the count checks are judged on the rows of
  # positive weight, as the other indicators are (review 2026-10-27, CORE-2).
  extra <- .latents_set_ordinal_model(.latents_set_censored_variance(
    .latents_set_count_model(
      .latents_prepare_extra(data, ordinal, count, missing,
                             contributing = .multilpa_contributing_rows(data, weights),
                             censored = censored, censoring = censoring),
      count_model, count_dispersion), variance_model), ordinal_model, link)
  extra <- .latents_set_count_family(
    extra, data, count_model, count_trials,
    contributing = .multilpa_contributing_rows(data, weights),
    unsupported = list("`direct_effects`" = length(direct_effects) > 0L))
  extra <- .latents_add_positive(extra, data, positive, proportion, positive_model,
                                 missing, .multilpa_contributing_rows(data, weights))
  if (!is.null(direct_terms)) {
    extra <- .latents_add_direct(extra, .latents_prepare_direct(
      data, direct_terms, vars, measurement$continuous, n_profiles))
  }
  if (!is.null(location_terms)) {
    extra <- .latents_add_location_direct(extra, .latents_prepare_location_direct(
      data, location_terms, vars, extra,
      contributing = .multilpa_contributing_rows(data, weights), n_profiles = n_profiles))
  }
  if (!is.null(categorical_terms)) {
    extra <- .latents_add_categorical_direct(extra, .latents_prepare_categorical_direct(
      data, categorical_terms, vars, measurement$codes, measurement$encoded$levels,
      contributing = .multilpa_contributing_rows(data, weights), n_profiles = n_profiles))
  }
  continuous <- measurement$continuous
  indicator_frame <- measurement$frame
  encoded <- measurement$encoded
  codes <- measurement$codes
  n_categories <- measurement$n_categories
  x <- measurement$x
  groups <- .multilpa_prepare_groups(data[[id]])
  group_values <- groups$values
  group_index <- groups$index
  group_ids <- groups$ids
  n_groups <- groups$n
  # Without a group-level model the rows are the observations and carry the
  # weights' scale, as Mplus TYPE = COMPLEX; a single-level fit's rows are its
  # units, so the scale is the same there.
  sampling_weights <- .latents_sampling_weights(
    data, weights, group_index, n_groups,
    rows = identical(as.integer(n_group_classes), 1L))
  sampling_weights <- .latents_apply_level_weights(
    sampling_weights, level_weights, data, weights, group_index, n_groups)
  # The groups that enter the likelihood. A group of weight zero is neither
  # counted nor classified, so no data check may lean on it (review
  # 2026-10-26, ML-2).
  carrying <- if (is.null(sampling_weights)) rep(TRUE, n_groups) else
    sampling_weights > 0
  # Centring happens here, between validating the indicators and fitting them,
  # so the measurement model sees deviations and every verb downstream can put
  # a supplied frame on the same scale from the offsets kept on the fit.
  centred <- .multilpa_center_indicators(x, group_index, n_groups, centering,
                                         scaling, carrying = carrying,
                                         row_weights = if (is.null(sampling_weights)) NULL else
                                           sampling_weights[group_index])
  if ((!identical(centering, "none") || !identical(scaling, "none")) &&
      ncol(x) > 0L) {
    .multilpa_check_centered(centred$x, centering, raw = x,
                             group_index = group_index, carrying = carrying)
    .multilpa_check_atomic_groups(x, group_index, centering, scaling,
                                  carrying = carrying)
    x <- centred$x
    indicator_frame <- as.data.frame(x)
  }
  # The default variance bound is relative to the indicators as they are
  # fitted, once, here (review 2026-10-26 round 2, K2-2).
  min_variance <- .latents_resolve_min_variance(
    min_variance, x,
    if (is.null(sampling_weights)) NULL else sampling_weights[group_index])
  group_sizes <- groups$sizes
  # Identification is judged on the carrying groups: a group of weight zero
  # can supply neither a distinct row nor a group for a group class to hold.
  carried_rows <- carrying[group_index]
  distinct_rows <- nrow(unique(cbind(x, codes, .latents_extra_matrix(extra))[
    carried_rows, , drop = FALSE]))
  if (n_profiles > distinct_rows) {
    stop(errorCondition(
      "n_profiles cannot exceed the number of distinct observed indicator rows.",
      class = "latents_unidentified", call = NULL))
  }
  if (n_group_classes > sum(carrying)) {
    stop(errorCondition(
      "n_group_classes cannot exceed the number of groups (of positive weight).",
      class = "latents_unidentified", call = NULL))
  }
  # Latent class factor analysis (FMM-1) gives its factors no variance, so they
  # are identified only by the differences between profiles: q factors need
  # q + 1 profiles, or those their pattern identifies them from. fmm() refuses fewer before fitting; a grid of candidates
  # reaches the fit with each count and records the refusal per candidate.
  .latents_require_lcfa_profiles(structure, n_profiles)
  # A mixture of factor analysers whose pattern leaves a direction of its
  # loadings free (a factor of two indicators that no other factor is
  # correlated with) is refused: its maximum is a ridge that ends on a bound.
  .latents_require_pattern_rank(structure, n_profiles,
                                colnames(x) %||% paste0("V", seq_len(ncol(x))))
  # An observed group class is identified by the data that name it.
  if (!known && n_group_classes > 1L &&
      (n_profiles == 1L || all(group_sizes[carrying] == 1L))) {
    stop(errorCondition(
      "Multiple group classes are not identifiable with one profile or only singleton groups.",
      class = "latents_unidentified", call = NULL))
  }
  if (length(fixed) > 0L) {
    start <- .multilpa_complete_start(start, n_profiles, n_group_classes)
  }
  # `fixed` is checked against the start before the start's own shape is, so
  # that a request to hold a block the start does not carry is reported as
  # that, rather than as a generic complaint about the start's contents.
  fixed <- .multilpa_validate_fixed(fixed, start, covariance_model, ncol(x),
                                    n_categories)
  response_constraints <- NULL
  parameter_constraints <- NULL
  if (!is.null(constraints)) {
    .latents_check_constraint_conflicts(c(
      "group classes" = n_group_classes != 1L))
    if (!is.null(split_constraints$probability)) {
      response_constraints <- .latents_compile_constraints(
        split_constraints$probability, n_profiles, categorical, encoded$levels,
        min_probability)
    }
    if (!is.null(split_constraints$parameters)) {
      # Means and variances are constrained in the diagonal models, whose
      # M-step is closed form per indicator (R/parameter-constraints.R).
      if (any(split_constraints$parameters$parameter %in% c("mean", "variance"))) {
        .latents_check_constraint_conflicts(c(
          "a covariance structure other than EEI or VVI" =
            !structure %in% c("EEI", "VVI")), "means and variances")
      }
      parameter_constraints <- .latents_compile_parameter_constraints(
        split_constraints$parameters, n_profiles, colnames(x), variance_model,
        min_variance)
    }
  }
  # Identification by counting: a complete table of discrete indicators has
  # fewer free cells than the model has parameters (review 2026-10-27, CORE-5).
  if (ncol(x) == 0L && n_group_classes == 1L && !isTRUE(noise)) {
    .multilpa_warn_negative_df(
      if (is.null(codes)) NULL else codes[carried_rows, , drop = FALSE], n_categories,
      .latents_extra_rows(extra, which(carried_rows)),
      .multilpa_count_parameters(n_profiles, n_group_classes, 0L, n_categories,
                                 variance_model, covariance_model) +
        .latents_extra_n_parameters(extra, n_profiles) -
        .latents_independent_parameters(codes) -
        .multilpa_fixed_parameters(fixed, n_profiles, 0L, n_categories,
                                   variance_model, covariance_model) -
        (response_constraints$reduction %||% 0L) -
        (parameter_constraints$reduction %||% 0L))
  }
  # A noise start carries its proportion beside the profile probabilities;
  # it is taken out here so the ordinary validation sees the ordinary shape.
  noise_start <- NULL
  if (isTRUE(noise) && !is.null(start)) {
    split_start <- .multilpa_noise_start(start)
    start <- split_start$start
    noise_start <- split_start$noise_probability
  }
  if (!is.null(start)) {
    start <- .multilpa_validate_start(start, n_profiles, n_group_classes,
                                    ncol(x), variance_model, min_variance,
                                    covariance_model, n_categories, min_probability,
                                    categorical, encoded$levels)
  }
  # A replicate of a fit with replicate weights starts from that fit's
  # estimates, once (R/replicate-weights.R).
  if (is.null(start)) {
    start <- .multilpa_replicate_start(
      vars, n_profiles, n_group_classes, !is.null(.factor_structure),
      eligible = length(c(ordinal, count, censored, positive, proportion)) == 0L &&
        length(direct_effects) == 0L && !isTRUE(noise) && !known && length(fixed) == 0L,
      validate = \(values) .multilpa_validate_start(
        values, n_profiles, n_group_classes, ncol(x), variance_model, min_variance,
        covariance_model, n_categories, min_probability, categorical, encoded$levels))
    if (!is.null(start)) n_starts <- 1L
  }
  .latents_local_seed(seed)
  # Center to reduce cancellation in weighted means when indicators have large
  # offsets. This is a translation, with no density Jacobian or scale change.
  centers <- .multilpa_initialization_center(x, sampling_weights[group_index])
  x <- sweep(x, 2L, centers, "-")
  # A fixed or equal mean is stated in the data's units; the fit works in
  # the centred ones.
  if (!is.null(parameter_constraints)) parameter_constraints$centers <- centers
  # Direct effects are fitted on centred covariates too: an intercept and the
  # effect of a covariate far from zero are nearly collinear, which makes the
  # conditional M-steps crawl (4911 EM iterations for a covariate centred at
  # 41, against 21 at 1). The model is the same; the means are moved back to
  # a covariate value of zero after EM.
  fitting_extra <- .latents_center_direct(extra, x, sampling_weights[group_index])
  if (any(!is.finite(x[!is.na(x)]^2))) {
    stop(errorCondition(
      "Indicator scales overflow squared residuals; rescale the data.",
      class = "latents_bad_data", call = NULL))
  }
  if (!is.null(start)) start$means <- sweep(start$means, 2L, centers, "-")
  held <- .multilpa_held_parameters(start, fixed, covariance_model)
  # The prior is resolved on the indicators the EM sees, so its default mean is
  # their (centred) column means and a supplied mean moves with the centring.
  prior_parameters <- if (is.null(prior)) NULL else if (.latents_is_bayes(prior)) {
    .latents_bayes_hyper(prior, x, codes, n_categories, n_profiles, structure)
  } else {
    if (anyNA(x)) {
      stop(errorCondition(paste(
        "`prior` is defined for complete indicators, as in mclust; these have",
        "missing values. Drop `prior`, or use complete rows."),
        class = "latents_unsupported_prior", call = NULL))
    }
    .multilpa_prior_parameters(prior, x, n_profiles, structure, offset = centers)
  }
  # The noise component's density is the reciprocal of mclust's hypervolume of
  # the data, which a translation does not change.
  noise_log_density <- if (isTRUE(noise)) {
    if (anyNA(x)) {
      stop(errorCondition(paste(
        "A noise component is a uniform density over the complete indicator",
        "space, as in mclust; these indicators have missing values."),
        class = "latents_unsupported_noise", call = NULL))
    }
    -.multilpa_log_hypervolume(x)
  } else NULL
  # `max_iter = 0` performs no update, so a restart cannot improve on anything:
  # scoring extra random initializations and keeping the highest would return a
  # parameter set nobody supplied in place of the one the caller asked to have
  # evaluated. Evaluate-only with a `start` therefore uses that start alone, and
  # `get_results(fit, "starts")` shows the single start that was run.
  if (max_iter == 0L && !is.null(start)) n_starts <- 1L
  # Under emEM a pool is screened and the best `n_starts` are run to the end;
  # the pool's first `n_starts` starts are the kmeans search's own, drawn in
  # the same order, so emEM considers every start that search would run.
  screen <- .latents_search_screen(search, n_starts, n_screen, max_iter,
                                   supplied = !is.null(start),
                                   screen_iter = screen_iter)
  start_kind <- function(start_index) .latents_start_kind(start_index, n_starts)
  # A factor mixture model's last start begins from the latent profile model
  # of the same data and number of profiles (R/factor-mixture.R); under emEM
  # it always runs to the end.
  lpa_index <- if (!is.null(.factor_structure) && is.null(start) && !known &&
                   n_profiles > 1L && n_starts >= 2L) as.integer(n_starts)
  if (!is.null(lpa_index) && !is.null(screen)) {
    screen$protect <- c(screen$protect, lpa_index)
  }
  if (isTRUE(.factor_second_pool) && !is.null(.factor_structure) && is.null(start) &&
      !known && max_iter > 0L) {
    screen <- .latents_fmm_second_pool(screen, n_profiles)
  }
  # Each start runs to completion or is recorded as failed; the best is
  # chosen by the shared rule (see .latents_run_starts()).
  prepare <- function(start_index) {
    initial <- if (start_index == 1L && !is.null(start)) start else
      if (identical(start_index, lpa_index)) {
        .latents_fmm_lpa_start(data[unique(c(vars, weights))], vars, n_profiles,
                               structure, centers,
                               list(n_starts = n_starts, seed = seed, missing = missing,
                                    weights = weights, min_variance = min_variance))
      } else {
      # The first start is Ward's hierarchical clustering, deterministic
      # and good at profiles that differ in shape; the rest are k-means
      # from random centres, and in an emEM pool random partitions and
      # random centres after those.
      .multilpa_initialize(x, group_index, n_profiles,
                         if (known) 1L else n_group_classes,
                         variance_model, min_variance, start_index,
                         covariance_model, codes, n_categories, min_probability,
                         hierarchical = start_index == 1L, extra = fitting_extra,
                         kind = start_kind(start_index),
                         row_weights = sampling_weights[group_index])
    }
    # Part of a factor mixture's starts also vary the factor parameters,
    # which the others take from the partition (R/factor-mixture-starts.R).
    if (!is.null(.factor_structure) && is.null(start) && !known &&
        !identical(start_index, lpa_index) &&
        .latents_fmm_varies(start_index, n_profiles, screen)) {
      initial <- .latents_fmm_vary_start(initial, structure, min_variance, seed, start_index)
    }
    # Known classes start from one profile distribution for every class; the
    # first E-step already assigns each unit to its own.
    if (known) initial <- .latents_known_start(initial, .known_index)
    # Every restart begins from the held values, so a random start cannot
    # report a measurement solution that was neither estimated nor supplied.
    initial <- .multilpa_apply_held(initial, held)
    initial <- .latents_constrain_start(initial, response_constraints, min_probability)
    initial <- .latents_constrain_parameter_start(initial, parameter_constraints)
    initial <- .multilpa_project_start(initial, structure, nrow(x), min_variance)
    # A random start begins with a tenth of the mass on the noise component;
    # a supplied start with the proportion it supplied.
    if (!is.null(noise_log_density)) {
      initial <- .multilpa_add_noise(
        initial,
        if (start_index == 1L && !is.null(noise_start)) noise_start else 0.1,
        noise_log_density)
    }
    initial
  }
  initial <- .latents_prepare_starts(
    if (is.null(screen)) n_starts else screen$n_pool, prepare)
  # A factor mixture's starts are finished from their EM points by a
  # quasi-Newton search (R/factor-mixture-finish.R).
  factor_finish <- isTRUE(.factor_finish) && !is.null(.factor_structure)
  context <- as.list(environment())
  context[c("prepare", "start_kind", "initial")] <- NULL
  plan <- .lta_plan(context, initial, .multilpa_run_start, .multilpa_finalise,
    c("x", "group_index", "variance_model", "min_variance", "max_iter", "tol",
      "covariance_model", "codes", "n_categories", "min_probability", "held",
      "structure", "prior_parameters", "acceleration", "sampling_weights",
      "fitting_extra", "covariance_pattern", "response_constraints",
      "parameter_constraints", "factor_finish"),
    n_observed = .latents_observed_values(
      x, codes, .latents_extra_matrix(fitting_extra),
      row_weights = if (is.null(sampling_weights)) NULL else
        sampling_weights[group_index]))
  plan$interior <- if (exclude_boundary) .lta_bind_context(
    .multilpa_start_interior, list(min_variance = min_variance,
                                   parameter_constraints = parameter_constraints,
                                   extra = fitting_extra))
  plan$cores <- cores
  # The reported start of a factor mixture is taken to where its scores
  # vanish by Newton steps, in the parent (R/factor-mixture-finish.R).
  if (factor_finish) {
    plan$finish_best <- .lta_bind_context(
      .latents_fmm_finish_best,
      c(context[c("x", "group_index", "variance_model", "min_variance", "max_iter", "tol",
                "covariance_model", "codes", "held", "structure", "prior_parameters",
                "sampling_weights", "fitting_extra", "covariance_pattern",
                "response_constraints", "parameter_constraints", "factor_finish",
                "select_start")],
        list(interior = plan$interior, tie = plan$tie)))
  }
  # The translation the starting values were drawn on, so a caller that
  # supplies its own values (R/known-class.R) can put them on the same scale;
  # the known-class estimator also reads the prepared inputs.
  plan$centers <- centers
  if (known) plan$context <- context
  class(plan) <- "latents_multilpa_plan"
  report_structure <- FALSE
  plan
}

#' Warn when a discrete-indicator model has negative degrees of freedom
#'
#' A latent class model of complete categorical (and ordinal) indicators is a
#' model of their contingency table, which has `prod(categories) - 1` free
#' cell probabilities. With more free parameters than that, the degrees of
#' freedom are negative and the model is not identified: different class sizes
#' and response probabilities reproduce the same table. This
#' is a counting condition, necessary but not sufficient: a model with
#' non-negative degrees of freedom can still be locally unidentified. It is
#' judged only where the count is exact -- no continuous, count, censored or
#' direct-effect part, one group class, every row of positive weight complete
#' -- and leaves every other model as it was. A censored indicator is
#' continuous between its bounds, so a table of the discrete indicators does
#' not hold the data (review 2026-12-11).
#'
#' @param codes Categorical codes of the rows of positive weight, or `NULL`.
#' @param n_categories Categories per categorical indicator, or `NULL`.
#' @param extra Prepared ordinal and count indicators of the same rows, or
#'   `NULL`.
#' @param n_parameters The model's free parameters.
#' @return `NULL`, invisibly; raises a `latents_unidentified` warning when the
#'   degrees of freedom are negative.
#' @noRd
.multilpa_warn_negative_df <- function(codes, n_categories, extra, n_parameters) {
  ordinal <- extra$ordinal
  counted <- is.null(extra) ||
    ((ncol(extra$count) %||% 0L) == 0L && (ncol(extra$censored) %||% 0L) == 0L &&
       is.null(extra$positive) && is.null(extra$proportion) &&
       is.null(extra$direct) && is.null(extra$item_direct) &&
       is.null(extra$location_direct))
  # A half-observed pair row has an NA code, so it too makes the table
  # incomplete.
  if (!counted || (is.null(codes) && is.null(ordinal)) ||
      anyNA(codes) || anyNA(ordinal)) {
    return(invisible(NULL))
  }
  # In doubles: a product of many indicators' categories overflows an integer.
  cells <- prod(as.numeric(c(n_categories, extra$ordinal_categories)))
  degrees <- cells - 1 - n_parameters
  if (degrees >= 0) return(invisible(NULL))
  warning(warningCondition(sprintf(paste(
    "The model is not identified: it has %d free parameters, but its",
    "indicators' %s response patterns leave only %s free cell probabilities",
    "(%s degrees of freedom). Its class sizes and response probabilities are",
    "not determined by the data; fit fewer classes or use more indicators."),
    as.integer(n_parameters), format(cells, big.mark = ","),
    format(cells - 1, big.mark = ","), format(degrees)),
    class = "latents_unidentified", call = NULL))
  invisible(NULL)
}

#' `match.arg()` on a formal of the calling function
#'
#' Reads the choices from the caller's formals, as `match.arg(arg)` does, and
#' matches with `.latents_match_arg()`, so an invalid value raises
#' `latents_bad_argument` naming the argument and its choices where base
#' `match.arg()` raised an unclassed error about `'arg'` (review 2026-10-27,
#' CORE-7).
#' @param arg The argument, written as the bare name of a formal of the caller.
#' @return The matched choice, a single string.
#' @noRd
.latents_match_formal <- function(arg) {
  name <- deparse(substitute(arg))
  caller <- sys.function(sys.parent())
  choices <- eval(formals(caller)[[name]], envir = environment(caller))
  .latents_match_arg(arg, choices, name)
}

#' Check that the indicators and the group column exist and are distinct
#'
#' Each broken contract has its own message naming the columns concerned,
#' with the likely spelling of a misspelt one.
#' @param data The data frame.
#' @param vars The indicator names.
#' @param id The group column (a synthetic column for single-level fits).
#' @return `NULL`, invisibly, or `latents_bad_data`.
#' @noRd
.multilpa_check_columns <- function(data, vars, id) {
  refuse <- function(message) {
    stop(errorCondition(message, class = "latents_bad_data", call = NULL))
  }
  if (nrow(data) < 2L) {
    refuse(sprintf("`data` has %d %s; a fit needs at least two.", nrow(data),
                   if (nrow(data) == 1L) "row" else "rows"))
  }
  if (length(vars) < 1L || anyNA(vars)) refuse("`vars` must name at least one column, and no NA.")
  repeated <- unique(vars[duplicated(vars)])
  if (length(repeated) > 0L) {
    refuse(sprintf("`vars` lists %s more than once.", .latents_name_list(repeated)))
  }
  doubled <- unique(names(data)[duplicated(names(data))])
  if (length(doubled) > 0L) {
    refuse(sprintf("`data` has more than one column named %s.", .latents_name_list(doubled)))
  }
  absent <- setdiff(vars, names(data))
  if (length(absent) > 0L) {
    refuse(sprintf("`vars` names %s, which `data` does not have.%s",
                   .latents_name_list(absent), .latents_did_you_mean(absent, names(data))))
  }
  if (length(id) != 1L || is.na(id)) refuse("`id` must be a single column name.")
  if (id %in% vars) {
    refuse(sprintf("`id` (`%s`) is also listed in `vars`; the group column cannot be an indicator.",
                   id))
  }
  if (!id %in% names(data)) {
    refuse(sprintf("`id` names `%s`, which `data` does not have.%s", id,
                   .latents_did_you_mean(id, names(data))))
  }
  invisible(NULL)
}

#' Validate the scalar arguments of a fit
#' @return `NULL`, invisibly; raises on the first broken contract.
#' @noRd
.multilpa_check_arguments <- function(data, vars, id, n_profiles,
                                    n_group_classes, n_starts, max_iter, tol,
                                    min_variance, min_probability, seed,
                                    categorical) {
  .multilpa_check_columns(data, vars, id)
  counts <- list(n_profiles = n_profiles, n_group_classes = n_group_classes,
                 n_starts = n_starts)
  invisible(lapply(names(counts), function(field) {
    value <- counts[[field]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value != floor(value) || value > .Machine$integer.max) {
      stop(errorCondition(sprintf("%s must be a positive integer.", field),
                          class = "latents_bad_argument", call = NULL))
    }
  }))
  # max_iter = 0 evaluates the likelihood at the supplied start without moving.
  if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) ||
      max_iter < 0 || max_iter != floor(max_iter) ||
      max_iter > .Machine$integer.max) {
    stop(errorCondition("max_iter must be a nonnegative integer.",
                        class = "latents_bad_argument", call = NULL))
  }
  # `min_variance = NULL` is resolved from the indicators once they are
  # prepared (`.latents_resolve_min_variance()`).
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 ||
      (!is.null(min_variance) && (!is.numeric(min_variance) ||
        length(min_variance) != 1L || !is.finite(min_variance) ||
        min_variance <= 0))) {
    stop(errorCondition("tol and min_variance must be finite positive numbers.",
                        class = "latents_bad_argument", call = NULL))
  }
  .multilpa_check_seed(seed)
  if (anyDuplicated(categorical) || !all(categorical %in% vars)) {
    stop(errorCondition("`categorical` must name distinct indicators listed in `vars`.",
                        class = "latents_bad_categorical", call = NULL))
  }
  invisible(NULL)
}

#' Split indicators into Gaussian and categorical blocks
#'
#' Returns the continuous indicator matrix, which may have zero columns, and the
#' encoded categorical codes, which may be `NULL`. Every measurement-side
#' contract is checked here so the fitting path can assume clean input.
#'
#' The checks that ask whether an indicator carries information -- observed
#' at all, more than one value, two or more categories -- are made on the rows
#' of positive sampling weight only. A unit of weight zero is absent from the
#' fit (it is neither counted nor classified), so it must not be able to rescue
#' an indicator that is constant among the units that are: dropping those rows
#' and keeping them give the same refusal (review 2026-10-26, ML-2). The
#' checks that protect the arithmetic (finite values, numeric type) still see
#' every row.
#'
#' @param weights `NULL`, or the name of the sampling-weight column of `data`.
#' @return A list with `continuous`, `frame`, `x`, `encoded`, `codes` and
#'   `n_categories`.
#' @noRd
.multilpa_prepare_indicators <- function(data, vars, categorical, missing,
                                       min_probability, other = character(),
                                       weights = NULL) {
  continuous <- setdiff(vars, c(categorical, other))
  contributing <- .multilpa_contributing_rows(data, weights)
  encoded <- if (length(categorical) > 0L) {
    .multilpa_encode_categorical(data[, categorical, drop = FALSE],
                                 contributing = contributing)
  } else NULL
  .latents_warn_suspect_categorical(data[, categorical, drop = FALSE], encoded)
  codes <- encoded$codes
  n_categories <- encoded$n_categories
  if (!is.null(codes) && min_probability * max(n_categories) >= 1) {
    stop(errorCondition(sprintf(
      "`min_probability` of %g leaves no room for an indicator with %d categories.",
      min_probability, max(n_categories)),
      class = "latents_bad_categorical", call = NULL))
  }
  if (!is.null(codes)) {
    .latents_refuse_missing_values(codes[contributing, , drop = FALSE], missing)
  }
  frame <- data[, continuous, drop = FALSE]
  not_numeric <- names(frame)[!vapply(frame, function(value) {
    is.numeric(value) && is.null(dim(value))
  }, logical(1))]
  if (length(not_numeric) > 0L) {
    kinds <- vapply(frame[not_numeric], function(value) class(value)[[1L]], character(1))
    stop(errorCondition(sprintf(paste(
      "%s %s not numeric (%s). A continuous indicator must be a numeric vector;",
      "declare categorical ones in `categorical`, or fit them with lca() or multilca()."),
      .latents_name_list(not_numeric), if (length(not_numeric) == 1L) "is" else "are",
      paste(sprintf("%s: %s", not_numeric, kinds), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  x <- matrix(as.matrix(frame), nrow = nrow(data), ncol = length(continuous),
              dimnames = list(NULL, continuous))
  .latents_refuse_missing_values(x[contributing, , drop = FALSE], missing)
  carried <- x[contributing, , drop = FALSE]
  if (any(colSums(!is.na(carried)) == 0L)) {
    stop(errorCondition(
      "Every indicator needs an observed row with positive sampling weight.",
      class = "latents_bad_data", call = NULL))
  }
  # Constancy is decided exactly, from the range of the observed values, as
  # the centring checks decide it (see .multilpa_indicator_scales()).
  constant <- vapply(seq_len(ncol(carried)), function(column) {
    values <- carried[!is.na(carried[, column]), column]
    max(values) == min(values)
  }, logical(1))
  if (any(constant)) {
    stop(errorCondition(sprintf(paste(
      "Constant indicators cannot identify Gaussian profiles: %s takes one",
      "value in every row of positive weight."),
      paste(sprintf("`%s`", continuous[constant]), collapse = ", ")),
      class = "latents_bad_data", call = NULL))
  }
  list(continuous = continuous, frame = frame, x = x, encoded = encoded,
       codes = codes, n_categories = n_categories, other = other)
}

#' Which rows carry sampling weight
#'
#' The data checks of a fit judge the rows that enter the likelihood, and a row
#' of weight zero does not. The weights themselves are validated later, by
#' `.latents_sampling_weights()`; a column that would fail there (missing,
#' not numeric, negative, all zero) leaves every row in, so the data checks
#' behave as unweighted ones and that refusal is still the one reported.
#'
#' @param data The data frame of the fit.
#' @param weights `NULL`, or the name of the sampling-weight column.
#' @return A logical vector with one element per row of `data`.
#' @noRd
.multilpa_contributing_rows <- function(data, weights = NULL) {
  stopifnot("`data` must be a data frame" = is.data.frame(data))
  every <- rep(TRUE, nrow(data))
  if (is.null(weights)) return(every)
  # Either the name of the weight column, or (the covariate engine, which has
  # already resolved them) one weight per row.
  values <- if (is.numeric(weights) && length(weights) == nrow(data)) weights else {
    if (!is.character(weights) || length(weights) != 1L || is.na(weights) ||
        !weights %in% names(data)) return(every)
    data[[weights]]
  }
  if (!is.numeric(values) || !is.null(dim(values)) || anyNA(values) ||
      any(!is.finite(values)) || any(values < 0) || !any(values > 0)) {
    return(every)
  }
  values > 0
}

#' Index the observed groups in first-occurrence order
#' @return A list with `values`, `index`, `ids`, `n` and `sizes`.
#' @noRd
.multilpa_prepare_groups <- function(raw_groups) {
  if (!(is.character(raw_groups) || is.factor(raw_groups) || is.numeric(raw_groups)) ||
      !is.null(dim(raw_groups)) || anyNA(raw_groups) ||
      (is.numeric(raw_groups) && any(!is.finite(raw_groups)))) {
    stop(errorCondition(
      "group must contain nonmissing, finite numeric, factor, or character identifiers.",
      class = "latents_bad_data", call = NULL))
  }
  values <- unique(raw_groups)
  index <- match(raw_groups, values)
  ids <- make.unique(as.character(values))
  list(values = values, index = index, ids = ids, n = length(ids),
       sizes = tabulate(index, nbins = length(ids)))
}

#' Attach readable dimension names to the fitted parameters
#' @return The parameter list, with profiles, indicators and categories named.
#' @noRd
.multilpa_label_parameters <- function(parameters, profile_names, continuous,
                                     categorical, levels) {
  dimnames(parameters$means) <- dimnames(parameters$variances) <-
    list(profile_names, continuous)
  if (!is.null(parameters$covariances)) {
    dimnames(parameters$covariances) <- list(continuous, continuous, profile_names)
  }
  if (!is.null(parameters$response_probabilities)) {
    parameters$response_probabilities <- stats::setNames(
      lapply(seq_along(categorical), function(index) {
        block <- parameters$response_probabilities[[index]]
        dimnames(block) <- list(profile_names, levels[[categorical[index]]])
        block
      }), categorical)
  }
  parameters
}

#' Count the free parameters of a fitted model
#'
#' Mixing proportions contribute `(H - 1) + H (K - 1)`. Gaussian indicators add
#' means plus variances or covariances, shared or profile-specific. Categorical
#' measurement is always profile-specific, so `variance_model` has no
#' categorical analogue and never reduces that block.
#'
#' @return A single number of free parameters.
#' @noRd
.multilpa_count_parameters <- function(n_profiles, n_group_classes, n_continuous,
                                     n_categories, variance_model,
                                     covariance_model, structure = NULL) {
  covariance_parameters <- if (covariance_model == "full") {
    n_continuous * (n_continuous + 1) / 2
  } else n_continuous
  gaussian <- if (n_continuous == 0L) 0L else if (!is.null(structure)) {
    # The constrained structures divide a determinant-one shape out of a
    # volume, so their spread block is not `n_profiles` copies of anything.
    # A structure that ties the means together counts them itself.
    .latents_structure_mean_parameters(structure, n_profiles, n_continuous) +
      .multilpa_structure_parameters(structure, n_profiles, n_continuous)
  } else {
    n_profiles * n_continuous +
      if (variance_model == "varying") n_profiles * covariance_parameters else
        covariance_parameters
  }
  categorical <- if (is.null(n_categories)) 0L else
    .multilpa_categorical_parameters(n_profiles, n_categories)
  (n_group_classes - 1L) + n_group_classes * (n_profiles - 1L) +
    gaussian + categorical
}

#' The parameters of one profile's own Gaussian density
#'
#' Its free means plus what its spread adds to the model: every variance or
#' covariance when profiles vary, nothing when they share one, and the
#' profile's share of a constrained structure (the parameters one more
#' profile adds). Covariances held at zero by a pattern are excluded, as
#' are held means; held variances cannot collapse during this fit.
#'
#' @param n_continuous Number of continuous indicators.
#' @param variance_model,covariance_model,structure As in [multilpa()].
#' @param covariance_pattern The free covariance entries, or `NULL`.
#' @param fixed The expanded names of held measurement blocks.
#' @return A single number; `0` when there are no continuous indicators or
#'   the spread is shared by every profile or held fixed, so no profile has
#'   a free variance of its own to collapse.
#' @noRd
.latents_profile_parameters <- function(n_continuous, variance_model,
                                        covariance_model, structure = NULL,
                                        covariance_pattern = NULL,
                                        fixed = character()) {
  stopifnot(is.numeric(n_continuous), length(n_continuous) == 1L,
            is.finite(n_continuous), n_continuous >= 0,
            is.character(fixed), !anyNA(fixed),
            is.null(covariance_pattern) ||
              (is.matrix(covariance_pattern) && is.logical(covariance_pattern) &&
                 identical(dim(covariance_pattern), rep(as.integer(n_continuous), 2L))))
  if (n_continuous == 0L || any(c("variances", "measurement") %in% fixed)) return(0)
  own_spread <- if (!is.null(structure)) {
    .multilpa_structure_parameters(structure, 2L, n_continuous) -
      .multilpa_structure_parameters(structure, 1L, n_continuous)
  } else if (identical(variance_model, "varying")) {
    if (identical(covariance_model, "full")) n_continuous * (n_continuous + 1) / 2 else
      n_continuous
  } else 0
  if (own_spread == 0) return(0)
  if (!is.null(covariance_pattern)) {
    own_spread <- own_spread - .latents_pattern_zeros(covariance_pattern)
  }
  own_spread + if ("means" %in% fixed) 0L else
    .latents_structure_mean_parameters(structure, 2L, n_continuous) -
      .latents_structure_mean_parameters(structure, 1L, n_continuous)
}

#' Warn when a profile has fewer members than its own parameters
#'
#' This is a conservative membership-versus-parameter heuristic for profiles
#' with class-specific spread. It is not a rank or identification test:
#' positive soft memberships can yield full-rank covariance at arbitrarily
#' small total mass, and a larger profile can be nearly flat. Under sampling
#' weights the membership is normalized mass, not an independent sample count.
#' The estimate is unchanged; continuous covariance diagnostics are reported
#' separately without using a rejection threshold.
#'
#' @param effective_counts Effective membership of each profile.
#' @param n_parameters The output of `.latents_profile_parameters()`.
#' @param context Optional text identifying a separately estimated measurement
#'   block, such as `"at occasion 2"`.
#' @return The positions of the thin profiles, invisibly; a
#'   `latents_thin_profiles` warning when there are any.
#' @noRd
.latents_warn_thin_profiles <- function(effective_counts, n_parameters, context = NULL) {
  stopifnot(is.numeric(effective_counts), is.numeric(n_parameters),
            length(n_parameters) == 1L, is.finite(n_parameters), n_parameters >= 0,
            is.null(context) ||
              (is.character(context) && length(context) == 1L &&
                 !is.na(context) && nzchar(context)))
  thin <- which(effective_counts < n_parameters)
  if (n_parameters == 0 || length(effective_counts) < 2L || length(thin) == 0L) {
    return(invisible(integer()))
  }
  warning(warningCondition(sprintf(paste(
    "%s %s%s: %s Gaussian membership mass for %d free means and variances%s.",
    "This is a conservative diagnostic, not an identification test;",
    "inspect the Gaussian covariance diagnostics."),
    if (length(thin) == 1L) "Profile" else "Profiles",
    paste(thin, collapse = ", "),
    if (is.null(context)) "" else paste0(" ", context),
    paste(format(round(effective_counts[thin], 1), nsmall = 1), collapse = ", "),
    as.integer(n_parameters), if (length(thin) == 1L) "" else " each"),
    class = "latents_thin_profiles", call = NULL))
  invisible(thin)
}

#' Hand a covariate request to the covariate estimator
#'
#' `multilpa()` is one verb over one model, and membership covariates are part
#' of that model rather than a different one, so they are arguments and not a
#' separate entry point. Two of `multilpa()`'s own arguments have no meaning
#' on this path: the covariate likelihood has no starting-value contract of
#' the shape the covariate-free EM uses, and no held-measurement machinery.
#' Each is refused by name instead of being accepted and ignored, which would
#' return a fit that is not the one asked for. `missing = "fiml"` is supported:
#' the measurement density is the covariate-free model's observed-data one.
#'
#' @param data,vars,id,n_profiles,n_group_classes As in [multilpa()].
#' @param profile_covariates,group_covariates The requested predictors.
#' @param variance_model,n_starts,max_iter,tol,min_variance As in [multilpa()].
#' @param seed,time,covariance_model,categorical,min_probability As in
#'   [multilpa()].
#' @param missing,profile_slopes As in [multilpa()].
#' @param start,fixed Refused when they are anything but their default.
#' @param boundary As in [multilpa()].
#' @param call The user's call, recorded on the result.
#' @return An object of class `multilpa_covariates`.
#' @noRd
.multilpa_covariate_model <- function(data, vars, id, n_profiles,
                                      n_group_classes, profile_covariates,
                                      group_covariates, variance_model,
                                      n_starts, max_iter, tol, min_variance,
                                      seed, start, missing,
                                      profile_slopes = "shared", covariance_model,
                                      structure = NULL,
                                      categorical, min_probability, time,
                                      fixed, select_start = "likelihood",
                                      boundary = "allow",
                                      call, weights = NULL, ordinal = character(),
                                      count = character(), count_model = "poisson",
                                      count_dispersion = "varying",
                                      censored = character(), censoring = character(),
                                      ordinal_model = "adjacent", link = "logit",
                                      centering = "none", scaling = "none",
                                      drop_empty = TRUE, search = "kmeans",
                                      n_screen = NULL, screen_iter = NULL,
                                      direct_effects = character(),
                                      constraints = NULL) {
  .multilpa_fit_covariates(
    data = data, vars = vars, id = id, n_profiles = n_profiles,
    n_group_classes = n_group_classes,
    profile_covariates = profile_covariates,
    group_covariates = group_covariates, variance_model = variance_model,
    n_starts = n_starts, max_iter = max_iter, tol = tol,
    min_variance = min_variance, seed = seed, time = time,
    covariance_model = covariance_model, structure = structure,
    start = start, fixed = fixed, categorical = categorical,
    min_probability = min_probability, missing = missing,
    profile_slopes = profile_slopes, select_start = select_start,
    boundary = boundary, call = call,
    weights = weights, ordinal = ordinal, count = count,
    count_model = count_model, count_dispersion = count_dispersion,
    censored = censored, censoring = censoring,
    ordinal_model = ordinal_model, link = link,
    centering = centering, scaling = scaling, drop_empty = drop_empty,
    search = search, n_screen = n_screen, screen_iter = screen_iter,
    direct_effects = direct_effects, constraints = constraints)
}

#' One k-means run for a random start
#'
#' Lloyd's algorithm warns "empty cluster" when a start's random centres leave
#' a cluster without members. That start then fails or converges like any
#' other, and the fit reports failed starts itself ("k of n starts failed"),
#' so base R's warning is muffled here rather than repeated to the caller.
#' @param x Numeric matrix to cluster.
#' @param centers Number of clusters.
#' @return The `stats::kmeans()` result.
#' @noRd
.multilpa_start_kmeans <- function(x, centers) {
  withCallingHandlers(
    stats::kmeans(x, centers = centers, iter.max = 100L, algorithm = "Lloyd"),
    warning = function(condition) {
      # Lloyd's k-means warns when it stops at `iter.max` and also sets
      # `ifault` to 2, which the caller turns into a failed start that the
      # starts table records; the bare warning would only repeat it, worded as
      # though the model had not converged.
      message <- conditionMessage(condition)
      if (startsWith(message, "empty cluster") ||
          startsWith(message, "did not converge in")) {
        invokeRestart("muffleWarning")
      }
    })
}

#' Options for two-level latent profile models
#'
#' @description
#' These options control how [multilpa()] fits two-level latent profile models
#' when your data mix discrete and continuous measures, sampling weights, or
#' regularization needs. A researcher might use them to group students within
#' schools using survey ratings, test scores, and counts of absences. Each
#' option group shapes a different part of the model, from indicator
#' distributions to noise components.
#'
#' @section When to use it:
#' Use these options when a standard single-level latent profile model cannot
#' reflect nested data, mixed measurement scales, or survey design. They fit
#' questions about how individuals cluster within groups and how group-level
#' structure relates to individual profiles. Compared with a simpler model that
#' assumes one flat set of continuous profiles, these options let you separate
#' within-group and between-group variation, handle non-Gaussian indicators,
#' and account for sampling weights or prior constraints.
#'
#' @section How to ask for it:
#' Pass the relevant arguments to [multilpa()].
#'
#' * `categorical`, `ordinal`, `count`, `local_dependence`, and
#'   `direct_effects`: Set up the discrete indicators, the local-dependence
#'   pairs, and the direct effects.
#' * `centering` and `scaling`: Center and scale the continuous indicators
#'   before fitting, with `"person"` for each group's own values or `"grand"`
#'   for the whole sample.
#' * `weights`: Names the sampling weights, with which a pseudo log-likelihood
#'   is maximized.
#' * `family`: Switches to one of the group-class-only families (`"additive"`,
#'   `"dispersion"`, `"additive_dispersion"`) or cross-level families
#'   (`"restricted_cross_level"`, `"full_cross_level"`).
#' * `prior` and `noise`: Add a prior or a noise component when the model
#'   allows them.
#'
#' @section Reading the result:
#' The tables `"ordinal"`, `"count_means"`, `"local_dependence"`, and
#' `"direct_effects"` of [get_results()] hold the estimates of the indicator
#' options. Estimates, likelihoods, and criteria are on the fitted scale, after
#' any centering and scaling. In a noise fit, noise appears as profile `0` in
#' the classifications.
#'
#' @section Requirements:
#' The data must supply continuous indicators for the group-class-only families
#' and for prior or noise options. Person centering requires more than one
#' observation per group on every indicator, and person scaling also requires
#' within-group variation. Cross-level families do not accept `missing` and
#' require complete ratings, and direct effects on continuous indicators
#' require complete covariates. Several combinations forbid starting values,
#' fixed parameters, covariates, priors, noise components, or weights, as
#' detailed below.
#'
#' @section Technical details:
#' ## The model
#'
#' Continuous indicators follow a Gaussian distribution within profiles.
#' Categorical, ordinal, and count indicators are independent of each other and
#' of continuous indicators given the profile. Ordinal and count indicators
#' work with full-information maximum likelihood, weights, two-level fits,
#' covariates, inference, `predict()`, and [lta()]. They do not work with
#' starting values, fixed parameters, priors, noise components, or the other
#' model families.
#'
#' A categorical local-dependence pair combines into one indicator over the
#' category combinations. An unobserved combination rests on the
#' `min_probability` floor and still counts as a parameter. A continuous
#' local-dependence pair cannot be combined with `covariance_model`, `model`,
#' `volume`, `shape`, `orientation`, `time`, a prior, noise, held variances, or
#' covariates.
#'
#' Direct effects on continuous indicators require complete covariates and a
#' diagonal covariance matrix. When every effect varies by class and every
#' continuous indicator has the same covariates, the other covariance
#' structures are possible too, except factor-analytic ones. Direct effects on
#' continuous indicators cannot be combined with membership covariates,
#' continuous pairs, time, prior, noise, fixed parameters, starting values,
#' centering, or scaling. On binary or nominal categorical indicators, direct
#' effects combine with membership covariates and shift logits; [lca()]
#' describes that model under *Direct effects on categorical indicators*. Their
#' tables are named under Reading the result.
#'
#' Centering and scaling run before fitting and are stored on the fit. As a
#' result, [get_results()] returns the supplied data, and `predict()` applies
#' the same transformation to new units. Estimates, likelihoods, and criteria
#' stay on the fitted scale, so comparisons require identical centering and
#' scaling. Grand scaling changes only the units under structures unchanged by
#' rescaling each indicator (`EEI`, `VEI`, `EVI`, `VVI`, `EEE`, `VEE`, `EVV`,
#' `VVV`), and changes the solution under other structures. Person centering
#' rejects indicators with only one observation even when other groups repeat.
#' Person scaling flags groups with exactly two observations as uninformative.
#' Grand offsets and scales incorporate sampling weights when provided. Grand
#' scaling divides by the population standard deviation using observed weights
#' in the denominator, whereas person scaling uses the within-group sample
#' standard deviation.
#'
#' Estimation maximizes the pseudo log-likelihood `sum(w_j * log(L_j))`, with
#' weights scaled to sum to the count of units with positive weight as in
#' Mplus. Integer weights therefore act as repeated units. A unit with zero
#' weight alters nothing, enters no statistic, and remains in the assignment
#' tables with its posterior. Weights work with every family, covariates,
#' categorical indicators, and full-information maximum likelihood. They cannot
#' be used with [bootstrap_lrt()], [three_step()], [r3step()], priors, or noise
#' components.
#'
#' Three group-class-only families draw a Gaussian intercept per indicator for
#' each group from its class distribution, with members varying around that
#' intercept. The additive family uses one within-group variance per indicator.
#' These families accept only `data`, `vars`, `id`, `n_group_classes`,
#' `between_variance`, `n_starts`, `max_iter`, `tol`, `min_variance`, `seed`,
#' `weights`, `search`, `n_screen`, `screen_iter`, and `missing`. They return a
#' fit supporting `summary()`, `plot()`, Wald inference, [enumerate_classes()]
#' by family, and [bootstrap_lrt()] across group-class counts. With
#' `missing = "fiml"`, a missing rating drops out of its group's terms for that
#' indicator, which is the observed-data likelihood under missing at random,
#' and the samples of [bootstrap_lrt()] keep the data's missing ratings. These
#' families are experimental and lack bootstrap inference, covariates, and
#' discrete indicators.
#'
#' Two cross-level families treat group indicator means as between-level
#' indicators of the class, and the restricted family estimates both levels
#' separately. They accept the same arguments except `missing`, plus
#' `n_profiles` and `variance_model`. Likelihoods are comparable only across
#' cross-level fits on the same data because ratings enter both directly and
#' through group means, favoring group classes and full forms even without
#' group structure. The criteria therefore do not choose the number of group
#' classes or the form, and a fit with group classes gives a warning that says
#' so.
#'
#' Priors are available for `EII`, `VII`, `EEI`, `VEI`, `EVI`, `VVI`, `EEE`,
#' `EEV`, `VEV`, and `VVV` with complete continuous indicators and without
#' fixed parameters or covariates; mixing proportions have no prior.
#' Likelihoods and criteria are unpenalized values at the posterior mode, as in
#' `mclust`. Noise components are available for complete continuous indicators
#' with one group class under any structure, with or without priors, and
#' without fixed parameters or covariates. Their density is `1 / V` using
#' `mclust`'s `hypvol()`, adding two parameters. In classifications, noise
#' appears as profile `0` (`subject_profiles` is `0`, assignment tables include
#' `posterior_noise`, and posterior and profile-probability tables include
#' profile-0 rows), while measurement tables cover Gaussian profiles only.
#'
#' ## Starting values
#'
#' Supplied starting values for noise fits include `noise_probability`.
#' Starting values cannot be used with ordinal or count indicators, or with
#' direct effects on continuous indicators.
#'
#' ## Standard errors
#'
#' With `weights`, standard errors use sandwich estimation
#' (`vcov_type = "robust"`), and the bootstrap resamples units with their
#' weights. The group-class-only families support Wald inference and lack
#' bootstrap inference. Cross-level families provide no standard errors. For
#' priors, Wald inference is undefined, and the bootstrap refits each resample
#' with the same prior. Inference, three-step methods, [bootstrap_lrt()],
#' [starting_values()], [fit_staged()], bivariate residuals, and posterior
#' plots are unavailable for noise fits.
#'
#' @return
#' Nothing; this page documents [multilpa()].
#' @seealso
#' [multilpa()]
#' @name multilpa-options
NULL
