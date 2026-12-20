# Wald inference for latent transition models.
#
# A transition model is the cross-sectional measurement model with a different
# dependence structure over a group's occasions: group-class shares, an initial
# profile distribution per group class and a transition matrix per group
# class. By the Fisher identity the observed-data score is the expected
# complete-data score, so every block's score is an expected count from the
# forward-backward pass minus the count its fitted probabilities imply. The
# measurement blocks score exactly as in multilpa(), weighted by the sequence
# posteriors, and are computed by the same helpers through a measurement view
# of the fit. The observed information is the numerical Jacobian of the
# analytic score, as for every other fit in the package.

#' A `multilpa`-shaped view of a transition fit's measurement model
#'
#' The coefficient encoders, the delta-method Jacobian and the full-covariance
#' group scores of the cross-sectional model read only measurement fields, the
#' group-class shares and the grouping. This view carries exactly those, so
#' the transition path uses the same code rather than a copy of it. Its
#' `profile_probabilities` are the fitted initial distribution, present only
#' because the cross-sectional encoder lays out a block of that shape; the
#' transition path discards that block.
#'
#' @param x A `multilpa_transitions` fit.
#' @param centers Column centres to take off the means, or `NULL`.
#' @return A list of class `multilpa`.
#' @noRd
.multilpa_transition_view <- function(x, centers = NULL) {
  stopifnot(inherits(x, "multilpa_transitions"))
  means <- x$means
  if (!is.null(centers) && ncol(means) > 0L) means <- sweep(means, 2L, centers, "-")
  structure(list(
    means = means, variances = x$variances, covariances = x$covariances,
    response_probabilities = x$response_probabilities,
    profile_probabilities = x$initial_probabilities,
    group_probabilities = x$group_probabilities,
    n_profiles = x$n_profiles, n_group_classes = x$n_group_classes,
    n_groups = x$n_groups, group_index = x$group_index, group_ids = x$group_ids,
    vars = x$vars, continuous = x$continuous, categorical = x$categorical,
    variance_model = x$variance_model, covariance_model = x$covariance_model,
    min_probability = x$min_probability,
    # Known classes (R/known-class-lta.R): the mask fixing each unit's class.
    group_log_density = x$group_log_density), class = "multilpa")
}

#' Which cross-sectional coordinates the transition model shares
#'
#' Everything but the profile block, which the transition model replaces with
#' its initial and transition logits.
#' @param view A view from `.multilpa_transition_view()`.
#' @param scale `"natural"` or `"unconstrained"`.
#' @return A list of integer positions: `measurement`, `profile`, `group`.
#' @noRd
.multilpa_transition_shared_blocks <- function(view, scale) {
  widths <- .multilpa_coordinate_widths(view, scale)
  n_measurement <- sum(widths[c("means", "variances", "response_probabilities")])
  list(measurement = seq_len(n_measurement),
       profile = n_measurement + seq_len(widths[["profile"]]),
       group = n_measurement + widths[["profile"]] + seq_len(widths[["group"]]))
}

#' Encode a transition fit as one parameter vector
#'
#' Measurement, then group-class shares, then each group class's initial
#' distribution, then each group class's transition matrix row by row (from
#' profile, then to profile). On the unconstrained scale every distribution is
#' a baseline-category logit against its last profile.
#'
#' @param x A `multilpa_transitions` fit.
#' @param scale `"natural"` or `"unconstrained"`.
#' @param centers Column centres taken off the means, or `NULL`.
#' @return A named numeric vector; names in the internal `kind[index,...]`
#'   grammar.
#' @noRd
.multilpa_transition_encode <- function(x, scale, centers = NULL) {
  view <- .multilpa_transition_view(x, centers)
  raw <- .multilpa_coefficients_raw(view, scale)
  blocks <- .multilpa_transition_shared_blocks(view, scale)
  n_profiles <- x$n_profiles
  n_types <- x$n_group_classes
  natural <- identical(scale, "natural")
  kept <- if (natural) seq_len(n_profiles) else seq_len(n_profiles - 1L)
  contrast <- function(probabilities) {
    if (natural) probabilities[kept] else
      log(probabilities[kept]) - log(probabilities[n_profiles])
  }
  initial <- unlist(lapply(seq_len(n_types), function(type) {
    stats::setNames(contrast(x$initial_probabilities[type, ]),
                    sprintf("%s[%d,%d]", if (natural) "initial_probability" else
                      "initial_logit", type, kept))
  }))
  transition <- unlist(lapply(seq_len(n_types), function(type) {
    unlist(lapply(seq_len(n_profiles), function(from) {
      stats::setNames(
        contrast(x$transition_probabilities[from, , type]),
        sprintf("%s[%d,%d,%d]", if (natural) "transition_probability" else
          "transition_logit", type, from, kept))
    }))
  }))
  c(raw[c(blocks$measurement, blocks$group)], initial, transition)
}

#' Decode a transition parameter vector into the parameters the E-step reads
#' @param theta Unconstrained vector in `.multilpa_transition_encode()` order.
#' @param view The measurement view the vector was encoded from.
#' @param n_measurement,n_group Widths of the measurement and group blocks.
#' @return A parameter list for `.multilpa_transition_expectation()`.
#' @noRd
.multilpa_transition_decode <- function(theta, view, n_measurement, n_group) {
  n_profiles <- view$n_profiles
  n_types <- view$n_group_classes
  n_free <- n_profiles - 1L
  measurement <- theta[seq_len(n_measurement)]
  group <- theta[n_measurement + seq_len(n_group)]
  initial <- theta[n_measurement + n_group + seq_len(n_types * n_free)]
  transition <- theta[n_measurement + n_group + n_types * n_free +
                        seq_len(n_types * n_profiles * n_free)]
  ## The cross-sectional decoder rebuilds the measurement and the group shares;
  ## the profile block it expects is filled with zeros and discarded.
  parameters <- .multilpa_decode(c(measurement, numeric(n_types * n_free), group),
                                 view)
  parameters$profile_probabilities <- NULL
  parameters$group_log_density <- view$group_log_density
  softmax <- function(logits) {
    full <- c(logits, 0)
    exp(full - .multilpa_log_sum_exp(matrix(full, 1L)))
  }
  parameters$initial_probabilities <- t(matrix(vapply(seq_len(n_types), function(type) {
    softmax(initial[(type - 1L) * n_free + seq_len(n_free)])
  }, numeric(n_profiles)), n_profiles, n_types))
  parameters$transition_probabilities <- array(vapply(seq_len(n_types), function(type) {
    rows <- vapply(seq_len(n_profiles), function(from) {
      at <- ((type - 1L) * n_profiles + from - 1L) * n_free
      softmax(transition[at + seq_len(n_free)])
    }, numeric(n_profiles))
    t(rows)
  }, numeric(n_profiles * n_profiles)), c(n_profiles, n_profiles, n_types))
  parameters
}

#' Per-group scores of a transition model's observed-data log likelihood
#'
#' @param theta Unconstrained vector in `.multilpa_transition_encode()` order.
#' @param x Centred continuous indicator matrix, `NA` where unobserved.
#' @param layout The sequence layout.
#' @param view The measurement view.
#' @param widths Named widths `measurement` and `group`.
#' @param codes Categorical codes, or `NULL`.
#' @return A groups-by-parameters matrix whose column sums are the gradient of
#'   the log likelihood.
#' @noRd
.multilpa_transition_group_scores <- function(theta, x, layout, view, widths,
                                              codes = NULL) {
  parameters <- .multilpa_transition_decode(theta, view, widths[["measurement"]],
                                            widths[["group"]])
  expectation <- .multilpa_transition_expectation(x, layout, parameters, codes)
  n_profiles <- view$n_profiles
  n_types <- view$n_group_classes
  group_index <- view$group_index
  ## Measurement: the cross-sectional scores, weighted by the sequence
  ## posteriors of each observation.
  measurement <- if (identical(view$covariance_model, "full")) {
    .multilpa_full_measurement_group_score(parameters, expectation, view)
  } else {
    observed <- !is.na(x)
    blocks <- lapply(seq_len(n_profiles), function(profile) {
      residuals <- sweep(x, 2L, parameters$means[profile, ], "-")
      residuals[!observed] <- 0
      weights <- expectation$subject_posteriors[, profile]
      list(means = rowsum(sweep(residuals, 2L, parameters$variances[profile, ], "/") *
                            weights, group_index, reorder = FALSE),
           variances = rowsum(0.5 * (sweep(residuals^2, 2L,
             parameters$variances[profile, ], "/") - observed) * weights,
             group_index, reorder = FALSE))
    })
    list(means = do.call(cbind, lapply(blocks, `[[`, "means")),
         covariances = if (identical(view$variance_model, "equal")) {
           Reduce(`+`, lapply(blocks, `[[`, "variances"))
         } else do.call(cbind, lapply(blocks, `[[`, "variances")))
  }
  response <- .multilpa_response_scores(codes, expectation$subject_posteriors,
                                        parameters$response_probabilities,
                                        group_index)
  group <- sweep(expectation$group_posteriors, 2L, parameters$group_probabilities,
                 "-")[, seq_len(n_types - 1L), drop = FALSE]
  counts <- .multilpa_transition_group_counts(x, layout, parameters, codes,
                                              expectation$group_posteriors)
  free <- seq_len(n_profiles - 1L)
  initial <- do.call(cbind, lapply(seq_len(n_types), function(type) {
    first <- counts$initial[[type]]
    (first - outer(rowSums(first), parameters$initial_probabilities[type, ]))[
      , free, drop = FALSE]
  }))
  transition <- do.call(cbind, lapply(seq_len(n_types), function(type) {
    pairs <- counts$transition[[type]]
    do.call(cbind, lapply(seq_len(n_profiles), function(from) {
      ## Columns of `pairs` are laid out as the transition matrix is,
      ## column-major: from profile `from` to profile `to` is column
      ## (to - 1) * K + from.
      moves <- pairs[, (seq_len(n_profiles) - 1L) * n_profiles + from, drop = FALSE]
      (moves - outer(rowSums(moves),
                     parameters$transition_probabilities[from, , type]))[
        , free, drop = FALSE]
    }))
  }))
  cbind(measurement$means, measurement$covariances, response, group, initial,
        transition)
}

#' Expected first-occasion and move counts, one row per group
#'
#' The per-group terms that `.multilpa_sequence_moments()` sums over groups,
#' kept apart because the sandwich estimators need each group's own score.
#'
#' @param x Centred continuous indicator matrix.
#' @param layout The sequence layout.
#' @param parameters Decoded parameters.
#' @param codes Categorical codes, or `NULL`.
#' @param group_posteriors Groups-by-group-classes posteriors.
#' @return A list with `initial` (per group class, groups-by-profiles) and
#'   `transition` (per group class, groups-by-profile-pairs, column-major as
#'   the transition matrix).
#' @noRd
.multilpa_transition_group_counts <- function(x, layout, parameters, codes,
                                              group_posteriors) {
  n_profiles <- nrow(parameters$means)
  n_groups <- nrow(layout$slot)
  log_density <- if (ncol(x) > 0L) {
    .multilpa_gaussian_moments(x, parameters)$log_density
  } else matrix(0, nrow(x), n_profiles)
  if (!is.null(codes)) {
    log_density <- log_density +
      .multilpa_categorical_log_density(codes, parameters$response_probabilities)
  }
  emission <- .multilpa_sequence_emission(log_density, layout)$log_density
  origin <- rep(seq_len(n_profiles), times = n_profiles)
  destination <- rep(seq_len(n_profiles), each = n_profiles)
  per_type <- lapply(seq_len(ncol(group_posteriors)), function(type) {
    transition <- matrix(parameters$transition_probabilities[, , type],
                         n_profiles, n_profiles)
    pass <- .multilpa_forward_backward(emission, layout,
                                       parameters$initial_probabilities[type, ],
                                       transition)
    weights <- group_posteriors[, type]
    initial <- exp(pass$alpha[[1L]] + pass$beta[[1L]] - pass$log_scaled) * weights
    log_transition <- rep(log(transition), each = n_groups)
    moves <- if (layout$n_occasions < 2L) {
      matrix(0, n_groups, n_profiles * n_profiles)
    } else Reduce(`+`, lapply(seq_len(layout$n_occasions)[-1L], function(occasion) {
      active <- weights * layout$within[, occasion]
      log_from <- pass$alpha[[occasion - 1L]] - pass$log_scaled
      log_to <- pass$beta[[occasion]] + emission[[occasion]]
      joint <- log_from[, origin, drop = FALSE] + log_to[, destination, drop = FALSE] +
        log_transition
      active * exp(joint)
    }))
    list(initial = initial, transition = moves)
  })
  list(initial = lapply(per_type, `[[`, "initial"),
       transition = lapply(per_type, `[[`, "transition"))
}

#' Delta-method Jacobian from a transition fit's logits to its probabilities
#' @param x A `multilpa_transitions` fit.
#' @param view Its measurement view.
#' @return A natural-by-unconstrained matrix.
#' @noRd
.multilpa_transition_jacobian <- function(x, view) {
  natural_blocks <- .multilpa_transition_shared_blocks(view, "natural")
  free_blocks <- .multilpa_transition_shared_blocks(view, "unconstrained")
  shared <- .multilpa_inference_jacobian(view)[
    c(natural_blocks$measurement, natural_blocks$group),
    c(free_blocks$measurement, free_blocks$group), drop = FALSE]
  n_profiles <- x$n_profiles
  n_types <- x$n_group_classes
  distributions <- c(
    lapply(seq_len(n_types), function(type) x$initial_probabilities[type, ]),
    unlist(lapply(seq_len(n_types), function(type) {
      lapply(seq_len(n_profiles), function(from) {
        x$transition_probabilities[from, , type]
      })
    }), recursive = FALSE))
  ## Each distribution is its own simplex, with the derivative diag(p) - p p'
  ## restricted to the free (non-reference) logits.
  blocks <- lapply(distributions, .inference_simplex_jacobian, reference = "last")
  sequence_block <- matrix(0, n_profiles * length(blocks),
                           (n_profiles - 1L) * length(blocks))
  invisible(lapply(seq_along(blocks), function(index) {
    rows <- (index - 1L) * n_profiles + seq_len(n_profiles)
    columns <- (index - 1L) * (n_profiles - 1L) + seq_len(n_profiles - 1L)
    sequence_block[rows, columns] <<- blocks[[index]]
  }))
  top <- cbind(shared, matrix(0, nrow(shared), ncol(sequence_block)))
  bottom <- cbind(matrix(0, nrow(sequence_block), ncol(shared)), sequence_block)
  rbind(top, bottom)
}

#' Tidy labels for a transition fit's coefficients
#' @param names Internal names from `.multilpa_transition_encode()`.
#' @param view The measurement view.
#' @return A data frame with `level`, `outcome`, `term` and `parameter`.
#' @noRd
.multilpa_transition_labels <- function(names, view) {
  prefix <- sub("\\[.*$", "", names)
  sequence <- prefix %in% c("initial_probability", "initial_logit",
                            "transition_probability", "transition_logit")
  labels <- data.frame(level = character(length(names)),
                       outcome = character(length(names)),
                       term = character(length(names)),
                       parameter = character(length(names)),
                       stringsAsFactors = FALSE)
  if (any(!sequence)) {
    labels[!sequence, ] <- .multilpa_tidy_labels(names[!sequence], view)[
      c("level", "outcome", "term", "parameter")]
  }
  if (any(sequence)) {
    inside <- strsplit(sub("^[^\\[]*\\[", "", sub("\\]$", "", names[sequence])),
                       ",", fixed = TRUE)
    type <- vapply(inside, `[[`, character(1), 1L)
    initial <- prefix[sequence] %in% c("initial_probability", "initial_logit")
    to <- vapply(inside, function(part) part[[length(part)]], character(1))
    from <- vapply(inside, function(part) if (length(part) == 3L) part[[2L]] else
      NA_character_, character(1))
    ## The decomposition coef() already uses for these parameters: the profile
    ## moved to (or started in) is the outcome, the group class and, for a
    ## move, the profile moved from are the term.
    labels$level[sequence] <- "profile"
    labels$outcome[sequence] <- paste0("profile_", to)
    labels$term[sequence] <- ifelse(initial, paste0("group_class_", type),
                                    paste0("group_class_", type, ":profile_", from))
    labels$parameter[sequence] <- prefix[sequence]
  }
  labels
}

#' @noRd
#' @export
parameter_inference.multilpa_transitions <-function(x, data = NULL, level = 0.95,
                                                     step = 1e-4,
                                                     vcov_type = c("observed", "robust", "opg"),
                                                     adjust = .multilpa_p_adjust_methods,
                                                     method = c("wald", "bootstrap"),
                                                     iter = 199L, n_starts = 10L,
                                                     max_iter = 5000L, tol = 1e-10,
                                                     seed = NULL,
                                                     boundary = c("error", "fix")) {
  stopifnot(inherits(x, "multilpa_transitions"))
  # Classed, as parameter_inference() on a profile fit classes the same
  # mistakes (review 2026-10-27, INF-6); a bare stopifnot() left them unclassed.
  .latents_require(
    "`level` must be a single number in (0, 1)" =
      is.numeric(level) && length(level) == 1L && is.finite(level) &&
      level > 0 && level < 1)
  # Under "fix" the probabilities on their bound are held there and the rest is
  # inferred conditionally on them, as for profile fits; their rows leave the
  # table and are named in the `fixed_at_bound` attribute.
  boundary <- .latents_match_formal(boundary)
  adjust <- .latents_match_formal(adjust)
  if (identical(.latents_match_formal(method), "bootstrap")) {
    .latents_refuse_design_bootstrap(x)
    return(.lta_bootstrap_dispatch(x, data, level, iter, n_starts, max_iter, tol,
                                   seed, adjust))
  }
  vcov_type <- .latents_design_vcov(x, .latents_match_formal(vcov_type), missing(vcov_type))
  inference <- .multilpa_transition_covariance(x, data, step, vcov_type, boundary)
  estimates <- .multilpa_transition_encode(x, "natural")
  # A probability `constraints` fixes or determines is a constant of the
  # model: it leaves the table, named in the `fixed_by_constraints` attribute.
  kept <- !names(estimates) %in% c(inference$held$natural, inference$fixed)
  estimates <- estimates[kept]
  covariance <- inference$covariance[kept, kept, drop = FALSE]
  standard_errors <- sqrt(pmax(diag(covariance), 0))
  critical <- .inference_critical(level, "upper")
  statistic <- unname(estimates / standard_errors)
  labels <- .multilpa_transition_labels(names(estimates), inference$view)
  result <- data.frame(
    labels, estimate = unname(estimates), standard_error = unname(standard_errors),
    statistic = statistic, p_value = 2 * stats::pnorm(-abs(statistic)),
    conf_low = unname(estimates - critical * standard_errors),
    conf_high = unname(estimates + critical * standard_errors),
    row.names = NULL, stringsAsFactors = FALSE)
  continuous <- .multilpa_continuous_names(x)
  bounds <- .multilpa_wald_bounds(
    result$estimate, result$standard_error,
    .multilpa_interval_kind(result$parameter, result$term, continuous), critical)
  result$conf_low <- bounds$low
  result$conf_high <- bounds$high
  bounded <- result$parameter %in% c("variance", "probability", "response",
                                     "initial_probability",
                                     "transition_probability") |
    (result$parameter == "covariance" &
       result$term %in% .latents_term(continuous, continuous))
  result$statistic[bounded] <- NA_real_
  result$p_value[bounded] <- NA_real_
  result <- .multilpa_adjust_p(result, adjust)
  names_natural <- .multilpa_parameter_names(labels)
  dimnames(covariance) <- list(names_natural, names_natural)
  attributes(result) <- c(attributes(result), list(
    covariance = covariance,
    covariance_unconstrained = inference$covariance_unconstrained,
    level = level, step = step, method = "wald", vcov_type = vcov_type,
    # Character even when empty, as on profile fits: the label helper's
    # ifelse() turns zero rows into logical(0).
    fixed_at_bound = if (length(inference$held$natural) == 0L) character() else
      .multilpa_parameter_names(.multilpa_transition_labels(
        inference$held$natural, inference$view))))
  if (!is.null(x$transition_constraints)) {
    attr(result, "fixed_by_constraints") <- if (length(inference$fixed) == 0L)
      character() else .multilpa_parameter_names(.multilpa_transition_labels(
        inference$fixed, inference$view))
  }
  result
}

#' Transition-fit coordinates held on their bound under `boundary = "fix"`
#'
#' Each probability vector of a transition fit (an item's categories within a
#' profile, a group class's initial distribution, a transition row) is
#' parameterised by logits against its last entry, and is held by the rule of
#' `.multilpa_response_bound()`: a probability on the floor has its logit held;
#' when the last entry is on the floor every logit runs off, and holding the
#' largest pins the vector; a probability whose every sibling is on the floor
#' sits on the upper bound and leaves the table with them. Group-class shares
#' are not held: an empty group class is refused, as in profile fits.
#' @param x A `multilpa_transitions` fit.
#' @return A list of `natural` and `unconstrained` names, spelled as
#'   `.multilpa_transition_encode()` spells them.
#' @noRd
.lta_transition_bound <- function(x) {
  floor <- .multilpa_probability_floor(x)
  row_bound <- function(probabilities, natural, logit) {
    size <- length(probabilities)
    at <- probabilities <= floor
    held <- at | (sum(at) - at) == size - 1L
    largest <- seq_len(size) == which.max(probabilities)
    list(natural = natural[held],
         unconstrained = logit[(at | (at[[size]] & largest))[-size]])
  }
  profiles <- seq_len(x$n_profiles)
  kept <- profiles[-x$n_profiles]
  blocks <- x$response_probabilities %||% list()
  response <- unlist(lapply(names(blocks), function(indicator) {
    block <- blocks[[indicator]]
    categories <- colnames(block)
    lapply(seq_len(nrow(block)), function(profile) {
      row_bound(block[profile, ],
                sprintf("response[%d,%s,%s]", profile, indicator, categories),
                sprintf("response_logit[%d,%s,%s]", profile, indicator,
                        categories[-length(categories)]))
    })
  }), recursive = FALSE)
  types <- seq_len(x$n_group_classes)
  initial <- lapply(types, function(type) {
    row_bound(x$initial_probabilities[type, ],
              sprintf("initial_probability[%d,%d]", type, profiles),
              sprintf("initial_logit[%d,%d]", type, kept))
  })
  transition <- unlist(lapply(types, function(type) {
    lapply(profiles, function(from) {
      row_bound(x$transition_probabilities[from, , type],
                sprintf("transition_probability[%d,%d,%d]", type, from, profiles),
                sprintf("transition_logit[%d,%d,%d]", type, from, kept))
    })
  }), recursive = FALSE)
  # A simplex the constraints touch is charted by its free cells instead
  # (`.lta_constraint_chart()`); a free cell of it on the floor is refused.
  compiled <- x$transition_constraints
  if (!is.null(compiled)) {
    if (any(compiled$cells$parameter == "initial")) initial <- list()
    touched <- unique(compiled$cells$from[compiled$cells$parameter == "transition"])
    transition[touched] <- NULL
  }
  rows <- c(response, initial, transition)
  list(natural = unlist(lapply(rows, `[[`, "natural")) %||% character(),
       unconstrained = unlist(lapply(rows, `[[`, "unconstrained")) %||% character())
}

#' Covariance of a transition fit's parameters
#' @param x A `multilpa_transitions` fit.
#' @param data Optional fitting data.
#' @param step Finite-difference step.
#' @param vcov_type `"observed"`, `"robust"` or `"opg"`.
#' @param boundary `"error"` or `"fix"`, for the wording of a bound refusal.
#' @return A list with `covariance` (natural), `covariance_unconstrained` and
#'   the measurement `view`.
#' @noRd
.multilpa_transition_covariance <- function(x, data, step, vcov_type,
                                            boundary = "error") {
  # Checked here, where both parameter_inference() and vcov() arrive: vcov()
  # passed any `step` on unchecked, and 0 divided by zero.
  .latents_require(
    "`step` must be a single positive number" =
      is.numeric(step) && length(step) == 1L && is.finite(step) && step > 0)
  .multilpa_check_transition_regularity(x, vcov_type, boundary)
  x_matrix <- x$indicator_data
  if (is.null(x_matrix)) x_matrix <- matrix(numeric(0), x$n_observations, 0L)
  x_matrix <- matrix(as.numeric(x_matrix), nrow(x_matrix), ncol(x_matrix))
  if (!is.null(data)) .multilpa_check_transition_data(x, data)
  centers <- if (ncol(x_matrix) > 0L) colMeans(x_matrix, na.rm = TRUE) else numeric(0)
  centred <- if (ncol(x_matrix) > 0L) sweep(x_matrix, 2L, centers, "-") else x_matrix
  codes <- x$categorical_data
  layout <- .multilpa_sequence_layout(x$group_index, x$time_values, x$n_groups,
                                      x$occasions)
  view <- .multilpa_transition_view(x, centers)
  blocks <- .multilpa_transition_shared_blocks(view, "unconstrained")
  widths <- c(measurement = length(blocks$measurement), group = length(blocks$group))
  theta <- .multilpa_transition_encode(x, "unconstrained", centers)
  compiled <- x$transition_constraints
  stopifnot("the coordinates must match the parameters the fit counts" =
              length(theta) - (compiled$reduction %||% 0L) == x$n_parameters)
  negative <- function(value) {
    -.multilpa_transition_expectation(
      centred, layout,
      .multilpa_transition_decode(value, view, widths[["measurement"]],
                                  widths[["group"]]), codes)$log_likelihood
  }
  if (abs(-negative(unname(theta)) - x$log_likelihood) >
      1e-8 * (1 + abs(x$log_likelihood))) {
    stop(errorCondition(
      "The stored data do not reproduce the fitted log likelihood.",
      class = "latents_bad_inference_data", call = NULL))
  }
  gradient <- function(value) {
    -colSums(.multilpa_transition_group_scores(value, centred, layout, view,
                                               widths, codes))
  }
  ## Each coordinate on its own unit, as in the cross-sectional path: means in
  ## their indicator's within-profile standard deviation, logits as they are.
  scale <- rep(1, length(theta))
  n_means <- length(x$means)
  if (n_means > 0L) scale[seq_len(n_means)] <- as.vector(t(sqrt(x$variances)))
  dimension <- length(.multilpa_continuous_names(x))
  if (identical(x$covariance_model, "full") && dimension > 0L) {
    covariance_scale <- .multilpa_covariance_coordinate_scale(
      x$variances, dimension,
      if (identical(x$variance_model, "equal")) 1L else seq_len(x$n_profiles))
    scale[n_means + seq_along(covariance_scale)] <- covariance_scale
  }
  start <- unname(theta)
  ## A held logit is a constant of the likelihood, not a parameter: it stays at
  ## its fitted value in every evaluation, only the free coordinates are
  ## differenced and inverted, and its rows and columns of the covariance are
  ## zero. With nothing held this is the full information, unchanged.
  held <- if (identical(boundary, "fix")) .lta_transition_bound(x) else
    list(natural = character(), unconstrained = character())
  stopifnot("held coordinates must be coordinates of the fit" =
              all(held$unconstrained %in% names(theta)))
  ## Fixed and equal initial and transition probabilities: the logits of the
  ## simplexes they touch are functions of the free cells' displacements phi
  ## (`.lta_constraint_chart()`), which replace them as coordinates; `lift`
  ## is the derivative of the logits in those coordinates.
  chart <- if (!is.null(compiled)) .lta_constraint_chart(x, names(theta))
  outside <- setdiff(seq_along(theta), chart$logit)
  n_phi <- chart$width %||% 0L
  phi_of <- function(coordinates) coordinates[length(outside) + seq_len(n_phi)]
  to_theta <- if (is.null(chart)) identity else function(coordinates) {
    value <- start
    value[outside] <- coordinates[seq_along(outside)]
    value[chart$logit] <- chart$logits(phi_of(coordinates))
    value
  }
  lift <- function(coordinates) {
    jacobian <- matrix(0, length(theta), length(outside) + n_phi)
    jacobian[cbind(outside, seq_along(outside))] <- 1
    if (n_phi > 0L) {
      jacobian[chart$logit, length(outside) + seq_len(n_phi)] <- chart$jacobian(phi_of(coordinates))
    }
    jacobian
  }
  coordinates <- if (is.null(chart)) start else c(start[outside], numeric(n_phi))
  coordinate_names <- if (is.null(chart)) names(theta) else names(theta)[outside]
  coordinate_scale <- if (is.null(chart)) scale else c(scale[outside], chart$scale)
  free <- which(!c(coordinate_names, rep("", n_phi)) %in% held$unconstrained)
  free_scale <- coordinate_scale[free]
  at <- function(displacement) {
    replace(coordinates, free, coordinates[free] + displacement * free_scale)
  }
  pull <- if (is.null(chart)) function(point, value) value else function(point, value) {
    as.vector(crossprod(lift(point), value))
  }
  information <- .multilpa_observed_hessian(
    function(displacement) negative(to_theta(at(displacement))),
    function(displacement) {
      point <- at(displacement)
      pull(point, gradient(to_theta(point)))[free] * free_scale
    },
    free_scale, step,
    cache_key = c(list(path = "transitions", fit = x, indicators = centred,
                       codes = codes, start = start, free = free),
                  if (!is.null(chart)) list(constrained = chart$names)))
  scaled_inverse <- information$inverse
  if (vcov_type %in% c("robust", "opg")) {
    group_scores <- .multilpa_transition_group_scores(start, centred, layout, view,
                                                      widths, codes)
    if (!is.null(chart)) group_scores <- group_scores %*% lift(coordinates)
    scores <- sweep(group_scores[, free, drop = FALSE], 2L, free_scale, "*")
    .inference_require_rank(scores[
      .multilpa_inference_groups(x, observed_only = TRUE), , drop = FALSE],
      "The contributing group scores are rank deficient; robust or OPG inference is unavailable.")
    cross <- .multilpa_cross_product(scores)
    scaled_inverse <- if (identical(vcov_type, "opg")) {
      .multilpa_opg_inverse(cross)
    } else if (.latents_has_design(x)) {
      .lta_design_sandwich(x, scaled_inverse, scores)
    } else .inference_sandwich(scaled_inverse, cross,
                                sum(.multilpa_inference_groups(x)))
  }
  covariance_unconstrained <- matrix(0, length(theta), length(theta),
                                     dimnames = list(names(theta), names(theta)))
  if (is.null(chart)) {
    covariance_unconstrained[free, free] <- scaled_inverse * tcrossprod(free_scale)
    moving <- free
  } else {
    # The logits' covariance follows from phi's by the delta method; a logit
    # no free cell moves (a simplex the constraints determine) has none.
    directions <- lift(coordinates)[, free, drop = FALSE]
    covariance_unconstrained[] <- directions %*% (scaled_inverse * tcrossprod(free_scale)) %*%
      t(directions)
    moving <- which(rowSums(abs(directions)) > 0)
  }
  jacobian <- .multilpa_transition_jacobian(x, view)
  covariance <- .inference_delta_covariance(jacobian, covariance_unconstrained)
  dimnames(covariance) <- rep(list(names(.multilpa_transition_encode(x, "natural"))), 2L)
  list(covariance = covariance,
       covariance_unconstrained = covariance_unconstrained[moving, moving, drop = FALSE],
       view = view, held = held, fixed = chart$fixed %||% character())
}

#' Refuse Wald inference for a transition fit with a parameter on its bound
#'
#' Says what can be done instead: `boundary = "fix"` where the bound is one it
#' holds (`holdable`), and always the bootstrap, which refits each resample
#' and needs no curvature at the bound.
#' @param message What sits on its bound.
#' @param holdable Whether `boundary = "fix"` would hold this bound.
#' @return Does not return; raises `latents_boundary_fit`.
#' @noRd
.lta_refuse_bound <- function(message, holdable = FALSE) {
  stop(errorCondition(paste(c(
    message,
    if (holdable) paste(
      "`boundary = \"fix\"` holds it there and reports the other parameters",
      "conditionally on it."),
    paste("`parameter_inference(fit, data, method = \"bootstrap\")` gives",
          "percentile intervals for such a fit.")), collapse = " "),
    class = "latents_boundary_fit", call = NULL))
}

#' Refuse Wald inference where it is not defined for a transition fit
#'
#' Under `boundary = "fix"` a response, initial or transition probability on
#' its bound is held (`.lta_transition_bound()`) rather than refused; a
#' variance or covariance on its bound and an empty group class are refused
#' under either value.
#' @param x A `multilpa_transitions` fit.
#' @param vcov_type The requested covariance.
#' @param boundary The requested `boundary`.
#' @return `NULL`, invisibly; raises on the first broken condition.
#' @noRd
.multilpa_check_transition_regularity <- function(x, vcov_type, boundary = "error") {
  refuse <- function(message, class) {
    stop(errorCondition(message, class = class, call = NULL))
  }
  if (!isTRUE(x$converged)) {
    refuse("Inference requires a converged fit.", "latents_no_converge")
  }
  if (!is.null(x$covariance_structure) &&
      !x$covariance_structure %in% c("EEI", "VVI", "EEE", "VVV")) {
    refuse(paste(
      "Standard errors for transition models are available for the EEI, VVI,",
      "EEE and VVV structures; this fit uses", x$covariance_structure, "."),
      "latents_unsupported_inference")
  }
  n_groups <- sum(.multilpa_inference_groups(x, observed_only = TRUE))
  if (vcov_type %in% c("robust", "opg") && n_groups <= x$n_parameters) {
    refuse(sprintf(paste(
      "Robust and OPG inference need more groups than parameters; this fit has",
      "%d groups and %d parameters."), n_groups, x$n_parameters),
      "latents_too_few_groups")
  }
  fix <- identical(boundary, "fix")
  covariance_bound <- length(x$means) > 0L &&
    .multilpa_covariance_boundary(x, x$min_variance)
  if (covariance_bound) {
    .lta_refuse_bound(paste(
      "Wald inference is unavailable when a variance or a covariance eigenvalue",
      "sits at `min_variance`."))
  }
  if (isTRUE(x$boundary) && !fix && !isTRUE(x$probability_boundary)) {
    .lta_refuse_bound("Wald inference is unavailable for a bound-active fit.")
  }
  if (any(x$empty_transition_rows)) {
    refuse(paste(
      "A transition row was never informed: some profile is occupied by no",
      "group before its last occasion, so its outgoing probabilities are not",
      "estimated and have no standard error."), "latents_boundary_fit")
  }
  origin_counts <- apply(x$transition_counts, c(1L, 3L), sum)
  if (any(origin_counts > 0 & origin_counts < 1)) {
    refuse(paste(
      "Some transition origins have fewer than one expected outgoing move;",
      "Wald inference is withheld because these rows have weak support."),
      "latents_boundary_fit")
  }
  floor <- .multilpa_probability_floor(x)
  if (any(x$group_probabilities <= floor)) {
    .lta_refuse_bound(
      "Wald inference requires every group class to have a positive share.")
  }
  # A probability the constraints fix or determine is a constant, not an
  # estimate on its bound; a free cell of a constrained simplex on the floor
  # cannot be held there (its simplex is charted by its free cells).
  compiled <- x$transition_constraints
  if (!is.null(compiled)) {
    cells <- compiled$cells
    estimate <- .lta_read_cells(x$initial_probabilities[1L, ],
                                matrix(x$transition_probabilities[, , 1L], x$n_profiles),
                                cells)
    if (any(!compiled$determined & estimate <= floor)) {
      .lta_refuse_bound(paste(
        "Wald inference is unavailable when a constrained initial or transition",
        "probability that is estimated sits at its lower bound."))
    }
  }
  holdable <- c(unlist(x$response_probabilities, use.names = FALSE),
                .lta_estimated_sequence(x, compiled))
  if (!fix && (any(holdable <= floor) || isTRUE(x$probability_boundary))) {
    .lta_refuse_bound(paste(
      "Wald inference is unavailable when a probability sits at its lower",
      "bound: its logit is at minus infinity, where the likelihood has no",
      "curvature to invert."), holdable = TRUE)
  }
  invisible(NULL)
}

#' Check that supplied data reproduce a transition fit's stored data
#' @param x A `multilpa_transitions` fit.
#' @param data The supplied data frame.
#' @return `NULL`, invisibly; raises `latents_bad_inference_data`.
#' @noRd
.multilpa_check_transition_data <- function(x, data) {
  continuous <- .multilpa_continuous_names(x)
  same <- function(left, right) identical(unname(left), unname(right))
  ok <- is.data.frame(data) && nrow(data) == x$n_observations &&
    all(c(x$vars, x$id, x$time) %in% names(data)) &&
    identical(match(data[[x$id]], x$group_values), x$group_index) &&
    (length(continuous) == 0L ||
       same(as.matrix(data[continuous]), x$indicator_data))
  if (ok && length(x$categorical %||% character()) > 0L) {
    contributing <- if (is.null(x$sampling_weights)) NULL else
      unname(x$sampling_weights)[x$group_index] > 0
    encoded <- .multilpa_encode_categorical(data[x$categorical], contributing)
    ok <- same(encoded$codes, x$categorical_data) &&
      identical(encoded$levels, x$categorical_levels)
  }
  if (ok) ok <- identical(.multilpa_time_values(data, x$time, x$id, x$vars), x$time_values)
  if (!ok) {
    stop(errorCondition(
      "`data` must reproduce the indicators, categories, groups, occasions and row order of the fit.",
      class = "latents_bad_inference_data", call = NULL))
  }
  invisible(NULL)
}

#' @noRd
#' @export
vcov.multilpa_transitions <-function(object, data = NULL, step = 1e-4,
                                      vcov_type = c("observed", "robust", "opg"),
                                      scale = c("natural", "unconstrained"),
                                      boundary = c("error", "fix"), ...) {
  # `type = "robust"`, the name the general transition fit uses, used to fall
  # into `...` and return the observed-information covariance without a word.
  .latents_warn_unused_arguments(list(...), "vcov()",
                                 "Choose the covariance with `vcov_type =`.")
  vcov_type <- .latents_design_vcov(object, .latents_match_formal(vcov_type),
                                    missing(vcov_type))
  scale <- .latents_match_formal(scale)
  boundary <- .latents_match_formal(boundary)
  inference <- .multilpa_transition_covariance(object, data, step, vcov_type,
                                               boundary)
  # Held coordinates are constants of the conditional likelihood, so they are
  # left out on both scales, as parameter_inference() leaves out their rows.
  if (identical(scale, "unconstrained")) {
    covariance <- inference$covariance_unconstrained
    names_used <- .multilpa_parameter_names(.multilpa_transition_labels(
      rownames(covariance), inference$view))
  } else {
    kept <- !rownames(inference$covariance) %in% c(inference$held$natural, inference$fixed)
    covariance <- inference$covariance[kept, kept, drop = FALSE]
    names_used <- .multilpa_parameter_names(.multilpa_transition_labels(
      rownames(covariance), inference$view))
  }
  dimnames(covariance) <- list(names_used, names_used)
  covariance
}

#' @noRd
#' @export
confint.multilpa_transitions <-function(object, parm, level = 0.95, data = NULL,
                                         ...) {
  inference <- .latents_inference(object, data = data, level = level, ...)
  names_used <- .multilpa_parameter_names(inference)
  bounds <- cbind(inference$conf_low, inference$conf_high)
  dimnames(bounds) <- list(names_used, paste0(
    format(100 * c((1 - level) / 2, (1 + level) / 2), trim = TRUE), " %"))
  if (missing(parm)) return(bounds)
  # A name or position that is not an estimate is refused with the class the
  # sibling methods raise, not a subscript error or an empty table (INF-5).
  bounds[.mixture_confint_rows(parm, names_used), , drop = FALSE]
}
