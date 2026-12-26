# Latent transition analysis.
#
# The measurement model, its M-step and its conditional Gaussian moments are
# shared verbatim with multilpa(). What changes is the dependence structure: a
# group's occasions are no longer conditionally independent given its class, so
# the sum of per-observation log marginals that multilpa() forms with rowsum()
# becomes a forward-backward pass over the ordered occasions.

#' Lay observations out as one row per group and one column per occasion
#'
#' Groups differ in length and may skip positions, so the recursion runs on a
#' padded rectangle. Two logical masks distinguish the two kinds of absence: an
#' occasion past a group's last one carries neither an emission nor a
#' transition, while a position skipped inside a group's span carries a
#' transition but no emission.
#'
#' @param group_index Integer group indices in first-occurrence order.
#' @param time_values Position of each observation within its group.
#' @param n_groups Number of observed groups.
#' @param occasions `"observed"` numbers each group's own occasions
#'   consecutively; `"grid"` places them on the grid of every position seen in
#'   the data, so that a skipped position still consumes a transition.
#' @return A list with `slot` (groups by occasions, holding the row index or
#'   `NA`), `within` (whether the occasion lies inside the group's span),
#'   `span`, `n_occasions`, `occasions` and `n_observations`.
#' @noRd
.multilpa_sequence_layout <- function(group_index, time_values, n_groups,
                                      occasions = c("observed", "grid")) {
  occasions <- match.arg(occasions)
  stopifnot(
    "`group_index` and `time_values` must have one value per observation" =
      length(group_index) == length(time_values),
    "`n_groups` must be a single positive integer" =
      length(n_groups) == 1L && n_groups >= 1L)
  groups <- factor(group_index, levels = seq_len(n_groups))
  rank_within <- if (identical(occasions, "grid")) {
    match(time_values, sort(unique(time_values)))
  } else {
    sorted <- order(group_index, time_values)
    ranks <- integer(length(group_index))
    ranks[sorted] <- sequence(tabulate(group_index, nbins = n_groups))
    ranks
  }
  first <- as.integer(tapply(rank_within, groups, min))
  last <- as.integer(tapply(rank_within, groups, max))
  span <- last - first + 1L
  n_occasions <- max(span)
  slot <- matrix(NA_integer_, n_groups, n_occasions)
  slot[cbind(group_index, rank_within - first[group_index] + 1L)] <-
    seq_along(group_index)
  list(slot = slot, within = outer(span, seq_len(n_occasions), ">="),
       span = span, n_occasions = n_occasions, occasions = occasions,
       n_observations = length(group_index))
}

#' Emission log densities laid out by occasion, with the shared offset removed
#'
#' The recursion accumulates sums of log densities, so a common offset must be
#' taken out before log transition probabilities are added to them; otherwise a
#' very small density rounds the priors away, exactly as it would in the
#' cross-sectional E-step. The offset cancels from every posterior and is added
#' back once to the log likelihood.
#'
#' @param validate Check inputs for direct calls; disabled inside validated fits.
#' @param log_density Observation-by-profile matrix of measurement log densities.
#' @param layout Sequence layout from `.multilpa_sequence_layout()`.
#' @return A list with `log_density` (one groups-by-profiles matrix per
#'   occasion, offset removed) and `offset` (one total per group).
#' @noRd
.multilpa_sequence_emission <- function(log_density, layout, validate = TRUE) {
  if (validate) stopifnot(is.matrix(log_density), is.list(layout))
  n_groups <- nrow(layout$slot)
  n_profiles <- ncol(log_density)
  blocks <- lapply(seq_len(layout$n_occasions), function(occasion) {
    rows <- layout$slot[, occasion]
    observed <- !is.na(rows)
    # An occasion a group does not occupy contributes no measurement
    # information, which is a log density of zero for every profile alike.
    block <- matrix(0, n_groups, n_profiles)
    block[observed, ] <- log_density[rows[observed], , drop = FALSE]
    block
  })
  offsets <- lapply(blocks, function(block) .multilpa_row_max(block))
  if (any(!is.finite(unlist(offsets, use.names = FALSE)))) {
    stop(errorCondition("All component densities vanished, or a density overflowed.",
                        class = "latents_vanished_density", call = NULL))
  }
  list(log_density = Map(function(block, offset) block - offset, blocks, offsets),
       offset = Reduce(`+`, offsets))
}

#' Forward and backward recursions over every group at once
#'
#' Groups share the occasion grid, so each step of the recursion is a single
#' matrix update rather than one pass per group. A group whose sequence has
#' ended keeps its state unchanged, which leaves its likelihood and posteriors
#' identical to those of the shorter sequence it actually has.
#'
#' @param emission Offset-removed emission list from `.multilpa_sequence_emission()`.
#' @param layout Sequence layout from `.multilpa_sequence_layout()`.
#' @param validate Check inputs for direct calls; disabled inside validated fits.
#' @param initial Initial profile probabilities for one group class.
#' @param transition Profile transition matrix for one group class, rows from.
#' @return A list with `alpha`, `beta` (one groups-by-profiles matrix per
#'   occasion) and `log_scaled`, the offset-removed sequence log likelihoods.
#' @noRd
.multilpa_forward_backward <- function(emission, layout, initial, transition,
                                        validate = TRUE) {
  if (validate) stopifnot(
    "`initial` and `transition` must be conformable positive probabilities" =
      is.list(emission) && is.numeric(initial) && is.matrix(transition) &&
      nrow(transition) == length(initial) && ncol(transition) == length(initial) &&
      all(initial > 0) && all(transition > 0))
  n_groups <- nrow(layout$slot)
  .latents_scaled_forward_backward(
    emission, layout, matrix(initial, n_groups, length(initial), byrow = TRUE),
    transition)
}

#' Posterior occupancy and transition counts for one group class
#'
#' @param validate Check inputs for direct calls; disabled inside validated fits.
#' @param pass Forward and backward recursions from `.multilpa_forward_backward()`.
#' @param emission Offset-removed emission list.
#' @param layout Sequence layout.
#' @param transition Profile transition matrix for this group class.
#' @param weights Posterior probability that each group belongs to this class.
#' @param n_observations Number of input rows.
#' @return A list with `posterior` (observations by profiles, weighted by
#'   `weights`), `initial` (expected first-occasion counts) and `transition`
#'   (expected from-to counts).
#' @noRd
.multilpa_sequence_moments <- function(pass, emission, layout, transition,
                                       weights, n_observations, validate = TRUE) {
  if (validate) stopifnot(
    "`pass` must be the list `.multilpa_forward_backward()` returns" =
      is.list(pass) && all(c("alpha", "beta", "log_scaled") %in% names(pass)),
    "`weights` must give one group-class posterior per group" =
      is.numeric(weights) && length(weights) == nrow(layout$slot),
    "`transition` must be a square matrix of positive probabilities" =
      is.matrix(transition) && is.numeric(transition) &&
      nrow(transition) == ncol(transition) && all(transition > 0))
  n_profiles <- ncol(transition)
  occupancy <- if (!is.null(pass$scaled_alpha)) {
    Map(function(a, b) a * b * weights, pass$scaled_alpha, pass$scaled_beta)
  } else lapply(seq_len(layout$n_occasions), function(occasion) {
    exp(pass$alpha[[occasion]] + pass$beta[[occasion]] - pass$log_scaled) * weights
  })
  posterior <- matrix(0, n_observations, n_profiles)
  placed <- do.call(rbind, lapply(seq_len(layout$n_occasions), function(occasion) {
    rows <- layout$slot[, occasion]
    observed <- !is.na(rows)
    if (!any(observed)) return(NULL)
    cbind(rows[observed], occupancy[[occasion]][observed, , drop = FALSE])
  }))
  # Every input row occupies exactly one cell of the layout, so the placement
  # is an assignment rather than an accumulation.
  posterior[placed[, 1L], ] <- placed[, -1L, drop = FALSE]
  counts <- if (layout$n_occasions < 2L) {
    matrix(0, n_profiles, n_profiles)
  } else if (!is.null(pass$scaled_alpha)) {
    transition * Reduce(`+`, lapply(seq_len(layout$n_occasions)[-1L], function(t) {
      active <- weights * layout$within[, t]
      crossprod(pass$scaled_alpha[[t - 1L]] * active,
                pass$scaled_beta[[t]] * pass$density[[t]] / pass$scale[, t])
    }))
  } else {
    # Log-space callers (including the general engine) retain the complete
    # pair log probability before exponentiating, avoiding Inf * 0.
    n_groups <- nrow(layout$slot)
    origin <- rep(seq_len(n_profiles), times = n_profiles)
    destination <- rep(seq_len(n_profiles), each = n_profiles)
    log_transition <- rep(log(transition), each = n_groups)
    Reduce(`+`, lapply(seq_len(layout$n_occasions)[-1L], function(occasion) {
      active <- weights * layout$within[, occasion]
      log_from <- pass$alpha[[occasion - 1L]] - pass$log_scaled
      log_to <- pass$beta[[occasion]] + emission[[occasion]]
      joint <- log_from[, origin, drop = FALSE] +
        log_to[, destination, drop = FALSE] + log_transition
      matrix(colSums(active * exp(joint)), n_profiles, n_profiles)
    }))
  }
  list(posterior = posterior, initial = colSums(occupancy[[1L]]),
       transition = counts)
}

#' Check fixed transition inputs once before iterating
#' @param x,layout,parameters Inputs to the homogeneous transition E-step.
#' @noRd
.multilpa_transition_validate <- function(x, layout, parameters) {
  n_profiles <- nrow(parameters$means)
  n_types <- length(parameters$group_probabilities)
  stopifnot(
    "`x` must be a numeric matrix without infinite values" =
      is.matrix(x) && is.numeric(x) && !any(is.infinite(x)),
    "`layout` must place every observation in a sequence" =
      is.list(layout) && sum(!is.na(layout$slot)) == nrow(x) &&
      identical(dim(layout$slot), dim(layout$within)),
    "initial and transition probabilities must match the model dimensions" =
      identical(dim(parameters$initial_probabilities), c(n_types, n_profiles)) &&
      identical(dim(parameters$transition_probabilities),
                c(n_profiles, n_profiles, n_types)),
    "transition parameters must be finite with positive normalized probabilities" =
      .multilpa_valid_parameters(parameters))
}


#' Profile prevalence implied by a transition expectation
#'
#' The prevalence of each profile within a group class is a summary of the
#' fitted model rather than a free parameter of it, so it is read off the
#' expectation that is actually reported, exactly as the empty transition rows
#' are. EM leaves the parameters one M-step behind that expectation, and with
#' `max_iter = 0` there is no M-step at all, which previously left the field
#' absent and the assembled fit unusable.
#'
#' @param expectation Expected counts from `.multilpa_transition_expectation()`.
#' @return A group-classes-by-profiles numeric matrix whose rows sum to one.
#' @noRd
.multilpa_transition_prevalence <- function(expectation) {
  stopifnot(
    "`expectation` must carry one joint posterior matrix per group class" =
      is.list(expectation) && is.list(expectation$joint) &&
      length(expectation$joint) >= 1L &&
      all(vapply(expectation$joint, is.matrix, logical(1))))
  counts <- t(vapply(expectation$joint, colSums,
                     numeric(ncol(expectation$joint[[1L]]))))
  totals <- rowSums(counts)
  if (any(!is.finite(totals)) || any(totals <= 0)) {
    stop(errorCondition(
      paste("A group class has no effective membership, so the profile",
            "prevalence within it is not defined."),
      class = "latents_empty_profile", call = NULL))
  }
  counts / totals
}

#' Nested expectation step for a latent transition model
#' @param x Observation-by-indicator matrix of continuous indicators.
#' @param layout Sequence layout.
#' @param parameters Model parameters, including `initial_probabilities` and
#'   `transition_probabilities`.
#' @param codes Optional integer matrix of categorical indicator codes.
#' @param validate Check inputs for direct calls; disabled inside validated fits.
#' @return Log likelihood, posteriors and expected sequence counts.
#' @noRd
.multilpa_transition_expectation <- function(x, layout, parameters, codes = NULL,
                                              validate = TRUE) {
  if (validate) .multilpa_transition_validate(x, layout, parameters)
  n_profiles <- nrow(parameters$means)
  n_types <- length(parameters$group_probabilities)
  n_groups <- nrow(layout$slot)
  measurement <- .latents_measurement_log_density(x, parameters, codes, offset = FALSE)
  log_density <- measurement$log_density
  emission <- .multilpa_sequence_emission(log_density, layout, validate = FALSE)
  passes <- lapply(seq_len(n_types), function(type) {
    .multilpa_forward_backward(emission$log_density, layout,
                               parameters$initial_probabilities[type, ],
                               matrix(parameters$transition_probabilities[, , type],
                                      n_profiles, n_profiles), validate = FALSE)
  })
  group_scores <- matrix(vapply(passes, `[[`, numeric(n_groups), "log_scaled"),
                         n_groups, n_types)
  weighted <- sweep(group_scores, 2L, log(parameters$group_probabilities), "+")
  # Known classes (R/known-class-lta.R) fix each unit's group class.
  if (!is.null(parameters$group_log_density)) weighted <- weighted + parameters$group_log_density
  group_log_likelihood <- .multilpa_log_sum_exp(weighted) + emission$offset
  group_posteriors <- exp(sweep(weighted, 1L, .multilpa_row_max(weighted), "-"))
  group_posteriors <- group_posteriors / rowSums(group_posteriors)
  sequence <- lapply(seq_len(n_types), function(type) {
    .multilpa_sequence_moments(passes[[type]], emission$log_density, layout,
                               matrix(parameters$transition_probabilities[, , type],
                                      n_profiles, n_profiles),
                               group_posteriors[, type], nrow(x), validate = FALSE)
  })
  joint <- lapply(sequence, `[[`, "posterior")
  subject_posteriors <- Reduce(`+`, joint)
  log_likelihood <- sum(group_log_likelihood)
  # The expected counts are checked beside the likelihood rather than left to
  # the M-step. A likelihood formed from the scaled forward pass alone stays
  # finite when the sequence moments do not, so a fit could otherwise converge
  # and still report NaN transition counts.
  sequence_counts <- unlist(lapply(sequence, function(moments) {
    c(moments$initial, moments$transition)
  }), use.names = FALSE)
  if (!is.finite(log_likelihood) || any(!is.finite(subject_posteriors)) ||
      any(!is.finite(sequence_counts)) || any(sequence_counts < 0)) {
    stop("Non-finite likelihood, posterior probabilities or sequence counts.")
  }
  list(log_likelihood = log_likelihood,
       group_log_likelihood = group_log_likelihood,
       group_posteriors = group_posteriors,
       subject_posteriors = subject_posteriors, joint = joint,
       sequence = sequence, gaussian_moments = measurement$moments)
}

#' Maximize the expected complete-data log likelihood of a transition model
#'
#' The measurement parameters are those of the cross-sectional model and are
#' maximized by the same function; only the initial and transition
#' probabilities are new, and both are bounded multinomial shares.
#'
#' @param x Observation-by-indicator matrix.
#' @param expectation Expected counts from `.multilpa_transition_expectation()`.
#' @param variance_model Either varying or equal across profiles.
#' @param min_variance Lower bound on every indicator variance.
#' @param covariance_model Diagonal or full residual covariance.
#' @param codes Optional integer matrix of categorical indicator codes.
#' @param n_categories Integer vector of category counts per categorical indicator.
#' @param min_probability Lower bound on every fitted probability.
#' @param constraints Fixed and equal initial and transition probabilities
#'   (`.lta_compile_constraints()`), or `NULL`.
#' @return Updated model parameters.
#' @noRd
.multilpa_transition_maximization <- function(x, expectation, variance_model,
                                              min_variance,
                                              covariance_model = "diagonal",
                                              codes = NULL, n_categories = NULL,
                                              min_probability = 1e-10,
                                              structure = NULL, previous = NULL,
                                              constraints = NULL) {
  parameters <- .multilpa_maximization(x, expectation, variance_model,
                                       min_variance, covariance_model, codes,
                                       n_categories, min_probability,
                                       structure = structure, previous = previous)
  n_profiles <- nrow(parameters$means)
  n_types <- length(expectation$sequence)
  bound <- function(counts) {
    .multilpa_bound_probabilities(counts, min_probability = min_probability)
  }
  initial <- t(matrix(vapply(expectation$sequence, function(moments) {
    bound(moments$initial)
  }, numeric(n_profiles)), n_profiles, n_types))
  transition <- array(vapply(expectation$sequence, function(moments) {
    t(apply(moments$transition, 1L, bound))
  }, numeric(n_profiles * n_profiles)),
  c(n_profiles, n_profiles, n_types))
  # A profile that no group occupies before its final occasion leaves its
  # transition row with no information. The bounded solution is then uniform,
  # which is a choice rather than an estimate, so it is reported rather than
  # passed off as fitted.
  empty <- vapply(expectation$sequence, function(moments) {
    rowSums(moments$transition) <= 0
  }, logical(n_profiles))
  # The prevalence of each profile within a group class is a summary of the
  # expectation rather than a free parameter of the model. It is carried here
  # so that a single M-step is self-describing, but the fitted object reports
  # the one `.multilpa_transition_prevalence()` reads off the final
  # expectation, which the last M-step never saw -- and which, when `max_iter`
  # is zero, is the only one there is.
  parameters <- c(parameters[setdiff(names(parameters), "profile_probabilities")],
                  list(initial_probabilities = initial,
                       transition_probabilities = transition,
                       profile_prevalence = parameters$profile_probabilities,
                       empty_transition_rows = matrix(empty, n_profiles, n_types)))
  # The constrained simplexes take their constrained maximum of the same
  # counts (R/transition-constraints.R).
  parameters <- .lta_constrained_sequence(parameters, expectation$sequence[[1L]],
                                          constraints, min_probability)
  if (any(!is.finite(unlist(parameters[c("initial_probabilities",
                                         "transition_probabilities")],
                            use.names = FALSE)))) {
    stop("Non-finite transition parameters in the M-step.")
  }
  parameters
}

#' Run EM for a latent transition model
#' @param x Observation-by-indicator matrix.
#' @param layout Sequence layout.
#' @param parameters Initial parameters.
#' @param variance_model Variance constraint.
#' @param min_variance Variance lower bound.
#' @param max_iter Maximum number of updates.
#' @param tol Relative log-likelihood tolerance.
#' @param covariance_model Diagonal or full residual covariance.
#' @param codes Optional categorical codes.
#' @param n_categories Category counts per categorical indicator.
#' @param min_probability Lower bound on every fitted probability.
#' @param acceleration SQUAREM or plain EM.
#' @param pause,resume As for `.latents_em()`.
#' @param constraints As for `.multilpa_transition_maximization()`. SQUAREM
#'   extrapolates the probabilities linearly, which keeps them on the
#'   constraints' affine set.
#' @return Parameters, the final expectation, convergence and history; with
#'   `pause` or `resume`, also the `checkpoint`.
#' @noRd
.multilpa_transition_em <- function(x, layout, parameters, variance_model,
                                    min_variance, max_iter, tol,
                                    covariance_model = "diagonal", codes = NULL,
                                    n_categories = NULL, min_probability = 1e-10,
                                    structure = NULL, pause = Inf, resume = NULL,
                                    acceleration = "squarem", constraints = NULL) {
  stopifnot(is.matrix(x), is.list(parameters), max_iter >= 0L, tol > 0,
            min_variance > 0, variance_model %in% c("varying", "equal"))
  .multilpa_transition_validate(x, layout, parameters)
  accelerator <- .lta_accelerator(acceleration, x, parameters)
  fit <- .latents_em(
    parameters,
    evaluate = function(point) {
      .multilpa_transition_expectation(x, layout, point, codes, validate = FALSE)
    },
    maximize = function(point, expectation) {
      .multilpa_transition_maximization(
        x, expectation, variance_model, min_variance, covariance_model, codes,
        n_categories, min_probability, structure, point, constraints = constraints)
    },
    max_iter = max_iter, tol = tol, pause = pause, resume = resume,
    # A unit-free stop (review 2026-10-26 round 2, K2-6).
    settings = .latents_em_settings(accelerate = accelerator,
                                    stop_scale = .latents_observed_values(x, codes)))
  result <- list(parameters = fit$state, expectation = fit$expectation,
                 converged = fit$converged, iterations = fit$iterations,
                 history = fit$history)
  if (!is.null(fit$checkpoint)) result$checkpoint <- fit$checkpoint
  result
}

#' Initialize a latent transition model
#'
#' The measurement model and the group-class split reuse the cross-sectional
#' initializer. Transition matrices start persistent, because a mixture whose
#' states are freely exchangeable at every occasion carries no sequence
#' information to separate them; the persistence is randomized across starts.
#'
#' @param x Observation-by-indicator matrix.
#' @param group_index Integer group indices.
#' @param n_profiles Number of profiles.
#' @param n_types Number of group classes.
#' @param variance_model Variance constraint.
#' @param min_variance Variance lower bound.
#' @param start_index Restart number.
#' @param covariance_model Diagonal or full residual covariance.
#' @param codes Optional categorical codes.
#' @param n_categories Category counts per categorical indicator.
#' @param min_probability Lower bound on every fitted probability.
#' @param kind The kind of start, as for `.multilpa_initialize()`.
#' @param row_weights Optional sampling weights in observation order, as for
#'   `.multilpa_initialize()`.
#' @return Strictly positive initial parameters for EM.
#' @noRd
.multilpa_transition_initialize <- function(x, group_index, n_profiles, n_types,
                                            variance_model, min_variance,
                                            start_index,
                                            covariance_model = "diagonal",
                                            codes = NULL, n_categories = NULL,
                                            min_probability = 1e-10, extra = NULL,
                                            kind = "kmeans", row_weights = NULL) {
  # The first start is Ward's hierarchical clustering, as in multilpa().
  parameters <- .multilpa_initialize(x, group_index, n_profiles, n_types,
                                     variance_model, min_variance, start_index,
                                     covariance_model, codes, n_categories,
                                     min_probability,
                                     hierarchical = start_index == 1L, extra = extra,
                                     kind = kind, row_weights = row_weights)
  initial <- parameters$profile_probabilities
  persistence <- if (start_index == 1L) 0.7 else stats::runif(1L, 0.4, 0.9)
  transition <- array(vapply(seq_len(n_types), function(type) {
    row <- matrix(initial[type, ], n_profiles, n_profiles, byrow = TRUE)
    bounded <- persistence * diag(n_profiles) + (1 - persistence) * row
    t(apply(bounded, 1L, .multilpa_bound_probabilities,
            min_probability = min_probability))
  }, numeric(n_profiles * n_profiles)), c(n_profiles, n_profiles, n_types))
  parameters$initial_probabilities <- t(matrix(
    vapply(seq_len(n_types), function(type) {
      .multilpa_bound_probabilities(initial[type, ], min_probability)
    }, numeric(n_profiles)), n_profiles, n_types))
  parameters$transition_probabilities <- transition
  parameters$profile_probabilities <- NULL
  parameters
}

#' Refuse numbers written as text whose alphabetical order is not numeric
#'
#' Occasions are ordered by `sort()`, which orders character strings
#' alphabetically. Positions written as `"1"`, ..., `"10"` would put `"10"`
#' second and fit transitions between the wrong occasions without a word. The
#' same holds for numbered labels that share their text around the number,
#' `"T1"`, ..., `"T10"` or `"week 1"`, ..., `"week 10"` (TRANS-8). Strings
#' whose alphabetical order is already right (zero-padded numbers, ISO dates,
#' `"T1"` to `"T9"`) and labels that do not share a stem are accepted.
#'
#' @param values The time values.
#' @param time The time column name, for the message.
#' @return `NULL`, invisibly; raises `latents_bad_time` (also `latents_bad_data`).
#' @noRd
.lta_check_time_order <- function(values, time) {
  if (!is.character(values)) return(invisible(NULL))
  lexical <- sort(unique(values))
  # type.convert() turns the strings into numbers only when all of them parse.
  numbers <- utils::type.convert(values, as.is = TRUE)
  if (is.numeric(numbers) && all(is.finite(numbers))) {
    if (!is.unsorted(numbers[match(lexical, values)])) return(invisible(NULL))
    stop(errorCondition(sprintf(paste(
      "`%s` holds numbers stored as text, which sort alphabetically (\"10\"",
      "before \"2\") and would put the occasions out of order. Convert it with",
      "as.numeric() first."), time),
      class = c("latents_bad_time", "latents_bad_data"), call = NULL))
  }
  # One run of digits between a prefix and a suffix that every value shares.
  pattern <- "^(\\D*)(\\d+)(\\D*)$"
  if (!all(grepl(pattern, lexical))) return(invisible(NULL))
  prefixes <- unique(sub(pattern, "\\1", lexical))
  suffixes <- unique(sub(pattern, "\\3", lexical))
  if (length(prefixes) != 1L || length(suffixes) != 1L) return(invisible(NULL))
  embedded <- as.numeric(sub(pattern, "\\2", lexical))
  if (!is.unsorted(embedded)) return(invisible(NULL))
  first <- which(diff(embedded) < 0)[[1L]]
  stop(errorCondition(sprintf(paste(
    "`%s` holds numbered labels, which sort alphabetically (\"%s\" before",
    "\"%s\") and would put the occasions out of order. Give the order with",
    "factor(levels = ), or zero-pad the numbers (\"T01\", ..., \"T10\")."), time,
    lexical[[first]], lexical[[first + 1L]]),
    class = c("latents_bad_time", "latents_bad_data"), call = NULL))
}

#' Count the free parameters of a latent transition model
#' @param n_profiles Number of profiles.
#' @param n_group_classes Number of group classes.
#' @param n_continuous Number of continuous indicators.
#' @param n_categories Category counts per categorical indicator, or `NULL`.
#' @param variance_model Variance constraint.
#' @param covariance_model Diagonal or full residual covariance.
#' @return Number of free parameters.
#' @noRd
.multilpa_count_transition_parameters <- function(n_profiles, n_group_classes,
                                                  n_continuous, n_categories,
                                                  variance_model,
                                                  covariance_model,
                                                  structure = NULL) {
  # The cross-sectional count carries the measurement model and the group-class
  # split. Its per-class profile prevalences are replaced here by a per-class
  # initial distribution and a per-class transition matrix.
  cross_sectional <- .multilpa_count_parameters(
    n_profiles, n_group_classes, n_continuous, n_categories, variance_model,
    covariance_model, structure)
  cross_sectional + n_group_classes * n_profiles * (n_profiles - 1L)
}

#' Fit a latent transition model
#'
#' @description
#' `lta()` fits a latent transition model to describe how units move between
#' unobserved states across repeated occasions. Each latent state, called a
#' profile, is a pattern in continuous, categorical, ordinal, count, or
#' censored indicators. Transition probabilities give the chance of staying in
#' a profile or moving to another between successive occasions. The function
#' estimates measurement and transition parameters together. For example, a
#' researcher might track student engagement profiles across course modules to
#' see who stays engaged and who shifts away.
#'
#' @section When to use it:
#' Use `lta()` when you have longitudinal data on the same units across
#' repeated occasions and want to ask how people move between unobserved
#' profiles over time. Cross-sectional latent class or latent profile analysis
#' fits one snapshot at a time, so it cannot estimate the probability of moving
#' from one profile to another.
#'
#' By default, `lta()` makes three assumptions:
#'
#' * The chain is first-order: the profile at one occasion depends only on the
#'   immediately preceding occasion.
#' * Transitions are time-homogeneous: the same transition matrix applies at
#'   every step.
#' * Measurement is invariant: each profile keeps the same definition across
#'   occasions and group classes.
#'
#' Options relax each of these assumptions. They also add covariate effects, a
#' mover-stayer class, complex survey designs, and Bayesian estimation.
#'
#' @section How to ask for it:
#' Call `lta()` with your indicator columns, unit ID, profile count, and
#' occasion column:
#'
#' ```
#' fit <- lta(
#'   course_engagement,
#'   vars = c("browse", "lectures", "forum_read", "forum_post", "attendance"),
#'   id = "student", n_profiles = 2, time = "sequence", n_starts = 2, seed = 1
#' )
#' ```
#'
#' The options that extend this model are listed under Arguments.
#'
#' @section Reading the result:
#' Retrieve tables with [get_results()]. The main table is `"transitions"`,
#' which has one row per group class, `from`, and `to`. Each row shows the
#' transition probability, the expected moves, and the flags `supported` and
#' `estimated`, explained under Occasions without data.
#'
#' `"initial"` gives the probability of each profile at the first occasion and
#' its prevalence over all occasions. `"profiles"` and `"responses"` describe
#' the profiles themselves, and `"assignments"` the profile of each unit at
#' each occasion.
#'
#' Profile labels are arbitrary across fits without alignment. The tables of
#' the more general models are listed under Value.
#'
#' @section Requirements:
#' `data` must be a data frame containing the indicators, the `id` column, and
#' the `time` column. `id` has no missing values, and `time` values must be
#' unique within each unit and sort in their intended order. `n_profiles` must
#' be at least `2`, or a vector of counts with one value per occasion.
#' Covariates must be complete under both values of `missing`. Specific
#' extensions add their own requirements, such as at least three occasions for
#' `order = 2`, weights for `replicate_weights`, and one group class for
#' sampling designs.
#'
#' @section Technical details:
#' ## Different numbers of profiles
#'
#' Passing a vector such as `n_profiles = c(2, 3, 3)` assigns a separate number
#' of profiles to each occasion, ordered by distinct `time` values. This
#' matches Mplus's model with one class variable per occasion,
#' `CLASSES = c1(2) c2(3) c3(3)`, where each class variable is regressed on the
#' one before.
#'
#' Measurement parameters are estimated separately at each occasion. Each
#' transition matrix has one row per profile of the occasion it leaves and one
#' column per profile of the next. A unit's missing occasion stays at its place
#' under `missing = "fiml"` or when the row is absent.
#'
#' Within an occasion, profiles are ordered by the mean, or expected category,
#' of the first indicator. The same number at two occasions does not mean the
#' same profile.
#'
#' These fits return the following tables through [get_results()]:
#'
#' * `"transitions"`, the default.
#' * `"prevalence"`, the share of the units in each profile at each occasion.
#' * `"profiles"`, `"responses"`, and `"coefficients"`.
#' * `"assignments"`, `"posteriors"`, and `"entropy"`.
#' * `"fit"` and `"starts"`.
#'
#' Their standard errors use observed information, or `"robust"` and `"opg"`,
#' holding zero-estimated probabilities fixed for the others. Only continuous
#' and categorical indicators, `variance_model`, `missing`, and start settings
#' are accepted here; other arguments are refused. [compare_models()],
#' `simulate()`, and `plot()` take these fits.
#'
#' ## Random intercept
#'
#' The model of `random_intercept = TRUE` is described in lta-random-intercept.
#'
#' ## Occasions without data
#'
#' Transitions out of a profile that nobody occupies are not estimated. If no
#' unit in a group class occupies a profile before its last occasion, that row
#' of the transition matrix is uniform by construction. The fit flags it with
#' `estimated = FALSE`, excludes it from `n_parameters`, AIC, and BIC, and
#' warns. On a basic fit, `get_results(fit, "transitions", estimated = FALSE)`
#' lists such rows.
#'
#' Nonzero origin rows with fewer than one expected outgoing move are flagged
#' as weak support (`supported = FALSE`) with a warning, and Wald inference is
#' withheld. They remain estimated and counted in criteria: the flag describes
#' support and does not declare the row unidentified. Transition tables report
#' expected moves in `origin_expected_count`. Homogeneous rows pool support
#' across their moves, while occasion-specific rows use that occasion's count.
#'
#' Under `missing = "fiml"`, additional unidentified blocks are flagged in the
#' same way:
#'
#' * Moves into an occasion with no observed indicators under
#'   `transitions = "occasion"`. After the last observed occasion such a move
#'   does not enter the likelihood. Before it, the move enters only through its
#'   product with the move out.
#' * Second-order logits when nothing is observed from occasion 3 onward under
#'   `order = 2`.
#' * The measurement block of an empty occasion under
#'   `measurement = "occasion"`.
#'
#' For second-order occasion-specific chains with an empty interior occasion,
#' the remaining logits stay counted and the parameter count is an upper bound.
#'
#' In a second-order fit, the first-order table reflects only the move into
#' occasion 2. The second-order table averages over groups and applicable
#' occasions using move-frequency weights. Its `supported` flag is false if any
#' separately fitted occasion has fewer than one expected outgoing move.
#'
#' ## Short panels
#'
#' A model is identified when the data can tell its parameters apart. Without
#' initial or transition covariates, short panels cannot do this for some
#' models:
#'
#' * Two occasions cannot identify multiple group classes or a stayer class.
#' * Three occasions cannot identify multiple freely moving group classes with
#'   occasion-specific transitions, or multiple classes in a second-order
#'   chain.
#'
#' These models are refused, because convergence cannot resolve the lack of
#' identification. Models whose chain coordinates outnumber the latent path
#' probabilities are also refused.
#'
#' ## Bootstrap
#'
#' In bootstrap resampling, resamples whose occasions or factor levels alter
#' the coefficient set are recorded as failed. Intervals use retained resamples
#' only, with a warning and the recorded reasons, and are conditional on those
#' resamples supporting the coefficients.
#'
#' Initial or transition probabilities at their numerical bound set
#' `boundary = TRUE`, and bootstrap likelihood-ratio tests refuse such fits.
#'
#' ## Sampling design and replicate weights
#'
#' The sampled units are the persons of `id`, or their clusters when `cluster`
#' is given. This is Mplus `TYPE = COMPLEX` with `STRATIFICATION`, `FINITE`,
#' and `SUBPOPULATION`. With `subpopulation`, the model is estimated from the
#' marked rows while every sampled unit stays in the design. Unit scores are
#' centered within strata.
#'
#' A design needs one group class. It cannot be combined with:
#'
#' * `random_intercept`, `random_logits`, or `known_class`.
#' * `time_model = "continuous"`.
#' * a number of profiles per occasion.
#' * the bootstrap.
#'
#' With `replicate_weights`, the full-sample `weights` are required. The model
#' is refitted under each set of weights from the main estimates, or from the
#' fit's own starts where that start does not converge. Profiles are matched on
#' the measurement, and the covariance of the coefficients is
#' `sum_r scale_r (theta_r - theta) t(theta_r - theta)`. `vcov()`,
#' [parameter_inference()], and the coefficient tables then report it, with
#' `vcov_type` `"replicate"`.
#'
#' Replicate weights carry the design, so `strata`, `fpc`, and `cluster` are
#' not given with them, while `subpopulation` can be. They are fitted with one
#' group class, for continuous indicators with diagonal covariance matrices and
#' for categorical ones. They cannot be combined with:
#'
#' * `ordinal`, `count`, or `censored`.
#' * `direct_effects` or `group_covariates`.
#' * `mover_stayer` or `constraints`.
#' * the options the design refuses.
#'
#' A replicate that does not converge or cannot be matched stops the call.
#' Replicates whose posterior probabilities overlap the fit's by less than 0.85
#' on average are counted in a warning and stay in the covariance. Mplus does
#' not take replicate weights with a mixture model.
#'
#' ## Bayesian estimation
#'
#' `estimator = "bayes"` gives the posterior distribution of the basic model:
#' first-order transitions, invariant measurement, and one group class. Each
#' unit's sequence of profiles is drawn by forward filtering and backward
#' sampling. Of the other arguments, the sampler takes only these, and any
#' other is refused:
#'
#' * `id`, `time`, and `occasions`.
#' * `categorical`, `variance_model`, and `missing`.
#' * `transitions`, `initial_covariates`, and `transition_covariates`.
#' * `seed`.
#'
#' The priors are independent:
#'
#' * `Dirichlet(class_prior)` on the initial probabilities (default 1,
#'   uniform).
#' * `Dirichlet(transition_prior)` on each row of the transition matrix
#'   (default 1, uniform).
#' * `Dirichlet(item_prior)` on the response probabilities of a categorical
#'   indicator, which may have any number of categories.
#' * `mean_prior` and `variance_prior` of [lpa()] on a continuous indicator.
#'
#' With `transitions = "occasion"`, every step has its own transition matrix
#' under the same prior, and the table names the occasion moved into in
#' `occasion`.
#'
#' With `initial_covariates`, the initial logits against the last profile are
#' linear in the covariates. With `transition_covariates`, the logits of a move
#' against staying are linear in the covariates, with the same coefficients at
#' every step. This is not combined with `transitions = "occasion"`.
#'
#' The coefficients have normal priors of mean zero and variance
#' `coefficient_prior` (default 5). The initial coefficients are differences
#' from the last profile of independent coefficients of half that variance, one
#' set per profile. The prior therefore does not depend on which profile is
#' last.
#'
#' The coefficients are drawn by a Metropolis-Hastings step, which proposes
#' candidate values and accepts or rejects them. The proposal is a t
#' distribution at the mode of their conditional density, and `what = "chains"`
#' gives the share of proposals accepted.
#'
#' The result has the tables described for `estimator` in [lca()]. Its
#' parameters are:
#'
#' * `initial`, `response_probability`, `mean`, and `variance`.
#' * `transition`, from profile `class` to profile `to`.
#' * `initial_coefficient`, of profile `class` against the last, with
#'   covariates only.
#' * `transition_coefficient`, of the move from `class` to `to` against
#'   staying, with covariates only.
#'
#' The two kinds of coefficients name the covariate or `(Intercept)` in
#' `indicator`. With covariates, `initial` and `transition` are averages over
#' the units and over the moves. `what = "posteriors"` has one row per row of
#' `data`, with the probabilities of the profiles at that occasion given all of
#' the unit's occasions.
#'
#' @param data A data frame containing the indicators and the group identifier.
#' @param vars Names of the indicator columns. Columns not listed in
#'   `categorical`, `ordinal`, `count`, or `censored` are treated as continuous.
#' @param id Name of the column identifying each unit, such as a student or
#'   person, across occasions. Values must be character, factor, or numeric
#'   without missing values, and this argument is required.
#' @param n_profiles Number of profiles, at least `2`. Supplying one value per
#'   occasion, such as `c(2, 3, 3)`, fits a model where the number of profiles
#'   can differ by occasion; see Different numbers of profiles.
#' @param time Column giving each row's occasion within its unit. This argument
#'   is required, and values must be unique within each unit. Values must sort in
#'   their intended order: numbers numerically, factors by level, text
#'   alphabetically. The values `"T2"` and `"T10"` are therefore refused; use a
#'   factor or zero-pad.
#' @param n_group_classes Number of mover group classes, defaulting to `1L`.
#'   With `1`, every unit follows the same initial and transition probabilities.
#'   Higher values fit a mixture of transition models with class-specific initial
#'   and transition distributions. When `mover_stayer = TRUE`, this counts mover
#'   classes only.
#' @param variance_model Whether profiles share the variances of continuous
#'   indicators.
#'   * `"varying"` (default): Separate variances or covariance matrices per
#'     profile.
#'   * `"equal"`: One variance or covariance structure for all profiles, so they
#'     differ only in their means. It uses fewer parameters and is less prone to
#'     a variance collapsing towards zero.
#' @param n_starts Number of EM starts, defaulting to `10L`. The first start
#'   uses deterministic Ward clustering and the rest are random. The selected
#'   start need not have converged, so check `converged`. See Starts and
#'   convergence under [multilpa()].
#' @param max_iter Maximum EM updates per start, defaulting to `5000L`. The fit
#'   warns when its reported start stopped short. Setting `max_iter = 0`
#'   evaluates starting values without updating them and reports
#'   `converged = FALSE`.
#' @param tol Convergence tolerance, defaulting to `1e-10`. EM stops when a
#'   step changes the log likelihood by at most `tol` times the number of
#'   observed indicator values.
#' @param min_variance Lower bound on every variance or full-covariance
#'   eigenvalue. `NULL` (default) uses `1e-6` times the smallest sample variance
#'   of the continuous indicators on the fitted scale. A number sets an absolute
#'   bound in squared indicator units. An estimate at the bound is a boundary
#'   solution and warns.
#' @param seed Optional integer seed for reproducibility. The caller's
#'   random-number state is restored when the function exits.
#' @param missing What happens to missing indicator values. Covariates must be
#'   complete in both cases. See Occasions without data.
#'   * `"error"` (default): Stops and names affected indicators.
#'   * `"fiml"`: Retains all rows and fits each row on its observed indicators
#'     under missing-at-random assumptions. A row with no observed indicator
#'     keeps its place in the sequence.
#' @param covariance_model Whether continuous indicators are correlated within
#'   a profile. Together with `variance_model`, it gives the structures VVI
#'   (varying, diagonal), EEI (equal, diagonal), VVV (varying, full), and EEE
#'   (equal, full).
#'   * `"diagonal"` (default): Assumes within-profile independence.
#'   * `"full"`: Estimates within-profile covariances, one matrix per profile or
#'     one shared matrix as `variance_model` says.
#' @param categorical Names of indicators modelled with profile-specific
#'   response probabilities across observed categories. Binary, ordered, and
#'   unordered indicators share this parameterization, and naming a subset of
#'   `vars` fits a mixed-mode model.
#' @param min_probability Lower bound on every categorical response
#'   probability, defaulting to `1e-10`.
#' @param occasions How a unit's rows map onto occasions. The two values agree
#'   when every unit is observed at every value of `time`. Both count occasions
#'   from each unit's own first row, also for occasion-specific transitions and
#'   measurement.
#'   * `"observed"` (default): Numbers each unit's rows consecutively, so a
#'     transition always links two adjacent rows whatever the gap in time.
#'   * `"grid"`: Places rows on the grid of all `time` values seen in the data. A
#'     skipped value is still passed through by a transition but has no
#'     measurement.
#' @param select_start Which start is reported as the primary fit.
#'   `get_results(fit, "starts")` reports every start.
#'   * `"likelihood"` (default): The highest log likelihood, preferring a
#'     converged start on ties within tolerance.
#'   * `"converged"`: The highest log likelihood among converged starts, or among
#'     all starts if none converged.
#' @param transitions Whether transition probabilities are constant across
#'   moves. See Occasions without data.
#'   * `"homogeneous"` (default): One transition matrix for every move.
#'   * `"occasion"`: A separate matrix per move, with
#'     `n_profiles * (n_profiles - 1)` extra parameters per group class for each
#'     added move.
#' @param transition_covariates Names of columns shifting, for each origin
#'   profile, the log odds of moving to each other profile relative to staying,
#'   evaluated at the destination occasion. Factors expand to indicator columns
#'   after dropping unused levels. Under `occasions = "grid"`, skipped positions
#'   have no covariate row and are refused. Use `"observed"`, or add the skipped
#'   rows with their covariate values and missing indicators under
#'   `missing = "fiml"`.
#' @param initial_covariates Names of columns shifting initial profile log odds
#'   relative to the last profile, read at each unit's first occasion. Factors
#'   expand as in `transition_covariates`, and the default `character()` includes
#'   no covariates.
#' @param measurement Whether profile definitions stay fixed over time. See
#'   lta-options.
#'   * `"invariant"` (default): Shares parameters across occasions.
#'   * `"occasion"`: Estimates them separately per occasion, so the same label
#'     need not mean the same thing at two occasions.
#'   * `list(occasion = c("y1", "y2"))`: Partial invariance, with only the named
#'     indicators estimated per occasion.
#'   * `"perfect"`: Takes the categories of a single observed-state indicator as
#'     the profiles.
#' @param order Chain order.
#'   * `1` (default): Conditions on the immediately preceding occasion.
#'   * `2`: Conditions on the prior two occasions from occasion 3 onward, keeping
#'     the first transition first-order. It requires at least three occasions.
#' @param model Optional covariance code among mclust's 14 structures (`"EII"`,
#'   `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`, `"VVI"`, `"EEE"`, `"VEE"`, `"EVE"`,
#'   `"VVE"`, `"EEV"`, `"VEV"`, `"EVV"`, `"VVV"`), explained under [multilpa()].
#'   `NULL` (default) follows `variance_model` and `covariance_model`. When
#'   supplied alongside them, `model` takes precedence and the other two are
#'   ignored. The basic fit (see Value) gives standard errors for EEI, VVI, EEE,
#'   and VVV only; the extended fit gives them for every structure.
#' @param mover_stayer Logical indicator, defaulting to `FALSE`. Setting `TRUE`
#'   adds a stayer class, reported as `"stayers"`, whose units never change
#'   profile and have their own initial distribution.
#' @param weights Optional column name holding one constant sampling weight per
#'   `id` for pseudo maximum likelihood with sandwich standard errors, as under
#'   [multilpa()]. The model-implied initial and transition tables then average
#'   the units with their weights. `NULL` (default) weights every unit equally.
#' @param ordinal,count,censored Names of indicators modelled as ordinal, as
#'   counts, or as censored normal, as under [multilpa()]. Censoring is at the
#'   observed bounds. With `measurement = "occasion"` their parameters are
#'   estimated per occasion. A random-intercept model takes only
#'   adjacent-category ordinal indicators and Poisson counts. Read them with
#'   `get_results(fit, "ordinal")`, `"count_means"`, and `"censored"`.
#' @param count_model `"poisson"` (default), `"negative_binomial"`,
#'   `"zero_inflated_poisson"`, or `"zero_inflated_negative_binomial"`.
#' @param count_dispersion `"varying"` (default) or `"equal"` across profiles.
#' @param censoring `"below"` (default), `"above"`, `"both"`, or a named
#'   vector.
#' @param ordinal_model `"adjacent"` (default) or `"cumulative"`.
#' @param link The link of the cumulative model, `"logit"` (default) or
#'   `"probit"`.
#' @param drop_empty Logical, defaulting to `TRUE`. Estimation is the same
#'   either way, and fits with different settings are not compared.
#'   * `TRUE`: Excludes empty rows and all-empty units from sample sizes,
#'     entropies, and classification tables, as in Mplus. Their rows stay in the
#'     assignment tables with `NA`.
#'   * `FALSE`: Includes them in entropies, tables, and group counts. In
#'     transition models it counts all positive-weight rows in individual-level
#'     BIC, whereas the default counts rows with observed indicators.
#' @param search Starting-value search strategy. Unlike [multilpa()], `lta()`
#'   does not pick the default by covariance structure.
#'   * `"kmeans"` (default): Runs all `n_starts` starts to convergence.
#'   * `"emEM"`: Screens `n_screen` starts with short EM runs, then converges the
#'     first start plus the best remaining starts up to `n_starts`.
#' @param n_screen Pool size for `search = "emEM"`, defaulting to five times
#'   `n_starts` (at least `n_starts`). It is refused under the default
#'   `search = "kmeans"`.
#' @param acceleration Controls EM acceleration, defaulting to `"squarem"`,
#'   which usually lowers iteration counts without decreasing likelihood, with
#'   `"none"` selecting plain EM.
#' @param cores Number of processor cores used across starts, defaulting to
#'   `1L`. With `seed`, results match single-core execution. For comparing
#'   multiple models, pass `cores` to [enumerate_classes()] instead.
#' @param random_intercept Logical flag, defaulting to `FALSE`. Setting `TRUE`
#'   fits the random-intercept latent transition model of Muthen and Asparouhov
#'   (2022), where stable between-unit differences are carried by the intercept
#'   and not by staying in a profile. It takes binary, ordinal, count, and
#'   continuous indicators and a part of the options, described in
#'   lta-random-intercept.
#' @param screen_iter Short EM iteration budget per screened start under
#'   `search = "emEM"`, defaulting to `20` (at most `max_iter`). Each screened
#'   start stops at the end of the accelerated EM cycle reaching `screen_iter`,
#'   at most two iterations later. With `n_screen` and `n_starts` it otherwise
#'   corresponds to Mplus STARTS = n_screen n_starts; STITERATIONS = screen_iter.
#'   Latent GOLD's `sets` and `iterations` are close, but add a second stage for
#'   the best tenth.
#' @param known_class Optional column name giving an observed unit-level
#'   grouping constant across occasions (Mplus `KNOWNCLASS`). Initial and
#'   transition probabilities are estimated freely within each known class while
#'   measurement parameters are shared. See lta-options.
#' @param constraints Optional data frame specifying fixed or equal initial and
#'   transition probabilities, with one row per probability. It needs homogeneous
#'   transitions and one group class (see latents-constraints). With group
#'   classes, it is a table of the logits held equal across them (see
#'   lta-options). Its columns are:
#'   * `parameter`: `"initial"` or `"transition"`.
#'   * `from`: The origin profile, `NA` for an initial probability.
#'   * `to`: The profile of an initial probability, or the destination of a move.
#'   * `value` or `equal`: The fixed value, or the label of an equality set.
#' @param group_covariates Unit-level columns constant within each unit that
#'   predict group-class membership via multinomial logit, with class 1 as
#'   reference. Requires at least two group classes. See lta-options.
#' @param direct_effects Character vector of `"y ~ z"` terms specifying direct
#'   covariate effects on indicators within every profile, read per row, as under
#'   [multilpa()]. See lta-options.
#' @param time_model How time enters the model.
#'   * `"discrete"` (default): Only the order of the occasions counts.
#'   * `"continuous"`: Transition intensities in continuous time, for unequal
#'     observation intervals. `time` then holds the times of observation. See
#'     lta-continuous-time.
#' @param cluster Optional column naming each unit's cluster. With multiple
#'   group classes, the group classes are classes of clusters, shared by all
#'   units of a cluster (Mplus `BETWEEN = cb`). With one group class, clusters
#'   only define the units for robust covariance. See lta-options.
#' @param random_logits Optional specification of cluster-level normal random
#'   effects on `"initial"` logits and one of `"transition"` or `"destination"`
#'   logits. It needs `cluster`. See lta-random-logits.
#' @param transition_structure Pattern for homogeneous single-class
#'   transitions. A structure is fitted as the `constraints` table it stands for
#'   and is not combined with `constraints`.
#'   * `"free"` (default): No pattern.
#'   * `"symmetric"`: Moving from profile i to j is as probable as moving from j
#'     to i.
#'   * `"tridiagonal"`: Non-adjacent moves are fixed at `min_probability`.
#'     Adjacency refers to the profiles as the fit numbers them, which depends on
#'     the start, so use several starts.
#'   * `"equal_moves"`: Every off-diagonal probability is equal.
#' @param strata,fpc,subpopulation Columns of a complex survey design.
#'   Estimates match the fit without the design, while standard errors use the
#'   design-based sandwich (`vcov_type = "robust"`). See Sampling design and
#'   replicate weights.
#'   * `strata`: The stratum of each unit.
#'   * `fpc`: The finite population correction, read as sampling fractions if all
#'     are at most `1` and otherwise as population sizes.
#'   * `subpopulation`: The rows of the subpopulation, marked `TRUE` or `1`.
#' @param replicate_weights,replicate_scale Replicate weight columns and
#'   scaling specification alongside full-sample `weights`, one per `id`.
#'   [multilpa()] documents the scale for each replication method. See Sampling
#'   design and replicate weights.
#' @param estimator Estimation engine, `"ml"` (default) for maximum likelihood
#'   or `"bayes"` for Gibbs sampling of the basic model. See Bayesian estimation.
#' @param ... Additional sampler settings accepted only when
#'   `estimator = "bayes"` (`n_chains`, `n_iter`, `burn_in`, `thin`,
#'   `class_prior`, `transition_prior`, `item_prior`, `mean_prior`,
#'   `variance_prior`, `coefficient_prior`, and `pivot`), as in [lca()] and
#'   [lpa()].
#' @return
#' The function returns a fitted model object whose class depends on the
#' specification. The main fits and their [get_results()] tables are listed
#' here.
#'
#' The basic fit has these tables:
#'
#' * `"transitions"`, `"initial"`, `"profiles"` (also `as.data.frame(fit)`),
#'   and `"responses"`.
#' * `"assignments"`, `"sequences"`, `"sequence_summary"`, and
#'   `"sequence_lengths"`.
#' * `"classification"`, `"entropy"`, `"information_criteria"`, and `"starts"`.
#'
#' The extended transition fit results from any of these options:
#'
#' * occasion-specific transitions, transition or initial covariates,
#'   non-invariant measurement, `order = 2`, or `mover_stayer = TRUE`.
#' * `weights` or `cluster`.
#' * ordinal, count, or censored indicators.
#' * `group_covariates`, `direct_effects`, or logit constraints.
#'
#' Its parameter tables label profiles and group classes `"profile_1"`,
#' `"group_class_1"`, and so on, where the basic fit numbers them. It has these
#' tables:
#'
#' * `"transitions"` (also `as.data.frame(fit)`): The model-implied
#'   probabilities, per occasion where they differ.
#' * `"transition_coefficients"` and `"initial_coefficients"`: Logits with Wald
#'   standard errors, confidence limits, and odds ratios.
#' * `"initial"`, `"profiles"`, `"group_classes"` (with the stayers),
#'   `"group_coefficients"`, and `"direct_effects"`.
#' * `"assignments"`, `"posteriors"`, `"entropy"`, `"information_criteria"`,
#'   `"fit"`, and `"starts"`.
#'
#' The random-intercept fit (`random_intercept = TRUE`) has the tables of the
#' options and indicators used:
#'
#' * `"transitions"` (also `as.data.frame(fit)`), `"initial"`,
#'   `"group_classes"`, and `"second_order_transitions"`.
#' * `"loadings"`, `"responses"`, `"ordinal"`, `"count_means"`, `"profiles"`,
#'   `"direct_effects"`, and `"group_coefficients"`. Response and category
#'   probabilities and mean counts are averaged over the random intercept.
#' * `"coefficients"`: Every parameter on its estimation scale.
#' * `"random_intercepts"`: The posterior mean and standard deviation of each
#'   unit's intercept.
#' * `"assignments"`, `"posteriors"`, `"entropy"`, `"information_criteria"`,
#'   `"fit"`, and `"starts"`.
#'
#' Its tables carry Wald standard errors and confidence limits from the
#' observed information. With `vcov_type = "robust"` or `"opg"` they come from
#' the sandwich or the outer product of the scores.
#'
#' Standard methods include `summary()`, `coef()`, `vcov()`, `logLik()`, and
#' `nobs()`. For the basic and extended fits, these functions are also
#' available:
#'
#' * [plot_transitions()] draws the transition probabilities, and
#'   [plot_sequences()] draws the sequences.
#' * [get_viterbi()] and [get_filtered()] decode the sequences.
#' * [parameter_inference()] gives Wald or bootstrap standard errors.
#' * [bootstrap_lrt()] compares nested fits.
#'
#' A random-intercept fit takes none of these six verbs, nor
#' [enumerate_classes()]. For it, `plot(fit)` draws its transition
#' probabilities and [get_tna()] returns them as a transition network.
#' @references
#' Muthen, B., & Asparouhov, T. (2022). Latent transition analysis with random
#' intercepts (RI-LTA). _Psychological Methods_, 27(1), 1-16.
#' \doi{10.1037/met0000370}
#' @seealso
#' * [get_results()] for transition tables and assignments.
#' * [plot_transitions()] and [plot_sequences()] for visualising transitions
#'   and sequences.
#' * [multilpa()] for the cross-sectional measurement model.
#' * [enumerate_classes()] for comparing numbers of profiles.
#' @examples
#' # Model engagement transitions across each student's course sequence.
#' fit <- lta(
#'   course_engagement,
#'   vars = c("browse", "lectures", "forum_read", "forum_post", "attendance"),
#'   id = "student", n_profiles = 2, time = "sequence", n_starts = 2, seed = 1
#' )
#' get_results(fit, what = "transitions")
#' summary(fit)
#' @export
lta <- function(data, vars, id, n_profiles, time,
                            n_group_classes = 1L,
                            variance_model = c("varying", "equal"),
                            n_starts = 10L, max_iter = 5000L, tol = 1e-10,
                            min_variance = NULL, seed = NULL,
                            missing = c("error", "fiml"),
                            covariance_model = c("diagonal", "full"),
                            categorical = character(), min_probability = 1e-10,
                            occasions = c("observed", "grid"),
                            select_start = c("likelihood", "converged"),
                            transitions = c("homogeneous", "occasion"),
                            transition_covariates = character(),
                            initial_covariates = character(),
                            measurement = c("invariant", "occasion", "perfect"),
                            order = 1L, model = NULL, mover_stayer = FALSE,
                            weights = NULL, ordinal = character(),
                            count = character(),
                            count_model = c("poisson", "negative_binomial",
                                            "zero_inflated_poisson",
                                            "zero_inflated_negative_binomial"),
                            count_dispersion = c("varying", "equal"),
                            censored = character(),
                            censoring = c("below", "above", "both"),
                            ordinal_model = c("adjacent", "cumulative"),
                            link = c("logit", "probit"),
                            drop_empty = TRUE, search = c("kmeans", "emEM"),
                            n_screen = NULL,
                            acceleration = c("squarem", "none"), cores = 1L,
                            random_intercept = FALSE, screen_iter = NULL,
                            known_class = NULL, constraints = NULL,
                            group_covariates = character(),
                            direct_effects = character(),
                            time_model = c("discrete", "continuous"),
                            cluster = NULL, random_logits = NULL,
                            transition_structure = c("free", "symmetric",
                                                     "tridiagonal", "equal_moves"),
                            strata = NULL, fpc = NULL, subpopulation = NULL,
                            estimator = c("ml", "bayes"), ...,
                            replicate_weights = NULL, replicate_scale = NULL) {
  .latents_check_data_frame(data, substitute(data))
  if (identical(.latents_match_arg(estimator, c("ml", "bayes"), "estimator"), "bayes")) {
    # Gibbs sampling of the basic model (R/bayes-gibbs-lta.R). The arguments
    # the sampler shares with the maximum likelihood engine are passed as
    # given; any other one given in the call is refused by name.
    given <- setdiff(names(as.list(match.call(expand.dots = FALSE)))[-1L],
                     c("data", "vars", "n_profiles", "estimator", "..."))
    shared <- intersect(given, names(formals(.latents_bayes_lta)))
    other <- setdiff(given, shared)
    return(.latents_bayes_dispatch(
      data, vars, n_profiles, c(mget(shared, envir = environment()), list(...)),
      stats::setNames(rep(TRUE, length(other)), other), match.call(),
      engine = .latents_bayes_lta))
  }
  if (...length() > 0L) {
    stop(errorCondition(sprintf(paste(
      "%s: not %s of `lta()`. The sampler's settings (`n_chains`, `n_iter`,",
      "the priors) are taken with `estimator = \"bayes\"` only."),
      paste(sprintf("`%s`", ...names() %||% rep("", ...length())), collapse = ", "),
      if (...length() == 1L) "an argument" else "arguments"),
      class = "latents_bad_argument", call = NULL))
  }
  # A sampling design (R/survey-design.R) changes the variance only: the
  # model is fitted without it, to the rows of the subpopulation when one is
  # named, and its sandwich is then the design's.
  if (!is.null(strata) || !is.null(fpc) || !is.null(subpopulation) ||
      !is.null(replicate_weights) || !is.null(replicate_scale)) {
    return(.lta_design_fit(match.call(), parent.frame(), data, strata, fpc,
                           subpopulation, replicate_weights, replicate_scale))
  }
  # One number of profiles per occasion (R/lta-occasion-profiles.R).
  if (length(n_profiles) > 1L) {
    fitting_call <- match.call()
    supplied <- intersect(names(as.list(fitting_call)), names(formals(.lop_fit)))
    fit <- do.call(.lop_fit, c(mget(supplied, envir = environment()),
                               list(call = fitting_call)), quote = TRUE)
    return(.latents_keep_data(fit, data))
  }
  # Setup forces the public arguments and draws every start in its seed frame.
  # It is called with the formals as symbols so that a condition raised while
  # validating the input names the arguments instead of embedding the data.
  fitting_call <- match.call()
  formals_as_symbols <- lapply(
    stats::setNames(nm = setdiff(names(formals(sys.function())),
                                 c("estimator", "...", "strata", "fpc",
                                   "subpopulation", "replicate_weights",
                                   "replicate_scale"))), as.symbol)
  setup_call <- as.call(c(list(quote(.lta_setup)), formals_as_symbols,
                          list(call = quote(fitting_call))))
  plan <- eval(setup_call, environment())
  fit <- .lta_run_plan(plan, cores)
  if (!is.null(known_class)) fit <- .lta_known_finish(fit, data, known_class)
  .latents_keep_data(fit, data)
}

#' Prepare a latent transition fit without running its starts
#' @inheritParams lta
#' @param call The public fitting call to retain on the result.
#' @return A prepared start plan with a runner and a parent-side finaliser.
#' @noRd
.lta_setup <- function(data, vars, id, n_profiles, time,
                            n_group_classes = 1L,
                            variance_model = c("varying", "equal"),
                            n_starts = 10L, max_iter = 5000L, tol = 1e-10,
                            min_variance = NULL, seed = NULL,
                            missing = c("error", "fiml"),
                            covariance_model = c("diagonal", "full"),
                            categorical = character(), min_probability = 1e-10,
                            occasions = c("observed", "grid"),
                            select_start = c("likelihood", "converged"),
                            transitions = c("homogeneous", "occasion"),
                            transition_covariates = character(),
                            initial_covariates = character(),
                            measurement = c("invariant", "occasion", "perfect"),
                            order = 1L, model = NULL, mover_stayer = FALSE,
                            weights = NULL, ordinal = character(),
                            count = character(),
                            count_model = c("poisson", "negative_binomial",
                                            "zero_inflated_poisson",
                                            "zero_inflated_negative_binomial"),
                            count_dispersion = c("varying", "equal"),
                            censored = character(),
                            censoring = c("below", "above", "both"),
                            ordinal_model = c("adjacent", "cumulative"),
                            link = c("logit", "probit"),
                            drop_empty = TRUE, search = c("kmeans", "emEM"),
                            n_screen = NULL, screen_iter = NULL,
                            acceleration = c("squarem", "none"), cores = 1L,
                            random_intercept = FALSE, known_class = NULL,
                            constraints = NULL, group_covariates = character(),
                            direct_effects = character(),
                            time_model = c("discrete", "continuous"), cluster = NULL,
                            random_logits = NULL,
                            transition_structure = c("free", "symmetric",
                                                     "tridiagonal", "equal_moves"),
                            call = NULL) {
  cores <- .latents_check_cores(cores)
  time_model <- .latents_match_formal(time_model)
  # Whether the caller chose an acceleration or left the default.
  acceleration_chosen <- length(acceleration) == 1L
  acceleration <- .latents_match_formal(acceleration)
  count_model <- .latents_match_formal(count_model)
  count_dispersion <- .latents_match_formal(count_dispersion)
  .latents_warn_unused_count_arguments(count, count_model, count_dispersion)
  censoring <- .latents_resolve_censoring(censored, censoring)
  ordinal_model <- .latents_match_formal(ordinal_model)
  link <- .latents_match_formal(link)
  .latents_check_ordinal_model(ordinal, ordinal_model, link)
  .multilpa_check_drop_empty(drop_empty)
  select_start <- .latents_match_formal(select_start)
  search <- .latents_match_formal(search)
  transitions <- .latents_match_formal(transitions)
  # A list names the indicators measured afresh at each occasion; the others
  # stay invariant (partial measurement invariance, R/lta-measurement.R).
  partial <- .lta_partial_items(measurement, vars)
  measurement_model <- if (is.null(partial)) .latents_match_formal(measurement) else
    partial$model
  if (!is.numeric(order) || length(order) != 1L || !order %in% c(1, 2)) {
    stop(errorCondition("`order` must be 1 or 2.", class = "latents_bad_argument",
                        call = NULL))
  }
  .latents_require("`mover_stayer` must be TRUE or FALSE" = isTRUE(mover_stayer) ||
                     isFALSE(mover_stayer))
  general <- mover_stayer || order == 2 || !identical(transitions, "homogeneous") ||
    length(transition_covariates) > 0L || length(initial_covariates) > 0L ||
    !identical(measurement_model, "invariant") || !is.null(weights) ||
    length(ordinal) > 0L || length(count) > 0L || length(censored) > 0L ||
    length(group_covariates) > 0L || length(direct_effects) > 0L
  # Logits held equal across group classes and group classes of clusters are
  # the general engine's (R/lta-group-constraints.R).
  logit_constraints <- .lta_logit_constraints(constraints, n_group_classes)
  general <- general || logit_constraints || !is.null(cluster)
  .latents_check_extra_arguments(vars, categorical, ordinal, count, censored = censored)
  .latents_check_data_frame(data)
  # Classed, as multilpa() classes the same mistakes: a bare stopifnot() raised
  # an unclassed "is.character(id) is not TRUE" for `id = NULL`, and a missing
  # `id` or `time` R's own missing-argument error (audit 2026-11-01).
  id_given <- !missing(id)
  time_given <- !missing(time)
  .latents_require(
    "`vars` must be a character vector of column names" = is.character(vars),
    "`id` must be a single column name; a transition model needs the units whose occasions it orders" =
      id_given && is.character(id) && length(id) == 1L && !is.na(id),
    "`categorical` must be a character vector of indicator names" =
      is.character(categorical) && !anyNA(categorical),
    "`min_probability` must be a single number in (0, 1)" =
      is.numeric(min_probability) && length(min_probability) == 1L &&
      is.finite(min_probability) && min_probability > 0 &&
      min_probability < 1,
    "`time` must be supplied; a transition model is defined by the ordering" =
      time_given && !is.null(time))
  if (is.null(call)) call <- match.call()
  variance_model <- .latents_match_formal(variance_model)
  covariance_model <- .latents_match_formal(covariance_model)
  missing <- .latents_match_formal(missing)
  occasions <- .latents_match_formal(occasions)
  # `model` names the covariance structure in mclust's three letters, as in
  # multilpa(); NULL keeps the `variance_model` x `covariance_model` choice.
  structure <- NULL
  if (!is.null(model)) {
    if (!is.character(model) || length(model) != 1L ||
        !model %in% .multilpa_structures()) {
      stop(errorCondition(sprintf("`model` must be one of %s.",
        paste(sprintf("\"%s\"", .multilpa_structures()), collapse = ", ")),
        class = "latents_bad_argument", call = NULL))
    }
    pieces <- .multilpa_structure_arguments(model)
    structure <- .multilpa_resolve_structure(variance_model, covariance_model,
                                             pieces$volume, pieces$shape,
                                             pieces$orientation)
    if (.multilpa_is_ellipsoidal(structure)) covariance_model <- "full"
    if (structure %in% c("EEI", "EEE")) variance_model <- "equal"
    if (structure %in% c("VVI", "VVV")) variance_model <- "varying"
    .multilpa_reset_structure_log()
  }
  # The data contract is checked BEFORE the ordering column. Reversed, a missing
  # group column surfaced as an internal `split()` failure ("group length is 0
  # but data length > 0") instead of this package's own classed error.
  .multilpa_check_arguments(data, vars, id, n_profiles, n_group_classes,
                            n_starts, max_iter, tol, min_variance,
                            min_probability, seed, categorical)
  # Fixed and equal initial and transition probabilities
  # (R/transition-constraints.R): the homogeneous engine, one group class.
  # A named structure of the transition matrix is written as that table
  # (R/transition-structure.R).
  transition_structure <- .latents_match_formal(transition_structure)
  constraints <- .lta_structure_constraints(transition_structure, constraints,
                                            n_profiles, min_probability)
  transition_constraints <- NULL
  if (!is.null(constraints) && !logit_constraints) {
    .lta_check_constraint_options(c(
      "`n_group_classes` above 1" = n_group_classes > 1L,
      "`known_class`" = !is.null(known_class),
      "`random_intercept`" = isTRUE(random_intercept),
      "`cluster`" = !is.null(cluster),
      "`transitions = \"occasion\"`, `order = 2`, `mover_stayer`, covariates, `measurement` other than \"invariant\", `weights`, `ordinal`, `count`, `censored`, `group_covariates` or `direct_effects`" = general))
    transition_constraints <- .lta_compile_constraints(constraints, n_profiles,
                                                       min_probability)
  }
  time_values <- .multilpa_time_values(data, time, id, vars)
  .lta_known_check(known_class, data, vars, id, time, c(
    "`n_group_classes` above 1" = n_group_classes > 1L,
    "`random_intercept`" = isTRUE(random_intercept),
    "`transitions = \"occasion\"`, `order = 2`, `mover_stayer`, covariates, `measurement` other than \"invariant\", `weights`, `ordinal`, `count`, `group_covariates`, `direct_effects`, `cluster` or logit `constraints`" = general))
  .latents_require("`random_intercept` must be TRUE or FALSE" =
                     isTRUE(random_intercept) || isFALSE(random_intercept))
  if (!is.null(random_logits)) {
    # Normal random effects of clusters on the logits (R/lta-random-logits.R).
    .lrl_check_options(c(
      "`n_group_classes` above 1" = n_group_classes > 1L,
      "`known_class`" = !is.null(known_class),
      "`random_intercept`" = isTRUE(random_intercept),
      "`time_model = \"continuous\"`" = identical(time_model, "continuous"),
      "`transitions = \"occasion\"`" = !identical(transitions, "homogeneous"),
      "`measurement` other than \"invariant\"" = !identical(measurement_model, "invariant"),
      "`order = 2`" = order == 2, "`mover_stayer = TRUE`" = mover_stayer,
      "`weights`" = !is.null(weights),
      "`ordinal`, `count` or `censored`" =
        length(ordinal) + length(count) + length(censored) > 0L,
      "`covariance_model = \"full\"` or `model`" =
        !identical(covariance_model, "diagonal") || !is.null(structure),
      "`group_covariates`" = length(group_covariates) > 0L,
      "`direct_effects`" = length(direct_effects) > 0L,
      "a `constraints` table of probabilities" =
        !is.null(constraints) && !logit_constraints))
    return(.lrl_setup(
      list(data = data, vars = vars, id = id, time = time, n_profiles = n_profiles,
           n_group_classes = 1L, variance_model = variance_model, n_starts = n_starts,
           max_iter = max_iter, tol = tol, min_variance = min_variance, seed = seed,
           categorical = categorical, min_probability = min_probability,
           occasions = occasions, transitions = "homogeneous",
           transition_covariates = transition_covariates,
           initial_covariates = initial_covariates, measurement_model = "invariant",
           select_start = select_start, call = call, missing = missing,
           drop_empty = drop_empty, search = search, n_screen = n_screen,
           screen_iter = screen_iter, acceleration = acceleration,
           constraints = if (logit_constraints) constraints),
      data, id, cluster, random_logits, tol, max_iter, n_starts, seed, select_start,
      call))
  }
  if (identical(time_model, "continuous")) {
    # The profile moves in continuous time between observations made at the
    # units' own times (R/lta-continuous-time.R).
    .lta_ct_check_options(c(
      "`n_group_classes` above 1" = n_group_classes > 1L,
      "`known_class`" = !is.null(known_class),
      "`constraints`" = !is.null(constraints),
      "`cluster`" = !is.null(cluster),
      "`random_intercept`" = isTRUE(random_intercept),
      "`occasions = \"grid\"`" = !identical(occasions, "observed"),
      "`transitions = \"occasion\"`" = !identical(transitions, "homogeneous"),
      "`initial_covariates`" = length(initial_covariates) > 0L,
      "`measurement` other than \"invariant\"" = !identical(measurement_model, "invariant"),
      "`group_covariates`" = length(group_covariates) > 0L,
      "`direct_effects`" = length(direct_effects) > 0L,
      "`order = 2`" = order == 2, "`mover_stayer = TRUE`" = mover_stayer,
      "`weights`" = !is.null(weights),
      "`covariance_model = \"full\"`" = !identical(covariance_model, "diagonal"),
      "`model`" = !is.null(structure),
      "`ordinal`, `count` or `censored`" =
        length(ordinal) + length(count) + length(censored) > 0L,
      "`search = \"emEM\"`, `n_screen` or `screen_iter`" =
        !identical(search, "kmeans") || !is.null(n_screen) || !is.null(screen_iter),
      # Its EM is not accelerated: that is what the default and "none" run.
      "`acceleration = \"squarem\"` (its EM is not accelerated)" =
        acceleration_chosen && identical(acceleration, "squarem"),
      "`drop_empty = FALSE`" = !isTRUE(drop_empty)))
    return(.lta_ct_setup(data, vars, id, time, n_profiles, n_starts, max_iter, tol,
                         seed, missing, categorical, min_probability, select_start,
                         variance_model, min_variance, transition_covariates,
                         time_values, call))
  }
  if (random_intercept) {
    .lta_ri_check_options(c(
      "`cluster`" = !is.null(cluster),
      "a `constraints` table of logits" = logit_constraints,
      "`measurement = \"perfect\"`" = identical(measurement_model, "perfect"),
      "`covariance_model = \"full\"`" = !identical(covariance_model, "diagonal"),
      "`model`" = !is.null(structure),
      "a `count_model` other than \"poisson\"" = !identical(count_model, "poisson"),
      "`censored`" = length(censored) > 0L,
      "`ordinal_model = \"cumulative\"`" = identical(ordinal_model, "cumulative"),
      "`search = \"emEM\"`, `n_screen` or `screen_iter`" =
        !identical(search, "kmeans") || !is.null(n_screen) ||
        !is.null(screen_iter),
      "`acceleration = \"none\"`" = identical(acceleration, "none"),
      "`drop_empty = FALSE`" = !isTRUE(drop_empty),
      "a `min_probability` other than the default" =
        !identical(as.numeric(min_probability), formals(lta)$min_probability),
      .lta_ri_uncompared(order, mover_stayer, measurement_model, direct_effects,
                         n_group_classes, group_covariates)))
    return(.lta_ri_setup(data, vars, id, time, n_profiles, n_starts, max_iter, tol,
                         seed, missing, categorical, min_probability, occasions,
                         select_start, drop_empty, time_values, call,
                         ordinal = ordinal, count = count,
                         variance_model = variance_model,
                         min_variance = min_variance, weights = weights,
                         transitions = transitions,
                         transition_covariates = transition_covariates,
                         initial_covariates = initial_covariates,
                         mover_stayer = mover_stayer, order = order,
                         measurement_model = measurement_model,
                         occasion_items = partial$items,
                         direct_effects = direct_effects,
                         group_covariates = group_covariates,
                         n_group_classes = as.integer(n_group_classes)))
  }
  if (general) {
    # The general engine: transitions per occasion or covariate, covariate
    # initial distribution, or measurement per occasion.
    if (n_profiles < 2L) {
      stop(errorCondition(
        "`n_profiles` must be at least two; a single profile has nothing to move between.",
        class = "latents_bad_transition", call = NULL))
    }
    return(.lta_setup_general(data, vars, id, time, n_profiles, n_group_classes,
                            variance_model, n_starts, max_iter, tol, min_variance,
                            seed, categorical, min_probability, occasions,
                            transitions, transition_covariates, initial_covariates,
                            measurement_model, select_start, call, as.integer(order),
                            mover_stayer, missing, covariance_model, structure,
                            weights, ordinal, count, count_model, count_dispersion,
                            censored = censored, censoring = censoring,
                            ordinal_model = ordinal_model, link = link,
                            drop_empty = drop_empty, search = search,
                            n_screen = n_screen, screen_iter = screen_iter,
                            acceleration = acceleration, cores = cores,
                            group_covariates = group_covariates,
                            direct_effects = direct_effects,
                            occasion_items = partial$items,
                            constraints = if (logit_constraints) constraints,
                            cluster = cluster))
  }
  if (n_profiles < 2L) {
    stop(errorCondition(
      "`n_profiles` must be at least two; a single profile has nothing to move between.",
      class = "latents_bad_transition", call = NULL))
  }
  measurement <- .multilpa_prepare_indicators(data, vars, categorical,
                                              missing, min_probability)
  continuous <- measurement$continuous
  codes <- measurement$codes
  n_categories <- measurement$n_categories
  x <- measurement$x
  # `NULL`: a millionth of the smallest indicator variance (review 2026-10-26
  # round 2, K2-2).
  min_variance <- .latents_resolve_min_variance(min_variance, x)
  groups <- .multilpa_prepare_groups(data[[id]])
  layout <- .multilpa_sequence_layout(groups$index, time_values, groups$n, occasions)
  if (layout$n_occasions < 2L) {
    stop(errorCondition(
      "No group is observed at two occasions, so no transition can be estimated.",
      class = "latents_bad_transition", call = NULL))
  }
  .lta_check_short_panel(layout$n_occasions, n_group_classes, "homogeneous",
                         n_profiles = n_profiles)
  # With nothing observed after the first occasion the likelihood is flat in
  # the transition matrix, which would be reported at its start values. The
  # general engine refuses the same data the same way (R2-LTA-4).
  if (!any(.lta_occupied_occasions(layout, x, codes, NULL)[-1L])) {
    stop(errorCondition(paste(
      "No occasion after the first has an observed indicator, so no transition",
      "can be estimated."), class = "latents_bad_transition", call = NULL))
  }
  distinct_rows <- if (is.null(codes)) nrow(unique(x)) else
    nrow(unique(cbind(x, codes)))
  if (n_profiles > distinct_rows) {
    stop(errorCondition("n_profiles cannot exceed the number of distinct observed indicator rows.",
        class = "latents_unidentified", call = NULL))
  }
  if (n_group_classes > groups$n) {
    stop(errorCondition("n_group_classes cannot exceed the number of groups.",
        class = "latents_unidentified", call = NULL))
  }
  if (n_group_classes > 1L && all(groups$sizes == 1L)) {
    stop(errorCondition("Multiple group classes are not identifiable with only singleton groups.",
        class = "latents_unidentified", call = NULL))
  }
  # Known classes are group classes of observed membership (R/known-class-lta.R).
  known <- .lta_known_attach(known_class, data, groups, n_profiles,
                             rowSums(!is.na(x)) + .multilpa_categorical_observed(codes) > 0L)
  if (!is.null(known)) n_group_classes <- length(known$levels)
  .latents_local_seed(seed)
  # Centering is a translation of the indicators, with no density Jacobian and
  # no change of scale; the fitted means are shifted back before they are read.
  centers <- if (ncol(x) > 0L) colMeans(x, na.rm = TRUE) else numeric(0)
  x <- sweep(x, 2L, centers, "-")
  if (any(!is.finite(x[!is.na(x)]^2))) {
    stop(errorCondition("Indicator scales overflow squared residuals; rescale the data.",
        class = "latents_bad_data", call = NULL))
  }
  # Each start runs to completion or is recorded as failed; the best is
  # chosen by the shared rule (see .latents_run_starts()).
  # Every start is prepared before any is run; EM draws no random numbers, so
  # the draws are those of preparing and running each start in turn.
  screen <- .latents_search_screen(search, n_starts, n_screen, max_iter,
                                   screen_iter = screen_iter)
  prepare <- function(start_index) {
    initial <- .multilpa_transition_initialize(
      x, groups$index, n_profiles, if (is.null(known)) n_group_classes else 1L,
      variance_model, min_variance, start_index, covariance_model, codes, n_categories,
      min_probability, kind = .latents_start_kind(start_index, n_starts))
    if (!is.null(known)) initial <- .lta_known_start(initial, known)
    if (!is.null(structure)) {
      initial <- .multilpa_project_start(initial, structure, nrow(x), min_variance)
    }
    .lta_constrain_start(initial, transition_constraints, min_probability)
  }
  initial <- .latents_prepare_starts(
    if (is.null(screen)) n_starts else screen$n_pool, prepare)
  context <- as.list(environment())
  context[c("prepare", "initial")] <- NULL
  .lta_plan(context, initial, .lta_run_start, .lta_finalise,
             c("x", "layout", "variance_model", "min_variance", "max_iter", "tol",
               "covariance_model", "codes", "n_categories", "min_probability",
               "structure", "acceleration", "transition_constraints"),
             n_observed = .latents_observed_values(x, codes))
}

#' Run one homogeneous transition start
#' @param start_index Original start index.
#' @param initial Starting values, or NULL when resuming.
#' @param pause,resume Screening budget and checkpoint.
#' @param context Forced EM inputs from setup.
#' @return One EM attempt.
#' @noRd
.lta_run_start <- function(start_index, initial, pause = Inf, resume = NULL, context) {
  with(context, {
    .multilpa_transition_em(x, layout, initial %||% resume$state, variance_model,
                            min_variance, max_iter, tol, covariance_model, codes,
                            n_categories, min_probability, structure,
                            pause = pause, resume = resume,
                            acceleration = acceleration,
                            constraints = transition_constraints)
  })
}

#' Finalise a homogeneous transition fit from its selected starts
#' @param starts The shared start-selection result.
#' @param context Forced setup inputs.
#' @return A fitted multilpa_transitions object.
#' @noRd
.lta_finalise <- function(starts, context) {
  with(context, {
    found <- starts
    attempts <- starts$attempts
    valid <- starts$valid
    scores <- starts$scores
    best_start <- starts$best_start
    best <- attempts[[best_start]]
    parameters <- best$parameters
    parameters$means <- sweep(parameters$means, 2L, centers, "+")
    profile_names <- paste0("profile_", seq_len(n_profiles))
    type_names <- paste0("group_class_", seq_len(n_group_classes))
    parameters <- .multilpa_label_parameters(parameters, profile_names, continuous,
                                             categorical, measurement$encoded$levels)
    dimnames(parameters$initial_probabilities) <- list(type_names, profile_names)
    # Taken from the expectation that is reported rather than from the M-step,
    # which saw the previous one -- and which never runs at all when `max_iter`
    # is zero, where reading the M-step's field left the assembly setting
    # dimnames on NULL.
    parameters$profile_prevalence <- matrix(
      .multilpa_transition_prevalence(best$expectation),
      n_group_classes, n_profiles, dimnames = list(type_names, profile_names))
    dimnames(parameters$transition_probabilities) <-
      list(profile_names, profile_names, type_names)
    names(parameters$group_probabilities) <- type_names
    subject_posteriors <- best$expectation$subject_posteriors
    group_posteriors <- best$expectation$group_posteriors
    dimnames(subject_posteriors) <- list(rownames(data), profile_names)
    dimnames(group_posteriors) <- list(groups$ids, type_names)
    log_likelihood <- best$expectation$log_likelihood
    transition_counts <- array(
      vapply(best$expectation$sequence, `[[`, numeric(n_profiles * n_profiles),
             "transition"),
      c(n_profiles, n_profiles, n_group_classes),
      dimnames = list(profile_names, profile_names, type_names))
    # EM leaves the parameters one M-step behind the final expectation, so the
    # empty rows are re-read from the counts that are actually reported rather
    # than from the ones the last update happened to see.
    parameters$empty_transition_rows <- matrix(
      apply(transition_counts, c(1L, 3L), sum) <= 0, n_profiles, n_group_classes,
      dimnames = list(profile_names, type_names))
    origin_counts <- apply(transition_counts, c(1L, 3L), sum)
    weak_rows <- origin_counts > 0 & origin_counts < 1
    # An empty row is uniform by construction, so its K - 1 probabilities are
    # not free parameters and are not counted in AIC or BIC (TRANS-1), as the
    # general engine does not count the flat logits of an empty origin.
    n_parameters <- .multilpa_count_transition_parameters(
      n_profiles, n_group_classes, ncol(x), n_categories, variance_model,
      covariance_model, structure) -
      as.integer(n_profiles - 1L) * sum(parameters$empty_transition_rows) -
      .lta_constraint_reduction(transition_constraints,
                                parameters$empty_transition_rows[, 1L])
    starts <- do.call(rbind, lapply(seq_along(attempts), function(start_index) {
      attempt <- attempts[[start_index]]
      data.frame(start = start_index, log_likelihood = scores[start_index],
                 converged = if (valid[start_index]) attempt$converged else FALSE,
                 iterations = if (valid[start_index]) attempt$iterations else NA_integer_,
                 error = if (valid[start_index]) NA_character_ else attempt$error)
    }))
    starts <- .latents_search_columns(starts, found, n_starts)
    observed_per_row <- rowSums(!is.na(x)) +
      .multilpa_categorical_observed(codes)
    n_informative <- sum(observed_per_row > 0L)
    n_informative_groups <- length(unique(groups$index[observed_per_row > 0L]))
    # Under `drop_empty`, sizes and counts are of the classified rows and
    # groups, as Mplus counts them; otherwise of every row and group (0.9.37).
    counted_rows <- if (isTRUE(drop_empty)) observed_per_row > 0L else rep(TRUE, nrow(x))
    counted_groups <- if (isTRUE(drop_empty))
      seq_len(groups$n) %in% groups$index[observed_per_row > 0L] else rep(TRUE, groups$n)
    group_sample_size <- if (isTRUE(drop_empty)) n_informative_groups else groups$n
    # A probability the constraints fix or determine is no estimate on its bound.
    probability_boundary <- any(c(
      .lta_estimated_sequence(parameters, transition_constraints),
      parameters$group_probabilities) <= max(min_probability, 1e-6))
    boundary <- probability_boundary || .multilpa_covariance_boundary(parameters, min_variance)
    empty_rows <- any(parameters$empty_transition_rows)
    small_classes <- any(colSums(subject_posteriors) < 1) ||
      any(colSums(group_posteriors) < 1)
    replication_tolerance <- .latents_replication_tolerance(
      .latents_observed_values(x, codes))
    result <- c(parameters, list(
      call = call, vars = vars, continuous = continuous,
      continuous_types = vapply(data[continuous], typeof, character(1)),
      categorical = categorical,
      categorical_levels = measurement$encoded$levels,
      categorical_values = .multilpa_categorical_values(
        data, categorical, measurement$encoded),
      min_probability = min_probability,
      indicator_data = as.matrix(measurement$frame), categorical_data = codes,
      id = id, group_ids = groups$ids, time = time, time_values = time_values,
      group_values = groups$values, group_index = groups$index,
      group_sizes = setNames(groups$sizes, groups$ids),
      n_observations = nrow(x), n_informative = n_informative,
      informative = observed_per_row > 0L,
      n_informative_groups = n_informative_groups, drop_empty = drop_empty,
      n_groups = groups$n, n_profiles = as.integer(n_profiles),
      n_group_classes = as.integer(n_group_classes),
      n_occasions = layout$n_occasions, occasions = occasions,
      sequence_lengths = setNames(layout$span, groups$ids),
      balanced = all(layout$span == layout$n_occasions) &&
        !anyNA(layout$slot),
      variance_model = variance_model, covariance_model = covariance_model,
      covariance_structure = structure,
      missing = missing, min_variance = min_variance,
      standard_deviations = sqrt(parameters$variances),
      measurement_model = if (is.null(codes)) "gaussian" else
        if (ncol(x) == 0L) "categorical" else "mixed",
      transition_counts = transition_counts,
      transition_origin_counts = origin_counts, weak_transition_rows = weak_rows,
      probability_boundary = probability_boundary,
      subject_posteriors = subject_posteriors, group_posteriors = group_posteriors,
      subject_profiles = max.col(subject_posteriors, ties.method = "first"),
      group_classes = max.col(group_posteriors, ties.method = "first"),
      log_likelihood = log_likelihood,
      group_log_likelihood = setNames(best$expectation$group_log_likelihood,
                                      groups$ids),
      n_parameters = n_parameters, aic = -2 * log_likelihood + 2 * n_parameters,
      bic = -2 * log_likelihood + log(group_sample_size) * n_parameters,
      bic_groups = -2 * log_likelihood + log(group_sample_size) * n_parameters,
      bic_individual = -2 * log_likelihood + log(sum(counted_rows)) * n_parameters,
      converged = best$converged, iterations = best$iterations,
      log_likelihood_history = best$history, starts = starts,
      best_start = best_start, n_failed_starts = sum(!valid), boundary = boundary,
      small_classes = small_classes,
      effective_profile_counts = colSums(subject_posteriors[counted_rows, , drop = FALSE]),
      effective_group_counts = colSums(group_posteriors[counted_groups, , drop = FALSE]),
      n_best_replicated = sum(valid & .latents_final_stage(found) &
                                abs(scores - log_likelihood) <= replication_tolerance),
      replication_tolerance = replication_tolerance),
      .latents_search_record(search, n_starts, screen, select_start, "allow"),
      list(max_iter = as.integer(max_iter), tol = tol, acceleration = acceleration))
    # Only a constrained fit carries the field, so every other fit is as it was.
    result$transition_constraints <- transition_constraints
    class(result) <- "multilpa_transitions"
    # Every qualification a caller might branch on carries its catalogued class,
    # so a simulation loop can muffle the ones it expects and let the rest through.
    if (any(!valid)) {
      warning(warningCondition(sprintf(
        paste("%d of %d starts failed; read their messages with",
              "get_results(fit, \"starts\")."),
        sum(!valid), length(attempts)),
        class = "latents_failed_starts", call = NULL))
    }
    if (!best$converged && max_iter > 0L) {
      warning(warningCondition(
        "The best start did not converge; increase max_iter and inspect starts.",
        class = "latents_unconverged", call = NULL))
    }
    if (boundary) {
      warning(warningCondition(if (probability_boundary)
        "An initial, transition or group-class probability is at its numerical boundary; Wald inference is withheld." else if (covariance_model == "full")
        "A covariance eigenvalue reached min_variance; this is a bound-active constrained fit." else
        "A variance reached min_variance; this is a bound-active constrained fit.",
        class = "latents_boundary", call = NULL))
    }
    .lta_warn_weak_origins(weak_rows)
    if (empty_rows) {
      warning(warningCondition(paste(
        "A profile is never occupied before a final occasion; its",
        "transition row is uniform by construction, not estimated, and not",
        "counted in n_parameters, AIC or BIC. List the affected rows with",
        "get_results(fit, \"transitions\", estimated = FALSE)."),
        class = "latents_empty_transition_row", call = NULL))
    }
    if (small_classes) {
      warning(warningCondition(
        "A profile or group class has effective membership below one.",
        class = "latents_small_classes", call = NULL))
    }
    .latents_warn_thin_profiles(
      # Empty and categorical-only rows do not inform Gaussian measurement,
      # even when drop_empty = FALSE includes them in classification counts.
      colSums(subject_posteriors[rowSums(!is.na(x)) > 0L, , drop = FALSE]),
      .latents_profile_parameters(length(continuous), variance_model, covariance_model,
                                  structure))
    result$gaussian_diagnostics <- .latents_gaussian_diagnostics(
      parameters, x, result$subject_posteriors,
      min_variance = min_variance)
    result
  })
}

#' First-order transition probabilities between profiles
#'
#' Documented on `?get_results`, which is where a caller reaches this table from.
#'
#' @param x A fitted `multilpa_transitions` model.
#' @param estimated,stable `TRUE` or `FALSE` restricts the table; `NULL` keeps
#'   every row.
#' @return A base `data.frame`, one row per group class and ordered pair of
#'   profiles.
#' @noRd
.multilpa_transitions_table <- function(x, estimated = NULL, stable = NULL) {
  stopifnot(
    "`object` must be a fitted `multilpa_transitions` model" =
      inherits(x, "multilpa_transitions"))
  # Classed: they are arguments of get_results(), which classes its own.
  .latents_require(
    "`estimated` must be NULL, TRUE or FALSE" =
      .multilpa_optional_flag(estimated),
    "`stable` must be NULL, TRUE or FALSE" = .multilpa_optional_flag(stable))
  .multilpa_restrict_transitions(.multilpa_transition_frame(x),
                                 estimated = estimated, stable = stable)
}

#' Is a value absent, or a single non-missing logical?
#'
#' @param value The argument to check.
#' @return A single logical.
#' @noRd
.multilpa_optional_flag <- function(value) {
  is.null(value) ||
    (is.logical(value) && length(value) == 1L && !is.na(value))
}

#' Transition probabilities of a fit or of its summary
#'
#' Both a fitted model and its summary carry the arrays this table is built
#' from under the same names, so both get the same table from one definition.
#'
#' @param x A fitted `multilpa_transitions` model or its summary.
#' @return One row per group class and ordered pair of profiles.
#' @noRd
.multilpa_transition_frame <- function(x) {
  n_profiles <- x$n_profiles
  n_types <- x$n_group_classes
  cells <- n_profiles * n_profiles
  data.frame(
    group_class = rep(seq_len(n_types), each = cells),
    from = rep(rep(seq_len(n_profiles), each = n_profiles), times = n_types),
    to = rep(seq_len(n_profiles), times = n_profiles * n_types),
    probability = as.vector(aperm(x$transition_probabilities, c(2L, 1L, 3L))),
    expected_count = as.vector(aperm(x$transition_counts, c(2L, 1L, 3L))),
    origin_expected_count = rep(as.vector(apply(x$transition_counts, c(1L, 3L), sum)),
                                each = n_profiles),
    supported = rep(as.vector(apply(x$transition_counts, c(1L, 3L), sum)) >= 1,
                    each = n_profiles),
    stable = rep(as.vector(t(diag(TRUE, n_profiles))), times = n_types),
    estimated = rep(!as.vector(x$empty_transition_rows), each = n_profiles),
    group_class_probability = rep(unname(x$group_probabilities), each = cells),
    row.names = NULL)
}

#' Keep the transition rows a caller asked for
#'
#' @param frame A transition table, as built by `.multilpa_transition_frame()`.
#' @param estimated,stable `NULL` to keep every row, or a single logical to keep
#'   the rows whose column equals it.
#' @return The table, with row names renumbered.
#' @noRd
.multilpa_restrict_transitions <- function(frame, estimated, stable) {
  keep <- rep(TRUE, nrow(frame))
  if (!is.null(estimated)) keep <- keep & frame$estimated == estimated
  if (!is.null(stable)) keep <- keep & frame$stable == stable
  frame <- frame[keep, , drop = FALSE]
  row.names(frame) <- NULL
  frame
}

#' Initial profile probabilities as a tidy table
#' @param x A fitted `multilpa_transitions` model.
#' @return One row per group class and profile.
#' @noRd
.multilpa_initial_frame <- function(x) {
  n_profiles <- x$n_profiles
  n_types <- x$n_group_classes
  data.frame(
    group_class = rep(seq_len(n_types), each = n_profiles),
    profile = rep(seq_len(n_profiles), times = n_types),
    probability = as.vector(t(x$initial_probabilities)),
    prevalence = as.vector(t(x$profile_prevalence)),
    group_class_probability = rep(unname(x$group_probabilities),
                                  each = n_profiles),
    row.names = NULL)
}

#' @noRd
#' @export
as.data.frame.multilpa_transitions <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be an object of class `multilpa_transitions`" = inherits(x, "multilpa_transitions"))
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
print.multilpa_transitions <- function(x, rows = 20L, ...) {
  stopifnot(inherits(x, "multilpa_transitions"))
  cat(sprintf("Latent transition model: %d profiles, %d group %s\n",
              x$n_profiles, x$n_group_classes,
              if (x$n_group_classes == 1L) "class" else "classes"))
  cat(sprintf("%d observations in %d groups, up to %d occasions (%s)\n",
              x$n_observations, x$n_groups, x$n_occasions,
              if (isTRUE(x$balanced)) "balanced" else
                sprintf("unbalanced, %s grid", x$occasions)))
  cat(sprintf("Log likelihood: %.6f; %d parameters; BIC (groups): %.4f\n",
              x$log_likelihood, x$n_parameters, x$bic_groups))
  cat(sprintf("Converged: %s after %d iterations; best of %d starts\n",
              x$converged, x$iterations, nrow(x$starts)))
  .lta_print_constraints(x)
  .latents_print_gaussian_diagnostics(.latents_relabel(x$gaussian_diagnostics, x))
  .multilpa_print_primary(x, rows = rows)
  invisible(x)
}

#' @noRd
#' @export
logLik.multilpa_transitions <-function(object, ...) {
  stopifnot(inherits(object, "multilpa_transitions"))
  structure(object$log_likelihood, df = object$n_parameters,
            nobs = .multilpa_group_sample_size(object), class = "logLik")
}

#' @noRd
#' @export
nobs.multilpa_transitions <-function(object, ...) {
  stopifnot(inherits(object, "multilpa_transitions"))
  .multilpa_group_sample_size(object)
}

#' @noRd
#' @export
summary.multilpa_transitions <- function(object, ...) {
  stopifnot(inherits(object, "multilpa_transitions"))
  # A dropped argument used to vanish without a word (review 2026-10-27, API-4).
  .latents_warn_unused_arguments(list(...), "summary()", .multilpa_summary_advice())
  fields <- c("call", "n_observations", "n_groups", "n_profiles",
              "n_group_classes", "n_occasions", "occasions", "balanced",
              "variance_model", "covariance_model", "missing", "means",
              "variances", "standard_deviations", "covariances",
              "response_probabilities", "initial_probabilities",
              "transition_probabilities", "transition_counts",
              "profile_prevalence",
              "empty_transition_rows", "group_probabilities", "log_likelihood",
              "n_parameters", "aic", "bic", "bic_individual", "converged",
              "iterations", "boundary", "min_variance", "small_classes",
              "starts", "best_start", "n_best_replicated",
              "replication_tolerance", "effective_profile_counts",
              "effective_group_counts")
  # `covariances` exists only under a full covariance model and
  # `response_probabilities` only with categorical indicators. Every other
  # field is mandatory: subsetting a list by an absent name yields a NULL
  # element keyed NA rather than an error, so an absent field is caught here
  # instead of surfacing later as an `NA`-named hole in the summary.
  optional <- c("covariances", "response_probabilities")
  absent <- setdiff(setdiff(fields, optional), names(object))
  if (length(absent) > 0L) {
    stop(errorCondition(
      sprintf("The fit is missing fields the summary requires: %s.",
              paste(absent, collapse = ", ")),
      class = "latents_incomplete_fit", call = NULL))
  }
  result <- object[intersect(fields, names(object))]
  # The starts run to the end; under emEM the table also holds the screened.
  result$n_starts <- object$n_starts %||% nrow(object$starts)
  # Every table the fit can produce, built once here, so `get_results()` on the
  # summary serves the same tables the fit would and `print()` can show them
  # all without recomputing anything.
  result$tables <- get_results(object, "all")
  class(result) <- "summary_multilpa_transitions"
  result
}

#' @noRd
#' @export
as.data.frame.summary_multilpa_transitions <- function(x, row.names = NULL, optional = FALSE, ...) {
  stopifnot("`x` must be an object of class `summary_multilpa_transitions`" = inherits(x, "summary_multilpa_transitions"))
  .multilpa_coerce(x, row.names, list(...))
}

#' @noRd
#' @export
print.summary_multilpa_transitions <- function(x, digits = NULL, rows = 10L, ...) {
  stopifnot("`x` must be a `summary_multilpa_transitions` object" =
              inherits(x, "summary_multilpa_transitions"))
  .multilpa_check_print_arguments(digits, rows)
  cat(sprintf("Latent transition model: %d profiles and %d group %s\n",
              x$n_profiles, x$n_group_classes,
              if (x$n_group_classes == 1L) "class" else "classes"))
  cat(sprintf("Observations: %d; groups: %d; up to %d occasions (%s)\n",
              x$n_observations, x$n_groups, x$n_occasions,
              if (isTRUE(x$balanced)) "balanced" else
                sprintf("unbalanced, %s grid", x$occasions)))
  cat(sprintf("Parameters: %d; converged: %s\n", x$n_parameters, x$converged))
  cat(sprintf("Log likelihood: %.6f; AIC: %.3f\nBIC (groups): %.3f; BIC (individuals): %.3f\n",
              x$log_likelihood, x$aic, x$bic, x$bic_individual))
  cat(sprintf("Best likelihood replicated in %d/%d starts (absolute tolerance %.3g).\n",
              x$n_best_replicated, x$n_starts, x$replication_tolerance))
  if (!x$converged) cat("WARNING: best start did not converge.\n")
    if (x$boundary) cat("WARNING: at least one parameter is at its numerical boundary.\n")
  if (any(x$empty_transition_rows)) {
    cat("WARNING: a transition row is uniform by construction, not estimated.\n")
  }
  if (x$small_classes) cat("WARNING: an effective class membership is below one.\n")
  .multilpa_print_tables(x$tables, rows = rows, digits = digits)
  .multilpa_print_table_footer(x$tables)
  invisible(x)
}

#' @noRd
#' @export
coef.multilpa_transitions <-function(object, ...) {
  stopifnot(inherits(object, "multilpa_transitions"))
  # One encoding and one set of labels for coef(), vcov() and
  # parameter_inference(), so their names agree entry for entry.
  estimates <- .multilpa_transition_encode(object, "natural")
  stats::setNames(unname(estimates), .multilpa_parameter_names(
    .multilpa_transition_labels(names(estimates),
                                .multilpa_transition_view(object))))
}

#' @noRd
#' @export
plot.multilpa_transitions <-function(x, what = c("transitions", "profiles",
                                                  "bars", "heatmap", "raincloud",
                                                  "parallel", "pairs", "responses",
                                                  "sequences", "sizes", "entropy",
                                                  "posteriors", "avepp", "all"),
                                      data = NULL,
                                      scale = c("raw", "standardized"),
                                      category = "last", labels = TRUE,
                                      cell_labels = TRUE, main = NULL,
                                      subtitle = NULL, ..., intervals = TRUE) {
  stopifnot("`x` must be a fitted `multilpa_transitions` model" =
              inherits(x, "multilpa_transitions"))
  .multilpa_check_plot_arguments(list(...), labels, intervals, cell_labels,
                                 category)
  what <- .latents_match_formal(what)
  scale <- .latents_match_formal(scale)
  .gg_require()
  if (identical(what, "all")) {
    return(.gg_every_view(x, match.call(), parent.frame()))
  }
  .multilpa_draw_view(x, what, data = data, scale = scale,
                      category = category, labels = labels, intervals = intervals,
                      cell_labels = cell_labels, main = main, subtitle = subtitle)
}

#' Random intercept of a latent transition model
#'
#' @description
#' This page describes the random-intercept latent transition model that
#' [lta()] fits when `random_intercept = TRUE`. It adds to the measurement
#' model an intercept that is the same at every occasion of a person. For
#' example, a researcher can use it to study how students move across reading
#' profiles over time while separating lasting personal response tendencies
#' from true profile shifts.
#'
#' @section When to use it:
#' Use this model with longitudinal data where people have repeated indicators
#' across occasions and you want to separate stable person-level tendencies
#' from profile transitions. It fits questions about whether apparent movement
#' between profiles reflects genuine change or a constant person-specific
#' offset. Compared with the simpler model without the intercept, it adds one
#' person-level random intercept `eta` and free indicator loadings `lambda_d`.
#'
#' @section How to ask for it:
#' Turn the model on in [lta()] with `random_intercept = TRUE`.
#'
#' ```
#' lta(..., random_intercept = TRUE)
#' ```
#'
#' * `random_intercept = TRUE`: Adds the person-level random intercept to the
#'   measurement model.
#' * `measurement`: Controls whether parameters are shared across occasions or
#'   estimated per occasion, including a list form such as
#'   `list(occasion = c("y1", "y2"))`.
#' * `direct_effects`: Adds covariate terms `"y ~ z"` to indicator linear
#'   predictors, optionally with `list("y ~ z" = "varying")`.
#' * `n_group_classes` and `group_covariates`: Add latent group classes when
#'   `n_group_classes` is greater than `1`, and covariates of the class of a
#'   unit.
#' * `transitions`: Sets transition structure, including `"occasion"` for a
#'   separate transition matrix per move.
#' * `initial_covariates` and `transition_covariates`: Model initial profile
#'   logits and transition logits using covariates.
#' * `mover_stayer = TRUE`: Adds a class of people who never change profile.
#' * `order = 2`: Fits a second-order transition chain for later moves.
#' * `variance_model` and `min_variance`: Control residual variances and their
#'   lower bound for continuous indicators.
#' * `weights`, `missing = "fiml"`, `n_starts`, `max_iter`, and `tol`: Control
#'   weighting, missing data, starting values, and search stopping.
#'
#' @section Reading the result:
#' The `"fit"` table matters first because it reports the baseline no-intercept
#' log likelihood and parameter count next to the current fit, plus `n_nodes`
#' and `quadrature_error`. The `"starts"` output reports how many starts
#' reached the reported optimum. Measurement tables hold profile-level
#' parameters, with a block per occasion when `measurement = "occasion"` or a
#' partial list is used, and `occasion` as `NA` for an invariant indicator.
#'
#' One row in a parameter or transition table represents a specific estimate,
#' profile, group class, move, or covariate term. Read `"initial"` as initial
#' profile probabilities or class-specific initial distributions, and
#' `"transitions"` as transition probabilities or averaged move probabilities
#' across units. Read `"group_classes"` and `"group_coefficients"` for class
#' shares and logits, `"direct_effects"` and `direct.<indicator>.<covariate>`
#' in `"coefficients"` for direct effects, and `"second_order_transitions"` for
#' later moves under `order = 2`.
#'
#' @section Requirements:
#' Rows with no observed indicator are not classified. Sequences may differ in
#' length, and missing responses follow `missing = "fiml"`. People with a
#' weight of zero are excluded from the sample. A random intercept cannot be
#' combined with `cluster`, `known_class`, `constraints`, `censored`, a
#' cumulative ordinal model, or a `count_model` other than `"poisson"`. The
#' arguments `drop_empty` and `min_probability` stay at their defaults, and
#' `model` cannot be given. The option `measurement = "perfect"` is not
#' allowed. Direct effects cannot be combined with a list for `measurement`.
#' Second-order chains cannot be combined with `n_group_classes` above `1` or
#' `group_covariates`. Neither stayer nor second-order fits support [get_tna()]
#' or [get_group_tna()].
#'
#' @section Technical details:
#' ## The model
#'
#' A loading `lambda_d` links the person's intercept `eta` to indicator `d`.
#' The loadings are free, one per indicator, and are reported with a positive
#' sum. The software reports them this way because the likelihood is the same
#' with all their signs reversed.
#'
#' Setting every loading to zero recovers the model without the intercept. The
#' print method and the `"fit"` table show that baseline model's log likelihood
#' and parameter count next to the current fit.
#'
#' At each occasion, indicator `d` for a person in profile `s` has the linear
#' predictor `nu_sd + lambda_d * eta`. Here `eta` is standard normal and
#' constant across occasions for that person.
#'
#' For binary indicators in `categorical` with two categories, the predictor is
#' the logit of the second category. For `ordinal` indicators, it is the slope
#' of the adjacent-category logits, whose category intercepts the profiles
#' share.
#'
#' For `count` indicators (Poisson), the predictor is the log of the mean. For
#' continuous indicators, it is the mean, and their residual variances follow
#' `variance_model` and are bounded below by `min_variance`. Continuous
#' indicators are uncorrelated within a profile.
#'
#' `weights` are applied, while `drop_empty` and `min_probability` stay at
#' their defaults. With `measurement = "occasion"`, `nu_sd`, ordinal category
#' intercepts, and continuous residual variances are estimated per occasion.
#'
#' Using `measurement = list(occasion = c("y1", "y2"))` restricts per-occasion
#' estimation to the named indicators, while `lambda_d` stays one value per
#' indicator. The measurement tables then have a block per occasion, with
#' `occasion` as `NA` for an invariant indicator.
#'
#' When every indicator is measured per occasion, profile labels are not linked
#' across occasions. You must read them from each occasion's measurement table.
#'
#' With `direct_effects`, a term `"y ~ z"` adds `gamma_d * z` to the linear
#' predictor of `y` at each row's value of `z`. The effect is the same in every
#' profile by default.
#'
#' Given as `list("y ~ z" = "varying")`, the effect is one per profile. It is
#' also one per occasion for an indicator measured per occasion.
#'
#' Those terms appear in `"direct_effects"` and as
#' `direct.<indicator>.<covariate>` in `"coefficients"`. The measurement tables
#' are then at covariate values of zero.
#'
#' With `n_group_classes` greater than `1`, units belong to latent group
#' classes with shared measurement and intercept. They have class-specific
#' initial and transition logits, written
#' `transition.group_class_<g>.<origin>-><destination>`.
#'
#' They also have multinomial class logits against the first class on
#' `group_covariates`, written `group.<covariate>.group_class_<g>`. The
#' `"transitions"` and `"initial"` tables are then by `group_class`,
#' `"group_classes"` holds class shares, and `"group_coefficients"` holds
#' logits.
#'
#' [get_tna()] pools classes by expected moves, and [get_group_tna()] returns
#' one network per class unless the transitions vary by occasion or covariate.
#'
#' `transitions = "occasion"` estimates a separate transition matrix per move,
#' with a block per occasion moved into in `"transitions"`. [get_tna()] pools
#' moves by expected counts.
#'
#' `initial_covariates` models initial logits against the last profile as
#' `initial.<covariate>.<profile>` in `"coefficients"`. The `"initial"` table
#' then averages probabilities across units.
#'
#' `transition_covariates` models the logits of moving to another profile
#' against staying on covariates read at the destination occasion. It uses a
#' slope per origin and destination, written
#' `transition.<covariate>.<origin>-><destination>`.
#'
#' The `"transitions"` table then holds probabilities averaged over the units
#' that make the move, per occasion moved into.
#'
#' `mover_stayer = TRUE` adds a class that never changes profile. The logit of
#' its share against the movers appears as `stayer.class` in `"coefficients"`.
#'
#' With `mover_stayer = TRUE`, the two shares appear in `"group_classes"`.
#' Initial distributions per `group_class` appear in `"initial"`, and mover
#' transitions appear in `"transitions"`.
#'
#' Stayers have their own `initial_covariates` slopes, written
#' `stayer.initial.<covariate>.<profile>`. They also have their own
#' `group_covariates` slopes, written `stayer.<covariate>.class`.
#'
#' When `n_group_classes` exceeds `1`, stayers are the last class in
#' `"group_classes"` with their logit against the first class.
#'
#' With `order = 2`, later moves use logits against staying per prior-current
#' pair, written `transition2.<before>.<origin>-><destination>`. First moves
#' sit in `"transitions"`, and later moves with expected moves sit in
#' `"second_order_transitions"`.
#'
#' With `transitions = "occasion"`, each later move has its own logits, written
#' `transition2.occasion_<t>.<before>.<origin>-><destination>`. With
#' `transition_covariates`, each logit has a slope, written
#' `transition2.<covariate>.<before>.<origin>-><destination>`. In both cases
#' the table is by occasion moved into.
#'
#' With `mover_stayer = TRUE`, the movers' chain is of second order.
#' `measurement = "occasion"` or a partial list still estimates measurement per
#' occasion.
#'
#' `direct_effects` works with stayer and second-order models. Partial or full
#' occasion-specific measurement works with stayers.
#'
#' ## Integration
#'
#' Numerical integration, a method that approximates an integral using weighted
#' points, evaluates the integral over `eta`. It uses equally spaced nodes
#' placed at each response pattern's posterior mean and standard deviation.
#'
#' Doubling from `31` up to `481` nodes stops when the sum of absolute
#' log-likelihood changes per observed value is at most `1e-9`. The `"fit"`
#' table records `n_nodes` and `quadrature_error`.
#'
#' ## Starting values
#'
#' Estimation uses a quasi-Newton search, an iterative optimizer that builds an
#' approximate curvature matrix, from `n_starts` starts. The first start comes
#' from the no-intercept fit.
#'
#' Because local maxima can lie close together, `"starts"` reports how many
#' starts reached the reported optimum.
#'
#' ## Convergence
#'
#' Each start is bounded by `max_iter` iterations. It stops at the larger of
#' `tol` and `1e-7` per observed value. The search is finished with Newton
#' steps on the observed information, the curvature of the log likelihood at
#' the solution.
#'
#' The fit takes longer than the model without the intercept. Runtimes range
#' from seconds to minutes and grow with the number of distinct response
#' patterns, which is the number of units with a count or continuous indicator.
#'
#' @return
#' Nothing; this page documents [lta()].
#' @seealso
#' [lta()]
#' @name lta-random-intercept
NULL
