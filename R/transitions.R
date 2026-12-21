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

#' Fit a latent transition model of how units move between latent states over
#' repeated occasions
#'
#' @description
#' `lta()` fits a latent transition model, which describes stability and change
#' in latent states across repeated occasions. The states (profiles) are
#' patterns in continuous or discrete indicators; transition probabilities give
#' the chance of staying in a state or moving to another between successive
#' occasions. The measurement and transition parameters are estimated jointly.
#'
#' By default the chain is first order and time-homogeneous: the state at an
#' occasion depends on the state before it, with the same transition matrix
#' at every occasion. The measurement parameters are shared across occasions
#' and across group classes, so a state means the same thing throughout and
#' group classes differ only in their initial distribution and transitions.
#' Options add covariate-dependent transitions, occasion-specific
#' transitions or measurement, second-order dependence, a mover-stayer
#' class, sampling weights and ordinal or count indicators; any of these
#' changes the result class (see *Value*).
#'
#' @inheritParams multilpa
#' @param id Name of the column identifying the units (persons) whose
#'   occasions are followed (character, factor or numeric, without missing
#'   values). Required.
#' @param n_profiles Number of profiles, at least two. One number per
#'   occasion, such as `c(2, 3, 3)`, fits a model whose number of profiles
#'   differs between occasions; see *Different numbers of profiles*.
#' @param time Column giving each row's occasion within its group. Required;
#'   values must be unique within a group and sort in their intended order
#'   (numbers numerically, factors by level, text alphabetically, so `"T2"`,
#'   `"T10"` is refused; use a factor or zero-pad).
#' @param n_group_classes Number of group classes (default 1). With 1, every
#'   unit follows the same initial and transition probabilities. More than
#'   one fits a mixture of transition models: each unit belongs to one group
#'   class, and each group class has its own initial and transition
#'   probabilities.
#' @param n_starts Number of EM starts (default 10). The first is
#'   deterministic (Ward's clustering), the rest random; the reported start
#'   need not have converged, so check `converged`. See *Starts and
#'   convergence* under [multilpa()].
#' @param max_iter Maximum EM updates per start (default 5000). The fit
#'   warns when its reported start stopped short. `max_iter = 0` evaluates
#'   the starting values without updating them and reports
#'   `converged = FALSE`.
#' @param tol Convergence tolerance (default `1e-10`): EM stops when a step
#'   changes the log likelihood by no more than `tol` times the number of
#'   observed indicator values.
#' @param missing What to do with missing indicator values:
#'   * `"error"` (default): stop, naming the indicators that have them;
#'   * `"fiml"`: keep every row and fit each one on the indicators it
#'     observes (full-information maximum likelihood), valid when the
#'     missingness depends only on observed values. A row with no observed
#'     indicator keeps its place in the sequence.
#'
#'   Covariates must be complete either way. See *Occasions without data*.
#' @param occasions How a group's rows are placed on the sequence of
#'   occasions:
#'   * `"observed"` (default): each group's own rows are numbered
#'     consecutively, so a transition always links two adjacent rows,
#'     whatever the gap between their `time` values;
#'   * `"grid"`: the rows are placed on the grid of every `time` value seen
#'     in the data, so a group that skips a value still makes a transition
#'     across the gap and contributes no measurement at it.
#'
#'   The two agree when every group is observed at every `time` value. Under
#'   either, a group's first row is its first occasion: occasion-specific
#'   transitions and measurement count occasions from each group's own
#'   start, not from the first `time` value in the data.
#' @param select_start Which start is reported:
#'   * `"likelihood"` (default): the start with the highest log likelihood,
#'     whether or not it converged. Among starts tied within the convergence
#'     tolerance, a converged one is preferred;
#'   * `"converged"`: the start with the highest log likelihood among those
#'     that converged, or among all starts when none converged.
#'
#'   `summary()` and `get_results(fit, "starts")` report every start.
#' @param transitions Whether the transition probabilities change over
#'   occasions:
#'   * `"homogeneous"` (default): one transition matrix for every move, so
#'     the chance of moving from one profile to another is the same at every
#'     occasion;
#'   * `"occasion"`: a separate matrix for each move (occasion 1 to 2, 2 to
#'     3, and so on), with `n_profiles * (n_profiles - 1)` more parameters
#'     per group class for each additional move.
#'
#'   See *Occasions without data*.
#' @param transition_covariates Columns whose values shift the transition
#'   probabilities through a multinomial logit per origin profile (the log
#'   odds of moving to each other profile rather than staying). A column may
#'   change over occasions; the value at the destination occasion is used.
#'   Factors are expanded to indicator columns after dropping unused levels.
#'   With `occasions = "grid"`, a skipped position has no row to read the
#'   covariates from and is refused: use `"observed"`, or add the skipped
#'   rows with their covariate values and missing indicators under FIML.
#'   The default, `character()`, is no covariates.
#' @param initial_covariates Columns that shift the initial profile
#'   distribution (a multinomial logit, last profile as reference), read at
#'   each group's first occasion. Factors are expanded as for
#'   `transition_covariates`. The default, `character()`, is no covariates.
#' @param measurement Whether the profiles keep their definition over
#'   occasions:
#'   * `"invariant"` (default): the profiles' means, variances and response
#'     probabilities are equal at every occasion, so a profile means the
#'     same thing throughout and a transition is a change of profile;
#'   * `"occasion"`: they are estimated separately at each occasion. The
#'     profiles may then drift, and the same label need not mean the same
#'     thing at two occasions;
#'   * `list(occasion = c("y1", "y2"))`: partial invariance, the listed
#'     indicators per occasion and the others invariant;
#'   * `"perfect"`: the one indicator is the observed state and its
#'     categories are the profiles (a manifest Markov chain). See [lta-options].
#' @param order The order of the chain:
#'   * `1` (default): the profile at an occasion depends on the profile at
#'     the previous occasion only;
#'   * `2`: from the third occasion on it depends on the profiles at the two
#'     previous occasions; the first transition stays first order. This
#'     needs at least three occasions.
#' @param model The covariance structure as one of mclust's fourteen codes
#'   (`"EII"`, `"VII"`, `"EEI"`, `"VEI"`, `"EVI"`, `"VVI"`, `"EEE"`, `"VEE"`,
#'   `"EVE"`, `"VVE"`, `"EEV"`, `"VEV"`, `"EVV"`, `"VVV"`), explained under
#'   [multilpa()]. `NULL` (default) follows `variance_model` and
#'   `covariance_model`. Unlike in `multilpa()`, a `model` given together
#'   with `variance_model` or `covariance_model` is not refused: `model` is
#'   used and the other two are ignored. A `multilpa_transitions` fit gives
#'   standard errors for EEI, VVI, EEE and VVV only; a `multilpa_lta` fit
#'   (see *Value*) gives them for every structure.
#' @param mover_stayer `FALSE` (default) fits the model as described.
#'   `TRUE` adds a class of stayers: units that never change profile, with
#'   their own initial distribution (the mover-stayer model). It separates
#'   units that are stable throughout from units that can move.
#'   `n_group_classes` then counts the mover classes only, and the stayer
#'   class is reported as `"stayers"`.
#' @param weights Name of a column holding one sampling weight per `id`
#'   (constant over its occasions): pseudo maximum likelihood with sandwich
#'   standard errors, as under [multilpa()]. The model-implied
#'   `"transitions"` and `"initial"` tables then average the units with their
#'   weights. `NULL` (default) weights every unit equally.
#' @param ordinal,count,count_model,count_dispersion,censored,censoring,ordinal_model,link
#'   Ordinal, count and censored-normal indicators, as under [multilpa()]:
#'   `count_model` is `"poisson"` (default), `"negative_binomial"`,
#'   `"zero_inflated_poisson"` or `"zero_inflated_negative_binomial"`;
#'   `count_dispersion` is `"varying"` (default, one dispersion per profile)
#'   or `"equal"`; `censoring` is `"below"` (default), `"above"` or `"both"`
#'   (at the observed bounds), or a vector named by the `censored`
#'   indicators; `ordinal_model` is `"adjacent"` (default) or
#'   `"cumulative"`, the latter with `link = "logit"` (default) or
#'   `"probit"`. With `measurement = "occasion"` their parameters are
#'   estimated per occasion. A random-intercept model takes the
#'   adjacent-category ordinal and Poisson counts only. Read with
#'   `get_results(fit, "ordinal")`, `get_results(fit, "count_means")` and
#'   `get_results(fit, "censored")`.
#' @param search How the starting values are searched:
#'   * `"kmeans"` (default): every one of the `n_starts` starts is run to
#'     convergence;
#'   * `"emEM"`: a larger pool of `n_screen` starts is screened with a short
#'     EM run each, and only the first start and the best of the rest,
#'     `n_starts` in all, are run to convergence.
#'
#'   Unlike `multilpa()`, `lta()` does not pick the default by covariance
#'   structure.
#' @param n_screen For `search = "emEM"` only, the size of the screened pool
#'   (default five times `n_starts`, at least `n_starts`). It is refused
#'   under `search = "kmeans"`, the default.
#' @param acceleration How EM is run:
#'   * `"squarem"` (default): EM accelerated with SQUAREM, which usually
#'     needs fewer iterations and never lowers the likelihood;
#'   * `"none"`: plain EM.
#' @param cores Number of processor cores for the starts (default 1); with
#'   `seed` the result is identical to one core. To fit several models, give
#'   `cores` to [enumerate_classes()] instead.
#' @param random_intercept Whether each unit has a random intercept (default
#'   `FALSE`). `TRUE` fits the random-intercept latent transition model of
#'   Muthen and Asparouhov (2022), in which stable differences between units
#'   are carried by the intercept and not by staying in a profile. It takes
#'   binary, ordinal, count and continuous indicators and a part of the
#'   options (see *Random intercept*).
#' @param known_class `NULL` (default), or a column of `data` holding an
#'   observed grouping of the units (Mplus `KNOWNCLASS`), the same at every
#'   occasion of a unit. The initial and transition probabilities are then
#'   free in every known class and the measurement is shared (see
#'   [lta-options]).
#' @param constraints `NULL` (default), or a data frame of fixed and equal initial and transition probabilities, one row per probability: `parameter` (`"initial"` or `"transition"`), `from` (`NA` for an initial probability), `to`, and `value` or `equal` (homogeneous transitions, one group class; see [latents-constraints]). With group classes, a table of the logits held equal across them (see [lta-options]).
#' @param transition_structure The pattern of the transition matrix (homogeneous transitions, one group class): `"free"` (default), `"symmetric"` (the probability of moving from profile i to j equals that of moving from j to i), `"tridiagonal"` (moves to a non-adjacent profile fixed at `min_probability`) or `"equal_moves"` (every off-diagonal probability equal: one probability of moving, spread evenly). A structure is fitted as the `constraints` table it stands for and is not combined with `constraints`. `"tridiagonal"` refers to the profiles as the fit numbers them, which depends on the start: use several starts.
#' @param strata,fpc,subpopulation A complex sampling design, as in [multilpa()]: `strata` names the column of each unit's stratum, `fpc` the column of each stratum's finite population correction (sampling fractions when all are at most 1, else population sizes, as `survey::svydesign()` reads them) and `subpopulation` the column marking the rows of the analysed subpopulation (`TRUE` or 1); the model is then estimated from those rows while every sampled unit stays in the design (Mplus `TYPE = COMPLEX` with `STRATIFICATION`, `FINITE` and `SUBPOPULATION`). The sampled units are the persons of `id`, or their clusters when `cluster` is given. The estimates are those of the fit without the design; the standard errors are design-based (the sandwich, unit scores centred within strata), the only `vcov_type` being `"robust"`. Fitted with one group class; `random_intercept`, `random_logits`, `known_class`, `time_model = "continuous"`, a number of profiles per occasion and the bootstrap are refused (`latents_bad_argument`).
#' @param replicate_weights,replicate_scale Replicate weights of a complex sample, as in [multilpa()], which documents `replicate_scale` for each replication method: `replicate_weights` names the columns holding one set of sampling weights per replicate, beside the full-sample `weights` (one weight per person of `id`), which is then required. The model is fitted again under each set from the fit's estimates as its one start (with the fit's own starts where that start does not converge), each refit's profiles are matched to the fit's on the measurement, and the covariance of the coefficients is `sum_r scale_r (theta_r - theta)(theta_r - theta)'`: [vcov()], [parameter_inference()] and the coefficient tables of [get_results()] then report it (`vcov_type` `"replicate"`). The replicate weights carry the design, so `strata`, `fpc` and `cluster` are not given with them; `subpopulation` is. Fitted with one group class, for continuous indicators with diagonal covariance matrices and for categorical ones; `ordinal`, `count`, `censored`, `direct_effects`, `group_covariates`, `mover_stayer`, `constraints` and the options the design refuses are refused (`latents_bad_argument`). A replicate whose fit does not converge or cannot be matched raises `latents_replicate_failed`; replicates whose posterior class probabilities overlap the fit's by less than 0.85 on average (a label switch or another maximum) are counted in a `latents_replicate_far` warning and stay in the covariance. Mplus does not take replicate weights with a mixture model.
#' @param group_covariates Unit-level columns, constant within a unit, that
#'   predict its group class by a multinomial logit (group class 1 the
#'   reference); needs two or more group classes. See [lta-options].
#' @param direct_effects Direct effects of covariates on indicators within
#'   every profile, `"y ~ z"` terms as under [multilpa()], read at each row.
#'   See [lta-options].
#' @param time_model `"discrete"` (default): `time` orders the occasions.
#'   `"continuous"`: `time` holds the times of observation, and transition
#'   intensities are estimated for unequal gaps; the fit is a
#'   `multilpa_ct_lta`. See [lta-continuous-time].
#' @param cluster,random_logits `cluster`: `NULL` (default), or a column of `data` naming each unit's cluster. With group classes they are then classes of clusters, shared by all units of a cluster (Mplus `BETWEEN = cb`); with one group class the clusters are only the units of the robust covariance (see [lta-options]). With `random_logits`, any of `"initial"` and one of `"transition"` and `"destination"`, the clusters move those logits by normal random effects and the fit is a `multilpa_random_lta` (see [lta-random-logits]).
#' @param estimator `"ml"` (default): maximum likelihood, as described above.
#'   `"bayes"`: the posterior distribution of the basic model (first-order
#'   transitions, invariant measurement, one group class) by
#'   Gibbs sampling, each unit's sequence of profiles drawn by forward
#'   filtering and backward sampling. The priors are independent:
#'   Dirichlet(`class_prior`) on the initial probabilities and
#'   Dirichlet(`transition_prior`) on each row of the transition matrix (both
#'   default 1, uniform), Dirichlet(`item_prior`) on the response
#'   probabilities of a categorical indicator, and on a continuous indicator
#'   the `mean_prior` and `variance_prior` of [lpa()]. Of the arguments above
#'   the sampler takes `id`, `time`, `variance_model`, `missing`,
#'   `categorical`, `occasions`, `transitions`, `initial_covariates`,
#'   `transition_covariates` and `seed`; any other is
#'   refused. A categorical indicator may have any number of categories. The
#'   result has class `latents_bayes`, with the tables described for
#'   `estimator` in [lca()]: its parameters are `initial`, `transition` (from
#'   profile `class` to profile `to`), `response_probability`, `mean` and
#'   `variance`, and `what = "posteriors"` has one row per row of `data` with
#'   the probabilities of the profiles at that occasion given all of the
#'   unit's occasions. With `transitions = "occasion"` every step has its own
#'   transition matrix, each row of each with the Dirichlet(`transition_prior`)
#'   prior, and the table names the occasion moved into in `occasion`. With
#'   `initial_covariates` the initial logits against the last profile are
#'   linear in the covariates, read at each unit's first occasion; with
#'   `transition_covariates` (not with `transitions = "occasion"`) the logits
#'   of a move against staying are linear in the covariates read at the
#'   occasion moved into, the same coefficients at every step. The
#'   coefficients have normal priors of mean zero and variance
#'   `coefficient_prior` (default 5; the initial coefficients are the
#'   differences from the last profile of independent coefficients of half
#'   that variance, one set per profile, so the prior does not depend on which
#'   profile is last) and are drawn by a Metropolis-Hastings step inside the
#'   Gibbs sampler, whose proposal is a t distribution at the mode of their
#'   conditional density; `what = "chains"` gives the share of proposals
#'   accepted. The table then has `initial_coefficient` (of profile `class`
#'   against the last) and `transition_coefficient` (of the move from `class`
#'   to `to` against staying), one row per covariate and `(Intercept)` in
#'   `indicator`, and `initial` and `transition` are the probabilities
#'   averaged over the units and over the moves.
#' @param ... With `estimator = "bayes"` only, the sampler's settings:
#'   `n_chains`, `n_iter`, `burn_in`, `thin`, `class_prior`,
#'   `transition_prior`, `item_prior`, `mean_prior`, `variance_prior`,
#'   `coefficient_prior` and `pivot`, as in [lca()] and [lpa()].
#'
#' @return A fitted model of one of three classes (four with `known_class`).
#'
#'   **`multilpa_transitions`** is returned for the basic model: continuous
#'   or categorical indicators, homogeneous first-order transitions,
#'   invariant measurement, no covariates, no stayer class and no weights.
#'   [get_results()] returns its tables by name, among them:
#'   * `"transitions"`: one row per group class, origin profile (`from`) and
#'     destination profile (`to`), with the transition probability, the
#'     expected number of moves, and the flags `supported` and `estimated`
#'     (see *Occasions without data*);
#'   * `"initial"`: the probability of each profile at the first occasion
#'     and its prevalence over all occasions;
#'   * `"profiles"` (also `as.data.frame(fit)`) and `"responses"`: the
#'     profile means and variances, and the response probabilities of
#'     categorical indicators;
#'   * `"assignments"`: the data with each row's most likely profile, its
#'     unit's group class and the posterior probabilities;
#'   * `"sequences"`, `"sequence_summary"` and `"sequence_lengths"`: the
#'     profile assigned to each unit at each occasion, and the lengths of
#'     the sequences;
#'   * `"classification"`, `"entropy"`, `"information_criteria"` and
#'     `"starts"`, as for a [multilpa()] fit.
#'
#'   Profiles and group classes are numbered 1, 2, and so on.
#'
#'   **`multilpa_lta`** is returned when any of these is used:
#'   `transitions = "occasion"`, `transition_covariates`,
#'   `initial_covariates`, a `measurement` other than `"invariant"`, `order = 2`,
#'   `mover_stayer = TRUE`, `weights`, `ordinal`, `count`, `group_covariates`,
#'   `direct_effects`, `cluster` or logit `constraints`. Its tables:
#'   * `"transitions"` (also `as.data.frame(fit)`): the model-implied
#'     transition probabilities, per occasion where they differ, with
#'     `supported` and `estimated`;
#'   * `"transition_coefficients"` and `"initial_coefficients"`: the logit
#'     coefficients with Wald standard errors, confidence limits and odds
#'     ratios;
#'   * `"initial"`: the initial profile probabilities;
#'   * `"profiles"`: the measurement parameters, per occasion under
#'     `measurement = "occasion"`;
#'   * `"group_classes"`: the proportion of each group class, the stayers
#'     included; `"group_coefficients"` and `"direct_effects"` (with those
#'     arguments) the logits and effects with Wald columns;
#'   * `"assignments"`, `"posteriors"`, `"entropy"`,
#'     `"information_criteria"`, `"fit"` and `"starts"`.
#'
#'   The parameter tables of this class label profiles and group classes
#'   `"profile_1"`, `"group_class_1"`, and so on; its `"assignments"` table
#'   numbers them.
#'
#'   For both classes [parameter_inference()] gives Wald or bootstrap
#'   standard errors, [bootstrap_lrt()] compares nested fits,
#'   [plot_transitions()] draws the transition probabilities,
#'   [plot_sequences()] the sequences, and [get_viterbi()] and
#'   [get_filtered()] decode them. Profile labels are arbitrary and not
#'   comparable across fits without alignment.
#'
#'   **`multilpa_ri_lta`** is returned under `random_intercept = TRUE`. Its
#'   tables carry Wald standard errors and confidence limits, from the
#'   observed information or, with `vcov_type = "robust"` or `"opg"` in
#'   [get_results()], the sandwich or the outer product of the scores:
#'   * `"transitions"` (also `as.data.frame(fit)`) and `"initial"`: the
#'     transition and initial probabilities; with `mover_stayer = TRUE` also
#'     `"group_classes"`, and with `order = 2` `"second_order_transitions"`;
#'   * `"loadings"`: the loading of each indicator on the random intercept;
#'   * `"responses"`, `"ordinal"`, `"count_means"` and `"profiles"`, each for
#'     the indicators of its kind (binary, ordinal, count, continuous): the
#'     response probabilities, the category probabilities and the mean count of
#'     each profile, averaged over the random intercept, and the mean and
#'     residual variance of a continuous indicator;
#'   * `"coefficients"`: every parameter on its estimation scale (intercepts,
#'     loadings, initial and transition logits, category intercepts and log
#'     variances, direct effects and group-class logits);
#'   * `"direct_effects"` (with `direct_effects`), `"group_classes"` and
#'     `"group_coefficients"` (with two or more group classes);
#'   * `"random_intercepts"`: the posterior mean and standard deviation of
#'     each unit's intercept;
#'   * `"assignments"`, `"posteriors"`, `"entropy"`,
#'     `"information_criteria"`, `"fit"` and `"starts"`.
#'
#'   `plot(fit)` draws its transition probabilities, [get_tna()] returns
#'   them as a transition network, and `summary()`, `coef()`, `vcov()`,
#'   `logLik()` and `nobs()` apply. The other verbs of the package,
#'   [enumerate_classes()] included, do not take this class yet.
#'
#' @section Conditions:
#' Errors: `latents_bad_argument` when `id` or `time` is left out or an
#' argument has a value that is not accepted; `latents_bad_data` for a
#' column that `data` does not have or missing indicator values under
#' `missing = "error"`; `latents_bad_time` for `time` values that repeat
#' within a group or do not sort; `latents_bad_transition` for fewer than
#' two profiles, for data in which no group is observed at two occasions or
#' no indicator is observed after the first occasion, and for `order = 2`
#' with fewer than three occasions; `latents_unidentified` for the
#' specifications listed under *Short panels and bootstrap support*, and
#' for more profiles than distinct rows or more group classes than groups;
#' `latents_bad_covariate` for a constant or collinear covariate.
#'
#' Warnings: `latents_unconverged` when the reported start stopped at
#' `max_iter`; `latents_boundary` when a variance or a probability is at its
#' bound; `latents_empty_transition_row`, `latents_weak_transition_support`
#' and `latents_unidentified_occasion` for the cases under *Occasions
#' without data*; `latents_small_classes` when a profile or group class has
#' an effective size below one; `latents_failed_starts` when some starts
#' failed. [latents-conditions] lists every condition.
#'
#' Under `random_intercept = TRUE`: `latents_bad_argument` for an option the
#' model does not combine with; `latents_bad_data` for an indicator in
#' `categorical` with more than two categories;
#' `latents_unidentified` when the model has more parameters than the
#' indicators have response patterns. `latents_unconverged` is also raised
#' when the integral over the random intercept is not settled at the finest
#' quadrature rule, when the estimates are not at a stationary point, and
#' when the log likelihood is below that of the model without the intercept;
#' `latents_boundary` when the observed information is not positive
#' definite.
#'
#' @section Random intercept:
#' The model of `random_intercept = TRUE` is described in [lta-random-
#' intercept].
#' @section Different numbers of profiles:
#' `n_profiles = c(2, 3, 3)` gives each occasion its own number of profiles,
#' Mplus's model with one class variable per occasion (`CLASSES = c1(2) c2(3)
#' c3(3)`, each regressed on the one before). The profiles then belong to their
#' occasion: the means, variances and response probabilities are estimated
#' separately at each, and each transition matrix has one row per profile of
#' the occasion it leaves and one column per profile of the next. The numbers
#' are given in the order of the distinct values of `time`, and a unit's
#' missing occasion (under `missing = "fiml"`, or a row that is not there)
#' stays at its place. Within an occasion the profiles are numbered by the
#' mean, or the expected category, of the first indicator; the same number at
#' two occasions does not mean the same profile.
#'
#' The fit has class `latents_occasion_profiles`. [get_results()] returns
#' `"transitions"` (by default), `"prevalence"` (the share of the units in each
#' profile at each occasion), `"profiles"`, `"responses"`, `"coefficients"`,
#' `"assignments"`, `"posteriors"`, `"entropy"`, `"fit"` and `"starts"`, with
#' observed-information standard errors (or `vcov_type = "robust"`, `"opg"`); a
#' probability estimated at zero is held there for the standard errors of the
#' others. [compare_models()] compares such fits, and [simulate()] and [plot()]
#' take them. The model takes continuous and categorical indicators,
#' `variance_model`, `missing` and the settings of the starts; other arguments
#' are refused (`latents_bad_argument`).
#' @section Occasions without data:
#' A transition the data never observe is not estimated. A profile that no
#' unit of a group class occupies before the unit's last occasion has no
#' move out of it: its row of the transition matrix is uniform by
#' construction, flagged `estimated = FALSE`, not counted in `n_parameters`,
#' AIC or BIC, and reported with a warning. On a `multilpa_transitions` fit,
#' `get_results(fit, "transitions", estimated = FALSE)` lists such rows.
#' Nonzero origins with fewer than one expected outgoing move trigger a weak-
#' support warning. Transition tables show `origin_expected_count` and
#' `supported`; Wald inference is withheld. These nonzero rows remain formally
#' estimated and counted in the criteria: this is a support diagnostic, not a
#' declaration of structural non-identification.
#' Homogeneous rows pool support across their applicable moves; occasion-
#' specific rows use that occasion's count. The averaged second-order table
#' reports the total count, but `supported` is false if any separately fitted
#' occasion has fewer than one expected outgoing move.
#'
#' Under FIML, three more things are unidentified and flagged the same way:
#' under `transitions = "occasion"`, a move into an occasion at which no row
#' observes an indicator (after the last observed occasion it does not enter
#' the likelihood; before it, only through its product with the move out);
#' under `order = 2`, the second-order logits when nothing is observed from
#' occasion 3 on; under `measurement = "occasion"`, the measurement block of
#' an empty occasion.
#'
#' For second-order occasion-specific chains, an empty interior occasion does
#' not use the first-order product rule: remaining logits stay counted and the
#' parameter count is an upper bound. A second-order fit's first-order table
#' describes only the move into occasion 2. The second-order table averages
#' over groups and applicable occasions, with move-frequency weights.
#'
#' @section Short panels and bootstrap support:
#' Without initial or transition covariates, two occasions cannot identify
#' multiple group classes or a separate stayer class. Three occasions cannot
#' identify multiple freely moving group classes with occasion-specific
#' transitions, or multiple classes in a second-order chain. These
#' specifications are refused; convergence cannot resolve an identification
#' ridge. Specifications whose chain coordinates outnumber the latent path
#' probabilities are refused as well.
#'
#' Bootstrap resamples whose occasions or factor levels change the coefficient
#' set are recorded as failed resamples. Intervals use retained resamples only,
#' with a warning and recorded reasons, and are conditional on those resamples
#' supporting the requested coefficients. With `drop_empty = FALSE`, both
#' engines count every positive-weight row in the individual BIC; the default
#' counts rows that observe an indicator.
#' Initial or transition probabilities at the effective numerical bound also
#' set `boundary = TRUE` in both engines; bootstrap likelihood-ratio tests
#' refuse such inputs, as they already do for general transition fits.
#'
#' @references Muthen, B., & Asparouhov, T. (2022). Latent transition
#'   analysis with random intercepts (RI-LTA). *Psychological Methods*,
#'   27(1), 1-16. \doi{10.1037/met0000370}
#' @seealso [get_results()] for the transition table and the assignments;
#'   [plot_transitions()] and [plot_sequences()]; [multilpa()] for the
#'   cross-sectional model whose measurement this one shares;
#'   [enumerate_classes()] to compare numbers of profiles.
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
      # A second-order chain has one transition model here, without
      # covariates or a stayer class.
      "`order = 2` with `transitions = \"occasion\"`, covariates or `mover_stayer`" =
        order == 2 && (!identical(transitions, "homogeneous") || mover_stayer ||
                         length(transition_covariates) + length(initial_covariates) > 0L),
      # The stayers' initial distribution has no covariates here.
      "`mover_stayer = TRUE` with `initial_covariates`" =
        mover_stayer && length(initial_covariates) > 0L,
      # The stayer class and the second-order chain are written for one
      # group class, invariant measurement and no direct effects: the model
      # with those options (R/lta-random-intercept-options.R) has neither.
      "`mover_stayer = TRUE` with `measurement` other than \"invariant\"" =
        mover_stayer && !identical(measurement_model, "invariant"),
      "`mover_stayer = TRUE` with `direct_effects`" =
        mover_stayer && length(direct_effects) > 0L,
      "`mover_stayer = TRUE` with `n_group_classes` above 1 or `group_covariates`" =
        mover_stayer && (n_group_classes > 1L || length(group_covariates) > 0L),
      "`order = 2` with `measurement` other than \"invariant\"" =
        order == 2 && !identical(measurement_model, "invariant"),
      "`order = 2` with `direct_effects`" = order == 2 && length(direct_effects) > 0L,
      "`order = 2` with `n_group_classes` above 1 or `group_covariates`" =
        order == 2 && (n_group_classes > 1L || length(group_covariates) > 0L),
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
        !identical(as.numeric(min_probability), formals(lta)$min_probability)))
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
#' The random-intercept latent transition model that `lta()` fits with
#' `random_intercept = TRUE`.
#'
#' @section Random intercept:
#' With `random_intercept = TRUE` indicator `d` of a unit in profile `s` has,
#' at every occasion, the linear predictor
#' \deqn{\nu_{sd} + \lambda_d \eta,}
#' where the intercept \eqn{\eta} is standard normal and is the same at
#' every occasion of the unit. The predictor is the logit of the second
#' category of a binary indicator (one named in `categorical`), the slope of
#' the adjacent-category logits of an indicator in `ordinal`, whose category
#' intercepts the profiles share, the log of the mean of an indicator in
#' `count`, and the mean of a continuous indicator, whose residual variance
#' follows `variance_model`. The loadings \eqn{\lambda_d} are free, one
#' per indicator, and are reported with a positive sum (the likelihood is the
#' same with all their signs reversed). With every loading at zero the model
#' is the one fitted without the intercept, whose log likelihood and number
#' of parameters the print method and the `"fit"` table show beside the
#' fit's own.
#'
#' `weights` are taken, and `drop_empty` and `min_probability` are at their
#' defaults. With
#' `measurement = "occasion"` the intercepts \eqn{\nu_{sd}}, an ordinal
#' indicator's category intercepts and a continuous one's residual variances
#' are estimated at each occasion, and with
#' `measurement = list(occasion = c("y1", "y2"))` those of the named
#' indicators only; the loadings stay one per indicator, the intercept being
#' the unit's. The measurement tables then have a block per occasion
#' (`occasion`, `NA` for an invariant indicator). When every indicator is
#' measured per occasion nothing in the model ties profile 1 of one occasion
#' to profile 1 of another: the profiles of each occasion are numbered on
#' their own, as in the model without the intercept, and are to be read from
#' that occasion's measurement. `measurement = "perfect"` is refused, and
#' `direct_effects` with a list for `measurement`, as without the intercept.
#' With `direct_effects` a term `"y ~ z"` adds
#' \eqn{\gamma_d z} to the linear predictor of indicator `y` at each row's
#' value of `z`, the same in every profile or, given as
#' `list("y ~ z" = "varying")`, one per profile, and per occasion for an
#' indicator measured per occasion; the `"direct_effects"` table holds them
#' (`direct.<indicator>.<covariate>` in `"coefficients"`) and the
#' measurement tables are then at covariate values of zero. With
#' `n_group_classes` above 1 each unit belongs to one group class with its own
#' initial and transition logits
#' (`transition.group_class_<g>.<origin>-><destination>`), the measurement
#' and the intercept shared; the class is a multinomial logit, against
#' the first class, of the `group_covariates`
#' (`group.<covariate>.group_class_<g>`). The `"transitions"` and
#' `"initial"` tables are then by `group_class`, `"group_classes"` holds the
#' classes' shares and `"group_coefficients"` their logits, [get_tna()]
#' pools the classes by their expected moves and [get_group_tna()] gives one
#' network per class. With `transitions = "occasion"` each move
#' has its own transition matrix, and the `"transitions"` table a block per
#' occasion moved into (`occasion`); [get_tna()] pools the moves by their
#' expected counts. With `initial_covariates` the initial logits (against
#' the last profile) are linear in the covariates: the `"coefficients"`
#' table holds them, named `initial.<covariate>.<profile>`, and the
#' `"initial"` table the probabilities averaged over the units. With
#' `transition_covariates` the logits of moving to another profile, against
#' staying, are linear in the covariates read at the destination occasion,
#' with a slope per origin and destination
#' (`transition.<covariate>.<origin>-><destination>` in `"coefficients"`);
#' the `"transitions"` table then holds, per occasion moved into, the
#' probabilities averaged over the units that make the move. With
#' `mover_stayer = TRUE` a class of units that never change profile is
#' added, with its own initial distribution: `stayer.class` in
#' `"coefficients"` is the logit of its share against the movers', the
#' `"group_classes"` table gives the two shares, the `"initial"` table the
#' initial distribution of each class (`group_class`), and the
#' `"transitions"` table the movers' transitions. A stayer class does not
#' combine with `initial_covariates`. With `order = 2` the moves after the
#' first have a logit, against staying, per pair of the profile before and
#' the current one (`transition2.<before>.<origin>-><destination>` in
#' `"coefficients"`); the `"transitions"` table then holds the first move
#' and `"second_order_transitions"` the later ones, with the expected moves.
#' A second-order chain has one transition model: it does not combine with
#' `transitions = "occasion"`, covariates or a stayer class, and has no
#' [get_tna()] network. A stayer class and a second-order chain are
#' fitted with one group class, invariant measurement and no direct effects:
#' either with `measurement` other than `"invariant"`, `direct_effects`,
#' `n_group_classes` above 1 or `group_covariates` is refused. An
#' indicator in `categorical` has two categories, counts are Poisson, and
#' continuous indicators are uncorrelated within a profile, without `model`,
#' their variances bounded below by `min_variance` as without the intercept.
#' Missing responses are handled under `missing = "fiml"`, sequences may
#' differ in length, and a person of weight zero is not part of the sample.
#'
#' The intercept is integrated out numerically, on equally spaced nodes
#' placed at each response pattern's posterior mean and standard deviation.
#' The number of nodes is doubled, from 31 up to 481, until doubling it
#' again moves the patterns' log likelihoods, added in absolute value, by no
#' more than `1e-9` per observed value;
#' the `"fit"` table reports the number used (`n_nodes`) and the remaining
#' change (`quadrature_error`). The likelihood is maximised by a
#' quasi-Newton method from `n_starts` starting values, the first taken from
#' the model without the intercept, and finished with Newton steps on the
#' observed information. `max_iter` bounds the quasi-Newton iterations of a
#' start, and a start stops at the larger of `tol` and `1e-7` per observed
#' value, the error allowed in the integral while starts are compared. The
#' fit takes longer than the model without the intercept: seconds to
#' minutes, growing with the number of distinct response patterns, which
#' with a count or a continuous indicator is the number of units.
#'
#' The model has local maxima, some of them close in log likelihood; the
#' `"starts"` table shows how many starts reached the reported one. Rows
#' with no observed indicator are not classified.
#' @return Nothing; this page documents [lta()].
#' @seealso [lta()]
#' @name lta-random-intercept
NULL
