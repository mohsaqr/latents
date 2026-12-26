# Global and filtered decoding of latent transition fits.
#
# A fitted transition model is a hidden Markov chain per unit (a mixture of
# chains with group classes). Its marginal (local) decoding, the most likely
# profile at each occasion given the whole sequence, is the `"sequences"`
# table. Two other readings are standard (Rabiner 1989; Bartolucci, Farcomeni
# and Pennoni 2013, section 7.1; Zucchini, MacDonald and Langrock 2016,
# chapter 5):
#
# * global decoding: the single profile path with the highest posterior
#   probability given the unit's data, by the Viterbi recursion. With group
#   classes the path is maximised jointly with the class: the class and path
#   whose joint probability with the data is highest;
# * filtering: the probability of each profile at occasion t given the data
#   up to and including t only, the forward probabilities normalised, as a
#   classification made in real time would use (Latent GOLD's
#   "classification=forward" output).
#
# Both are computed from the fitted parameters on the fit's own layout, so a
# skipped position under `occasions = "grid"` is a step of the chain without
# an emission, and a second-order chain is decoded on its pairs of profiles.
#
# Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected
# applications in speech recognition. Proceedings of the IEEE, 77, 257-286.
# Bartolucci, F., Farcomeni, A., & Pennoni, F. (2013). Latent Markov models
# for longitudinal data. Chapman and Hall/CRC.
# Zucchini, W., MacDonald, I. L., & Langrock, R. (2016). Hidden Markov models
# for time series (2nd ed.). Chapman and Hall/CRC.

#' The hidden Markov chain of a transition fit, by unit and occasion
#'
#' @param fit A `multilpa_transitions` (including known-class),
#'   `multilpa_lta` or `multilpa_ct_lta` (continuous-time) fit.
#' @return A list with `layout`; `emission` (a list over occasions of units by
#'   states log densities, offset removed) and `offset` (one per unit);
#'   `log_initial` (a list over group classes of units by states) and
#'   `log_transition` (a list over group classes of lists over occasions 2..T
#'   of units by states by states arrays); `log_prior` (units by group
#'   classes); `profile_of_state` (the profile of each state; a second-order
#'   chain's states are pairs of profiles); `n_profiles`, `group_values`,
#'   `time_values` and `known` (whether the classes are observed).
#' @noRd
.lta_chain <- function(fit) {
  if (inherits(fit, "multilpa_ct_lta")) return(.lta_ct_chain(fit))
  if (inherits(fit, "multilpa_lta")) {
    expectation <- .lta_expectation(fit$x, fit$codes, fit$layout, fit$designs,
                                    .lta_parameters(fit), fit$occasion_of_row,
                                    extra = fit$extra_data,
                                    perfect = isTRUE(fit$perfect))
    second <- (fit$order %||% 1L) >= 2L
    n_states <- if (second) fit$n_profiles^2 else fit$n_profiles
    n_groups <- nrow(fit$layout$slot)
    log_prior <- expectation$log_prior %||%
      matrix(log(fit$group_probabilities), n_groups, length(fit$group_probabilities),
             byrow = TRUE)
    return(list(
      layout = fit$layout, emission = expectation$emission,
      offset = expectation$emission_offset,
      log_initial = lapply(expectation$per_class, function(terms) {
        if (second) terms$augmented$log_initial else terms$log_initial
      }),
      log_transition = lapply(expectation$per_class, function(terms) {
        if (second) terms$augmented$log_transition else terms$log_transition
      }),
      log_prior = log_prior,
      profile_of_state = (seq_len(n_states) - 1L) %% fit$n_profiles + 1L,
      n_profiles = fit$n_profiles, group_values = fit$group_values,
      group_index = fit$group_index, time_values = fit$time_values, known = FALSE))
  }
  layout <- .multilpa_sequence_layout(fit$group_index, fit$time_values, fit$n_groups,
                                      fit$occasions)
  parameters <- c(fit[c("means", "variances")],
                  if (identical(fit$covariance_model, "full"))
                    list(covariances = fit$covariances),
                  if (!is.null(fit$response_probabilities))
                    list(response_probabilities = fit$response_probabilities))
  x <- fit$indicator_data %||% matrix(0, length(fit$group_index), 0L)
  measurement <- .latents_measurement_log_density(x, parameters, fit$categorical_data,
                                                  offset = FALSE)
  emission <- .multilpa_sequence_emission(measurement$log_density, layout,
                                          validate = FALSE)
  n_groups <- nrow(layout$slot)
  n_profiles <- fit$n_profiles
  n_classes <- length(fit$group_probabilities)
  log_prior <- matrix(log(fit$group_probabilities), n_groups, n_classes, byrow = TRUE)
  known <- inherits(fit, "multilpa_known_transitions")
  if (known) {
    log_prior <- log_prior + .latents_known_mask(fit$known_class$index, n_classes)
  }
  list(
    layout = layout, emission = emission$log_density, offset = emission$offset,
    log_initial = lapply(seq_len(n_classes), function(h) {
      matrix(log(fit$initial_probabilities[h, ]), n_groups, n_profiles, byrow = TRUE)
    }),
    log_transition = lapply(seq_len(n_classes), function(h) {
      moves <- array(rep(log(matrix(fit$transition_probabilities[, , h], n_profiles)),
                         each = n_groups), c(n_groups, n_profiles, n_profiles))
      rep(list(moves), layout$n_occasions - 1L)
    }),
    log_prior = log_prior, profile_of_state = seq_len(n_profiles),
    n_profiles = n_profiles, group_values = fit$group_values,
    group_index = fit$group_index, time_values = fit$time_values, known = known)
}

#' The Viterbi path of every unit under one group class
#'
#' @param emission,layout,log_initial,log_transition One class's chain, as in
#'   `.lta_chain()`.
#' @return A list with `path` (units by occasions of states) and `log_joint`
#'   (each unit's log joint probability of the path and its data, offset
#'   removed, without the class prior).
#' @noRd
.lta_viterbi_class <- function(emission, layout, log_initial, log_transition) {
  n_groups <- nrow(layout$slot)
  n_states <- ncol(log_initial)
  n_occasions <- layout$n_occasions
  units <- seq_len(n_groups)
  delta <- log_initial + emission[[1L]]
  back <- vector("list", n_occasions)
  # The recursion over occasions is sequential: each step's best scores are
  # the next step's input, so it cannot be vectorized over occasions (it is
  # vectorized over units and states).
  for (t in seq_len(n_occasions)[-1L]) {
    candidates <- lapply(seq_len(n_states), function(to) {
      scores <- delta + matrix(log_transition[[t - 1L]][, , to], n_groups, n_states)
      origin <- max.col(scores, ties.method = "first")
      list(origin = origin, score = scores[cbind(units, origin)])
    })
    origin <- vapply(candidates, `[[`, integer(n_groups), "origin")
    score <- vapply(candidates, `[[`, numeric(n_groups), "score")
    origin <- matrix(origin, n_groups, n_states)
    updated <- matrix(score, n_groups, n_states) + emission[[t]]
    # Past a unit's last occasion its state is held, as in the forward pass.
    outside <- !layout$within[, t]
    if (any(outside)) {
      updated[outside, ] <- delta[outside, , drop = FALSE]
      origin[outside, ] <- rep(seq_len(n_states), each = sum(outside))
    }
    back[[t]] <- origin
    delta <- updated
  }
  path <- matrix(NA_integer_, n_groups, n_occasions)
  path[, n_occasions] <- max.col(delta, ties.method = "first")
  log_joint <- delta[cbind(units, path[, n_occasions])]
  # Backtracking runs from the last occasion to the first, each step reading
  # the state chosen after it, so it is sequential too.
  for (t in rev(seq_len(n_occasions)[-1L])) {
    path[, t - 1L] <- back[[t]][cbind(units, path[, t])]
  }
  list(path = path, log_joint = log_joint)
}

#' Global decoding of a transition fit
#'
#' @param fit A transition fit.
#' @return A data frame, one row per observation in unit and occasion order:
#'   `group`, `time`, `group_class` (or `known_class`), `profile` (on the
#'   Viterbi path), `local_profile` (the marginal modal profile) and
#'   `path_probability` (the posterior probability of the unit's path and
#'   class given its data, repeated over its rows).
#' @noRd
.lta_viterbi_table <- function(fit) {
  chain <- .lta_chain(fit)
  n_classes <- ncol(chain$log_prior)
  by_class <- lapply(seq_len(n_classes), function(h) {
    .lta_viterbi_class(chain$emission, chain$layout, chain$log_initial[[h]],
                       chain$log_transition[[h]])
  })
  joint <- matrix(vapply(by_class, `[[`, numeric(nrow(chain$log_prior)), "log_joint"),
                  ncol = n_classes) + chain$log_prior
  best_class <- max.col(joint, ties.method = "first")
  units <- seq_len(nrow(joint))
  forward <- .lta_forward_terms(chain)
  log_path_probability <- joint[cbind(units, best_class)] - forward$log_likelihood
  cluster <- if (inherits(fit, "multilpa_lta")) fit$designs$cluster
  if (!is.null(cluster)) {
    # A class of clusters: the most probable class and paths of a cluster's
    # units together, and their joint probability given the cluster's data.
    pooled <- rowsum(joint - chain$log_prior, cluster$index, reorder = TRUE) +
      chain$log_prior[cluster$first, , drop = FALSE]
    best_cluster <- max.col(pooled, ties.method = "first")
    best_class <- best_cluster[cluster$index]
    log_path_probability <- (pooled[cbind(seq_len(cluster$n), best_cluster)] -
      .lta_cluster_posteriors(forward$scaled, chain$log_prior, cluster)$log_likelihood)[
        cluster$index]
  }
  slot <- chain$layout$slot
  placed <- which(!is.na(slot), arr.ind = TRUE)
  rows <- slot[placed]
  states <- vapply(seq_len(nrow(placed)), function(i) {
    by_class[[best_class[placed[i, 1L]]]]$path[placed[i, 1L], placed[i, 2L]]
  }, integer(1))
  local <- .lta_local_profiles(fit)
  table <- data.frame(
    group = chain$group_values[chain$group_index[rows]],
    time = chain$time_values[rows],
    group_class = best_class[placed[, 1L]],
    profile = chain$profile_of_state[states],
    local_profile = local[rows],
    path_probability = exp(pmin(log_path_probability, 0))[placed[, 1L]],
    row.names = NULL, stringsAsFactors = FALSE)
  table <- .lta_known_column(table, fit)
  table <- table[order(chain$group_index[rows], placed[, 2L]), , drop = FALSE]
  row.names(table) <- NULL
  table
}

#' Forward probabilities of every class, and each unit's log likelihood
#' @param chain From `.lta_chain()`.
#' @return A list with `alpha` (a list over classes of the forward log
#'   messages, one units-by-states matrix per occasion) and `log_likelihood`
#'   (offset removed, one per unit).
#' @noRd
.lta_forward_terms <- function(chain) {
  alpha <- lapply(seq_len(ncol(chain$log_prior)), function(h) {
    .latents_forward_backward(chain$emission, chain$layout, chain$log_initial[[h]],
                              chain$log_transition[[h]])
  })
  scaled <- matrix(vapply(alpha, `[[`, numeric(nrow(chain$log_prior)), "log_scaled"),
                   ncol = length(alpha))
  list(alpha = lapply(alpha, `[[`, "alpha"), scaled = scaled,
       log_likelihood = .latents_log_sum_exp(scaled + chain$log_prior))
}

#' The marginal modal profile of every row
#' @param fit A transition fit.
#' @return One integer per row of the fit's chain: per data row, or, for a
#'   continuous-time fit, per row of a unit that was fitted.
#' @noRd
.lta_local_profiles <- function(fit) {
  posteriors <- as.matrix(fit$subject_posteriors)
  if (inherits(fit, "multilpa_ct_lta")) {
    posteriors <- posteriors[fit$design$rows, , drop = FALSE]
  }
  max.col(posteriors, ties.method = "first")
}

#' Rename the group-class column of a decoding table for known classes
#' @param table A decoding table with `group_class`.
#' @param fit The fit.
#' @return `table`, with `known_class` holding the known classes' values when
#'   the fit has known classes.
#' @noRd
.lta_known_column <- function(table, fit) {
  if (!inherits(fit, "multilpa_known_transitions")) return(table)
  table$group_class <- fit$known_class$levels[table$group_class]
  names(table)[names(table) == "group_class"] <- "known_class"
  table
}

#' Filtered profile probabilities of a transition fit
#'
#' @param fit A transition fit.
#' @return A data frame, one row per observation and profile in unit and
#'   occasion order: `group`, `time`, `profile`, `probability` (of the profile
#'   given the unit's data up to and including this occasion) and `modal`
#'   (whether it is the occasion's most probable profile).
#' @noRd
.lta_filtered_table <- function(fit) {
  chain <- .lta_chain(fit)
  forward <- .lta_forward_terms(chain)
  slot <- chain$layout$slot
  n_profiles <- chain$n_profiles
  by_occasion <- lapply(seq_len(chain$layout$n_occasions), function(t) {
    present <- which(!is.na(slot[, t]))
    if (length(present) == 0L) return(NULL)
    # The joint of class and state given the data so far, normalised over
    # both, then summed over classes and over the earlier profile of a pair.
    joint <- do.call(cbind, lapply(seq_along(forward$alpha), function(h) {
      forward$alpha[[h]][[t]][present, , drop = FALSE] + chain$log_prior[present, h]
    }))
    joint <- exp(joint - .latents_log_sum_exp(joint))
    states <- rep(chain$profile_of_state, length(forward$alpha))
    probability <- vapply(seq_len(n_profiles), function(k) {
      rowSums(joint[, states == k, drop = FALSE])
    }, numeric(length(present)))
    probability <- matrix(probability, length(present), n_profiles)
    data.frame(unit = rep(present, n_profiles), occasion = t,
               row = rep(slot[present, t], n_profiles),
               profile = rep(seq_len(n_profiles), each = length(present)),
               probability = as.vector(probability),
               modal = as.vector(col(probability) ==
                                   max.col(probability, ties.method = "first")))
  })
  long <- do.call(rbind, by_occasion)
  stopifnot("filtered probabilities are finite" = all(is.finite(long$probability)),
            "one filtered row per observation and profile" =
              nrow(long) == sum(!is.na(slot)) * n_profiles)
  long <- long[order(long$unit, long$occasion, long$profile), , drop = FALSE]
  table <- data.frame(group = chain$group_values[chain$group_index[long$row]],
                      time = chain$time_values[long$row], profile = long$profile,
                      probability = long$probability, modal = long$modal,
                      row.names = NULL, stringsAsFactors = FALSE)
  table
}

#' Refuse a decoding request on an object it does not apply to
#' @param x The object.
#' @param verb The verb's name, for the message.
#' @return `NULL`, invisibly; raises a classed error.
#' @noRd
.lta_check_decodable <- function(x, verb) {
  if (inherits(x, "multilpa_ri_lta")) {
    stop(errorCondition(sprintf(paste(
      "`%s()` decodes a transition fit without a random intercept; under",
      "random_intercept = TRUE the profiles' probabilities depend on the",
      "unit's intercept, which is integrated out. Use get_results(fit,",
      "\"posteriors\") for the marginal probabilities."), verb),
      class = c("latents_unsupported_decoding", "latents_bad_argument"), call = NULL))
  }
  if (!inherits(x, c("multilpa_transitions", "multilpa_lta", "multilpa_ct_lta"))) {
    stop(errorCondition(sprintf(paste(
      "`%s()` takes a latent transition fit from lta(); this object is of",
      "class %s."), verb, paste(sprintf("\"%s\"", class(x)), collapse = ", ")),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  invisible(NULL)
}

#' Get each unit's most probable sequence of profiles (Viterbi decoding)
#'
#' @description
#' `get_viterbi()` returns the global decoding of a latent transition fit. For
#' each unit, it finds the single sequence of profiles that is most probable
#' given all of the unit's data, using the Viterbi algorithm (Rabiner 1989).
#'
#' @details
#' The profile at each occasion in `get_results(fit, "sequences")` is the local
#' decoding. It gives the most likely profile at that occasion, taken occasion
#' by occasion. Those profiles need not form a sequence the model finds likely,
#' because two of them may be joined by a transition of probability near zero.
#'
#' The Viterbi path maximises the probability of the whole sequence at once.
#' Use it as the sequence to draw, count, or turn into a network when you
#' analyse the sequences themselves.
#'
#' With group classes, the class and the path are chosen together as the pair
#' of highest joint probability with the data. In a fit with `cluster`, one
#' class is chosen for all units of a cluster together, and `path_probability`
#' is that of the class and all paths of the cluster. A second-order chain is
#' decoded on its pairs of profiles. An occasion where a unit observes no
#' indicator still lies on its path, and its profile comes from the occasions
#' around it.
#'
#' @param x A latent transition fit from [lta()], without a random intercept
#'   (`random_intercept = TRUE` is refused).
#' @return
#' A data frame with one row per observation, ordered by unit and occasion:
#'
#' * `group`: the unit (the values of `id`).
#' * `time`: the occasion (the values of `time`).
#' * `group_class`: the unit's group class on its decoded path. For a fit with
#'   `known_class` this column is named `known_class` and holds the known
#'   classes' values.
#' * `profile`: the profile on the Viterbi path.
#' * `local_profile`: the most likely profile at the occasion alone (the
#'   `"sequences"` profile).
#' * `path_probability`: the posterior probability of the unit's decoded path
#'   (and class) given its data, the same on each of its rows.
#' @references
#' Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected
#' applications in speech recognition. _Proceedings of the IEEE_, 77, 257-286.
#' doi:10.1109/5.18626
#'
#' Bartolucci, F., Farcomeni, A., & Pennoni, F. (2013). _Latent Markov models
#' for longitudinal data_. Chapman and Hall/CRC.
#' @seealso
#' [get_filtered()] for the probabilities given the data so far.
#' [get_results()] with `"sequences"` for the local decoding.
#' @examples
#' fit <- lta(course_engagement, vars = c("browse", "lectures", "forum_read"),
#'            id = "student", n_profiles = 2, time = "sequence",
#'            n_starts = 2, seed = 1)
#' head(get_viterbi(fit))
#' @export
get_viterbi <- function(x) {
  .lta_check_decodable(x, "get_viterbi")
  .lta_viterbi_table(x)
}

#' Get the probability of each profile given the data so far (filtering)
#'
#' @description
#' `get_filtered()` returns filtered profile probabilities from a latent
#' transition fit. At each occasion, it gives the probability of each profile
#' using only the unit's data up to and including that occasion, with no later
#' observations.
#'
#' @details
#' Posterior probabilities from `get_results(fit, "posteriors")` use the full
#' sequence, including later occasions (smoothing). Filtered probabilities
#' reflect what could be known at the time, matching the normalized forward
#' probabilities of a hidden Markov chain (Zucchini, MacDonald, and Langrock,
#' 2016, section 5.3), `forwardbackward()$alpha` in `depmixS4`, and
#' `classification=forward` in Latent GOLD.
#'
#' At a unit's final occasion, filtered and smoothed probabilities agree. When
#' group classes are present, probabilities are summed over those classes, each
#' weighted by its probability given the same data up to that occasion.
#'
#' @param x A latent transition fit from [lta()] without a random intercept and
#'   without `cluster`.
#' @return
#' A data frame with one row per observation and profile, ordered by unit,
#' occasion, and profile:
#'
#' * `group`: Unit identifier.
#' * `time`: Occasion identifier.
#' * `profile`: Profile number.
#' * `probability`: Filtered probability for the profile, summing to `1` within
#'   each observation.
#' * `modal`: Indicator of whether the profile is the most probable one for the
#'   observation.
#' @references
#' Zucchini, W., MacDonald, I. L., & Langrock, R. (2016). _Hidden Markov models
#' for time series: An introduction using R_ (2nd ed.). Chapman and Hall/CRC.
#' @seealso
#' [get_viterbi()] for the most probable sequence.
#' @examples
#' fit <- lta(course_engagement, vars = c("browse", "lectures", "forum_read"),
#'            id = "student", n_profiles = 2, time = "sequence",
#'            n_starts = 2, seed = 1)
#' head(get_filtered(fit))
#' @export
get_filtered <- function(x) {
  .lta_check_decodable(x, "get_filtered")
  # A unit's class is its cluster's, which the other units' data inform at
  # every occasion: there is no "data so far" of the unit alone.
  .lta_refuse_clustered(x, "get_filtered()", "latents_unsupported_decoding")
  .lta_filtered_table(x)
}
