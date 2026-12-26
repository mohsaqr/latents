# Model checks of a latent transition fit.
#
# Three checks that are standard for hidden Markov models (Zucchini, MacDonald
# and Langrock 2016, chapters 1 and 6), each a tidy table of
# `get_transition_checks()`:
#
# * observed against expected transitions between modal profiles. Each
#   observation is given its most likely profile (the local decoding); the
#   moves between consecutive occasions are counted, and compared with the
#   counts the fitted transition matrix expects from the same origins,
#   E_ij = n_i p_ij, as a Pearson and a likelihood-ratio statistic (the check
#   `msm::pearson.msm()` makes for observed states);
# * the stationary distribution delta of the fitted matrix, delta P = delta,
#   solved from delta (I - P + U) = 1 with U a matrix of ones (Zucchini et
#   al. 2016, section 1.3.2);
# * ordinary pseudo-residuals of the continuous indicators (Zucchini et al.
#   2016, section 6.2.1): u = P(X <= x | every other observation of the
#   unit), which is uniform on (0, 1), and its normal score, standard normal,
#   when the model holds.
#
# Zucchini, W., MacDonald, I. L., & Langrock, R. (2016). Hidden Markov models
# for time series: An introduction using R (2nd ed.). Chapman and Hall/CRC.

utils::globalVariables(c("from", "to"))

#' Refuse a fit the transition checks are not defined for
#' @param x The object.
#' @return `NULL`, invisibly; raises `latents_not_a_fit` or
#'   `latents_bad_argument`.
#' @noRd
.lta_check_checkable <- function(x) {
  if (!inherits(x, c("multilpa_transitions", "multilpa_lta", "multilpa_ct_lta",
                     "multilpa_ri_lta"))) {
    stop(errorCondition(sprintf(paste(
      "`get_transition_checks()` takes a latent transition fit from lta(); this",
      "object is of class %s."),
      paste(sprintf("\"%s\"", class(x)), collapse = ", ")),
      class = c("latents_not_a_fit", "latents_bad_argument"), call = NULL))
  }
  plain <- inherits(x, "multilpa_transitions") &&
    !inherits(x, c("multilpa_lta", "multilpa_ct_lta", "multilpa_ri_lta",
                   "multilpa_known_transitions")) &&
    length(x$group_probabilities) == 1L
  if (!plain) {
    stop(errorCondition(paste(
      "`get_transition_checks()` checks a transition fit with one homogeneous",
      "transition matrix: one group class, first order, discrete time, no",
      "covariates, known classes or random effects."),
      class = "latents_bad_argument", call = NULL))
  }
  invisible(NULL)
}

#' The fitted transition matrix of a plain transition fit
#' @param fit A checked fit.
#' @return A from-by-to matrix of probabilities.
#' @noRd
.lta_check_matrix <- function(fit) {
  matrix(fit$transition_probabilities[, , 1L], fit$n_profiles, fit$n_profiles)
}

#' Counts of moves between modal profiles at consecutive occasions
#' @param fit A checked fit.
#' @return A from-by-to matrix of counts. A unit's two observations count as
#'   a move when they are at adjacent positions of its sequence (adjacent
#'   occasions of the grid under `occasions = "grid"`).
#' @noRd
.lta_modal_moves <- function(fit) {
  layout <- .multilpa_sequence_layout(fit$group_index, fit$time_values, fit$n_groups,
                                      fit$occasions)
  slot <- layout$slot
  n_occasions <- ncol(slot)
  origin <- slot[, -n_occasions, drop = FALSE]
  destination <- slot[, -1L, drop = FALSE]
  both <- !is.na(origin) & !is.na(destination)
  modal <- .lta_local_profiles(fit)
  profiles <- seq_len(fit$n_profiles)
  counts <- table(factor(modal[origin[both]], profiles),
                  factor(modal[destination[both]], profiles))
  matrix(as.numeric(counts), fit$n_profiles, fit$n_profiles)
}

#' Observed and expected moves between modal profiles
#' @param fit A checked fit.
#' @return A data frame, one row per origin and destination: `from`, `to`,
#'   `observed`, `expected`, `probability` and `residual`.
#' @noRd
.lta_transition_fit_table <- function(fit) {
  observed <- .lta_modal_moves(fit)
  probability <- .lta_check_matrix(fit)
  expected <- rowSums(observed) * probability
  cells <- expand.grid(to = seq_len(fit$n_profiles), from = seq_len(fit$n_profiles))
  at <- cbind(cells$from, cells$to)
  data.frame(from = paste0("profile_", cells$from), to = paste0("profile_", cells$to),
             observed = observed[at], expected = expected[at],
             probability = probability[at],
             residual = ifelse(expected[at] > 0,
                               (observed[at] - expected[at]) / sqrt(expected[at]), NA_real_),
             stringsAsFactors = FALSE)
}

#' Degrees of freedom of the observed-against-expected check
#'
#' With the modal profiles read as observed states, the K (K - 1) free cells
#' of the table of moves (its row totals given) are compared with a matrix of
#' as many free probabilities as the fit estimated; the restrictions of the
#' matrix are the degrees of freedom. A free matrix has none.
#' @param fit A checked fit.
#' @return An integer, or `NA` when the fit's constraints also restrict the
#'   initial distribution (the restrictions of the matrix alone are then not
#'   separated).
#' @noRd
.lta_transition_fit_df <- function(fit) {
  compiled <- fit$transition_constraints
  if (is.null(compiled)) return(0L)
  if (any(compiled$table$parameter == "initial")) return(NA_integer_)
  as.integer(compiled$reduction)
}

#' The fit statistics of the observed-against-expected check
#' @param fit A checked fit.
#' @return A one-row data frame: `n_transitions`, `chi_square`, `g_square`,
#'   `df`, `p_chi_square` and `p_g_square`.
#' @noRd
.lta_transition_fit_statistic <- function(fit) {
  cells <- .lta_transition_fit_table(fit)
  filled <- cells$observed > 0
  # A profile no observation is modally in has an empty row: nothing is
  # expected or observed there, and it adds nothing.
  chi_square <- sum(cells$residual[cells$expected > 0]^2)
  g_square <- 2 * sum(cells$observed[filled] *
                        log(cells$observed[filled] / cells$expected[filled]))
  df <- .lta_transition_fit_df(fit)
  testable <- !is.na(df) && df > 0L
  data.frame(n_transitions = sum(cells$observed), chi_square = chi_square,
             g_square = g_square, df = df,
             p_chi_square = if (testable) {
               stats::pchisq(chi_square, df, lower.tail = FALSE)
             } else NA_real_,
             p_g_square = if (testable) {
               stats::pchisq(g_square, df, lower.tail = FALSE)
             } else NA_real_)
}

#' The stationary distribution of a transition matrix
#' @param probability A square matrix whose rows sum to one.
#' @return The distribution `delta` with `delta %*% probability = delta`.
#'   Raises `latents_bad_argument` when it is not unique.
#' @noRd
.lta_stationary <- function(probability) {
  n_states <- nrow(probability)
  system <- t(diag(n_states) - probability + 1)
  if (qr(system)$rank < n_states) {
    stop(errorCondition(paste(
      "The fitted transition matrix has no unique stationary distribution (it",
      "has more than one closed set of profiles)."),
      class = "latents_bad_argument", call = NULL))
  }
  as.vector(qr.solve(system, rep(1, n_states)))
}

#' The stationary distribution of a fit, beside its initial distribution
#' @param fit A checked fit.
#' @return A data frame, one row per profile: `profile`, `stationary` and
#'   `initial`.
#' @noRd
.lta_stationary_table <- function(fit) {
  data.frame(profile = paste0("profile_", seq_len(fit$n_profiles)),
             stationary = .lta_stationary(.lta_check_matrix(fit)),
             initial = as.vector(fit$initial_probabilities[1L, ]),
             stringsAsFactors = FALSE)
}

#' Ordinary pseudo-residuals of the continuous indicators
#'
#' Given a unit's other observations (its other occasions, and the other
#' indicators of the same occasion), the profile at an occasion has the
#' probabilities w_k proportional to gamma_k / f_k(x), where gamma is the
#' smoothed posterior of the profile given all the unit's data and f_k the
#' profile's density of the indicator: the indicators are independent within
#' a profile, so dividing the indicator's own density out of the joint
#' removes it. The pseudo-residual is the mixture distribution function
#' sum_k w_k F_k(x).
#' @param fit A checked fit.
#' @return A data frame, one row per observation and continuous indicator:
#'   `group`, `time`, `indicator`, `value`, `uniform` and `normal`.
#' @noRd
.lta_pseudo_residuals <- function(fit) {
  x <- fit$indicator_data
  if (is.null(x) || ncol(x) == 0L || !identical(fit$covariance_model, "diagonal")) {
    stop(errorCondition(paste(
      "Pseudo-residuals are computed for continuous indicators that are",
      "independent within a profile (`covariance_model = \"diagonal\"`); this",
      "fit has none."), class = "latents_bad_argument", call = NULL))
  }
  log_posterior <- log(as.matrix(fit$subject_posteriors))
  n_profiles <- fit$n_profiles
  means <- matrix(fit$means, n_profiles)
  deviations <- sqrt(matrix(fit$variances, n_profiles))
  uniform <- vapply(seq_len(ncol(x)), function(j) {
    value <- x[, j]
    log_density <- vapply(seq_len(n_profiles), function(k) {
      stats::dnorm(value, means[k, j], deviations[k, j], log = TRUE)
    }, numeric(length(value)))
    distribution <- vapply(seq_len(n_profiles), function(k) {
      stats::pnorm(value, means[k, j], deviations[k, j])
    }, numeric(length(value)))
    log_weight <- matrix(log_posterior - log_density, length(value), n_profiles)
    seen <- !is.na(value)
    weight <- exp(log_weight[seen, , drop = FALSE] -
                    .latents_log_sum_exp(log_weight[seen, , drop = FALSE]))
    result <- rep(NA_real_, length(value))
    result[seen] <- rowSums(weight * matrix(distribution, length(value))[seen, , drop = FALSE])
    result
  }, numeric(nrow(x)))
  uniform <- matrix(uniform, nrow(x), ncol(x))
  stopifnot("pseudo-residuals lie in [0, 1]" =
              all(is.na(uniform) | (uniform >= 0 & uniform <= 1)))
  indicators <- colnames(x) %||% setdiff(fit$vars, fit$categorical)
  rows <- rep(seq_len(nrow(x)), ncol(x))
  table <- data.frame(group = fit$group_values[fit$group_index[rows]],
                      time = fit$time_values[rows],
                      indicator = rep(indicators, each = nrow(x)),
                      value = as.vector(x), uniform = as.vector(uniform),
                      normal = stats::qnorm(as.vector(uniform)),
                      stringsAsFactors = FALSE)
  table <- table[order(fit$group_index[rows], table$time, match(table$indicator, indicators)), ,
                 drop = FALSE]
  row.names(table) <- NULL
  table
}

#' Get the model checks of a latent transition fit
#'
#' @description
#' `get_transition_checks()` returns one table checking how well a latent
#' transition model fits the data. Depending on `what`, it compares observed
#' and expected moves between modal profiles, summarizes those moves with fit
#' statistics, reports the stationary distribution of the transition matrix, or
#' computes pseudo-residuals for continuous indicators.
#'
#' @details
#' Each option in `what` answers a different question about the fitted model:
#'
#' * `"transition_fit"` assigns each observation to its most likely profile and
#'   counts moves between consecutive occasions. It places those counts beside
#'   expected counts computed as the origin count times the fitted transition
#'   probability.
#' * `"fit_statistic"` sums the transition table into Pearson and
#'   likelihood-ratio statistics. Degrees of freedom reflect restrictions on
#'   the transition matrix from `transition_structure` or `constraints`, so a
#'   free matrix has no test and its statistics are descriptive. Because the
#'   reference distribution treats modal profiles as observed states, the test
#'   is approximate when profiles are classified with error.
#' * `"stationary"` returns the distribution over profiles that the fitted
#'   transition matrix leaves unchanged, showing the long-run share beside the
#'   fitted initial distribution. A matrix without a unique stationary
#'   distribution is refused.
#' * `"pseudo_residuals"` computes the ordinary pseudo-residuals of Zucchini,
#'   MacDonald, and Langrock (2016) for each continuous indicator. Each value
#'   is the fitted probability of observing a score at or below the actual
#'   value, given all other values of that unit. Under the model, these
#'   probabilities are uniform on `(0, 1)`, and their normal scores are
#'   standard normal. A normal quantile plot or a test on the `normal` column
#'   checks the measurement model, and magnitudes beyond about `3` point to
#'   outliers. Pseudo-residuals need continuous indicators and are refused for
#'   a fit with `covariance_model = "full"`.
#'
#' @param x A latent transition fit from [lta()] that uses one homogeneous
#'   transition matrix. The model must have one group class, first-order
#'   transitions, discrete time, no covariates, and no known classes or random
#'   effects. A fit with weights, a stayer class, or ordinal or count indicators
#'   is refused too.
#' @param what The check to return as a data frame. The default is
#'   `"transition_fit"`, and the other choices are `"fit_statistic"`,
#'   `"stationary"`, and `"pseudo_residuals"`.
#' @return
#' A data frame whose rows and columns depend on `what`:
#'
#' * `"transition_fit"`: One row per origin and destination profile, with
#'   columns `from`, `to`, `observed` (moves between modal profiles),
#'   `expected`, `probability` (the fitted transition probability), and
#'   `residual` (the Pearson residual).
#' * `"fit_statistic"`: One row with `n_transitions`, `chi_square`, `g_square`,
#'   `df`, `p_chi_square`, and `p_g_square`. The two p-values are `NA` when
#'   there are no degrees of freedom, and `df` is `NA` when `constraints` also
#'   restrict the initial distribution.
#' * `"stationary"`: One row per profile, with `profile`, `stationary`, and
#'   `initial`.
#' * `"pseudo_residuals"`: One row per observation and continuous indicator,
#'   ordered by unit and occasion, with `group`, `time`, `indicator`, `value`,
#'   `uniform`, and `normal` (`NA` for a missing value).
#' @references
#' Zucchini, W., MacDonald, I. L., & Langrock, R. (2016). *Hidden Markov models
#' for time series: An introduction using R* (2nd ed.). Chapman and Hall/CRC.
#' @seealso
#' [lta()]; [get_viterbi()] and [get_filtered()] for decoding.
#' @examples
#' fit <- lta(course_engagement, vars = c("browse", "lectures", "forum_read"),
#'            id = "student", n_profiles = 2, time = "sequence",
#'            n_starts = 2, seed = 1)
#' get_transition_checks(fit)
#' get_transition_checks(fit, what = "stationary")
#' head(get_transition_checks(fit, what = "pseudo_residuals"))
#' @export
get_transition_checks <- function(x, what = c("transition_fit", "fit_statistic",
                                              "stationary", "pseudo_residuals")) {
  .lta_check_checkable(x)
  what <- .latents_match_formal(what)
  switch(what,
    transition_fit = .lta_transition_fit_table(x),
    fit_statistic = .lta_transition_fit_statistic(x),
    stationary = .lta_stationary_table(x),
    pseudo_residuals = .lta_pseudo_residuals(x))
}
