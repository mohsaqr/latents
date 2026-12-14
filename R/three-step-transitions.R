# A distal outcome of a latent transition: three_step(level = "transitions").
# The classes of step three are the K^2 pairs (profile at occasion t, profile
# at occasion t + 1) of an lta() fit. Step two classifies every occasion from
# its own indicators (Di Mari, Oberski and Vermunt 2016), so given the two
# profiles the two assignments are independent and the classification-error
# matrix of the pair is the Kronecker product of the occasion matrix with
# itself (Bolck, Croon and Hagenaars 2004; Vermunt 2010):
#   P(W_t = a, W_t+1 = b | s_t = j, s_t+1 = k) = D[j, a] D[k, b].
# Pair (j, k) is class (j - 1) K + k, the row order of kronecker(D, D).

#' Refuse what a distal outcome of a transition does not define
#'
#' @param x The fit given to [three_step()].
#' @param lanza,regression,survival,causal,estimated Whether the call asks for
#'   the Lanza method, covariates of the outcome, a time to event, confounders
#'   or `step_one = "estimated"`.
#' @return `NULL`, invisibly; `latents_bad_argument` for a fit without
#'   transitions, `latents_unsupported_three_step` otherwise.
#' @noRd
.step3_transitions_check <- function(x, lanza = FALSE, regression = FALSE,
                                     survival = FALSE, causal = FALSE,
                                     estimated = FALSE) {
  if (!inherits(x, c("multilpa_transitions", "multilpa_lta"))) {
    stop(errorCondition(paste(
      "`level = \"transitions\"` relates the outcome to the pair of profiles at",
      "two consecutive occasions, so `x` must be a fit from lta()."),
      class = "latents_bad_argument", call = NULL))
  }
  unsupported <- function(...) {
    stop(errorCondition(paste(...), class = "latents_unsupported_three_step",
                        call = NULL))
  }
  if (lanza || regression || survival || causal || estimated) {
    unsupported(
      "`level = \"transitions\"` gives the outcome's mean or category",
      "probabilities in each transition with `method` \"bch\", \"ml\",",
      "\"proportional\" or \"modal\"; `covariates`, `confounders`, `event`,",
      "`method = \"lanza\"` and `step_one = \"estimated\"` are not implemented",
      "for it.")
  }
  if (x$n_group_classes > 1L) {
    unsupported(
      "A distal outcome of a transition is implemented for one group class:",
      "the classification errors of the pair would also need the group classes.")
  }
  arguments <- .lta_arguments(x)
  if (length(arguments$initial_covariates) > 0L ||
      length(arguments$transition_covariates) > 0L || isTRUE(x$mover_stayer)) {
    unsupported(
      "The step-one transition model has covariates (or a stayer class): its",
      "classification errors are conditional on them, which the fixed error",
      "matrix of the three-step correction does not allow. Fit the step-one",
      "model without them.")
  }
  if (!identical(arguments$measurement %||% "invariant", "invariant")) {
    unsupported(
      "A distal outcome of a transition needs invariant measurement: one",
      "pooled classification-error matrix cannot describe occasion-specific",
      "measurement.")
  }
  invisible(NULL)
}

#' The classification-error matrix of a pair of occasions
#'
#' `D2[(j, k), (a, b)] = D[j, a] D[k, b]`: each occasion is classified from
#' its own indicators, which the transition model takes as independent across
#' occasions given the profiles.
#' @param errors The occasion matrix `D`, rows the true profile.
#' @return A `K^2 x K^2` matrix whose rows sum to one; pair `(j, k)` is row
#'   `(j - 1) K + k`.
#' @noRd
.lta_pair_errors <- function(errors) {
  stopifnot("`errors` must be a square matrix" =
              is.matrix(errors) && nrow(errors) == ncol(errors))
  k <- nrow(errors)
  pairs <- expand.grid(to = seq_len(k), from = seq_len(k))
  result <- kronecker(errors, errors)
  dimnames(result) <- list(sprintf("true_%d_%d", pairs$from, pairs$to),
                           sprintf("assigned_%d_%d", pairs$from, pairs$to))
  result
}

#' The shares of the pairs, by EM with the measurement held fixed
#'
#' `ratio[i, (j, k)]` is the likelihood of pair `i`'s two occasions under
#' profiles `j` and `k`, up to a factor that is constant in `(j, k)`; the
#' shares maximise `sum_i log(sum_jk P_jk ratio_i,jk)`, a concave problem
#' whose EM update is the mean posterior.
#' @param ratio Pairs-by-`K^2` likelihoods.
#' @param tol,max_iterations Convergence of the shares, and the bound.
#' @return A list with `shares` and `posteriors` (rows sum to one).
#' @noRd
.lta_pair_shares <- function(ratio, tol = 1e-10, max_iterations = 2000L) {
  posterior_of <- function(shares) {
    joint <- sweep(ratio, 2L, shares, "*")
    joint / rowSums(joint)
  }
  shares <- rep(1 / ncol(ratio), ncol(ratio))
  converged <- FALSE
  # Sequential by construction: each EM update starts from the last.
  for (iteration in seq_len(max_iterations)) {
    updated <- colMeans(posterior_of(shares))
    converged <- max(abs(updated - shares)) < tol
    shares <- updated
    if (converged) break
  }
  if (!converged) {
    warning(warningCondition(sprintf(paste(
      "The shares of the transitions did not converge in %d iterations; the",
      "\"proportional\" and \"ml\" estimates rest on them."), max_iterations),
      class = "latents_no_converge", call = NULL))
  }
  list(shares = shares, posteriors = posterior_of(shares))
}

#' The units of a distal outcome of a transition: consecutive occasion pairs
#'
#' @param x A covariate-free `lta()` fit with invariant measurement.
#' @param data The data frame it was fitted to.
#' @return A list as `.multilpa_level_assignments()` builds, one unit per pair
#'   of consecutive occasions that both have an observed indicator: `modal`
#'   and `posteriors` over the `K^2` pairs, `group_index` the person, `kept`
#'   the data row of the later occasion, `first` that of the earlier one,
#'   `errors` the pair's classification-error matrix and `occasion_errors`
#'   the occasion matrix it is built from.
#' @noRd
.lta_pair_pieces <- function(x, data) {
  .lta_check_data(x, data)
  a <- .lta_arguments(x)
  groups <- .multilpa_prepare_groups(data[[a$id]])
  time_values <- .multilpa_time_values(data, a$time, a$id, a$vars)
  layout <- .multilpa_sequence_layout(groups$index, time_values, groups$n, a$occasions)
  posteriors <- .lta_occasion_posteriors(x)
  k <- ncol(posteriors)
  observed <- rowSums(!is.na(data[a$vars])) > 0L
  modal <- max.col(posteriors, ties.method = "first")
  occasion_errors <- .multilpa_error_matrix(list(
    posteriors = posteriors[observed, , drop = FALSE], modal = modal[observed],
    n_classes = k))
  if (layout$n_occasions < 2L) {
    stop(errorCondition("No person has two occasions, so there is no transition.",
                        class = "latents_bad_data", call = NULL))
  }
  last <- layout$n_occasions
  first_row <- as.vector(layout$slot[, -last, drop = FALSE])
  second_row <- as.vector(layout$slot[, -1L, drop = FALSE])
  usable <- !is.na(first_row) & !is.na(second_row)
  usable[usable] <- observed[first_row[usable]] & observed[second_row[usable]]
  # Person by person, in occasion order.
  occasion <- as.vector(col(layout$slot[, -1L, drop = FALSE]))
  sorted <- order(groups$index[second_row[usable]], occasion[usable])
  first_row <- first_row[usable][sorted]
  second_row <- second_row[usable][sorted]
  if (length(first_row) < 2L) {
    stop(errorCondition(
      "Fewer than two pairs of consecutive observed occasions: no transition to analyse.",
      class = "latents_bad_data", call = NULL))
  }
  # The occasion posterior is w_k f_k(y) up to a factor, with w the pooled
  # shares it was formed with; dividing them out leaves the densities.
  smoothed <- if (inherits(x, "multilpa_lta")) x$expectation$subject_posteriors else
    x$subject_posteriors
  informative <- x$informative %||% rep(TRUE, nrow(smoothed))
  pooled <- colMeans(smoothed[informative, , drop = FALSE])
  density <- sweep(posteriors, 2L, pooled, "/")
  from <- rep(seq_len(k), each = k)
  to <- rep(seq_len(k), times = k)
  ratio <- density[first_row, from, drop = FALSE] * density[second_row, to, drop = FALSE]
  shares <- .lta_pair_shares(ratio)
  persons <- groups$index[second_row]
  list(posteriors = shares$posteriors,
       modal = (modal[first_row] - 1L) * k + modal[second_row],
       units = seq_along(second_row), group_index = match(persons, unique(persons)),
       n_classes = k * k, kept = second_row, first = first_row, weights = NULL,
       errors = .lta_pair_errors(occasion_errors), occasion_errors = occasion_errors)
}

#' Name the transitions of a step-three table
#'
#' The estimator numbers the pairs `1..K^2`; the table a caller reads has the
#' two profiles instead: `from` and `to` replace `class`, and
#' `reference_from` and `reference_to` replace `reference_class`.
#' @param result A table of `.multilpa_three_step_estimate()`.
#' @param n_profiles `K`.
#' @return `result` with the pair columns, its attributes kept.
#' @noRd
.step3_transitions_table <- function(result, n_profiles) {
  if (!is.data.frame(result) || !"class" %in% names(result)) return(result)
  kept <- attributes(result)
  n_profiles <- as.integer(n_profiles)
  split_pair <- function(index, names) {
    index <- as.integer(index)
    stats::setNames(list((index - 1L) %/% n_profiles + 1L,
                         (index - 1L) %% n_profiles + 1L), names)
  }
  columns <- lapply(names(result), function(name) {
    values <- result[[name]]
    if (identical(name, "class")) return(split_pair(values, c("from", "to")))
    if (identical(name, "reference_class")) {
      return(split_pair(values, c("reference_from", "reference_to")))
    }
    stats::setNames(list(values), name)
  })
  table <- as.data.frame(do.call(c, columns), stringsAsFactors = FALSE)
  carried <- setdiff(names(kept), c("names", "row.names", "class", "display"))
  attributes(table)[carried] <- kept[carried]
  class(table) <- kept$class
  table
}
