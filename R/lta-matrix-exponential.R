# The matrix exponential of a transition intensity matrix and its derivative.
#
# A continuous-time Markov chain with intensity matrix Q (off-diagonal
# entries the rates of the moves, rows summing to zero) has transition
# probabilities P(t) = exp(Q t) over an interval of length t. They are
# computed by uniformisation (Jensen 1953; Grassmann 1977): with L the
# largest rate of leaving a profile and S = I + Q / L, a transition matrix,
#
#   P(t) = sum_n Poisson(n; L t) S^n,
#
# a sum of non-negative terms, so no entry is lost to cancellation: a
# probability of 1e-21 over a tiny interval and one of 1e-12 in a chain with
# rates twelve orders of magnitude apart are both found to relative accuracy.
# The derivative with respect to a log intensity is the same sum with the
# derivative of S^n in place of S^n. The sum has about L t terms; where L t
# is above 32 it is taken at t / 2^s and doubled s times,
#
#   P(2 t) = P(t) P(t),  dP(2 t) = dP(t) P(t) + P(t) dP(t)
#
# (scaling and squaring; Moler and Van Loan 2003). Squaring doubles an error
# in the rows' sums at every step (after fifty steps one of 1e-16 is of
# order one), so after each step the rows of P are divided by their sums and
# those of dP are brought back to a sum of zero: the two facts that hold of
# every transition matrix and its derivative. Everything is formed from the
# logs of the intensities and of the interval, so L t = exp(log L + log t)
# is the only place a unit of time enters and no rate is formed on its own:
# the result does not depend on the unit, and rates or intervals that are
# not representable alone but have a representable product are computed.
# Every result is checked before it is returned.
#
# Grassmann, W. K. (1977). Transient solutions in Markovian queueing
# systems. Computers and Operations Research, 4, 47-53.
# Jensen, A. (1953). Markoff chains as an aid in the study of Markoff
# processes. Skandinavisk Aktuarietidskrift, 36, 87-91.
# Moler, C., & Van Loan, C. (2003). Nineteen dubious ways to compute the
# exponential of a matrix, twenty-five years later. SIAM Review, 45, 3-49.

#' The moves of a chain: every ordered pair of distinct profiles
#' @param n_profiles Number of profiles.
#' @return A two-column integer matrix (`from`, `to`), by origin and then
#'   destination; the packing order of the intensities.
#' @noRd
.lta_ct_moves <- function(n_profiles) {
  from <- rep(seq_len(n_profiles), each = n_profiles)
  to <- rep(seq_len(n_profiles), times = n_profiles)
  matrix(c(from[from != to], to[from != to]), ncol = 2L,
         dimnames = list(NULL, c("from", "to")))
}

#' The intensity matrix of a vector of log intensities
#' @param log_intensity One log intensity per move, in the order of
#'   `.lta_ct_moves()`.
#' @param n_profiles Number of profiles.
#' @return The profiles-by-profiles intensity matrix; rows sum to zero.
#' @noRd
.lta_ct_generator <- function(log_intensity, n_profiles) {
  moves <- .lta_ct_moves(n_profiles)
  generator <- matrix(0, n_profiles, n_profiles)
  generator[moves] <- exp(log_intensity)
  diag(generator) <- -rowSums(generator)
  generator
}

#' The largest load the uniformisation series is summed at
#' @return `32`: the series then has at most about 130 terms; a larger load
#'   is halved until it is below, and the result squared as often.
#' @noRd
.lta_ct_series_load <- function() 32

#' Refuse a matrix exponential that is not one
#' @param ok Whether the check passed.
#' @param what What failed, for the message.
#' @return `NULL`, invisibly; raises `latents_bad_transition` otherwise.
#' @noRd
.lta_ct_require <- function(ok, what) {
  if (isTRUE(ok)) return(invisible(NULL))
  stop(errorCondition(sprintf(paste(
    "The transition probabilities of an intensity matrix could not be",
    "computed to working accuracy: %s."), what),
    class = "latents_bad_transition", call = NULL))
}

#' Products of matching pairs of small matrices, all pairs at once
#' @param left,right Matrices with one row per pair, each row a `size` by
#'   `size` matrix column by column.
#' @param size Number of profiles.
#' @return The products, laid out the same way.
#' @noRd
.lta_ct_products <- function(left, right, size) {
  row <- rep(seq_len(size), times = size)
  column <- rep(seq_len(size), each = size)
  Reduce(`+`, lapply(seq_len(size), function(middle) {
    left[, row + (middle - 1L) * size, drop = FALSE] *
      right[, middle + (column - 1L) * size, drop = FALSE]
  }))
}

#' The sums of the rows of small matrices, all matrices at once
#' @param cells One row per matrix, column by column.
#' @param size Number of profiles.
#' @return One row per matrix, one column per row of it.
#' @noRd
.lta_ct_row_sums <- function(cells, size) {
  Reduce(`+`, lapply(seq_len(size), function(column) {
    cells[, (column - 1L) * size + seq_len(size), drop = FALSE]
  }))
}

#' Transition probabilities of an intensity matrix over a set of intervals
#'
#' @param log_intensity One log intensity per move, in the order of
#'   `.lta_ct_moves()`; `-Inf` is a move that is not made.
#' @param n_profiles Number of profiles.
#' @param times Non-negative interval lengths; `Inf` gives the limit.
#' @param derivatives Whether to return the derivatives.
#' @return A list with `probabilities` (`length(times)` by `K^2`; row `t`
#'   holds `exp(Q t)` column by column, so column `from + (to - 1) K` is the
#'   probability of `to` after `t` given `from`), `derivatives` (an array,
#'   intervals by `K^2` by moves: the derivative with respect to each log
#'   intensity; `NULL` unless asked for) and `squarings` (the largest number
#'   of doublings an interval needed). Raises `latents_bad_transition` when a
#'   result is not a transition matrix, or a derivative's rows do not sum to
#'   zero, to working accuracy.
#' @noRd
.lta_ct_transition_probabilities <- function(log_intensity, n_profiles, times,
                                             derivatives = TRUE) {
  moves <- .lta_ct_moves(n_profiles)
  n_moves <- nrow(moves)
  stopifnot(
    "`log_intensity` must hold one log intensity per move, none `NA` or `Inf`" =
      is.numeric(log_intensity) && length(log_intensity) == n_moves &&
      !anyNA(log_intensity) && all(log_intensity < Inf),
    "`times` must be non-negative interval lengths" =
      is.numeric(times) && !anyNA(times) && all(times >= 0))
  size <- n_profiles
  cells <- size^2
  n_times <- length(times)
  identity <- diag(size)
  # The uniformisation rate, in logs: the largest rate of leaving a profile.
  log_leaving <- vapply(seq_len(size), function(origin) {
    values <- log_intensity[moves[, 1L] == origin]
    top <- max(values)
    if (top == -Inf) -Inf else top + log(sum(exp(values - top)))
  }, numeric(1))
  log_rate <- max(log_leaving)
  if (log_rate == -Inf || n_times == 0L) {
    # No move is ever made: every interval leaves the chain where it was.
    return(list(
      probabilities = matrix(as.vector(identity), n_times, cells, byrow = TRUE),
      derivatives = if (derivatives) array(0, c(n_times, cells, n_moves)),
      squarings = 0L))
  }
  relative <- exp(log_intensity - log_rate)
  jump <- matrix(0, size, size)
  jump[moves] <- relative
  diag(jump) <- pmax(1 - rowSums(jump), 0)
  load <- exp(log_rate + log(times))
  cap <- .lta_ct_series_load()
  # An interval beyond every representable load is taken at the largest:
  # 1100 doublings of the series' load exceed the largest double.
  squarings <- ifelse(load > cap, pmin(ceiling(log2(load / cap)), 1100), 0)
  base <- ifelse(is.finite(load), load / 2^squarings, cap)
  n_terms <- as.integer(stats::qpois(1e-18, max(base), lower.tail = FALSE)) + 2L
  # Row u: the derivative of the jump matrix's row `from` with respect to
  # the log intensity of move u, q (e_to - e_from).
  direction <- matrix(0, n_moves, size)
  direction[cbind(seq_len(n_moves), moves[, 2L])] <- relative
  direction[cbind(seq_len(n_moves), moves[, 1L])] <- -relative
  spread <- direction[rep(seq_len(n_moves), each = size), , drop = FALSE]
  # The powers of the jump matrix and their derivatives, one after another:
  # d S^n = d S^(n-1) S + S^(n-1) dS, the derivatives of the moves stacked
  # in the rows.
  terms <- Reduce(function(previous, term) {
    list(power = previous$power %*% jump,
         slope = if (derivatives) {
           previous$slope %*% jump + as.vector(previous$power[, moves[, 1L]]) * spread
         })
  }, seq_len(n_terms), accumulate = TRUE,
  init = list(power = identity,
              slope = if (derivatives) matrix(0, size * n_moves, size)))
  # The Poisson weights, each from the last: w_n = w_(n-1) m / n. The load is
  # at most 32, so the first, exp(-m), is far from underflow.
  weights <- matrix(unlist(Reduce(function(weight, term) weight * base / term,
                                  seq_len(n_terms), accumulate = TRUE,
                                  init = exp(-base))), n_times, n_terms + 1L)
  probabilities <- weights %*% t(vapply(terms, function(term) as.vector(term$power),
                                        numeric(cells)))
  slopes <- if (derivatives) {
    stacked <- weights %*% t(vapply(terms, function(term) as.vector(term$slope),
                                    numeric(cells * n_moves)))
    # A stacked derivative is (from, move) by to; the result is laid out
    # intervals by (from, to) by move.
    aperm(array(stacked, c(n_times, size, n_moves, size)), c(1L, 2L, 4L, 3L))
  }
  slopes <- if (derivatives) array(slopes, c(n_times, cells, n_moves))
  tolerance <- 1e-9
  # Doubling is a recursion on the last interval; each round doubles the
  # intervals that still have doublings to make.
  doubled <- Reduce(function(state, round) {
    active <- which(squarings >= round)
    current <- state$probabilities[active, , drop = FALSE]
    if (derivatives) {
      # Rows (interval, move): the two products of the product rule.
      repeated <- current[rep(seq_along(active), times = n_moves), , drop = FALSE]
      slope <- matrix(aperm(state$slopes[active, , , drop = FALSE], c(1L, 3L, 2L)),
                      length(active) * n_moves, cells)
      slope <- .lta_ct_products(slope, repeated, size) +
        .lta_ct_products(repeated, slope, size)
    }
    current <- .lta_ct_products(current, current, size)
    sums <- .lta_ct_row_sums(current, size)
    .lta_ct_require(all(is.finite(sums)) && max(abs(sums - 1)) <= tolerance,
                    "the rows of a squared transition matrix do not sum to one")
    current <- current / sums[, rep(seq_len(size), times = size), drop = FALSE]
    state$probabilities[active, ] <- current
    if (derivatives) {
      # The rows of a derivative sum to zero; what rounding adds is taken
      # out along the row of the transition matrix, the direction it grows in.
      drift <- .lta_ct_row_sums(slope, size)
      scale <- max(1, max(abs(slope)))
      .lta_ct_require(all(is.finite(drift)) && max(abs(drift)) <= tolerance * scale,
                      "the rows of a squared derivative do not sum to zero")
      slope <- slope - drift[, rep(seq_len(size), times = size), drop = FALSE] *
        current[rep(seq_along(active), times = n_moves), , drop = FALSE]
      state$slopes[active, , ] <- aperm(array(slope, c(length(active), n_moves, cells)),
                                        c(1L, 3L, 2L))
    }
    state
  }, seq_len(max(squarings)), list(probabilities = probabilities, slopes = slopes))
  probabilities <- doubled$probabilities
  slopes <- doubled$slopes
  sums <- .lta_ct_row_sums(probabilities, size)
  .lta_ct_require(all(is.finite(probabilities)) && min(probabilities) >= 0 &&
                    max(abs(sums - 1)) <= tolerance,
                  "the result is not a matrix of probabilities whose rows sum to one")
  if (derivatives) {
    drift <- vapply(seq_len(n_moves), function(move) {
      max(abs(.lta_ct_row_sums(matrix(slopes[, , move], n_times, cells), size)))
    }, numeric(1))
    .lta_ct_require(all(is.finite(slopes)) &&
                      max(drift) <= tolerance * max(1, max(abs(slopes))),
                    "the rows of a derivative do not sum to zero")
  }
  list(probabilities = probabilities, derivatives = slopes,
       squarings = as.integer(max(squarings)))
}
