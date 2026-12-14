# Quantities derived from the intensity matrix of a continuous-time
# transition fit: the stationary distribution, the diagonal of the matrix
# and transition probabilities over several intervals.

#' Check the intervals a transition table is asked for
#' @param interval The caller's value.
#' @return The intervals; raises `latents_bad_argument` unless they are
#'   distinct positive finite numbers.
#' @noRd
.lta_ct_check_intervals <- function(interval) {
  .latents_require(
    "`interval` must hold positive finite numbers of time units, each once" =
      is.numeric(interval) && length(interval) >= 1L && all(is.finite(interval)) &&
      all(interval > 0) && anyDuplicated(interval) == 0L)
  interval
}

#' The relative size below which a pivot of the balance equations is zero
#' @return `1e-12`: an intensity matrix whose rank is short of `K - 1` at
#'   this tolerance has more than one closed set of profiles to working
#'   accuracy.
#' @noRd
.lta_ct_stationary_tolerance <- function() 1e-12

#' The stationary distribution of an intensity matrix
#'
#' The distribution \eqn{\pi} with \eqn{\pi Q = 0} and \eqn{\sum \pi = 1}.
#' It is unique when the chain has one closed set of profiles, which is when
#' Q has rank `K - 1`; the equations are solved with the rows of Q divided by
#' the largest rate of leaving, so the answer does not depend on the unit of
#' time.
#'
#' @param generator A profiles-by-profiles intensity matrix; rows sum to
#'   zero.
#' @return One probability per profile, or `NA` for every profile when no
#'   move is made or the distribution is not unique.
#' @noRd
.lta_ct_stationary <- function(generator) {
  stopifnot("`generator` must be a square numeric matrix without `NA`" =
              is.matrix(generator) && is.numeric(generator) &&
              nrow(generator) == ncol(generator) && !anyNA(generator))
  size <- nrow(generator)
  none <- rep(NA_real_, size)
  largest <- max(abs(diag(generator)))
  if (!is.finite(largest) || largest <= 0) return(none)
  balance <- t(generator) / largest
  rank <- qr(balance, tol = .lta_ct_stationary_tolerance())$rank
  if (rank != size - 1L) return(none)
  solution <- qr.solve(rbind(balance, 1), c(numeric(size), 1),
                       tol = .lta_ct_stationary_tolerance())
  # Rounding can leave a profile that is never occupied a hair below zero.
  solution <- pmax(solution, 0)
  solution / sum(solution)
}

#' The stationary table, with a warning when there is no such distribution
#' @param cells The table's rows: `profile`, `probability`, `standard_error`,
#'   `conf_low` and `conf_high`.
#' @return `cells` without row names. Warns with class
#'   `latents_no_stationary` when the probabilities are `NA`.
#' @noRd
.lta_ct_stationary_table <- function(cells) {
  if (anyNA(cells$probability)) {
    warning(warningCondition(paste(
      "The intensity matrix of this fit has no unique stationary distribution",
      "to working accuracy (more than one closed set of profiles, or no move",
      "at all), so the `\"stationary\"` table holds `NA`."),
      class = "latents_no_stationary", call = NULL))
  }
  data.frame(cells, row.names = NULL)
}

#' The rows of the intensity table with the diagonal of the matrix added
#'
#' The diagonal cell of a profile is minus its rate of leaving. Its standard
#' error is that of the rate, and its interval the mirror image of the
#' rate's, which is formed on the log scale.
#'
#' @param cells The off-diagonal rows: `from`, `to`, `intensity`,
#'   `standard_error`, `conf_low` and `conf_high`.
#' @param leaving The rates of leaving, one row per `profile`, with
#'   `intensity`, `standard_error`, `conf_low` and `conf_high`.
#' @return The rows of the whole matrix, by `from` and then `to`.
#' @noRd
.lta_ct_with_diagonal <- function(cells, leaving) {
  diagonal <- data.frame(from = leaving$profile, to = leaving$profile,
                         intensity = -leaving$intensity,
                         standard_error = leaving$standard_error,
                         conf_low = -leaving$conf_high,
                         conf_high = -leaving$conf_low)
  whole <- rbind(cells, diagonal)
  whole[order(whole$from, whole$to), , drop = FALSE]
}
