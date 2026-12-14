# Structured transition matrices of a latent transition model.
#
# `lta(transition_structure = )` names a pattern for the one transition matrix
# of a homogeneous model with one group class. Every pattern is a set of
# linear restrictions on the transition probabilities p_ij (the probability
# of moving from profile i to profile j), so it is written as the table
# `lta(constraints = )` takes and fitted, counted and given standard errors by
# that machinery (R/transition-constraints.R):
#
#   "symmetric"    p_ij = p_ji for every i < j. Stated on the probabilities:
#                  with a free row of logits per origin, equal logits do not
#                  give equal probabilities, so symmetry is a restriction of
#                  the probabilities themselves (Bartolucci 2006). The matrix
#                  is doubly stochastic, its stationary distribution uniform;
#                  K (K - 1) / 2 free probabilities.
#   "tridiagonal"  p_ij fixed at `min_probability`, the engine's zero, for
#                  |i - j| > 1: a unit moves to an adjacent profile or stays
#                  (a band matrix; the profiles' order is the order of the
#                  fit). 2 (K - 1) free probabilities.
#   "equal_moves"  every off-diagonal probability equal: one probability of
#                  moving, m, spread evenly, p_ij = m / (K - 1) for i != j and
#                  p_ii = 1 - m. One free probability.
#
# Bartolucci, F. (2006). Likelihood inference for a class of latent Markov
# models under linear hypotheses on the transition probabilities. Journal of
# the Royal Statistical Society B, 68, 155-178.

#' The structures `lta(transition_structure = )` takes
#' @return A character vector, the default first.
#' @noRd
.lta_transition_structures <- function() {
  c("free", "symmetric", "tridiagonal", "equal_moves")
}

#' Write a transition structure as a `constraints` table
#'
#' @param structure One of `.lta_transition_structures()`.
#' @param constraints The caller's `constraints`, or `NULL`.
#' @param n_profiles Number of profiles (validated by the caller).
#' @param min_probability The fit's lower bound on a probability.
#' @return `constraints` unchanged for `"free"`; otherwise the structure's
#'   table (`parameter`, `from`, `to`, `value`, `equal`), or `NULL` when the
#'   structure restricts nothing (a tridiagonal matrix of two profiles).
#'   Raises `latents_bad_argument` when a structure is combined with
#'   `constraints`.
#' @noRd
.lta_structure_constraints <- function(structure, constraints, n_profiles,
                                       min_probability) {
  if (identical(structure, "free")) return(constraints)
  if (!is.null(constraints)) {
    stop(errorCondition(sprintf(paste(
      "`transition_structure = \"%s\"` restricts the transition matrix by",
      "itself; it is not combined with `constraints`. Write the whole",
      "restriction as a `constraints` table instead."), structure),
      class = "latents_bad_argument", call = NULL))
  }
  cells <- expand.grid(from = seq_len(n_profiles), to = seq_len(n_profiles))
  moves <- subset(cells, from != to)
  table <- switch(structure,
    symmetric = data.frame(
      parameter = "transition", from = moves$from, to = moves$to, value = NA_real_,
      equal = sprintf("symmetric_%d_%d", pmin(moves$from, moves$to),
                      pmax(moves$from, moves$to)),
      stringsAsFactors = FALSE),
    tridiagonal = {
      far <- subset(moves, abs(from - to) > 1L)
      data.frame(parameter = rep("transition", nrow(far)), from = far$from,
                 to = far$to, value = rep(min_probability, nrow(far)),
                 equal = rep(NA_character_, nrow(far)), stringsAsFactors = FALSE)
    },
    equal_moves = data.frame(
      parameter = "transition", from = moves$from, to = moves$to, value = NA_real_,
      equal = "moves", stringsAsFactors = FALSE))
  if (nrow(table) == 0L) return(NULL)
  rownames(table) <- NULL
  table
}
