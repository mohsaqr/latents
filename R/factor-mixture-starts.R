# Starts of a factor mixture that vary the factor parameters.
#
# A start of the profile engine is a partition: its first M-step takes the
# loadings, factor covariances and unique variances from the partition's
# scatter by principal axes (`.latents_factor_initial()`,
# `.latents_clark_initial()`), a fixed function of the partition. Two starts
# that find one partition are then one start, and with one profile every
# start is the same: a maximum is "replicated" by every start although the
# factor part was started once (fmm review of 2026-12-24, F3: thirty of
# thirty starts at -4460.90 where a higher maximum exists, and a nested model
# above the larger one). Part of the starts therefore begin from those values
# moved at random: with one profile every start after the first, with three
# or more half of the second pool (`.latents_fmm_second_pool()`).

#' Whether a start's factor parameters are varied at random
#' @param start_index The start's index in the pool.
#' @param n_profiles The number of profiles.
#' @param screen The screening controls, or `NULL`.
#' @return `TRUE` or `FALSE`.
#' @noRd
.latents_fmm_varies <- function(start_index, n_profiles, screen) {
  if (n_profiles == 1L) return(start_index > 1L)
  after <- screen$second$after
  !is.null(after) && start_index > after && (start_index - after) %% 2L == 1L
}

#' Evaluate with random numbers of a stream of its own
#'
#' The stream is seeded from the fit's seed and the start's index, and the
#' session's stream is put back: the other starts draw the numbers they would
#' have drawn. Without a seed the session's stream is used.
#' @param seed The fit's seed, or `NULL`.
#' @param start_index The start's index.
#' @param draw A function of no arguments.
#' @return The value of `draw()`.
#' @noRd
.latents_own_stream <- function(seed, start_index, draw) {
  if (is.null(seed)) return(draw())
  saved <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(saved)) rm(".Random.seed", envir = globalenv()) else
    assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
  set.seed(as.integer((abs(as.numeric(seed)) * 104729 + start_index * 7919) %% 2147483647))
  draw()
}

#' Move a start's factor parameters at random
#'
#' The loadings, factor covariances and unique variances the first M-step
#' would take from the start's own moments are computed, then each free
#' loading is multiplied by a log-normal factor (log standard deviation 0.7)
#' and its sign turned with probability one quarter, each factor's scale and
#' each unique variance multiplied by log-normal factors. Fixed loadings (the
#' zeros and ones of a pattern or of Clark's reference indicators) stay, and
#' what the structure holds equal across profiles is moved by one draw. The
#' start then carries these loadings and the covariances they imply, and the
#' first M-step continues from them (its warm path).
#' @param initial A start (`.multilpa_initialize()`).
#' @param structure The factor structure code.
#' @param min_variance The variance lower bound.
#' @param seed,start_index For `.latents_own_stream()`.
#' @return The start, with `loadings`, `covariances`, `variances` and, for
#'   Clark's models, `factor_covariances`; unchanged without factors.
#' @noRd
.latents_fmm_vary_start <- function(initial, structure, min_variance, seed, start_index) {
  factor <- .latents_factor_structure(structure)
  q <- factor$n_factors
  if (is.null(initial$covariances) || q < 1L) return(initial)
  d <- dim(initial$covariances)[1L]
  k <- dim(initial$covariances)[3L]
  clark <- identical(factor$family, "clark")
  samples <- lapply(seq_len(k), function(profile) matrix(initial$covariances[, , profile], d, d))
  weights <- colSums(matrix(initial$profile_probabilities, ncol = k))
  state <- if (clark) {
    .latents_clark_initial(unname(as.matrix(initial$means)), samples, weights, factor,
                           min_variance)
  } else .latents_factor_initial(samples, weights, factor, min_variance)
  free <- .latents_factor_layout(factor, d)$free %||% matrix(TRUE, d, q)
  zero <- identical(factor$factor_variances, "zero")
  equal_factors <- !identical(factor$factor_variances, "varying")
  draws <- .latents_own_stream(seed, start_index, function() {
    one <- function() {
      list(loadings = matrix(exp(stats::rnorm(d * q, sd = 0.7)) *
                               ifelse(stats::runif(d * q) < 0.25, -1, 1), d, q),
           factors = exp(stats::rnorm(q, sd = 0.35)),
           uniquenesses = exp(stats::rnorm(d, sd = 0.7)))
    }
    lapply(seq_len(k), function(profile) one())
  })
  pick <- function(shared, part, profile) draws[[if (shared) 1L else profile]][[part]]
  moved <- lapply(seq_len(k), function(profile) {
    loadings <- matrix(state$loadings[, , profile], d, q)
    multiplier <- pick(factor$loadings_shared, "loadings", profile)
    loadings[free] <- loadings[free] * multiplier[free]
    phi <- if (!clark) diag(q) else if (zero) matrix(0, q, q) else {
      scale <- pick(equal_factors, "factors", profile)
      matrix(state$factor_covariances[, , profile], q, q) * tcrossprod(scale)
    }
    uniquenesses <- pmax(state$uniquenesses[profile, ] *
                           pick(factor$uniqueness_shared, "uniquenesses", profile),
                         min_variance)
    list(loadings = loadings, phi = phi,
         covariance = loadings %*% phi %*% t(loadings) + diag(uniquenesses, d))
  })
  bind <- function(part, rows, columns) {
    array(unlist(lapply(moved, `[[`, part), use.names = FALSE), c(rows, columns, k))
  }
  initial$loadings <- bind("loadings", d, q)
  if (clark) initial$factor_covariances <- bind("phi", q, q)
  initial$covariances <- bind("covariance", d, d)
  if (!is.null(initial$variances)) {
    initial$variances[] <- t(vapply(moved, function(part) diag(part$covariance), numeric(d)))
  }
  initial
}
