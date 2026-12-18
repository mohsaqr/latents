# Base-R references of the continuous-time latent transition (hidden Markov)
# model, written from the model's definition and independent of the package.
#
# A unit's profile follows a continuous-time Markov chain with intensity
# matrix Q (q_rs the rate of moving from r to s, q_rr = -sum of the row's
# other entries); it is observed at its own times, and over a gap d between
# two observations the transition probabilities are exp(Q d). Covariates
# act on the log intensities, log q_rs = b0_rs + (z - centre)' b_rs, with z
# read at the observation that starts the gap and centred at its mean over
# those observations.

#' The matrix exponential by its power series, with scaling and squaring
#'
#' exp(A) = (sum_n (A / 2^s)^n / n!)^(2^s), with s chosen so that the scaled
#' matrix has a norm of at most a half; 20 terms then leave a remainder
#' below 1e-25.
#' @param a A square matrix.
#' @return exp(a).
ct_matrix_exponential <- function(a) {
  stopifnot("`a` must be a square numeric matrix" =
              is.matrix(a) && is.numeric(a) && nrow(a) == ncol(a) && all(is.finite(a)))
  squarings <- max(0L, ceiling(log2(max(rowSums(abs(a))) / 0.5)))
  scaled <- a / 2^squarings
  terms <- Reduce(\(term, n) term %*% scaled / n, seq_len(20L), diag(nrow(a)), accumulate = TRUE)
  Reduce(\(power, step) power %*% power, seq_len(squarings), Reduce(`+`, terms))
}

#' Every sequence of `n_states` states over `n_occasions` occasions
ct_paths <- function(n_states, n_occasions) {
  as.matrix(expand.grid(rep(list(seq_len(n_states)), n_occasions)))
}

#' Log likelihood of each unit by a sum over every sequence of profiles
#'
#' The parameters are read from a named vector by the names of coef():
#' `mean.profile_k.<item>`, `log_variance.profile_k.<item>` (or
#' `log_variance.<item>`), `logit.profile_k.<item>.<level>` (the log odds of
#' a level against the item's first), `initial.profile_k` (the log odds
#' against profile 1), `log_intensity.r->s` and `log_intensity.r->s.<covariate>`.
#' @param data Long data: `id`, `time` and the indicators; a missing value
#'   contributes a factor of one.
#' @param theta The named parameters.
#' @param n_profiles Number of profiles.
#' @param continuous Names of the Gaussian indicators.
#' @param categorical Named list: the levels of each categorical indicator.
#' @param covariates Names of the covariates of the intensities.
#' @return One log likelihood per unit, in order of `id`.
ct_path_log_likelihoods <- function(data, theta, n_profiles, continuous = character(),
                                    categorical = list(), covariates = character()) {
  get <- function(...) {
    name <- sprintf(...)
    stopifnot("coef() names the parameter" = all(name %in% names(theta)))
    unname(theta[name])
  }
  states <- seq_len(n_profiles)
  data <- data[order(data$id, data$time), ]
  last <- !duplicated(data$id, fromLast = TRUE)
  centre <- colMeans(as.matrix(data[!last, covariates, drop = FALSE]))
  moves <- expand.grid(to = states, from = states)
  moves <- moves[moves$from != moves$to, ]
  intensity <- function(z) {
    log_rate <- get("log_intensity.%d->%d", moves$from, moves$to) +
      vapply(seq_len(nrow(moves)), \(move) {
        sum(get("log_intensity.%d->%d.%s", moves$from[move], moves$to[move], covariates) *
              (z - centre))
      }, numeric(1))
    q <- matrix(0, n_profiles, n_profiles)
    q[cbind(moves$from, moves$to)] <- exp(log_rate)
    diag(q) <- -rowSums(q)
    q
  }
  initial <- exp(c(0, get("initial.profile_%d", states[-1L])))
  initial <- initial / sum(initial)
  # density[row, state] of the data's rows.
  density <- vapply(states, \(state) {
    gaussian <- lapply(continuous, \(item) {
      shared <- sprintf("log_variance.%s", item)
      log_variance <- if (shared %in% names(theta)) theta[[shared]] else
        get("log_variance.profile_%d.%s", state, item)
      d <- stats::dnorm(data[[item]], get("mean.profile_%d.%s", state, item),
                        sqrt(exp(log_variance)))
      replace(d, is.na(d), 1)
    })
    response <- lapply(names(categorical), \(item) {
      levels <- categorical[[item]]
      odds <- exp(c(0, get("logit.profile_%d.%s.%s", state, item, levels[-1L])))
      d <- (odds / sum(odds))[match(as.character(data[[item]]), levels)]
      replace(d, is.na(d), 1)
    })
    Reduce(`*`, c(gaussian, response), rep(1, nrow(data)))
  }, numeric(nrow(data)))
  rows_of <- split(seq_len(nrow(data)), data$id)
  vapply(rows_of, \(rows) {
    occasions <- seq_along(rows)
    paths <- ct_paths(n_profiles, length(rows))
    start <- initial[paths[, 1L]] * density[rows[1L], paths[, 1L]]
    weight <- Reduce(\(weight, t) {
      z <- unlist(data[rows[t - 1L], covariates, drop = FALSE])
      step <- ct_matrix_exponential(intensity(z) * (data$time[rows[t]] - data$time[rows[t - 1L]]))
      weight * step[cbind(paths[, t - 1L], paths[, t])] * density[rows[t], paths[, t]]
    }, occasions[-1L], start)
    log(sum(weight))
  }, numeric(1))
}

#' Draw a continuous-time hidden Markov panel from its definition
#'
#' The chain of a unit is drawn as a jump process: it stays in profile r for
#' an exponential time of rate -q_rr and then moves to s with probability
#' q_rs / -q_rr. The profile at an observation time is the one the path is
#' in at that time. No matrix exponential is used.
#' @param design A list: `n_units`, `n_occasions`, `intensity` (Q),
#'   `initial`, and `means` with `sds` (profiles by Gaussian indicators) or
#'   `second` (profiles by binary indicators: the probability of category 2).
#' @param seed Seed.
#' @return Long data: `id`, `time` (the first uniform on 0 to 1, then gaps
#'   of 0.1 plus an exponential of mean 1, four decimals), the indicators.
ct_draw_panel <- function(design, seed) {
  set.seed(seed)
  q <- design$intensity
  n_states <- nrow(q)
  leave <- -diag(q)
  jump <- q / leave
  diag(jump) <- 0
  n_jumps <- 200L
  draw_state <- function(probability) 1L + sum(stats::runif(1L) > cumsum(probability)[-n_states])
  units <- lapply(seq_len(design$n_units), \(unit) {
    time <- round(cumsum(c(stats::runif(1L), stats::rexp(design$n_occasions - 1L, 1) + 0.1)), 4)
    visited <- Reduce(\(state, step) draw_state(jump[state, ]), seq_len(n_jumps),
                      draw_state(design$initial), accumulate = TRUE)
    left_at <- time[1L] + cumsum(stats::rexp(n_jumps + 1L, leave[visited]))
    stopifnot("the drawn path covers the unit's observation times" =
                left_at[n_jumps + 1L] > time[design$n_occasions])
    state <- visited[findInterval(time, left_at) + 1L]
    values <- if (is.null(design$second)) {
      matrix(round(stats::rnorm(length(design$means[state, ]), design$means[state, ],
                                design$sds[state, ]), 4), length(state),
             dimnames = list(NULL, sprintf("y%d", seq_len(ncol(design$means)))))
    } else {
      matrix(1L + stats::rbinom(length(design$second[state, ]), 1L, design$second[state, ]),
             length(state), dimnames = list(NULL, sprintf("u%d", seq_len(ncol(design$second)))))
    }
    data.frame(id = unit, time = time, values)
  })
  do.call(rbind, units)
}

# The two recovery designs of test-lta-continuous-time-recovery.R.
ct_recovery_designs <- list(
  gaussian = list(
    label = "2 profiles, 2 Gaussian indicators, 400 units of 6 occasions",
    n_units = 400L, n_occasions = 6L, initial = c(0.6, 0.4),
    intensity = rbind(c(-0.4, 0.4), c(0.25, -0.25)),
    means = rbind(c(0, 1), c(2, -1)), sds = rbind(c(1, 0.8), c(0.9, 1.1))),
  binary = list(
    label = "3 profiles, 4 binary indicators, 600 units of 7 occasions",
    n_units = 600L, n_occasions = 7L, initial = c(0.4, 0.35, 0.25),
    intensity = rbind(c(-0.4, 0.3, 0.1), c(0.2, -0.45, 0.25), c(0.1, 0.3, -0.4)),
    second = rbind(c(0.1, 0.1, 0.15, 0.1), c(0.85, 0.9, 0.15, 0.1), c(0.9, 0.85, 0.9, 0.85))))
ct_recovery_seeds <- c(501L, 502L, 503L)
ct_recovery_cases <- function() {
  cases <- expand.grid(seed = ct_recovery_seeds, design = names(ct_recovery_designs),
                       stringsAsFactors = FALSE)
  cases$case <- sprintf("%s-%d", cases$design, cases$seed)
  cases
}
