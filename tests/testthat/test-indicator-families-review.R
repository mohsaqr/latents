# Regression tests for the review of the censored, zero-inflated and
# cumulative ordinal indicator families (2026-12-11). Each test failed on the
# code before its fix.

skip_on_cran()

review_transitions <- function(seed = 11, n = 200) {
  set.seed(seed)
  state <- cbind(rbinom(n, 1, 0.5) + 1, 0)
  state[, 2L] <- ifelse(runif(n) < 0.8, state[, 1L], 3L - state[, 1L])
  data.frame(id = rep(seq_len(n), each = 2), time = rep(1:2, n),
             profile = as.vector(t(state)))
}

tobit_log_likelihood <- function(y, mean, variance, lower) {
  sum(ifelse(y <= lower, pnorm((lower - mean) / sqrt(variance), log.p = TRUE),
             dnorm(y, mean, sqrt(variance), log = TRUE)))
}

test_that("the censored update is equivariant under a shift of the data", {
  # Finding 1: in raw coordinates a far-off origin left the Newton step
  # stuck at its start (variance 12.67 against the optimum's 14.18).
  solve_at <- function(shift) {
    y <- c(0, 1, 2, 3, 7, 9) + shift
    solved <- .latents_censored_maximize(y, c(lower = shift, upper = Inf),
                                         matrix(1, 6, 1), mean(y), var(y),
                                         floor = 1e-8 * var(y))
    c(mean = solved$means - shift, variance = solved$variances)
  }
  near <- solve_at(0)
  far <- solve_at(1e8)
  expect_equal(far, near, tolerance = 1e-6)
  expect_equal(near[["variance"]], 14.184223, tolerance = 1e-6)
  y <- c(0, 1, 2, 3, 7, 9)
  optimum <- optim(c(3, 1), function(p) tobit_log_likelihood(y, p[1], exp(p[2]), 0),
                   control = list(fnscale = -1, reltol = 1e-14))
  expect_equal(tobit_log_likelihood(y, far[["mean"]], far[["variance"]], 0),
               optimum$value, tolerance = 1e-8)
  scaled <- solve_at(0)
  rescaled <- {
    y <- c(0, 1, 2, 3, 7, 9) * 1e-6
    solved <- .latents_censored_maximize(y, c(lower = 0, upper = Inf), matrix(1, 6, 1),
                                         mean(y), var(y), floor = 1e-8 * var(y))
    c(mean = solved$means * 1e6, variance = solved$variances * 1e12)
  }
  expect_equal(rescaled, scaled, tolerance = 1e-6)
})
