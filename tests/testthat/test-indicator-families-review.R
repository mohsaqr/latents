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

test_that("the transition finish keeps cumulative thresholds ordered", {
  # Finding 2: with an empty middle category the raw search reversed the
  # thresholds (39.9, -29.1), where the category probabilities summed to 2.
  long <- review_transitions()
  long$x <- rnorm(nrow(long), c(0, 1.5)[long$profile])
  long$o <- factor(ifelse(runif(nrow(long)) < c(0.3, 0.7)[long$profile], "high", "low"),
                   levels = c("low", "middle", "high"))
  fit <- quietly(lta(long, c("x", "o"), "id", 2, "time", ordinal = "o",
                     ordinal_model = "cumulative", n_starts = 2, seed = 1),
                 c(.multilpa_expected_warnings, "latents_unused_category"))
  thresholds <- fit$measurement[[1L]]$ordinal_intercepts$o
  expect_true(all(diff(thresholds) >= 0))
  probabilities <- exp(.latents_cumulative_log_probabilities(
    thresholds, fit$measurement[[1L]]$ordinal_locations[, "o"]))
  expect_equal(rowSums(probabilities), c(1, 1), tolerance = 1e-12)
  # Without the empty category the model is the same binary logit model.
  dropped <- quietly(lta(transform(long, o = droplevels(o)), c("x", "o"), "id", 2,
                         "time", ordinal = "o", ordinal_model = "cumulative",
                         n_starts = 2, seed = 1))
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(dropped)), tolerance = 1e-6)
})

test_that("the ordered-threshold chart round-trips and carries the gradient", {
  groups <- list(c(2L, 3L, 4L))
  chart <- .lta_ordered_chart(groups)
  theta <- c(0.3, -1, 0.5, 2.25, 7)
  point <- chart$to_search(theta)
  expect_equal(chart$to_pack(point), theta, tolerance = 1e-14)
  objective <- function(v) sum(sin(chart$to_pack(v)) * seq_along(v))
  packed_gradient <- cos(theta) * seq_along(theta)
  numeric_gradient <- vapply(seq_along(point), function(i) {
    step <- replace(numeric(length(point)), i, 1e-6)
    (objective(point + step) - objective(point - step)) / 2e-6
  }, numeric(1))
  expect_equal(chart$gradient(packed_gradient, point), numeric_gradient, tolerance = 1e-7)
})
