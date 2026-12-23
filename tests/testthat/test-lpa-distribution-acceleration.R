# The accelerated EM of the t and skew-normal profile models, the normal limit
# of a t profile on the upper bound of its degrees of freedom, and the two
# starts of one skew-normal profile.

two_normal_groups <- function() {
  set.seed(9001)
  data.frame(a = c(rnorm(200), rnorm(200, 3)), b = c(rnorm(200), rnorm(200, -3)))
}

test_that("the squared extrapolation lands on the limit of a geometric sequence", {
  limit <- list(proportions = c(0.4, 0.6), means = matrix(c(0, 3, 1, -2), 2L),
                scales = list(diag(2), diag(c(2, 3))), df = c(5, 9))
  offset <- list(proportions = c(0.05, -0.05), means = matrix(c(0.3, -0.2, 0.1, 0.4), 2L),
                 scales = list(diag(0.2, 2), diag(c(-0.3, 0.1))), df = c(1, -2))
  iterate <- function(power) {
    shift <- function(value, by) value + 0.9^power * by
    list(proportions = shift(limit$proportions, offset$proportions),
         means = shift(limit$means, offset$means),
         scales = Map(shift, limit$scales, offset$scales), df = shift(limit$df, offset$df))
  }
  design <- list(df_fixed = NULL, df_bounds = c(2, 200))
  ahead <- .lpa_squarem(iterate(0), iterate(1), iterate(2), design)
  expect_equal(ahead, limit, tolerance = 1e-10)
  # Fixed degrees of freedom are not moved; a constant sequence has no step.
  fixed <- .lpa_squarem(iterate(0), iterate(1), iterate(2), list(df_fixed = c(5, 9)))
  expect_identical(fixed$df, iterate(2)$df)
  expect_null(.lpa_squarem(limit, limit, limit, design))
})

test_that("the t log density at infinite degrees of freedom is the normal one", {
  set.seed(3)
  y <- matrix(rnorm(12), 6L, 2L)
  scale <- matrix(c(1.5, 0.4, 0.4, 0.8), 2L)
  mean <- c(0.2, -0.1)
  centred <- t(t(y) - mean)
  by_hand <- -log(2 * pi) - 0.5 * log(det(scale)) -
    0.5 * rowSums((centred %*% solve(scale)) * centred)
  expect_equal(.lpa_t_log_density(y, mean, scale, Inf)$log_density, by_hand, tolerance = 1e-12)
  expect_equal(.lpa_t_log_density(y, mean, scale, 1e9)$log_density, by_hand, tolerance = 1e-6)
})

test_that("an over-fitted t model converges in the default iterations", {
  # Two normal groups: plain EM needed about 9000 iterations, the degrees of
  # freedom creeping upwards.
  data <- two_normal_groups()
  expect_no_warning(
    fit <- lpa(data, c("a", "b"), 2, distribution = "t", n_starts = 2, seed = 1))
  expect_true(fit$converged)
  expect_lt(fit$iterations, 200L)
  normal <- lpa(data, c("a", "b"), 2, model = "VVI", n_starts = 2, seed = 1)
  expect_gte(fit$log_likelihood, as.numeric(logLik(normal)))
})

test_that("a t profile on the upper bound of its degrees of freedom is reported at its normal limit", {
  data <- two_normal_groups()
  fit <- lpa(data, c("a", "b"), 1, distribution = "t", seed = 1)
  expect_true(fit$converged)
  df <- get_results(fit, "degrees_of_freedom")
  expect_identical(df$df, Inf)
  expect_true(df$at_bound)
  expect_true(df$estimated)
  # A normal profile: the maximum of the normal model, the degrees of freedom
  # still counted, and variances equal to the scales.
  normal <- lpa(data, c("a", "b"), 1, model = "VVI", seed = 1)
  expect_equal(fit$log_likelihood, as.numeric(logLik(normal)), tolerance = 1e-9)
  expect_identical(fit$n_parameters, 5L)
  profiles <- get_results(fit, "profiles")
  expect_equal(profiles$variance, profiles$scale)
  expect_equal(profiles$mean, unname(colMeans(data)), tolerance = 1e-8)
  expect_output(print(fit), "Degrees of freedom: Inf")
  # Held at the bound, the fit is lower; a fixed value is never moved.
  bounded <- lpa(data, c("a", "b"), 1, distribution = "t", df = 200, seed = 1)
  expect_gt(fit$log_likelihood, bounded$log_likelihood)
  expect_identical(bounded$parameters$df, 200)
})

test_that("a heavy-tailed t fit converges with its degrees of freedom inside the bounds", {
  set.seed(11)
  noise <- matrix(rnorm(600), 300L, 2L) / sqrt(rchisq(300L, 4) / 4)
  data <- as.data.frame(noise + rep(c(0, 5), each = 150L))
  names(data) <- c("a", "b")
  fit <- lpa(data, c("a", "b"), 2, distribution = "t", n_starts = 2, seed = 1, tol = 1e-10)
  expect_true(fit$converged)
  df <- get_results(fit, "degrees_of_freedom")
  expect_true(all(is.finite(df$df) & !df$at_bound))
  # A stationary point of plain EM: one more step gains nothing.
  design <- fit$design
  y <- as.matrix(data)
  e <- .lpa_t_e_step(y, fit$parameters)
  stepped <- .lpa_t_m_step(y, e, fit$parameters$df, design)
  expect_equal(.lpa_t_e_step(y, stepped)$log_likelihood, fit$log_likelihood, tolerance = 1e-9)
  expect_equal(stepped$df, fit$parameters$df, tolerance = 1e-3)
  expect_equal(stepped$means, unname(fit$parameters$means), tolerance = 1e-4)
})

test_that("an over-fitted skew-normal model converges in the default iterations", {
  data <- two_normal_groups()
  expect_no_warning(
    fit <- lpa(data, c("a", "b"), 2, distribution = "skew_normal", n_starts = 2, seed = 1))
  expect_true(fit$converged)
})

test_that("one skew-normal profile is started from both directions of its skew", {
  set.seed(21)
  data <- data.frame(a = 2 * abs(rnorm(300)) + rnorm(300, sd = 0.6),
                     b = 1.5 * abs(rnorm(300)) + rnorm(300, sd = 0.6))
  fit <- lpa(data, c("a", "b"), 1, distribution = "skew_normal", n_starts = 5, seed = 1)
  expect_identical(nrow(fit$starts), 2L)
  expect_equal(fit$log_likelihood, max(fit$starts$log_likelihood))
  one <- lpa(data, c("a", "b"), 1, distribution = "skew_normal", n_starts = 1, seed = 1)
  expect_identical(nrow(one$starts), 1L)
  expect_gte(fit$log_likelihood, one$log_likelihood)
  expect_identical(nrow(lpa(data, c("a", "b"), 1, distribution = "t", n_starts = 5,
                            seed = 1)$starts), 1L)
})
