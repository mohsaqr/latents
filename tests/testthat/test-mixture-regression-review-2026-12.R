# Regression tests for the review of 2026-12-11 of the zero-inflated,
# censored-normal and SQUAREM code in mixture_regression() (1.5.4-1.5.8): one
# block per confirmed finding, each failing on the code before the fix.

zip_rows <- function(seed = 3, n = 200) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    structural <- stats::runif(n) < stats::plogis(-0.5 + 0.8 * x)
    data.frame(x = x, y = ifelse(structural, 0, stats::rpois(n, exp(0.6 + 0.3 * x))))
  })
}

test_that("the zero-inflated NB2 dispersion terms are the derivatives in log alpha", {
  y <- c(0, 0, 1, 3, 0, 7)
  mu <- matrix(c(1, 0.4, 2, 3, 1.5, 5, 0.8, 2, 1, 4, 2.5, 6), 6L, 2L)
  alpha <- c(0.7, 1.3)
  inflation <- c(1 / 3, 0.2)
  log_f <- function(log_alpha) {
    base <- latents:::.mixture_negative_binomial_log_density(
      y, mu, matrix(exp(log_alpha), 6L, 2L, byrow = TRUE))
    latents:::.mixture_zero_inflated_log_density(y, base, inflation)
  }
  terms <- latents:::.mixture_dispersion_terms(y, mu, alpha, inflation)
  h <- 1e-4
  shift <- function(d) log(alpha) + d
  expect_equal(terms$score, (log_f(shift(h)) - log_f(shift(-h))) / (2 * h), tolerance = 1e-7)
  expect_equal(terms$curvature,
               (log_f(shift(h)) - 2 * log_f(shift(0)) + log_f(shift(-h))) / h^2,
               tolerance = 1e-5)
  # The audit's example: one zero, mu = 1, alpha = 1, pi = 1/3.
  one <- latents:::.mixture_dispersion_terms(0, matrix(1), 1, 1 / 3)
  expect_equal(drop(one$curvature), 0.037753, tolerance = 1e-5)
})

test_that("a ZINB dispersion at its floor moves to a higher interior value", {
  y <- rep(c(0, 1), c(635L, 365L))
  fit <- suppressWarnings(mixture_regression(
    y ~ 1, data.frame(y = y), 1, family = "zero_inflated_negative_binomial",
    n_starts = 1, vcov_type = "none", max_iter = 5))
  params <- fit$params
  params$beta[] <- 0
  params$inflation[] <- 0.2
  params$sigma2[] <- 1e-8
  tau <- matrix(1, 1000L, 1L)
  objective <- function(p) sum(latents:::.mixture_log_density(fit$spec, p))
  moved <- latents:::.mixture_update_dispersion(fit$spec, params, tau)
  expect_gt(moved$sigma2, 1e-3)
  expect_gt(objective(moved), objective(params))
})

test_that("zero-weight rows leave the fit as if they were absent", {
  rows <- zip_rows()
  weighted <- rbind(rows, data.frame(x = 0.3, y = 4))
  weighted$w <- c(rep(1, nrow(rows)), 0)
  rows$w <- 1
  # Inflation covariates with a zero-weight row (failed: non-conformable arrays).
  with_zero <- mixture_regression(y ~ x, weighted, 1, family = "zero_inflated_poisson",
                                  inflation_covariates = ~ x, weights = "w",
                                  n_starts = 1, vcov_type = "none")
  without <- mixture_regression(y ~ x, rows, 1, family = "zero_inflated_poisson",
                                inflation_covariates = ~ x, weights = "w",
                                n_starts = 1, vcov_type = "none")
  expect_equal(as.numeric(logLik(with_zero)), as.numeric(logLik(without)), tolerance = 1e-8)
  # A Tobit bound is set by the rows of positive weight only.
  tobit <- data.frame(y = c(0, 0, 1, 2, 3, 1.5, 0.4, 2.2, -10), w = c(rep(1, 8), 0))
  fit <- mixture_regression(y ~ 1, tobit, 1, family = "censored_normal",
                            weights = "w", n_starts = 1, vcov_type = "none")
  expect_identical(unname(fit$spec$bounds[["lower"]]), 0)
})

test_that("aliased inflation covariates are refused as not identified", {
  expect_error(mixture_regression(y ~ x, zip_rows(), 1, family = "zero_inflated_poisson",
                                  inflation_covariates = ~ x + I(2 * x), n_starts = 1),
               class = "latents_not_identified")
})

test_that("the per-class inflation guard follows identification, not nesting", {
  rows <- zip_rows(n = 120)
  # Singleton groups are rows: refused like the cross-sectional model.
  rows$id <- seq_len(nrow(rows))
  expect_error(mixture_regression(y ~ x, rows, 2, family = "zero_inflated_poisson",
                                  id = "id", class_level = "group", n_starts = 1),
               class = "latents_not_identified")
  # Inflation covariates with shared slopes identify the class intercepts.
  fit <- suppressWarnings(mixture_regression(
    y ~ 1, rows, 2, family = "zero_inflated_poisson", inflation_covariates = ~ x,
    n_starts = 2, vcov_type = "none", max_iter = 50))
  expect_s3_class(fit, "latents_mixture_regression")
})

test_that("fitted plots and predictions rebuild the inflation design on their rows", {
  fit <- mixture_regression(y ~ x, zip_rows(), 1, family = "zero_inflated_poisson",
                            inflation_covariates = ~ x, n_starts = 1)
  expect_s3_class(plot(fit, what = "fitted", predictor = "x"), "ggplot")
  new <- data.frame(x = c(-1, 0, 1))
  means <- as.data.frame(predict(fit, newdata = new, type = "response"))$fitted
  logits <- latents:::.mixture_inflation_logits(
    latents:::.mixture_new_spec(fit, new, FALSE), fit$params)
  eta <- fit$params$beta[1, 1] + fit$params$beta[2, 1] * new$x
  expect_equal(means, unname(exp(eta) * stats::plogis(-logits[, 1])), tolerance = 1e-10)
})

test_that("a censored outcome outside the fitted censoring points is refused", {
  rows <- withr::with_seed(5, {
    x <- stats::rnorm(100)
    data.frame(x = x, y = pmax(x + stats::rnorm(100), 0))
  })
  fit <- mixture_regression(y ~ x, rows, 1, family = "censored_normal", n_starts = 1)
  expect_error(predict(fit, newdata = data.frame(x = 0, y = -2), type = "posterior"),
               class = "latents_bad_data")
})

test_that("the censored mean stays in its support and is accurate far beyond a bound", {
  far <- latents:::.mixture_censored_mean(matrix(-8), 1, c(lower = 0, upper = Inf))
  # E[max(Y, 0)] = sigma phi(m) - m Phi(-m) at m = 8: a small positive value.
  expect_gt(drop(far), 0)
  expect_equal(drop(far), stats::dnorm(8) - 8 * stats::pnorm(-8), tolerance = 1e-2)
  grid <- matrix(seq(-40, 40, length.out = 81), ncol = 1)
  both <- latents:::.mixture_censored_mean(grid, 2, c(lower = -1, upper = 3))
  expect_true(all(both >= -1 & both <= 3))
  expect_true(all(diff(drop(both)) >= 0))
  # Against numerical integration of the censored outcome's expectation.
  expectation <- function(m, s, lower, upper) {
    lower * stats::pnorm((lower - m) / s) +
      upper * stats::pnorm((upper - m) / s, lower.tail = FALSE) +
      stats::integrate(function(v) v * stats::dnorm(v, m, s), lower, upper,
                       rel.tol = 1e-12)$value
  }
  etas <- c(-3, -0.5, 1, 2.5, 6)
  reference <- vapply(etas, expectation, numeric(1), s = sqrt(2), lower = -1, upper = 3)
  expect_equal(drop(latents:::.mixture_censored_mean(matrix(etas), 2, c(lower = -1, upper = 3))),
               reference, tolerance = 1e-9)
})

test_that("the Mills ratio's excess is exact in the far tail and continuous", {
  # Laplace's expansion of a + lambda: 1/x - 2/x^3 + 10/x^5 at x = -a.
  x <- c(1e4, 1e3, 200)
  expect_equal(latents:::.mixture_mills_excess(-x), 1 / x - 2 / x^3 + 10 / x^5,
               tolerance = 1e-10)
  near <- latents:::.mixture_mills_excess(c(-8 - 1e-9, -8 + 1e-9))
  expect_equal(near[1], near[2], tolerance = 1e-7)
  pieces <- latents:::.mixture_censored_pieces(0, matrix(1e4), 1, c(lower = 0, upper = Inf))
  # Information lambda (a + lambda) at a = -1e4: about 1 (the normal's 1 / sigma^2).
  expect_equal(drop(pieces$weight), 1, tolerance = 1e-6)
})

test_that("a SQUAREM cycle stops at a failed plain step", {
  step <- function(state, expectation) {
    next_state <- state + 1
    list(state = next_state,
         expectation = list(log_likelihood = if (next_state >= 2) -Inf else -10 + next_state))
  }
  accelerator <- list(flatten = identity, restore = function(state, theta) theta,
                      valid = function(state) TRUE)
  cycle <- latents:::.latents_squarem_cycle(step, 0, list(log_likelihood = -10),
                                            function(state) NULL, accelerator)
  expect_identical(cycle$history, c(-9, -Inf))
  expect_false(cycle$accelerated)
  failing_first <- latents:::.latents_squarem_cycle(step, 1, list(log_likelihood = -9),
                                                    function(state) NULL, accelerator)
  expect_identical(failing_first$history, -Inf)
})

test_that("inflation covariates count as used by the trajectory model", {
  spec <- list(response_name = "y", terms = stats::terms(y ~ time),
               inflation_covariates = ~ treatment)
  expect_true(latents:::.trajectory_uses(spec, "treatment"))
  expect_false(latents:::.trajectory_uses(spec, "outcome"))
})

test_that("a censored class trajectory is its expected observed outcome", {
  panel <- withr::with_seed(4, {
    class <- 1L + (stats::runif(80) < 0.45)
    panel <- data.frame(id = rep(seq_len(80), each = 4L), wave = rep(0:3, 80))
    latent <- ifelse(class[panel$id] == 1L, -0.5 + 0.1 * panel$wave, 1 + 0.6 * panel$wave)
    panel$score <- pmax(latent + stats::rnorm(nrow(panel)), 0)
    panel
  })
  fit <- mixture_regression(score ~ wave, panel, 2, family = "censored_normal",
                            id = "id", class_level = "group", n_starts = 2)
  rows <- data.frame(wave = c(0, 3))
  view <- latents:::.trajectory_band(fit, rows, latents:::.trajectory_inference(fit), 0.95)
  design <- cbind(1, rows$wave)
  expected <- vapply(seq_len(2L), function(k) {
    drop(latents:::.mixture_censored_mean(matrix(design %*% fit$params$beta[, k]),
                                          fit$params$sigma2[k], fit$spec$bounds))
  }, numeric(2))
  expect_equal(view$estimate, as.vector(expected), tolerance = 1e-10)
  expect_true(all(view$conf_low >= 0))
})

test_that("an inflation slope separating zeros from counts is warned about", {
  rows <- withr::with_seed(8, {
    x <- rep(c(-1, 1), each = 60)
    data.frame(x = x, y = ifelse(x > 0, 0, stats::rpois(120, 3) + 1))
  })
  expect_warning(mixture_regression(y ~ 1, rows, 1, family = "zero_inflated_poisson",
                                    inflation_covariates = ~ x, n_starts = 1,
                                    vcov_type = "none", max_iter = 2000),
                 class = "latents_separation")
})
