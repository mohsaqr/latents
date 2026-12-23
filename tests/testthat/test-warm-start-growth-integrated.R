# A refit offered a fit's estimates (replicate weights, the bootstrap,
# monte_carlo()) starts the integrated growth mixtures from them: one start,
# refined by the engine's search, the classes in the fit's order.

skip_on_cran()

warm_gi_quiet <- function(expr) {
  suppressMessages(withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  }))
}

expect_warm_refit <- function(fit, refit) {
  started <- warm_gi_quiet(latents:::.latents_bootstrap_refit(fit, refit))
  expect_true(started$warm)
  expect_identical(class(started$fit), class(fit))
  expect_identical(started$fit$starts$kind, "estimates")
  expect_equal(started$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-4)
  expect_identical(names(coef(started$fit)), names(coef(fit)))
  expect_equal(unname(coef(started$fit)), unname(coef(fit)), tolerance = 1e-2)
}

test_that("an integrated growth mixture is refitted from its estimates", {
  data <- withr::with_seed(21, {
    n <- 100L
    k <- ifelse(stats::runif(n) < 0.6, 1L, 2L)
    u <- stats::rnorm(n, sd = 0.7)
    long <- expand.grid(time = 0:3, id = seq_len(n))
    eta <- c(-1.5, 1.5)[k[long$id]] + c(0.5, -0.4)[k[long$id]] * long$time + u[long$id]
    long$y <- stats::rbinom(nrow(long), 1L, stats::plogis(eta))
    long[c("id", "time", "y")]
  })
  call <- function() {
    mixture_regression(y ~ time, data, n_classes = 2, family = "binomial", id = "id",
                       class_level = "group", random = "intercept", n_starts = 2,
                       seed = 1, integration_points = 7, vcov_type = "none")
  }
  fit <- warm_gi_quiet(call())
  expect_s3_class(fit, "latents_growth_integrated")
  expect_warm_refit(fit, call)
})

test_that("a two-part growth mixture is refitted from its estimates", {
  data <- withr::with_seed(5, {
    n <- 100L
    class <- sample(1:2, n, TRUE, c(0.65, 0.35))
    effect <- stats::rnorm(n, sd = 0.7)
    out <- data.frame(id = rep(seq_len(n), each = 4L), time = rep(0:3, n))
    person <- out$id
    any_amount <- stats::rbinom(nrow(out), 1L, stats::plogis(
      c(-0.5, 1.5)[class[person]] + c(0.4, -0.2)[class[person]] * out$time + effect[person]))
    log_amount <- c(0.5, 2.5)[class[person]] + c(0.3, -0.1)[class[person]] * out$time +
      0.5 * effect[person] + stats::rnorm(nrow(out), 0, 0.6)
    out$y <- ifelse(any_amount == 1L, exp(log_amount), 0)
    out
  })
  call <- function() {
    mixture_regression(
      y ~ time, data, n_classes = 2, family = "two_part", id = "id", class_level = "group",
      random = "intercept", random_covariance = "equal", variance = "equal", n_starts = 2,
      seed = 1, integration_points = 7, vcov_type = "none")
  }
  fit <- warm_gi_quiet(call())
  expect_s3_class(fit, "latents_growth_two_part")
  expect_warm_refit(fit, call)
})
