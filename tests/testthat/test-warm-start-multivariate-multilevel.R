# A refit offered a fit's estimates (replicate weights, the bootstrap,
# monte_carlo(); `.latents_replicate_refit()`, `.latents_bootstrap_refit()`)
# starts from them in the regressions with several outcomes and in the
# mixtures with random effects of clusters, and keeps the fit's classes.

skip_on_cran()

warm_quiet <- function(expr) {
  suppressMessages(withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  }))
}

test_that("a regression with several outcomes is refitted from the fit's estimates", {
  data <- withr::with_seed(11, {
    n <- 300L
    k <- 1L + stats::rbinom(n, 1L, 0.45)
    x <- stats::rnorm(n)
    data.frame(x = x, y = c(0, 4)[k] + c(1, -0.5)[k] * x + stats::rnorm(n, sd = 0.8),
               z = c(1, -1)[k] + 0.4 * x + stats::rnorm(n, sd = 0.8),
               count = stats::rpois(n, exp(c(0.2, 1.4)[k] + 0.3 * x)))
  })
  independent <- function() {
    warm_quiet(mixture_regression(list(y ~ x, count ~ x), data, n_classes = 2,
                                  family = c("gaussian", "poisson"), n_starts = 2, seed = 1))
  }
  correlated <- function() {
    warm_quiet(mixture_regression(list(y ~ x, z ~ x), data, n_classes = 2,
                                  residual_covariance = "equal", n_starts = 2, seed = 1))
  }
  for (refit in list(independent, correlated)) {
    fit <- refit()
    expect_s3_class(fit, "latents_multivariate_regression")
    started <- latents:::.latents_bootstrap_refit(fit, refit)
    expect_true(started$warm)
    expect_identical(started$fit$starts$kind, "estimates")
    expect_equal(started$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
    expect_equal(coef(started$fit), coef(fit), tolerance = 1e-4)
    # The classes of the start are the classes of the refit, whatever their
    # sizes: the fit with its classes renumbered gives its own numbering back.
    renumbered <- fit
    renumbered$params <- latents:::.mvr_permute(fit$spec, fit$params, 2:1)
    swapped <- latents:::.latents_bootstrap_refit(renumbered, refit)
    expect_true(swapped$warm)
    expect_equal(swapped$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
    expect_equal(unname(colSums(swapped$fit$expectation$tau)),
                 rev(unname(colSums(fit$expectation$tau))), tolerance = 1e-3)
  }
  # Another model takes no start from the fit.
  other <- latents:::.latents_bootstrap_refit(fit, independent)
  expect_false(other$warm)
})

test_that("a mixture with random effects of clusters is refitted from the fit's estimates", {
  data <- withr::with_seed(11, {
    n_clusters <- 40L
    cluster <- rep(seq_len(n_clusters), each = 8L)
    n <- length(cluster)
    x <- stats::rnorm(n)
    class <- 1L + (stats::runif(n) <
                     stats::plogis(-0.2 + 1.2 * stats::rnorm(n_clusters)[cluster]))
    data.frame(
      school = cluster, x = x,
      u1 = as.integer(stats::runif(n) < c(0.15, 0.85)[class]),
      u2 = as.integer(stats::runif(n) < c(0.2, 0.8)[class]),
      u3 = as.integer(stats::runif(n) < c(0.25, 0.9)[class]),
      z = stats::rnorm(n, c(0, 2)[class]),
      y = c(0, 3)[class] + c(1, -0.5)[class] * x +
        0.8 * stats::rnorm(n_clusters)[cluster] + stats::rnorm(n))
  })
  items <- c("u1", "u2", "u3")
  profiles <- function() {
    warm_quiet(multilpa(data, c(items, "z"), "school", n_profiles = 2, categorical = items,
                        random_membership = TRUE, n_starts = 2, seed = 1))
  }
  regression <- function() {
    warm_quiet(mixture_regression(y ~ x, data, n_classes = 2, id = "school",
                                  class_level = "observation", random = "intercept",
                                  n_starts = 2, seed = 1))
  }
  for (refit in list(profiles, regression)) {
    fit <- refit()
    expect_s3_class(fit, "latents_multilevel_random")
    started <- latents:::.latents_bootstrap_refit(fit, refit)
    if (isTRUE(fit$boundary)) next
    expect_true(started$warm)
    expect_identical(started$fit$starts$kind, "estimates")
    expect_equal(started$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-5)
    expect_equal(started$fit$theta, fit$theta, tolerance = 1e-3)
  }
})
