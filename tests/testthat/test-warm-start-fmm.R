# Refits of factor mixtures from a fit's estimates (replicate weights, the
# bootstrap, monte_carlo()): the categorical, structural and two-level
# engines take the fit as their one start and keep the order of its profiles.

skip_on_cran()

wsf_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# The refit of the same data from the fit's estimates is the fit.
expect_warm_refit <- function(fit, refit) {
  started <- wsf_quiet(latents:::.latents_bootstrap_refit(fit, refit))
  expect_true(started$warm)
  expect_s3_class(started$fit, class(fit)[[1L]])
  expect_identical(nrow(started$fit$starts), 1L)
  expect_equal(started$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  expect_identical(names(coef(started$fit)), names(coef(fit)))
  expect_equal(unname(coef(started$fit)), unname(coef(fit)), tolerance = 1e-2)
}

test_that("a categorical factor mixture is refitted from the fit's estimates", {
  data <- withr::with_seed(11, {
    n <- 500L
    profile <- stats::rbinom(n, 1L, 0.45) + 1L
    f <- stats::rnorm(n)
    thresholds <- rbind(c(-1.5, -1, -1.2, 1.5, 1, 1.2), c(1.5, 1, 1.2, -1.5, -1, -1.2))
    values <- vapply(1:6, function(item) {
      stats::rbinom(n, 1L, stats::plogis(f - thresholds[profile, item]))
    }, numeric(n))
    stats::setNames(as.data.frame(values), paste0("u", 1:6))
  })
  call <- function() {
    fmm(data, names(data), n_profiles = 2, categorical = names(data), loadings = "equal",
        n_starts = 2, n_screen = 6, seed = 3)
  }
  fit <- wsf_quiet(call())
  expect_s3_class(fit, "latents_fmm_categorical")
  expect_warm_refit(fit, call)
})

test_that("a structural factor mixture is refitted from the fit's estimates", {
  data <- withr::with_seed(11, {
    n <- 400L
    x <- stats::rnorm(n)
    w <- stats::rnorm(n)
    high <- stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.9 * x))
    f <- 2.4 * high + 0.5 * w + stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9, 0.6)) + matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    stats::setNames(data.frame(y, x = x, w = w), c(paste0("y", 1:5), "x", "w"))
  })
  call <- function() {
    fmm(data, paste0("y", 1:5), n_profiles = 2, intercepts = "equal",
        profile_covariates = "x", factor_regressions = "factor_1 ~ w", n_starts = 6,
        seed = 1)
  }
  fit <- wsf_quiet(call())
  expect_s3_class(fit, "latents_fmm_structural")
  expect_warm_refit(fit, call)
  expect_identical(wsf_quiet(latents:::.latents_bootstrap_refit(fit, call))$fit$starts$kind,
                   "estimates")
})

test_that("a two-level factor mixture is refitted from the fit's estimates", {
  data <- withr::with_seed(3, {
    cluster <- rep(seq_len(40L), each = 10L)
    share <- stats::plogis(stats::rnorm(40L, -0.4, 1.3))[cluster]
    profile <- stats::rbinom(length(cluster), 1L, share)
    factor <- stats::rnorm(length(cluster))
    level <- stats::rnorm(40L, sd = 0.6)[cluster]
    noise <- function() stats::rnorm(length(cluster), sd = 0.5)
    data.frame(school = paste0("s", cluster),
               y1 = 3 * profile + level + 0.6 * factor + noise(),
               y2 = 2.4 * profile + 0.8 * level + 0.5 * factor + noise(),
               y3 = 2.7 * profile + 0.9 * level + 0.7 * factor + noise())
  })
  call <- function() {
    fmm(data, c("y1", "y2", "y3"), n_profiles = 2, intercepts = "equal", cluster = "school",
        n_starts = 4, seed = 1)
  }
  fit <- wsf_quiet(call())
  expect_s3_class(fit, "latents_fmm_two_level")
  expect_warm_refit(fit, call)
})

test_that("a fit of another model leaves a factor mixture its own starts", {
  data <- withr::with_seed(3, {
    cluster <- rep(seq_len(40L), each = 10L)
    profile <- stats::rbinom(length(cluster), 1L, 0.4)
    level <- stats::rnorm(40L, sd = 0.6)[cluster]
    data.frame(school = paste0("s", cluster),
               y1 = 3 * profile + level + stats::rnorm(length(cluster)),
               y2 = 2.4 * profile + 0.8 * level + stats::rnorm(length(cluster)),
               y3 = 2.7 * profile + 0.9 * level + stats::rnorm(length(cluster)))
  })
  fit <- wsf_quiet(fmm(data, c("y1", "y2", "y3"), n_profiles = 2, intercepts = "equal",
                       cluster = "school", n_starts = 2, seed = 1))
  other <- function() {
    fmm(data, c("y1", "y2", "y3"), n_profiles = 2, intercepts = "varying",
        cluster = "school", n_starts = 2, seed = 1)
  }
  started <- wsf_quiet(latents:::.latents_bootstrap_refit(fit, other))
  expect_false(started$warm)
  expect_identical(nrow(started$fit$starts), 2L)
})

test_that("a structural factor mixture of other rows is refitted from the fit's estimates", {
  # The lower bounds of the unique variances follow the data, so a bootstrap
  # sample has other bounds than the fit; the start is taken all the same and
  # the profiles keep the fit's order.
  data <- withr::with_seed(102, {
    n <- 600L
    x <- stats::rnorm(n)
    high <- stats::rbinom(n, 1L, stats::plogis(-0.3 + 0.8 * x))
    f <- stats::rnorm(n)
    y <- outer(f, c(1, 0.8, 0.7, 0.9, 0.6)) + outer(high, c(1.5, 1.2, 1.8, 1.4, 1.6)) +
      matrix(stats::rnorm(n * 5L, sd = 0.6), n, 5L)
    stats::setNames(data.frame(y, x = x), c(paste0("y", 1:5), "x"))
  })
  call <- function(rows) {
    fmm(rows, paste0("y", 1:5), n_profiles = 2, profile_covariates = "x", n_starts = 4,
        seed = 1)
  }
  fit <- wsf_quiet(call(data))
  samples <- lapply(1:4, function(seed) {
    withr::with_seed(seed, data[sample.int(nrow(data), replace = TRUE), , drop = FALSE])
  })
  refits <- lapply(samples, function(rows) {
    wsf_quiet(latents:::.latents_bootstrap_refit(fit, function() call(rows)))
  })
  expect_false(identical(refits[[1L]]$fit$spec$lower, fit$spec$lower))
  expect_true(all(vapply(refits, `[[`, logical(1), "warm")))
  expect_true(all(vapply(refits, function(refit) identical(refit$fit$starts$kind, "estimates"),
                         logical(1))))
  # The same profile is the higher one in every sample, as in the fit.
  slope <- vapply(refits, function(refit) coef(refit$fit)[["logit[profile_1,x]"]], numeric(1))
  expect_true(all(sign(slope) == sign(coef(fit)[["logit[profile_1,x]"]])))
  # A fit of another model is still left its own starts.
  other <- function() {
    fmm(samples[[1L]], paste0("y", 1:5), n_profiles = 2, intercepts = "equal",
        profile_covariates = "x", n_starts = 4, seed = 1)
  }
  expect_false(wsf_quiet(latents:::.latents_bootstrap_refit(fit, other))$warm)
})
