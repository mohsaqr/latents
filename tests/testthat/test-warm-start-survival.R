# A refit offered a fit's estimates (replicate weights, the bootstrap, a
# Monte Carlo draw; R/replicate-weights.R) has one start, those estimates:
# on the fit's own data it returns the fit's maximum, the classes in the
# fit's order.

skip_on_cran()

wss_quiet <- function(expr) {
  suppressMessages(withCallingHandlers(expr, warning = function(condition) {
    if (any(grepl("^latents_", class(condition)))) invokeRestart("muffleWarning")
  }))
}

wss_rows <- function(n = 300L) {
  withr::with_seed(11, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    k <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.2 + z))
    event <- stats::rweibull(n, shape = c(2, 1.5)[k], scale = exp(c(2.2, 0.6)[k] - 0.3 * x))
    censor <- stats::runif(n, 3, 14)
    data.frame(time = pmin(event, censor), event = as.numeric(event <= censor), x = x, z = z)
  })
}

expect_warm_refit <- function(fit, refit, tolerance = 1e-4) {
  started <- wss_quiet(latents:::.latents_bootstrap_refit(fit, refit))
  expect_true(started$warm)
  expect_equal(started$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  expect_equal(coef(started$fit), coef(fit), tolerance = tolerance)
  invisible(started$fit)
}

test_that("a survival mixture is refitted from a fit's estimates", {
  data <- wss_rows()
  for (family in c("weibull", "cox")) {
    fit <- wss_quiet(mixture_regression(Surv(time, event) ~ x, data, n_classes = 2,
                                        family = family, membership = ~ z, n_starts = 3,
                                        seed = 1))
    refit <- expect_warm_refit(fit, function() {
      mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = family,
                         membership = ~ z, n_starts = 3, seed = 9)
    }, tolerance = 1e-3)
    expect_identical(refit$starts$kind, "estimates")
  }
})

test_that("a refit from the estimates keeps the classes in the fit's order", {
  data <- wss_rows()
  fit <- wss_quiet(mixture_regression(Surv(time, event) ~ x, data, n_classes = 2,
                                      family = "weibull", membership = ~ z, n_starts = 3,
                                      seed = 1))
  # The fit with its classes exchanged is the same maximum under other
  # numbers; a refit from it keeps them, though the second class is larger.
  exchanged <- fit
  exchanged$params$beta <- fit$params$beta[, 2:1]
  exchanged$params$log_scale <- fit$params$log_scale[2:1]
  exchanged$params$gamma <- rbind(0, -fit$params$gamma[2L, ])
  started <- wss_quiet(latents:::.latents_bootstrap_refit(exchanged, function() {
    mixture_regression(Surv(time, event) ~ x, data, n_classes = 2, family = "weibull",
                       membership = ~ z, n_starts = 3, seed = 9)
  }))
  expect_true(started$warm)
  expect_equal(started$fit$log_likelihood, fit$log_likelihood, tolerance = 1e-6)
  expect_equal(unname(started$fit$params$beta), unname(fit$params$beta[, 2:1]),
               tolerance = 1e-3)
  expect_lt(sum(started$fit$posterior[, 1L]), sum(started$fit$posterior[, 2L]))
})

test_that("a discrete-time survival mixture is refitted from a fit's estimates", {
  periods <- withr::with_seed(1, {
    n <- 300L
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, stats::plogis(-0.2 + 0.8 * z))
    hazard <- stats::plogis(outer(c(-1.2, 1)[class] + 0.6 * x, c(-1.5, -1.2, -1, -0.8), "+"))
    occurred <- matrix(stats::runif(n * 4L) < hazard, n)
    first <- apply(occurred, 1L, function(row) if (any(row)) which(row)[[1L]] else 5L)
    last_seen <- ifelse(stats::runif(n) < 0.2, sample(3L, n, replace = TRUE), 4L)
    data.frame(period = pmin(first, last_seen), event = as.integer(first <= last_seen),
               x = x, z = z)
  })
  call <- function(seed) {
    mixture_regression(Surv(period, event) ~ x, periods, n_classes = 2,
                       family = "discrete_survival", membership = ~ z, n_starts = 2,
                       seed = seed)
  }
  fit <- wss_quiet(call(1))
  expect_warm_refit(fit, function() call(9), tolerance = 1e-3)
})

test_that("a joint model of a trajectory and an event time is refitted from a fit's estimates", {
  data <- withr::with_seed(3, {
    n <- 140L
    x <- stats::rnorm(n)
    class <- 1L + stats::rbinom(n, 1L, 0.4)
    intercept <- stats::rnorm(n)
    event_time <- stats::rweibull(n, shape = c(2, 1.5)[class],
                                  scale = exp(c(2.2, 1.2)[class] - 0.3 * x))
    censoring <- stats::runif(n, 4, 9)
    years <- pmin(event_time, censoring)
    long <- do.call(rbind, lapply(0:4, function(visit) {
      data.frame(id = seq_len(n), visit = visit, x = x, years = years,
                 died = as.numeric(event_time <= censoring),
                 y = c(10, 14)[class] + intercept + c(-0.2, -1.2)[class] * visit +
                   stats::rnorm(n))
    }))
    long <- long[long$visit <= long$years | long$visit == 0, , drop = FALSE]
    long <- long[order(long$id, long$visit), , drop = FALSE]
    rownames(long) <- NULL
    long
  })
  call <- function(seed) {
    mixture_regression(list(score = y ~ visit, event = Surv(years, died) ~ x), data = data,
                       n_classes = 2, family = "weibull", id = "id", class_level = "group",
                       random = ~ 1, n_starts = 2, seed = seed)
  }
  fit <- wss_quiet(call(1))
  refit <- expect_warm_refit(fit, function() call(9), tolerance = 1e-3)
  expect_identical(refit$starts$kind, "estimates")
})
