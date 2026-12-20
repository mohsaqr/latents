# Piecewise exponential survival mixtures,
# mixture_regression(family = "piecewise_exponential", breaks = ). The
# likelihood is checked against sums written here in base R; the comparisons
# with stats::glm() on split rows, Mplus and Latent GOLD are in
# tests/equivalence/test-survival-piecewise.R.

piecewise_rows <- function(seed = 11, n = 500) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    z <- stats::rnorm(n)
    second <- stats::rbinom(n, 1L, stats::plogis(-0.3 + z)) == 1L
    breaks <- c(2, 5, 10)
    hazard <- c(0.05, 0.12, 0.08, 0.2)
    # Inversion of the cumulative baseline hazard, piecewise linear.
    target <- stats::rexp(n) / exp(ifelse(second, 1.5 + 0.8 * x, -0.4 * x))
    lower <- c(0, breaks)
    cumulative <- c(0, cumsum(hazard[-4L] * diff(lower)))
    interval <- findInterval(target, cumulative)
    time <- lower[interval] + (target - cumulative[interval]) / hazard[interval]
    censor <- stats::rexp(n, 1 / 25)
    data.frame(time = pmin(time, censor), event = as.numeric(time <= censor), x = x, z = z)
  })
}
piecewise_breaks <- c(2, 5, 10)

# The log likelihood from the estimates: per row and class, the log hazard of
# the event's interval plus the linear predictor (events), minus the
# cumulative hazard, summed interval by interval.
piecewise_log_likelihood <- function(fit, data, breaks) {
  estimates <- coef(fit)
  log_hazard <- estimates[grepl("^log_baseline:", names(estimates))]
  lower <- c(0, breaks)
  upper <- c(breaks, Inf)
  cumulative <- vapply(data$time, function(time) {
    sum(exp(log_hazard) * pmax(pmin(time, upper) - lower, 0))
  }, numeric(1))
  interval <- vapply(data$time, function(time) sum(time > lower), numeric(1))
  prior_2 <- stats::plogis(estimates[["membership:class_2:(Intercept)"]] +
                             estimates[["membership:class_2:z"]] * data$z)
  class_density <- function(class) {
    eta <- estimates[[sprintf("class_%d:x", class)]] * data$x +
      if (class == 2L) estimates[["class_2:(Intercept)"]] else 0
    exp(data$event * (log_hazard[interval] + eta) - cumulative * exp(eta))
  }
  sum(log((1 - prior_2) * class_density(1L) + prior_2 * class_density(2L)))
}

test_that("the piecewise exponential likelihood is the sum written in base R", {
  data <- piecewise_rows()
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2,
                            family = "piecewise_exponential", breaks = piecewise_breaks,
                            membership = ~z, n_starts = 4, seed = 1)
  expect_s3_class(fit, "latents_survival_mixture")
  expect_true(fit$converged)
  expect_equal(as.numeric(logLik(fit)),
               piecewise_log_likelihood(fit, data, piecewise_breaks), tolerance = 1e-10)
  # Baseline hazards are parameters: 2 slopes, 1 class intercept, 2 membership, 4 hazards.
  expect_identical(attr(logLik(fit), "df"), 9L)
  expect_identical(nrow(vcov(fit)), 9L)
  expect_lt(fit$score_norm / nrow(data), 1e-5)
})

test_that("the score of a piecewise exponential mixture is the numerical gradient", {
  skip_if_not_installed("numDeriv")
  data <- piecewise_rows(seed = 3, n = 200)
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2,
                            family = "piecewise_exponential", breaks = c(2, 6),
                            membership = ~z, n_starts = 2, seed = 1, vcov_type = "none")
  spec <- fit$working$spec
  layout <- fit$layout
  point <- .survmix_pack(layout, fit$working$params) + 0.05
  total <- function(theta) {
    sum(.survmix_evaluate(spec, layout, .survmix_unpack(layout, theta))$log_likelihood)
  }
  at <- .survmix_evaluate(spec, layout, .survmix_unpack(layout, point), "scores")
  analytic <- .survmix_evaluate(spec, layout, .survmix_unpack(layout, point),
                                "gradient")$gradient
  expect_equal(analytic, numDeriv::grad(total, point), tolerance = 1e-6)
  expect_equal(colSums(at$scores), analytic, tolerance = 1e-10)
})

test_that("one interval is the exponential mixture in its hazard metric", {
  data <- piecewise_rows(seed = 5, n = 400)
  arguments <- list(Surv(time, event) ~ x, data, n_classes = 2, membership = ~z,
                    n_starts = 4, seed = 1, tol = 1e-10)
  exponential <- do.call(mixture_regression, c(arguments, family = "exponential"))
  constant <- do.call(mixture_regression, c(arguments, family = "piecewise_exponential"))
  expect_equal(as.numeric(logLik(constant)), as.numeric(logLik(exponential)),
               tolerance = 1e-7)
  expect_identical(attr(logLik(constant), "df"), attr(logLik(exponential), "df"))
  # log hazard = -(location of log time): slopes change sign.
  expect_equal(unname(coef(constant)[c("class_1:x", "class_2:x")]),
               -unname(coef(exponential)[c("class_1:x", "class_2:x")]), tolerance = 1e-4)
  expect_equal(unname(coef(constant)[["log_baseline:1"]]),
               -unname(coef(exponential)[["class_1:(Intercept)"]]), tolerance = 1e-4)
})

test_that("the fit does not depend on the unit of time or on a break no one reaches", {
  data <- piecewise_rows(seed = 7, n = 300)
  fit_with <- function(data, breaks) {
    mixture_regression(Surv(time, event) ~ x, data, n_classes = 2,
                       family = "piecewise_exponential", breaks = breaks,
                       membership = ~z, n_starts = 3, seed = 2, tol = 1e-10)
  }
  years <- fit_with(data, c(2, 6))
  months <- fit_with(transform(data, time = 12 * time), 12 * c(2, 6))
  # The density of a time in months is that in years over twelve.
  expect_equal(as.numeric(logLik(months)),
               as.numeric(logLik(years)) - sum(data$event) * log(12), tolerance = 1e-7)
  slopes <- c("class_1:x", "class_2:x", "class_2:(Intercept)")
  expect_equal(coef(months)[slopes], coef(years)[slopes], tolerance = 1e-4)
  expect_equal(as.data.frame(get_results(months, "baseline"))$hazard * 12,
               as.data.frame(get_results(years, "baseline"))$hazard, tolerance = 1e-4)
})

test_that("tables, curves and predictions of a piecewise exponential mixture agree", {
  data <- piecewise_rows()
  fit <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 2,
                            family = "piecewise_exponential", breaks = piecewise_breaks,
                            membership = ~z, n_starts = 4, seed = 1)
  baseline <- as.data.frame(get_results(fit, "baseline"))
  expect_identical(nrow(baseline), 4L)
  expect_identical(sum(baseline$n_events), as.integer(sum(data$event)))
  expect_equal(sum(baseline$exposure), sum(data$time))
  expect_equal(log(baseline$hazard),
               unname(coef(fit)[paste0("log_baseline:", 1:4)]))
  expect_true(all(baseline$conf_low < baseline$hazard & baseline$hazard < baseline$conf_high))
  # Survival of class 1 at x = mean: exp(-H0(t) exp(beta x)).
  times <- c(1, 2, 4, 12)
  curve <- as.data.frame(get_results(fit, "survival", times = times))
  hazard <- baseline$hazard
  cumulative <- vapply(times, function(time) {
    sum(hazard * pmax(pmin(time, c(piecewise_breaks, Inf)) - c(0, piecewise_breaks), 0))
  }, numeric(1))
  expect_equal(curve$survival[curve$class == "class_1"],
               exp(-cumulative * exp(coef(fit)[["class_1:x"]] * mean(data$x))),
               tolerance = 1e-10)
  expect_true(all(diff(curve$survival[curve$class == "class_2"]) < 0))
  # New rows equal to fitted rows are classified as the fit classified them.
  again <- predict(fit, newdata = data, type = "posterior")
  expect_equal(again$probability_class_1, unname(fit$posterior[, 1L]), tolerance = 1e-10)
  predicted <- predict(fit, newdata = data[1:3, ], type = "survival", times = c(1, 6))
  expect_true(all(predicted$survival > 0 & predicted$survival < 1))
  expect_s3_class(plot(fit), "ggplot")
  expect_output(print(fit), "piecewise exponential regressions")
  robust <- vcov(fit, type = "robust")
  expect_identical(dim(robust), c(9L, 9L))
  expect_true(all(diag(robust) > 0))
})

test_that("breaks are validated and belong to the piecewise exponential family", {
  data <- piecewise_rows(n = 200)
  fit_with <- function(...) {
    mixture_regression(Surv(time, event) ~ x, data, n_classes = 1, ...)
  }
  expect_error(fit_with(family = "weibull", breaks = c(2, 5)), class = "latents_bad_argument")
  expect_error(fit_with(family = "cox", breaks = 2), class = "latents_bad_argument")
  expect_error(mixture_regression(time ~ x, data, n_classes = 2, breaks = 2),
               class = "latents_bad_argument")
  expect_error(fit_with(family = "piecewise_exponential", breaks = c(5, 2)),
               class = "latents_bad_argument")
  expect_error(fit_with(family = "piecewise_exponential", breaks = c(0, 2)),
               class = "latents_bad_argument")
  expect_error(fit_with(family = "piecewise_exponential", breaks = "2"),
               class = "latents_bad_argument")
  # An interval without an event has no hazard to estimate.
  expect_error(fit_with(family = "piecewise_exponential", breaks = c(2, 1e6)),
               class = "latents_bad_data")
  expect_error(fit_with(family = "piecewise_exponential", breaks = 2, variance = "equal"),
               class = "latents_bad_argument")
})

test_that("a time at a break belongs to the interval it ends", {
  pieces <- .survmix_exposure(c(1, 2, 2.5, 7), c(2, 5))
  expect_identical(pieces$interval, c(1L, 1L, 2L, 3L))
  expect_equal(pieces$exposure, rbind(c(1, 0, 0), c(2, 0, 0), c(2, 0.5, 0), c(2, 3, 2)))
  expect_equal(rowSums(pieces$exposure), c(1, 2, 2.5, 7))
})

test_that("the earlier survival families are unchanged by the new family", {
  data <- piecewise_rows(seed = 2, n = 150)
  expect_identical(eval(formals(mixture_regression)$family)[1:16],
                   c("gaussian", "binomial", "poisson", "negative_binomial",
                     "zero_inflated_poisson", "zero_inflated_negative_binomial", "ordinal",
                     "censored_normal", "nominal", "two_part", "exponential", "weibull",
                     "lognormal", "loglogistic", "cox", "discrete_survival"))
  expect_null(formals(mixture_regression)$breaks)
  cox <- mixture_regression(Surv(time, event) ~ x, data, n_classes = 1, family = "cox")
  expect_identical(names(coef(cox)), "class_1:x")
  expect_identical(cox$spec$type, "cox")
})
