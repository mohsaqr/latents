# The joint model of growth trajectory classes and a discrete-time event
# (GRO-19; Muthen & Masyn, 2005; Mplus User's Guide example 8.16):
# mixture_regression() with a Gaussian outcome and a Surv(period, event)
# outcome, family = "discrete_survival". The likelihood against a value
# written out here, the one-class factorization, invariants, tables, refusals.

discrete_rows <- function(seed = 11, n = 240, censored = 0.2, slope = 0.5) {
  withr::with_seed(seed, {
    class <- 1L + stats::rbinom(n, 1L, 0.45)
    x <- round(stats::rnorm(n), 2)
    intercept <- c(0, 2.5)[class] + stats::rnorm(n, sd = 0.7)
    growth <- c(0.5, 1.5)[class] + stats::rnorm(n, sd = 0.4)
    hazard <- stats::plogis(outer(c(1, 0)[class] + slope * x, c(-1.5, -1.2, -1, -0.8), "+"))
    occurred <- matrix(stats::runif(n * 4L) < hazard, n)
    first <- apply(occurred, 1L, function(row) if (any(row)) which(row)[[1L]] else 5L)
    last_seen <- ifelse(stats::runif(n) < censored, sample(3L, n, replace = TRUE), 4L)
    do.call(rbind, lapply(0:2, function(time) {
      data.frame(id = seq_len(n), time = time, x = x, period = pmin(first, last_seen),
                 event = as.integer(first <= last_seen),
                 y = intercept + growth * time + stats::rnorm(n, sd = c(0.6, 0.7, 0.8)[time + 1L]))
    }))
  })
}

discrete_fit <- function(data = discrete_rows(), formula = Surv(period, event) ~ 1,
                         n_classes = 2, variance = c(score = "equal"), ...) {
  suppressMessages(mixture_regression(
    list(score = y ~ time, event = formula), data = data, n_classes = n_classes,
    family = "discrete_survival", id = "id", class_level = "group", random = ~ time,
    random_covariance = "equal", variance = variance, n_starts = 2, seed = 1, ...))
}

# The log likelihood written out from the estimates: per person and class, a
# multivariate normal density of the three measures and the product of the
# period hazards, mixed by the class shares.
written_log_likelihood <- function(fit, data, occasion = FALSE, slope = FALSE) {
  theta <- coef(fit)
  value <- function(name) unname(theta[[name]])
  k <- fit$spec$n_classes
  persons <- data[data$time == 0, ]
  y <- t(vapply(persons$id, function(id) data$y[data$id == id][order(data$time[data$id == id])],
                numeric(3L)))
  design <- cbind(1, 0:2)
  prefix <- "random_cholesky.all.score:"
  lower <- matrix(c(exp(value(paste0(prefix, "(Intercept).score:(Intercept)"))),
                    value(paste0(prefix, "time.score:(Intercept)")), 0,
                    exp(value(paste0(prefix, "time.score:time")))), 2L)
  sigma_names <- grep("^log_sigma", names(theta), value = TRUE)
  residual <- exp(2 * unname(theta[sigma_names]))
  expect_length(residual, if (occasion) 3L else 1L)
  covariance <- design %*% tcrossprod(lower) %*% t(design) + diag(residual, 3L)
  inverse <- solve(covariance)
  logit <- vapply(1:4, function(j) value(sprintf("event:period:%d", j)), numeric(1))
  level <- c(0, vapply(seq_len(k)[-1L], function(class) {
    value(sprintf("event:class_%d:(Intercept)", class))
  }, numeric(1)))
  share <- exp(c(0, vapply(seq_len(k)[-1L], function(class) {
    value(sprintf("membership:class_%d:(Intercept)", class))
  }, numeric(1))))
  share <- share / sum(share)
  density <- vapply(seq_len(k), function(class) {
    mean <- as.vector(design %*% c(value(sprintf("score:class_%d:(Intercept)", class)),
                                   value(sprintf("score:class_%d:time", class))))
    centred <- sweep(y, 2L, mean)
    normal <- exp(-0.5 * (3 * log(2 * pi) + as.numeric(determinant(covariance)$modulus) +
                            rowSums((centred %*% inverse) * centred)))
    eta <- rep(level[[class]], nrow(persons)) +
      if (slope) value(sprintf("event:class_%d:x", class)) * persons$x else 0
    hazard <- stats::plogis(outer(eta, logit, "+"))
    survival <- vapply(seq_len(nrow(persons)), function(i) {
      terms <- 1 - hazard[i, seq_len(persons$period[[i]])]
      if (persons$event[[i]] == 1L) terms[[length(terms)]] <- hazard[i, persons$period[[i]]]
      prod(terms)
    }, numeric(1))
    normal * survival
  }, numeric(nrow(persons)))
  sum(log(as.vector(density %*% share)))
}

test_that("the joint discrete-time log likelihood is the written-out mixture", {
  data <- discrete_rows()
  fit <- discrete_fit(data)
  expect_s3_class(fit, "latents_joint_survival")
  expect_true(fit$converged)
  expect_equal(as.numeric(logLik(fit)), written_log_likelihood(fit, data), tolerance = 1e-10)
  # Growth means 4, random-effect covariance 3, one residual variance, four
  # period logits, a class level and a class logit.
  expect_identical(as.integer(attr(logLik(fit), "df")), 14L)
  with_slope <- discrete_fit(data, Surv(period, event) ~ x)
  expect_equal(as.numeric(logLik(with_slope)),
               written_log_likelihood(with_slope, data, slope = TRUE), tolerance = 1e-10)
  expect_gt(as.numeric(logLik(with_slope)), as.numeric(logLik(fit)))
})

test_that("occasion residual variances enter the joint likelihood (example 8.16's count)", {
  data <- discrete_rows()
  fit <- discrete_fit(data, variance = c(score = "occasion"))
  expect_equal(as.numeric(logLik(fit)), written_log_likelihood(fit, data, occasion = TRUE),
               tolerance = 1e-10)
  # Example 8.16: 4 growth means, 3 (co)variances, 3 residual variances,
  # 4 thresholds, the mean of f and the class logit.
  expect_identical(as.integer(attr(logLik(fit), "df")), 16L)
  residual <- as.data.frame(get_results(fit, "residual"))
  expect_identical(nrow(residual), 3L)
  expect_true("occasion" %in% names(residual))
  expect_gte(as.numeric(logLik(fit)), as.numeric(logLik(discrete_fit(data))) - 1e-6)
})

test_that("with one class the two parts are a mixed model and a logistic regression", {
  data <- discrete_rows(seed = 5)
  fit <- discrete_fit(data, Surv(period, event) ~ x, n_classes = 1)
  persons <- data[data$time == 0, ]
  rows <- persons[rep(seq_len(nrow(persons)), persons$period), ]
  rows$at <- sequence(persons$period)
  rows$occurred <- as.numeric(rows$at == rows$period & rows$event == 1)
  reference <- stats::glm(occurred ~ 0 + factor(at) + x, family = stats::binomial(), data = rows)
  theta <- coef(fit)
  ours <- theta[c(sprintf("event:period:%d", 1:4), "event:class_1:x")]
  expect_equal(unname(ours), unname(stats::coef(reference)), tolerance = 1e-5)
  errors <- sqrt(diag(vcov(fit)))[names(ours)]
  expect_equal(unname(errors), unname(sqrt(diag(stats::vcov(reference)))), tolerance = 1e-4)
  growth <- suppressMessages(mixture_regression(
    y ~ time, data = data, n_classes = 1, id = "id", class_level = "group", random = ~ time,
    n_starts = 1, seed = 1))
  expect_equal(as.numeric(logLik(fit)),
               as.numeric(logLik(growth)) + as.numeric(stats::logLik(reference)),
               tolerance = 1e-7)
})

test_that("the analytic score of the joint discrete-time model is the numerical one", {
  data <- discrete_rows(n = 120)
  fit <- discrete_fit(data, Surv(period, event) ~ x, vcov_type = "none")
  spec <- fit$working$spec
  layout <- fit$layout
  theta <- .jsurv_pack(spec, layout, fit$working$params) + 0.01
  total <- function(point) {
    sum(.jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, point))$log_likelihood)
  }
  analytic <- .jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, theta),
                              "gradient")$gradient
  numeric_gradient <- vapply(seq_along(theta), function(j) {
    step <- replace(numeric(length(theta)), j, 1e-5)
    (total(theta + step) - total(theta - step)) / 2e-5
  }, numeric(1))
  expect_equal(analytic, numeric_gradient, tolerance = 1e-6)
  scores <- .jsurv_evaluate(spec, layout, .jsurv_unpack(spec, layout, theta), "scores")$scores
  expect_equal(colSums(scores), analytic, tolerance = 1e-10)
})

test_that("the tables of a joint discrete-time fit are those of its estimates", {
  data <- discrete_rows()
  fit <- discrete_fit(data)
  tables <- names(get_results(fit, "all"))
  expect_true(all(c("coefficients", "survival", "baseline", "fit") %in% tables))
  expect_false(any(c("hazard_ratios", "time_ratios", "scales") %in% tables))
  baseline <- as.data.frame(get_results(fit, "baseline"))
  theta <- coef(fit)
  expect_equal(baseline$logit, unname(theta[sprintf("event:period:%d", 1:4)]))
  expect_equal(baseline$survival, cumprod(1 - baseline$hazard))
  expect_equal(baseline$at_risk[[1L]], 240)
  survival <- as.data.frame(get_results(fit, "survival"))
  # Class 1 at the periods 1 to 4 is the baseline; class 2 has its level.
  expect_equal(survival$survival[survival$class == "class_1" & survival$time > 0],
               baseline$survival, tolerance = 1e-10)
  level <- theta[["event:class_2:(Intercept)"]]
  expect_equal(survival$survival[survival$class == "class_2" & survival$time > 0],
               cumprod(1 - stats::plogis(baseline$logit + level)), tolerance = 1e-10)
  expect_true(all(diff(survival$survival[survival$class == "class_2"]) <= 0))
  inside <- survival$time > 0
  expect_true(all(survival$conf_low[inside] <= survival$survival[inside] &
                    survival$survival[inside] <= survival$conf_high[inside]))
  expect_identical(as.integer(as.data.frame(get_results(fit, "fit"))$n_periods), 4L)
  expect_s3_class(plot(fit), "ggplot")
  expect_output(print(fit), "discrete-time hazard regressions")
})

test_that("reversing the rows and renumbering the persons leaves the fit unchanged", {
  data <- discrete_rows(n = 150)
  fit <- discrete_fit(data)
  shuffled <- data[rev(seq_len(nrow(data))), ]
  shuffled$id <- max(data$id) + 1L - shuffled$id
  again <- discrete_fit(shuffled)
  expect_equal(as.numeric(logLik(again)), as.numeric(logLik(fit)), tolerance = 1e-8)
})

test_that("what a discrete-time event cannot be is refused by class", {
  data <- discrete_rows(n = 80)
  expect_error(discrete_fit(transform(data, period = period + 0.5)), class = "latents_bad_data")
  # No event in period 2: its hazard is not estimable.
  gap <- transform(data, event = ifelse(period == 2L, 0L, event))
  expect_error(discrete_fit(gap), class = "latents_bad_data")
  expect_error(discrete_fit(data, variance = c(event = "occasion")),
               class = "latents_bad_argument")
  expect_error(discrete_fit(data, variance = c(event = "equal")),
               class = "latents_bad_argument")
  expect_error(discrete_fit(data, residual_time = "time"), class = "latents_bad_argument")
  expect_error(suppressMessages(mixture_regression(
    list(score = y ~ time, event = Surv(period, event) ~ 1), data = data, n_classes = 2,
    family = "discrete_survival", id = "id", class_level = "group",
    variance = c(score = "occasion"), n_starts = 1, seed = 1)),
    class = "latents_bad_argument")
})
