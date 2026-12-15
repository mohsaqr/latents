# get_results(mixture_regression fit, "standardized"): StdYX, StdY and Std
# with delta-method errors (R/mixture-regression-standardized.R).

skip_on_cran()

standardized_data <- function(n = 400L, seed = 21L) {
  set.seed(seed)
  data <- data.frame(x = stats::rnorm(n, sd = 2), w = stats::rnorm(n) + 0.5)
  data$w <- data$w + 0.4 * data$x
  class <- stats::rbinom(n, 1L, 0.45) + 1L
  data$y <- ifelse(class == 1L, 1 + 1.5 * data$x, -2 - 0.8 * data$x) + 0.6 * data$w +
    stats::rnorm(n, sd = ifelse(class == 1L, 0.7, 1.2))
  data
}

standardized_fit <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      data <- standardized_data()
      cache <<- list(data = data,
                     fit = mixture_regression(y ~ x + w, data, n_classes = 2, n_starts = 5,
                                              seed = 3, tol = 1e-12))
    }
    cache
  }
})

test_that("the standardized estimates are the hand formula", {
  built <- standardized_fit()
  fit <- built$fit
  data <- built$data
  table <- get_results(fit, "standardized")
  expect_identical(names(table), c("class", "parameter", "term", "standardization",
                                   "unstandardized", "estimate", "std_error", "statistic",
                                   "p_value", "conf_low", "conf_high"))
  # 2 classes x (intercept, 2 slopes, residual variance) x 3 standardizations.
  expect_identical(nrow(table), 2L * 4L * 3L)
  coefficients <- get_results(fit, "coefficients")
  x <- as.matrix(data[c("x", "w")])
  # Each class's moments of the predictors: rows weighted by their posteriors.
  class_moments <- function(k) {
    weight <- fit$expectation$tau[, k]
    centred <- sweep(x, 2L, colSums(weight * x) / sum(weight))
    crossprod(centred, weight * centred) / sum(weight)
  }
  theta <- coef(fit)
  invisible(lapply(1:2, function(k) {
    label <- paste0("class_", k)
    moments <- class_moments(k)
    rows <- subset(coefficients, class == label)
    slopes <- c(x = subset(rows, term == "x")$estimate, w = subset(rows, term == "w")$estimate)
    intercept <- subset(rows, term == "(Intercept)")$estimate
    residual <- exp(2 * theta[[paste0("log_sigma.", label)]])
    total <- residual + as.numeric(t(slopes) %*% moments %*% slopes)
    pick <- function(kind, parameter_name) {
      subset(table, class == label & standardization == kind &
               parameter == parameter_name)$estimate
    }
    expect_equal(pick("stdyx", "coefficient"),
                 unname(slopes * sqrt(diag(moments)) / sqrt(total)), tolerance = 1e-10)
    expect_equal(pick("stdy", "coefficient"), unname(slopes / sqrt(total)), tolerance = 1e-10)
    expect_equal(pick("std", "coefficient"), unname(slopes), tolerance = 1e-10)
    expect_equal(pick("stdyx", "intercept"), intercept / sqrt(total), tolerance = 1e-10)
    expect_equal(pick("stdyx", "residual_variance"), residual / total, tolerance = 1e-10)
    expect_equal(pick("stdy", "residual_variance"), residual / total, tolerance = 1e-10)
    expect_equal(pick("std", "residual_variance"), residual, tolerance = 1e-10)
  }))
  # Invariant: a standardized slope does not depend on the predictor's units,
  # nor on the response's.
  rescaled <- transform(data, x = 10 * x, y = 3 * y + 7)
  refit <- mixture_regression(y ~ x + w, rescaled, n_classes = 2, n_starts = 5, seed = 3,
                              tol = 1e-12)
  other <- get_results(refit, "standardized")
  slope <- function(result) {
    sort(subset(result, standardization == "stdyx" & parameter == "coefficient" &
                  term == "x")$estimate)
  }
  expect_equal(slope(other), slope(table), tolerance = 1e-5)
})

test_that("the standardized estimates are those Mplus prints", {
  # Mplus 9.1.1, OUTPUT: STANDARDIZED, on these data
  # (equivalence/fmm-leftovers/mplus/regression-standardized.out): intercept,
  # slopes of x and w, residual variance; the class with the negative slope
  # first. Printed to three decimals.
  mplus <- rbind(
    data.frame(standardization = "stdyx", estimate = c(-1.217, -0.890, 0.383, 0.521,
                                                       0.272, 0.838, 0.212, 0.039)),
    data.frame(standardization = "stdy", estimate = c(-1.217, -0.446, 0.296, 0.521,
                                                      0.272, 0.420, 0.167, 0.039)))
  table <- get_results(standardized_fit()$fit, "standardized")
  slopes <- subset(table, standardization == "std" & parameter == "coefficient" & term == "x")
  classes <- slopes$class[order(slopes$estimate)]
  ours <- unlist(lapply(c("stdyx", "stdy"), function(kind) lapply(classes, function(label) {
    subset(table, standardization == kind & class == label)$estimate
  })))
  expect_lt(max(abs(ours - mplus$estimate)), 1e-3)
  # The StdYX standard errors, from the file Mplus saved them to.
  errors <- c(0.082444414, 0.056286551, 0.073913962, 0.052085370,
              0.021828709, 0.015795002, 0.020218085, 0.0052669346)
  ours_errors <- unlist(lapply(classes, function(label) {
    subset(table, standardization == "stdyx" & class == label)$std_error
  }))
  expect_lt(max(abs(ours_errors - errors)), 1e-5)
})

test_that("rows of one unit share the unit's class probabilities in the moments", {
  data <- transform(standardized_data(), id = rep(seq_len(80), each = 5))
  fit <- mixture_regression(y ~ x + w, data, n_classes = 2, id = "id", class_level = "group",
                            n_starts = 5, seed = 3)
  weight <- fit$expectation$group_tau[data$id, 1L]
  spread <- sqrt(sum(weight * (data$x - sum(weight * data$x) / sum(weight))^2) / sum(weight))
  rows <- subset(get_results(fit, "standardized"),
                 class == "class_1" & parameter == "coefficient" & term == "x")
  expect_equal(subset(rows, standardization == "stdyx")$estimate,
               subset(rows, standardization == "stdy")$estimate * spread, tolerance = 1e-10)
})

test_that("the errors are the delta method, by numDeriv", {
  skip_if_not_installed("numDeriv")
  built <- standardized_fit()
  fit <- built$fit
  data <- built$data
  table <- get_results(fit, "standardized")
  theta <- coef(fit)
  x <- as.matrix(data[c("x", "w")])
  weight <- fit$expectation$tau[, 1L]
  centred <- sweep(x, 2L, colSums(weight * x) / sum(weight))
  moments <- crossprod(centred, weight * centred) / sum(weight)
  n <- nrow(x)
  # StdYX of the slope of x in class 1, as a function of the coefficients and
  # of (s_xx, s_xw, s_ww), written out by hand.
  stdyx <- function(point) {
    values <- stats::setNames(point[seq_along(theta)], names(theta))
    s <- point[length(theta) + 1:3]
    b <- values[c("coefficient.class_1.x", "coefficient.class_1.w")]
    total <- exp(2 * values[["log_sigma.class_1"]]) + b[[1L]]^2 * s[1L] +
      2 * b[[1L]] * b[[2L]] * s[2L] + b[[2L]]^2 * s[3L]
    b[[1L]] * sqrt(s[1L]) / sqrt(total)
  }
  s <- c(moments[1L, 1L], moments[2L, 1L], moments[2L, 2L])
  gradient <- numDeriv::grad(stdyx, c(unname(theta), s))
  # Normal-theory covariance of (s_xx, s_xw, s_ww).
  moment_covariance <- matrix(c(
    2 * s[1L]^2, 2 * s[1L] * s[2L], 2 * s[2L]^2,
    2 * s[1L] * s[2L], s[1L] * s[3L] + s[2L]^2, 2 * s[2L] * s[3L],
    2 * s[2L]^2, 2 * s[2L] * s[3L], 2 * s[3L]^2), 3L, 3L) / n
  at <- seq_along(theta)
  variance <- sum(gradient[at] * (vcov(fit) %*% gradient[at])) +
    sum(gradient[-at] * (moment_covariance %*% gradient[-at]))
  reported <- subset(table, class == "class_1" & standardization == "stdyx" & term == "x")
  expect_equal(reported$std_error, sqrt(variance), tolerance = 1e-5)
  expect_equal(reported$conf_high - reported$conf_low,
               2 * stats::qnorm(0.975) * reported$std_error, tolerance = 1e-10)
  # Std is the estimate itself: the coefficient table's errors.
  coefficients <- get_results(fit, "coefficients")
  raw <- subset(table, standardization == "std" & parameter == "coefficient")
  expect_equal(raw$std_error,
               subset(coefficients, term != "(Intercept)")$std_error, tolerance = 1e-5)
})

test_that("the table is asked for by name and leaves the others as they were", {
  built <- standardized_fit()
  all_tables <- get_results(built$fit, "all")
  expect_false("standardized" %in% names(all_tables))
  expect_true("standardized" %in% .mixture_tables(built$fit))
  expect_identical(get_results(built$fit, "coefficients"), all_tables$coefficients)
  equal <- mixture_regression(y ~ x + w, built$data, n_classes = 2, variance = "equal",
                              common = ~ w, n_starts = 3, seed = 3)
  table <- get_results(equal, "standardized")
  expect_identical(nrow(table), 2L * 4L * 3L)
  residual <- subset(table, standardization == "std" & parameter == "residual_variance")
  expect_equal(residual$estimate[1L], residual$estimate[2L])
})

test_that("a fit without the table refuses it by class", {
  data <- standardized_data(200L)
  data$count <- stats::rpois(nrow(data), exp(0.2 + 0.1 * data$x))
  poisson <- mixture_regression(count ~ x, data, n_classes = 2, family = "poisson",
                                n_starts = 2, seed = 1)
  expect_false("standardized" %in% .mixture_tables(poisson))
  expect_error(get_results(poisson, "standardized"), class = "latents_bad_argument")
  expect_error(.mixture_standardized_table(poisson, 0.95, NULL),
               class = "latents_bad_argument")
  expect_error(get_results(standardized_fit()$fit, "standardized", level = 2),
               class = "latents_bad_argument")
})
