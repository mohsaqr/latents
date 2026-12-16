# The skewness and kurtosis rows of get_moment_residuals() and the moment tests
# goodness_of_fit() gives a profile model. Their comparison with Mplus TECH12
# and TECH13 is in tests/equivalence/test-moment-tests.R.

shape_data <- withr::with_seed(5, {
  class <- stats::rbinom(250, 1, 0.4)
  data.frame(y1 = stats::rnorm(250) + 3 * class, y2 = stats::rnorm(250) + 2 * class,
             y3 = stats::rnorm(250) - 2 * class, y4 = stats::rexp(250),
             u = stats::rbinom(250, 1, 0.3 + 0.4 * class))
})
shape_vars <- c("y1", "y2", "y3")
shape_fit <- suppressMessages(lpa(shape_data, shape_vars, n_profiles = 2, seed = 1, n_starts = 3))

test_that("the moment statistics are Mardia's and the standardized moments, written out", {
  table <- as.data.frame(goodness_of_fit(shape_fit))
  expect_identical(table$level, rep(c("multivariate", rep("univariate", 3), rep("bivariate", 3)), 2))
  expect_true(all(is.na(table$bootstrap_p)) && all(is.na(table$n_valid)))
  by_hand <- function(columns) {
    y <- as.matrix(shape_data[columns])
    n <- nrow(y)
    centred <- scale(y, scale = FALSE)
    d <- centred %*% solve(crossprod(centred) / n) %*% t(centred)
    c(skewness = sum(d^3) / n^2, kurtosis = sum(diag(d)^2) / n)
  }
  value <- function(statistic, level, first = NA, second = NA) {
    table$value[table$statistic == statistic & table$level == level &
                  table$indicator_1 %in% first & table$indicator_2 %in% second]
  }
  whole <- by_hand(shape_vars)
  expect_equal(value("skewness", "multivariate"), whole[["skewness"]], tolerance = 1e-10)
  expect_equal(value("kurtosis", "multivariate"), whole[["kurtosis"]], tolerance = 1e-10)
  pair <- by_hand(c("y1", "y3"))
  expect_equal(value("skewness", "bivariate", "y1", "y3"), pair[["skewness"]], tolerance = 1e-10)
  expect_equal(value("kurtosis", "bivariate", "y1", "y3"), pair[["kurtosis"]], tolerance = 1e-10)
  z <- shape_data$y2 - mean(shape_data$y2)
  expect_equal(value("skewness", "univariate", "y2"), mean(z^3) / mean(z^2)^1.5, tolerance = 1e-10)
  expect_equal(value("kurtosis", "univariate", "y2"), mean(z^4) / mean(z^2)^2 - 3, tolerance = 1e-10)
})

test_that("the implied skewness and kurtosis are the mixture density's integrals", {
  residuals <- as.data.frame(get_moment_residuals(shape_fit))
  implied <- residuals[residuals$profile == "overall" & residuals$indicator_1 == "y1", ]
  shares <- drop(shape_fit$group_probabilities %*% shape_fit$profile_probabilities)
  density <- function(y) {
    shares[1] * stats::dnorm(y, shape_fit$means[1, "y1"], sqrt(shape_fit$variances[1, 1])) +
      shares[2] * stats::dnorm(y, shape_fit$means[2, "y1"], sqrt(shape_fit$variances[2, 1]))
  }
  integral <- function(f) stats::integrate(\(y) f(y) * density(y), -15, 20, rel.tol = 1e-10,
                                           subdivisions = 500L)$value
  centre <- integral(identity)
  moment <- function(k) integral(\(y) (y - centre)^k)
  expect_equal(implied$estimated[implied$moment == "skewness"], moment(3) / moment(2)^1.5,
               tolerance = 1e-6)
  expect_equal(implied$estimated[implied$moment == "kurtosis"], moment(4) / moment(2)^2 - 3,
               tolerance = 1e-6)
  expect_equal(residuals$residual, residuals$observed - residuals$estimated, tolerance = 1e-12)
})

test_that("the moment tests do not change when the indicators are rescaled", {
  moved <- transform(shape_data, y1 = 10 * y1 + 500, y2 = y2 / 7)
  refit <- suppressMessages(lpa(moved, shape_vars, n_profiles = 2, seed = 1, n_starts = 3))
  expect_equal(as.data.frame(goodness_of_fit(refit))$value,
               as.data.frame(goodness_of_fit(shape_fit))$value, tolerance = 1e-8)
})

test_that("the moment tests are reproducible, two-sided, and reject a non-normal indicator", {
  first <- as.data.frame(goodness_of_fit(shape_fit, iter = 199, seed = 2))
  expect_identical(first, as.data.frame(goodness_of_fit(shape_fit, iter = 199, seed = 2)))
  expect_true(all(first$bootstrap_p >= 2 / 200 & first$bootstrap_p <= 1))
  expect_identical(unique(first$n_valid), 199L)
  skewed <- suppressMessages(lpa(shape_data, "y4", n_profiles = 1, seed = 1))
  one <- as.data.frame(goodness_of_fit(skewed, iter = 199, seed = 2))
  expect_identical(one$level, rep("univariate", 2))
  expect_equal(one$bootstrap_p, rep(2 / 200, 2))
})

test_that("two indicators have one joint test", {
  two <- suppressMessages(lpa(shape_data, c("y1", "y2"), n_profiles = 2, seed = 1, n_starts = 3))
  expect_identical(as.data.frame(goodness_of_fit(two))$level,
                   rep(c("multivariate", "univariate", "univariate"), 2))
})

test_that("the parameters of each sample follow the estimates' sampling distribution", {
  # Two group classes need groups that differ in their profile shares.
  grouped <- withr::with_seed(8, {
    group <- rep(1:60, each = 10)
    share <- rep(c(0.2, 0.8), each = 300)
    class <- stats::rbinom(600, 1, share)
    data.frame(group = group, x = stats::rnorm(600), y1 = stats::rnorm(600) + 4 * class,
               y2 = stats::rnorm(600) - 3 * class)
  })
  quick <- function(...) suppressMessages(lpa(grouped, c("y1", "y2"), n_profiles = 2, seed = 1,
                                              n_starts = 3, ...))
  fits <- list(
    diagonal = quick(model = "VVI"), pooled = quick(model = "EEE"), full = quick(model = "VVV"),
    covariate = quick(profile_covariates = "x"),
    two_level = suppressMessages(multilpa(grouped, c("y1", "y2"), id = "group", n_profiles = 2,
                                          n_group_classes = 2, seed = 1, n_starts = 3)))
  invisible(Map(function(fit, label) {
    inference <- parameter_inference(fit, vcov_type = "observed")
    draw <- .latents_parameter_drawer(fit)
    drawn <- withr::with_seed(3, t(vapply(seq_len(1500), function(i) unname(coef(draw())),
                                          numeric(length(coef(fit))))))
    # Within five Monte Carlo standard errors of the estimates, and the
    # estimates' own standard errors within 10%.
    error <- sqrt(diag(attr(inference, "covariance")))
    free <- error > 1e-8
    expect_true(all(abs(colMeans(drawn) - coef(fit))[free] < 5 * error[free] / sqrt(1500)),
                label = label)
    expect_equal(apply(drawn, 2L, stats::sd)[free], unname(error[free]), tolerance = 0.1,
                 label = label)
    tests <- as.data.frame(goodness_of_fit(fit, iter = 99, seed = 1))
    expect_true(all(tests$bootstrap_p > 0 & tests$bootstrap_p <= 1), label = label)
  }, fits, names(fits)))
})

test_that("the moment tests refuse the fits they are not defined for", {
  refused <- "latents_unsupported_fit_statistic"
  mixed <- suppressMessages(lpa(shape_data, c("y1", "y2", "u"), n_profiles = 2, seed = 1,
                                n_starts = 2, categorical = "u"))
  expect_error(goodness_of_fit(mixed), class = refused)
  gaps <- shape_data
  gaps$y1[1:5] <- NA
  incomplete <- suppressMessages(lpa(gaps, shape_vars, n_profiles = 2, seed = 1, n_starts = 2,
                                     missing = "fiml"))
  expect_error(goodness_of_fit(incomplete), class = refused)
  expect_error(goodness_of_fit(shape_fit, iter = 10, n_starts = 2), class = "latents_bad_argument")
  expect_error(goodness_of_fit(shape_fit, iter = 1), class = "latents_bad_argument")
  shape_data$w <- rep(c(1, 2), 125)
  weighted <- suppressMessages(lpa(shape_data, shape_vars, n_profiles = 2, seed = 1, n_starts = 2,
                                   weights = "w"))
  expect_error(goodness_of_fit(weighted), class = "latents_unsupported_weights")
})
